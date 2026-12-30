#include "renderer.hpp"
#include "gpu.hpp"
#include "ear.hpp"
#include "caustic.hpp"
#include <cmath>
#include <numbers>
#include <utility>

namespace nobody::viewer {
namespace {
constexpr uint32_t traceCode[] =
#include "trace.inc"
;
constexpr uint32_t postCode[] =
#include "post.inc"
;
struct Params {
    std::array<float,4> eye, forward, right, up, angles;
    std::array<uint32_t,4> frame;
};
static_assert(sizeof(Params)==96 && sizeof(Vertex)==52);

Params project(const Camera& c,uint32_t w,uint32_t h) {
    const float y=c.yaw*std::numbers::pi_v<float>/180.0f;
    const float e=c.pitch*std::numbers::pi_v<float>/180.0f;
    const float t=c.height*0.5f/c.distance;
    Params p{};
    p.forward={-std::sin(y)*std::cos(e),-std::sin(e),-std::cos(y)*std::cos(e),c.focus};
    p.right={std::cos(y),0,-std::sin(y),t*w/h};
    p.up={-std::sin(y)*std::sin(e),std::cos(e),-std::cos(y)*std::sin(e),t};
    for(int i=0;i<3;i++) p.eye[i]=c.target[i]-c.distance*p.forward[i];
    p.eye[3]=c.aperture;
    p.angles={c.yaw,c.pitch,c.exposure,c.floorY};
    p.frame={0,w,h,0};
    return p;
}

constexpr VkBufferUsageFlags inputUsage=VK_BUFFER_USAGE_ACCELERATION_STRUCTURE_BUILD_INPUT_READ_ONLY_BIT_KHR
                                        | VK_BUFFER_USAGE_SHADER_DEVICE_ADDRESS_BIT;
constexpr VkDescriptorType descriptorType(uint32_t binding) {
    if (!binding) return VK_DESCRIPTOR_TYPE_ACCELERATION_STRUCTURE_KHR;
    if (binding<4) return VK_DESCRIPTOR_TYPE_STORAGE_BUFFER;
    if (binding<6 || binding==12) return VK_DESCRIPTOR_TYPE_COMBINED_IMAGE_SAMPLER;
    return VK_DESCRIPTOR_TYPE_STORAGE_IMAGE;
}
struct MeshInfo { uint32_t vertex, index, material, numVertices; };
using AS=VkAccelerationStructureKHR;
} // namespace

struct Renderer::State : GPU {
    Lifetime scene, targets;
    std::array<Buffer,3> arrays{};
    std::array<Image,2> maps{};
    Image caustic{};
    std::array<Image,6> outputs{};
    Buffer readback{};
    VkSampler sampler{};
    VkDescriptorSet descriptors{};
    VkPipelineLayout layout{};
    VkPipeline trace{}, post{};
    AS top{};
    Camera camera{};
    uint32_t nextSample=0;

    State(Scene& input, SkinMap& skin) {
        upload(input,skin);
        setup();
    }
    AS build(VkAccelerationStructureTypeKHR type, std::span<const VkAccelerationStructureGeometryKHR> geometries,
             std::span<const uint32_t> counts) {
        VkAccelerationStructureBuildGeometryInfoKHR info{VK_STRUCTURE_TYPE_ACCELERATION_STRUCTURE_BUILD_GEOMETRY_INFO_KHR};
        info.type=type;
        info.flags=VK_BUILD_ACCELERATION_STRUCTURE_PREFER_FAST_TRACE_BIT_KHR;
        info.mode=VK_BUILD_ACCELERATION_STRUCTURE_MODE_BUILD_KHR;
        info.geometryCount=uint32_t(geometries.size());
        info.pGeometries=geometries.data();
        VkAccelerationStructureBuildSizesInfoKHR sizes{VK_STRUCTURE_TYPE_ACCELERATION_STRUCTURE_BUILD_SIZES_INFO_KHR};
        getSizes(device,VK_ACCELERATION_STRUCTURE_BUILD_TYPE_DEVICE_KHR,&info,counts.data(),&sizes);

        auto storage=buffer(scene,sizes.accelerationStructureSize,VK_BUFFER_USAGE_ACCELERATION_STRUCTURE_STORAGE_BIT_KHR
                                                               | VK_BUFFER_USAGE_SHADER_DEVICE_ADDRESS_BIT);
        VkAccelerationStructureCreateInfoKHR ci{VK_STRUCTURE_TYPE_ACCELERATION_STRUCTURE_CREATE_INFO_KHR};
        ci.buffer=storage.handle;
        ci.size=storage.size;
        ci.type=type;
        AS handle{};
        VK_CHECK(createAS(device,&ci,nullptr,&handle));
        scene.release.emplace_back([this,handle]{ destroyAS(device,handle,nullptr); });
        info.dstAccelerationStructure=handle;

        Lifetime temp;
        auto scratch=buffer(temp,sizes.buildScratchSize+scratchAlignment,VK_BUFFER_USAGE_STORAGE_BUFFER_BIT
                                                                      | VK_BUFFER_USAGE_SHADER_DEVICE_ADDRESS_BIT);
        info.scratchData.deviceAddress=(scratch.address+scratchAlignment-1)&~VkDeviceAddress(scratchAlignment-1);
        std::vector<VkAccelerationStructureBuildRangeInfoKHR> ranges;
        for(auto n:counts) ranges.push_back({n,0,0,0});
        auto ptr=ranges.data();
        begin();
        buildAS(cmd,1,&info,&ptr);
        barrier(VK_ACCESS_ACCELERATION_STRUCTURE_WRITE_BIT_KHR,VK_ACCESS_ACCELERATION_STRUCTURE_READ_BIT_KHR);
        submit();
        return handle;
    }
    void upload(Scene& input,SkinMap& skin) {
        // All ages share the same seams, region labels and chart order. The
        // RGB vertex multiplier for the mapped face is white on disk. Reuse
        // its first channel on the GPU for the smoothed transmission field.
        if(!input.empty() && input.front().material==MappedSkin) {
            auto& mesh=input.front();
            const auto k=kafaKur(58);
            if(k.bolge.size()==mesh.vertices.size()) {
                const auto transmission=skinTransmission(k,mesh);
                for(size_t v=0;v<mesh.vertices.size();++v)
                    mesh.vertices[v].colour[0]=1-.5f*transmission[v];
            }
        }
        // Stable grouping lets secondary rays skip the clear optical cap without
        // changing primitive order, UV seams or the condensed triangle tube rings.
        auto mask=[](const Mesh& m){ return (m.material==Cornea ? 2 : m.material==Hair ? 4 : 1); };
        std::stable_sort(input.begin(),input.end(),[&](const Mesh& a,const Mesh& b){return mask(a)<mask(b);});
        std::vector<MeshInfo> meta;
        uint32_t nv=0,ni=0;
        for(auto& m:input) {
            meta.push_back({nv,ni,uint32_t(m.material),uint32_t(m.vertices.size())});
            nv+=uint32_t(m.vertices.size()); ni+=uint32_t(m.indices.size());
        }
        std::cout<<"Tracing "<<nv<<" vertices, "<<ni/3<<" triangles\n";
        const std::array<VkDeviceSize,3> bytes={sizeof(Vertex)*nv,sizeof(uint32_t)*ni,sizeof(MeshInfo)*meta.size()};
        for(int i=0;i<3;++i) arrays[i]=buffer(scene,bytes[i],inputUsage|VK_BUFFER_USAGE_STORAGE_BUFFER_BIT|VK_BUFFER_USAGE_TRANSFER_DST_BIT);
        if(!skin.width) {
            skin.width=skin.height=1;
            skin.albedo={255,255,255,128};
            skin.normal={128,128,255,8};
        }
        for(int i=0;i<2;++i) maps[i]=image(scene,skin.width,skin.height,
            i ? VK_FORMAT_R8G8B8A8_UNORM : VK_FORMAT_R8G8B8A8_SRGB,
            VK_IMAGE_USAGE_SAMPLED_BIT | VK_IMAGE_USAGE_TRANSFER_DST_BIT);
        caustic=image(scene,64,64,VK_FORMAT_R32G32B32A32_SFLOAT,
                       VK_IMAGE_USAGE_SAMPLED_BIT | VK_IMAGE_USAGE_TRANSFER_DST_BIT,16);
        {
            Lifetime temp;
            const auto focus=causticTable();
            VkDeviceSize size=std::max(*std::max_element(bytes.begin(),bytes.end()),VkDeviceSize(skin.albedo.size()));
            size=std::max(size,VkDeviceSize(focus.size()*sizeof(float)));
            auto staging=buffer(temp,size,VK_BUFFER_USAGE_TRANSFER_SRC_BIT,true);
            for(int i=0;i<3;++i) {
                if (i==2) std::memcpy(staging.mapped,meta.data(),bytes[i]);
                else for(size_t k=0;k<input.size();++k) {
                    auto& m=input[k];
                    if(i==0) {
                        std::memcpy(static_cast<Vertex*>(staging.mapped)+meta[k].vertex,m.vertices.data(),m.vertices.size()*sizeof(Vertex));
                        std::vector<Vertex>().swap(m.vertices);
                    } else {
                        std::memcpy(static_cast<uint32_t*>(staging.mapped)+meta[k].index,m.indices.data(),m.indices.size()*sizeof(uint32_t));
                    }
                }
                begin();
                VkBufferCopy region{0,0,bytes[i]};
                vkCmdCopyBuffer(cmd,staging.handle,arrays[i].handle,1,&region);
                barrier(VK_ACCESS_TRANSFER_WRITE_BIT,VK_ACCESS_SHADER_READ_BIT|VK_ACCESS_ACCELERATION_STRUCTURE_READ_BIT_KHR);
                submit();
            }
            auto texture=[&](Image& target,const void* data,size_t bytes,uint32_t depth=1) {
                std::memcpy(staging.mapped,data,bytes);
                begin();
                transition(target,VK_IMAGE_LAYOUT_UNDEFINED,VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL,0,VK_ACCESS_TRANSFER_WRITE_BIT);
                VkBufferImageCopy copy{};
                copy.imageSubresource={VK_IMAGE_ASPECT_COLOR_BIT,0,0,1};
                copy.imageExtent={target.width,target.height,depth};
                vkCmdCopyBufferToImage(cmd,staging.handle,target.handle,VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL,1,&copy);
                transition(target,VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL,VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL,
                           VK_ACCESS_TRANSFER_WRITE_BIT,VK_ACCESS_SHADER_READ_BIT);
                submit();
            };
            texture(maps[0],skin.albedo.data(),skin.albedo.size());
            texture(maps[1],skin.normal.data(),skin.normal.size());
            texture(caustic,focus.data(),focus.size()*sizeof(float),16);
            skin={};
        }
        std::vector<VkAccelerationStructureInstanceKHR> instances;
        for(uint32_t k=0;k<input.size();) {
            uint32_t first=k;
            std::vector<VkAccelerationStructureGeometryKHR> geometries;
            std::vector<uint32_t> counts;
            while(k<input.size() && mask(input[k])==mask(input[first])) {
                VkAccelerationStructureGeometryKHR geo{VK_STRUCTURE_TYPE_ACCELERATION_STRUCTURE_GEOMETRY_KHR};
                geo.geometryType=VK_GEOMETRY_TYPE_TRIANGLES_KHR;
                geo.flags=VK_GEOMETRY_OPAQUE_BIT_KHR;
                auto& t=geo.geometry.triangles;
                t.sType=VK_STRUCTURE_TYPE_ACCELERATION_STRUCTURE_GEOMETRY_TRIANGLES_DATA_KHR;
                t.vertexFormat=VK_FORMAT_R32G32B32_SFLOAT;
                t.vertexData.deviceAddress=arrays[0].address+meta[k].vertex*sizeof(Vertex);
                t.vertexStride=sizeof(Vertex);
                t.maxVertex=meta[k].numVertices-1;
                t.indexType=VK_INDEX_TYPE_UINT32;
                t.indexData.deviceAddress=arrays[1].address+meta[k].index*sizeof(uint32_t);
                geometries.push_back(geo);
                counts.push_back(uint32_t(input[k].indices.size()/3));
                ++k;
            }
            auto bottom=build(VK_ACCELERATION_STRUCTURE_TYPE_BOTTOM_LEVEL_KHR,geometries,counts);
            VkAccelerationStructureDeviceAddressInfoKHR addr{VK_STRUCTURE_TYPE_ACCELERATION_STRUCTURE_DEVICE_ADDRESS_INFO_KHR};
            addr.accelerationStructure=bottom;
            VkAccelerationStructureInstanceKHR inst{};
            for(int i=0;i<3;i++) inst.transform.matrix[i][i]=1;
            inst.instanceCustomIndex=first;
            inst.mask=mask(input[first]);
            inst.flags=VK_GEOMETRY_INSTANCE_TRIANGLE_FACING_CULL_DISABLE_BIT_KHR;
            inst.accelerationStructureReference=asAddress(device,&addr);
            instances.push_back(inst);
        }
        input.clear();
        Lifetime temp;
        auto inst=buffer(temp,instances.size()*sizeof(VkAccelerationStructureInstanceKHR),inputUsage,true);
        std::memcpy(inst.mapped,instances.data(),inst.size);
        VkAccelerationStructureGeometryKHR geo{VK_STRUCTURE_TYPE_ACCELERATION_STRUCTURE_GEOMETRY_KHR};
        geo.geometryType=VK_GEOMETRY_TYPE_INSTANCES_KHR;
        geo.geometry.instances.sType=VK_STRUCTURE_TYPE_ACCELERATION_STRUCTURE_GEOMETRY_INSTANCES_DATA_KHR;
        geo.geometry.instances.data.deviceAddress=inst.address;
        const uint32_t n=uint32_t(instances.size());
        top=build(VK_ACCELERATION_STRUCTURE_TYPE_TOP_LEVEL_KHR,{&geo,1},{&n,1});
    }

    VkPipeline pipeline(std::span<const uint32_t> shader) {
        VkShaderModuleCreateInfo si{VK_STRUCTURE_TYPE_SHADER_MODULE_CREATE_INFO};
        si.codeSize=shader.size_bytes();
        si.pCode=shader.data();
        VkShaderModule module{};
        VK_CHECK(vkCreateShaderModule(device,&si,nullptr,&module));
        VkComputePipelineCreateInfo ci{VK_STRUCTURE_TYPE_COMPUTE_PIPELINE_CREATE_INFO};
        ci.layout=layout;
        ci.stage.sType=VK_STRUCTURE_TYPE_PIPELINE_SHADER_STAGE_CREATE_INFO;
        ci.stage.stage=VK_SHADER_STAGE_COMPUTE_BIT;
        ci.stage.module=module;
        ci.stage.pName="main";
        VkPipeline p{};
        auto status=vkCreateComputePipelines(device,VK_NULL_HANDLE,1,&ci,nullptr,&p);
        vkDestroyShaderModule(device,module,nullptr);
        VK_CHECK(status);
        scene.release.emplace_back([this,p]{vkDestroyPipeline(device,p,nullptr);});
        return p;
    }
    void setup() {
        VkSamplerCreateInfo si{VK_STRUCTURE_TYPE_SAMPLER_CREATE_INFO};
        si.magFilter=si.minFilter=VK_FILTER_LINEAR;
        si.addressModeU=si.addressModeV=si.addressModeW=VK_SAMPLER_ADDRESS_MODE_CLAMP_TO_EDGE;
        VK_CHECK(vkCreateSampler(device,&si,nullptr,&sampler));
        scene.release.emplace_back([this]{vkDestroySampler(device,sampler,nullptr);});
        std::array<VkDescriptorSetLayoutBinding,13> bindings{};
        for(uint32_t i=0;i<bindings.size();i++) bindings[i]={i,descriptorType(i),1,VK_SHADER_STAGE_COMPUTE_BIT,nullptr};
        VkDescriptorSetLayoutCreateInfo setInfo{VK_STRUCTURE_TYPE_DESCRIPTOR_SET_LAYOUT_CREATE_INFO};
        setInfo.bindingCount=uint32_t(bindings.size());
        setInfo.pBindings=bindings.data();
        VkDescriptorSetLayout set{};
        VK_CHECK(vkCreateDescriptorSetLayout(device,&setInfo,nullptr,&set));
        scene.release.emplace_back([this,set]{vkDestroyDescriptorSetLayout(device,set,nullptr);});
        VkDescriptorPoolSize counts[]={{descriptorType(0),1},{descriptorType(1),3},{descriptorType(4),3},{descriptorType(6),6}};
        VkDescriptorPoolCreateInfo poolInfo{VK_STRUCTURE_TYPE_DESCRIPTOR_POOL_CREATE_INFO};
        poolInfo.maxSets=1; poolInfo.poolSizeCount=uint32_t(std::size(counts)); poolInfo.pPoolSizes=counts;
        VkDescriptorPool pool{};
        VK_CHECK(vkCreateDescriptorPool(device,&poolInfo,nullptr,&pool));
        scene.release.emplace_back([this,pool]{vkDestroyDescriptorPool(device,pool,nullptr);});
        VkDescriptorSetAllocateInfo da{VK_STRUCTURE_TYPE_DESCRIPTOR_SET_ALLOCATE_INFO};
        da.descriptorPool=pool; da.descriptorSetCount=1; da.pSetLayouts=&set;
        VK_CHECK(vkAllocateDescriptorSets(device,&da,&descriptors));
        VkPushConstantRange range{VK_SHADER_STAGE_COMPUTE_BIT,0,sizeof(Params)};
        VkPipelineLayoutCreateInfo li{VK_STRUCTURE_TYPE_PIPELINE_LAYOUT_CREATE_INFO};
        li.setLayoutCount=1; li.pSetLayouts=&set;
        li.pushConstantRangeCount=1; li.pPushConstantRanges=&range;
        VK_CHECK(vkCreatePipelineLayout(device,&li,nullptr,&layout));
        scene.release.emplace_back([this]{vkDestroyPipelineLayout(device,layout,nullptr);});
        trace=pipeline(traceCode);
        post=pipeline(postCode);
    }
    void resize(uint32_t w,uint32_t h) {
        targets.clear();
        if(!w || !h || w>properties.limits.maxImageDimension2D || h>properties.limits.maxImageDimension2D)
            throw std::runtime_error("Invalid image dimensions");
        for(uint32_t i=0;i<outputs.size();i++) {
            outputs[i]=image(targets,w,h,i==4 ? VK_FORMAT_R8G8B8A8_UNORM : VK_FORMAT_R32G32B32A32_SFLOAT,
                           VK_IMAGE_USAGE_STORAGE_BIT | (i==4 ? VK_IMAGE_USAGE_TRANSFER_SRC_BIT : 0));
        }
        readback=buffer(targets,VkDeviceSize(4)*w*h,VK_BUFFER_USAGE_TRANSFER_DST_BIT,true);
        begin();
        for(auto& im:outputs) transition(im,VK_IMAGE_LAYOUT_UNDEFINED,VK_IMAGE_LAYOUT_GENERAL,0,
                                         VK_ACCESS_SHADER_READ_BIT|VK_ACCESS_SHADER_WRITE_BIT);
        submit();
        VkWriteDescriptorSetAccelerationStructureKHR as{VK_STRUCTURE_TYPE_WRITE_DESCRIPTOR_SET_ACCELERATION_STRUCTURE_KHR};
        as.accelerationStructureCount=1; as.pAccelerationStructures=&top;
        for(uint32_t i=0;i<13;++i) {
            VkWriteDescriptorSet write{VK_STRUCTURE_TYPE_WRITE_DESCRIPTOR_SET};
            write.dstSet=descriptors; write.dstBinding=i;
            write.descriptorCount=1; write.descriptorType=descriptorType(i);
            VkDescriptorBufferInfo b{};
            VkDescriptorImageInfo im{};
            if(i==0) write.pNext=&as;
            else if(i<4) {
                b={arrays[i-1].handle,0,arrays[i-1].size};
                write.pBufferInfo=&b;
            } else {
                if(i<6 || i==12)
                    im={sampler,i==12 ? caustic.view : maps[i-4].view,VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL};
                else im={VK_NULL_HANDLE,outputs[i-6].view,VK_IMAGE_LAYOUT_GENERAL};
                write.pImageInfo=&im;
            }
            vkUpdateDescriptorSets(device,1,&write,0,nullptr);
        }
    }
    std::span<const uint8_t> render(const Camera& c,uint32_t w,uint32_t h,uint32_t start,uint32_t n) {
        if(!n || (start && (c!=camera || start!=nextSample || outputs[0].width!=w || outputs[0].height!=h)))
            throw std::invalid_argument("A change of camera, size or sample sequence requires restart at sample zero");
        if(outputs[0].width!=w || outputs[0].height!=h) resize(w,h);
        camera=c;
        Params params=project(c,w,h);
        auto dispatch=[&](int mip=0){
            vkCmdPushConstants(cmd,layout,VK_SHADER_STAGE_COMPUTE_BIT,0,sizeof(params),&params);
            vkCmdDispatch(cmd,(std::max(1u,w>>mip)+7)/8,(std::max(1u,h>>mip)+7)/8,1);
            barrier(VK_ACCESS_SHADER_WRITE_BIT,VK_ACCESS_SHADER_READ_BIT|VK_ACCESS_SHADER_WRITE_BIT,
                    VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT,VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT);
        };
        // Keep queue submissions short enough for WDDM timeout detection even at 4K.
        uint32_t batch=std::clamp(12000000u/(w*h),1u,16u);
        for(uint32_t i=0;i<n;++i) {
            if(i%batch==0) {
                begin();
                vkCmdBindDescriptorSets(cmd,VK_PIPELINE_BIND_POINT_COMPUTE,layout,0,1,&descriptors,0,nullptr);
                vkCmdBindPipeline(cmd,VK_PIPELINE_BIND_POINT_COMPUTE,trace);
            }
            params.frame[0]=start+i;
            dispatch();
            if(i+1<n && (i+1)%batch==0) submit();
        }
        vkCmdBindPipeline(cmd,VK_PIPELINE_BIND_POINT_COMPUTE,post);
        for(int p=0;p<=22;p++) {
            params.frame[3]=p;
            dispatch(p<12 || p==22 ? 0 : std::min(p-11,22-p));
        }
        auto& out=outputs[4];
        transition(out,VK_IMAGE_LAYOUT_GENERAL,VK_IMAGE_LAYOUT_TRANSFER_SRC_OPTIMAL,
                   VK_ACCESS_SHADER_WRITE_BIT,VK_ACCESS_TRANSFER_READ_BIT);
        VkBufferImageCopy copy{};
        copy.imageSubresource={VK_IMAGE_ASPECT_COLOR_BIT,0,0,1};
        copy.imageExtent={w,h,1};
        vkCmdCopyImageToBuffer(cmd,out.handle,VK_IMAGE_LAYOUT_TRANSFER_SRC_OPTIMAL,readback.handle,1,&copy);
        transition(out,VK_IMAGE_LAYOUT_TRANSFER_SRC_OPTIMAL,VK_IMAGE_LAYOUT_GENERAL,
                   VK_ACCESS_TRANSFER_READ_BIT,VK_ACCESS_SHADER_WRITE_BIT);
        barrier(VK_ACCESS_TRANSFER_WRITE_BIT,VK_ACCESS_HOST_READ_BIT,VK_PIPELINE_STAGE_TRANSFER_BIT,VK_PIPELINE_STAGE_HOST_BIT);
        submit();
        nextSample=start+n;
        return {static_cast<const uint8_t*>(readback.mapped),size_t(readback.size)};
    }
};

Renderer::Renderer(Scene&& scene,SkinMap&& skin):state(std::make_unique<State>(scene,skin)) {}
Renderer::~Renderer()=default;
std::span<const uint8_t> Renderer::render(const Camera& c,uint32_t w,uint32_t h,uint32_t start,uint32_t n) {
    return state->render(c,w,h,start,n);
}
} // namespace nobody::viewer
