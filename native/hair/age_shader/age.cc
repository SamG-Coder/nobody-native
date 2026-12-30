#include "age.hpp"
#include "head/head.hpp"
#include "hair_age_shader.hpp"

#include <vulkan/vulkan.h>
#include <array>
#include <bit>
#include <cstring>
#include <stdexcept>
#include <string>

namespace nobody::hair {
namespace {

using Words = std::vector<uint32_t>;
void check(VkResult result, const char* operation) {
    if(result!=VK_SUCCESS)
        throw std::runtime_error(std::string("Vulkan hair pass: ")+operation+
                                 " failed ("+std::to_string(int(result))+")");
}

struct Buffer {
    VkBuffer handle{};
    VkDeviceMemory memory{};
    VkDeviceSize bytes{};
};

// The age and arc kernels share the same five binding slots, dispatch size
// and readback path. The arc kernel needs only the uniform, input and output.
class HairPass {
    VkInstance instance{};
    VkPhysicalDevice physical{};
    VkDevice device{};
    VkQueue queue{};
    uint32_t family{};
    VkPhysicalDeviceMemoryProperties heaps{};
    std::array<Buffer,5> buffers{};
    VkDescriptorSetLayout bindings{};
    VkPipelineLayout layout{};
    VkDescriptorPool pool{};
    VkShaderModule module{};
    VkPipeline pipeline{};
    VkCommandPool commands{};
    VkFence fence{};

    void init(size_t storageBytes,uint32_t groups) {
        VkApplicationInfo app{VK_STRUCTURE_TYPE_APPLICATION_INFO};
        app.pApplicationName="Nobody hair";
        app.apiVersion=VK_API_VERSION_1_1;
        VkInstanceCreateInfo info{VK_STRUCTURE_TYPE_INSTANCE_CREATE_INFO};
        info.pApplicationInfo=&app;
        check(vkCreateInstance(&info,nullptr,&instance),"create instance");
        uint32_t count=0;
        check(vkEnumeratePhysicalDevices(instance,&count,nullptr),"count physical devices");
        std::vector<VkPhysicalDevice> adapters(count);
        check(vkEnumeratePhysicalDevices(instance,&count,adapters.data()),"enumerate physical devices");
        int best=-1;
        for(auto adapter:adapters) {
            VkPhysicalDeviceProperties properties{};
            vkGetPhysicalDeviceProperties(adapter,&properties);
            if(properties.apiVersion<VK_API_VERSION_1_1 ||
               properties.limits.maxStorageBufferRange<storageBytes ||
               properties.limits.maxComputeWorkGroupCount[0]<groups) continue;
            const int rank=properties.deviceType==VK_PHYSICAL_DEVICE_TYPE_DISCRETE_GPU?2:
                           properties.deviceType==VK_PHYSICAL_DEVICE_TYPE_INTEGRATED_GPU?1:0;
            if(rank<=best) continue;
            uint32_t n=0;
            vkGetPhysicalDeviceQueueFamilyProperties(adapter,&n,nullptr);
            std::vector<VkQueueFamilyProperties> families(n);
            vkGetPhysicalDeviceQueueFamilyProperties(adapter,&n,families.data());
            for(uint32_t i=0;i<n;++i) if(families[i].queueFlags&VK_QUEUE_COMPUTE_BIT) {
                best=rank;
                physical=adapter;
                family=i;
                break;
            }
        }
        if(!physical) throw std::runtime_error("No Vulkan 1.1 compute device fits the hair buffers");
        const float priority=1;
        VkDeviceQueueCreateInfo q{VK_STRUCTURE_TYPE_DEVICE_QUEUE_CREATE_INFO};
        q.queueFamilyIndex=family;
        q.queueCount=1;
        q.pQueuePriorities=&priority;
        VkDeviceCreateInfo d{VK_STRUCTURE_TYPE_DEVICE_CREATE_INFO};
        d.queueCreateInfoCount=1;
        d.pQueueCreateInfos=&q;
        check(vkCreateDevice(physical,&d,nullptr,&device),"create device");
        vkGetDeviceQueue(device,family,0,&queue);
        vkGetPhysicalDeviceMemoryProperties(physical,&heaps);
    }

    // Each input is written once. Coherent host buffers are also directly
    // readable after the compute-to-host barrier and fence.
    void bind(uint32_t i,size_t bytes,const void* source) {
        auto& buffer=buffers[i];
        buffer.bytes=bytes;
        VkBufferCreateInfo desc{VK_STRUCTURE_TYPE_BUFFER_CREATE_INFO};
        desc.size=bytes;
        desc.usage=i?VK_BUFFER_USAGE_STORAGE_BUFFER_BIT:VK_BUFFER_USAGE_UNIFORM_BUFFER_BIT;
        check(vkCreateBuffer(device,&desc,nullptr,&buffer.handle),"create buffer");
        VkMemoryRequirements req{};
        vkGetBufferMemoryRequirements(device,buffer.handle,&req);
        VkMemoryAllocateInfo alloc{VK_STRUCTURE_TYPE_MEMORY_ALLOCATE_INFO};
        alloc.allocationSize=req.size;
        constexpr auto required=VK_MEMORY_PROPERTY_HOST_VISIBLE_BIT|VK_MEMORY_PROPERTY_HOST_COHERENT_BIT;
        int best=-1;
        for(uint32_t j=0;j<heaps.memoryTypeCount;++j) {
            const auto flags=heaps.memoryTypes[j].propertyFlags;
            if(!(req.memoryTypeBits&(1u<<j)) || (flags&required)!=required) continue;
            const int rank=bool(flags&VK_MEMORY_PROPERTY_HOST_CACHED_BIT);
            if(rank>best) {alloc.memoryTypeIndex=j; best=rank;}
        }
        if(best<0) throw std::runtime_error("Hair strand buffer has no coherent host memory type");
        check(vkAllocateMemory(device,&alloc,nullptr,&buffer.memory),"allocate memory");
        check(vkBindBufferMemory(device,buffer.handle,buffer.memory,0),"bind buffer memory");
        if(source) {
            void* dst=nullptr;
            check(vkMapMemory(device,buffer.memory,0,bytes,0,&dst),"map input");
            std::memcpy(dst,source,bytes);
            vkUnmapMemory(device,buffer.memory);
        }
    }

    VkDescriptorSet descriptors() {
        std::array<VkDescriptorSetLayoutBinding,5> items{};
        for(uint32_t i=0;i<items.size();++i)
            items[i]={i,i?VK_DESCRIPTOR_TYPE_STORAGE_BUFFER:VK_DESCRIPTOR_TYPE_UNIFORM_BUFFER,
                      1,VK_SHADER_STAGE_COMPUTE_BIT,nullptr};
        VkDescriptorSetLayoutCreateInfo dl{VK_STRUCTURE_TYPE_DESCRIPTOR_SET_LAYOUT_CREATE_INFO};
        dl.bindingCount=uint32_t(items.size());
        dl.pBindings=items.data();
        check(vkCreateDescriptorSetLayout(device,&dl,nullptr,&bindings),"create descriptor layout");
        VkPipelineLayoutCreateInfo pl{VK_STRUCTURE_TYPE_PIPELINE_LAYOUT_CREATE_INFO};
        pl.setLayoutCount=1;
        pl.pSetLayouts=&bindings;
        check(vkCreatePipelineLayout(device,&pl,nullptr,&layout),"create pipeline layout");
        const VkDescriptorPoolSize sizes[]={{VK_DESCRIPTOR_TYPE_UNIFORM_BUFFER,1},
                                            {VK_DESCRIPTOR_TYPE_STORAGE_BUFFER,4}};
        VkDescriptorPoolCreateInfo dp{VK_STRUCTURE_TYPE_DESCRIPTOR_POOL_CREATE_INFO};
        dp.maxSets=1;
        dp.poolSizeCount=2;
        dp.pPoolSizes=sizes;
        check(vkCreateDescriptorPool(device,&dp,nullptr,&pool),"create descriptor pool");
        VkDescriptorSetAllocateInfo ds{VK_STRUCTURE_TYPE_DESCRIPTOR_SET_ALLOCATE_INFO};
        ds.descriptorPool=pool;
        ds.descriptorSetCount=1;
        ds.pSetLayouts=&bindings;
        VkDescriptorSet set{};
        check(vkAllocateDescriptorSets(device,&ds,&set),"allocate descriptor set");
        std::array<VkDescriptorBufferInfo,5> info{};
        std::array<VkWriteDescriptorSet,5> writes{};
        uint32_t used=0;
        for(uint32_t i=0;i<items.size();++i) {
            if(!buffers[i].handle) continue;
            info[i]={buffers[i].handle,0,buffers[i].bytes};
            auto& w=writes[used++];
            w.sType=VK_STRUCTURE_TYPE_WRITE_DESCRIPTOR_SET;
            w.dstSet=set;
            w.dstBinding=i;
            w.descriptorType=items[i].descriptorType;
            w.descriptorCount=1;
            w.pBufferInfo=&info[i];
        }
        vkUpdateDescriptorSets(device,used,writes.data(),0,nullptr);
        return set;
    }

    void dispatch(uint32_t groups,std::span<const uint32_t> code,const char* entry) {
        auto set=descriptors();
        VkShaderModuleCreateInfo sm{VK_STRUCTURE_TYPE_SHADER_MODULE_CREATE_INFO};
        sm.codeSize=code.size_bytes();
        sm.pCode=code.data();
        check(vkCreateShaderModule(device,&sm,nullptr,&module),"create shader");
        VkComputePipelineCreateInfo cp{VK_STRUCTURE_TYPE_COMPUTE_PIPELINE_CREATE_INFO};
        cp.layout=layout;
        cp.stage.sType=VK_STRUCTURE_TYPE_PIPELINE_SHADER_STAGE_CREATE_INFO;
        cp.stage.stage=VK_SHADER_STAGE_COMPUTE_BIT;
        cp.stage.module=module;
        cp.stage.pName=entry;
        check(vkCreateComputePipelines(device,VK_NULL_HANDLE,1,&cp,nullptr,&pipeline),"create pipeline");
        VkCommandPoolCreateInfo pc{VK_STRUCTURE_TYPE_COMMAND_POOL_CREATE_INFO};
        pc.queueFamilyIndex=family;
        pc.flags=VK_COMMAND_POOL_CREATE_TRANSIENT_BIT;
        check(vkCreateCommandPool(device,&pc,nullptr,&commands),"create command pool");
        VkCommandBufferAllocateInfo ac{VK_STRUCTURE_TYPE_COMMAND_BUFFER_ALLOCATE_INFO};
        ac.commandPool=commands;
        ac.level=VK_COMMAND_BUFFER_LEVEL_PRIMARY;
        ac.commandBufferCount=1;
        VkCommandBuffer cmd{};
        check(vkAllocateCommandBuffers(device,&ac,&cmd),"allocate command buffer");
        VkCommandBufferBeginInfo begin{VK_STRUCTURE_TYPE_COMMAND_BUFFER_BEGIN_INFO};
        begin.flags=VK_COMMAND_BUFFER_USAGE_ONE_TIME_SUBMIT_BIT;
        check(vkBeginCommandBuffer(cmd,&begin),"begin command buffer");
        vkCmdBindPipeline(cmd,VK_PIPELINE_BIND_POINT_COMPUTE,pipeline);
        vkCmdBindDescriptorSets(cmd,VK_PIPELINE_BIND_POINT_COMPUTE,layout,0,1,&set,0,nullptr);
        vkCmdDispatch(cmd,groups,1,1);
        VkMemoryBarrier barrier{VK_STRUCTURE_TYPE_MEMORY_BARRIER};
        barrier.srcAccessMask=VK_ACCESS_SHADER_WRITE_BIT;
        barrier.dstAccessMask=VK_ACCESS_HOST_READ_BIT;
        vkCmdPipelineBarrier(cmd,VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT,VK_PIPELINE_STAGE_HOST_BIT,
                             0,1,&barrier,0,nullptr,0,nullptr);
        check(vkEndCommandBuffer(cmd),"end command buffer");
        VkFenceCreateInfo fc{VK_STRUCTURE_TYPE_FENCE_CREATE_INFO};
        check(vkCreateFence(device,&fc,nullptr,&fence),"create fence");
        VkSubmitInfo submit{VK_STRUCTURE_TYPE_SUBMIT_INFO};
        submit.commandBufferCount=1;
        submit.pCommandBuffers=&cmd;
        check(vkQueueSubmit(queue,1,&submit,fence),"submit");
        check(vkWaitForFences(device,1,&fence,VK_TRUE,UINT64_MAX),"wait");
    }

    void readback(void* destination) {
        const auto& out=buffers[4];
        void* data=nullptr;
        check(vkMapMemory(device,out.memory,0,out.bytes,0,&data),"map output");
        std::memcpy(destination,data,size_t(out.bytes));
        vkUnmapMemory(device,out.memory);
    }

public:
    HairPass()=default;
    HairPass(const HairPass&)=delete;
    HairPass& operator=(const HairPass&)=delete;
    ~HairPass() {
        if(device) {
            if(fence) {
                vkDeviceWaitIdle(device);
                vkDestroyFence(device,fence,nullptr);
            }
            vkDestroyCommandPool(device,commands,nullptr);
            vkDestroyPipeline(device,pipeline,nullptr);
            vkDestroyShaderModule(device,module,nullptr);
            vkDestroyDescriptorPool(device,pool,nullptr);
            vkDestroyPipelineLayout(device,layout,nullptr);
            vkDestroyDescriptorSetLayout(device,bindings,nullptr);
            for(const auto& b:buffers) {
                vkDestroyBuffer(device,b.handle,nullptr);
                vkFreeMemory(device,b.memory,nullptr);
            }
            vkDestroyDevice(device,nullptr);
        }
        if(instance) vkDestroyInstance(instance,nullptr);
    }

    Words run(const std::array<uint32_t,8>& params,const Words& source,const Kafa& k) {
        const uint32_t groups=(params[6]+63u)/64u;
        const auto bytes=source.size()*sizeof(uint32_t);
        const auto tri=k.ucgen.size()*sizeof(uint32_t);
        const auto xyz=k.konum.size()*sizeof(float);
        init(std::max({bytes,tri,xyz}),groups);
        bind(0,32,params.data());
        bind(1,bytes,source.data());
        bind(2,tri,k.ucgen.data());
        bind(3,xyz,k.konum.data());
        bind(4,bytes,nullptr);
        dispatch(groups,gpu::yasUygula,"yasUygula");
        Words result(source.size());
        readback(result.data());
        return result;
    }

    void arcs(std::span<const float> angles,std::array<float,2>* output) {
        static_assert(sizeof(std::array<float,2>)==2*sizeof(float));
        const std::array<uint32_t,4> metadata{uint32_t(angles.size()),0,0,0};
        const auto groups=(metadata[0]+63u)/64u;
        const auto bytes=angles.size_bytes();
        init(2*bytes,groups);
        bind(0,16,metadata.data());
        bind(1,bytes,angles.data());
        bind(4,2*bytes,nullptr);
        dispatch(groups,gpu::arcSinCos,"arcSinCos");
        readback(output);
    }
};
}

std::vector<std::array<float,2>> arcSinCos(std::span<const float> angles) {
    // In kil.wgsl these values are divided by the curvature. Small differences
    // in host sin/cos then shift low-curvature strands appreciably.
    std::vector<std::array<float,2>> result(angles.size());
    constexpr size_t maxBatch=65535*64; // Guaranteed Vulkan X workgroup count.
    for(size_t start=0;start<angles.size();start+=maxBatch)
        HairPass().arcs(angles.subspan(start,std::min(maxBatch,angles.size()-start)),result.data()+start);
    return result;
}

Words yasTeller(const Kafa& raw58,const Teller& t,int oldCount,double age) {
    if(oldCount<0 || t.kok.sayi<oldCount || t.tel.size()!=size_t(t.kok.sayi)*KELIME)
        throw std::invalid_argument("Hair age pass expects packed base and supplemental strands");
    if(!std::isfinite(age)||age<8||age>90)
        throw std::invalid_argument("Hair age outside 8 to 90");
    // The reference bypasses the compute pass at age 58. Only the original
    // rows are drawn at that age; the caller owns the active strand count.
    if(age==58 || t.tel.empty()) return t.tel;
    if(raw58.ucgen.empty()||raw58.konum.empty()||raw58.ucgen.size()%3||raw58.konum.size()%3)
        throw std::invalid_argument("Hair age pass expects a triangulated reference head");
    uint32_t youngScalp=0;
    const uint32_t count=uint32_t(t.kok.sayi), base=uint32_t(oldCount);
    while(base+youngScalp<count && (t.tel[size_t(base+youngScalp)*KELIME+7]&255)==0) ++youngScalp;
    const auto weights=head::agirlik(age);
    std::array<uint32_t,8> params{};
    for(int i=0;i<4;++i) params[i]=std::bit_cast<uint32_t>(float(weights[i]));
    params[4]=std::bit_cast<uint32_t>(float(age));
    params[5]=base;
    params[6]=count;
    params[7]=youngScalp;
    return HairPass().run(params,t.tel,raw58);
}
}
