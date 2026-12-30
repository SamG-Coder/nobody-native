#pragma once
#include <vulkan/vulkan.h>
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstring>
#include <functional>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace nobody::viewer {
#define VK_CHECK(command) do { auto result = (command); if (result != VK_SUCCESS) \
    throw std::runtime_error(#command " failed: " + std::to_string(result)); } while (false)

// Objects in a lifetime are released in reverse dependency order after the
// corresponding work is complete. Separate lifetimes for uploads, resize and scene.
struct Lifetime {
    std::vector<std::function<void()>> release;
    void clear() noexcept {
        for(auto it=release.rbegin(); it!=release.rend(); ++it) (*it)();
        release.clear();
    }
    ~Lifetime() { clear(); }
    Lifetime() = default;
    Lifetime(const Lifetime&) = delete;
};

struct Buffer {
    VkBuffer handle{};
    VkDeviceSize size{};
    VkDeviceAddress address{};
    void* mapped{};
};
struct Image {
    VkImage handle{};
    VkImageView view{};
    uint32_t width{}, height{};
};

class GPU {
protected:
    Lifetime context;
    VkInstance instance{};
    VkPhysicalDevice physical{};
    VkPhysicalDeviceProperties properties{};
    VkPhysicalDeviceMemoryProperties memory{};
    VkDevice device{};
    VkQueue queue{};
    VkCommandBuffer cmd{};
    uint32_t scratchAlignment{};
    PFN_vkGetAccelerationStructureBuildSizesKHR getSizes{};
    PFN_vkCreateAccelerationStructureKHR createAS{};
    PFN_vkDestroyAccelerationStructureKHR destroyAS{};
    PFN_vkCmdBuildAccelerationStructuresKHR buildAS{};
    PFN_vkGetAccelerationStructureDeviceAddressKHR asAddress{};
    void submit() {
        VK_CHECK(vkEndCommandBuffer(cmd));
        VkSubmitInfo submit{VK_STRUCTURE_TYPE_SUBMIT_INFO};
        submit.commandBufferCount=1;
        submit.pCommandBuffers=&cmd;
        VK_CHECK(vkQueueSubmit(queue,1,&submit,VK_NULL_HANDLE));
        VK_CHECK(vkQueueWaitIdle(queue));
    }
    void begin() {
        VkCommandBufferBeginInfo info{VK_STRUCTURE_TYPE_COMMAND_BUFFER_BEGIN_INFO};
        info.flags=VK_COMMAND_BUFFER_USAGE_ONE_TIME_SUBMIT_BIT;
        VK_CHECK(vkBeginCommandBuffer(cmd,&info));
    }
    uint32_t memoryType(uint32_t bits,VkMemoryPropertyFlags flags) const {
        for(uint32_t i=0; i<memory.memoryTypeCount; ++i)
            if((bits & (1u<<i)) && (memory.memoryTypes[i].propertyFlags & flags)==flags) return i;
        throw std::runtime_error("No Vulkan memory type with required properties");
    }
    VkDeviceMemory allocate(const VkMemoryRequirements& req, bool host, bool addressed) const {
        VkMemoryAllocateFlagsInfo flags{VK_STRUCTURE_TYPE_MEMORY_ALLOCATE_FLAGS_INFO};
        flags.flags=VK_MEMORY_ALLOCATE_DEVICE_ADDRESS_BIT;
        VkMemoryAllocateInfo info{VK_STRUCTURE_TYPE_MEMORY_ALLOCATE_INFO};
        if (addressed) info.pNext=&flags;
        info.allocationSize=req.size;
        info.memoryTypeIndex=memoryType(req.memoryTypeBits,host ?
            VK_MEMORY_PROPERTY_HOST_VISIBLE_BIT|VK_MEMORY_PROPERTY_HOST_COHERENT_BIT :
            VK_MEMORY_PROPERTY_DEVICE_LOCAL_BIT);
        VkDeviceMemory resultMemory{};
        VK_CHECK(vkAllocateMemory(device,&info,nullptr,&resultMemory));
        return resultMemory;
    }
    Buffer buffer(Lifetime& owner, VkDeviceSize size, VkBufferUsageFlags usage, bool host=false) const {
        if((usage & VK_BUFFER_USAGE_STORAGE_BUFFER_BIT) && size>properties.limits.maxStorageBufferRange)
            throw std::runtime_error("Scene buffer exceeds device maxStorageBufferRange");
        Buffer b{};
        b.size=size;
        VkBufferCreateInfo desc{VK_STRUCTURE_TYPE_BUFFER_CREATE_INFO};
        desc.size=size; desc.usage=usage;
        VK_CHECK(vkCreateBuffer(device,&desc,nullptr,&b.handle));
        VkMemoryRequirements req;
        vkGetBufferMemoryRequirements(device,b.handle,&req);
        bool addressed=(usage & VK_BUFFER_USAGE_SHADER_DEVICE_ADDRESS_BIT)!=0;
        VkDeviceMemory mem{};
        try { mem=allocate(req,host,addressed); }
        catch(...) { vkDestroyBuffer(device,b.handle,nullptr); throw; }
        owner.release.emplace_back([this,mem,h=b.handle]{
            vkDestroyBuffer(device,h,nullptr); vkFreeMemory(device,mem,nullptr);
        });
        VK_CHECK(vkBindBufferMemory(device,b.handle,mem,0));
        if(host) VK_CHECK(vkMapMemory(device,mem,0,size,0,&b.mapped));
        if(addressed) {
            VkBufferDeviceAddressInfo info{VK_STRUCTURE_TYPE_BUFFER_DEVICE_ADDRESS_INFO};
            info.buffer=b.handle;
            b.address=vkGetBufferDeviceAddress(device,&info);
        }
        return b;
    }
    Image image(Lifetime& owner,uint32_t w,uint32_t h,VkFormat fmt,VkImageUsageFlags usage,uint32_t depth=1) const {
        Image out{};
        VkImageCreateInfo info{VK_STRUCTURE_TYPE_IMAGE_CREATE_INFO};
        info.imageType=depth==1 ? VK_IMAGE_TYPE_2D : VK_IMAGE_TYPE_3D;
        info.extent={w,h,depth}; info.mipLevels=1; info.arrayLayers=1;
        info.format=fmt; info.samples=VK_SAMPLE_COUNT_1_BIT; info.usage=usage;
        VK_CHECK(vkCreateImage(device,&info,nullptr,&out.handle));
        VkMemoryRequirements req;
        vkGetImageMemoryRequirements(device,out.handle,&req);
        VkDeviceMemory mem{};
        try { mem=allocate(req,false,false); }
        catch(...) { vkDestroyImage(device,out.handle,nullptr); throw; }
        owner.release.emplace_back([this,mem,h=out.handle]{
            vkDestroyImage(device,h,nullptr); vkFreeMemory(device,mem,nullptr);
        });
        VK_CHECK(vkBindImageMemory(device,out.handle,mem,0));
        VkImageViewCreateInfo view{VK_STRUCTURE_TYPE_IMAGE_VIEW_CREATE_INFO};
        view.image=out.handle; view.viewType=depth==1 ? VK_IMAGE_VIEW_TYPE_2D : VK_IMAGE_VIEW_TYPE_3D; view.format=fmt;
        view.subresourceRange={VK_IMAGE_ASPECT_COLOR_BIT,0,1,0,1};
        VK_CHECK(vkCreateImageView(device,&view,nullptr,&out.view));
        owner.release.emplace_back([this,v=out.view]{vkDestroyImageView(device,v,nullptr);});
        out.width=w; out.height=h;
        return out;
    }
    void transition(const Image& im,VkImageLayout from,VkImageLayout to,
                    VkAccessFlags src,VkAccessFlags dst) const {
        VkImageMemoryBarrier b{VK_STRUCTURE_TYPE_IMAGE_MEMORY_BARRIER};
        b.srcAccessMask=src;
        b.dstAccessMask=dst;
        b.oldLayout=from;
        b.newLayout=to;
        b.srcQueueFamilyIndex=b.dstQueueFamilyIndex=VK_QUEUE_FAMILY_IGNORED;
        b.image=im.handle;
        b.subresourceRange={VK_IMAGE_ASPECT_COLOR_BIT,0,1,0,1};
        vkCmdPipelineBarrier(cmd,VK_PIPELINE_STAGE_ALL_COMMANDS_BIT,VK_PIPELINE_STAGE_ALL_COMMANDS_BIT,
                             0,0,nullptr,0,nullptr,1,&b);
    }
    void barrier(VkAccessFlags src, VkAccessFlags dst, VkPipelineStageFlags before=VK_PIPELINE_STAGE_ALL_COMMANDS_BIT,
                 VkPipelineStageFlags after=VK_PIPELINE_STAGE_ALL_COMMANDS_BIT) const {
        VkMemoryBarrier b{VK_STRUCTURE_TYPE_MEMORY_BARRIER};
        b.srcAccessMask=src; b.dstAccessMask=dst;
        vkCmdPipelineBarrier(cmd,before,after,0,1,&b,0,nullptr,0,nullptr);
    }
    GPU();
};

inline GPU::GPU() {
    VkApplicationInfo app{VK_STRUCTURE_TYPE_APPLICATION_INFO};
    app.pApplicationName="Nobody";
    app.apiVersion=VK_API_VERSION_1_2;
    VkInstanceCreateInfo instanceInfo{VK_STRUCTURE_TYPE_INSTANCE_CREATE_INFO};
    instanceInfo.pApplicationInfo=&app;
    VK_CHECK(vkCreateInstance(&instanceInfo,nullptr,&instance));
    context.release.emplace_back([this]{vkDestroyInstance(instance,nullptr);});
    uint32_t count=0;
    VK_CHECK(vkEnumeratePhysicalDevices(instance,&count,nullptr));
    std::vector<VkPhysicalDevice> devices(count);
    VK_CHECK(vkEnumeratePhysicalDevices(instance,&count,devices.data()));
    constexpr const char* required[]={
        VK_KHR_ACCELERATION_STRUCTURE_EXTENSION_NAME, VK_KHR_DEFERRED_HOST_OPERATIONS_EXTENSION_NAME,
        VK_KHR_RAY_QUERY_EXTENSION_NAME
    };
    VkPhysicalDeviceRayQueryFeaturesKHR ray{VK_STRUCTURE_TYPE_PHYSICAL_DEVICE_RAY_QUERY_FEATURES_KHR};
    VkPhysicalDeviceAccelerationStructureFeaturesKHR accel{VK_STRUCTURE_TYPE_PHYSICAL_DEVICE_ACCELERATION_STRUCTURE_FEATURES_KHR,&ray};
    VkPhysicalDeviceBufferDeviceAddressFeatures bda{VK_STRUCTURE_TYPE_PHYSICAL_DEVICE_BUFFER_DEVICE_ADDRESS_FEATURES,&accel};
    uint32_t family=0;
    for(auto candidate:devices) {
        VkPhysicalDeviceProperties props;
        vkGetPhysicalDeviceProperties(candidate,&props);
        if(props.apiVersion < VK_API_VERSION_1_2 || props.limits.maxPerStageDescriptorStorageImages<6) continue;
        uint32_t n=0;
        VK_CHECK(vkEnumerateDeviceExtensionProperties(candidate,nullptr,&n,nullptr));
        std::vector<VkExtensionProperties> extensions(n);
        VK_CHECK(vkEnumerateDeviceExtensionProperties(candidate,nullptr,&n,extensions.data()));
        if(!std::all_of(std::begin(required),std::end(required),[&](const char* ext){
            return std::any_of(extensions.begin(),extensions.end(),[&](auto& e){return std::strcmp(ext,e.extensionName)==0;});
        })) continue;
        VkPhysicalDeviceFeatures2 enabled{VK_STRUCTURE_TYPE_PHYSICAL_DEVICE_FEATURES_2,&bda};
        vkGetPhysicalDeviceFeatures2(candidate,&enabled);
        if(!bda.bufferDeviceAddress || !ray.rayQuery || !accel.accelerationStructure) continue;
        vkGetPhysicalDeviceQueueFamilyProperties(candidate,&n,nullptr);
        std::vector<VkQueueFamilyProperties> families(n);
        vkGetPhysicalDeviceQueueFamilyProperties(candidate,&n,families.data());
        for(uint32_t i=0;i<n;++i) if(families[i].queueFlags & VK_QUEUE_COMPUTE_BIT){
            if(!physical || props.deviceType==VK_PHYSICAL_DEVICE_TYPE_DISCRETE_GPU){
                physical=candidate; family=i; properties=props;
            }
            break;
        }
    }
    if(!physical) throw std::runtime_error("Nobody requires a Vulkan 1.2 GPU with acceleration structures and ray queries");
    std::cout<<"Vulkan studio on "<<properties.deviceName<<'\n';
    vkGetPhysicalDeviceMemoryProperties(physical,&memory);
    VkPhysicalDeviceAccelerationStructurePropertiesKHR asProps{VK_STRUCTURE_TYPE_PHYSICAL_DEVICE_ACCELERATION_STRUCTURE_PROPERTIES_KHR};
    VkPhysicalDeviceProperties2 prop2{VK_STRUCTURE_TYPE_PHYSICAL_DEVICE_PROPERTIES_2,&asProps};
    vkGetPhysicalDeviceProperties2(physical,&prop2);
    scratchAlignment=asProps.minAccelerationStructureScratchOffsetAlignment;
    ray={VK_STRUCTURE_TYPE_PHYSICAL_DEVICE_RAY_QUERY_FEATURES_KHR,nullptr,VK_TRUE};
    accel={VK_STRUCTURE_TYPE_PHYSICAL_DEVICE_ACCELERATION_STRUCTURE_FEATURES_KHR,&ray,VK_TRUE};
    bda={VK_STRUCTURE_TYPE_PHYSICAL_DEVICE_BUFFER_DEVICE_ADDRESS_FEATURES,&accel,VK_TRUE};
    float priority=1;
    VkDeviceQueueCreateInfo qi{VK_STRUCTURE_TYPE_DEVICE_QUEUE_CREATE_INFO};
    qi.queueFamilyIndex=family; qi.pQueuePriorities=&priority; qi.queueCount=1;
    VkDeviceCreateInfo di{VK_STRUCTURE_TYPE_DEVICE_CREATE_INFO,&bda};
    di.pQueueCreateInfos=&qi; di.queueCreateInfoCount=1;
    di.ppEnabledExtensionNames=required; di.enabledExtensionCount=uint32_t(std::size(required));
    VK_CHECK(vkCreateDevice(physical,&di,nullptr,&device));
    context.release.emplace_back([this]{vkDestroyDevice(device,nullptr);});
    vkGetDeviceQueue(device,family,0,&queue);
    auto proc=[&](const char* name){
        auto fp=vkGetDeviceProcAddr(device,name);
        if(!fp) throw std::runtime_error(std::string("Missing Vulkan entry point ")+name);
        return fp;
    };
    getSizes=reinterpret_cast<decltype(getSizes)>(proc("vkGetAccelerationStructureBuildSizesKHR"));
    createAS=reinterpret_cast<decltype(createAS)>(proc("vkCreateAccelerationStructureKHR"));
    destroyAS=reinterpret_cast<decltype(destroyAS)>(proc("vkDestroyAccelerationStructureKHR"));
    buildAS=reinterpret_cast<decltype(buildAS)>(proc("vkCmdBuildAccelerationStructuresKHR"));
    asAddress=reinterpret_cast<decltype(asAddress)>(proc("vkGetAccelerationStructureDeviceAddressKHR"));
    VkCommandPoolCreateInfo ci{VK_STRUCTURE_TYPE_COMMAND_POOL_CREATE_INFO};
    ci.queueFamilyIndex=family; ci.flags=VK_COMMAND_POOL_CREATE_RESET_COMMAND_BUFFER_BIT;
    VkCommandPool pool{};
    VK_CHECK(vkCreateCommandPool(device,&ci,nullptr,&pool));
    context.release.emplace_back([this,pool]{vkDestroyCommandPool(device,pool,nullptr);});
    VkCommandBufferAllocateInfo ai{VK_STRUCTURE_TYPE_COMMAND_BUFFER_ALLOCATE_INFO};
    ai.commandPool=pool; ai.level=VK_COMMAND_BUFFER_LEVEL_PRIMARY; ai.commandBufferCount=1;
    VK_CHECK(vkAllocateCommandBuffers(device,&ai,&cmd));
}
} // namespace nobody::viewer
