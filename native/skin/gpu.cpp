#include "gpu.hpp"
#include "skin_shaders.hpp"

#include <vulkan/vulkan.h>

#include <algorithm>
#include <array>
#include <bit>
#include <cstring>
#include <deque>
#include <string>
#include <tuple>
#include <utility>

namespace nobody::skin {

namespace {
void check(VkResult result, const char* operation) {
    if (result != VK_SUCCESS)
        throw std::runtime_error(std::string("Vulkan skin ") + operation + " failed (" +
                                 std::to_string(int(result)) + ")");
}
void require(bool condition, const char* message) {
    if (!condition) throw std::invalid_argument(std::string("Vulkan skin ") + message);
}

struct Pixel {
    VkFormat type;
    uint32_t bytes;
};
Pixel pixel(Format f) {
    switch (f) {
        case Format::r16:    return {VK_FORMAT_R16_SFLOAT, 2};
        case Format::rg16:   return {VK_FORMAT_R16G16_SFLOAT, 4};
        case Format::rgba16: return {VK_FORMAT_R16G16B16A16_SFLOAT, 8};
        case Format::rgba8:  return {VK_FORMAT_R8G8B8A8_UNORM, 4};
        case Format::rg32:   return {VK_FORMAT_R32G32_SFLOAT, 8};
        case Format::rgba32: return {VK_FORMAT_R32G32B32A32_SFLOAT, 16};
    }
    throw std::invalid_argument("Unknown skin texture format");
}

using Signature = std::vector<std::pair<uint32_t, VkDescriptorType>>;
struct Pipeline {
    VkDescriptorSetLayout setLayout{};
    VkPipelineLayout layout{};
    VkPipeline pipeline{};
};
using PipelineKey = std::tuple<std::string, std::string, VkFormat, Blend, Signature>;

constexpr VkImageAspectFlags color = VK_IMAGE_ASPECT_COLOR_BIT;
constexpr uint32_t batchSize = 128;

// One linear sampler serves all fractional lookups made by the WGSL shaders.
// A handle can also be a buffer or an image view; binding numbers stay sparse.
VkPipelineColorBlendAttachmentState blendState(Blend mode, VkFormat fmt) {
    VkPipelineColorBlendAttachmentState a{};
    a.colorWriteMask = 15;
    a.blendEnable = mode != Blend::none;
    a.srcColorBlendFactor = a.srcAlphaBlendFactor = VK_BLEND_FACTOR_ONE;
    a.dstColorBlendFactor = a.dstAlphaBlendFactor = VK_BLEND_FACTOR_ONE;
    a.colorBlendOp = a.alphaBlendOp = VK_BLEND_OP_ADD;
    switch (mode) {
        case Blend::none:
        case Blend::add: break;
        case Blend::min: a.colorBlendOp = VK_BLEND_OP_MIN; break;
        case Blend::max: a.colorBlendOp = VK_BLEND_OP_MAX; break;
        case Blend::pay:
            a.colorWriteMask = fmt == VK_FORMAT_R8G8B8A8_UNORM ? 11 : 1;
            a.srcColorBlendFactor = VK_BLEND_FACTOR_SRC_ALPHA;
            a.srcAlphaBlendFactor = VK_BLEND_FACTOR_CONSTANT_ALPHA;
            a.dstColorBlendFactor = a.dstAlphaBlendFactor = VK_BLEND_FACTOR_ONE_MINUS_SRC_ALPHA;
            break;
        case Blend::kat:
            a.colorWriteMask = 7;
            a.srcColorBlendFactor = VK_BLEND_FACTOR_DST_COLOR;
            a.dstColorBlendFactor = VK_BLEND_FACTOR_SRC_COLOR;
            a.srcAlphaBlendFactor = VK_BLEND_FACTOR_ZERO;
            break;
        case Blend::carp:
            a.srcColorBlendFactor = VK_BLEND_FACTOR_DST_COLOR;
            a.dstColorBlendFactor = VK_BLEND_FACTOR_SRC_COLOR;
            a.srcAlphaBlendFactor = VK_BLEND_FACTOR_DST_ALPHA;
            a.dstAlphaBlendFactor = VK_BLEND_FACTOR_SRC_ALPHA;
            break;
    }
    return a;
}
} // namespace

struct GpuResource {
    VkDescriptorType kind{};
    VkDeviceMemory memory{};
    VkBuffer buffer{};
    VkDeviceSize bytes{};
    VkImage image{};
    VkImageView view{};
    VkSampler sampler{};
    Pixel format{};
    uint32_t width{}, height{}, layers{}, mips{}, layer{}, mip{};
    bool volume{};
};

struct Gpu::Impl {
    VkInstance instance{};
    VkPhysicalDevice adapter{};
    VkPhysicalDeviceProperties properties{};
    VkPhysicalDeviceMemoryProperties memory{};
    VkDevice device{};
    VkQueue queue{};
    VkCommandPool pool{};
    VkCommandBuffer cmd{};
    VkDescriptorPool descriptors{};
    std::deque<GpuResource> resources, staging;
    std::map<PipelineKey, Pipeline> pipelines;
    std::map<std::string, VkShaderModule> modules;
    Resource linearSampler{};
    uint32_t pending{};

    void initialize() {
        VkApplicationInfo app{VK_STRUCTURE_TYPE_APPLICATION_INFO};
        app.pApplicationName = "Nobody skin";
        app.apiVersion = VK_API_VERSION_1_3;
        VkInstanceCreateInfo ci{VK_STRUCTURE_TYPE_INSTANCE_CREATE_INFO};
        ci.pApplicationInfo = &app;
        check(vkCreateInstance(&ci, nullptr, &instance), "create instance");
        uint32_t count = 0;
        check(vkEnumeratePhysicalDevices(instance, &count, nullptr), "count devices");
        std::vector<VkPhysicalDevice> candidates(count);
        check(vkEnumeratePhysicalDevices(instance, &count, candidates.data()), "enumerate devices");
        uint32_t family = 0;
        int score = -1;
        for (auto candidate : candidates) {
            VkPhysicalDeviceProperties p{};
            vkGetPhysicalDeviceProperties(candidate, &p);
            if (p.apiVersion < VK_API_VERSION_1_3) continue;
            VkPhysicalDeviceVulkan13Features f13{VK_STRUCTURE_TYPE_PHYSICAL_DEVICE_VULKAN_1_3_FEATURES};
            VkPhysicalDeviceFeatures2 f{VK_STRUCTURE_TYPE_PHYSICAL_DEVICE_FEATURES_2};
            f.pNext = &f13;
            vkGetPhysicalDeviceFeatures2(candidate, &f);
            if (!f13.dynamicRendering || !f13.synchronization2 || !f.features.samplerAnisotropy ||
                !f.features.robustBufferAccess || p.limits.maxSamplerAnisotropy < 8.f) continue;
            uint32_t num = 0;
            vkGetPhysicalDeviceQueueFamilyProperties(candidate, &num, nullptr);
            std::vector<VkQueueFamilyProperties> queues(num);
            vkGetPhysicalDeviceQueueFamilyProperties(candidate, &num, queues.data());
            constexpr auto flags = VK_QUEUE_GRAPHICS_BIT | VK_QUEUE_COMPUTE_BIT;
            int rank = p.deviceType == VK_PHYSICAL_DEVICE_TYPE_DISCRETE_GPU ? 2 :
                       p.deviceType == VK_PHYSICAL_DEVICE_TYPE_INTEGRATED_GPU ? 1 : 0;
            if (rank <= score) continue;
            for (uint32_t i = 0; i < num; ++i) {
                if ((queues[i].queueFlags & flags) != flags) continue;
                adapter = candidate;
                properties = p;
                family = i;
                score = rank;
                break;
            }
        }
        require(adapter, "needs a Vulkan 1.3 GPU with graphics, compute and 8x anisotropy");
        vkGetPhysicalDeviceMemoryProperties(adapter, &memory);
        float priority = 1;
        VkDeviceQueueCreateInfo qi{VK_STRUCTURE_TYPE_DEVICE_QUEUE_CREATE_INFO};
        qi.queueFamilyIndex = family;
        qi.queueCount = 1;
        qi.pQueuePriorities = &priority;
        VkPhysicalDeviceVulkan13Features f13{VK_STRUCTURE_TYPE_PHYSICAL_DEVICE_VULKAN_1_3_FEATURES};
        f13.dynamicRendering = f13.synchronization2 = VK_TRUE;
        VkPhysicalDeviceFeatures features{};
        features.samplerAnisotropy = features.robustBufferAccess = VK_TRUE;
        VkDeviceCreateInfo di{VK_STRUCTURE_TYPE_DEVICE_CREATE_INFO};
        di.pNext = &f13;
        di.queueCreateInfoCount = 1;
        di.pQueueCreateInfos = &qi;
        di.pEnabledFeatures = &features;
        check(vkCreateDevice(adapter, &di, nullptr, &device), "create device");
        vkGetDeviceQueue(device, family, 0, &queue);

        VkCommandPoolCreateInfo pi{VK_STRUCTURE_TYPE_COMMAND_POOL_CREATE_INFO};
        pi.queueFamilyIndex = family;
        pi.flags = VK_COMMAND_POOL_CREATE_TRANSIENT_BIT;
        check(vkCreateCommandPool(device, &pi, nullptr, &pool), "create command pool");
        VkCommandBufferAllocateInfo ai{VK_STRUCTURE_TYPE_COMMAND_BUFFER_ALLOCATE_INFO};
        ai.commandPool = pool;
        ai.level = VK_COMMAND_BUFFER_LEVEL_PRIMARY;
        ai.commandBufferCount = 1;
        check(vkAllocateCommandBuffers(device, &ai, &cmd), "allocate commands");
        const VkDescriptorPoolSize sizes[]{
            {VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, 16 * batchSize},
            {VK_DESCRIPTOR_TYPE_SAMPLER, 4 * batchSize},
            {VK_DESCRIPTOR_TYPE_UNIFORM_BUFFER, 4 * batchSize},
            {VK_DESCRIPTOR_TYPE_STORAGE_BUFFER, 16 * batchSize}};
        VkDescriptorPoolCreateInfo dpi{VK_STRUCTURE_TYPE_DESCRIPTOR_POOL_CREATE_INFO};
        dpi.maxSets = batchSize;
        dpi.poolSizeCount = uint32_t(std::size(sizes));
        dpi.pPoolSizes = sizes;
        check(vkCreateDescriptorPool(device, &dpi, nullptr, &descriptors), "create descriptor pool");
        begin();
    }
    void destroy(const GpuResource& r) {
        if (r.view) vkDestroyImageView(device, r.view, nullptr);
        if (r.sampler) vkDestroySampler(device, r.sampler, nullptr);
        if (r.buffer) vkDestroyBuffer(device, r.buffer, nullptr);
        if (r.image && r.memory) vkDestroyImage(device, r.image, nullptr);
        if (r.memory) vkFreeMemory(device, r.memory, nullptr);
    }
    ~Impl() {
        if (device) {
            vkDeviceWaitIdle(device);
            vkDestroyCommandPool(device, pool, nullptr);
            vkDestroyDescriptorPool(device, descriptors, nullptr);
            for (const auto& [_, p] : pipelines) {
                vkDestroyPipeline(device, p.pipeline, nullptr);
                vkDestroyPipelineLayout(device, p.layout, nullptr);
                vkDestroyDescriptorSetLayout(device, p.setLayout, nullptr);
            }
            for (const auto& [_, m] : modules) vkDestroyShaderModule(device, m, nullptr);
            for (auto i = resources.rbegin(); i != resources.rend(); ++i) destroy(*i);
            for (const auto& r : staging) destroy(r);
            vkDestroyDevice(device, nullptr);
        }
        vkDestroyInstance(instance, nullptr);
    }
    void begin() {
        VkCommandBufferBeginInfo bi{VK_STRUCTURE_TYPE_COMMAND_BUFFER_BEGIN_INFO};
        bi.flags = VK_COMMAND_BUFFER_USAGE_ONE_TIME_SUBMIT_BIT;
        check(vkBeginCommandBuffer(cmd, &bi), "begin commands");
    }
    void submit(void* result = nullptr, size_t bytes = 0) {
        check(vkEndCommandBuffer(cmd), "end commands");
        VkSubmitInfo si{VK_STRUCTURE_TYPE_SUBMIT_INFO};
        si.commandBufferCount = 1;
        si.pCommandBuffers = &cmd;
        check(vkQueueSubmit(queue, 1, &si, VK_NULL_HANDLE), "submit");
        check(vkQueueWaitIdle(queue), "wait");
        if (result) {
            void* p{};
            auto mem = staging.back().memory;
            check(vkMapMemory(device, mem, 0, bytes, 0, &p), "map readback");
            std::memcpy(result, p, bytes);
            vkUnmapMemory(device, mem);
        }
        for (const auto& r : staging) destroy(r);
        staging.clear();
        check(vkResetCommandPool(device, pool, 0), "reset commands");
        check(vkResetDescriptorPool(device, descriptors, 0), "reset descriptors");
        pending = 0;
        begin();
    }
    // The original passes execute in program order, including UAV writes in each
    // of the 128 interleaved pore scatter passes. Keep that order across stages.
    void barrier(bool host = false) {
        VkMemoryBarrier2 b{VK_STRUCTURE_TYPE_MEMORY_BARRIER_2};
        b.srcStageMask = VK_PIPELINE_STAGE_2_ALL_COMMANDS_BIT;
        b.srcAccessMask = VK_ACCESS_2_MEMORY_WRITE_BIT;
        b.dstStageMask = host ? VK_PIPELINE_STAGE_2_HOST_BIT : VK_PIPELINE_STAGE_2_ALL_COMMANDS_BIT;
        b.dstAccessMask = host ? VK_ACCESS_2_HOST_READ_BIT :
                          VK_ACCESS_2_MEMORY_READ_BIT | VK_ACCESS_2_MEMORY_WRITE_BIT;
        VkDependencyInfo d{VK_STRUCTURE_TYPE_DEPENDENCY_INFO};
        d.memoryBarrierCount = 1;
        d.pMemoryBarriers = &b;
        vkCmdPipelineBarrier2(cmd, &d);
    }
    VkDeviceMemory allocate(const VkMemoryRequirements& req, bool host, bool readback = false) {
        const VkMemoryPropertyFlags need = host ?
            VK_MEMORY_PROPERTY_HOST_VISIBLE_BIT | VK_MEMORY_PROPERTY_HOST_COHERENT_BIT :
            VK_MEMORY_PROPERTY_DEVICE_LOCAL_BIT;
        uint32_t best = UINT32_MAX;
        for (uint32_t i = 0; i < memory.memoryTypeCount; ++i) {
            const auto f = memory.memoryTypes[i].propertyFlags;
            if (!(req.memoryTypeBits & (1u << i)) || (f & need) != need) continue;
            best = i;
            if (!readback || (f & VK_MEMORY_PROPERTY_HOST_CACHED_BIT)) break;
        }
        require(best != UINT32_MAX, "no compatible device memory");
        VkMemoryAllocateInfo ai{VK_STRUCTURE_TYPE_MEMORY_ALLOCATE_INFO};
        ai.allocationSize = req.size;
        ai.memoryTypeIndex = best;
        VkDeviceMemory result{};
        check(vkAllocateMemory(device, &ai, nullptr, &result), "allocate memory");
        return result;
    }
    Resource newBuffer(size_t bytes, bool uniform, bool host = false, const void* data = nullptr) {
        require(bytes > 0, "zero-sized buffer");
        GpuResource& r = (host ? staging : resources).emplace_back();
        r.kind = uniform ? VK_DESCRIPTOR_TYPE_UNIFORM_BUFFER : VK_DESCRIPTOR_TYPE_STORAGE_BUFFER;
        r.bytes = bytes;
        VkBufferCreateInfo ci{VK_STRUCTURE_TYPE_BUFFER_CREATE_INFO};
        ci.size = (bytes + 3) & ~VkDeviceSize(3);
        ci.usage = VK_BUFFER_USAGE_TRANSFER_SRC_BIT | VK_BUFFER_USAGE_TRANSFER_DST_BIT;
        if (!host) {
            const auto& l = properties.limits;
            require(bytes <= (uniform ? l.maxUniformBufferRange : l.maxStorageBufferRange),
                    "buffer exceeds device descriptor range");
            ci.usage |= uniform ? VK_BUFFER_USAGE_UNIFORM_BUFFER_BIT : VK_BUFFER_USAGE_STORAGE_BUFFER_BIT;
        }
        check(vkCreateBuffer(device, &ci, nullptr, &r.buffer), "create buffer");
        VkMemoryRequirements req{};
        vkGetBufferMemoryRequirements(device, r.buffer, &req);
        r.memory = allocate(req, host, host && !data);
        check(vkBindBufferMemory(device, r.buffer, r.memory, 0), "bind buffer");
        if (host && data) {
            void* mapped{};
            check(vkMapMemory(device, r.memory, 0, bytes, 0, &mapped), "map upload");
            std::memcpy(mapped, data, bytes);
            vkUnmapMemory(device, r.memory);
        }
        return &r;
    }
    void makeView(GpuResource& r) {
        VkImageViewCreateInfo v{VK_STRUCTURE_TYPE_IMAGE_VIEW_CREATE_INFO};
        v.image = r.image;
        v.format = r.format.type;
        v.viewType = r.volume ? VK_IMAGE_VIEW_TYPE_3D :
                     r.layers > 1 ? VK_IMAGE_VIEW_TYPE_2D_ARRAY : VK_IMAGE_VIEW_TYPE_2D;
        v.subresourceRange = {color, r.mip, r.mips, r.layer, r.volume ? 1u : r.layers};
        check(vkCreateImageView(device, &v, nullptr, &r.view), "create image view");
    }
    Resource image(Format f, uint32_t w, uint32_t h, uint32_t layers, uint32_t levels, bool volume) {
        require(w && h && layers && levels && levels <= std::bit_width(std::max(w,h)),
                "invalid texture dimensions");
        auto& r = resources.emplace_back();
        r.kind = VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE;
        r.format = pixel(f);
        r.width = w; r.height = h; r.layers = layers; r.mips = levels; r.volume = volume;
        VkImageCreateInfo ci{VK_STRUCTURE_TYPE_IMAGE_CREATE_INFO};
        ci.imageType = volume ? VK_IMAGE_TYPE_3D : VK_IMAGE_TYPE_2D;
        ci.extent = {w,h,volume ? layers : 1u};
        ci.arrayLayers = volume ? 1u : layers;
        ci.mipLevels = levels;
        ci.format = r.format.type;
        ci.samples = VK_SAMPLE_COUNT_1_BIT;
        ci.usage = VK_IMAGE_USAGE_SAMPLED_BIT | VK_IMAGE_USAGE_TRANSFER_DST_BIT | VK_IMAGE_USAGE_TRANSFER_SRC_BIT;
        if (!volume) ci.usage |= VK_IMAGE_USAGE_COLOR_ATTACHMENT_BIT;
        check(vkCreateImage(device, &ci, nullptr, &r.image), "create image");
        VkMemoryRequirements req{};
        vkGetImageMemoryRequirements(device, r.image, &req);
        try {
            r.memory = allocate(req, false);
        } catch (...) {
            vkDestroyImage(device, r.image, nullptr);
            r.image = VK_NULL_HANDLE;
            throw;
        }
        check(vkBindImageMemory(device, r.image, r.memory, 0), "bind image");
        makeView(r);
        // GENERAL allows one mip/layer to be sampled while a different mip is
        // rendered, and keeps the many partial table uploads independent.
        VkImageMemoryBarrier2 b{VK_STRUCTURE_TYPE_IMAGE_MEMORY_BARRIER_2};
        b.oldLayout = VK_IMAGE_LAYOUT_UNDEFINED;
        b.newLayout = VK_IMAGE_LAYOUT_GENERAL;
        b.srcQueueFamilyIndex = b.dstQueueFamilyIndex = VK_QUEUE_FAMILY_IGNORED;
        b.image = r.image;
        b.subresourceRange = {color, 0, levels, 0, ci.arrayLayers};
        b.dstStageMask = VK_PIPELINE_STAGE_2_TRANSFER_BIT;
        b.dstAccessMask = VK_ACCESS_2_TRANSFER_WRITE_BIT;
        VkDependencyInfo dep{VK_STRUCTURE_TYPE_DEPENDENCY_INFO};
        dep.imageMemoryBarrierCount = 1;
        dep.pImageMemoryBarriers = &b;
        vkCmdPipelineBarrier2(cmd, &dep);
        VkClearColorValue zero{};
        vkCmdClearColorImage(cmd, r.image, VK_IMAGE_LAYOUT_GENERAL, &zero, 1, &b.subresourceRange);
        barrier();
        return &r;
    }
    VkPipelineShaderStageCreateInfo stage(const std::string& name, VkShaderStageFlagBits kind) {
        VkShaderModule& m = modules[name];
        if (!m) {
            const auto code = shader(name);
            VkShaderModuleCreateInfo ci{VK_STRUCTURE_TYPE_SHADER_MODULE_CREATE_INFO};
            ci.pCode = code.data();
            ci.codeSize = code.size_bytes();
            check(vkCreateShaderModule(device, &ci, nullptr, &m), name.c_str());
        }
        VkPipelineShaderStageCreateInfo info{VK_STRUCTURE_TYPE_PIPELINE_SHADER_STAGE_CREATE_INFO};
        info.module = m;
        info.pName = name.c_str();
        info.stage = kind;
        return info;
    }
    void graphics(Pipeline& p, const std::string& vs, const std::string& fs, VkFormat fmt, Blend blend) {
        const VkPipelineShaderStageCreateInfo stages[]{
            stage(vs, VK_SHADER_STAGE_VERTEX_BIT), stage(fs, VK_SHADER_STAGE_FRAGMENT_BIT)};
        const VkPipelineVertexInputStateCreateInfo vi{VK_STRUCTURE_TYPE_PIPELINE_VERTEX_INPUT_STATE_CREATE_INFO};
        VkPipelineInputAssemblyStateCreateInfo ia{VK_STRUCTURE_TYPE_PIPELINE_INPUT_ASSEMBLY_STATE_CREATE_INFO};
        ia.topology = VK_PRIMITIVE_TOPOLOGY_TRIANGLE_LIST;
        VkPipelineViewportStateCreateInfo vp{VK_STRUCTURE_TYPE_PIPELINE_VIEWPORT_STATE_CREATE_INFO};
        vp.viewportCount = vp.scissorCount = 1;
        VkPipelineRasterizationStateCreateInfo rs{VK_STRUCTURE_TYPE_PIPELINE_RASTERIZATION_STATE_CREATE_INFO};
        rs.polygonMode = VK_POLYGON_MODE_FILL;
        rs.frontFace = VK_FRONT_FACE_COUNTER_CLOCKWISE;
        rs.lineWidth = 1;
        VkPipelineMultisampleStateCreateInfo ms{VK_STRUCTURE_TYPE_PIPELINE_MULTISAMPLE_STATE_CREATE_INFO};
        ms.rasterizationSamples = VK_SAMPLE_COUNT_1_BIT;
        auto state = blendState(blend, fmt);
        VkPipelineColorBlendStateCreateInfo cb{VK_STRUCTURE_TYPE_PIPELINE_COLOR_BLEND_STATE_CREATE_INFO};
        cb.attachmentCount = 1;
        cb.pAttachments = &state;
        for (float& v : cb.blendConstants) v = 0.5f;
        constexpr VkDynamicState dynamic[]{VK_DYNAMIC_STATE_VIEWPORT, VK_DYNAMIC_STATE_SCISSOR};
        VkPipelineDynamicStateCreateInfo dy{VK_STRUCTURE_TYPE_PIPELINE_DYNAMIC_STATE_CREATE_INFO};
        dy.dynamicStateCount = uint32_t(std::size(dynamic));
        dy.pDynamicStates = dynamic;
        VkPipelineRenderingCreateInfo rendering{VK_STRUCTURE_TYPE_PIPELINE_RENDERING_CREATE_INFO};
        rendering.colorAttachmentCount = 1;
        rendering.pColorAttachmentFormats = &fmt;
        VkGraphicsPipelineCreateInfo ci{VK_STRUCTURE_TYPE_GRAPHICS_PIPELINE_CREATE_INFO};
        ci.pNext = &rendering;
        ci.stageCount = 2;
        ci.pStages = stages;
        ci.pVertexInputState = &vi;
        ci.pInputAssemblyState = &ia;
        ci.pViewportState = &vp;
        ci.pRasterizationState = &rs;
        ci.pMultisampleState = &ms;
        ci.pColorBlendState = &cb;
        ci.pDynamicState = &dy;
        ci.layout = p.layout;
        check(vkCreateGraphicsPipelines(device, VK_NULL_HANDLE, 1, &ci, nullptr, &p.pipeline), fs.c_str());
    }
    void bind(std::string_view vs, std::string_view entry, const Bindings& bindings,
              VkFormat fmt = VK_FORMAT_UNDEFINED, Blend blend = Blend::none) {
        if (pending == batchSize) submit();
        ++pending;
        Signature sig;
        for (auto [index, r] : bindings) {
            require(r, "missing pass resource");
            sig.emplace_back(index, r->kind);
        }
        auto [it, created] = pipelines.try_emplace(PipelineKey{vs,entry,fmt,blend,std::move(sig)});
        auto& p = it->second;
        bool compute = vs.empty();
        auto point = compute ? VK_PIPELINE_BIND_POINT_COMPUTE : VK_PIPELINE_BIND_POINT_GRAPHICS;
        if (created) {
            const auto& [vertex, name, format, mode, signature] = it->first;
            VkShaderStageFlags stages = compute ? VK_SHADER_STAGE_COMPUTE_BIT :
                                        VK_SHADER_STAGE_VERTEX_BIT | VK_SHADER_STAGE_FRAGMENT_BIT;
            std::vector<VkDescriptorSetLayoutBinding> layout;
            for (auto [binding, type] : signature) layout.push_back({binding, type, 1, stages, nullptr});
            VkDescriptorSetLayoutCreateInfo l{VK_STRUCTURE_TYPE_DESCRIPTOR_SET_LAYOUT_CREATE_INFO};
            l.bindingCount = uint32_t(layout.size());
            l.pBindings = layout.data();
            check(vkCreateDescriptorSetLayout(device, &l, nullptr, &p.setLayout), "descriptor layout");
            VkPipelineLayoutCreateInfo li{VK_STRUCTURE_TYPE_PIPELINE_LAYOUT_CREATE_INFO};
            li.setLayoutCount = 1;
            li.pSetLayouts = &p.setLayout;
            check(vkCreatePipelineLayout(device, &li, nullptr, &p.layout), "pipeline layout");
            if (compute) {
                VkComputePipelineCreateInfo ci{VK_STRUCTURE_TYPE_COMPUTE_PIPELINE_CREATE_INFO};
                ci.stage = stage(name, VK_SHADER_STAGE_COMPUTE_BIT);
                ci.layout = p.layout;
                check(vkCreateComputePipelines(device, VK_NULL_HANDLE, 1, &ci, nullptr, &p.pipeline), name.c_str());
            } else graphics(p, vertex, name, format, mode);
        }
        VkDescriptorSet set{};
        VkDescriptorSetAllocateInfo ai{VK_STRUCTURE_TYPE_DESCRIPTOR_SET_ALLOCATE_INFO};
        ai.descriptorPool = descriptors;
        ai.descriptorSetCount = 1;
        ai.pSetLayouts = &p.setLayout;
        check(vkAllocateDescriptorSets(device, &ai, &set), "allocate descriptor set");
        std::vector<VkWriteDescriptorSet> writes(bindings.size());
        std::vector<VkDescriptorBufferInfo> buffers(bindings.size());
        std::vector<VkDescriptorImageInfo> images(bindings.size());
        size_t i = 0;
        for (auto [index, r] : bindings) {
            auto& w = writes[i];
            w.sType = VK_STRUCTURE_TYPE_WRITE_DESCRIPTOR_SET;
            w.dstSet = set;
            w.dstBinding = index;
            w.descriptorCount = 1;
            w.descriptorType = r->kind;
            if (r->buffer) {
                buffers[i] = {r->buffer, 0, r->bytes};
                w.pBufferInfo = &buffers[i];
            } else {
                images[i] = {r->sampler, r->view, VK_IMAGE_LAYOUT_GENERAL};
                w.pImageInfo = &images[i];
            }
            ++i;
        }
        vkUpdateDescriptorSets(device, uint32_t(writes.size()), writes.data(), 0, nullptr);
        vkCmdBindPipeline(cmd, point, p.pipeline);
        vkCmdBindDescriptorSets(cmd, point, p.layout, 0, 1, &set, 0, nullptr);
    }
};

Gpu::Gpu() : impl(std::make_unique<Impl>()) { impl->initialize(); }
Gpu::~Gpu() = default;
std::string_view Gpu::deviceName() const { return impl->properties.deviceName; }
void Gpu::finish() { impl->submit(); }

Resource Gpu::buffer(size_t bytes) {
    auto r = impl->newBuffer(bytes, false);
    vkCmdFillBuffer(impl->cmd, r->buffer, 0, VK_WHOLE_SIZE, 0);
    impl->barrier();
    return r;
}
Resource Gpu::texture(Format f, uint32_t w, uint32_t h, uint32_t layers, uint32_t mips) {
    return impl->image(f,w,h,layers,mips,false);
}
Resource Gpu::texture3D(Format f, uint32_t w, uint32_t h, uint32_t depth) {
    return impl->image(f,w,h,depth,1,true);
}
Resource Gpu::view(Resource base, uint32_t mip, uint32_t layer) {
    require(base && base->image && !base->volume && layer < base->layers && mip < base->mips,
            "invalid texture view");
    auto& r = impl->resources.emplace_back();
    r.kind = VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE;
    r.image = base->image;
    r.format = base->format;
    r.width = std::max(1u, base->width >> mip);
    r.height = std::max(1u, base->height >> mip);
    r.layer = base->layer + layer;
    r.mip = base->mip + mip;
    r.layers = r.mips = 1;
    impl->makeView(r);
    return &r;
}
Resource Gpu::sampler() {
    if (impl->linearSampler) return impl->linearSampler;
    auto& r = impl->resources.emplace_back();
    r.kind = VK_DESCRIPTOR_TYPE_SAMPLER;
    VkSamplerCreateInfo ci{VK_STRUCTURE_TYPE_SAMPLER_CREATE_INFO};
    ci.magFilter = ci.minFilter = VK_FILTER_LINEAR;
    ci.mipmapMode = VK_SAMPLER_MIPMAP_MODE_LINEAR;
    ci.addressModeU = ci.addressModeV = ci.addressModeW = VK_SAMPLER_ADDRESS_MODE_CLAMP_TO_EDGE;
    ci.anisotropyEnable = VK_TRUE;
    ci.maxAnisotropy = 8;
    ci.maxLod = 32;
    check(vkCreateSampler(impl->device, &ci, nullptr, &r.sampler), "create sampler");
    impl->linearSampler = &r;
    return &r;
}
Resource Gpu::initial(std::span<const std::byte> data, bool uniform) {
    auto r = impl->newBuffer(data.size(), uniform);
    writeBytes(r, 0, data);
    return r;
}
void Gpu::writeBytes(Resource dst, size_t offset, std::span<const std::byte> bytes) {
    require(dst && dst->buffer && offset <= dst->bytes && bytes.size() <= dst->bytes - offset,
            "buffer upload out of bounds");
    if (bytes.empty()) return;
    if (bytes.size() <= 65536 && (bytes.size() | offset) % 4 == 0) {
        vkCmdUpdateBuffer(impl->cmd, dst->buffer, offset, bytes.size(), bytes.data());
    } else {
        auto temp = impl->newBuffer(bytes.size(), false, true, bytes.data());
        VkBufferCopy copy{0, offset, bytes.size()};
        vkCmdCopyBuffer(impl->cmd, temp->buffer, dst->buffer, 1, &copy);
    }
    impl->barrier();
}
void Gpu::uploadBytes(Resource dst, std::span<const std::byte> bytes,
                      uint32_t x, uint32_t y, uint32_t layer, uint32_t w, uint32_t h, uint32_t layers) {
    require(dst && dst->image, "expected texture upload destination");
    if (!w) w = dst->width;
    if (!h) h = dst->height;
    require(x <= dst->width && w <= dst->width - x && y <= dst->height && h <= dst->height - y &&
            layer <= dst->layers && layers && layers <= dst->layers - layer, "texture upload out of bounds");
    const auto needed = size_t(w) * h * layers * dst->format.bytes;
    require(bytes.size() >= needed, "not enough source bytes for texture");
    auto tmp = impl->newBuffer(needed, false, true, bytes.data());
    VkBufferImageCopy copy{};
    copy.imageSubresource = {color, dst->mip, dst->volume ? 0u : dst->layer + layer,
                             dst->volume ? 1u : layers};
    copy.imageExtent = {w, h, dst->volume ? layers : 1u};
    copy.imageOffset = {int32_t(x), int32_t(y), dst->volume ? int32_t(layer) : 0};
    vkCmdCopyBufferToImage(impl->cmd, tmp->buffer, dst->image, VK_IMAGE_LAYOUT_GENERAL, 1, &copy);
    impl->barrier();
}
void Gpu::copyLayer(Resource src, Resource dst, uint32_t layer) {
    require(src && dst && src->image && dst->image && !src->volume && !dst->volume &&
            src->width == dst->width && src->height == dst->height && layer < dst->layers &&
            src->format.type == dst->format.type, "incompatible texture copy");
    VkImageCopy copy{};
    copy.srcSubresource = {color, src->mip, src->layer, 1};
    copy.dstSubresource = {color, dst->mip, dst->layer + layer, 1};
    copy.extent = {src->width, src->height, 1};
    vkCmdCopyImage(impl->cmd, src->image, VK_IMAGE_LAYOUT_GENERAL,
                   dst->image, VK_IMAGE_LAYOUT_GENERAL, 1, &copy);
    impl->barrier();
}
size_t Gpu::byteSize(Resource src) const {
    require(src && (src->buffer || src->image), "expected image or buffer");
    return src->buffer ? src->bytes : size_t(src->width) * src->height * src->layers * src->format.bytes;
}
void Gpu::readBytes(Resource src, void* result, size_t bytes) {
    auto dst = impl->newBuffer(bytes, false, true);
    if (src->buffer) {
        VkBufferCopy copy{0, 0, bytes};
        vkCmdCopyBuffer(impl->cmd, src->buffer, dst->buffer, 1, &copy);
    } else {
        VkBufferImageCopy copy{};
        copy.imageExtent = {src->width, src->height, src->volume ? src->layers : 1u};
        copy.imageSubresource = {color, src->mip, src->layer, src->volume ? 1u : src->layers};
        vkCmdCopyImageToBuffer(impl->cmd, src->image, VK_IMAGE_LAYOUT_GENERAL, dst->buffer, 1, &copy);
    }
    impl->barrier(true);
    impl->submit(result, bytes);
}
void Gpu::compute(std::string_view entry, const Bindings& bindings, uint32_t x, uint32_t y, uint32_t z) {
    impl->bind({}, entry, bindings);
    vkCmdDispatch(impl->cmd, x, y, z);
    impl->barrier();
}
void Gpu::draw(std::string_view vertex, std::string_view fragment, Resource target,
               const Bindings& bindings, Blend blend, int instances, bool clear,
               uint32_t x, uint32_t y, uint32_t w, uint32_t h, uint32_t firstInstance) {
    require(target && target->view && target->layers == 1 && target->mips == 1 && !target->volume,
            "draw expected a single 2D target subresource");
    if (!w) w = target->width;
    if (!h) h = target->height;
    require(x <= target->width && w <= target->width - x && y <= target->height && h <= target->height - y,
            "draw scissor out of bounds");
    impl->bind(vertex, fragment, bindings, target->format.type, blend);
    VkRenderingAttachmentInfo attachment{VK_STRUCTURE_TYPE_RENDERING_ATTACHMENT_INFO};
    attachment.imageView = target->view;
    attachment.imageLayout = VK_IMAGE_LAYOUT_GENERAL;
    attachment.loadOp = clear ? VK_ATTACHMENT_LOAD_OP_CLEAR : VK_ATTACHMENT_LOAD_OP_LOAD;
    attachment.storeOp = VK_ATTACHMENT_STORE_OP_STORE;
    if (target->format.type == VK_FORMAT_R8G8B8A8_UNORM)
        attachment.clearValue.color = {{0.14f,0.15f,0.5f,0.5f}};
    VkRenderingInfo info{VK_STRUCTURE_TYPE_RENDERING_INFO};
    info.renderArea.extent = {target->width, target->height};
    info.layerCount = info.colorAttachmentCount = 1;
    info.pColorAttachments = &attachment;
    // Naga already converts WGSL clip space. Scissors use texel coordinates.
    VkViewport viewport{0, 0, float(target->width), float(target->height), 0, 1};
    VkRect2D scissor{{int32_t(x),int32_t(y)},{w,h}};
    auto cmd = impl->cmd;
    vkCmdBeginRendering(cmd, &info);
    vkCmdSetViewport(cmd, 0, 1, &viewport);
    vkCmdSetScissor(cmd, 0, 1, &scissor);
    vkCmdDraw(cmd, instances > 0 ? 6u : 3u, uint32_t(std::max(instances, 1)), 0, firstInstance);
    vkCmdEndRendering(cmd);
    impl->barrier();
}
} // namespace nobody::skin
