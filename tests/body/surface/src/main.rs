//! Runs the original resting-shirt WGSL as an independent Vulkan oracle.
use ash::vk;
use naga::{
    back::spv,
    valid::{Capabilities, ValidationFlags, Validator},
};
use std::{env, fs, path::PathBuf};

fn main() {
    let dir = PathBuf::from(env::args_os().nth(1).unwrap());
    let wgsl = fs::read_to_string(dir.join("shirt.wgsl")).unwrap();
    let module = naga::front::wgsl::parse_str(&wgsl)
        .unwrap_or_else(|e| panic!("{}", e.emit_to_string(&wgsl)));
    let info = Validator::new(ValidationFlags::all(), Capabilities::empty())
        .validate(&module)
        .unwrap_or_else(|e| panic!("{}", e.emit_to_string(&wgsl)));
    let words = spv::write_vec(
        &module,
        &info,
        &spv::Options {
            lang_version: (1, 3),
            ..Default::default()
        },
        None,
    )
    .unwrap();

    // Original binding order from src/giysi/yuzey.wgsl.
    let mut uploads: Vec<_> = ["durus", "gy", "kum", "gyY58", "cocD", "satir", "beden"]
        .iter()
        .map(|name| fs::read(dir.join(name)).unwrap())
        .collect();
    let count = uploads[5].len() / 16 * 642;
    uploads.push(vec![0; count * 32]); // Ince
    uploads.push(vec![0; count * 16]); // inceOnce

    unsafe {
        let loader = ash::Entry::load().unwrap();
        let app = vk::ApplicationInfo::default().api_version(vk::API_VERSION_1_1);
        let instance = loader
            .create_instance(
                &vk::InstanceCreateInfo::default().application_info(&app),
                None,
            )
            .unwrap();
        let (gpu, q) = instance
            .enumerate_physical_devices()
            .unwrap()
            .into_iter()
            .find_map(|gpu| {
                let props = instance.get_physical_device_properties(gpu);
                if props.api_version < vk::API_VERSION_1_1
                    || props.limits.max_per_stage_descriptor_storage_buffers < 6
                {
                    return None;
                }
                instance
                    .get_physical_device_queue_family_properties(gpu)
                    .iter()
                    .position(|f| f.queue_flags.contains(vk::QueueFlags::COMPUTE))
                    .map(|index| (gpu, index as u32))
            })
            .expect("Vulkan 1.1 device with six compute storage buffers");
        let qinfo = [vk::DeviceQueueCreateInfo::default()
            .queue_family_index(q)
            .queue_priorities(&[1.])];
        let device = instance
            .create_device(
                gpu,
                &vk::DeviceCreateInfo::default().queue_create_infos(&qinfo),
                None,
            )
            .unwrap();
        let queue = device.get_device_queue(q, 0);
        let shader = device
            .create_shader_module(&vk::ShaderModuleCreateInfo::default().code(&words), None)
            .unwrap();

        // One coherent allocation. Vulkan's maximum required uniform and
        // storage buffer offset alignment is 256 bytes.
        let mut size = 0;
        let mut offsets = vec![];
        for bytes in &uploads {
            offsets.push(size);
            size = (size + bytes.len()).next_multiple_of(256);
        }
        let buffer = device
            .create_buffer(
                &vk::BufferCreateInfo::default().size(size as u64).usage(
                    vk::BufferUsageFlags::UNIFORM_BUFFER | vk::BufferUsageFlags::STORAGE_BUFFER,
                ),
                None,
            )
            .unwrap();
        let req = device.get_buffer_memory_requirements(buffer);
        let mem_types = instance.get_physical_device_memory_properties(gpu);
        let mem_index = (0..mem_types.memory_type_count)
            .find(|&i| {
                (req.memory_type_bits & (1 << i)) != 0
                    && mem_types.memory_types[i as usize].property_flags.contains(
                        vk::MemoryPropertyFlags::HOST_VISIBLE
                            | vk::MemoryPropertyFlags::HOST_COHERENT,
                    )
            })
            .expect("coherent CPU-visible Vulkan buffer");
        let memory = device
            .allocate_memory(
                &vk::MemoryAllocateInfo::default()
                    .allocation_size(req.size)
                    .memory_type_index(mem_index),
                None,
            )
            .unwrap();
        device.bind_buffer_memory(buffer, memory, 0).unwrap();
        let data = device
            .map_memory(memory, 0, req.size, vk::MemoryMapFlags::empty())
            .unwrap()
            .cast::<u8>();
        let mut bindings = vec![];
        let mut buffers = vec![];
        for (i, bytes) in uploads.iter().enumerate() {
            data.add(offsets[i])
                .copy_from_nonoverlapping(bytes.as_ptr(), bytes.len());
            let ty = match i {
                0 | 1 | 3 => vk::DescriptorType::UNIFORM_BUFFER,
                _ => vk::DescriptorType::STORAGE_BUFFER,
            };
            bindings.push(
                vk::DescriptorSetLayoutBinding::default()
                    .binding(i as u32)
                    .descriptor_type(ty)
                    .descriptor_count(1)
                    .stage_flags(vk::ShaderStageFlags::COMPUTE),
            );
            buffers.push(
                vk::DescriptorBufferInfo::default()
                    .buffer(buffer)
                    .offset(offsets[i] as u64)
                    .range(bytes.len() as u64),
            );
        }
        let layout = device
            .create_descriptor_set_layout(
                &vk::DescriptorSetLayoutCreateInfo::default().bindings(&bindings),
                None,
            )
            .unwrap();
        let pool_sizes = [
            vk::DescriptorPoolSize {
                ty: vk::DescriptorType::STORAGE_BUFFER,
                descriptor_count: 6,
            },
            vk::DescriptorPoolSize {
                ty: vk::DescriptorType::UNIFORM_BUFFER,
                descriptor_count: 3,
            },
        ];
        let pool = device
            .create_descriptor_pool(
                &vk::DescriptorPoolCreateInfo::default()
                    .pool_sizes(&pool_sizes)
                    .max_sets(1),
                None,
            )
            .unwrap();
        let set = device
            .allocate_descriptor_sets(
                &vk::DescriptorSetAllocateInfo::default()
                    .descriptor_pool(pool)
                    .set_layouts(&[layout]),
            )
            .unwrap()[0];
        let writes: Vec<_> = bindings
            .iter()
            .enumerate()
            .map(|(i, b)| {
                vk::WriteDescriptorSet::default()
                    .dst_set(set)
                    .dst_binding(b.binding)
                    .descriptor_type(b.descriptor_type)
                    .buffer_info(&buffers[i..=i])
            })
            .collect();
        device.update_descriptor_sets(&writes, &[]);
        let pipeline_layout = device
            .create_pipeline_layout(
                &vk::PipelineLayoutCreateInfo::default().set_layouts(&[layout]),
                None,
            )
            .unwrap();
        let stage = vk::PipelineShaderStageCreateInfo::default()
            .stage(vk::ShaderStageFlags::COMPUTE)
            .name(c"cs")
            .module(shader);
        let pipeline = device
            .create_compute_pipelines(
                vk::PipelineCache::null(),
                &[vk::ComputePipelineCreateInfo::default()
                    .stage(stage)
                    .layout(pipeline_layout)],
                None,
            )
            .unwrap()[0];
        let commands = device
            .create_command_pool(
                &vk::CommandPoolCreateInfo::default().queue_family_index(q),
                None,
            )
            .unwrap();
        let cmd = device
            .allocate_command_buffers(
                &vk::CommandBufferAllocateInfo::default()
                    .command_pool(commands)
                    .command_buffer_count(1),
            )
            .unwrap()[0];
        device
            .begin_command_buffer(cmd, &vk::CommandBufferBeginInfo::default())
            .unwrap();
        device.cmd_bind_pipeline(cmd, vk::PipelineBindPoint::COMPUTE, pipeline);
        device.cmd_bind_descriptor_sets(
            cmd,
            vk::PipelineBindPoint::COMPUTE,
            pipeline_layout,
            0,
            &[set],
            &[],
        );
        device.cmd_dispatch(cmd, count.div_ceil(64) as u32, 1, 1);
        device.cmd_pipeline_barrier(
            cmd,
            vk::PipelineStageFlags::COMPUTE_SHADER,
            vk::PipelineStageFlags::HOST,
            vk::DependencyFlags::empty(),
            &[vk::MemoryBarrier::default()
                .src_access_mask(vk::AccessFlags::SHADER_WRITE)
                .dst_access_mask(vk::AccessFlags::HOST_READ)],
            &[],
            &[],
        );
        device.end_command_buffer(cmd).unwrap();
        for age in [8, 24, 58, 90] {
            let uniform = fs::read(dir.join(format!("gyY{age}"))).unwrap();
            assert_eq!(uniform.len(), 48);
            data.add(offsets[3])
                .copy_from_nonoverlapping(uniform.as_ptr(), uniform.len());
            device
                .queue_submit(
                    queue,
                    &[vk::SubmitInfo::default().command_buffers(&[cmd])],
                    vk::Fence::null(),
                )
                .unwrap();
            device.queue_wait_idle(queue).unwrap();
            fs::write(
                dir.join(format!("gpu{age}")),
                std::slice::from_raw_parts(data.add(offsets[7]), count * 32),
            )
            .unwrap();
        }
        device.destroy_command_pool(commands, None);
        device.destroy_pipeline(pipeline, None);
        device.destroy_pipeline_layout(pipeline_layout, None);
        device.destroy_descriptor_pool(pool, None);
        device.destroy_descriptor_set_layout(layout, None);
        device.destroy_shader_module(shader, None);
        device.unmap_memory(memory);
        device.destroy_buffer(buffer, None);
        device.free_memory(memory, None);
        device.destroy_device(None);
        instance.destroy_instance(None);
    }
}
