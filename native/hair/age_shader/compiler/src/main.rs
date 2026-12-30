//! Build-only conversion of the age-dependent hair and strand arc kernels to Vulkan.
use naga::{
    back::spv,
    proc::{BoundsCheckPolicies, BoundsCheckPolicy},
    valid::{Capabilities, ValidationFlags, Validator},
};
use std::{
    env, fs,
    io::{BufWriter, Write},
    path::PathBuf,
    process::Command,
};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = env::args_os().skip(1);
    let wgsl = fs::read_to_string(args.next().ok_or("missing WGSL input")?)?;
    let binary = PathBuf::from(args.next().ok_or("missing SPIR-V output")?);
    let header = args.next().ok_or("missing C++ output")?;
    let validator = args.next().ok_or("missing spirv-val")?;
    let age = compile("yasUygula", &wgsl, &binary, &validator)?;
    let arc = compile(
        "arcSinCos",
        include_str!("../arc.wgsl"),
        &binary.with_file_name("arcSinCos.spv"),
        &validator,
    )?;
    let mut out = BufWriter::new(fs::File::create(header)?);
    writeln!(
        out,
        "#pragma once\n#include <cstdint>\nnamespace nobody::hair::gpu {{"
    )?;
    for (name, words) in [("yasUygula", age), ("arcSinCos", arc)] {
        writeln!(out, "inline constexpr std::uint32_t {name}[] = {{")?;
        for row in words.chunks(12) {
            for word in row {
                write!(out, "0x{word:x},")?;
            }
            writeln!(out)?;
        }
        writeln!(out, "}};")?;
    }
    writeln!(out, "}}")?;
    out.flush()?;
    Ok(())
}

fn compile(
    name: &str,
    wgsl: &str,
    binary: &std::path::Path,
    validator: &std::ffi::OsStr,
) -> Result<Vec<u32>, Box<dyn std::error::Error>> {
    let module = naga::front::wgsl::parse_str(wgsl).map_err(|e| e.emit_to_string(wgsl))?;
    let info = Validator::new(ValidationFlags::all(), Capabilities::empty())
        .validate(&module)
        .map_err(|e| e.emit_to_string(wgsl))?;
    let options = spv::Options {
        lang_version: (1, 3),
        flags: spv::WriterFlags::empty(),
        bounds_check_policies: BoundsCheckPolicies {
            index: BoundsCheckPolicy::Restrict,
            buffer: BoundsCheckPolicy::ReadZeroSkipWrite,
            image_load: BoundsCheckPolicy::ReadZeroSkipWrite,
            binding_array: BoundsCheckPolicy::Restrict,
        },
        ..Default::default()
    };
    let pipeline = spv::PipelineOptions {
        shader_stage: naga::ShaderStage::Compute,
        entry_point: name.into(),
    };
    let words = spv::write_vec(&module, &info, &options, Some(&pipeline))?;
    fs::write(
        binary,
        words
            .iter()
            .flat_map(|v| v.to_le_bytes())
            .collect::<Vec<u8>>(),
    )?;
    let status = Command::new(validator)
        .args(["--target-env", "vulkan1.1"])
        .arg(binary)
        .status()?;
    if !status.success() {
        return Err(format!("SPIR-V validation failed for {name}").into());
    }
    Ok(words)
}
