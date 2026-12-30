// Test-only. Link against the Naga already built by the skin shader tool.
use naga::{back::spv, valid::{Capabilities, ValidationFlags, Validator}};
use std::{env, fs, path::{Path, PathBuf}};
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let dir = PathBuf::from(env::args_os().nth(1).unwrap());
    compile(&dir, "probe.wgsl")?;
    compile(&dir, "maps.wgsl")
}
fn compile(dir: &Path, file: &str) -> Result<(), Box<dyn std::error::Error>> {
    let text = fs::read_to_string(dir.join(file))?;
    let module = naga::front::wgsl::parse_str(&text).map_err(|e| e.emit_to_string(&text))?;
    let info = Validator::new(ValidationFlags::all(), Capabilities::empty())
        .validate(&module).map_err(|e| e.emit_to_string(&text))?;
    for entry in &module.entry_points {
        let options = spv::Options { lang_version: (1,3), ..Default::default() };
        let pipeline = spv::PipelineOptions {
            shader_stage: entry.stage, entry_point: entry.name.clone(),
        };
        let words = spv::write_vec(&module, &info, &options, Some(&pipeline))?;
        fs::write(dir.join(format!("{}.spv",entry.name)),
                  words.iter().flat_map(|v|v.to_le_bytes()).collect::<Vec<_>>())?;
    }
    Ok(())
}
