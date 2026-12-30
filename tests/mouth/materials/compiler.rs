use std::{env, fs};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    for name in env::args().skip(1) {
        let code = fs::read_to_string(format!("{name}.wgsl"))?;
        let module = naga::front::wgsl::parse_str(&code).map_err(|e| e.emit_to_string(&code))?;
        let info = naga::valid::Validator::new(
            naga::valid::ValidationFlags::all(),
            naga::valid::Capabilities::empty(),
        )
        .validate(&module)
        .map_err(|e| e.emit_to_string(&code))?;
        let options = naga::back::spv::Options {
            lang_version: (1, 3),
            ..Default::default()
        };
        let words = naga::back::spv::write_vec(&module, &info, &options, None)?;
        let bytes: Vec<u8> = words.iter().flat_map(|w| w.to_le_bytes()).collect();
        fs::write(format!("{name}.spv"), bytes)?;
    }
    Ok(())
}
