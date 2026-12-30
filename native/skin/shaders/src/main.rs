//! Build-only translation of Nobody's WGSL entry points to Vulkan SPIR-V.
//! Neither Rust nor a shader compiler is involved when the C++ program runs.

use naga::{
    back::spv,
    compact::{KeepUnused, compact},
    proc::{BoundsCheckPolicies, BoundsCheckPolicy},
    valid::{Capabilities, ValidationFlags, Validator},
};
use std::{
    collections::BTreeMap,
    env, fs,
    io::{BufWriter, Write},
    path::{Path, PathBuf},
    process::{Command, ExitCode},
};

type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;
type Shaders = BTreeMap<String, Vec<u32>>;
mod age;
mod lips;

fn source(root: &Path, paths: &[&str]) -> Result<String> {
    let mut result = String::new();
    for path in paths {
        let file = root.join("src").join(path).with_extension("wgsl");
        result.push_str(
            &fs::read_to_string(&file).map_err(|err| format!("{}: {err}", file.display()))?,
        );
    }
    Ok(result)
}

fn validate(m: &naga::Module, wgsl: &str) -> Result<naga::valid::ModuleInfo> {
    Validator::new(ValidationFlags::all(), Capabilities::empty())
        .validate(m)
        .map_err(|e| e.emit_to_string(wgsl).into())
}

fn compile(
    label: &str,
    wgsl: &str,
    dir: &Path,
    validator: &Path,
    shaders: &mut Shaders,
) -> Result<()> {
    fs::write(dir.join(format!("{label}.wgsl")), wgsl)?;
    let module = naga::front::wgsl::parse_str(wgsl).map_err(|e| e.emit_to_string(wgsl))?;
    validate(&module, wgsl)?;
    let options = spv::Options {
        // SPIR-V 1.3 / Vulkan 1.1, original set and binding numbers. Positive
        // Vulkan viewport height, so let Naga flip clip Y as in wgpu-hal.
        lang_version: (1, 3),
        flags: spv::WriterFlags::ADJUST_COORDINATE_SPACE,
        bounds_check_policies: BoundsCheckPolicies {
            index: BoundsCheckPolicy::Restrict,
            buffer: BoundsCheckPolicy::ReadZeroSkipWrite,
            image_load: BoundsCheckPolicy::ReadZeroSkipWrite,
            binding_array: BoundsCheckPolicy::Restrict,
        },
        ..Default::default()
    };
    for entry in &module.entry_points {
        // Vulkan pipelines bind only the resources used by the selected pass.
        let name = &entry.name;
        let mut pass = module.clone();
        pass.entry_points.retain(|other| other.name == *name);
        compact(&mut pass, KeepUnused::No);
        let info = validate(&pass, wgsl)?;
        let words = spv::write_vec(&pass, &info, &options, None)?;
        let binary = dir.join(format!("{name}.spv"));
        fs::write(
            &binary,
            words
                .iter()
                .flat_map(|w| w.to_le_bytes())
                .collect::<Vec<_>>(),
        )?;
        let status = Command::new(validator)
            .args(["--target-env", "vulkan1.1"])
            .arg(&binary)
            .status()?;
        if !status.success() {
            return Err(format!("SPIR-V validation failed for {label}/{name}").into());
        }
        if shaders.insert(name.clone(), words).is_some() {
            return Err(format!("duplicate shader {name}").into());
        }
    }
    Ok(())
}

fn header(shaders: &Shaders, output: &Path) -> Result<()> {
    let mut f = BufWriter::new(fs::File::create(output)?);
    writeln!(
        f,
        "#pragma once\n#include <span>\n#include <cstdint>\n#include <stdexcept>\n#include <string_view>"
    )?;
    writeln!(f, "namespace nobody::skin {{")?;
    writeln!(
        f,
        "inline std::span<const uint32_t> shader(std::string_view name) {{"
    )?;
    for (name, words) in shaders {
        writeln!(
            f,
            "    if (name == \"{name}\") {{\n        static constexpr uint32_t data[] = {{"
        )?;
        for chunk in words.chunks(12) {
            for w in chunk {
                write!(f, "0x{w:x},")?;
            }
            writeln!(f)?;
        }
        writeln!(f, "        }};\n        return data;\n    }}")?;
    }
    writeln!(
        f,
        "    throw std::invalid_argument(\"unknown Nobody skin shader\");\n}}\n}}"
    )?;
    f.flush()?;
    Ok(())
}

fn run() -> Result<()> {
    let mut args = env::args_os().skip(1).map(PathBuf::from);
    let root = args.next().ok_or("missing source root")?;
    let output = args.next().ok_or("missing header path")?;
    let validator = args.next().unwrap_or_else(|| "spirv-val".into());
    let dir = output.parent().unwrap().join("skin-spv");
    fs::create_dir_all(&dir)?;
    let mut shaders = BTreeMap::new();

    // src/doku/deri.ts pisirMetni(true, {}, false): the original full shader
    // bodies. Browser startup uses optional source rewrites to shorten compilation.
    let uret = source(&root, &["doku/ortak", "doku/uret"])?;
    compile("uret", &uret, &dir, &validator, &mut shaders)?;
    let harita = source(
        &root,
        &[
            "doku/ortak",
            "doku/harita",
            "goz/cevre_yer",
            "goz/cevre",
            "doku/yaskatman",
        ],
    )?;
    compile("harita", &harita, &dir, &validator, &mut shaders)?;
    // src/doku/deri.ts deriKod(0), shared by the age relief and atlas passes.
    let mut deri = source(&root, &["doku/ortak"])?;
    deri.push_str(&age::constants(&root));
    deri.push_str(
        &source(
            &root,
            &[
                "goz/cevre_yer",
                "hucre/kubbe",
                "doku/yuz90",
                "doku/yanakag",
                "doku/iz",
                "doku/sakak",
                "doku/gozag",
                "goz/cocuk",
                "doku/kulakiz",
                "doku/disyanak",
                "doku/cocukten",
                "doku/kulakonu",
                "goz/genc",
                "goz/yasli",
                "goz/isik",
                "doku/deri",
            ],
        )?
        .replace("@group(KUME)", "@group(0)"),
    );
    deri.push_str(&source(&root, &["hucre/yaskabart"])?);
    deri.push_str(&fs::read_to_string(root.join("native/skin/extract.wgsl"))?);
    compile("deri", &deri, &dir, &validator, &mut shaders)?;
    compile("lip", &lips::source(&root)?, &dir, &validator, &mut shaders)?;
    header(&shaders, &output)?;
    println!(
        "Compiled and validated {} Nobody skin shaders.",
        shaders.len()
    );
    Ok(())
}

fn main() -> ExitCode {
    // Naga's WGSL parser descends through large expressions on the skin path.
    let result = std::thread::Builder::new()
        .stack_size(32 << 20)
        .spawn(|| run().map_err(|e| e.to_string()))
        .unwrap()
        .join()
        .unwrap();
    if let Err(error) = result {
        eprintln!("{error}");
        return ExitCode::FAILURE;
    }
    ExitCode::SUCCESS
}
