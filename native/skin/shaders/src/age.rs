//! Build the WGSL prelude emitted by src/doku/yasboya.ts (YAS_WGSL).
//! Read the same source numbers as the web build without executing TypeScript.
use std::{fs, path::Path};

// Only the fixed-size numeric literal arrays used by this prelude are accepted.
fn numbers<const N: usize>(text: &str, key: &str) -> [f64; N] {
    let (_, rest) = text
        .split_once(key)
        .unwrap_or_else(|| panic!("missing {key}"));
    let array = rest
        .trim_start()
        .strip_prefix('[')
        .unwrap_or_else(|| panic!("expected literal array for {key}"));
    let mut depth = 1;
    let end = array
        .find(|c| {
            match c {
                '[' => depth += 1,
                ']' => depth -= 1,
                _ => {}
            }
            depth == 0
        })
        .unwrap_or_else(|| panic!("incomplete array for {key}"));
    array[..end]
        .split(',')
        .map(|x| {
            x.trim_matches([' ', '\n', '\r', '\t', '[', ']'])
                .parse::<f64>()
                .unwrap_or_else(|_| panic!("expected a number in {key}"))
        })
        .collect::<Vec<_>>()
        .try_into()
        .unwrap_or_else(|_| panic!("expected {N} values in {key}"))
}

fn vector(data: &[f64]) -> String {
    let values = data.iter().map(|x| format!("{x:.4}")).collect::<Vec<_>>();
    format!("vec{}f({})", data.len(), values.join(", "))
}

fn matrix(data: &[f64]) -> String {
    let n = data.len() / 4;
    let cols = data.chunks_exact(n).map(vector).collect::<Vec<_>>();
    format!("mat4x{n}f({})", cols.join(", "))
}

pub fn constants(root: &Path) -> String {
    let read = |name: &str| {
        fs::read_to_string(root.join("src/doku").join(name))
            .unwrap_or_else(|e| panic!("reading {name}: {e}"))
    };
    let paint = read("yasboya.ts");
    let maps = read("yasharita.ts");
    let lip = |file| numbers::<3>(&read(file), "\"dudak\":");
    let mut child = lip("yasharita08.ts");
    for (v, delta) in child.iter_mut().zip(numbers::<3>(&paint, "DUDAK8 = ")) {
        *v += delta;
    }
    let lips = [child, lip("yasharita24.ts"), [0.; 3], lip("yasharita90.ts")];
    let size = |axis| {
        let dim = |name: &str| {
            let key = format!("YAS_{axis}{name} = ");
            let (value, _) = paint
                .split_once(&key)
                .and_then(|(_, rest)| rest.split_once(','))
                .unwrap_or_else(|| panic!("missing {key}"));
            value.trim().parse::<u32>().expect("integer grid dimension")
        };
        format!("vec2f({}.0, {}.0)", dim("X"), dim("Y"))
    };
    let range = |channel, pairs: &[f64]| {
        vector(
            &pairs
                .chunks_exact(2)
                .map(|pair| pair[channel])
                .collect::<Vec<_>>(),
        )
    };
    let lr = numbers::<8>(&paint, "YAS_LR = ");
    let ar = numbers::<6>(&paint, "YAS_AR = ");
    let constants = [
        ("KUTU", vector(&numbers::<4>(&maps, "YAS_KUTU = "))),
        ("BENEK", vector(&numbers::<4>(&maps, "YAS_BENEK = "))),
        ("DUDAK", matrix(lips.as_flattened())),
        ("ISIK", matrix(&numbers::<16>(&paint, "ISIK = "))),
        ("KIRIK", matrix(&numbers::<12>(&paint, "KIRIK = "))),
        ("KULAK", vector(&numbers::<4>(&paint, "KULAK_KIZIL = "))),
        ("GOLGE", vector(&numbers::<4>(&paint, "GOLGE = "))),
        ("DOLGU", matrix(&numbers::<16>(&paint, "DOLGU = "))),
        ("DOLGUR", vector(&numbers::<3>(&paint, "DOLGU_RENK = "))),
        ("L", size("L")),
        ("LR0", range(0, &lr)),
        ("LR1", range(1, &lr)),
        ("G", size("G")),
        ("AR0", range(0, &ar)),
        ("AR1", range(1, &ar)),
    ];
    constants
        .into_iter()
        .map(|(name, value)| format!("const YAS_{name} = {value};"))
        .collect::<Vec<_>>()
        .join(" ")
        + "\n"
}

#[test]
fn same_as_web_shader_prelude() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../..");
    let js = "import {YAS_WGSL} from './src/doku/yasboya.ts'; process.stdout.write(YAS_WGSL)";
    let original = std::process::Command::new("node")
        .current_dir(&root)
        .args(["--input-type=module", "-e", js])
        .output()
        .expect("Node 24 for parity test");
    assert!(
        original.status.success(),
        "{}",
        String::from_utf8_lossy(&original.stderr)
    );
    assert_eq!(
        constants(&root),
        String::from_utf8(original.stdout).unwrap()
    );
}
