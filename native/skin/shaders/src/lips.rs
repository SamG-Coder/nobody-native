//! Reuse the two original fragment functions for a sparse UV atlas pass.
//! The CPU rasterizer supplies fwidth, and a discarded sample has unit gain.
use super::{Path, Result, fs};

fn split<'a>(s: &'a str, marker: &str) -> Result<(&'a str, &'a str)> {
    s.split_once(marker)
        .ok_or_else(|| format!("Missing dudakboya.wgsl marker {marker}").into())
}

fn fragment(s: &str, name: &str) -> Result<String> {
    let (helpers, body) = split(s, "@fragment fn fs(v: Ara) -> @location(0) vec4f")?;
    let (start, tail) = split(body, "max(fwidth(v.d.x), fwidth(v.d.y))")?;
    let body = format!("{start}v.d.x{tail}").replace("discard;", "return vec4f(1.0);");
    Ok(format!("{helpers}\nfn {name}(v: Ara) -> vec4f{body}"))
}

pub(super) fn source(root: &Path) -> Result<String> {
    let src = fs::read_to_string(root.join("src/agiz/dudakboya.wgsl"))?;
    let (_, src) = split(&src, "struct DudakYas")?;
    let (fields, src) = split(src, "@bag var")?;
    let (_, src) = split(src, "fn kes3(")?;
    let (shared, src) = split(src, "//#temas")?;
    let (contact, aged) = split(src, "//#yas")?;
    let wrapper = fs::read_to_string(root.join("native/mouth/lip_dispatch.wgsl"))?;
    let contact = fragment(contact, "contact")?;
    let aged = fragment(aged, "aged")?.replace("@bag var", "@group(0) @binding(4) var");
    Ok(format!(
        "struct DudakYas{fields}\n{wrapper}\nfn kes3({shared}\n{contact}\n{aged}"
    ))
}
