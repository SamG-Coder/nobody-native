// Trigonometry for the analytic strand arcs, evaluated on the target GPU.
@group(0) @binding(0) var<uniform> metadata: vec4u;
@group(0) @binding(1) var<storage, read> angles: array<f32>;
@group(0) @binding(4) var<storage, read_write> arcs: array<vec2f>;

@compute @workgroup_size(64)
fn arcSinCos(@builtin(global_invocation_id) g: vec3u) {
    let i = g.x;
    if (i >= metadata.x) { return; }
    arcs[i] = vec2f(sin(angles[i]), cos(angles[i]));
}
