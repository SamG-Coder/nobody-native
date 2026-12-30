#version 450
void main() {
    // A full-screen triangle. In the instanced six-vertex path the second
    // triangle is degenerate, so there is one colour contribution per instance.
    int i = min(gl_VertexIndex, 2);
    gl_Position = vec4(float(i & 1) * 4.0 - 1.0, float(i >> 1) * 4.0 - 1.0, 0.0, 1.0);
}
