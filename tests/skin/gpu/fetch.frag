#version 450
#extension GL_EXT_samplerless_texture_functions : require
layout(set = 0, binding = 12) uniform texture2D source;
layout(location = 0) out vec4 target;
void main() {
    target = texelFetch(source, ivec2(gl_FragCoord.xy) * 2, 0);
}
