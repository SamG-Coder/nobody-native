#version 450
layout(set = 0, binding = 0, std140) uniform Paint { vec4 colour; };
layout(location = 0) out vec4 target;
void main() {
    target = colour;
}
