layout(push_constant) uniform Params {
    vec4 eye;       // xyz position, w aperture radius
    vec4 forward;   // xyz direction, w focal distance
    vec4 right;     // xyz horizontal, w tan(horizontal FoV / 2)
    vec4 up;        // xyz vertical, w tan(vertical FoV / 2)
    vec4 angles;    // yaw and pitch, exposure, full-body floor height
    uvec4 frame;    // sample index, output width and height, post pass
} pc;

layout(rgba32f,binding=6) uniform image2D diffuse;
layout(rgba32f,binding=7) uniform image2D specular;
layout(rgba32f,binding=8) uniform image2D geometry;
layout(rgba32f,binding=9) uniform image2D filtered;
layout(rgba8,binding=10) uniform image2D outputImage;
layout(rgba32f,binding=11) uniform image2D scratch;
