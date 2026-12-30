# Only the build tool links Naga. The generated C++ header embeds the final
# individual SPIR-V modules, so the native executable needs no shader assets.
find_program(SKIN_CARGO cargo REQUIRED)
find_program(SKIN_SPIRV_VAL spirv-val HINTS "$ENV{VULKAN_SDK}/Bin" REQUIRED)
get_filename_component(root "${CMAKE_CURRENT_SOURCE_DIR}/../../.." ABSOLUTE)
set(output "${CMAKE_BINARY_DIR}/generated")
file(GLOB inputs CONFIGURE_DEPENDS
    "${root}/src/doku/*.wgsl"
    "${root}/src/goz/*.wgsl"
    "${root}/src/hucre/*.wgsl"
    "${root}/src/doku/yasharita*.ts"
    "${root}/src/doku/yasboya.ts"
    "${root}/native/skin/extract.wgsl"
    "${root}/native/mouth/lip_dispatch.wgsl"
    "${root}/src/agiz/dudakboya.wgsl"
    "${CMAKE_CURRENT_SOURCE_DIR}/src/*.rs")
add_custom_command(OUTPUT "${output}/skin_shaders.hpp"
    BYPRODUCTS "${output}/skin-spv/uret.wgsl" "${output}/skin-spv/harita.wgsl"
        "${output}/skin-spv/deri.wgsl" "${output}/skin-spv/lip.wgsl"
    COMMAND "${SKIN_CARGO}" run --locked --manifest-path "${CMAKE_CURRENT_SOURCE_DIR}/Cargo.toml"
        --target-dir "${output}/skin-cargo" -- "${root}" "${output}/skin_shaders.hpp" "${SKIN_SPIRV_VAL}"
    DEPENDS Cargo.toml Cargo.lock ${inputs}
    COMMENT "Compiling and validating Nobody skin passes for Vulkan"
    VERBATIM)
add_custom_target(skin_shaders DEPENDS "${output}/skin_shaders.hpp")

if(BUILD_TESTING)
    add_test(NAME skin_shader_sources
        COMMAND "${NODE_EXECUTABLE}" --experimental-strip-types
            "${root}/tests/skin/shaders/parity.mjs" "${output}/skin-spv")
endif()
