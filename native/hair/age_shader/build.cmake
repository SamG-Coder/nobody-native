# The original age/pass templates stay in src/kil. Only the validated SPIR-V
# kernels are consumed by the native executable.
find_program(HAIR_CARGO cargo REQUIRED)
find_program(HAIR_SPIRV_VAL spirv-val HINTS "$ENV{VULKAN_SDK}/Bin" REQUIRED)
get_filename_component(root "${CMAKE_CURRENT_LIST_DIR}/../../.." ABSOLUTE)
set(compiler "${CMAKE_CURRENT_LIST_DIR}/compiler")
set(output "${CMAKE_BINARY_DIR}/generated")
set(wgsl "${output}/hair-spv/yas.wgsl")
set(spv "${output}/hair-spv/yasUygula.spv")
set(header "${output}/hair_age_shader.hpp")
file(GLOB inputs CONFIGURE_DEPENDS "${root}/src/kil/*.ts")
add_custom_command(OUTPUT "${header}"
    BYPRODUCTS "${wgsl}" "${spv}" "${output}/hair-spv/arcSinCos.spv"
    COMMAND "${CMAKE_COMMAND}" -E make_directory "${output}/hair-spv"
    COMMAND "${NODE_EXECUTABLE}" --experimental-strip-types "${compiler}/extract.mjs" "${wgsl}"
    COMMAND "${HAIR_CARGO}" run --locked --manifest-path "${compiler}/Cargo.toml"
        --target-dir "${output}/hair-cargo" -- "${wgsl}" "${spv}" "${header}" "${HAIR_SPIRV_VAL}"
    DEPENDS "${compiler}/Cargo.toml" "${compiler}/Cargo.lock"
        "${compiler}/src/main.rs" "${compiler}/arc.wgsl" "${compiler}/extract.mjs" ${inputs}
        "${root}/src/yas/yas.ts" "${root}/src/sozlesme/kafa.ts"
        "${root}/src/goz/kirpik_olcu.ts"
    COMMENT "Compiling and validating the hair age and arc passes for Vulkan"
    VERBATIM)
add_custom_target(hair_age_shader DEPENDS "${header}")
add_dependencies(nobody_hair hair_age_shader)
target_link_libraries(nobody_hair PRIVATE Vulkan::Vulkan)
