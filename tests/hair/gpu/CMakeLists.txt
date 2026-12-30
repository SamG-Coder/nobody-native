# Optional because this probe actually dispatches compute on a Vulkan card.
# cmake -S . -B build -DNOBODY_HAIR_GPU_TEST=ON
# cmake --build build --config Release --target nobody_hair_gpu
# ctest --test-dir build -C Release -R hair_gpu --output-on-failure -V
option(NOBODY_HAIR_GPU_TEST "Check native strand geometry against kil.wgsl on Vulkan" OFF)
if(NOT NOBODY_HAIR_GPU_TEST)
    return()
endif()

find_program(PROBE_CARGO cargo REQUIRED)
find_program(PROBE_SPIRV_VAL spirv-val HINTS "$ENV{VULKAN_SDK}/Bin" REQUIRED)
set(probe_dir "${CMAKE_CURRENT_BINARY_DIR}/probe")
set(compiler_dir "${CMAKE_CURRENT_BINARY_DIR}/compiler")
set(skin_dir "${CMAKE_CURRENT_SOURCE_DIR}/../../../native/skin")
# Use the same locked build-time WGSL translator as the C++ skin pipeline.
# Keep this test's crate, generated binaries and includes out of that pipeline.
foreach(file IN ITEMS Cargo.toml Cargo.lock)
    configure_file("${skin_dir}/shaders/${file}" "${compiler_dir}/${file}" COPYONLY)
endforeach()
configure_file(compile.rs "${compiler_dir}/src/main.rs" COPYONLY)
set(compiler "${compiler_dir}/target/debug/nobody-skin-shaders${CMAKE_EXECUTABLE_SUFFIX}")
add_custom_command(OUTPUT "${compiler}"
    COMMAND "${PROBE_CARGO}" build --locked --manifest-path "${compiler_dir}/Cargo.toml"
            --target-dir "${compiler_dir}/target"
    DEPENDS "${compiler_dir}/src/main.rs" "${compiler_dir}/Cargo.toml" "${compiler_dir}/Cargo.lock"
    VERBATIM)
add_custom_target(nobody_hair_probe_compiler DEPENDS "${compiler}")
add_executable(nobody_hair_gpu compare.cpp maps.cpp "${skin_dir}/gpu.cpp")
add_dependencies(nobody_hair_gpu nobody_hair_probe_compiler)
target_include_directories(nobody_hair_gpu BEFORE PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}")
target_link_libraries(nobody_hair_gpu PRIVATE nobody_hair Vulkan::Vulkan)

add_test(NAME hair_gpu_extract COMMAND "${NODE_EXECUTABLE}" --experimental-strip-types
    "${CMAKE_CURRENT_SOURCE_DIR}/extract.mjs" "${probe_dir}" "${HAIR_ORACLE}")
set_tests_properties(hair_gpu_extract PROPERTIES FIXTURES_REQUIRED hair_oracle
    FIXTURES_SETUP hair_probe_sources)
add_test(NAME hair_gpu_map_sources COMMAND "${NODE_EXECUTABLE}" --experimental-strip-types
    "${CMAKE_CURRENT_SOURCE_DIR}/maps.mjs" "${probe_dir}" "${HAIR_ORACLE}")
set_tests_properties(hair_gpu_map_sources PROPERTIES FIXTURES_REQUIRED hair_oracle
    FIXTURES_SETUP hair_map_sources)
add_test(NAME hair_gpu_compile COMMAND "${compiler}" "${probe_dir}")
set_tests_properties(hair_gpu_compile PROPERTIES FIXTURES_REQUIRED "hair_probe_sources;hair_map_sources"
    FIXTURES_SETUP hair_probe_spv)
foreach(entry IN ITEMS donustur ayvaUret kokYas tauYas)
    add_test(NAME hair_gpu_validate_${entry} COMMAND "${PROBE_SPIRV_VAL}"
        --target-env vulkan1.1 "${probe_dir}/${entry}.spv")
    set_tests_properties(hair_gpu_validate_${entry} PROPERTIES FIXTURES_REQUIRED hair_probe_spv
        FIXTURES_SETUP hair_probe_ready)
endforeach()
add_test(NAME hair_gpu_age_maps COMMAND nobody_hair_gpu "${probe_dir}" "${HAIR_ORACLE}" --maps)
set_tests_properties(hair_gpu_age_maps PROPERTIES FIXTURES_REQUIRED "hair_probe_ready;hair_age_oracle"
    RESOURCE_LOCK hair_probe_vulkan)
foreach(mm IN ITEMS 350 128 80)
    add_test(NAME hair_gpu_${mm}mm COMMAND nobody_hair_gpu "${probe_dir}" "${HAIR_ORACLE}" ${mm})
    set_tests_properties(hair_gpu_${mm}mm PROPERTIES FIXTURES_REQUIRED hair_probe_ready
        RESOURCE_LOCK hair_probe_vulkan)
endforeach()
# Keep the same planted head at every age. Feed the age shader the original
# worker's supplemental rows, then compare both geometry paths on its output.
# This isolates coordinate and radius errors from changes in the head/age solver.
function(hair_age_probe age mm)
    set(name "hair_gpu_age${age}_${mm}mm")
    add_test(NAME ${name} COMMAND nobody_hair_gpu "${probe_dir}" "${HAIR_ORACLE}" ${mm} ${age})
    set_tests_properties(${name} PROPERTIES FIXTURES_REQUIRED "hair_probe_ready;hair_age_oracle"
        RESOURCE_LOCK hair_probe_vulkan)
endfunction()
foreach(age IN ITEMS 8 17 24 43 62 90)
    hair_age_probe(${age} 350)
endforeach()
foreach(age IN ITEMS 8 72 90)
    hair_age_probe(${age} 80)
endforeach()
foreach(age IN ITEMS 72 82)
    hair_age_probe(${age} 128)
endforeach()
