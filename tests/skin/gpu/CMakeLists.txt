cmake_minimum_required(VERSION 3.24)
project(nobody_gpu_smoke LANGUAGES CXX)
find_package(Vulkan 1.3 REQUIRED COMPONENTS glslangValidator)

# Build this test separately from the generated skin shaders. Its very small
# programs let failures in uploads, barriers and blend states be isolated.
set(native "${CMAKE_CURRENT_SOURCE_DIR}/../../../native")
add_executable(gpu_smoke smoke.cpp "${native}/skin/gpu.cpp")
target_include_directories(gpu_smoke PRIVATE . "${CMAKE_CURRENT_BINARY_DIR}" "${native}")
target_link_libraries(gpu_smoke PRIVATE Vulkan::Vulkan)
target_compile_features(gpu_smoke PRIVATE cxx_std_20)
if(MSVC)
    target_compile_options(gpu_smoke PRIVATE /bigobj /utf-8 /fp:strict)
endif()

foreach(file probe.comp cover.vert paint.frag fetch.frag)
    get_filename_component(entry "${file}" NAME_WE)
    set(header "${CMAKE_CURRENT_BINARY_DIR}/${entry}.inc")
    add_custom_command(OUTPUT "${header}"
        COMMAND Vulkan::glslangValidator -V --target-env vulkan1.2
            --source-entrypoint main -e "${entry}" --vn "spv_${entry}"
            -o "${header}" "${CMAKE_CURRENT_SOURCE_DIR}/${file}"
        DEPENDS "${file}" VERBATIM)
    target_sources(gpu_smoke PRIVATE "${header}")
endforeach()

enable_testing()
add_test(NAME skin_gpu COMMAND gpu_smoke)
set_tests_properties(skin_gpu PROPERTIES FAIL_REGULAR_EXPRESSION "Validation Error|VUID-|SYNC-HAZARD")
