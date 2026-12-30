cmake_minimum_required(VERSION 3.25)
project(NobodyMouthOracle LANGUAGES CXX)
find_package(Vulkan REQUIRED)
find_program(NODE node REQUIRED)
find_program(CARGO cargo REQUIRED)
find_program(SPIRV_VAL spirv-val HINTS "$ENV{VULKAN_SDK}/Bin" REQUIRED)
get_filename_component(ROOT "../../.." ABSOLUTE)
set(NATIVE "${ROOT}/native")

# Reuse the shader tool's pinned Naga version and dependency lock in a private
# build directory. Keep the oracle out of production and the main CTest suite.
foreach(file IN ITEMS Cargo.toml Cargo.lock)
    configure_file("${NATIVE}/skin/shaders/${file}" "compiler/${file}" COPYONLY)
endforeach()
configure_file(compiler.rs compiler/src/main.rs COPYONLY)

add_executable(material_check compare.cpp "${NATIVE}/skin/gpu.cpp"
    "${NATIVE}/mouth/age.cpp" "${NATIVE}/mouth/arch.cpp"
    "${NATIVE}/mouth/teeth.cpp" "${NATIVE}/mouth/lips.cpp"
    "${NATIVE}/mouth/material.cpp" "${NATIVE}/mouth/lip_detail.cpp")
target_include_directories(material_check PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}" "${NATIVE}")
target_compile_features(material_check PRIVATE cxx_std_20)
target_link_libraries(material_check PRIVATE Vulkan::Vulkan)
if(MSVC)
    target_compile_options(material_check PRIVATE /utf-8 /permissive- /fp:strict)
    target_compile_definitions(material_check PRIVATE NOMINMAX)
else()
    target_compile_options(material_check PRIVATE -ffp-contract=off)
endif()

add_custom_target(verify
    COMMAND "${NODE}" --experimental-strip-types "${CMAKE_CURRENT_SOURCE_DIR}/reference.mjs"
    COMMAND "${CARGO}" run --locked --manifest-path compiler/Cargo.toml -- oracle lips
    COMMAND "${SPIRV_VAL}" --target-env vulkan1.1 oracle.spv
    COMMAND "${SPIRV_VAL}" --target-env vulkan1.1 lips.spv
    COMMAND "$<TARGET_FILE:material_check>"
    DEPENDS material_check
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
    VERBATIM)
