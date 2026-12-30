# Deliberately separate from nobody_skin. The recorder implements the same
# Gpu API so CI can check pass setup independently of Vulkan device support.
add_executable(skin_pass_trace
    trace.cpp
    "${PROJECT_SOURCE_DIR}/native/skin/passes.cpp"
    "${PROJECT_SOURCE_DIR}/native/skin/atlas/bolge.cpp")
target_link_libraries(skin_pass_trace PRIVATE nobody_common)
add_dependencies(skin_pass_trace nobody_tables)
add_test(NAME skin_pass_parity
    COMMAND "${NODE_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/parity.mjs" $<TARGET_FILE:skin_pass_trace>
    WORKING_DIRECTORY "${PROJECT_SOURCE_DIR}")
