add_executable(nobody_pose_dump dump.cpp)
target_link_libraries(nobody_pose_dump PRIVATE nobody_eyes)
add_test(NAME eyes_pose_parity COMMAND "${NODE_EXECUTABLE}" --experimental-strip-types
    "${CMAKE_CURRENT_SOURCE_DIR}/parity.mjs" $<TARGET_FILE:nobody_pose_dump>)
