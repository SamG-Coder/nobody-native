add_executable(nobody_mouth_dump dump.cpp)
target_link_libraries(nobody_mouth_dump PRIVATE nobody_mouth)
add_test(NAME mouth_parity COMMAND "${NODE_EXECUTABLE}" --experimental-strip-types
    "${CMAKE_CURRENT_SOURCE_DIR}/parity.mjs" $<TARGET_FILE:nobody_mouth_dump>)
add_executable(nobody_mouth_placement placement.cpp)
target_link_libraries(nobody_mouth_placement PRIVATE nobody_mouth)
add_test(NAME mouth_placement COMMAND nobody_mouth_placement)
