foreach(test IN ITEMS solver folds controls equilibrium parity)
    set(probe "tissue_${test}")
    add_executable(${probe} ${test}.cpp)
    target_link_libraries(${probe} PRIVATE nobody_tissue)
    add_test(NAME ${probe} COMMAND "${NODE_EXECUTABLE}" --experimental-strip-types
        "${CMAKE_CURRENT_SOURCE_DIR}/${test}.mjs" $<TARGET_FILE:${probe}>)
    set_tests_properties(${probe} PROPERTIES TIMEOUT 600)
endforeach()
