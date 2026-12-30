function(body_test component script)
    set(check "nobody_body_${component}")
    add_executable(${check} "${component}/check.cpp")
    target_link_libraries(${check} PRIVATE nobody_body)
    add_test(NAME "body_${component}_parity"
        COMMAND "${NODE_EXECUTABLE}" --experimental-strip-types
            "${CMAKE_CURRENT_SOURCE_DIR}/${component}/${script}.mjs" $<TARGET_FILE:${check}>)
endfunction()
body_test(field parity)
body_test(cloth oracle)
body_test(surface oracle)
add_executable(nobody_body_assembly assembly/check.cpp)
target_link_libraries(nobody_body_assembly PRIVATE nobody_body)
add_test(NAME body_assembly COMMAND nobody_body_assembly 8 24 58 90)
