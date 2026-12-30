skin_test(paint paint)
skin_test(relief relief)
skin_test(age_window window)
add_executable(skin_age_material EXCLUDE_FROM_ALL material.cpp)
target_link_libraries(skin_age_material PRIVATE nobody_skin)
add_executable(skin_atoms_dump atoms.cpp)
target_link_libraries(skin_atoms_dump PRIVATE nobody_skin)
add_test(NAME skin_atoms_parity COMMAND "${NODE_EXECUTABLE}" --experimental-strip-types
    "${CMAKE_CURRENT_SOURCE_DIR}/atoms.mjs" $<TARGET_FILE:skin_atoms_dump>
    WORKING_DIRECTORY "${PROJECT_SOURCE_DIR}")
