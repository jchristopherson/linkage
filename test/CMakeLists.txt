foreach(suite IN ITEMS quaternions rotation mechanism planar_dae planar_slider spatial_dae
        elements variational simple joint_initial solver constraint robotics
        builder)
    add_executable(linkage_${suite}_tests
        test_support.f90
        linkage_${suite}_tests.f90
    )
    set_target_properties(linkage_${suite}_tests PROPERTIES
        Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/${suite}_mod"
    )
    target_link_libraries(linkage_${suite}_tests PRIVATE linkage)
    if(WIN32 AND BUILD_SHARED_LIBS)
        add_custom_command(TARGET linkage_${suite}_tests POST_BUILD
            COMMAND ${CMAKE_COMMAND}
                "-Ddestination=$<TARGET_FILE_DIR:linkage_${suite}_tests>"
                "-Ddlls=$<TARGET_RUNTIME_DLLS:linkage_${suite}_tests>"
                -P "${PROJECT_SOURCE_DIR}/configure/copy_runtime_dlls.cmake"
            VERBATIM
        )
    endif()
    add_test(NAME linkage.${suite} COMMAND linkage_${suite}_tests)
endforeach()

add_test(NAME linkage.builder_inertia COMMAND linkage_builder_tests inertia)
set_tests_properties(linkage.builder_inertia PROPERTIES
    PASS_REGULAR_EXPRESSION "planar builder: link inertia required")
add_test(NAME linkage.invalid_frame COMMAND linkage_mechanism_tests frame)
set_tests_properties(linkage.invalid_frame PROPERTIES
    PASS_REGULAR_EXPRESSION "mechanism: invalid attachment index")
add_test(NAME linkage.tilted_axis COMMAND linkage_mechanism_tests axis)
set_tests_properties(linkage.tilted_axis PROPERTIES
    PASS_REGULAR_EXPRESSION "planar reduction: incompatible revolute axes")
add_test(NAME linkage.invalid_slider_axes COMMAND linkage_planar_slider_tests invalid_axes)
set_tests_properties(linkage.invalid_slider_axes PROPERTIES
    PASS_REGULAR_EXPRESSION "planar reduction: incompatible prismatic axes")
add_test(NAME linkage.invalid_inertia COMMAND linkage_mechanism_tests inertia)
set_tests_properties(linkage.invalid_inertia PROPERTIES
    PASS_REGULAR_EXPRESSION "rigid body: inertia not positive definite")
add_test(NAME linkage.invalid_results COMMAND linkage_planar_dae_tests layout)
set_tests_properties(linkage.invalid_results PROPERTIES
    PASS_REGULAR_EXPRESSION "results: incorrect GGL state size")
add_test(NAME linkage.ground_moment COMMAND linkage_planar_dae_tests ground)
set_tests_properties(linkage.ground_moment PROPERTIES
    PASS_REGULAR_EXPRESSION "planar mechanism: ground has no mass center")
add_test(NAME linkage.unknown_potential COMMAND linkage_elements_tests unknown_energy)
set_tests_properties(linkage.unknown_potential PROPERTIES
    PASS_REGULAR_EXPRESSION "element: potential energy unavailable")
add_test(NAME linkage.invalid_stop COMMAND linkage_elements_tests invalid_stop)
set_tests_properties(linkage.invalid_stop PROPERTIES
    PASS_REGULAR_EXPRESSION "element: negative stop parameter")
add_test(NAME linkage.invalid_stop_mount COMMAND linkage_elements_tests invalid_stop_mount)
set_tests_properties(linkage.invalid_stop_mount PROPERTIES
    PASS_REGULAR_EXPRESSION "element: conflicting joint mounts")
add_test(NAME linkage.invalid_stop_angle COMMAND linkage_elements_tests invalid_stop_angle)
set_tests_properties(linkage.invalid_stop_angle PROPERTIES
    PASS_REGULAR_EXPRESSION "element: spatial stop outside principal angle")
add_test(NAME linkage.dh_invalid_kind COMMAND linkage_robotics_tests kind)
set_tests_properties(linkage.dh_invalid_kind PROPERTIES
    PASS_REGULAR_EXPRESSION "DH chain: invalid joint kind")
add_test(NAME linkage.dh_invalid_convention COMMAND linkage_robotics_tests convention)
set_tests_properties(linkage.dh_invalid_convention PROPERTIES
    PASS_REGULAR_EXPRESSION "DH chain: invalid convention")
add_test(NAME linkage.dh_invalid_coordinates COMMAND linkage_robotics_tests coordinates)
set_tests_properties(linkage.dh_invalid_coordinates PROPERTIES
    PASS_REGULAR_EXPRESSION "DH chain: incorrect coordinate count")
add_test(NAME linkage.dh_invalid_bodies COMMAND linkage_robotics_tests bodies)
set_tests_properties(linkage.dh_invalid_bodies PROPERTIES
    PASS_REGULAR_EXPRESSION "DH chain: incorrect body count")
add_test(NAME linkage.dh_invalid_body_poses COMMAND linkage_robotics_tests body_poses)
set_tests_properties(linkage.dh_invalid_body_poses PROPERTIES
    PASS_REGULAR_EXPRESSION "DH chain: incorrect body pose count")
add_test(NAME linkage.dh_nonfinite COMMAND linkage_robotics_tests nonfinite)
set_tests_properties(linkage.dh_nonfinite PROPERTIES
    PASS_REGULAR_EXPRESSION "DH chain: nonfinite parameters")