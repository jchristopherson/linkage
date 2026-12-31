add_executable(variational_benchmark variational_benchmark.f90)
target_link_libraries(variational_benchmark PRIVATE linkage)
if(WIN32 AND BUILD_SHARED_LIBS)
    add_custom_command(TARGET variational_benchmark POST_BUILD
        COMMAND ${CMAKE_COMMAND}
            "-Ddestination=$<TARGET_FILE_DIR:variational_benchmark>"
            "-Ddlls=$<TARGET_RUNTIME_DLLS:variational_benchmark>"
            -P "${PROJECT_SOURCE_DIR}/configure/copy_runtime_dlls.cmake"
        VERBATIM
    )
endif()

add_executable(joint_stop_benchmark joint_stop_benchmark.f90)
target_link_libraries(joint_stop_benchmark PRIVATE linkage)
if(WIN32 AND BUILD_SHARED_LIBS)
    add_custom_command(TARGET joint_stop_benchmark POST_BUILD
        COMMAND ${CMAKE_COMMAND}
            "-Ddestination=$<TARGET_FILE_DIR:joint_stop_benchmark>"
            "-Ddlls=$<TARGET_RUNTIME_DLLS:joint_stop_benchmark>"
            -P "${PROJECT_SOURCE_DIR}/configure/copy_runtime_dlls.cmake"
        VERBATIM
    )
endif()