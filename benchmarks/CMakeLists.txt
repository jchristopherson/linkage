add_executable(variational_benchmark variational_benchmark.f90)
target_link_libraries(variational_benchmark PRIVATE linkage)
if(WIN32 AND BUILD_SHARED_LIBS)
    add_custom_command(TARGET variational_benchmark POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy -t
            $<TARGET_FILE_DIR:variational_benchmark>
            $<TARGET_RUNTIME_DLLS:variational_benchmark>
        COMMAND_EXPAND_LISTS
    )
endif()