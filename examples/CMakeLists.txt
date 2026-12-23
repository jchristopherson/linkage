find_package(fplot 1.11 CONFIG QUIET)
if(NOT fplot_FOUND)
    set(BUILD_TESTING OFF)
    FetchContent_Declare(fplot
        GIT_REPOSITORY https://github.com/jchristopherson/fplot.git
        GIT_TAG v1.12.0
    )
    FetchContent_MakeAvailable(fplot)
    if(NOT TARGET fplot::fplot)
        add_library(fplot::fplot ALIAS fplot)
    endif()
endif()

add_executable(planar_four_bar planar_four_bar.f90)
target_link_libraries(planar_four_bar PRIVATE linkage fplot::fplot)
if(WIN32 AND BUILD_SHARED_LIBS)
    add_custom_command(TARGET planar_four_bar POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy -t
            $<TARGET_FILE_DIR:planar_four_bar>
            $<TARGET_RUNTIME_DLLS:planar_four_bar>
        COMMAND_EXPAND_LISTS
    )
endif()
