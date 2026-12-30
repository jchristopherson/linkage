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

foreach(example IN ITEMS planar_four_bar planar_slider_crank conical_pendulum compliant_arm
        solver_comparison watt_linkage stewart_platform)
    add_executable(${example} ${example}.f90)
    target_link_libraries(${example} PRIVATE linkage fplot::fplot)
    if(WIN32 AND BUILD_SHARED_LIBS)
        add_custom_command(TARGET ${example} POST_BUILD
            COMMAND ${CMAKE_COMMAND}
                "-Ddestination=$<TARGET_FILE_DIR:${example}>"
                "-Ddlls=$<TARGET_RUNTIME_DLLS:${example}>"
                -P "${PROJECT_SOURCE_DIR}/configure/copy_runtime_dlls.cmake"
            VERBATIM
        )
    endif()
endforeach()
