# Executables in the same directory may be linked concurrently.
file(LOCK "${destination}/.linkage-dll-copy.lock"
    GUARD PROCESS TIMEOUT 120 RESULT_VARIABLE lock_result)
if(NOT lock_result STREQUAL "0")
    message(FATAL_ERROR "Could not lock DLL destination ${destination}: ${lock_result}")
endif()

foreach(dll IN LISTS dlls)
    get_filename_component(dll_directory "${dll}" DIRECTORY)
    if(NOT dll_directory STREQUAL destination)
        get_filename_component(dll_name "${dll}" NAME)
        file(COPY_FILE "${dll}" "${destination}/${dll_name}" ONLY_IF_DIFFERENT)
    endif()
endforeach()
