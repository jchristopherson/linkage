add_subdirectory(creation)
add_subdirectory(robotics)

set(LINKAGE_APPLICATION_SOURCES
    ${LINKAGE_CREATION_SOURCES}
    ${LINKAGE_ROBOTICS_SOURCES}
    PARENT_SCOPE
)