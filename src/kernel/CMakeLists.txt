add_subdirectory(kinematics)
add_subdirectory(core)
add_subdirectory(dynamics)
add_subdirectory(solvers)

set(LINKAGE_KERNEL_SOURCES
    ${LINKAGE_KINEMATICS_SOURCES}
    ${LINKAGE_CORE_SOURCES}
    ${LINKAGE_DYNAMICS_SOURCES}
    ${LINKAGE_SOLVER_SOURCES}
    PARENT_SCOPE
)