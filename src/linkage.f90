module linkage
    !! An umbrella module allowing for single-point access to the entire linkage
    !! library.
    use linkage_quaternions
    use linkage_rotation
    use linkage_rigid_body
    use linkage_joints
    use linkage_constraint_rows
    use linkage_elements, only : force_element, force_law, linear_spring, &
        viscous_damper, effort_motor, compliant_stop, motion_constraint, motor_command, &
        motion_profile
    use linkage_mechanism
    use linkage_planar
    use linkage_spatial
    use linkage_reactions
    use linkage_planar_dae
    use linkage_sparse_bdf
    use linkage_solver_results
    use linkage_variational
    use linkage_equations, only : SOLVE_SUCCESS, SOLVE_INVALID_INPUT, &
        SOLVE_DISCONNECTED, SOLVE_SINGULAR, SOLVE_NO_CONVERGENCE, &
        SOLVE_INCONSISTENT, SOLVE_STOPPED
    use linkage_initial_state, only : floating_base_state
    use linkage_nonlinear_solver
    use linkage_nonlin_solvers
    use linkage_simple_solver
    use linkage_constraint_analysis
    use linkage_planar_builder
    use linkage_planar_drawn_builder
    use linkage_planar_dimension_builder
    use linkage_dh
    use linkage_ik
    use nonlin_types, only : iteration_behavior, convergence_history
end module