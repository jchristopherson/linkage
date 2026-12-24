module linkage
    !! An umbrella module allowing for single-point access to the entire linkage
    !! library.
    use linkage_quaternions
    use linkage_rotation
    use linkage_rigid_body
    use linkage_joints
    use linkage_elements, only : force_element, motor_command, motion_profile
    use linkage_mechanism
    use linkage_planar
    use linkage_spatial
    use linkage_reactions
    use linkage_planar_dae
    use linkage_sparse_bdf
    use linkage_solver_results
    use linkage_variational
    use linkage_initial_state
    use linkage_simple_solver
end module