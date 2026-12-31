! Copyright (c) 2022-2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program linkage_quaternions_tests
    use iso_fortran_env, only : real64
    use linkage
    use test_support, only : check_close, finish_tests
    implicit none
    real(real64), parameter :: pi = acos(-1.0d0)
    real(real64) :: angle, axis(3), roll, pitch, yaw, r(3,3)
    real(real64) :: point(3), rotated(3)
    real(real64) :: angles(6)
    type(quaternion) :: q, p, t
    integer :: i

    q = [1.0d0, 2.0d0, 3.0d0, 4.0d0]
    p = quaternion([5.0d0, -2.0d0, 1.0d0, 3.0d0])
    call check_close('array assignment', q%to_array(), &
        [1.0d0, 2.0d0, 3.0d0, 4.0d0])
    t = q
    call check_close('quaternion assignment', t%to_array(), q%to_array())
    t = q + p
    call check_close('addition', t%to_array(), [6.0d0, 0.0d0, 4.0d0, 7.0d0])
    t = q - p
    call check_close('subtraction', t%to_array(), &
        [-4.0d0, 4.0d0, 2.0d0, 1.0d0])
    t = -q
    call check_close('negation', t%to_array(), -q%to_array())
    t = 2.0d0 * q
    call check_close('left scalar multiplication', t%to_array(), &
        2.0d0 * q%to_array())
    t = q * 2.0d0
    call check_close('right scalar multiplication', t%to_array(), &
        2.0d0 * q%to_array())
    t = q / 2.0d0
    call check_close('scalar division', t%to_array(), q%to_array() / 2.0d0)
    t = q * p
    call check_close('Hamilton product', t%to_array(), &
        [-6.0d0, 13.0d0, 2.0d0, 31.0d0])
    t = p * q
    call check_close('noncommutative product', t%to_array(), &
        [-6.0d0, 3.0d0, 30.0d0, 15.0d0])
    t = q * [1.0d0, -1.0d0, 2.0d0]
    call check_close('vector product', t%to_array(), &
        [-7.0d0, 11.0d0, -1.0d0, -3.0d0])
    t = conjg(q)
    call check_close('conjugate', t%to_array(), &
        [1.0d0, -2.0d0, -3.0d0, -4.0d0])
    call check_close('real', [real(q)], [1.0d0])
    call check_close('imaginary', aimag(q), [2.0d0, 3.0d0, 4.0d0])
    call check_close('dot product', [dot_product(q, p)], [16.0d0])
    call check_close('norm', [abs(q)], [sqrt(30.0d0)])
    t = q * inverse(q)
    call check_close('inverse', t%to_array(), [1.0d0, 0.0d0, 0.0d0, 0.0d0])
    t = (q / p) * p
    call check_close('quaternion division', t%to_array(), q%to_array())
    t = q
    call t%normalize()
    call check_close('normalize', [abs(t)], [1.0d0])
    q = quaternion([1.0d200, 1.0d200, 0.0d0, 0.0d0])
    call check_close('large norm', [abs(q) / 1.0d200], [sqrt(2.0d0)])
    t = q * inverse(q)
    call check_close('large inverse', t%to_array(), &
        [1.0d0, 0.0d0, 0.0d0, 0.0d0])
    q = quaternion([1.0d-200, 1.0d-200, 0.0d0, 0.0d0])
    call check_close('small norm', [abs(q) / 1.0d-200], [sqrt(2.0d0)])
    t = q * inverse(q)
    call check_close('small inverse', t%to_array(), &
        [1.0d0, 0.0d0, 0.0d0, 0.0d0])
    call q%normalize()
    call check_close('normalize small quaternion', [abs(q)], [1.0d0])

    q = quaternion([0.3d0, -0.5d0, 0.7d0, 0.2d0])
    t = exp(log(q))
    call check_close('exp log round trip', t%to_array(), q%to_array())
    t = q**2
    p = q * q
    call check_close('integer power', t%to_array(), p%to_array())
    t = q**(-2)
    t = t * p
    call check_close('negative integer power', t%to_array(), &
        [1.0d0, 0.0d0, 0.0d0, 0.0d0])
    t = q**0.5d0
    t = t * t
    call check_close('real power', t%to_array(), q%to_array())
    q = quaternion([2.0d0, 0.0d0, 0.0d0, 0.0d0])
    t = exp(q)
    call check_close('exponential of real quaternion', t%to_array(), &
        [exp(2.0d0), 0.0d0, 0.0d0, 0.0d0])
    t = log(q)
    call check_close('logarithm of positive real quaternion', t%to_array(), &
        [log(2.0d0), 0.0d0, 0.0d0, 0.0d0])
    q = quaternion([1.0d0, 1.0d-200, 0.0d0, 0.0d0])
    t = log(q)
    call check_close('logarithm near positive real', [t%x / 1.0d-200], [1.0d0])
    t = q**0.5d0
    call check_close('real power near positive real', [t%x / 1.0d-200], [0.5d0])
    q = quaternion([2.0d0, 0.0d0, 0.0d0, 0.0d0])
    t = q**3
    call check_close('power of real quaternion', t%to_array(), &
        [8.0d0, 0.0d0, 0.0d0, 0.0d0])
    q = quaternion([-2.0d0, 0.0d0, 0.0d0, 0.0d0])
    t = log(q)
    call check_close('logarithm of negative real', t%to_array(), &
        [log(2.0d0), pi, 0.0d0, 0.0d0])
    t = q**0.5d0
    call check_close('square root of negative real', t%to_array(), &
        [0.0d0, sqrt(2.0d0), 0.0d0, 0.0d0])
    t = q**3
    call check_close('integer power of negative real', t%to_array(), &
        [-8.0d0, 0.0d0, 0.0d0, 0.0d0])
    q = quaternion([-1.0d0, 0.0d0, 1.0d-200, 0.0d0])
    t = log(q)
    call check_close('logarithm near negative real', t%to_array(), &
        [0.0d0, 0.0d0, pi, 0.0d0])
    t = q**0.5d0
    call check_close('square root near negative real', t%to_array(), &
        [0.0d0, 0.0d0, 1.0d0, 0.0d0])
    q = quaternion([-1.0d0, 0.0d0, 0.0d0, 0.0d0])
    t = q**(-huge(0)-1)
    call check_close('minimum integer exponent', t%to_array(), &
        [1.0d0, 0.0d0, 0.0d0, 0.0d0])
    q = quaternion([0.0d0, 0.0d0, 0.0d0, 0.0d0])
    t = q**0
    call check_close('zero to zeroth integer power', t%to_array(), &
        [1.0d0, 0.0d0, 0.0d0, 0.0d0])
    t = q**0.0d0
    call check_close('zero to zeroth real power', t%to_array(), &
        [1.0d0, 0.0d0, 0.0d0, 0.0d0])
    t = q**0.5d0
    call check_close('zero to positive real power', t%to_array(), &
        [0.0d0, 0.0d0, 0.0d0, 0.0d0])

    angles = [0.0d0, 1.0d-10, pi / 2.0d0, pi, -pi / 2.0d0, 2.0d0*pi]
    do i = 1, size(angles)
        q = quaternion(angles(i), [1.0d0, 0.0d0, 0.0d0])
        r = q%to_matrix()
        call check_close('axis-angle to matrix', reshape(r, [9]), &
            reshape(rotate_x(angles(i)), [9]))
        p = quaternion(r)
        call check_close('matrix quaternion round trip', &
            reshape(p%to_matrix(), [9]), reshape(r, [9]))
    end do
    do i = 1, 3
        axis = 0.0d0
        axis(i) = 1.0d0
        q = quaternion(pi, axis)
        r = q%to_matrix()
        p = quaternion(r)
        call check_close('half turn matrix branch', &
            reshape(p%to_matrix(), [9]), reshape(r, [9]))
    end do
    q = quaternion(0.7d0, [0.0d0,0.0d0,1.0d0])
    point = [1.0d0,2.0d0,3.0d0]
    rotated = q%rotate(point)
    r = q%to_matrix()
    call check_close('quaternion vector rotation', rotated, &
        matmul(r, point))
    q = quaternion(0.7d0, [0.0d0, 0.0d0, 1.0d0])
    p = 3.0d0 * q
    call p%to_angle_axis(angle, axis)
    call check_close('scaled quaternion angle', [angle], [0.7d0])
    call check_close('scaled quaternion axis', axis, [0.0d0, 0.0d0, 1.0d0])
    q = quaternion(0.0d0, [1.0d0, 0.0d0, 0.0d0])
    call q%to_angle_axis(angle, axis)
    call check_close('identity quaternion angle', [angle], [0.0d0])
    call check_close('identity quaternion axis norm', [norm2(axis)], [1.0d0])
    q = quaternion(1.0d-200, [0.0d0, 1.0d0, 0.0d0])
    call q%to_angle_axis(angle, axis)
    call check_close('tiny quaternion angle', [angle / 1.0d-200], [1.0d0])
    call check_close('tiny quaternion axis', axis, [0.0d0, 1.0d0, 0.0d0])
    q = quaternion(0.4d0, [0.0d0, 0.0d0, 1.0d0]) * &
        quaternion(-0.3d0, [0.0d0, 1.0d0, 0.0d0]) * &
        quaternion(0.2d0, [1.0d0, 0.0d0, 0.0d0])
    call q%to_roll_pitch_yaw(roll, pitch, yaw)
    call check_close('roll pitch yaw', [roll, pitch, yaw], &
        [0.2d0, -0.3d0, 0.4d0])
    q = quaternion(pi / 2.0d0, [0.0d0, 1.0d0, 0.0d0])
    call q%to_roll_pitch_yaw(roll, pitch, yaw)
    call check_close('gimbal lock pitch', [pitch], [pi / 2.0d0], 1.0d-8)
    q = quaternion(-pi / 2.0d0, [0.0d0, 1.0d0, 0.0d0])
    call q%to_roll_pitch_yaw(roll, pitch, yaw)
    call check_close('negative gimbal lock pitch', [pitch], &
        [-pi / 2.0d0], 1.0d-8)
    call finish_tests()
end program
