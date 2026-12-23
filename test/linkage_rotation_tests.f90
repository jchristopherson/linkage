! Copyright (c) 2022-2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program linkage_rotation_tests
    use iso_fortran_env, only : real64
    use linkage
    use test_support, only : check_close, finish_tests
    implicit none
    real(real64), parameter :: pi = acos(-1.0d0)
    real(real64) :: r(3,3), h(4,4), eye(3,3), eye4(4,4)
    real(real64) :: x(3), y(3), z(3), axis(3), angle, angles(7)
    real(real64) :: omega(3), alpha(3), v(3), a(3), origin(3), point(3)
    real(real64) :: result4(4), expected(3)
    type(quaternion) :: q
    integer :: i, j

    eye = 0.0d0
    eye4 = 0.0d0
    do i = 1, 3
        eye(i,i) = 1.0d0
        eye4(i,i) = 1.0d0
    end do
    eye4(4,4) = 1.0d0
    x = [1.0d0, 0.0d0, 0.0d0]
    y = [0.0d0, 1.0d0, 0.0d0]
    z = [0.0d0, 0.0d0, 1.0d0]
    call check_close('x quarter turn', matmul(rotate_x(pi/2.0d0), y), z)
    call check_close('y quarter turn', matmul(rotate_y(pi/2.0d0), z), x)
    call check_close('z quarter turn', matmul(rotate_z(pi/2.0d0), x), y)
    angles = [0.0d0, 1.0d-12, -1.0d-12, pi/2.0d0, pi, -pi, 2.0d0*pi]
    do i = 1, size(angles)
        do j = 1, 3
            select case (j)
            case (1)
                r = rotate_x(angles(i))
                h = homogeneous_rotation_x(angles(i))
            case (2)
                r = rotate_y(angles(i))
                h = homogeneous_rotation_y(angles(i))
            case (3)
                r = rotate_z(angles(i))
                h = homogeneous_rotation_z(angles(i))
            end select
            call check_close('orthogonal rotation', &
                reshape(matmul(transpose(r), r), [9]), reshape(eye, [9]))
            call check_close('homogeneous rotation block', &
                reshape(h(1:3,1:3), [9]), reshape(r, [9]))
            call check_close('homogeneous rotation last row', &
                h(4,:), eye4(4,:))
            call check_close('homogeneous rotation last column', h(:,4), eye4(:,4))
        end do
    end do
    ! A rotated frame is provided by its columns.
    h = homogeneous_rotation_z(0.7d0)
    r = rotate(h(1:3,1), h(1:3,2), h(1:3,3))
    call check_close('rotate default parent', reshape(r, [9]), &
        reshape(h(1:3,1:3), [9]))
    r = rotate(y, -x, z, y, -x, z)
    call check_close('rotate matching frames', reshape(r, [9]), &
        reshape(eye, [9]))
    h = translate(2.0d0, -3.0d0, 4.0d0)
    call check_close('scalar translation', matmul(h, [x, 1.0d0]), &
        [3.0d0, -3.0d0, 4.0d0, 1.0d0])
    call check_close('vector translation', reshape(translate([2.0d0, -3.0d0, &
        4.0d0]), [16]), reshape(h, [16]))
    call check_close('zero translation', reshape(translate([0.0d0, 0.0d0, &
        0.0d0]), [16]), reshape(eye4, [16]))
    call check_close('skew cross product', matmul(to_skew_symmetric(x), y), z)
    call check_close('skew antisymmetry', reshape(to_skew_symmetric([2.0d0, &
        -3.0d0, 4.0d0]) + transpose(to_skew_symmetric([2.0d0, -3.0d0, &
        4.0d0])), [9]), reshape(0.0d0 * eye, [9]))

    omega = [0.5d0, -1.0d0, 2.0d0]
    alpha = [-0.3d0, 0.7d0, 1.2d0]
    v = [3.0d0, -2.0d0, 1.0d0]
    a = [-1.0d0, 4.0d0, 2.0d0]
    origin = [1.0d0, 2.0d0, -1.0d0]
    point = [-2.0d0, 1.0d0, 3.0d0]
    expected = v + cross(omega, point - origin)
    result4 = matmul(velocity_transform(omega, v, origin), [point, 1.0d0])
    call check_close('velocity transform', result4, [expected, 0.0d0])
    expected = a + cross(alpha, point-origin) + &
        cross(omega, cross(omega, point-origin))
    result4 = matmul(acceleration_transform(alpha, omega, a, origin), &
        [point, 1.0d0])
    call check_close('acceleration transform', result4, [expected, 0.0d0])
    result4 = matmul(acceleration_transform(0.0d0*alpha, 0.0d0*omega, a, &
        origin), [point, 1.0d0])
    call check_close('translation-only acceleration', result4, [a, 0.0d0])

    do i = 1, size(angles)
        r = rotate_z(angles(i))
        call to_angle_axis(r, angle, axis)
        q = quaternion(angle, axis)
        call check_close('matrix angle-axis round trip', &
            reshape(q%to_matrix(), [9]), reshape(r, [9]), 1.0d-9)
        call check_close('matrix angle-axis unit axis', [norm2(axis)], [1.0d0])
    end do
    call to_angle_axis(rotate_y(1.0d-12), angle, axis)
    call check_close('small matrix angle', [angle / 1.0d-12], [1.0d0])
    call check_close('small matrix axis', axis, y)
    axis = [1.0d0, 2.0d0, -3.0d0] / sqrt(14.0d0)
    q = quaternion(pi, axis)
    r = q%to_matrix()
    call to_angle_axis(r, angle, axis)
    q = quaternion(angle, axis)
    call check_close('arbitrary half turn', reshape(q%to_matrix(), [9]), &
        reshape(r, [9]), 1.0d-8)
    call finish_tests()

contains
    pure function cross(a, b) result(c)
        real(real64), intent(in) :: a(3)
        real(real64), intent(in) :: b(3)
        real(real64) :: c(3)

        c = [a(2)*b(3)-a(3)*b(2), a(3)*b(1)-a(1)*b(3), &
            a(1)*b(2)-a(2)*b(1)]
    end function
end program
