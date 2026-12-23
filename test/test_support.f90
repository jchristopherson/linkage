! Copyright (c) 2022-2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module test_support
    use iso_fortran_env, only : real64, error_unit
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    implicit none
    private
    public :: check_close
    public :: finish_tests

    integer :: failures = 0

contains
    subroutine check_close(name, actual, expected, tolerance)
        character(*), intent(in) :: name
        real(real64), intent(in) :: actual(:)
        real(real64), intent(in) :: expected(:)
        real(real64), intent(in), optional :: tolerance
        real(real64) :: tol

        tol = 1.0d-12
        if (present(tolerance)) tol = tolerance
        if (size(actual) /= size(expected)) then
            write(error_unit, '(a)') 'FAIL: '//name//' (shape mismatch)'
            failures = failures + 1
        else if (.not. all(ieee_is_finite(actual))) then
            write(error_unit, '(a,*(es24.16,1x))') &
                'FAIL: '//name//' (nonfinite): ', actual
            failures = failures + 1
        else if (any(abs(actual - expected) > &
            tol * max(1.0d0, abs(expected)))) then
            write(error_unit, '(a)') 'FAIL: '//name
            write(error_unit, '(a,*(es24.16,1x))') '  actual:   ', actual
            write(error_unit, '(a,*(es24.16,1x))') '  expected: ', expected
            failures = failures + 1
        end if
    end subroutine

    subroutine finish_tests()
        if (failures /= 0) then
            write(error_unit, '(i0,a)') failures, ' test(s) failed'
            error stop 1
        end if
    end subroutine
end module
