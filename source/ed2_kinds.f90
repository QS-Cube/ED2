! Integer roles in the LP64 build.  A raw basis label is not a BLAS index.
module ed2_kinds
  use iso_fortran_env, only: int32, int64, error_unit
  implicit none
  private
  public :: basis_int, index_int, blas_int, checked_index

  integer, parameter :: basis_int = int64
  integer, parameter :: index_int = int32
  integer, parameter :: blas_int = int32

  ! ED2 still uses default INTEGER for small site/loop counters and literals.
  ! Reject global -i8/-fdefault-integer-8 even in builds that bypass configure:
  ! those flags do not change an explicitly declared LP64 library interface.
  integer, parameter :: default_integer_must_be_32_bits = &
    1 / merge(1, 0, kind(0) == index_int)

contains
  function checked_index(value, context) result(index)
    integer(basis_int), intent(in) :: value
    character(*), intent(in) :: context
    integer(index_int) :: index
    if (value < 0_basis_int .or. value > int(huge(index), basis_int)) then
      write(error_unit,'(a,a,i0,a)') trim(context), ': ', value, &
        ' is outside the nonnegative 32-bit index range of this LP64 build'
      error stop 1
    end if
    index = int(value, index_int)
  end function checked_index
end module ed2_kinds
