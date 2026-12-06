! Integer roles in the LP64 build. Raw labels and CSR offsets are not BLAS indices.
module ed2_kinds
  use iso_fortran_env, only: int32, int64, error_unit
  implicit none
  private
  public :: basis_int, offset_int, index_int, blas_int, checked_index
  public :: checked_offset_add, checked_offset_product

  integer, parameter :: basis_int = int64
  integer, parameter :: offset_int = int64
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

  function checked_offset_add(a, b, context) result(value)
    integer(offset_int), intent(in) :: a, b
    character(*), intent(in) :: context
    integer(offset_int) :: value
    if (a < 0_offset_int .or. b < 0_offset_int) then
      write(error_unit,'(a,a)') trim(context), ': negative offset operand'
      error stop 1
    end if
    if (a > huge(value) - b) then
      write(error_unit,'(a,a)') trim(context), ': 64-bit offset addition overflow'
      error stop 1
    end if
    value = a + b
  end function checked_offset_add

  function checked_offset_product(a, b, context) result(value)
    integer(offset_int), intent(in) :: a, b
    character(*), intent(in) :: context
    integer(offset_int) :: value
    if (a < 0_offset_int .or. b < 0_offset_int) then
      write(error_unit,'(a,a)') trim(context), ': negative offset operand'
      error stop 1
    end if
    ! Do not rely on short-circuit evaluation to protect division by zero.
    if (a /= 0_offset_int) then
      if (b > huge(value) / a) then
        write(error_unit,'(a,a)') trim(context), ': 64-bit offset multiplication overflow'
        error stop 1
      end if
    end if
    value = a * b
  end function checked_offset_product
end module ed2_kinds
