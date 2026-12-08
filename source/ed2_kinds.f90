! Integer roles in the LP64 build. Raw labels and CSR offsets are not BLAS indices.
module ed2_kinds
  use iso_fortran_env, only: int32, int64, error_unit
  implicit none
  private
  public :: basis_int, offset_int, index_int, blas_int, checked_index
  public :: checked_offset_add, checked_offset_product
  public :: require_memory_budget, require_allocation, memory_limit_bytes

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
  function memory_limit_bytes() result(limit)
    integer(offset_int) :: limit
    character(len=64) :: value
    integer :: status, ios, i
    limit=0_offset_int
    call get_environment_variable('ED2_MEMORY_LIMIT_BYTES',value,status=status)
    if(status==1)return
    if(status/=0)error stop 'ED2_MEMORY_LIMIT_BYTES is too long or unavailable'
    value=adjustl(value)
    if(len_trim(value)==0)error stop 'ED2_MEMORY_LIMIT_BYTES must be a positive decimal integer'
    do i=1,len_trim(value)
      if(value(i:i)<'0'.or.value(i:i)>'9') &
        error stop 'ED2_MEMORY_LIMIT_BYTES must be a positive decimal integer'
    end do
    read(value,*,iostat=ios)limit
    if(ios/=0)error stop 'ED2_MEMORY_LIMIT_BYTES exceeds the 64-bit byte range'
    if(limit<=0_offset_int)error stop 'ED2_MEMORY_LIMIT_BYTES must be positive'
  end function memory_limit_bytes

  subroutine require_memory_budget(required,context)
    integer(offset_int), intent(in) :: required
    character(*), intent(in) :: context
    integer(offset_int) :: limit
    if(required<0_offset_int)error stop 'Negative modeled memory payload'
    limit=memory_limit_bytes()
    if(limit==0_offset_int)return
    ! This is a guard on the explicitly modeled simultaneous array payload.
    ! It is not an OS RSS limiter: callers/PBS must reserve unmodeled memory.
    if(required>limit)then
      write(error_unit,'(3a,i0,a,i0)')trim(context),': modeled array payload ', &
        'bytes=',required,' exceeds ED2_MEMORY_LIMIT_BYTES=',limit
      error stop 1
    end if
  end subroutine require_memory_budget

  subroutine require_allocation(status,context)
    integer, intent(in) :: status
    character(*), intent(in) :: context
    if(status/=0)then
      write(error_unit,'(3a,i0)')trim(context),': allocation failed; ', 'stat=',status
      error stop 1
    end if
  end subroutine require_allocation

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
