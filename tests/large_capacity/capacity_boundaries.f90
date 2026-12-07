! Calls production checked helpers; never allocates a D-sized object.
program capacity_boundaries
  use ed2_kinds, only: offset_int,index_int,checked_index,checked_offset_add,checked_offset_product
  use ham2vec, only: csr_rowptr_extent
  implicit none
  character(len=40) :: command,arg
  integer(offset_int) :: left,right,value
  integer(index_int) :: dimension
  integer :: ios
  call get_command_argument(1,command)
  call get_command_argument(2,arg)
  read(arg,*,iostat=ios)left
  if(ios/=0)error stop 'Missing boundary operand'
  select case(trim(command))
  case('extent')
    dimension=checked_index(left,'Capacity boundary dimension')
    value=csr_rowptr_extent(dimension)
  case('index')
    value=int(checked_index(left,'Capacity boundary dimension'),offset_int)
  case('add','product')
    call get_command_argument(3,arg)
    read(arg,*,iostat=ios)right
    if(ios/=0)error stop 'Missing second boundary operand'
    if(trim(command)=='add')then
      value=checked_offset_add(left,right,'Capacity boundary add')
    else
      value=checked_offset_product(left,right,'Capacity boundary product')
    end if
  case default
    error stop 'Unknown boundary operation'
  end select
  write(*,'(a,i0)')'CAPACITY_BOUNDARY_RESULT ',value
end program capacity_boundaries
