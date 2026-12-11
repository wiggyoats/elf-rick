! Argument dumps for the f2c debugging builds (f2c/fdbg.py instruments routines with calls to these).
! Writes to the file named by F2C_DBG_FILE (no file: nothing is written). Record: int32 tag length, the tag,
! int32 type (1 real(8), 3 integer, 5 logical as int32), int32 count, the values. Matches physics/um/dbg.hpp.
module f2c_dbg_mod
  implicit none
  private
  public :: dbgd, dbgi, dbgl
  integer, save :: unit_ = 0
  integer, save :: state_ = 0   ! 0 not tried, 1 open, 2 no file
contains
  logical function open_()
    character(len=1024) :: fn
    integer :: ln, st
    if (state_ == 0) then
      state_ = 2
      call get_environment_variable('F2C_DBG_FILE', fn, ln, st)
      if (st == 0 .and. ln > 0) then
        open(newunit=unit_, file=fn(1:ln), access='stream', form='unformatted', status='replace')
        state_ = 1
      end if
    end if
    open_ = state_ == 1
  end function open_
  subroutine head_(tag, t, n)
    character(len=*), intent(in) :: tag
    integer, intent(in) :: t, n
    write(unit_) int(len(tag), 4), tag, int(t, 4), int(n, 4)
  end subroutine head_
  subroutine dbgd(tag, a, n)
    character(len=*), intent(in) :: tag
    integer, intent(in) :: n
    real(kind=8), intent(in) :: a(*)
    if (.not. open_()) return
    call head_(tag, 1, n)
    if (n > 0) write(unit_) a(1:n)
    flush(unit_)
  end subroutine dbgd
  subroutine dbgi(tag, a, n)
    character(len=*), intent(in) :: tag
    integer, intent(in) :: n
    integer, intent(in) :: a(*)
    if (.not. open_()) return
    call head_(tag, 3, n)
    if (n > 0) write(unit_) int(a(1:n), 4)
    flush(unit_)
  end subroutine dbgi
  subroutine dbgl(tag, a, n)
    character(len=*), intent(in) :: tag
    integer, intent(in) :: n
    logical, intent(in) :: a(*)
    integer :: i
    if (.not. open_()) return
    call head_(tag, 5, n)
    if (n > 0) write(unit_) (merge(1_4, 0_4, a(i)), i = 1, n)
    flush(unit_)
  end subroutine dbgl
end module f2c_dbg_mod
