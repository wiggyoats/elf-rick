! Kernel-argument capture for lfric_atm (reference/kcap/README.md).
!
! The PSy layer of a capture build calls kcap_begin before a kernel call (or
! before the cell loop around it), kcap_put for every argument, kcap_end; and
! the same again after the call with which = 'out'. Each captured call is
! written to $KCAP_DIR/<kernel>_<n>_<which>.bin, n the call's count (1-based)
! for that kernel. Only the kernels named in $KCAP_KERNELS (comma-separated,
! or "all") and the call counts in $KCAP_CALLS (comma-separated, default
! "1,2,3") are written. Format (stream, little endian):
!   "KCAP0001", int32 nargs, then per argument: char(48) name, int32 type
!   (1 real64, 2 real32, 3 int32, 4 int64, 5 logical as int32), int32 rank,
!   int32 shape(3) (unused = 1), the values in Fortran (column-major) order.
! nargs is written as -1 at the start and patched by kcap_end.
module kcap_mod
  use, intrinsic :: iso_fortran_env, only: real64, real32, int32, int64
  implicit none
  private
  public :: kcap_begin, kcap_end, kcap_put, kcap_active

  integer, parameter :: maxk = 400
  character(len=64) :: knames(maxk)
  integer :: kcount(maxk) = 0
  integer :: nk = 0
  logical :: inited = .false.
  character(len=4096) :: klist, clist
  character(len=1024) :: kdir
  character(len=16) :: rtag = ''   ! '_r<rank>' under MPI with more than one rank, else ''
  integer :: unit = -1, nargs = 0
  logical :: kcap_active = .false.

  interface kcap_put
    module procedure put_r8_0, put_r8_1, put_r8_2, put_r8_3
    module procedure put_r4_0, put_r4_1, put_r4_2, put_r4_3
    module procedure put_i4_0, put_i4_1, put_i4_2, put_i4_3
    module procedure put_i8_0, put_i8_1, put_i8_2
    module procedure put_l_0, put_l_1
  end interface

contains

  subroutine init()
    integer :: l, ios, nranks, myrank
    character(len=32) :: cs0
    call get_environment_variable('KCAP_KERNELS', klist, l)
    if (l == 0) klist = ''
    call get_environment_variable('KCAP_CALLS', clist, l)
    if (l == 0) clist = '1,2,3'
    call get_environment_variable('KCAP_DIR', kdir, l)
    if (l == 0) kdir = 'kcap'
    ! Rank-aware names: <key>_<n>_r<rank>_{in,out}.bin when the job has more than one rank (Open MPI or PMI
    ! environment), so ranks do not overwrite each other; single-rank names are unchanged.
    call get_environment_variable('OMPI_COMM_WORLD_SIZE', cs0, l)
    if (l == 0) call get_environment_variable('PMI_SIZE', cs0, l)
    if (l > 0) then
      read(cs0(1:l), *, iostat=ios) nranks
      if (ios == 0 .and. nranks > 1) then
        call get_environment_variable('OMPI_COMM_WORLD_RANK', cs0, l)
        if (l == 0) call get_environment_variable('PMI_RANK', cs0, l)
        if (l > 0) then
          read(cs0(1:l), *, iostat=ios) myrank
          if (ios == 0) write(rtag, '(a,i0)') '_r', myrank
        end if
      end if
    end if
    inited = .true.
  end subroutine init

  logical function in_list(list, item)
    character(len=*), intent(in) :: list, item
    in_list = index(',' // trim(list) // ',', ',' // trim(item) // ',') > 0
  end function in_list

  ! Opens the record for this call if it is wanted. For 'in' the call count is
  ! advanced; 'out' uses the same count.
  subroutine kcap_begin(kernel, which)
    character(len=*), intent(in) :: kernel, which
    integer :: i, k
    character(len=16) :: cs
    if (.not. inited) call init()
    kcap_active = .false.
    if (trim(klist) == '') return
    if (trim(klist) /= 'all' .and. .not. in_list(klist, kernel)) return
    k = 0
    do i = 1, nk
      if (knames(i) == kernel) k = i
    end do
    if (k == 0) then
      nk = nk + 1; k = nk; knames(k) = kernel
    end if
    if (which == 'in') kcount(k) = kcount(k) + 1
    write(cs, '(i0)') kcount(k)
    if (.not. in_list(clist, cs)) return
    open(newunit=unit, file=trim(kdir)//'/'//trim(kernel)//'_'//trim(cs)//trim(rtag)//'_'//trim(which)//'.bin', &
         access='stream', form='unformatted', status='replace')
    write(unit) 'KCAP0001', -1_int32
    nargs = 0
    kcap_active = .true.
  end subroutine kcap_begin

  subroutine kcap_end()
    if (.not. kcap_active) return
    write(unit, pos=9) int(nargs, int32)
    close(unit)
    kcap_active = .false.
  end subroutine kcap_end

  subroutine head(name, t, r, s1, s2, s3)
    character(len=*), intent(in) :: name
    integer, intent(in) :: t, r, s1, s2, s3
    character(len=48) :: n48
    n48 = name
    write(unit) n48, int(t, int32), int(r, int32), int(s1, int32), int(s2, int32), int(s3, int32)
    nargs = nargs + 1
  end subroutine head

  subroutine put_r8_0(name, x)
    character(len=*), intent(in) :: name
    real(real64), intent(in) :: x
    if (.not. kcap_active) return
    call head(name, 1, 0, 1, 1, 1); write(unit) x
  end subroutine
  subroutine put_r8_1(name, x)
    character(len=*), intent(in) :: name
    real(real64), intent(in) :: x(:)
    if (.not. kcap_active) return
    call head(name, 1, 1, size(x), 1, 1); write(unit) x
  end subroutine
  subroutine put_r8_2(name, x)
    character(len=*), intent(in) :: name
    real(real64), intent(in) :: x(:,:)
    if (.not. kcap_active) return
    call head(name, 1, 2, size(x,1), size(x,2), 1); write(unit) x
  end subroutine
  subroutine put_r8_3(name, x)
    character(len=*), intent(in) :: name
    real(real64), intent(in) :: x(:,:,:)
    if (.not. kcap_active) return
    call head(name, 1, 3, size(x,1), size(x,2), size(x,3)); write(unit) x
  end subroutine
  subroutine put_r4_0(name, x)
    character(len=*), intent(in) :: name
    real(real32), intent(in) :: x
    if (.not. kcap_active) return
    call head(name, 2, 0, 1, 1, 1); write(unit) x
  end subroutine
  subroutine put_r4_1(name, x)
    character(len=*), intent(in) :: name
    real(real32), intent(in) :: x(:)
    if (.not. kcap_active) return
    call head(name, 2, 1, size(x), 1, 1); write(unit) x
  end subroutine
  subroutine put_r4_2(name, x)
    character(len=*), intent(in) :: name
    real(real32), intent(in) :: x(:,:)
    if (.not. kcap_active) return
    call head(name, 2, 2, size(x,1), size(x,2), 1); write(unit) x
  end subroutine
  subroutine put_r4_3(name, x)
    character(len=*), intent(in) :: name
    real(real32), intent(in) :: x(:,:,:)
    if (.not. kcap_active) return
    call head(name, 2, 3, size(x,1), size(x,2), size(x,3)); write(unit) x
  end subroutine
  subroutine put_i4_0(name, x)
    character(len=*), intent(in) :: name
    integer(int32), intent(in) :: x
    if (.not. kcap_active) return
    call head(name, 3, 0, 1, 1, 1); write(unit) x
  end subroutine
  subroutine put_i4_1(name, x)
    character(len=*), intent(in) :: name
    integer(int32), intent(in) :: x(:)
    if (.not. kcap_active) return
    call head(name, 3, 1, size(x), 1, 1); write(unit) x
  end subroutine
  subroutine put_i4_2(name, x)
    character(len=*), intent(in) :: name
    integer(int32), intent(in) :: x(:,:)
    if (.not. kcap_active) return
    call head(name, 3, 2, size(x,1), size(x,2), 1); write(unit) x
  end subroutine
  subroutine put_i4_3(name, x)
    character(len=*), intent(in) :: name
    integer(int32), intent(in) :: x(:,:,:)
    if (.not. kcap_active) return
    call head(name, 3, 3, size(x,1), size(x,2), size(x,3)); write(unit) x
  end subroutine
  subroutine put_i8_0(name, x)
    character(len=*), intent(in) :: name
    integer(int64), intent(in) :: x
    if (.not. kcap_active) return
    call head(name, 4, 0, 1, 1, 1); write(unit) x
  end subroutine
  subroutine put_i8_1(name, x)
    character(len=*), intent(in) :: name
    integer(int64), intent(in) :: x(:)
    if (.not. kcap_active) return
    call head(name, 4, 1, size(x), 1, 1); write(unit) x
  end subroutine
  subroutine put_i8_2(name, x)
    character(len=*), intent(in) :: name
    integer(int64), intent(in) :: x(:,:)
    if (.not. kcap_active) return
    call head(name, 4, 2, size(x,1), size(x,2), 1); write(unit) x
  end subroutine
  subroutine put_l_0(name, x)
    character(len=*), intent(in) :: name
    logical, intent(in) :: x
    if (.not. kcap_active) return
    call head(name, 5, 0, 1, 1, 1); write(unit) merge(1_int32, 0_int32, x)
  end subroutine
  subroutine put_l_1(name, x)
    character(len=*), intent(in) :: name
    logical, intent(in) :: x(:)
    if (.not. kcap_active) return
    call head(name, 5, 1, size(x), 1, 1); write(unit) merge(1_int32, 0_int32, x)
  end subroutine

end module kcap_mod
