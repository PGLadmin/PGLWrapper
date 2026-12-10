Module reportError
  ! Used for output of read/write errors
  USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: IOSTAT_END
  USE GlobConst, ONLY: DumpUnit
  implicit none
  character(len=20) :: routineName
  character(len=255) :: err_message, sys_message
  integer :: ioErr
  logical :: is_open
contains

  subroutine ErrReport
    print *, 'Fatal Error in routine ', trim(routineName)
    if (ioErr == IOSTAT_END) print *, 'Tried to read past end of file'
    ! print message if not empty
    if (len_trim(err_message) > 1) print *, trim(err_message)
    if (ioErr /= 0) print *, 'Sys Err Code: ', ioErr
    if (len_trim(sys_message) > 1) print *, 'Sys Message: ', trim(sys_message)
    if (DumpUnit /= 6) then
      inquire (unit=DumpUnit, opened=is_open)
      if (is_open) then
        write(dumpUnit,*) 'Fatal Error in routine '//trim(routineName)
        if (ioErr == IOSTAT_END) write(dumpUnit,*) 'Tried to read past end of file'
        if (len_trim(err_message) > 1) write(DumpUnit, *) trim(err_message)
        if (ioErr /= 0) write (DumpUnit, *) 'Sys Err Code: ', ioErr
        if (len_trim(sys_message) > 1) write(DumpUnit, *) 'Sys Message: ', trim(sys_message)
      end if
    end if
  end subroutine ErrReport

  subroutine ErrStop
    pause 'Press Enter to terminate.'
    stop
  end subroutine ErrStop

end module reportError
