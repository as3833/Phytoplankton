module vts
  implicit none

  private

  integer, parameter          :: s=selected_real_kind(6)
  integer, parameter          :: d=selected_real_kind(12)
  character(len=1), parameter :: newline=achar(10)
  integer                     :: iproc=0, nb_procs=1

  type, public :: VTS_file_handle
   private
   character(len=80) :: prefix
   integer           :: unit
   integer           :: ni, nj, nk
   integer           :: counter=0
   logical           :: first=.true.
 end type VTS_file_handle

  private :: handle_error, handle_warning, handle_info


  public :: VTS_open_file,  &
            VTS_write_mesh_3d, &
            VTS_write_scalar_3d,VTS_write_vector_3d,&
            VTS_close_file, &
            VTS_collect_file,&
            VTS_collect_file_all,&
            VTS_collect_file_parallelS1,&
            VTS_collect_file_parallelS2,&
            VTS_collect_file_parallelS3


 
  contains

  subroutine handle_error(name, message)
    implicit none

    character(len=*), intent(in) :: name, message
    integer :: code, errcode=92

    print '(/,"   *** Error *** ", A,": ", A,/)',name, message
    stop
  end subroutine handle_error

  subroutine handle_warning(name, message)
    implicit none
    character(len=*), intent(in) :: name, message

    print '(/,"   *** Warning *** ",A,": ", A,/)',name, message
  end subroutine handle_warning

  subroutine handle_info(name, message)
    implicit none
    character(len=*), intent(in) :: name, message

    print '(/,"   *** Info *** ",A,": ", A,/)',name, message
  end subroutine handle_info

  subroutine VTS_open_file(prefix, proc_rank, num_procs, fd)!, restart
    implicit none

    character(len=*), intent(in)         :: prefix
    integer, optional, intent(in)        :: proc_rank, num_procs!, restart
    type(VTS_file_handle), intent(inout) :: fd
    character(len=10) :: rank, snapshot
    character(len=80) :: f
    integer           :: err, iproc
    logical           :: file_opened

    !... Looking for a none connected logical file unit.
    fd%prefix=trim(prefix)
    fd%unit=99
    inquire(unit=fd%unit, opened=file_opened)
    do while (file_opened .and. fd%unit /= 0)

      fd%unit = fd%unit - 1
      inquire(unit=fd%unit, opened=file_opened)

    end do
    if (fd%unit == 0 .and. file_opened) then

      call handle_error("VTS_open_file","All file units from 0 to 99 are already connected.")
      stop

    else

      if ( present(proc_rank) .and. present(num_procs) ) then

        iproc=proc_rank
        nb_procs=num_procs

      else if ( present(proc_rank) ) then

        call handle_error("VTK_open_file","Both PROC_RANK and NUM_PROCS arguments must be present.")

      else if ( present(num_procs) ) then

        call handle_error("VTK_open_file","Both PROC_RANK and NUM_PROCS arguments must be present.")

      end if
      !if ((fd%first) .and. (present(restart))) then
      !   fd%restart=restart
      !   fd%counter=restart
      !   fd%first=.false.
      !end if
      write(rank,'(i8)') iproc
      f=trim(fd%prefix)//"_"//trim(adjustl(rank))//".vts"

      open(unit=fd%unit, file=trim(adjustl(f)), form="FORMATTED", status="replace", &
           action="write", iostat=err)
      if(err /= 0) print '("Problem creating file ",a,".")', trim(f)

    end if
    write(unit=fd%unit, fmt='(100A)') '<VTKFile type="StructuredGrid" version="0.1" format="ascii">'
 end subroutine VTS_open_file

 subroutine VTS_write_mesh_3d(fd, name, x, y, z,nx,ny,nz)
   implicit none
   type(VTS_file_handle), intent(inout)            :: fd
   character(len=*), intent(in)               :: name
   integer,intent(in) :: nx,ny,nz
   real(kind=d), intent(in), dimension(1:nx*ny*nz) :: x, y, z
   real(kind=d), allocatable, dimension(:,:) :: xyz
   character(len=10) :: buf1, buf2, buf3
   integer            :: i, j, k, bb
   fd%ni=nx ; fd%nj=ny ; fd%nk=nz
   write(buf1,'(I6)') fd%ni
   write(buf2,'(I6)') fd%nj
   write(buf3,'(I6)') fd%nk   
     allocate(xyz(1:3,1:nx*ny*nz))
   do k=1, fd%nk
     do j=1, fd%nj
       do i=1, fd%ni
         bb=i+(j-1)*nx+(k-1)*nx*ny
         xyz(1,bb) = x(bb)
         xyz(2,bb) = y(bb)
         xyz(3,bb) = z(bb)
       end do
     end do
   end do
   write(unit=fd%unit, fmt='(100A)') ' <StructuredGrid WholeExtent="1 '//trim(adjustl(buf1))//&
   &' 1 '//trim(adjustl(buf2))//' 1 '//trim(adjustl(buf3))//'">'
   write(unit=fd%unit, fmt='(100A)') '  <Piece Extent="1 '//trim(adjustl(buf1))//' 1 '//&
   &trim(adjustl(buf2))//' 1 '//trim(adjustl(buf3))//'">'
   write(unit=fd%unit, fmt='(100A)') '   <Points>'
   write(unit=fd%unit,fmt='(100A)') '    <DataArray type="Float32" Name="'//&
                              &trim(adjustl(name))//'" NumberOfComponents="3" format="ascii">'
   write(unit=fd%unit,fmt=*) real(xyz(:,1:nx*ny*nz),kind=s)
   write(unit=fd%unit,fmt='(100A)') '    </DataArray>'    
   write(unit=fd%unit, fmt='(100A)') '   </Points>'  
   write(unit=fd%unit, fmt='(100A)') '   <PointData>'
   if (allocated(xyz)) deallocate(xyz)
 end subroutine VTS_write_mesh_3d

 subroutine VTS_write_scalar_3d(fd, name, field,nx,ny,nz)
   implicit none

   type(VTS_file_handle), intent(in)          :: fd
   integer,intent(in) :: nx,ny,nz
   character(len=*), intent(in)               :: name
   real(kind=d), intent(in), dimension(1:nx*ny*nz) :: field

     write(unit=fd%unit,fmt='(100A)') '         <DataArray type="Float32" Name="'//&
                                &trim(adjustl(name))//'" NumberOfComponents="1" format="ascii">'
     write(unit=fd%unit,fmt=*) real(field,kind=s)
     write(unit=fd%unit,fmt='(100A)') '         </DataArray>'
 end subroutine VTS_write_scalar_3d

  subroutine VTS_write_vector_3d(fd, name, vx, vy, vz,nx,ny,nz)
    implicit none

    type(VTS_file_handle), intent(in)          :: fd
    integer,intent(in) :: nx,ny,nz
    character(len=*), intent(in)               :: name
    real(kind=d), intent(in), dimension(1:nx*ny*nz) :: vx, vy, vz
    real(kind=d), allocatable, dimension(:,:) :: velocity
    integer            :: i, j, k,bb

    allocate(velocity(1:3,1:nx*ny*nz))

    do k=1, fd%nk
      do j=1, fd%nj
        do i=1, fd%ni
          bb=i+(j-1)*nx+(k-1)*nx*ny
          velocity(1,bb) = vx(bb)
          velocity(2,bb) = vy(bb)
          velocity(3,bb) = vz(bb)
        end do
      end do
    end do
    write(unit=fd%unit,fmt='(100A)') '        <DataArray type="Float32" Name="'//&
                               &trim(adjustl(name))//'" NumberOfComponents="3" format="ascii">'
    write(unit=fd%unit,fmt=*) real(Velocity(:,1:nx*ny*nz),kind=s)
    write(unit=fd%unit,fmt='(100A)') '        </DataArray>'

    if (allocated(velocity)) deallocate(velocity)
  end subroutine VTS_write_vector_3d

  subroutine VTS_close_file(fd)
   implicit none

   type(VTS_file_handle), intent(inout) :: fd
   logical                     :: file_opened

   inquire(unit=fd%unit, opened=file_opened)
   if (file_opened) then
     write(unit=fd%unit,fmt='(100A)') '     </PointData>'
     write(unit=fd%unit,fmt='(100A)') '   </Piece>'
     write(unit=fd%unit,fmt='(100A)') '  </StructuredGrid>'
     write(unit=fd%unit,fmt='(100A)') '</VTKFile>'
     close(unit=fd%unit)
   else
     call handle_warning("VTS_close_file","No such file to close. Please, check file descriptor.")
   end if
  end subroutine VTS_close_file

  subroutine VTS_collect_file(fd,tim,timVal)
    implicit none

    type(VTS_file_handle), intent(inout) :: fd
    real(8),intent(in) :: timVal
    integer,intent(in) :: tim
    character(len=10) :: rank, snapshot
    character(len=80) :: f, vtsfile,ts,gr
    integer           :: shot, code, err, nt, np, k
    logical           :: file_opened
    !WRITE(ts,'(I5)') tim
    WRITE(ts,'(50es17.6e3)') timVal
    !WRITE(gr,'(I5)') tim

    !... Looking for a none connected logical file unit.
    if (iproc == 0) then
      fd%unit=99
      inquire(unit=fd%unit, opened=file_opened)
      do while (file_opened .and. fd%unit /= 0)
        fd%unit = fd%unit - 1
        inquire(unit=fd%unit, opened=file_opened)
      end do
      if (fd%unit == 0 .and. file_opened) then
        call handle_warning("VTS_open_file","warning, all file units from 0 to 99 are already connected.")
      else
        f=trim(adjustl(fd%prefix))//".pvd"
        open(unit=fd%unit, file=trim(adjustl(f)), form="FORMATTED", status="replace", &
           action="write", iostat=err)
        if(err /= 0) print '("VTS_collect_file: Error, problem creating file ",a,".")', trim(f)
        write(unit=fd%unit,fmt='(100A)')   '<?xml version="1.0"?>'
        write(unit=fd%unit,fmt='(100A)')   '<VTKFile type="Collection" version="0.1" format="ascii">'
        write(unit=fd%unit,fmt='(100A)')   '  <Collection>'
        nt=len_trim(fd%prefix)
        np=scan(STRING=fd%prefix, SET="/", BACK=.true.)
        vtsfile=fd%prefix(np+1:nt)
          do k = 0, nb_procs-1
          write(rank, '(i6)') k
          write(unit=fd%unit,fmt='(100A)') '    <DataSet  timestep="'//trim(adjustl(ts))//&
                                    '" group="" part="'//trim(adjustl(rank))//'" file="'//&
                                    trim(adjustl(vtsfile))//"_"//trim(adjustl(rank))//'.vts"/>'
          end do
        write(unit=fd%unit,fmt='(100A)')    '  </Collection>'
        write(unit=fd%unit,fmt='(100A)')    '</VTKFile>'
        close(unit=fd%unit)
      end if
    end if
    fd%counter=0 ; !fd%restart=0; 
    fd%first=.true. ; iproc=0 ; nb_procs=1
  end subroutine VTS_collect_file
  
  subroutine VTS_collect_file_all(fd,prefix,tim,timVal,nprocs,irank)
    implicit none

    type(VTS_file_handle), intent(in) :: fd
    character(len=*),intent(in):: prefix
    real(8),intent(in) :: timVal
    integer,intent(in) :: tim,nprocs,irank
    character(len=10) :: rank, snapshot
    character(len=80) :: f, vtsfile,ts,gr
    integer           :: unit, code, err, nt, np, k
    logical           :: file_opened
    !WRITE(ts,'(I5)') tim
    WRITE(ts,'(50es17.6e3)') timVal
    !WRITE(gr,'(I5)') tim

    !... Looking for a none connected logical file unit.
    if (irank == 0) then
      unit=99
      inquire(unit=unit, opened=file_opened)
      do while (file_opened .and. unit /= 0)
        unit = unit - 1
        inquire(unit=unit, opened=file_opened)
      end do
      if (unit == 0 .and. file_opened) then
        call handle_warning("VTS_open_file","warning, all file units from 0 to 99 are already connected.")
      else
        f=trim(adjustl(prefix))//".pvd"
        if (tim.eq.0) then 
        open(unit=unit, file=trim(adjustl(f)), form="FORMATTED", status="replace", &
           action="write", iostat=err)
        if(err /= 0) print '("VTS_collect_file: Error, problem creating file ",a,".")', trim(f)
        write(unit=unit,fmt='(100A)')   '<?xml version="1.0"?>'
        write(unit=unit,fmt='(100A)')   '<VTKFile type="Collection" version="0.1" format="ascii">'
        write(unit=unit,fmt='(100A)')   '  <Collection>'
      else 
        open(unit=unit, file=trim(adjustl(f)), form="FORMATTED", position="append", &
           action="write", iostat=err)
      endif 
        nt=len_trim(fd%prefix)
        np=scan(STRING=fd%prefix, SET="/", BACK=.true.)
        vtsfile=fd%prefix(np+1:nt)
          do k = 0, nprocs-1
          write(rank, '(i6)') k
          write(unit=unit,fmt='(100A)') '    <DataSet  timestep="'//trim(adjustl(ts))//&
                                    '" group="" part="'//trim(adjustl(rank))//'" file="'//&
                                    trim(adjustl(vtsfile))//"_"//trim(adjustl(rank))//'.vts"/>'
          end do
        !write(unit=fd%unit,fmt='(100A)')    '  </Collection>'
        !write(unit=fd%unit,fmt='(100A)')    '</VTKFile>'
        close(unit=unit)
      end if
    end if
  end subroutine VTS_collect_file_all


  subroutine VTS_collect_file_parallelS1(fd,Nx,Ny,Nz,irank,&
    outputpressurevts,outputvelocityvts,outputlocalDevts,outputpolystretchvts)
    implicit none

    type(VTS_file_handle), intent(inout) :: fd
    integer, intent(in):: Nx,Ny,Nz,irank,outputpressurevts,outputvelocityvts,outputlocalDevts,outputpolystretchvts
    character(len=80) :: f, vtsfile
    character(len=10) :: buf1, buf2, buf3
    integer           :: err, nt, np, k
    logical           :: file_opened

    write(buf1,'(I6)') Nx+1
    write(buf2,'(I6)') Ny+1
    write(buf3,'(I6)') Nz+1   

    !... Looking for a none connected logical file unit.
    if (irank == 0) then
      fd%unit=99
      inquire(unit=fd%unit, opened=file_opened)
      do while (file_opened .and. fd%unit /= 0)
        fd%unit = fd%unit - 1
        inquire(unit=fd%unit, opened=file_opened)
      end do
      if (fd%unit == 0 .and. file_opened) then
        call handle_warning("VTS_open_file","warning, all file units from 0 to 99 are already connected.")
      else
        f=trim(adjustl(fd%prefix))//".pvts"
        open(unit=fd%unit, file=trim(adjustl(f)), form="FORMATTED", status="replace", &
        action="write", iostat=err)
        if(err /= 0) print '("VTS_collect_file: Error, problem creating file ",a,".")', trim(f)
        write(unit=fd%unit,fmt='(100A)')   '<?xml version="1.0"?>'
        write(unit=fd%unit,fmt='(100A)')   '<VTKFile type="PStructuredGrid" version="0.1" format="ascii">'
        write(unit=fd%unit, fmt='(100A)') ' <PStructuredGrid WholeExtent="1 '//trim(adjustl(buf1))//&
        &' 1 '//trim(adjustl(buf2))//' 1 '//trim(adjustl(buf3))//'" GhostLevel="0" >'
        
        write(unit=fd%unit, fmt='(100A)') '   <PPoints>'
        write(unit=fd%unit,fmt='(100A)') '    <PDataArray type="Float32" NumberOfComponents="3" format="ascii" />'
        write(unit=fd%unit, fmt='(100A)') '   </PPoints>'
        
        if (outputpressurevts.eq.1) then 
        write(unit=fd%unit, fmt='(100A)') '   <PPointData>'
        write(unit=fd%unit,fmt='(100A)') '    <PDataArray type="Float32" Name="Pressure" NumberOfComponents="1" format="ascii" />'
        write(unit=fd%unit, fmt='(100A)') '   </PPointData>'
        endif 
      
        if (outputvelocityvts.eq.1) then 
        write(unit=fd%unit, fmt='(100A)') '   <PPointData>'
        write(unit=fd%unit,fmt='(100A)') '    <PDataArray type="Float32" Name="Velocity" NumberOfComponents="3" format="ascii" />'
        write(unit=fd%unit, fmt='(100A)') '   </PPointData>'
        endif 

        if (outputlocalDevts.eq.1) then 
        write(unit=fd%unit, fmt='(100A)') '   <PPointData>'
        write(unit=fd%unit,fmt='(100A)') '    <PDataArray type="Float32" Name="LocalDe" NumberOfComponents="1" format="ascii" />'
        write(unit=fd%unit, fmt='(100A)') '   </PPointData>'
        endif 
        
        if (outputpolystretchvts.eq.1) then 
        write(unit=fd%unit, fmt='(100A)') '   <PPointData>'
        write(unit=fd%unit,fmt='(100A)') &
        '    <PDataArray type="Float32" Name="Polystretchdiff" NumberOfComponents="1" format="ascii" />'
        write(unit=fd%unit, fmt='(100A)') '   </PPointData>'
        endif 
        
        close(unit=fd%unit)
        endif 
    endif 

  end subroutine VTS_collect_file_parallelS1


  subroutine VTS_collect_file_parallelS2(fd,irank,minx,maxx,miny,maxy,minz,maxz)
    implicit none
    
    type(VTS_file_handle), intent(inout) :: fd
    integer, intent(in):: irank,minx,maxx,miny,maxy,minz,maxz
    character(len=80) :: f, vtsfile
    character(len=10) :: buf1, buf2, buf3,buf4, buf5, buf6, rank
    integer           :: err, nt, np, k
    logical           :: file_opened
    
    write(buf1,'(I6)') minx
    write(buf2,'(I6)') maxx
    write(buf3,'(I6)') miny
    write(buf4,'(I6)') maxy
    write(buf5,'(I6)') minz
    write(buf6,'(I6)') maxz
    write(rank,'(I6)') irank

    fd%unit=99
    inquire(unit=fd%unit, opened=file_opened)
    do while (file_opened .and. fd%unit /= 0)
      fd%unit = fd%unit - 1
      inquire(unit=fd%unit, opened=file_opened)
    end do
    if (fd%unit == 0 .and. file_opened) then
      call handle_warning("VTS_open_file","warning, all file units from 0 to 99 are already connected.")
    else
      f=trim(adjustl(fd%prefix))//".pvts"
      open(unit=fd%unit, file=trim(adjustl(f)), form="FORMATTED", position="append", &
      action="write", iostat=err)
      nt=len_trim(fd%prefix)
      np=scan(STRING=fd%prefix, SET="/", BACK=.true.)
      vtsfile=fd%prefix(np+1:nt)
      
      write(unit=fd%unit, fmt='(100A)') '  <Piece Extent="'&
      //trim(adjustl(buf1))//' '//trim(adjustl(buf2))//' '//&
        trim(adjustl(buf3))//' '//trim(adjustl(buf4))//' '//&
        trim(adjustl(buf5))//' '//trim(adjustl(buf6))//' '//&
        '" Source="'//&
      &trim(adjustl(vtsfile))//"_"//trim(adjustl(rank))//'.vts"/>'
      close(unit=fd%unit)
    endif   
  end subroutine VTS_collect_file_parallelS2

  subroutine VTS_collect_file_parallelS3(fd,irank)
    implicit none

    type(VTS_file_handle), intent(inout) :: fd
    integer, intent(in):: irank
    character(len=80) :: f, vtsfile
    integer           ::  err, nt, np, k
    logical           :: file_opened

    !... Looking for a none connected logical file unit.
    if (irank == 0) then
      fd%unit=99
      inquire(unit=fd%unit, opened=file_opened)
      do while (file_opened .and. fd%unit /= 0)
        fd%unit = fd%unit - 1
        inquire(unit=fd%unit, opened=file_opened)
      end do
      if (fd%unit == 0 .and. file_opened) then
        call handle_warning("VTS_open_file","warning, all file units from 0 to 99 are already connected.")
      else
        f=trim(adjustl(fd%prefix))//".pvts"
        open(unit=fd%unit, file=trim(adjustl(f)), form="FORMATTED", position="append", &
        action="write", iostat=err)
        write(unit=fd%unit, fmt='(100A)') '   </PStructuredGrid>'
        write(unit=fd%unit,fmt='(100A)')    '</VTKFile>'
        close(unit=fd%unit)
      endif 
    endif 
  end subroutine VTS_collect_file_parallelS3

end module vts
