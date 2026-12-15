module OCEAN_angularGrids
  implicit none

  private
  public :: OCEAN_angularGrids_grabGrid


  contains

  subroutine OCEAN_angularGrids_grabGrid( fh, order, success, gridType )
    integer, intent( in ) :: fh, order
    logical, intent( out ) :: success
    character(len=*), intent( in ) :: gridType

    select case ( gridType )
      case( 'lebedev' )
        call GrabLebedev( fh, order, success )
      case( 'specpnt' )
        call GrabSpecpnt( fh, order, success )
      case default
        success = .false.
    end select  

  end subroutine OCEAN_angularGrids_grabGrid

  subroutine GrabSpecpnt( fh, order, success )
    integer, intent( in ) :: fh, order
    logical, intent( out ) :: success

    integer :: i, n, m, ierr
    integer, parameter :: nspecpnt = 36

    success = .false.
    ! We only saved these grids into all_specpnt
    if( order .lt. 5 .or. ( order .gt. 40 ) ) return
    m = ( order + 1 )**2

    open(unit=fh, file='all_specpnt', form='formatted', status='old', action='read', iostat=ierr)
    if( ierr .ne. 0 ) return

    do
      read(fh,*,iostat=ierr) n
      if( ierr .ne. 0 ) exit
      if( n .eq. m ) then
        backspace(fh,iostat=ierr)
        if( ierr .ne. 0 ) exit
        success = .true.
        return
      endif
      do i = 1, n
        read(fh,*,iostat=ierr)
        if( ierr .ne. 0 ) then
          close(fh)
          return
        endif
      enddo
    enddo

    close(fh)

  end subroutine GrabSpecpnt


  subroutine GrabLebedev( fh, order, success )
    integer, intent( in ) :: fh, order
    logical, intent( out ) :: success
  
    integer :: i, n, m, ierr
    integer, parameter :: nlebedev = 32
    
    integer, parameter :: lebedev_order(nlebedev) = [ &
          3,    5,    7,    9,   11,   13,   15,   17, &
         19,   21,   23,   25,   27,   29,   31,   35, &
         41,   47,   53,   59,   65,   71,   77,   83, &
         89,   95,  101,  107,  113,  119,  125,  131 ]
    
    integer, parameter :: lebedev_points(nlebedev) = [ &
          6,   14,   26,   38,   50,   74,   86,  110, &
        146,  170,  194,  230,  266,  302,  350,  434, &
        590,  770,  974, 1202, 1454, 1730, 2030, 2354, &
       2702, 3074, 3470, 3890, 4334, 4802, 5294, 5810 ]
      
    success = .false.
    m = 0  
    do i = 1, nlebedev
      if( lebedev_order(i) .eq. order ) then
        m = lebedev_points(i)
        exit
      endif
    enddo
    if( m .eq. 0 ) return
        
    open(unit=fh, file='all_lebedev', form='formatted', status='old', action='read', iostat=ierr)
    if( ierr .ne. 0 ) return
          
    do    
      read(fh,*,iostat=ierr) n
      if( ierr .ne. 0 ) exit
      if( n .eq. m ) then
        backspace(fh,iostat=ierr)
        if( ierr .ne. 0 ) exit
        success = .true.
        return
      endif
      do i = 1, n
        read(fh,*,iostat=ierr)
        if( ierr .ne. 0 ) then
          close(fh)
          return
        endif
      enddo
    enddo
    
    close(fh)
         
  end subroutine GrabLebedev

end module OCEAN_angularGrids
