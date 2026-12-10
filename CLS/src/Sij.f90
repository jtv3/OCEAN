! Copyright (C) 2024, 2026 OCEAN collaboration
!
! This file is part of the OCEAN project and distributed under the terms 
! of the University of Illinois/NCSA Open Source License. See the file 
! `License' in the root directory of the present distribution.
!
!
! by John Vinson 10-2024
!
!
program Sij
  use ai_kinds, only : DP
  implicit none


  integer :: ZZ, nc, lc, nptot, ntot, nspin, lmin, lmax, l, dumi, npt, maxll, ik, iks, nband, nspin2, ib
  integer :: kgl, kgh, l1, l2, l3, l4, m1, m2, m3, m4, mk, k, ip, jp, istart, brange(4)
  integer :: i, j, nu2, nu1, kmesh(3), nk, isite, iisite, nsite, is, info, i2, kk, nprojmax, mkd, kkmin
  integer :: ip2, ldim, lm1, lm2, np, nr, j2
  integer, allocatable :: nproj(:)
  real(DP) :: dumr, pi, su, yp( 0 : 1000 ), avecs(3,3), omega, efermi, qij, rhat(3), SumQij(3,3), RunningSum(3,3), SpinFreeSum(3,3)
  real(DP) :: neel(3), tl(3), netRho(2), xx
  real(DP), allocatable :: x(:), w(:), gk(:,:,:), WW(:), rwork(:), gkk(:,:,:,:,:), fkk(:,:,:,:,:), enk(:,:), enkskip(:)
  real(DP), allocatable :: projectors(:,:), radius(:), Rovlp(:,:), p2(:)
  complex(DP), allocatable :: bigY(:,:,:,:)
  complex(DP) :: f1, f2, f3, coef, ylm1, ylm2, FullQij(3,3)
  complex(DP), allocatable :: cks(:,:,:), denMat(:,:), dmat(:,:), VXX(:,:,:), rho(:,:,:), work(:), VF2(:,:)
  logical, parameter :: yes = .true.
  logical, parameter :: no = .false.
  character(len=24) :: str
  character(len=18) :: filnam18
  character(len=10) :: add10
  character(len=2) :: el = 'N_'
  logical :: metal, ex
    !
  include 'sphsetnx.h.f90'
  !
  include 'sphsetx.h.f90'
  ! Currently newgetlym is only programmed for lmax = 5
!  maxll = min( maxll, 5 )
  maxll = 6
  call newgetprefs( yp, maxll, nsphpt, wsph, xsph, ysph, zsph )
  pi = 4.0d0 * atan( 1.0d0 )
  !
  open( unit=99, file='Pquadrature', form='formatted', status='old' )
  rewind 99
  read ( 99, * ) npt
  allocate( x( npt ), w( npt ) )
  su = 0
  do i = 1, npt
     read ( 99, * ) x( i ), w( i )
     su = su + w( i )
  end do
  close( unit=99 )
  w = w * 2 / su
  
  open(unit=99,file='kmesh.ipt',status='old')
  read(99,*) kmesh(:)
  close(99)
  nk = product(kmesh)
!  write(6,*) nk

  open(unit=99,file='avecsinbohr.ipt',form='formatted',status='old')
  read(99,*) avecs(:,:)
  close(99)
  call getomega( avecs, omega )
!  omega = 1.0_DP

  inquire( file='efermiinrydberg.ipt', exist=metal )
  if( metal ) then
    open(unit=99,file='efermiinrydberg.ipt',form='formatted',status='old')
    read(99,*) efermi
    close(99)

    open(unit=99,file='nspin',form='formatted',status='old')
    read(99,*) nspin2
    close(99)


    open(unit=99,file='brange.ipt', form='formatted',status='old')
    read(99,*) brange(:)
    close(99)
    nband = brange(2) - brange(1) + 1
    allocate( enk(nband,nk*nspin2), enkskip(brange(3):brange(4) ) )
    open(unit=99,file='enkfile',form='formatted',status='old')
    do i = 1, nk*nspin2
      read(99,*) enk(:,i)
      read(99,*) enkskip(:)
    enddo
    close(99)
  endif
    
  RunningSum(:,:) = 0.0_DP
  SpinFreeSum(:,:) = 0.0_DP
  xx = 0.0_DP

  open(unit=98,file='exx.inp',form='formatted',status='old')
!  open(unit=98,file='sitelist',form='formatted',status='old') 
  read(98,*) nsite
  do isite = 1,nsite
!    read(98,*) el, ZZ, iisite
    read(98,*) el, ZZ, nc, lc, iisite

    write(str,'(A8,I3.3)') 'prjfilez', ZZ
    write(add10, '(A1,I3.3,A1,I2.2,A1,I2.2)') 'z', ZZ, 'n', nc, 'l', lc
    
    open(unit=99,file=str,form='formatted',status='old')
    read(99,*) lmin, lmax, dumi, dumr
    allocate( nproj(lmin:lmax) )
    np = 0
    do l=lmin, lmax
      read(99,*) nproj(l)
      np = np + nproj(l)
    enddo
    close(99)

    write(str,'(A8,I3.3)') 'radfilez', ZZ
    open(99,file=str,form='formatted',status='old')
    read(99,*) dumr, dumi, nr
    close(99)

    allocate( projectors( nr, np ), radius(nr), p2(nr), Rovlp(np,np) )
    projectors = 0.0_DP
    Rovlp(:,:) = 0.0_DP

    ip = 0
    do l = lmin, lmax
      write(str,'(A,I1.1,A,I3.3)') 'ae', l, 'z', ZZ
      open(unit=99, file=str,form='formatted',status='old')
      do i = 1, nr
        read(99,*) radius(i), projectors(i,ip+1:ip+nproj(l))
      enddo
      close(99)
      ip = ip + nproj(l)
    enddo

    ip = 0
    do l = lmin, lmax
      do i = 1, nproj(l)
        ip = ip + 1
        ip2 = 0
        do l2 = lmin, lmax
          do j = 1, nproj(l2)
            ip2 = ip2 + 1
            p2(:) = projectors(:,ip)*projectors(:,ip2)*radius(:)**2
            
            Rovlp(ip2,ip) = integrate_log_grid(nr, radius, p2, .false., l, l2 )
            Rovlp(ip,ip2) = Rovlp(ip2,ip)
          enddo
        enddo
      enddo
    enddo

!    write(6,*) Rovlp(1:5,1)
!    write(6,*) Rovlp(1:5,2)
!    write(6,*) Rovlp(1:5,3)
!    write(6,*) Rovlp(1:5,4)
!    stop


    ! build YlmYl'm'
    ldim = (lmax + 1)**2
    allocate( bigY( ldim, ldim, 3, 3 ) )
    bigY = 0.0_DP

    do ip = 1, nsphpt
      rhat(1) = xsph(ip)
      rhat(2) = ysph(ip)
      rhat(3) = zsph(ip)
      lm1 = 0
      do l1 = 0, lmax
        do m1 = -l1, l1
          lm1 = lm1 + 1

          call newgetylm(l1,m1,xsph(ip),ysph(ip),zsph(ip),ylm1, yp)

          lm2 = 0
          do l2 = 0, lmax
            do m2 = -l2, l2
              lm2 = lm2 + 1
              call newgetylm(l2,m2,xsph(ip),ysph(ip),zsph(ip),ylm2, yp)


              do i = 1, 3
                do j = 1, 3
                
                  qij = -3.0_DP * rhat(i) * rhat(j)
                  if( i .eq. j ) qij = qij + 1.0_DP

                  bigY(lm2,lm1,j,i) = bigY(lm2,lm1,j,i) + qij*ylm1*conjg(ylm2)*wsph(ip)
                enddo
              enddo

            enddo
          enddo
        enddo
      enddo

    enddo
                

    write(str,'(A8,A2,I4.4)') 'parcksv.', el, iisite
    open(unit=99,file=str,form='unformatted',access='stream',status='old')
    read(99) nptot, ntot, nspin
  !  write(6,*) nptot, ntot, nspin
    allocate(cks(nptot, ntot, nspin) )
    read(99) cks
    close(99)

    allocate( rho( nptot, nptot, nspin ) ) 
    rho(:,:,:) = 0.0_DP
    netRho(:) = 0

  
    if( metal ) then
      if( nspin .ne. nspin2 ) then
        write(6,*) "parcks and nspin.ipt don't agree"
        stop
      endif
      if( ntot .ne. nk*nband ) then
        write(6,*) "parcks and bands*kpts don't agree"
        stop
      endif

      iks = 0
      do is = 1, nspin
        k = 0
        do ik = 1, nk
          iks = iks + 1
          do ib = 1, nband
            k = k + 1
            if( enk( ib, iks ) .le. efermi ) then
              do j = 1, nptot
                netRho(is) = netRho(is) + ( conjg(cks(j,k,is))*cks(j,k,is) )
                do i = 1, nptot
                  rho(i,j,is) = rho(i,j,is) + cks(i,k,is) * conjg(cks(j,k,is))
                enddo
              enddo
            endif
          enddo
        enddo
      enddo
    else
      do is = 1, nspin
        do k = 1, ntot
          do j = 1, nptot
            netRho(is) = netRho(is) + ( conjg(cks(j,k,is))*cks(j,k,is) )
            do i = 1, nptot
              rho(i,j,is) = rho(i,j,is) + cks(i,k,is) * conjg(cks(j,k,is))
            enddo
          enddo
        enddo
      enddo
    endif




    SumQij(:,:) = 0.0_DP
    do is = 1, nspin
      FullQij(:,:) = 0.0_DP
      
      j = 0
      lm2 = 0
      j2 = 0
      do l2 = lmin, lmax
        do m2 = -l2, l2
          lm2 = lm2 + 1
          do nu2 = 1, nproj(l2)
            j = j + 1
            j2 = j2 + 1

            i = 0
            lm1 = 0
            i2 = 0
            do l1 = lmin, lmax
              do m1 = -l1, l1
                lm1 = lm1 + 1
                do nu1 = 1, nproj(l1) 
                  i = i + 1
                  i2 = i2 + 1
!                  if( modulo(m1-m2,3) /= 0 ) cycle

                  FullQij(:,:) = FullQij(:,:) + rho(i,j,is) * (bigY(lm2,lm1,:,:)) * Rovlp(i2,j2)
                enddo
                i2 = i2 - nproj(l1)
              enddo
              i2 = i2 + nproj(l1)
            enddo

          enddo
          j2 = j2 - nproj(l2)
        enddo
        j2 = j2 + nproj(l2)
      enddo

!      do i = 1, 3
!        write(6,*) real(FullQij(:,i),DP)/real(nk,DP)/omega
!      enddo
!      do i = 1, 3
!        write(6,*) aimag(FullQij(:,i))/real(nk,DP)/omega
!      enddo
      if( is .eq. 1 ) then
        sumQij(:,:) = sumQij(:,:) + real(FullQij(:,:),DP)/real(nk,DP)/omega
      else
        sumQij(:,:) = sumQij(:,:) - real(FullQij(:,:),DP)/real(nk,DP)/omega
      endif
    enddo



    deallocate( rho, nproj, projectors, radius, p2, Rovlp, bigY, cks )
    if( netRho(1) .gt. netRho(2) ) then
      write(6,*) 'up', sumQij(1,1)
    else
      write(6,*) 'dw', sumQij(1,1)
    endif
    xx = xx + abs(sumQij(1,1))
  
    do i = 1, 3
      write(6,'(3F10.2)') sumQij(:,i)/abs(sumQij(1,1))
    enddo
    write(6,*) ''
!    if( mod( isite, 2 ) == 1 ) then
!    if( isite .lt.3 ) then
    if( netRho(1) .gt. netRho(2) ) then
      RunningSum(:,:) = RunningSum(:,:) + SumQij(:,:)
      SpinFreeSum(:,:) = SpinFreeSum(:,:) + SumQij(:,:)
    else
      RunningSum(:,:) = RunningSum(:,:) + SumQij(:,:)
      SpinFreeSum(:,:) = SpinFreeSum(:,:) - SumQij(:,:)
    endif

  enddo

  xx = xx / real(nsite,DP)
  RunningSum(:,:) = RunningSum(:,:)/xx
  write(6,*) xx, '----'
  do i = 1, 3
    write(6,'(3F10.1)') RunningSum(:,i)
  enddo
!  su = maxval( abs(RunningSum ) )
!  write(6,*) ''
!  do i = 1, 3
!    RunningSum(:,i) = RunningSum(:,i)/su
!    write(6,'(3F10.1)') RunningSum(:,i)
!  enddo
  su = SpinFreeSum(1,1)
  write(6,*) ''
  do i = 1, 3
    write(6,'(3F10.1)') SpinFreeSum(:,i)/su
  enddo

  inquire( file='NeelVector.ipt', exist=ex)
  if( ex ) then
    open(file='NeelVector.ipt',unit=99)
    read(99,*) neel(:)
    tl(:) = 0.0_DP
    do i = 1, 3
      do j = 1, 3
        tl(i) = tl(i) + RunningSum(i,j)*neel(j)
      enddo
    enddo
!    tl(:) = matmul( RunningSum, neel )
    write( 6, * )
    write( 6, * ) tl(:)
    close(99)
  endif



  contains 

  pure function integrate_log_grid( nr, radius, p2, zeroOrigin, l1, l2 ) result( integral )
    implicit none

    integer, intent(in) :: nr
    real(DP), intent(in) :: radius(nr), p2(nr)
    logical, intent(in) :: zeroOrigin
    integer, intent(in) :: l1, l2

    real(DP) :: integral
    real(DP) :: dlogr
    integer :: ir, ir0

    if( nr .lt. 2 ) then
      integral = 0.0_DP
      return
    endif

    dlogr = log( radius(nr) / radius(1) ) / real( nr - 1, DP )

    if( zeroOrigin ) then
      integral = radius(1) * p2(1) / real(l1+l2+3,DP)
    else
      integral = radius(1) * p2(1)
    endif

    if( mod( nr, 2 ) == 0 ) then
      integral = integral + 0.5_DP * dlogr &
                          * ( radius(1) * p2(1) + radius(2) * p2(2) )
      ir0 = 2
      if( nr .eq. 2 ) return
    else
      ir0 = 1
    endif

    integral = integral + dlogr / 3.0_DP * ( radius(ir0) * p2(ir0) + radius(nr) * p2(nr) )

    do ir = ir0 + 1, nr - 2, 2
      integral = integral + dlogr / 3.0_DP * &
                   ( 4.0_DP * radius(ir) * p2(ir) + 2.0_DP * radius(ir+1) * p2(ir+1) )
    enddo

    integral = integral + dlogr / 3.0_DP * ( 4.0_DP * radius(nr-1) * p2(nr-1)  )

  end function integrate_log_grid

end program Sij
