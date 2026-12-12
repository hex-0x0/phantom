!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module moddump
!
! Boss & Bodenheimer (1979) test as set up in Stamatellos et al. (2007), Sec 5.2:
! turns a uniform sphere centred on the origin into
!    rho = rho0 [1 + A cos(2 phi)],  A = 0.5,
! and adds solid-body rotation about z with Omega = 1.6e-12 rad/s.
!
! The perturbation is exact (not first order): each particle keeps r and z,
! its azimuth phi0 (uniform) is mapped to phi with
!    phi + (A/2) sin(2 phi) = phi0,
! which is the inverse of the cumulative distribution of 1 + A cos(2 phi).
!
! :References: Boss & Bodenheimer (1979); Stamatellos et al. (2007) A&A 475, 37
!
! :Owner: (local)
!
! :Runtime parameters: None
!
! :Dependencies: physcon, units
!
 implicit none
 character(len=*), parameter, public :: moddump_flags = ''

 real, parameter :: omega_cgs = 1.6e-12   ! rad/s
 real, parameter :: ampl      = 0.5       ! m=2 amplitude

contains

subroutine modify_dump(npart,npartoftype,massoftype,xyzh,vxyzu)
 use units, only:utime
 integer, intent(inout) :: npart
 integer, intent(inout) :: npartoftype(:)
 real,    intent(inout) :: massoftype(:)
 real,    intent(inout) :: xyzh(:,:),vxyzu(:,:)
 integer :: i,it
 real    :: rxy,phi0,phi,f,fp,omega

 omega = omega_cgs*utime
 print "(a,es12.5,a,es12.5,a)",' BB79: Omega = ',omega_cgs,' rad/s = ',omega,' code units'
 print "(a,f6.3)",' BB79: m=2 amplitude = ',ampl

 do i=1,npart
    rxy  = sqrt(xyzh(1,i)**2 + xyzh(2,i)**2)
    phi0 = atan2(xyzh(2,i),xyzh(1,i))
    phi  = phi0
    do it=1,50
       f   = phi + 0.5*ampl*sin(2.*phi) - phi0
       fp  = 1. + ampl*cos(2.*phi)
       phi = phi - f/fp
       if (abs(f) < 1.e-12) exit
    enddo
    xyzh(1,i) = rxy*cos(phi)
    xyzh(2,i) = rxy*sin(phi)
    !--solid-body rotation about z
    vxyzu(1,i) = -omega*xyzh(2,i)
    vxyzu(2,i) =  omega*xyzh(1,i)
    vxyzu(3,i) =  0.
 enddo

end subroutine modify_dump

end module moddump
