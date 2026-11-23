!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module moddump
!
! Convert a dump from the barotropic eos (ieos=8, no thermal energy) to an ideal gas (ieos=2):
! u = (P/rho)/(gamma-1) with P/rho from the barotropic law, so the temperature is unchanged.
! The barotropic parameters are set in the .moddump file (copy them from the .in file
! of the barotropic run). Use with an ISOTHERMAL=no build.
!
! :References: None
!
! :Owner: Daniel Price
!
! :Runtime parameters:
!   - drhocrit : *transition size between rhocrit0 & 1 (fraction of rhocrit0; barotropic eos)*
!   - gamma1   : *adiabatic index 1 (barotropic eos)*
!   - gamma2   : *adiabatic index 2 (barotropic eos)*
!   - gamma3   : *adiabatic index 3 (barotropic eos)*
!   - gamma4   : *adiabatic index 4 (barotropic eos)*
!   - rhocrit0 : *critical density 0 in g/cm^3 (barotropic eos)*
!   - rhocrit1 : *critical density 1 in g/cm^3 (barotropic eos)*
!   - rhocrit2 : *critical density 2 in g/cm^3 (barotropic eos)*
!   - rhocrit3 : *critical density 3 in g/cm^3 (barotropic eos)*
!   - rhocrit4 : *critical density 4 in g/cm^3 (barotropic eos)*
!
! :Dependencies: dim, eos, eos_barotropic, io, moddump_utils, part
!
 implicit none
 character(len=*), parameter, public :: moddump_flags = ''

contains

subroutine modify_dump(npart,npartoftype,massoftype,xyzh,vxyzu)
 use dim,            only:maxvxyzu
 use eos,            only:ieos,gamma,polyk,polyk2,init_eos
 use eos_barotropic, only:get_eos_barotropic,eos_info_barotropic
 use eos_barotropic, only:read_options_eos_barotropic,write_options_eos_barotropic
 use io,             only:iprint,fatal
 use moddump_utils,  only:get_moddump_options
 use part,           only:rhoh,igas,isdead_or_accreted
 integer, intent(inout) :: npart
 integer, intent(inout) :: npartoftype(:)
 real,    intent(inout) :: massoftype(:)
 real,    intent(inout) :: xyzh(:,:),vxyzu(:,:)
 integer :: i,ierr
 real    :: rhoi,ponrhoi,spsoundi,gammai,ponrhomax

 if (maxvxyzu < 4) call fatal('moddump','needs an ISOTHERMAL=no build to store the thermal energy')
 call get_moddump_options(read_options_eos_barotropic,write_options_eos_barotropic)

 ieos = 8
 call init_eos(ieos,ierr)
 if (ierr /= 0) call fatal('moddump','could not initialise the barotropic eos')
 call eos_info_barotropic(polyk,polyk2,iprint)
 gamma = 5./3.
 ponrhomax = 0.
 do i = 1,npart
    if (isdead_or_accreted(xyzh(4,i))) cycle
    rhoi = rhoh(xyzh(4,i),massoftype(igas))
    call get_eos_barotropic(rhoi,polyk,polyk2,ponrhoi,spsoundi,gammai)
    vxyzu(4,i) = ponrhoi/(gamma-1.)
    ponrhomax = max(ponrhomax,ponrhoi)
 enddo
 ieos = 2

 print*,' set u = (P/rho)/(gamma-1) from the barotropic eos, max P/rho = ',ponrhomax
 print*,' output dump has ieos = 2 and gamma = ',gamma

end subroutine modify_dump

end module moddump
