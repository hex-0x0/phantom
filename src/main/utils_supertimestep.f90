!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module timestep_sts
!
! Super-timestepping (Alexiades, Amiez & Gremaud 1996) for the diffusive
!  non-ideal MHD terms (Ohmic resistivity and ambipolar diffusion), as in
!  Wurster, Price & Ayliffe (2014). A step dt longer than the diffusive
!  timestep dtdiff is split into Nsts unequal supersteps dtau_j, stable as
!  a set although some exceed dtdiff; if that is not stable enough, the
!  step is first split into Nmega megasteps of Nsts supersteps each.
!
!  The control routine, step_sts, is in step_supertimestep.f90; this module
!  holds the coefficients, the superstep sizes and the particle activity.
!  With individual timesteps, only particles whose diffusive timestep is
!  shorter than their own (ibin_sts > ibin) take the supersteps; the
!  others are only active in the last one.
!
! :References:
!   Alexiades V., Amiez G., Gremaud P.A., 1996, Commun. Numer. Meth. Eng., 12, 31
!   Wurster J., Price D.J., Ayliffe B., 2014, MNRAS 444, 1104
!
! :Owner: Daniel Price
!
! :Runtime parameters:
!   - use_sts : *super-timestep the Ohmic and ambipolar terms (instead of limiting dt)*
!
! :Dependencies: dim, infile_utils, io, part, timestep
!
 use part,     only:istsactive,ibin_sts
 use timestep, only:bignumber
 implicit none

 !--control variables
 logical,         public    :: use_sts      = .false. ! super-timestep the diffusive terms
 logical,         public    :: sts_it_n     = .true.  ! this is the last (or only) step of the set
 !--parameters
 integer,         parameter :: nnu          =   12    ! The maximum number of supersteps allowed (stable, but slightly slower if 20)
 integer,         parameter :: dtcoef_max   =   18    ! The maximum number of dtdiff coefficients (retest if changed)
 integer,         parameter :: ndtau_init   =  256    ! Initial size of the dtau array (grown if Nsts*Nmega is larger)
 real,            parameter :: nu_min       =  1.0e-4 ! The minimum allowed nu (retest if changed)
 real,            parameter :: sts_max_rat  = 20.0    ! The maximum ratio of dtau(1) to dtdiff (retest if changed)
 !
 integer,         parameter :: iNosts       =  0      ! No super-timestepping required
 integer,         parameter :: iNsts        =  1      ! can use N \propto sqrt(dt/dtdiff)
 integer,         parameter :: iNmegasts    =  2      ! increased N using Nmegatseps
 integer,         parameter :: iNostsSml    =  3      ! using Nreal ~ dt/didiff (since Nsupersteps = Nreal for small Nreal)
 integer,         parameter :: iNostsBig    =  4      ! using Nreal since Nsts > nnu, or Nsts*Nmega > Nreal
 !
 integer(kind=1), parameter :: isactive_no  =  0      ! for individual timesteps: particle is inactive
 integer(kind=1), parameter :: isactive_yes =  1      ! for individual timesteps: particle is active as per normal
 integer(kind=1), parameter :: isactive_sts =  2      ! for individual timesteps: particle is active and requires STS
 !
 integer(kind=1), parameter :: ino          =  0      ! States that this dtau is in the middle of the sequence; needed if megasteps used
 integer(kind=1), parameter :: iyes         =  1      ! States that this dtau is at the beginning of the sequence; needed if megasteps used
 !
 !--variables
 integer(kind=1), allocatable, public :: isfirstdtau(:)
 real,            allocatable, public :: dtau(:)
 real,            public    :: nu(nnu,dtcoef_max),dtdiffcoef(dtcoef_max)
 integer,         public    :: nbinmaxsts,Nmegasts_done,Nmegasts_now,Nmegasts_next
 integer,         public    :: Nreal,Nsts,icase_sts

 public                     :: sts_initialise,sts_init_bins,sts_init_step
 public                     :: sts_get_dtau_next,sts_get_dtau_array
 public                     :: sts_initialise_activity,sts_set_active_particles
 public                     :: write_options_sts,read_options_sts
 public                     :: iNosts,iNsts,iNmegasts,iNostsSml,iNostsBig

 private

contains

!----------------------------------------------------------------
!+
!  This will initialise the values for sts_check_dt.
!+
!----------------------------------------------------------------
subroutine sts_initialise(ierr,dtdiff)
 integer, intent(out)   :: ierr
 real,    intent(inout) :: dtdiff
 integer                :: i
 !
 !--Initialise values
 ierr          = 0
 sts_it_n      = .true.
 dtdiff        = bignumber
 nbinmaxsts    = 0
 Nmegasts_done = 0
 if (.not.allocated(dtau)) allocate(dtau(ndtau_init),isfirstdtau(ndtau_init))
 ibin_sts(:)   = 0
 istsactive(:) = isactive_yes

 do i = 1,dtcoef_max
    dtdiffcoef(i) = 0.9 - (i-1)*0.05
    call sts_init_nu(nu(1:nnu,i),dtdiffcoef(i),ierr)
    if (ierr > 0) return
 enddo

end subroutine sts_initialise
!----------------------------------------------------------------
!+
!  This will precalculate nu for N = 1,nnu for a given dt & dtdiff,
!  where dt & dtdiff are related via
!     N = int(sqrt(dt/(dtdiffcoef*dtdiff)))+1
!     dtdiff_used = dt/(dtdiffcoef*N**2)
!
!  To get the values to govern the super-timestepping, we should solve
!     f(x) = dt - dtdiff*N/(2.0*sqrt(nu)) * (A-B)/(A+B)
!  where
!      A = (1.0+sqrt(nu))**2N
!      B = (1.0-sqrt(nu))**2N
!      dt,dtdiff are related as above
!  Since we are only interested in x such that f(x) = 0,
!  for stability, we will use
!      f(x) = 2*nu**1.5*(A+B)*dt - N*nu*dtdiff * (A-B)
!  We will use Newton's method to pre-calculate nu.
!+
!----------------------------------------------------------------
pure subroutine sts_init_nu(nu_col,dtdiffcoef_in,ierr)
 integer, intent(out) :: ierr
 real,    intent(in)  :: dtdiffcoef_in
 real,    intent(out) :: nu_col(:)
 integer, parameter   :: ctrmax       = 10000
 integer, parameter   :: iter_tol_max = 4
 real,    parameter   :: tol0         = 1.0e-14
 integer              :: i,ctr,N,twoN,iter_tol
 real                 :: f,A,B,dfdnu,dAdnu,dBdnu
 real                 :: nuold,nunew,nurat,tol,realN
 logical              :: getnu

 ! Initialise global values
 nu_col   = 1.0
 ierr     = 0

 ! Iterate to obtain the remaining nu-values
 do i = 2,nnu
    iter_tol = 0
    tol      = tol0
    getnu    = .true.
    do while ( getnu )
       ! Initialise values
       ctr   = 0
       N     = i
       twoN  = 2*N
       realN = real(N)
       if (nu_col(i-1) > 0.0) then
          nuold = nu_col(i-1)*0.999 ! refined first guess
       else
          nuold = nu_col(i)
       endif
       nurat = tol*2.0
       ! Iterate
       do while (ctr < ctrmax .and. nurat > tol)
          A     =                    (1.+sqrt(nuold))**twoN
          B     =                    (1.-sqrt(nuold))**twoN
          dAdnu =  realN/sqrt(nuold)*(1.+sqrt(nuold))**(twoN-1)
          dBdnu = -realN/sqrt(nuold)*(1.-sqrt(nuold))**(twoN-1)
          f     = 2.*nuold**1.5*(A+B)*realN*dtdiffcoef_in - nuold*(A-B)
          dfdnu = realN*sqrt(nuold)*dtdiffcoef_in*(3.*(A+B)+2.*nuold*(dAdnu+dBdnu))   &
                - (A-B+nuold*(dAdnu-dBdnu))
          nunew = nuold - f/dfdnu
          nurat = abs( 1. - nunew/nuold )
          nuold = nunew
          ctr   = ctr + 1
          if (nunew > 1.0 .or. nunew < epsilon(nunew)) then
             ! if a solution does not exist within 0 < nu < 1, then set to 0
             nuold = 0.0
             nurat = 0.0
             getnu = .false.
          endif
       enddo
       if (ctr >= ctrmax .and. iter_tol < iter_tol_max) then
          tol      = tol * 10.0
          iter_tol = iter_tol + 1
       else
          getnu = .false.
       endif
    enddo
    if (nuold > 1.0 .or. nuold < 0.0 .or. iter_tol == iter_tol_max) then
       ierr = 1                       ! call error
       return
    elseif (nuold > nu_min) then
       nu_col(i) = nuold              ! save value
    else
       nu_col(i) = 0.0                ! solution is outside of 0 < nu < 1; set to 0 to be ignored
    endif
 enddo

end subroutine sts_init_nu
!------------------------------------------------------------
!+
!  After twas is initialised from init_step in step_leapfrog.f90,
!  overwrite twas for the particles that will undergo super-timestepping
!+
!----------------------------------------------------------------
!+
!  On startup, move the particles that need super-timestepping onto
!  the bin they would have been given at the end of a step (as in the
!  corrector), so that they are active on every step and dtdiff always
!  includes them. Otherwise a particle on a long timestep whose diffusive
!  bin is shorter is first evolved with neither STS nor the diffusive
!  timestep limiting it.
!+
!----------------------------------------------------------------
subroutine sts_init_bins(npart,nbinmax)
 use dim,  only:ind_timesteps
 use part, only:ibin
 integer,         intent(in) :: npart
 integer(kind=1), intent(in) :: nbinmax
 integer                     :: i

 if (.not.ind_timesteps) return

!$omp parallel do default(none) schedule(static) &
!$omp shared(npart,ibin,ibin_sts,nbinmax) &
!$omp private(i)
 do i=1,npart
    if (ibin_sts(i) > ibin(i)) ibin(i) = min(ibin_sts(i),nbinmax)
 enddo
!$omp end parallel do

end subroutine sts_init_bins
!------------------------------------------------------------
subroutine sts_init_step(npart,timei,dtau_in)
 use dim,  only:ind_timesteps
 use part, only:ibin,twas
 integer, intent(in) :: npart
 real,    intent(in) :: timei,dtau_in
 integer             :: i

 if (.not.ind_timesteps) return

!$omp parallel do default(none) schedule(static) &
!$omp shared(npart,ibin,ibin_sts,twas,timei,dtau_in) &
!$omp private(i)
 do i=1,npart
    if (ibin_sts(i) > ibin(i)) twas(i) = timei + 0.5*dtau_in
 enddo
!$omp end parallel do

end subroutine sts_init_step
!----------------------------------------------------------------
!+
!  Calculate the next dt value, dtau_next
!+
!----------------------------------------------------------------
subroutine sts_get_dtau_next(dtau_next,dt_in,dtmax,dtdiff_in,nbinmax)
 integer(kind=1), intent(in),  optional :: nbinmax
 real,            intent(out)           :: dtau_next
 real,            intent(in)            :: dt_in,dtmax,dtdiff_in
 real                                   :: dt_next,dt_remain
 integer                                :: i,Nmega_tmp,Nms_p1

 ! For individual dt, nbinmax may change during our superstepping, thus
 ! always compare against this.
 if (present(nbinmax)) then
    dt_next = dtmax/2**nbinmax    ! individual timesteps
 else
    dt_next = dt_in               ! global timesteps
 endif

 if ( sts_it_n ) then
    ! We are currently on the final super-timestep, thus need to predict
    ! what will happen next loop so that we can calculate its dtau_next
    Nmegasts_done = 0 ! Since we are resetting the dtau array
    call sts_get_dtau_array(Nmegasts_next,dt_next,dtdiff_in)
    dtau_next = dtau(1)
 else
    Nms_p1 = Nmegasts_done+1
    dtau_next = dtau(Nms_p1)
    if (isfirstdtau(Nms_p1)==iyes .and. dtau_next > dt_next) then
       write(*,'(a)') "Super-timestep: sts_get_dtau_next: dtau_next > dt_next thus modifying mid-mega-step"
       dt_remain = 0.
       do i = Nms_p1,Nmegasts_now
          dt_remain = dt_remain + dtau(i)
       enddo
       Nmega_tmp = 0
       do while (dtau_next > dt_next)
          Nmega_tmp = Nmega_tmp + 1
          call sts_get_dtau_array(Nmegasts_now,dt_remain,dtdiff_in,Nmega_tmp)
          dtau_next = dtau(Nms_p1)
       enddo
    endif
 endif

end subroutine sts_get_dtau_next
!----------------------------------------------------------------
!+
!  Calculates all the dtau's require for this Nsts*Nmega; can
!  revise on the fly if necessary
!+
!----------------------------------------------------------------
subroutine sts_get_dtau_array(Nmegasts,dt_next,dtdiff_in,Nmega_in)
 real,    intent(in)           :: dt_next,dtdiff_in
 integer, intent(out)          :: Nmegasts
 integer, intent(in), optional :: Nmega_in
 real                          :: dtdiff_used,nu_local
 integer                       :: i,j,k,Nmega
 logical                       :: calc_dtau

 ! Determine the number of real steps required;
 ! if Nmegasts_done > 0, then this is the real steps remaining
 Nreal = int(dt_next/dtdiff_in) + 1

 ! Calculate the number of super and mega steps
 if (present(Nmega_in)) then
    call sts_get_Ndtdiff(dt_next/real(Nmega_in),dtdiff_in,dtdiff_used,Nsts,Nmega,nu_local,Nreal,icase_sts)
    Nmega = Nmega * Nmega_in
 else
    call sts_get_Ndtdiff(dt_next,dtdiff_in,dtdiff_used,Nsts,Nmega,nu_local,Nreal,icase_sts)
 endif
 Nmegasts = Nmegasts_done + Nsts*Nmega

 ! make room for all the steps (the ones already taken are kept)
 if (Nmegasts > size(dtau)) call grow_dtau(Nmegasts)

 ! set cases
 if (icase_sts==iNosts) then
    dtau(1)        = dt_next
    isfirstdtau(1) = iyes
    return
 elseif (icase_sts==iNsts .or. icase_sts==iNmegasts) then
    calc_dtau = .true.
 else ! includes iNostsSml, iNostsBig & iNosts (where Nreal = 1)
    calc_dtau = .false.
 endif

 ! set the time array and note which times are the first in the set of supersteps
 k = Nmegasts_done
 do j = 1,Nmega
    do i = 1,Nsts
       k = k + 1
       if (calc_dtau) then
          dtau(k) = sts_get_dtau(i,Nsts,nu_local,dtdiff_used)
          if (i==1) then
             isfirstdtau(k) = iyes
          else
             isfirstdtau(k) = ino
          endif
       else
          dtau(k)        = dt_next/real(Nreal)
          isfirstdtau(k) = iyes
       endif
    enddo
 enddo

end subroutine sts_get_dtau_array
!----------------------------------------------------------------
!+
!  enlarge the arrays of superstep sizes to hold at least n steps,
!  keeping those already set
!+
!----------------------------------------------------------------
subroutine grow_dtau(n)
 integer, intent(in) :: n
 real,            allocatable :: dtau_new(:)
 integer(kind=1), allocatable :: isfirst_new(:)
 integer :: nold,nnew

 nold = size(dtau)
 nnew = max(n,2*nold)
 allocate(dtau_new(nnew),isfirst_new(nnew))
 dtau_new(1:nold)    = dtau
 isfirst_new(1:nold) = isfirstdtau
 call move_alloc(dtau_new,dtau)
 call move_alloc(isfirst_new,isfirstdtau)

end subroutine grow_dtau
!----------------------------------------------------------------
!+
!  Calculates N and the revised dtdiff
!+
!----------------------------------------------------------------
subroutine sts_get_Ndtdiff(dt,dtdiff_in,dtdiff_out,Nsts,Nmega,nu_local,Nreal,icase)
 real,    intent(in)    :: dt,dtdiff_in
 real,    intent(out)   :: dtdiff_out,nu_local
 integer, intent(in)    :: Nreal
 integer, intent(out)   :: Nsts,icase,Nmega
 integer                :: i
 real                   :: dtau_local
 logical                :: find_dtdiff

 ! default values, to avoid compiler warnings
 nu_local = 0.2
 dtdiff_out = dtdiff_in ! to avoid compiler warnings

 ! Determine values for super-timestepping
 if (dt > dtdiff_in .and. dtdiff_in > tiny(dtdiff_in) .and. dtdiff_in < bignumber) then
    find_dtdiff = .true.
    i           = 1
    Nmega       = 1
    do while (find_dtdiff)
       Nsts = int( sqrt(dt/(dtdiffcoef(i)*dtdiff_in*Nmega)) ) + 1
       if (Nsts*Nmega >= Nreal) find_dtdiff = .false.
       if (find_dtdiff) then
          dtdiff_out = sts_get_dtdiff(i,dt/real(Nmega),Nsts)
          if (Nsts < nnu) then
             nu_local   = nu(Nsts,i)
             dtau_local = sts_get_dtau(1,Nsts,nu_local,dtdiff_out)
             ! if ratio is too big, or nu is too small, try again with different values
             if (dtau_local > dtdiff_in*sts_max_rat .or. nu_local < nu_min) then ! tests of an extreme case showed this is required
                call sts_update_i_nmega(i,Nmega)
             else
                find_dtdiff = .false.
             endif
          else
             call sts_update_i_nmega(i,Nmega)
          endif
       endif
    enddo

    ! Set the icase number & modify Nsts & Nmega as required
    if (Nmega==1) then
       if (Nsts == 1) then
          icase = iNosts
       elseif (Nsts==Nreal) then
          icase = iNostsSml
       elseif (Nsts > nnu .or. Nsts > Nreal) then
          icase = iNostsBig
          Nsts  = Nreal
       else
          icase = iNsts
       endif
    else
       if (Nsts == 1 .or. Nsts*Nmega >= Nreal) then
          icase = iNostsBig
          Nmega = 1
          Nsts  = Nreal
       else
          icase = iNmegasts
       endif
    endif
 else
    Nmega      = 1
    Nsts       = 1
    dtdiff_out = bignumber
    icase      = iNosts
 endif

end subroutine sts_get_Ndtdiff

!----------------------------------------------------------------
!+
!  try the next dtdiff coefficient, or one more megastep once
!  all the coefficients have been tried
!+
!----------------------------------------------------------------
subroutine sts_update_i_nmega(i,Nmega)
 integer, intent(inout) :: i,Nmega

 i = i + 1
 if (i > dtcoef_max) then
    Nmega = Nmega + 1
    i     = 1
 endif

end subroutine sts_update_i_nmega
!----------------------------------------------------------------
!+
!  Calculate the revised diffusive timestep only
!+
!----------------------------------------------------------------
pure real function sts_get_dtdiff(i,dt,N)
 real,    intent(in)  :: dt
 integer, intent(in)  :: i,N

 sts_get_dtdiff =  dt/(dtdiffcoef(i)*real(N)**2)

end function sts_get_dtdiff
!----------------------------------------------------------------
!+
!  Calculate the timestep
!+
!----------------------------------------------------------------
pure real function sts_get_dtau(j,N,nu0,dtdiff_in)
 integer, intent(in)  :: j,N
 real,    intent(in)  :: nu0,dtdiff_in
 real, parameter      :: pibytwo = 2.*atan(1.)

 sts_get_dtau = dtdiff_in /&
                ((nu0-1.)*cos(pibytwo*real(2*j-1)/real(N)) + 1.+nu0)

end function sts_get_dtau
!----------------------------------------------------------------
!+
!  Set active particle list to distinguish between
!  inactive particles, (normal) active particle, and active
!  particles requiring sts; this will prevent confusion of
!  particles switching ibin's during while super-timestepping
!+
!----------------------------------------------------------------
subroutine sts_initialise_activity(nactive_sts,npart,ibin,iphase)
 integer,         intent(in)  :: npart
 integer(kind=1), intent(in)  :: ibin(:),iphase(:)
 integer        , intent(out) :: nactive_sts
 integer                      :: i

 nactive_sts = 0
!$omp parallel do default(none) schedule(static) &
!$omp shared(npart,ibin,ibin_sts,iphase,istsactive) &
!$omp private(i) &
!$omp reduction(+:nactive_sts)
 do i = 1,npart
    if (iphase(i) > 0) then
       ! particle is active
       if (ibin_sts(i) > ibin(i)) then
          istsactive(i) = isactive_sts
          nactive_sts   = nactive_sts + 1
       else
          istsactive(i) = isactive_yes
       endif
    else
       istsactive(i) = isactive_no
    endif
 enddo
!$omp end parallel do

end subroutine sts_initialise_activity
!----------------------------------------------------------------
!+
!  routine to set iactive flag determining whether a particle's
!  forces are to be evaluated on the current timestep.
!  A modified version of set_active_particles
!+
!----------------------------------------------------------------
subroutine sts_set_active_particles(npart,nactive,all_active)
 use part, only: isdead_or_accreted,iamtype,isetphase,iphase,xyzh
 integer,         intent(in)    :: npart
 integer,         intent(out)   :: nactive
 logical,         intent(in)    :: all_active
 integer                        :: i,itype
 integer(kind=1)                :: isactive_opt2
 logical                        :: iactivei

 nactive = 0
 if (all_active) then
    isactive_opt2 = isactive_yes
 else
    isactive_opt2 = isactive_sts
 endif
!$omp parallel do default(none) schedule(static) &
!$omp shared(npart,iphase,xyzh,istsactive,isactive_opt2) &
!$omp private(i,itype,iactivei) &
!$omp reduction(+:nactive)
 do i=1,npart
    if (.not.isdead_or_accreted(xyzh(4,i))) then
       if (istsactive(i)==isactive_sts .or. istsactive(i)==isactive_opt2) then
          iactivei = .true.
          nactive  = nactive + 1
       else
          iactivei = .false.
       endif
       itype     = iamtype(iphase(i))
       iphase(i) = isetphase(itype,iactivei)
    endif
 enddo
!$omp end parallel do

end subroutine sts_set_active_particles

!-----------------------------------------------------------------------
!+
!  writes input options to the input file
!+
!-----------------------------------------------------------------------
subroutine write_options_sts(iunit)
 use infile_utils, only:write_inopt
 integer, intent(in) :: iunit

 call write_inopt(use_sts,'use_sts','super-timestep the Ohmic and ambipolar terms (instead of limiting dt)',iunit)

end subroutine write_options_sts

!-----------------------------------------------------------------------
!+
!  reads input options from the input file
!+
!-----------------------------------------------------------------------
subroutine read_options_sts(db,nerr)
 use infile_utils, only:inopts,read_inopt
 use dim,          only:gr
 use io,           only:error
 type(inopts), intent(inout) :: db(:)
 integer,      intent(inout) :: nerr

 call read_inopt(use_sts,'use_sts',db,errcount=nerr,default=use_sts)
 if (use_sts .and. gr) then
    call error('read_options_sts','super-timestepping is not compatible with general relativity')
    nerr = nerr + 1
 endif

end subroutine read_options_sts
!----------------------------------------------------------------
end module timestep_sts
