!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module resistivity_implicit
!
! Implicit integration of Ohmic resistivity
!
!  Solves only the Ohmic part of the induction equation,
!
!     dB/dt = -curl(eta J),  J = curl B,
!
!  with the same SPH discretisation as the explicit term in force:
!  J from the difference curl of the density loop,
!
!     J_a = 1/rho_a sum_b m_b G_a(r_ab) (B_a - B_b) x rhat_ab,
!
!  and d(B/rho)/dt from the symmetric pair term of force,
!
!     d(B_a/rho_a)/dt = sum_b m_b (eta_a G_a J_a/rho_a^2
!                                 + eta_b G_b J_b/rho_b^2) x rhat_ab,
!
!  where G_a = |grad W(h_a)|/Omega_a (signed, as grkern). Written as
!  M dB/dt = -K B with M = m/rho, K = D^T W D, D the curl above and
!  W = m eta/rho, so B.K B = sum m eta J^2/rho: K is symmetric and
!  positive semi-definite, as in the explicit scheme, which conserves
!  energy. With a theta scheme in time (theta = 1 backward Euler, the
!  default, or theta = 1/2 Crank-Nicolson),
!
!     (M/dt + theta K) dB = -K B^n,
!
!  which is symmetric positive definite, also with individual timesteps
!  (dt_a only enters M/dt, and particles not being updated are held
!  fixed). The three components are coupled, so it is one conjugate
!  gradient solve (utils_pcg, Jacobi preconditioner) for 3 x nrow
!  unknowns, matrix-free, each product being two neighbour loops.
!
!  An earlier version used the Brookshaw Laplacian div(eta grad B), as in
!  Wurster, Bate & Price (2018), appendix A. It damped particle-scale
!  structure much faster than the explicit term (by 3-18 times at the
!  peak of B in a collapse), giving a peak B ~10% low by 1e-9 g/cm^3.
!  Crank-Nicolson does not damp modes with k^2 eta dt >> 1, which grew
!  until the run stopped on div B in the same collapse.
!
!  The magnetic energy lost goes into the gas,
!
!     du_a = dt_a eta_a |J_a(Bbar)|^2/rho_a
!            + (theta - 1/2) |B_a^{n+1} - B_a^n|^2/rho_a,
!
!  Bbar = theta B^{n+1} + (1-theta) B^n: the Ohmic heating of force at
!  Bbar plus, for theta > 1/2, the extra damping of the time
!  discretisation, so the heating is never negative. With a global
!  timestep it balances the change in sum m B^2/(2 rho) to the solver
!  tolerance; with individual timesteps only approximately.
!
!  The routine returns the changes in B/rho and u rather than applying
!  them: it is called from step after the predictor call to derivs, on the
!  predicted variables, and the caller adds the changes to both the
!  predicted and the evolved arrays. The explicit Ohmic terms are then
!  switched off in force.
!
!  Not done yet (see the notes at the end of this module):
!   - MPI (stops at startup when run on more than one task)
!   - unequal particle masses: G_a here is grad W/Omega, which is what
!     force and dens use only for equal masses
!
! :References:
!   Wurster, Bate & Price (2018), MNRAS 476, 2063
!   Price et al. (2018), PASA 35, e031 (section 2.11)
!
! :Owner: (unassigned)
!
! :Runtime parameters:
!   - implicit_ohm : *integrate Ohmic resistivity implicitly*
!   - itsmax_ohm   : *max number of iterations for implicit Ohmic solve*
!   - theta_ohm    : *time centring of implicit Ohmic solve (0.5=Crank-Nicolson, 1=backward Euler)*
!   - tol_ohm      : *tolerance on residual of implicit Ohmic solve*
!
! :Dependencies: boundary, dim, implicit, infile_utils, io, kernel,
!   neighcompact, part, pcg
!
 implicit none
 logical, public :: implicit_ohm = .false. ! integrate Ohmic resistivity implicitly
 real,    public :: tol_ohm    = 1.e-6  ! residual reduction for convergence
 integer, public :: itsmax_ohm = 200    ! maximum number of CG iterations
 real,    public :: theta_ohm  = 1.     ! 1 = backward Euler, 0.5 = Crank-Nicolson

 integer, parameter, public :: ierr_failed_to_converge  = 1, &
                               ierr_neighbourlist_empty = 3
 ! particles handed to a thread at a time, as in radiation_implicit
 integer, parameter :: nchunk = 64
 character(len=*), parameter :: label = 'resistivity_implicit'

 ! state seen by the operator, preconditioner and stopping test given to pcg_solve
 integer :: nrow,npart_solve
 real    :: rnorm0
 integer, allocatable :: irow(:)      ! row of particle i in the solve, 0 if held fixed
 real,    allocatable :: rhat(:,:)    ! unit vector from b to a, per neighbour pair
 real,    allocatable :: gma(:),gmb(:) ! m_b G_a(r_ab) and m_b G_b(r_ab), per neighbour pair
 real,    allocatable :: rhop(:),etap(:),pmp(:) ! density, eta_ohm and mass of each particle
 real,    allocatable :: dmass(:)     ! m_a/(rho_a dt_a) of each row
 real,    allocatable :: diag(:)      ! diagonal of the matrix, 3 per row
 real,    allocatable :: vp(:,:),jp(:,:),kv(:,:) ! work arrays per particle

 private
 public :: do_ohmic_implicit
 public :: write_options_resistivity_implicit,read_options_resistivity_implicit

contains

!---------------------------------------------------------
!+
!  change in B/rho and u from the Ohmic term alone,
!  integrated implicitly over dt_ohm(i) for each particle;
!  particles with dt_ohm(i) = 0 are held fixed
!+
!---------------------------------------------------------
subroutine do_ohmic_implicit(npart,xyzh,Bevol,eta_nimhd,dt_ohm,dBevol_ohm,du_ohm,ierr)
 use dim,          only:mpi,maxvxyzu
 use io,           only:fatal,warning,error,nprocs,id,master,iverbose
 use part,         only:hfact
 use kernel,       only:radkern
 use implicit,     only:allocate_memory_implicit,grow_neighbour_storage_implicit,&
                        ivar,ijvar,ncompact,ncompactlocal,icompactmax
 use neighcompact, only:get_compacted_neighbour_list
 use pcg,          only:pcg_solve
 integer, intent(in)    :: npart
 real,    intent(in)    :: xyzh(:,:),Bevol(:,:),eta_nimhd(:,:),dt_ohm(:)
 real,    intent(out)   :: dBevol_ohm(:,:),du_ohm(:)
 integer, intent(out)   :: ierr
 real, allocatable :: Bold(:,:),Bnew(:,:),dti(:)
 real, allocatable :: x(:),r(:),z(:),p(:),w(:)
 integer :: nedges,niter,ierr_pcg,n3

 ierr = 0
 dBevol_ohm(:,1:npart) = 0.
 du_ohm(1:npart) = 0.
 if (mpi .and. nprocs > 1) call fatal(label,'implicit Ohmic resistivity not yet implemented with MPI')

 call allocate_memory_implicit(npart,radkern,hfact,ierr)
 do
    call get_compacted_neighbour_list(xyzh,ivar,ijvar,ncompact,ncompactlocal,nedges)
    if (nedges <= icompactmax) exit
    call grow_neighbour_storage_implicit(nedges,ierr)
 enddo
 if (ncompact <= 0 .or. ncompactlocal <= 0) then
    call error(label,'empty neighbour list - need to call build_tree first?')
    ierr = ierr_neighbourlist_empty
    return
 endif

 nrow = ncompactlocal
 npart_solve = npart
 n3   = 3*nrow
 allocate(Bold(3,npart),Bnew(3,npart),dti(npart))
 allocate(irow(npart),rhat(3,icompactmax),gma(icompactmax),gmb(icompactmax))
 allocate(rhop(npart),etap(npart),pmp(npart),dmass(nrow),diag(n3))
 allocate(vp(3,npart),jp(3,npart),kv(3,npart))
 allocate(x(n3),r(n3),z(n3),p(n3),w(n3))

 call load_fields(npart,xyzh,Bevol,eta_nimhd,Bold)
 call set_rows(nrow,ivar,dt_ohm,dti,irow)
 if (count(irow(1:npart) > 0) == 0) then
    deallocate(Bold,Bnew,dti,x,r,z,p,w)
    call release_storage
    return
 endif
 call fill_coefficients(nrow,ivar,ijvar,npart,xyzh)
 call fill_diagonal(nrow,ivar,ijvar,npart,dti,theta_ohm)

 !--right hand side -K B^n, then one coupled solve for the change in B
 call apply_K(Bold,kv)
 call gather_rows(kv,r)
 r = -r
 rnorm0 = sqrt(dot_product(r,r))
 call pcg_solve(n3,apply_matrix,apply_jacobi,ohm_converged,itsmax_ohm,x,r,z,p,w,niter,ierr_pcg)

 if (ierr_pcg /= 0 .or. .not.ohm_converged(n3,r)) then
    call warning(label,'conjugate gradient did not converge, using B anyway',ival=niter)
    ierr = ierr_failed_to_converge
 elseif (iverbose >= 1 .and. id==master) then
    print "(1x,a,i4,a)",label//': converged in ',niter,' iterations'
 endif

 call scatter_rows(x,vp)
 Bnew = Bold + vp(:,1:npart)

 call get_changes(npart,dti,theta_ohm,maxvxyzu >= 4,Bold,Bnew,dBevol_ohm,du_ohm)

 deallocate(Bold,Bnew,dti,x,r,z,p,w)
 call release_storage

end subroutine do_ohmic_implicit

!---------------------------------------------------------
!+
!  free the storage seen by the operator
!+
!---------------------------------------------------------
subroutine release_storage

 if (allocated(irow))  deallocate(irow)
 if (allocated(rhat))  deallocate(rhat)
 if (allocated(gma))   deallocate(gma)
 if (allocated(gmb))   deallocate(gmb)
 if (allocated(rhop))  deallocate(rhop)
 if (allocated(etap))  deallocate(etap)
 if (allocated(pmp))   deallocate(pmp)
 if (allocated(dmass)) deallocate(dmass)
 if (allocated(diag))  deallocate(diag)
 if (allocated(vp))    deallocate(vp)
 if (allocated(jp))    deallocate(jp)
 if (allocated(kv))    deallocate(kv)

end subroutine release_storage

!---------------------------------------------------------
!+
!  B (not B/rho), density, mass and eta_ohm of every
!  local particle; eta is zero for particles that are
!  not gas, which then take no part in the solve
!+
!---------------------------------------------------------
subroutine load_fields(npart,xyzh,Bevol,eta_nimhd,Bold)
 use dim,  only:maxphase,maxp
 use part, only:rhoh,get_pmass,iohm,iphase,iamtype,igas
 integer, intent(in)  :: npart
 real,    intent(in)  :: xyzh(:,:),Bevol(:,:),eta_nimhd(:,:)
 real,    intent(out) :: Bold(:,:)
 integer :: i

 !$omp parallel do schedule(static) default(none) &
 !$omp shared(npart,xyzh,Bevol,eta_nimhd,Bold,rhop,etap,pmp,iphase,maxphase,maxp) private(i)
 do i=1,npart
    pmp(i)    = get_pmass(i,.true.)
    rhop(i)   = rhoh(xyzh(4,i),pmp(i))
    Bold(:,i) = Bevol(1:3,i)*rhop(i)
    etap(i)   = eta_nimhd(iohm,i)
    if (maxphase==maxp) then
       if (iamtype(iphase(i)) /= igas) etap(i) = 0.
    endif
 enddo
 !$omp end parallel do

end subroutine load_fields

!---------------------------------------------------------
!+
!  choose the particles to update: gas particles in the
!  solve with a non-zero timestep, except boundary
!  particles, which are held fixed as neighbours
!+
!---------------------------------------------------------
subroutine set_rows(nrow,ivar,dt_ohm,dti,irow)
 use dim,  only:maxphase,maxp
 use part, only:iphase,iamtype,igas
 integer, intent(in)  :: nrow,ivar(:,:)
 real,    intent(in)  :: dt_ohm(:)
 real,    intent(out) :: dti(:)
 integer, intent(out) :: irow(:)
 integer :: n,i
 logical :: isgas

 dti  = 0.
 irow = 0
 !$omp parallel do schedule(static) default(none) &
 !$omp shared(nrow,ivar,dt_ohm,dti,irow,iphase,maxphase,maxp) private(n,i,isgas)
 do n=1,nrow
    i = ivar(3,n)
    isgas = .true.
    if (maxphase==maxp) isgas = (iamtype(iphase(i))==igas)
    if (isgas .and. dt_ohm(i) > 0.) then
       dti(i)  = dt_ohm(i)
       irow(i) = n
    endif
 enddo
 !$omp end parallel do

end subroutine set_rows

!---------------------------------------------------------
!+
!  pair geometry: rhat_ab = (x_a - x_b)/|x_a - x_b| and
!  m_b G_a, m_b G_b, with G = grkern cnormk/(h^4 Omega)
!  as in dens and force; zero for pairs with a particle
!  that is not gas
!+
!---------------------------------------------------------
subroutine fill_coefficients(nrow,ivar,ijvar,npart,xyzh)
 use dim,      only:periodic,maxphase,maxp
 use boundary, only:mod_boundary
 use kernel,   only:grkern,cnormk,radkern2
 use part,     only:gradh,iphase,iamtype,igas
 integer, intent(in) :: nrow,ivar(:,:),ijvar(:),npart
 real,    intent(in) :: xyzh(:,:)
 integer :: n,i,j,k,icompact
 real    :: dx,dy,dz,rij2,rij,hi,hj,hi21,hj21,q2i,q2j
 logical :: gas_gas

 !$omp parallel do schedule(dynamic,nchunk) default(none) &
 !$omp shared(nrow,ivar,ijvar,npart,xyzh,gradh,rhat,gma,gmb,pmp,iphase,maxphase,maxp) &
 !$omp private(n,i,j,k,icompact,dx,dy,dz,rij2,rij,hi,hj,hi21,hj21,q2i,q2j,gas_gas)
 do n=1,nrow
    i    = ivar(3,n)
    hi   = xyzh(4,i)
    hi21 = 1./(hi*hi)
    do k=1,ivar(1,n)
       icompact = ivar(2,n) + k
       j = ijvar(icompact)
       rhat(:,icompact) = 0.
       gma(icompact) = 0.
       gmb(icompact) = 0.
       if (j > npart) cycle   ! remote neighbour: MPI not done yet
       gas_gas = .true.
       if (maxphase==maxp) gas_gas = (iamtype(iphase(i))==igas .and. iamtype(iphase(j))==igas)
       if (.not.gas_gas) cycle
       dx = xyzh(1,i) - xyzh(1,j)
       dy = xyzh(2,i) - xyzh(2,j)
       dz = xyzh(3,i) - xyzh(3,j)
       if (periodic) call mod_boundary(dx,dy,dz)
       rij2 = dx*dx + dy*dy + dz*dz
       if (rij2 < tiny(0.)) cycle
       rij  = sqrt(rij2)
       rhat(:,icompact) = (/dx,dy,dz/)/rij
       hj   = xyzh(4,j)
       hj21 = 1./(hj*hj)
       q2i  = rij2*hi21
       q2j  = rij2*hj21
       if (q2i < radkern2) gma(icompact) = pmp(j)*grkern(q2i,sqrt(q2i))*cnormk*hi21*hi21*real(gradh(1,i))
       if (q2j < radkern2) gmb(icompact) = pmp(j)*grkern(q2j,sqrt(q2j))*cnormk*hj21*hj21*real(gradh(1,j))
    enddo
 enddo
 !$omp end parallel do

end subroutine fill_coefficients

!---------------------------------------------------------
!+
!  J = D v for every particle in the solve, the curl of
!  the field v by the difference formula of dens
!+
!---------------------------------------------------------
subroutine get_curl(v,jcur)
 use implicit, only:ivar,ijvar
 real, intent(in)  :: v(:,:)
 real, intent(out) :: jcur(:,:)
 integer :: n,i,j,k,icompact
 real    :: dv(3),ji(3)

 jcur = 0.
 !$omp parallel do schedule(dynamic,nchunk) default(none) &
 !$omp shared(nrow,ivar,ijvar,v,jcur,rhat,gma,rhop,npart_solve) &
 !$omp private(n,i,j,k,icompact,dv,ji)
 do n=1,nrow
    i  = ivar(3,n)
    ji = 0.
    do k=1,ivar(1,n)
       icompact = ivar(2,n) + k
       j = ijvar(icompact)
       if (j > npart_solve) cycle
       dv = gma(icompact)*(v(:,i) - v(:,j))
       ji = ji + cross(dv,rhat(:,icompact))
    enddo
    jcur(:,i) = ji/rhop(i)
 enddo
 !$omp end parallel do

end subroutine get_curl

!---------------------------------------------------------
!+
!  K v = D^T W D v for the particles being updated, from
!  the pair term of force: (K v)_a = -m_a d(v_a/rho_a)/dt
!+
!---------------------------------------------------------
subroutine apply_K(v,kvec)
 use implicit, only:ivar,ijvar
 real, intent(in)  :: v(:,:)
 real, intent(out) :: kvec(:,:)
 integer :: n,i,j,k,icompact
 real    :: ki(3),termi(3),termj(3)

 call get_curl(v,jp)
 kvec = 0.
 !$omp parallel do schedule(dynamic,nchunk) default(none) &
 !$omp shared(nrow,ivar,ijvar,jp,kvec,rhat,gma,gmb,rhop,etap,pmp,irow,npart_solve) &
 !$omp private(n,i,j,k,icompact,ki,termi,termj)
 do n=1,nrow
    i = ivar(3,n)
    if (irow(i) == 0) cycle
    termi = etap(i)*jp(:,i)/rhop(i)**2
    ki = 0.
    do k=1,ivar(1,n)
       icompact = ivar(2,n) + k
       j = ijvar(icompact)
       if (j > npart_solve) cycle
       termj = etap(j)*jp(:,j)/rhop(j)**2
       ki = ki + cross(gma(icompact)*termi + gmb(icompact)*termj,rhat(:,icompact))
    enddo
    kvec(:,i) = -pmp(i)*ki
 enddo
 !$omp end parallel do

end subroutine apply_K

!---------------------------------------------------------
!+
!  diagonal of the matrix, 3 per row:
!   A_aa = m_a/(rho_a dt_a) + theta sum_c W_c |dJ_c/dv_a|^2
!  rows of particles held fixed get A_aa = 1, so x_a = 0
!+
!---------------------------------------------------------
subroutine fill_diagonal(nrow,ivar,ijvar,npart,dti,theta)
 integer, intent(in) :: nrow,ivar(:,:),ijvar(:),npart
 real,    intent(in) :: dti(:),theta
 integer :: n,i,j,k,icompact,icomp
 real    :: si(3),ek(3),dji(3),wj,gj,dsum(3)

 !$omp parallel do schedule(dynamic,nchunk) default(none) &
 !$omp shared(nrow,ivar,ijvar,npart,dti,theta,diag,dmass,irow,rhat,gma,gmb,rhop,etap,pmp) &
 !$omp private(n,i,j,k,icompact,icomp,si,ek,dji,wj,gj,dsum)
 do n=1,nrow
    i = ivar(3,n)
    if (irow(i) == 0) then
       dmass(n) = 0.
       diag(3*n-2:3*n) = 1.
       cycle
    endif
    dmass(n) = pmp(i)/(rhop(i)*dti(i))
    ! v_a enters J_a through sum_b m_b G_a rhat_ab ...
    si   = 0.
    dsum = 0.
    do k=1,ivar(1,n)
       icompact = ivar(2,n) + k
       j = ijvar(icompact)
       if (j > npart) cycle
       si = si + gma(icompact)*rhat(:,icompact)
       ! ... and J_c of each neighbour through -m_a G_c rhat_ca/rho_c
       wj = pmp(j)*etap(j)/rhop(j)
       gj = gmb(icompact)*pmp(i)/pmp(j)/rhop(j)
       dsum = dsum + wj*gj**2*(1. - rhat(:,icompact)**2)
    enddo
    do icomp=1,3
       ek = 0.
       ek(icomp) = 1.
       dji = cross(ek,si)/rhop(i)
       diag(3*(n-1)+icomp) = dmass(n) + theta*(dsum(icomp) &
                             + pmp(i)*etap(i)/rhop(i)*dot_product(dji,dji))
    enddo
 enddo
 !$omp end parallel do

end subroutine fill_diagonal

!---------------------------------------------------------
!+
!  y = A x for pcg_solve, x the change in B of the rows
!+
!---------------------------------------------------------
subroutine apply_matrix(n,x,y)
 integer, intent(in)  :: n
 real,    intent(in)  :: x(n)
 real,    intent(out) :: y(n)
 integer :: k
 real    :: theta

 theta = theta_ohm
 call scatter_rows(x,vp)
 call apply_K(vp,kv)
 call gather_rows(kv,y)
 !$omp parallel do schedule(static) default(none) shared(nrow,x,y,dmass,theta) private(k)
 do k=1,nrow
    if (dmass(k) > 0.) then
       y(3*k-2:3*k) = dmass(k)*x(3*k-2:3*k) + theta*y(3*k-2:3*k)
    else
       y(3*k-2:3*k) = x(3*k-2:3*k)
    endif
 enddo
 !$omp end parallel do

end subroutine apply_matrix

!---------------------------------------------------------
!+
!  vector over rows -> field per particle, zero for the
!  particles held fixed
!+
!---------------------------------------------------------
subroutine scatter_rows(x,v)
 use implicit, only:ivar
 real, intent(in)  :: x(:)
 real, intent(out) :: v(:,:)
 integer :: n,i

 v = 0.
 !$omp parallel do schedule(static) default(none) shared(nrow,ivar,x,v,irow) private(n,i)
 do n=1,nrow
    i = ivar(3,n)
    if (irow(i) > 0) v(:,i) = x(3*n-2:3*n)
 enddo
 !$omp end parallel do

end subroutine scatter_rows

!---------------------------------------------------------
!+
!  field per particle -> vector over rows, zero for the
!  particles held fixed
!+
!---------------------------------------------------------
subroutine gather_rows(v,x)
 use implicit, only:ivar
 real, intent(in)  :: v(:,:)
 real, intent(out) :: x(:)
 integer :: n,i

 !$omp parallel do schedule(static) default(none) shared(nrow,ivar,x,v,irow) private(n,i)
 do n=1,nrow
    i = ivar(3,n)
    if (irow(i) > 0) then
       x(3*n-2:3*n) = v(:,i)
    else
       x(3*n-2:3*n) = 0.
    endif
 enddo
 !$omp end parallel do

end subroutine gather_rows

!---------------------------------------------------------
!+
!  Jacobi preconditioner, z = r/A_aa
!+
!---------------------------------------------------------
subroutine apply_jacobi(n,r,z)
 integer, intent(in)  :: n
 real,    intent(in)  :: r(n)
 real,    intent(out) :: z(n)
 integer :: k

 !$omp parallel do schedule(static) default(none) shared(n,r,z,diag) private(k)
 do k=1,n
    z(k) = r(k)/diag(k)
 enddo
 !$omp end parallel do

end subroutine apply_jacobi

!---------------------------------------------------------
!+
!  stop when the residual has dropped by tol_ohm
!+
!---------------------------------------------------------
logical function ohm_converged(n,r)
 integer, intent(in) :: n
 real,    intent(in) :: r(n)

 ohm_converged = (sqrt(dot_product(r,r)) <= tol_ohm*rnorm0 .or. rnorm0 <= tiny(rnorm0))

end function ohm_converged

!---------------------------------------------------------
!+
!  changes in B/rho and u of the updated particles; the
!  heating puts the magnetic energy lost into the gas,
!   du_a = dt_a eta_a |J_a(Bbar)|^2/rho_a
!          + (theta - 1/2) |B_a^{n+1} - B_a^n|^2/rho_a,
!  Bbar = theta B^{n+1} + (1-theta) B^n
!+
!---------------------------------------------------------
subroutine get_changes(npart,dti,theta,heat,Bold,Bnew,dBevol_ohm,du_ohm)
 integer, intent(in)    :: npart
 real,    intent(in)    :: dti(:),theta,Bold(:,:),Bnew(:,:)
 logical, intent(in)    :: heat
 real,    intent(inout) :: dBevol_ohm(:,:),du_ohm(:)
 integer :: i
 real    :: dB(3)

 if (heat) then
    vp(:,1:npart) = theta*Bnew + (1.-theta)*Bold
    call get_curl(vp,jp)
 endif
 !$omp parallel do schedule(static) default(none) &
 !$omp shared(npart,dti,rhop,etap,theta,heat,Bold,Bnew,dBevol_ohm,du_ohm,irow,jp) &
 !$omp private(i,dB)
 do i=1,npart
    if (irow(i) == 0) cycle
    dB = Bnew(:,i) - Bold(:,i)
    dBevol_ohm(1:3,i) = dB/rhop(i)
    if (heat) du_ohm(i) = (dti(i)*etap(i)*dot_product(jp(:,i),jp(:,i)) &
                         + (theta - 0.5)*dot_product(dB,dB))/rhop(i)
 enddo
 !$omp end parallel do

end subroutine get_changes

!---------------------------------------------------------
!+
!  cross product
!+
!---------------------------------------------------------
pure function cross(a,b)
 real, intent(in) :: a(3),b(3)
 real :: cross(3)

 cross(1) = a(2)*b(3) - a(3)*b(2)
 cross(2) = a(3)*b(1) - a(1)*b(3)
 cross(3) = a(1)*b(2) - a(2)*b(1)

end function cross

!-----------------------------------------------------------------------
!+
!  writes input options to the input file
!+
!-----------------------------------------------------------------------
subroutine write_options_resistivity_implicit(iunit)
 use infile_utils, only:write_inopt
 integer, intent(in) :: iunit

 call write_inopt(implicit_ohm,'implicit_ohm','integrate Ohmic resistivity implicitly',iunit)
 if (implicit_ohm) then
    call write_inopt(tol_ohm,'tol_ohm','tolerance on residual of implicit Ohmic solve',iunit)
    call write_inopt(itsmax_ohm,'itsmax_ohm','max number of iterations for implicit Ohmic solve',iunit)
    call write_inopt(theta_ohm,'theta_ohm','time centring of implicit Ohmic solve (0.5=Crank-Nicolson, 1=backward Euler)',iunit)
 endif

end subroutine write_options_resistivity_implicit

!-----------------------------------------------------------------------
!+
!  reads input options from the input file
!+
!-----------------------------------------------------------------------
subroutine read_options_resistivity_implicit(db,nerr)
 use infile_utils, only:inopts,read_inopt
 use dim,          only:mpi
 use io,           only:nprocs,fatal
 type(inopts), intent(inout) :: db(:)
 integer,      intent(inout) :: nerr

 call read_inopt(implicit_ohm,'implicit_ohm',db,errcount=nerr,default=implicit_ohm)
 if (implicit_ohm) then
    call read_inopt(tol_ohm,'tol_ohm',db,errcount=nerr,min=epsilon(tol_ohm),default=tol_ohm)
    call read_inopt(itsmax_ohm,'itsmax_ohm',db,errcount=nerr,min=1,default=itsmax_ohm)
    call read_inopt(theta_ohm,'theta_ohm',db,errcount=nerr,min=0.5,max=1.,default=theta_ohm)
    if (mpi .and. nprocs > 1) call fatal(label,'implicit_ohm is not yet implemented with MPI: use one MPI task or implicit_ohm = F')
 endif

end subroutine read_options_resistivity_implicit

!--------------------------------------------------------------------------
! Status and remaining work
!
! Done: called from step (step_ohmic_implicit, after the predictor call to
! derivs), integrating each active particle over the time since its last
! update, eta_nimhd(itlastohm,:), which moves with the particles; explicit
! Ohmic dB/dt, heating and timestep switched off in force when implicit_ohm;
! input options; test nimhdohm in test_nonidealmhd (operator against
! explicit, and decay for both theta). In the jetnimhd collapse with Ohm
! only, restarted at 3e-10 g/cm^3 and run to 1e-8 g/cm^3 with theta = 1,
! peak B follows the explicit run to within ~2% (the Laplacian operator
! was 3-10% low), total magnetic energy to 0.1%, with dt ~1e-5 against
! 1e-8 explicit (1.5 min against ~4 hr of wall time).
!
! 1. eta_nimhd(itlastohm,:) is not written to dumps; it is reset to the dump
!    time on restart, which is exact since all particles are synchronised
!    at full dumps.
! 2. MPI: generalise mpi_radiation's setup_remote_neighbours and
!    exchange_remote_values so that B, eta_ohm and J of remote neighbours
!    are available, with the matrix-vector product and dot products of the
!    CG solve taken across tasks. Needed before runs on more than one task.
! 3. Crank-Nicolson (theta_ohm = 0.5) does not damp modes with
!    k^2 eta dt >> 1 (amplification -> -1): with the Laplacian operator it
!    was unstable above ~5e-10 g/cm^3 in the jetnimhd collapse with Ohm
!    only, so theta_ohm = 1 is the default. Not rerun with the curl
!    operator, which has the same problem in principle.
! 4. Unequal masses (APR, two_kernel): force and dens then use the
!    corrected kernel gradient of utils_deriv rather than grad W/Omega;
!    using it here as well keeps K symmetric only if D and D^T use the
!    same gradient, which needs checking.
!--------------------------------------------------------------------------

end module resistivity_implicit
