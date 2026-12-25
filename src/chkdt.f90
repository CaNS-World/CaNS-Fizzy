! -
!
! SPDX-FileCopyrightText: Pedro Costa and the CaNS contributors
! SPDX-License-Identifier: MIT
!
! -
module mod_chkdt
  use mpi
  use mod_common_mpi, only:ierr
  use mod_impdiff   , only:visc_coeffs,visc
  use mod_mom       , only:mu_lim_cell,mu_lim_edge
  use mod_param     , only:nscal,is_impdiff,is_impdiff_1d,is_ifc_acdi,is_ifc_split,is_visc_limiter,ng,visc0,alpha0
  use mod_types
  implicit none
  private
  public chkdt
  contains
  subroutine chkdt(n,nh,nh_psi,nh_g,dl,dzci,dzfi,is_solve_ns,is_track_interface,mu12,rho12,sigma,gacc,u,v,w,psi, &
                   dtmax,gam,seps,ka12,cp12)
    !
    ! computes maximum allowed time step
    ! see Kang et al. Journal of Scientific Computing 15, 323-360
    !
    implicit none
    integer , intent(in ), dimension(3) :: n
    integer , intent(in )               :: nh,nh_psi,nh_g
    real(rp), intent(in ), dimension(3) :: dl
    real(rp), intent(in ), dimension(1-nh_g:) :: dzci,dzfi
    logical , intent(in ) :: is_solve_ns,is_track_interface
    real(rp), intent(in ) :: mu12(2),rho12(2),sigma,gacc(3),gam,seps
    real(rp), intent(in ), dimension(1-nh:,1-nh:,1-nh:) :: u,v,w
    real(rp), intent(in ), dimension(1-nh_psi:,1-nh_psi:,1-nh_psi:) :: psi
    real(rp), intent(out) :: dtmax
    real(rp), intent(in ) :: ka12(:,:),cp12(:,:) ! (2,nscal)
    real(rp) :: dxi,dyi,dzi
    real(rp) :: ux,uy,uz,vx,vy,vz,wx,wy,wz
    real(rp) :: dtix,dtiy,dtiz,dtiv,dtig,dtik,dtipsi,dti,dl2i
    integer :: i,j,k,is
    real(rp), save :: dlmin,dzmin
    logical , save :: is_first = .true.
    !
    dxi = 1./dl(1)
    dyi = 1./dl(2)
    dzi = 1./dl(3)
    if(is_first) then ! calculate dlmin only once
      is_first = .false.
      dzmin = minval(1./dzfi)
      call MPI_ALLREDUCE(MPI_IN_PLACE,dzmin,1,MPI_REAL_RP,MPI_MIN,MPI_COMM_WORLD,ierr)
      dlmin = min(minval(dl(1:2)),dzmin)
    end if
    !
    ! largest eigenvalue of the discrete Laplacian, times the inverse of the stability interval of the
    ! AB2 scheme along the negative real axis (one): the diffusion terms limit the time step to
    ! 1/(diffusivity*dl2i); without the direction integrated implicitly, if any
    !
    dl2i = 4.*(dxi**2+dyi**2+dzmin**(-2))
    if(is_impdiff_1d) dl2i = 4.*(dxi**2+dyi**2)
    !
    dti = 0.
    !$acc        data copy(      dti) async(1)
    !$omp target data map(tofrom:dti)
    !$acc parallel     loop collapse(3) default(present) private(ux,uy,uz,vx,vy,vz,wx,wy,wz,dtix,dtiy,dtiz) reduction(max:dti) async(1)
    !$omp target teams loop collapse(3)                  private(ux,uy,uz,vx,vy,vz,wx,wy,wz,dtix,dtiy,dtiz) reduction(max:dti)
    do k=1,n(3)
      do j=1,n(2)
        do i=1,n(1)
          ux = abs(u(i,j,k))
          vx = 0.25*abs( v(i,j,k)+v(i,j-1,k)+v(i+1,j,k)+v(i+1,j-1,k) )
          wx = 0.25*abs( w(i,j,k)+w(i,j,k-1)+w(i+1,j,k)+w(i+1,j,k-1) )
          dtix = ux*dxi+vx*dyi+wx*dzfi(k)
          uy = 0.25*abs( u(i,j,k)+u(i,j+1,k)+u(i-1,j+1,k)+u(i-1,j,k) )
          vy = abs(v(i,j,k))
          wy = 0.25*abs( w(i,j,k)+w(i,j+1,k)+w(i,j+1,k-1)+w(i,j,k-1) )
          dtiy = uy*dxi+vy*dyi+wy*dzfi(k)
          uz = 0.25*abs( u(i,j,k)+u(i-1,j,k)+u(i-1,j,k+1)+u(i,j,k+1) )
          vz = 0.25*abs( v(i,j,k)+v(i,j-1,k)+v(i,j-1,k+1)+v(i,j,k+1) )
          wz = abs(w(i,j,k))
          dtiz = uz*dxi+vz*dyi+wz*dzci(k)
          dti = max(dti,dtix,dtiy,dtiz)
        end do
      end do
    end do
    !$omp end target data
    !$acc end        data
    !$acc wait(1)
    call MPI_ALLREDUCE(MPI_IN_PLACE,dti,1,MPI_REAL_RP,MPI_MAX,MPI_COMM_WORLD,ierr)
    !
    ! each term limits the time step only if its rate is positive
    !
    dtmax = huge(1._rp)
    if(is_ifc_acdi) then
      !
      ! advection and regularization of the phase field; the latter is limited as the diffusion terms above
      !
      dtipsi = dti + 4.*gam*seps*(dxi**2+dyi**2+dzmin**(-2))
    else if(is_ifc_split) then
      dtipsi = dti
    else
      !
      ! AB2 is unstable for the transport of a sharp profile above a CFL number of about 1/4
      !
      dtipsi = 4.*dti
    end if
    if(is_solve_ns) then
      dtiv = maxval(mu12(:)/rho12(:))*dl2i
      if(is_impdiff.and..not.is_impdiff_1d) then
        dtiv = 0.
#if defined(_CONSTANT_COEFFS_POISSON)
        call cmpt_visc_excess(n,nh_psi,nh_g,dl,dzfi,rho12,mu12,psi,dtiv)
#endif
      end if
      dtik = sqrt(sigma/(minval(rho12(:)))/dlmin**3)
      dtig = sqrt(maxval(abs(gacc))/dlmin)
      dti = 0.5*(dti+dtiv+sqrt((dti+dtiv)**2+4.*(dtig**2+dtik**2)))
    end if
    if(dti > 0.) dtmax = dti**(-1)
    if((is_track_interface .or. .not.is_solve_ns) .and. dtipsi > 0.) dtmax = min(dtmax,dtipsi**(-1))
    if(nscal > 0) then
      dti = 0.
      do is=1,nscal
        dti = max(dti,maxval(ka12(:,is)/(rho12(:)*cp12(:,is)))*dl2i)
      end do
      if(is_impdiff.and..not.is_impdiff_1d) then
        dti = 0.
#if defined(_CONSTANT_COEFFS_POISSON)
        do is=1,nscal
          call cmpt_cond_excess(n,nh_psi,nh_g,dl,dzfi,rho12(:)*cp12(:,is),ka12(:,is),alpha0(is),psi,dtiv)
          dti = max(dti,dtiv)
        end do
#endif
      end if
      if(dti > 0.) dtmax = min(dtmax,dti**(-1))
    end if
  end subroutine chkdt
  !
  subroutine cmpt_visc_excess(n,nh_psi,nh_g,dl,dzfi,rho12,mu12,psi,dti)
    !
    ! time-step limit (its inverse) of the viscous terms that are left explicit by the constant-coefficient
    ! implicit diffusion, div(2*mu*S)/rho - visc0*lap(u)
    !
    ! `visc0` is not smaller than the kinematic viscosity of both phases, but next to the interface it may be
    ! smaller than the viscosity interpolated to a cell edge (or that of a cell) divided by the density at the
    ! face; the inverse of the limit is the largest sum of what exceeds `visc0` in the two cells and at the four
    ! edges around a face (as a net value for two opposite edges, which bounds the largest eigenvalue of the
    ! terms for a flat interface, sharp or diffuse), with the viscosities of `mom_xyz_ad`
    !
    implicit none
    integer , intent(in ), dimension(3) :: n
    integer , intent(in )               :: nh_psi,nh_g
    real(rp), intent(in ), dimension(3) :: dl
    real(rp), intent(in ), dimension(1-nh_g:) :: dzfi
    real(rp), intent(in ), dimension(2) :: rho12,mu12
    real(rp), intent(in ), dimension(1-nh_psi:,1-nh_psi:,1-nh_psi:) :: psi
    real(rp), intent(out) :: dti
    real(rp), dimension(3) :: dl2i
    real(rp) :: rho,drho,mu,dmu,nu1,nu2,dx2i,dy2i,dz2i
    real(rp) :: ca,cb,cc,cd,mua,mub,mue,rhoi,rate,excess
    logical  :: is_lim
    integer  :: itp,i,j,k,iq,it,is,ib,jb,kb,di,dj,dk
    !
    rho = rho12(2); drho = rho12(1)-rho12(2)
    call visc_coeffs(mu12,mu,dmu,itp)
    nu1 = mu12(1)/rho12(1)
    nu2 = mu12(2)/rho12(2)
    is_lim = is_visc_limiter
    !
    ! a direction with a single grid cell is left out
    !
    dx2i = merge(dl(1)**(-2),0._rp,ng(1) > 1)
    dy2i = merge(dl(2)**(-2),0._rp,ng(2) > 1)
    dz2i = merge(1._rp      ,0._rp,ng(3) > 1)
    dti = 0.
    !$acc        data copy(      dti) async(1)
    !$omp target data map(tofrom:dti)
    !$acc parallel                       loop collapse(3) default(present) &
    !$acc private(dl2i,ca,cb,cc,cd,mua,mub,mue,rhoi,rate,excess,iq,it,is,ib,jb,kb,di,dj,dk) reduction(max:dti) async(1)
    !$omp target teams distribute parallel do collapse(3) &
    !$omp private(dl2i,ca,cb,cc,cd,mua,mub,mue,rhoi,rate,excess,iq,it,is,ib,jb,kb,di,dj,dk) reduction(max:dti)
    do k=1,n(3)
      do j=1,n(2)
        do i=1,n(1)
          dl2i(1) = dx2i
          dl2i(2) = dy2i
          dl2i(3) = dz2i*dzfi(k)**2
          !$acc loop seq
          do iq=1,3
            if(dl2i(iq) <= 0._rp) cycle
            !
            ! face between the cells a and b, along direction iq
            !
            ib = i+merge(1,0,iq == 1)
            jb = j+merge(1,0,iq == 2)
            kb = k+merge(1,0,iq == 3)
            ca = psi(i ,j ,k )
            cb = psi(ib,jb,kb)
            rhoi = 1._rp/(rho+drho*0.5_rp*(ca+cb))
            mua = visc(itp,mu,dmu,ca)
            mub = visc(itp,mu,dmu,cb)
            if(is_lim) then
              mua = mu_lim_cell(mua,ca,rho,drho,nu1,nu2)
              mub = mu_lim_cell(mub,cb,rho,drho,nu1,nu2)
            end if
            rate = (max(mua*rhoi-visc0,0._rp)+max(mub*rhoi-visc0,0._rp))*dl2i(iq)
            !
            ! edges between them and their neighbours c and d, along the two other directions
            !
            !$acc loop seq
            do it=1,3
              if(it == iq) cycle
              excess = 0._rp
              !$acc loop seq
              do is=-1,1,2
                di = merge(is,0,it == 1)
                dj = merge(is,0,it == 2)
                dk = merge(is,0,it == 3)
                cc = psi(i +di,j +dj,k +dk)
                cd = psi(ib+di,jb+dj,kb+dk)
                mue = visc(itp,mu,dmu,0.25_rp*(ca+cb+cc+cd))
                if(is_lim) mue = mu_lim_edge(mue,ca,cb,cc,cd,0.5_rp,rho,drho,nu1,nu2)
                excess = excess + mue*rhoi-visc0
              end do
              rate = rate + max(excess,0._rp)*dl2i(it)
            end do
            dti = max(dti,rate)
          end do
        end do
      end do
    end do
    !$omp end target data
    !$acc end        data
    !$acc wait(1)
    call MPI_ALLREDUCE(MPI_IN_PLACE,dti,1,MPI_REAL_RP,MPI_MAX,MPI_COMM_WORLD,ierr)
  end subroutine cmpt_visc_excess
  !
  subroutine cmpt_cond_excess(n,nh_psi,nh_g,dl,dzfi,rhocp12,ka12,alpha0,psi,dti)
    !
    ! same as `cmpt_visc_excess`, for the diffusion terms of a scalar, div(ka*grad(s))/(rho*cp) - alpha0*lap(s): the
    ! conductivity interpolated to a cell face, divided by the heat capacity of the cell, may exceed `alpha0`
    !
    implicit none
    integer , intent(in ), dimension(3) :: n
    integer , intent(in )               :: nh_psi,nh_g
    real(rp), intent(in ), dimension(3) :: dl
    real(rp), intent(in ), dimension(1-nh_g:) :: dzfi
    real(rp), intent(in ), dimension(2) :: rhocp12,ka12
    real(rp), intent(in )               :: alpha0
    real(rp), intent(in ), dimension(1-nh_psi:,1-nh_psi:,1-nh_psi:) :: psi
    real(rp), intent(out) :: dti
    real(rp) :: rhocp,drhocp,ka,dka,dx2i,dy2i,dz2i,cc,rhocpi,ex,ey,ez
    integer  :: itp,i,j,k
    !
    rhocp = rhocp12(2); drhocp = rhocp12(1)-rhocp12(2)
    call visc_coeffs(ka12,ka,dka,itp)
    dx2i = merge(dl(1)**(-2),0._rp,ng(1) > 1)
    dy2i = merge(dl(2)**(-2),0._rp,ng(2) > 1)
    dz2i = merge(1._rp      ,0._rp,ng(3) > 1)
    dti = 0.
    !$acc        data copy(      dti) async(1)
    !$omp target data map(tofrom:dti)
    !$acc parallel                       loop collapse(3) default(present) private(cc,rhocpi,ex,ey,ez) reduction(max:dti) async(1)
    !$omp target teams distribute parallel do collapse(3)                  private(cc,rhocpi,ex,ey,ez) reduction(max:dti)
    do k=1,n(3)
      do j=1,n(2)
        do i=1,n(1)
          cc = psi(i,j,k)
          rhocpi = 1._rp/(rhocp+drhocp*cc)
          ex = (visc(itp,ka,dka,0.5_rp*(cc+psi(i-1,j,k)))+visc(itp,ka,dka,0.5_rp*(cc+psi(i+1,j,k))))*rhocpi-2._rp*alpha0
          ey = (visc(itp,ka,dka,0.5_rp*(cc+psi(i,j-1,k)))+visc(itp,ka,dka,0.5_rp*(cc+psi(i,j+1,k))))*rhocpi-2._rp*alpha0
          ez = (visc(itp,ka,dka,0.5_rp*(cc+psi(i,j,k-1)))+visc(itp,ka,dka,0.5_rp*(cc+psi(i,j,k+1))))*rhocpi-2._rp*alpha0
          dti = max(dti,max(ex,0._rp)*dx2i+max(ey,0._rp)*dy2i+max(ez,0._rp)*dz2i*dzfi(k)**2)
        end do
      end do
    end do
    !$omp end target data
    !$acc end        data
    !$acc wait(1)
    call MPI_ALLREDUCE(MPI_IN_PLACE,dti,1,MPI_REAL_RP,MPI_MAX,MPI_COMM_WORLD,ierr)
  end subroutine cmpt_cond_excess
end module mod_chkdt
