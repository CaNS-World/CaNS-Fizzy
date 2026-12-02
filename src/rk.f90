! -
!
! SPDX-FileCopyrightText: Pedro Costa and the CaNS contributors
! SPDX-License-Identifier: MIT
!
! -
#define _FAST_MOM_KERNELS
module mod_rk
  use mod_acdi     , only: acdi_transport_pf
  use mod_impdiff  , only: impdiff_z_mom_rhs,impdiff_z_scal_rhs,impdiff_cc_mom_rhs,impdiff_cc_scal_rhs,impdiff_wall_force, &
                           impdiff_updt_forcing,impdiff_wall_heat
#if !defined(_CONSTANT_COEFFS_POISSON)
  use mod_impdiff  , only: impdiff_vc_mom_rhs,impdiff_vc_scal_rhs
#endif
  use mod_mom      , only: mom_xyz_ad,mom_xyz_a_cons,mom_xyz_oth,mom_xyz_marangoni,cmpt_wallshear,cmpt_bodyforce,cmpt_momentum, &
                           marker_fields
  use mod_param    , only: is_impdiff,is_impdiff_1d,is_ifc_acdi,is_ifc_split,is_vof_sweep_transport,visc0, &
                           dsigma_ds,s_ref
  use mod_scal     , only: scal_ad,scal_a_cons,cmpt_scalflux,cmpt_scal_mean
  use mod_thinc    , only: thinc_transport_psi
  use mod_two_fluid, only: clip_field
  use mod_types
  implicit none
  private
  public rk,rk_scal,rk_2fl
  contains
  subroutine rk(rkpar,n,nh_v,nh_p,nh_s,nh_psi,nh_ifc,nh_g,is_bound,is_forced,l,dli,dzci,dzfi,wzc, &
                grid_vol_ratio_c,grid_vol_ratio_f,dt,dt_r, &
                bforce,gacc,sigma,rho_av,rho12,mu12,beta12,rho0,psi,kappa,p,po,s, &
#if defined(_BALANCED_CAPILLARY_PRESSURE_SPLIT)
                surfx_n,surfy_n,surfz_n,surfx_o,surfy_o,surfz_o, &
#endif
                psio,psiflx_x,psiflx_y,psiflx_z,is_first,wall_force_old,dudtrko,dvdtrko,dwdtrko,u,v,w,force_balance, &
                wall_force_imp,uadv,vadv,wadv,fsx,fsy,fsz,mfields,normx,normy,normz)
    !
    ! AB2 scheme for time integration of the momentum equations
    !
    ! `is_first` is true in the first time step of a run without the terms of the previous step
    ! (`d?dtrko` and `wall_force_old`), which are then set to those of the present one
    !
    ! `wall_force_imp` returns the wall shear force of the terms integrated implicitly, at the old time level,
    ! which the main program balances together with the implicit solve (zero without forcing or implicit diffusion)
    !
    ! with the geometric volume-of-fluid method, the advection terms are integrated in one step, consistently
    ! with the transport of the volume fraction: they use its phase fluxes and its advecting velocity `uadv`,
    ! `vadv`, `wadv` (extrapolated to the middle of the time step), which is also the transported velocity;
    ! with `is_vof_sweep_transport`, the velocity has been transported along with the sweeps of the volume
    ! fraction instead, and `uadv`, `vadv`, `wadv` is the transported velocity
    !
    ! with several markers, `fsx`, `fsy`, `fsz` is the surface tension force summed over them (see `mom_xyz_oth`),
    ! and `mfields` points to the phase indicator, curvature and normals of each (see `mom_xyz_marangoni`)
    !
    ! `normx`, `normy`, `normz` are the interface normals (absent with `plic`, unless `marangoni_normals = 'hf'`)
    !
    implicit none
    real(rp), intent(in   ), dimension(2) :: rkpar
    integer , intent(in   ), dimension(3) :: n
    integer , intent(in   ) :: nh_v,nh_p,nh_s,nh_psi,nh_ifc,nh_g
    logical , intent(in   ), dimension(0:1,3) :: is_bound
    logical , intent(in   ), dimension(3) :: is_forced
    real(rp), intent(in   ), dimension(3) :: l,dli
    real(rp), intent(in   ) :: dt,dt_r
    real(rp), intent(in   ), dimension(1-nh_g:) :: dzci,dzfi,wzc,grid_vol_ratio_c,grid_vol_ratio_f
    real(rp), intent(in   ), dimension(3)  :: bforce,gacc
    real(rp), intent(in   )                :: sigma,rho_av(3)
    real(rp), intent(in   ), dimension(2)  :: rho12,mu12,beta12
    real(rp), intent(in   )                :: rho0
    real(rp), intent(in   ), dimension(1-nh_psi:,1-nh_psi:,1-nh_psi:)           :: psi
    real(rp), intent(in   ), dimension(1-nh_ifc:,1-nh_ifc:,1-nh_ifc:)           :: kappa
    real(rp), intent(in   ), dimension(1-nh_p:,1-nh_p:,1-nh_p:)           :: p
    real(rp), intent(in   ), dimension(1-nh_p:,1-nh_p:,1-nh_p:), optional :: po
    real(rp), intent(in   ), dimension(1-nh_s:,1-nh_s:,1-nh_s:), optional :: s
#if defined(_BALANCED_CAPILLARY_PRESSURE_SPLIT)
    real(rp), intent(inout), dimension(:,:,:) :: surfx_n,surfy_n,surfz_n, &
                                                 surfx_o,surfy_o,surfz_o
#endif
    real(rp), intent(in   ), dimension(1-nh_psi:,1-nh_psi:,1-nh_psi:) :: psio
    real(rp), intent(in   ), dimension(1-nh_ifc:,1-nh_ifc:,1-nh_ifc:) :: psiflx_x,psiflx_y,psiflx_z
    logical , intent(in   )                                 :: is_first
    real(rp), intent(inout), dimension(3)                   :: wall_force_old
    real(rp), intent(inout), dimension(:,:,:)               :: dudtrko,dvdtrko,dwdtrko
    real(rp), intent(inout), dimension(1-nh_v:,1-nh_v:,1-nh_v:)           :: u,v,w
    real(rp), intent(out  ), dimension(3,7)                 :: force_balance
    real(rp), intent(out  ), dimension(3)                   :: wall_force_imp
    real(rp), intent(in   ), dimension(1-nh_v:,1-nh_v:,1-nh_v:), optional :: uadv,vadv,wadv
    real(rp), intent(in   ), dimension(:,:,:), optional :: fsx,fsy,fsz
    type(marker_fields), intent(in   ), dimension(:), optional :: mfields
    real(rp), intent(in   ), dimension(1-nh_ifc:,1-nh_ifc:,1-nh_ifc:), optional :: normx,normy,normz
    real(rp), allocatable, dimension(:,:,:), save :: dudtrk,dvdtrk,dwdtrk
    real(rp) :: rho,drho,rhox_n,rhox_p,rhoy_n,rhoy_p,rhoz_n,rhoz_p
    real(rp), save, dimension(3) :: bforce_eff
    real(rp) :: factor1,factor2,factor12
    real(rp), dimension(3) :: taux,tauy,tauz,wall_force,wall_force_imp_ab,dwall_force_old,momentum,momentum_o
    logical , dimension(3) :: is_anew
    integer :: i,j,k,m
    !
    factor1  = rkpar(1)*dt
    factor2  = rkpar(2)*dt
    factor12 = factor1+factor2
    !
    ! initialization
    !
    if(.not.allocated(dudtrk)) then ! leverage save attribute to allocate these arrays on the device only once
      allocate(dudtrk(n(1),n(2),n(3)),dvdtrk(n(1),n(2),n(3)),dwdtrk(n(1),n(2),n(3)))
      !$acc        enter data create(   dudtrk,dvdtrk,dwdtrk) async(1)
      !$omp target enter data map(alloc:dudtrk,dvdtrk,dwdtrk)
    end if
    !
    ! zero-net-acceleration forcing
    !
    force_balance(:,:) = 0._rp
    bforce_eff(:) = bforce(:)
    if(any(is_forced(:))) then
      call cmpt_wallshear(n,nh_v,nh_psi,nh_g,is_forced,is_bound,l,dli,dzci,dzfi,mu12,psi,u,v,w,taux,tauy,tauz)
      wall_force(1) = sum(taux(:)/l(:))
      wall_force(2) = sum(tauy(:)/l(:))
      wall_force(3) = sum(tauz(:)/l(:))
      is_anew(:) = is_first .or. wall_force_old(:) <= -huge(1._rp) ! (dummy values: none saved, a first step for the forcing)
      where(is_anew(:)) wall_force_old(:) = wall_force(:)
      force_balance(:,1) = rkpar(1)*wall_force(:)+rkpar(2)*wall_force_old(:)
      call cmpt_bodyforce(n,nh_v,nh_s,nh_psi,nh_ifc,nh_g,is_forced,dli,dzci,wzc,grid_vol_ratio_c,grid_vol_ratio_f,dt_r, &
                          rho12,beta12,gacc,sigma,rho0,rho_av,psi,psio,kappa,s,u,v,w, &
#if defined(_BALANCED_CAPILLARY_PRESSURE_SPLIT)
                          surfx_n,surfy_n,surfz_n,surfx_o,surfy_o,surfz_o, &
#endif
                          force_balance(:,2),force_balance(:,3),force_balance(:,4),force_balance(:,6),fsx,fsy,fsz)
      where(is_forced(:))
        bforce_eff(:) = force_balance(:,1)-force_balance(:,2)-force_balance(:,3)-force_balance(:,4)
      end where
      wall_force_old(:) = wall_force(:)
    end if
    force_balance(:,5) = bforce_eff(:)
    !
    ! advection, diffusion and regularization terms
    !
    wall_force_imp(:) = 0._rp
    call mom_xyz_ad(n,nh_v,nh_psi,nh_ifc,nh_g,dli,dzci,dzfi,wzc,rho12,mu12,psiflx_x,psiflx_y,psiflx_z,u,v,w,psi, &
                    dudtrk,dvdtrk,dwdtrk)
    if(is_impdiff) then
      !
      ! the diffusion along z that is integrated implicitly leaves the explicit terms (see `mod_impdiff`)
      !
      if(is_impdiff_1d) then
        call impdiff_z_mom_rhs(n,nh_v,nh_psi,nh_g,dzci,dzfi,mu12,psi,u,v,w,dudtrk,dvdtrk,dwdtrk)
      else
#if defined(_CONSTANT_COEFFS_POISSON)
        call impdiff_cc_mom_rhs(n,nh_v,nh_psi,nh_g,dli,dzci,dzfi,wzc,visc0,rho12,psi,psio,u,v,w,dudtrk,dvdtrk,dwdtrk, &
                                dudtrko,dvdtrko,dwdtrko)
#else
        call impdiff_vc_mom_rhs(n,nh_v,nh_psi,nh_g,dli,dzci,dzfi,mu12,psi,u,v,w,dudtrk,dvdtrk,dwdtrk)
#endif
      end if
      if(any(is_forced(:))) then
        !
        ! the forcing leaves out the wall shear of the terms integrated implicitly, which is balanced
        ! together with the implicit solve (see the main program)
        !
        call impdiff_wall_force(n,nh_psi,nh_g,is_forced,grid_vol_ratio_c,grid_vol_ratio_f,wzc,rho12,psi,psio, &
                                wall_force_imp,dwall_force_old)
        wall_force_old(:)    = wall_force_old(:) - wall_force_imp(:)
        wall_force_imp_ab(:) = merge(rkpar(1)+rkpar(2),rkpar(1),is_anew(:))*wall_force_imp(:)
        where(.not.is_anew(:)) wall_force_imp_ab(:) = wall_force_imp_ab(:) - rkpar(2)*dwall_force_old(:)
        force_balance(:,1)   = force_balance(:,1) - wall_force_imp_ab(:)
        bforce_eff(:)        = bforce_eff(:)      - wall_force_imp_ab(:)
        force_balance(:,5) = bforce_eff(:)
      end if
    end if
    !
    if(is_first) then
      !$acc parallel     loop collapse(3) default(present) async(1)
      !$omp target teams loop collapse(3)
      do k=1,n(3)
        do j=1,n(2)
          do i=1,n(1)
            dudtrko(i,j,k) = dudtrk(i,j,k)
            dvdtrko(i,j,k) = dvdtrk(i,j,k)
            dwdtrko(i,j,k) = dwdtrk(i,j,k)
          end do
        end do
      end do
    end if
    !
    if(.not.is_ifc_split) then
      rho = rho12(2); drho = rho12(1)-rho12(2)
      !$acc parallel     loop collapse(3) default(present) private(rhox_n,rhoy_n,rhoz_n,rhox_p,rhoy_p,rhoz_p) async(1)
      !$omp target teams loop collapse(3)                  private(rhox_n,rhoy_n,rhoz_n,rhox_p,rhoy_p,rhoz_p)
      do k=1,n(3)
        do j=1,n(2)
          do i=1,n(1)
            rhox_n = rho + drho*0.5*(psio(i,j,k)+psio(i+1,j,k))
            rhoy_n = rho + drho*0.5*(psio(i,j,k)+psio(i,j+1,k))
            rhoz_n = rho + drho*(wzc(k)*psio(i,j,k)+(1.-wzc(k))*psio(i,j,k+1)) ! volume average
            rhox_p = rho + drho*0.5*(psi( i,j,k)+psi( i+1,j,k))
            rhoy_p = rho + drho*0.5*(psi( i,j,k)+psi( i,j+1,k))
            rhoz_p = rho + drho*(wzc(k)*psi( i,j,k)+(1.-wzc(k))*psi( i,j,k+1))
            u(i,j,k) = (u(i,j,k)*rhox_n + factor1*dudtrk(i,j,k) + factor2*dudtrko(i,j,k))/rhox_p
            v(i,j,k) = (v(i,j,k)*rhoy_n + factor1*dvdtrk(i,j,k) + factor2*dvdtrko(i,j,k))/rhoy_p
            w(i,j,k) = (w(i,j,k)*rhoz_n + factor1*dwdtrk(i,j,k) + factor2*dwdtrko(i,j,k))/rhoz_p
            dudtrko(i,j,k) = dudtrk(i,j,k)
            dvdtrko(i,j,k) = dvdtrk(i,j,k)
            dwdtrko(i,j,k) = dwdtrk(i,j,k)
          end do
        end do
      end do
    else
      if(.not.is_vof_sweep_transport) then
        !
        ! the same update, together with the advection terms, in a single kernel
        !
        call mom_xyz_a_cons(n,nh_v,nh_psi,nh_ifc,nh_g,dli,dzci,dzfi,wzc,rho12,psi,psio,psiflx_x,psiflx_y,psiflx_z, &
                            uadv,vadv,wadv,factor1,factor2,factor12,dudtrk,dvdtrk,dwdtrk,dudtrko,dvdtrko,dwdtrko,u,v,w)
      else
        !
        ! the other terms are added to the velocity transported along with the volume fraction
        !
        rho = rho12(2); drho = rho12(1)-rho12(2)
        !$acc parallel     loop collapse(3) default(present) private(rhox_p,rhoy_p,rhoz_p) async(1)
        !$omp target teams loop collapse(3)                  private(rhox_p,rhoy_p,rhoz_p)
        do k=1,n(3)
          do j=1,n(2)
            do i=1,n(1)
              rhox_p = rho + drho*0.5*(psi(i,j,k)+psi(i+1,j,k))
              rhoy_p = rho + drho*0.5*(psi(i,j,k)+psi(i,j+1,k))
              rhoz_p = rho + drho*(wzc(k)*psi(i,j,k)+(1.-wzc(k))*psi(i,j,k+1))
              u(i,j,k) = uadv(i,j,k) + (factor1*dudtrk(i,j,k) + factor2*dudtrko(i,j,k))/rhox_p
              v(i,j,k) = vadv(i,j,k) + (factor1*dvdtrk(i,j,k) + factor2*dvdtrko(i,j,k))/rhoy_p
              w(i,j,k) = wadv(i,j,k) + (factor1*dwdtrk(i,j,k) + factor2*dwdtrko(i,j,k))/rhoz_p
              dudtrko(i,j,k) = dudtrk(i,j,k)
              dvdtrko(i,j,k) = dvdtrk(i,j,k)
              dwdtrko(i,j,k) = dwdtrk(i,j,k)
            end do
          end do
        end do
      end if
    end if
    !
    ! pressure, surface tension, and buoyancy terms
    !
    call mom_xyz_oth(n,nh_v,nh_p,nh_s,nh_psi,nh_ifc,nh_g,dli,dzci,dzfi,wzc,dt_r,rho12,beta12,bforce_eff,gacc,sigma,rho0,rho_av, &
                     p,psi,kappa,s,po, &
#if defined(_BALANCED_CAPILLARY_PRESSURE_SPLIT)
                     surfx_n,surfy_n,surfz_n,surfx_o,surfy_o,surfz_o, &
#endif
                     factor12,u,v,w,fsx,fsy,fsz)
    !
    ! surface tension that varies with the first scalar: the force of the interface, or that of each marker
    ! (with the fluid properties of the total phase indicator)
    !
    if(dsigma_ds /= 0._rp .and. any(is_forced(:))) then
      call cmpt_momentum(n,nh_v,nh_psi,nh_g,is_forced,grid_vol_ratio_c,grid_vol_ratio_f,wzc,rho12,psi,u,v,w,momentum_o)
    end if
    if(dsigma_ds /= 0._rp .and. .not.present(mfields)) then
      call mom_xyz_marangoni(n,nh_v,nh_s,nh_psi,nh_ifc,nh_g,dli,dzci,wzc,rho12,mu12,dsigma_ds,s_ref, &
                             psi,psi,kappa,s,factor12,u,v,w,normx,normy,normz)
    else if(dsigma_ds /= 0._rp) then
      do m=1,size(mfields)
        if(associated(mfields(m)%normx)) then ! (not all compilers take a disassociated pointer as absent)
          call mom_xyz_marangoni(n,nh_v,nh_s,nh_psi,nh_ifc,nh_g,dli,dzci,wzc,rho12,mu12,dsigma_ds,s_ref, &
                                 psi,mfields(m)%psi,mfields(m)%kappa,s,factor12,u,v,w, &
                                 mfields(m)%normx,mfields(m)%normy,mfields(m)%normz)
        else
          call mom_xyz_marangoni(n,nh_v,nh_s,nh_psi,nh_ifc,nh_g,dli,dzci,wzc,rho12,mu12,dsigma_ds,s_ref, &
                                 psi,mfields(m)%psi,mfields(m)%kappa,s,factor12,u,v,w)
        end if
      end do
    end if
    if(dsigma_ds /= 0._rp .and. any(is_forced(:))) then
      !
      ! zero-net-acceleration forcing: the mean of this force is the momentum that it has just added, over
      ! the time step; it is balanced with the uniform force that takes that momentum back
      !
      call cmpt_momentum(n,nh_v,nh_psi,nh_g,is_forced,grid_vol_ratio_c,grid_vol_ratio_f,wzc,rho12,psi,u,v,w,momentum)
      momentum(:) = momentum_o(:)-momentum(:)
      call impdiff_updt_forcing(n,nh_v,nh_psi,nh_g,wzc,rho12,psi,momentum,u,v,w)
      force_balance(:,7) = -momentum(:)/factor12
      force_balance(:,5) = force_balance(:,5) + momentum(:)/factor12
    end if
  end subroutine rk
  !
  subroutine rk_scal(rkpar,n,nh_v,nh_s,nh_psi,nh_ifc,nh_g,is_bound,is_sforced,l,dli,dzci,dzfi,grid_vol_ratio_f,dt,ssource, &
                     rho12,ka12,cp12,alpha0,psi,u,v,w,psio,psiflx_x,psiflx_y,psiflx_z,is_first,wall_heat_old,dsdtrko,s, &
                     sforce_balance,wall_heat_imp,so,sadv,uadv,vadv,wadv)
    !
    ! AB2 scheme for time integration of the scalar field
    !
    ! with the geometric volume-of-fluid method, the advection term is integrated in one step, consistently
    ! with the transport of the volume fraction (see `rk`), with the transported scalar `sadv` extrapolated
    ! to the middle of the time step from the present scalar and that of the previous time step, `so`;
    ! with `is_vof_sweep_transport`, the scalar has been transported along with the sweeps of the volume
    ! fraction instead, and `sadv` is the transported scalar
    !
    ! with `is_sforced`, the zero-net-heating forcing replaces `ssource` (as `rk` does for the momentum): the source
    ! balances the heat lost through the boundaries; `sforce_balance` returns the source, and the total of rho*cp*s
    ! at the start of the step, from which the main program measures its rate of change; `wall_heat_imp` returns
    ! the heat lost by the terms integrated implicitly, which the main program balances with the implicit solve
    !
    implicit none
    real(rp), intent(in   ), dimension(2) :: rkpar
    integer , intent(in   ), dimension(3) :: n
    integer , intent(in   ) :: nh_v,nh_s,nh_psi,nh_ifc,nh_g
    logical , intent(in   ), dimension(0:1,3) :: is_bound
    logical , intent(in   ) :: is_sforced
    real(rp), intent(in   ), dimension(3) :: l,dli
    real(rp), intent(in   ), dimension(1-nh_g:) :: dzci,dzfi,grid_vol_ratio_f
    real(rp), intent(in   )                :: dt
    real(rp), intent(in   )                :: ssource
    real(rp), intent(in   ), dimension(2)  :: rho12,ka12,cp12
    real(rp), intent(in   )                :: alpha0 ! reference diffusivity (constant-coefficient implicit diffusion)
    real(rp), intent(in   ), dimension(1-nh_psi:,1-nh_psi:,1-nh_psi:) :: psi
    real(rp), intent(in   ), dimension(1-nh_v:,1-nh_v:,1-nh_v:) :: u,v,w
    real(rp), intent(in   ), dimension(1-nh_psi:,1-nh_psi:,1-nh_psi:) :: psio
    real(rp), intent(in   ), dimension(1-nh_ifc:,1-nh_ifc:,1-nh_ifc:) :: psiflx_x,psiflx_y,psiflx_z
    logical , intent(in   )                   :: is_first
    real(rp), intent(inout)                   :: wall_heat_old
    real(rp), intent(inout), dimension(:,:,:) :: dsdtrko
    real(rp), intent(inout), dimension(1-nh_s:,1-nh_s:,1-nh_s:) :: s
    real(rp), intent(out  ), dimension(4)     :: sforce_balance
    real(rp), intent(out  )                   :: wall_heat_imp
    real(rp), intent(inout), dimension(1-nh_s:,1-nh_s:,1-nh_s:), optional :: so,sadv
    real(rp), intent(in   ), dimension(1-nh_v:,1-nh_v:,1-nh_v:), optional :: uadv,vadv,wadv
    real(rp) :: c1,c2
    real(rp), allocatable, dimension(:,:,:), save :: dsdtrk
    real(rp), dimension(2) :: rhocp12
    real(rp) :: rhocp,drhocp,rhocp_n,rhocp_p
    real(rp) :: factor1,factor2,factor12
    real(rp) :: ssource_eff,wall_heat,wall_heat_imp_ab,dwall_heat_old,rhocp_mean
    real(rp), dimension(3) :: flux
    logical :: is_anew
    integer :: i,j,k
    !
    factor1 = rkpar(1)*dt
    factor2 = rkpar(2)*dt
    factor12 = factor1 + factor2
    if(.not.allocated(dsdtrk)) then ! leverage save attribute to allocate these arrays on the device only once
      allocate(dsdtrk(n(1),n(2),n(3)))
      !$acc        enter data create(   dsdtrk) async(1)
      !$omp target enter data map(alloc:dsdtrk)
      !$acc wait(1)
    end if
    rhocp12(:) = rho12(:)*cp12(:)
    !
    ! zero-net-heating forcing
    !
    sforce_balance(:) = 0._rp
    wall_heat_imp = 0._rp
    ssource_eff = ssource
    if(is_sforced) then
      call cmpt_scalflux(n,nh_s,nh_psi,nh_g,is_bound,l,dli,dzci,dzfi,ka12,psi,s,flux)
      wall_heat = flux(1)/l(1)+flux(2)/l(2)+flux(3)/l(3)
      is_anew = is_first .or. wall_heat_old <= -huge(1._rp) ! (dummy value: none saved, a first step for the forcing)
      if(is_anew) wall_heat_old = wall_heat
      sforce_balance(1) = rkpar(1)*wall_heat+rkpar(2)*wall_heat_old
      ssource_eff = sforce_balance(1)
      wall_heat_old = wall_heat
      call cmpt_scal_mean(n,nh_s,nh_psi,nh_g,grid_vol_ratio_f,rhocp12,psio,s,sforce_balance(2),rhocp_mean)
    end if
    if(is_ifc_split.and..not.is_vof_sweep_transport) then
      c1 = rkpar(1)
      c2 = rkpar(2)
      if(is_first) then
        c1 = 1.
        c2 = 0.
      end if
      !$acc parallel     loop collapse(3) default(present) async(1)
      !$omp target teams loop collapse(3)
      do k=1-nh_s,n(3)+nh_s
        do j=1-nh_s,n(2)+nh_s
          do i=1-nh_s,n(1)+nh_s
            sadv(i,j,k) = c1*s(i,j,k)+c2*so(i,j,k)
            so(i,j,k) = s(i,j,k)
          end do
        end do
      end do
    end if
    call scal_ad(n,nh_v,nh_s,nh_psi,nh_ifc,nh_g,dli,dzci,dzfi,ka12,rhocp12,psiflx_x,psiflx_y,psiflx_z,psi,u,v,w,s,dsdtrk)
    if(is_impdiff) then
      !
      ! the diffusion along z that is integrated implicitly leaves the explicit terms (see `mod_impdiff`)
      !
      if(is_impdiff_1d) then
        call impdiff_z_scal_rhs(n,nh_s,nh_psi,nh_g,dzci,dzfi,ka12,psi,s,dsdtrk)
      else
#if defined(_CONSTANT_COEFFS_POISSON)
        call impdiff_cc_scal_rhs(n,nh_s,nh_psi,nh_g,dli,dzci,dzfi,alpha0,rhocp12,psi,psio,s,dsdtrk,dsdtrko)
#else
        call impdiff_vc_scal_rhs(n,nh_s,nh_psi,nh_g,dli,dzci,dzfi,ka12,psi,s,dsdtrk)
#endif
      end if
      if(is_sforced) then
        !
        ! the forcing leaves out the heat lost by the terms integrated implicitly, which is balanced
        ! together with the implicit solve (see the main program)
        !
        call impdiff_wall_heat(n,nh_psi,nh_g,grid_vol_ratio_f,rhocp12,psi,psio,wall_heat_imp,dwall_heat_old)
        wall_heat_old    = wall_heat_old - wall_heat_imp
        wall_heat_imp_ab = merge(rkpar(1)+rkpar(2),rkpar(1),is_anew)*wall_heat_imp
        if(.not.is_anew) wall_heat_imp_ab = wall_heat_imp_ab - rkpar(2)*dwall_heat_old
        sforce_balance(1) = sforce_balance(1) - wall_heat_imp_ab
        ssource_eff       = ssource_eff       - wall_heat_imp_ab
      end if
    end if
    if(is_first) then
      !$acc parallel     loop collapse(3) default(present) async(1)
      !$omp target teams loop collapse(3)
      do k=1,n(3)
        do j=1,n(2)
          do i=1,n(1)
            dsdtrko(i,j,k) = dsdtrk(i,j,k)
          end do
        end do
      end do
    end if
    rhocp = rhocp12(2); drhocp = rhocp12(1)-rhocp12(2)
    if(is_ifc_split .and. .not.is_vof_sweep_transport) then
      !
      ! the update, together with the advection term, in a single kernel
      !
      call scal_a_cons(n,nh_v,nh_s,nh_psi,nh_ifc,nh_g,dli,dzfi,rhocp12,psi,psio,psiflx_x,psiflx_y,psiflx_z, &
                       uadv,vadv,wadv,sadv,factor1,factor2,factor12,ssource_eff,dsdtrk,dsdtrko,s)
    else if(.not.is_vof_sweep_transport) then
      !$acc parallel     loop collapse(3) default(present) private(rhocp_p,rhocp_n) async(1)
      !$omp target teams loop collapse(3)                  private(rhocp_p,rhocp_n)
      do k=1,n(3)
        do j=1,n(2)
          do i=1,n(1)
            rhocp_p = rhocp + drhocp*psi( i,j,k)
            rhocp_n = rhocp + drhocp*psio(i,j,k)
            s(i,j,k) = (s(i,j,k)*rhocp_n + factor1*dsdtrk(i,j,k) + factor2*dsdtrko(i,j,k) + factor12*ssource_eff)/rhocp_p
            dsdtrko(i,j,k) = dsdtrk(i,j,k)
          end do
        end do
      end do
    else
      !
      ! the other terms are added to the scalar transported along with the volume fraction
      !
      !$acc parallel     loop collapse(3) default(present) private(rhocp_p) async(1)
      !$omp target teams loop collapse(3)                  private(rhocp_p)
      do k=1,n(3)
        do j=1,n(2)
          do i=1,n(1)
            rhocp_p = rhocp + drhocp*psi(i,j,k)
            s(i,j,k) = sadv(i,j,k) + (factor1*dsdtrk(i,j,k) + factor2*dsdtrko(i,j,k) + factor12*ssource_eff)/rhocp_p
            dsdtrko(i,j,k) = dsdtrk(i,j,k)
          end do
        end do
      end do
    end if
  end subroutine rk_scal
  !
  subroutine rk_2fl(rkpar,n,nh_v,nh_psi,nh_ifc,nh_g,dli,dzci,dzfi,dt,gam,seps,beta,u,v,w,normx,normy,normz,phi,psi, &
                    psiflx_x,psiflx_y,psiflx_z,is_first,dpsidtrko)
    !
    ! AB2 scheme for time integration of the phase field
    !
    implicit none
    real(rp), intent(in   ), dimension(2) :: rkpar
    integer , intent(in   ), dimension(3) :: n
    integer , intent(in   ) :: nh_v,nh_psi,nh_ifc,nh_g
    real(rp), intent(in   ), dimension(3) :: dli
    real(rp), intent(in   ), dimension(1-nh_g:) :: dzci,dzfi
    real(rp), intent(in   ) :: gam,seps,beta,dt
    real(rp), intent(in   ), dimension(1-nh_v:,1-nh_v:,1-nh_v:) :: u,v,w
    real(rp), intent(in   ), dimension(1-nh_ifc:,1-nh_ifc:,1-nh_ifc:) :: normx,normy,normz
    real(rp), intent(in   ), dimension(1-nh_ifc:,1-nh_ifc:,1-nh_ifc:), optional :: phi
    real(rp), intent(inout), dimension(1-nh_psi:,1-nh_psi:,1-nh_psi:) :: psi
    real(rp), intent(out  ), dimension(1-nh_ifc:,1-nh_ifc:,1-nh_ifc:) :: psiflx_x,psiflx_y,psiflx_z
    logical , intent(in   )                   :: is_first
    real(rp), intent(inout), dimension(:,:,:) :: dpsidtrko
    real(rp), allocatable, dimension(:,:,:), save :: dpsidtrk
    real(rp) :: factor1,factor2,factor12
    integer :: i,j,k
    !
    factor1  = rkpar(1)*dt
    factor2  = rkpar(2)*dt
    factor12 = factor1 + factor2 ! unused but left here in case a source term is needed in the future
    if(.not.allocated(dpsidtrk)) then ! leverage save attribute to allocate these arrays on the device only once
      allocate(dpsidtrk(n(1),n(2),n(3)))
      !$acc        enter data create(   dpsidtrk) async(1)
      !$omp target enter data map(alloc:dpsidtrk)
    end if
    if(is_ifc_acdi) then
      call acdi_transport_pf(n,nh_v,nh_psi,nh_ifc,nh_g,dli,dzci,dzfi,gam,seps,u,v,w,normx,normy,normz,phi,psi,dpsidtrk, &
                             psiflx_x,psiflx_y,psiflx_z)
    else
      call thinc_transport_psi(n,nh_v,nh_psi,nh_ifc,nh_g,dli,dzfi,beta,u,v,w,normx,normy,normz,phi,psi,dpsidtrk, &
                               psiflx_x,psiflx_y,psiflx_z)
    end if
    if(is_first) then
      !$acc parallel     loop collapse(3) default(present) async(1)
      !$omp target teams loop collapse(3)
      do k=1,n(3)
        do j=1,n(2)
          do i=1,n(1)
            dpsidtrko(i,j,k) = dpsidtrk(i,j,k)
          end do
        end do
      end do
    end if
    !$acc parallel     loop collapse(3) default(present) async(1)
    !$omp target teams loop collapse(3)
    do k=1,n(3)
      do j=1,n(2)
        do i=1,n(1)
          psi(i,j,k) = psi(i,j,k) + factor1*dpsidtrk(i,j,k) + factor2*dpsidtrko(i,j,k)
          dpsidtrko(i,j,k) = dpsidtrk(i,j,k)
        end do
      end do
    end do
    call clip_field([nh_psi,nh_psi,nh_psi],[0._rp,1._rp],psi)
  end subroutine rk_2fl
end module mod_rk
