!==============================================================================!
  subroutine User_Mod_Profiles(Flow, Turb)
!------------------------------------------------------------------------------!
!   This subroutine reads name.1d file created by Convert or Generator and     !
!   averages the results in homogeneous directions.                            !
!                                                                              !
!   The results are then writen in files name_res.dat and name_res_plus.dat    !
!                                                                              !
!   Deardorff WT version: vertical resolved convective transport is evaluated  !
!   from instantaneous horizontal-plane statistics:                            !
!      <wT>_A and <wT>_A - <w>_A <T>_A                                        !
!   rather than from cumulative temporal statistics.                           !
!   NOTE: the plane covariance can contain both coherent large-scale transport  !
!   and resolved turbulent transport; it is not a wind/turbulence separation.  !
!                                                                              !
!   All plane averages are weighted with cell volumes, so that <w>_A vanishes !
!   (up to the divergence error) and the covariance does not depend on the    !
!   reference of temperature.  For LES models, the modeled (SGS) heat flux    !
!   is -vis_t / (rho Pr_t) grad(T), with Pr_t from Turb % Prandtl_Turb.        !
!                                                                              !
!   Columns 33-48: instantaneous plane statistics of velocity [m/s, m^2/s^2]   !
!   in cylindrical components about the axis x = y = 0 (resolved field), and   !
!   the modeled turbulent kinetic energy and its vertical part (zeta * k),     !
!   so that the share of modeling in velocity scales can be compared.  Wind    !
!   intensity: <|w|>, conditional means of updrafts / downdrafts and their     !
!   area fraction, horizontal wind speed U_h = sqrt(u^2+v^2) and plane maxima. !
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  type(Field_Type), target :: Flow
  type(Turb_Type),  target :: Turb
!  type(Vof_Type),   target :: Vof
!  type(Swarm_Type), target :: Swarm
!  integer, optional        :: domain
!-----------------------------------[Locals]-----------------------------------!
  integer             :: n_prob, pl, c, i, count, s, c1, c2, n_points, fu1, fu2
  integer             :: reg
  character(SL)       :: coord_name, res_name, res_name_plus
  real, allocatable   :: z_p(:), tz_p(:), ti_p(:), u_p(:), w_p(:), t_p(:), &
                         y_plus_p(:),  ind(:),  wall_p(:), kin_p(:),       &
                         eps_p(:), kin_mod_p(:), kin_tot_p(:), kin_w(:),   &
                         uw_p(:), uu_p(:), vv_p(:), ww_p(:),               &
                         t2_p(:), ut_p(:), vt_p(:), wt_p(:), t2_mod_p(:),  &
                         ut_mod(:), vt_mod(:), wt_mod(:), Pk_p(:), Gk_p(:),&
                         vis_t_p(:), q_conv(:), q_cond(:), w_t(:),         &
                         w_inst_p(:), var_1(:), var_2(:), var_3(:),         &
                         var_4(:), var_5(:), var_6(:), var_7(:)
  integer, allocatable :: n_p(:), n_count(:)
  real,    allocatable :: vol_p(:)
  real,    allocatable :: vel_s(:,:)  ! instantaneous velocity plane sums
  real,    allocatable :: vel_x(:,:)  ! instantaneous plane maxima
  real                 :: wv, pr_t_c, nu_t_c
  real                 :: r_c, u_r, u_th, k_mod_c, w2_mod_c, u_h
  real                 :: t_wall, t_tau, d_wall, t_hot, t_cold, t_diff
  real                 :: n_hot, n_cold, th_diff, th_heat, t_b0, t_bm
  real                 :: mu_ref, rho_ref, cp_ref, lambda_ref, beta_ref
  real                 :: nu_ref, kappa_ref, deard_flux_scale
  logical              :: there
  type(Grid_Type), pointer :: Grid
  type(Bulk_Type), pointer :: bulk
  type(Var_Type),  pointer :: u, v, w, t
  type(Var_Type),  pointer :: uu, vv, ww, uv, uw, vw
  type(Var_Type),  pointer :: kin, eps, zeta, f, ut, vt, wt, t2
!==============================================================================!

  ! Don't save if this is intial condition, nothing is developed yet
  if(Time % Curr_Dt() .eq. 0) return

  ! Take aliases
  Grid => Flow % pnt_grid
  bulk => Flow % bulk
  call Flow % Alias_Momentum(u, v, w)
  call Flow % Alias_Energy  (t)
  call Turb % Alias_K_Eps_Zeta_F(kin, eps, zeta, f)
  call Turb % Alias_Stresses    (uu, vv, ww, uv, uw, vw)
  call Turb % Alias_Heat_Fluxes (ut, vt, wt)
  call Turb % Alias_T2          (t2)

  ! Set some constants
  t_cold = 0.0
  t_hot  = 0.0
  n_hot  = 0.0
  n_cold = 0.0

  t_b0   = 21.5

  ! T_bm is the Deardorff-A calibration target (fixed, not the current
  ! field's own BOTTOM average): for constant-flux cases the field's
  ! instantaneous near-wall temperature is not the intended reference
  ! and overshoots this value, which would rescale z*/T* against
  ! Deardorff's own normalization instead of matching it.
  t_bm   = 43.4
  t_diff = t_bm - t_b0

  ! Deardorff et al. (1969), experiment A:
  ! (H/rho/cp)^* = (g*beta*kappa^2/nu)^(-1/3)
  !                * (T_bm-T_b0)^(-4/3) * (H/rho/cp)
  !
  ! Reference water properties supplied for this simulation.
  mu_ref     = 7.98e-4       ! kg/(m s)
  rho_ref    = 995.7         ! kg/m^3
  cp_ref     = 4178.0        ! J/(kg K)
  lambda_ref = 0.613         ! W/(m K)
  beta_ref   = 3.0e-4        ! 1/K

  nu_ref    = mu_ref / rho_ref
  kappa_ref = lambda_ref / (rho_ref * cp_ref)

  deard_flux_scale = (abs(Flow % grav_z) * beta_ref * kappa_ref**2 / nu_ref)  &
                   ** (1.0/3.0) * t_diff**(4.0/3.0)

  ! For g = 9.81 m/s^2 this scale is approximately
  ! 2.63718e-2 K m/s.

  call Flow % Grad_Variable(t)
  call Flow % Grad_Variable(Flow % u)
  call Flow % Grad_Variable(Flow % v)
  call Flow % Grad_Variable(Flow % w)

  ! Set file names for results
  call File % Set_Name(res_name,                      &
                       time_step = Time % Curr_Dt(),  &
                       appendix  = '-res',            &
                       extension = '.dat')

  call File % Open_For_Writing_Ascii(res_name, fu1)

  t_wall   = 0.0
  n_points = 0

  n_prob = Grid % n_z_planes - 1    

  allocate(n_p      (n_prob));  n_p      = 0
  allocate(wall_p   (n_prob));  wall_p   = 0.0
  allocate(tz_p     (n_prob));  tz_p     = 0.0  ! dT / dz
  allocate(ti_p     (n_prob));  ti_p     = 0.0  ! T instant
  allocate(w_p      (n_prob));  w_p      = 0.0
  allocate(u_p      (n_prob));  u_p      = 0.0
  allocate(uu_p     (n_prob));  uu_p     = 0.0
  allocate(vv_p     (n_prob));  vv_p     = 0.0
  allocate(ww_p     (n_prob));  ww_p     = 0.0
  allocate(uw_p     (n_prob));  uw_p     = 0.0
  allocate(kin_mod_p(n_prob));  kin_mod_p= 0.0
  allocate(kin_tot_p(n_prob));  kin_tot_p= 0.0
  allocate(kin_p    (n_prob));  kin_p    = 0.0
  allocate(kin_w    (n_prob));  kin_w    = 0.0
  allocate(Pk_p     (n_prob));  Pk_p     = 0.0
  allocate(Gk_p     (n_prob));  Gk_p     = 0.0
  allocate(vis_t_p  (n_prob));  vis_t_p  = 0.0
  allocate(var_1    (n_prob));  var_1    = 0.0
  allocate(var_2    (n_prob));  var_2    = 0.0
  allocate(var_3    (n_prob));  var_3    = 0.0
  allocate(var_4    (n_prob));  var_4    = 0.0
  allocate(var_5    (n_prob));  var_5    = 0.0
  allocate(var_6    (n_prob));  var_6   = 0.0
  allocate(var_7    (n_prob));  var_7    = 0.0

  allocate(n_count(n_prob)); n_count=0
  allocate(vol_p  (n_prob)); vol_p  =0.0
  allocate(vel_s(14, n_prob)); vel_s =0.0
  allocate(vel_x(2,  n_prob)); vel_x =0.0
  count = 0
  if(Flow % heat_transfer) then
    allocate(t_p (n_prob));     t_p = 0.0
    allocate(t2_p(n_prob));     t2_p = 0.0
    allocate(t2_mod_p(n_prob)); t2_mod_p = 0.0
    allocate(ut_p(n_prob));     ut_p = 0.0
    allocate(vt_p(n_prob));     vt_p = 0.0
    allocate(wt_p(n_prob));     wt_p = 0.0
    allocate(ut_mod(n_prob));   ut_mod = 0.0
    allocate(vt_mod(n_prob));   vt_mod = 0.0
    allocate(wt_mod(n_prob));   wt_mod = 0.0
    allocate(q_conv(n_prob));   q_conv = 0.0
    allocate(q_cond(n_prob));   q_cond = 0.0
    allocate(w_t(n_prob));      w_t    = 0.0
    allocate(w_inst_p(n_prob)); w_inst_p = 0.0
  end if

  !-------------------------!
  !   Average the results   !
  !-------------------------!
  do c = 1, Grid % n_cells - Grid % Comm % n_buff_cells

    ! Find the slab in which the cell is (bisection, planes are sorted)
    if(Grid % zc(c) <= Grid % z_coord_plane(1) .or.  &
       Grid % zc(c) >= Grid % z_coord_plane(n_prob+1)) cycle
    pl = 1
    s  = n_prob + 1
    do while(s - pl > 1)
      i = (pl + s) / 2
      if(Grid % zc(c) > Grid % z_coord_plane(i)) then
        pl = i
      else
        s = i
      end if
    end do
    i = pl
    if(Grid % zc(c) >= Grid % z_coord_plane(i+1)) cycle  ! on a plane

    ! Weight of the cell in plane averages
    wv = Grid % vol(c)

    ! Local turbulent Prandtl number (don't touch module's pr_t)
    pr_t_c = max(Turb % Prandtl_Turb(c), TINY)

    th_diff = sqrt(t_diff*abs(Flow % grav_z)*flow % beta)

    ! Legacy wall-flux scale retained only for diagnostics that still use it.
    ! It is NOT used for the Deardorff heat-flux comparison below.
    th_heat = flow % heat_flux / (Flow % capacity(c) * Flow % density(c))

    wall_p(i) = wall_p(i) + wv * Grid % zc(c)
    tz_p  (i) = tz_p  (i) + wv * t % z(c)
    ti_p  (i) = ti_p  (i) + wv * t % n(c)
    ! Time-averaged (statistics) arrays are allocated only if statistics are
    ! engaged, i.e. NUMBER_OF_TIME_STEPS > STARTING_TIME_STEP_FOR_TURB_STATISTICS
    ! (Read_Controls_Mod/Physical_Models.f90); their columns stay zero otherwise
    if(Turb % statistics) then
    w_p   (i) = w_p   (i) + wv * sqrt(Turb % ww_res(c))/th_diff
    u_p   (i) = u_p   (i) + wv * (sqrt(Turb % uu_res(c)  &
                                     + Turb % vv_res(c)))/th_diff

    uu_p(i)   = uu_p(i) + wv * (Turb % uu_res(c)  &
                              - Turb % u_mean(c) * Turb % u_mean(c))
    vv_p(i)   = vv_p(i) + wv * (Turb % vv_res(c)  &
                              - Turb % v_mean(c) * Turb % v_mean(c))
    ww_p(i)   = ww_p(i) + wv * (Turb % ww_res(c)  &
                              - Turb % w_mean(c) * Turb % w_mean(c))
    uw_p(i)   = uw_p(i) + wv * (Turb % uw_res(c)  &
                              - Turb % u_mean(c) * Turb % w_mean(c))
    kin_p(i)  = kin_p(i) + wv  &
            * 0.5*(Turb % uu_res(c) - Turb % u_mean(c) * Turb % u_mean(c) &
                 + Turb % vv_res(c) - Turb % v_mean(c) * Turb % v_mean(c) &
                 + Turb % ww_res(c) - Turb % w_mean(c) * Turb % w_mean(c))/th_diff**2

    kin_w(i)  = kin_w(i) + wv  &
            * 0.5*(Turb % u_mean(c) * Turb % u_mean(c) &
                 + Turb % v_mean(c) * Turb % v_mean(c) &
                 + Turb % w_mean(c) * Turb % w_mean(c))/th_diff**2
    end if  ! Turb % statistics

    if(Turb % model == K_EPS_ZETA_F .or. Turb % model == HYBRID_LES_RANS) then
      if(Turb % statistics) then
      kin_mod_p(i) = kin_mod_p(i) + wv * Turb % kin_mean(c)/th_diff**2
      kin_tot_p(i) = kin_tot_p(i) + wv * (Turb % kin_mean(c) &
            + 0.5*(Turb % uu_res(c) + Turb % vv_res(c) + Turb % ww_res(c)))&
                  /th_diff**2
      end if
      Pk_p(i)      = Pk_p(i) + wv * Turb % p_kin(c)
      Gk_p(i)      = Gk_p(i) + wv * Turb % g_buoy(c)
    end if

    vis_t_p(i)   = vis_t_p(i) + wv * Turb % vis_t(c)/Flow % viscosity(c)

    if(Flow % heat_transfer) then
      t_p(i)  = t_p(i)  + wv * t % n(c)
      if(Turb % statistics) then
      t2_p(i) = t2_p(i) + wv * (Turb % t2_res(c)  &
                              - Turb % t_mean(c) * Turb % t_mean(c))
      end if
      if(Turb % model == K_EPS_ZETA_F .or. Turb % model == HYBRID_LES_RANS) then
        if(Turb % statistics)  &
        t2_mod_p(i) = t2_mod_p(i) + wv * Turb % t2_mean(c)
        ut_mod(i) = ut_mod(i) + wv * ut % n(c)/deard_flux_scale
        vt_mod(i) = vt_mod(i) + wv * vt % n(c)/deard_flux_scale
        ! Instantaneous modeled vertical turbulent heat flux.
        ! Time averaging is performed later from the saved 1-s profiles.
        wt_mod(i) = wt_mod(i) + wv * wt % n(c)/deard_flux_scale

      ! Sub-grid scale heat flux for LES models: -nu_t / Pr_t * grad(T),
      ! consistent with the turbulent conductivity in Face_Cond_And_Stress
      else if(Turb % Les()) then
        nu_t_c = Turb % vis_t(c) / Flow % density(c) / pr_t_c
        ut_mod(i) = ut_mod(i) - wv * nu_t_c * t % x(c) / deard_flux_scale
        vt_mod(i) = vt_mod(i) - wv * nu_t_c * t % y(c) / deard_flux_scale
        wt_mod(i) = wt_mod(i) - wv * nu_t_c * t % z(c) / deard_flux_scale
      end if

      if(Turb % statistics) then
      ut_p(i) = ut_p(i) + wv * (Turb % ut_res(c)  &
                              - Turb % u_mean(c) * Turb % t_mean(c))
      vt_p(i) = vt_p(i) + wv * (Turb % vt_res(c)  &
                              - Turb % v_mean(c) * Turb % t_mean(c))
      end if
      ! ------------------------------------------------------------- !
      ! Instantaneous resolved convective plane statistics for this   !
      ! NON-STATIONARY experiment.                                    !
      !                                                               !
      ! First form horizontal/plane averages from instantaneous fields:
      !   <w>_A, <T>_A and <wT>_A.                                    !
      ! After the MPI/global averaging below we calculate             !
      !   C_A = <wT>_A - <w>_A<T>_A.                                  !
      !                                                               !
      ! This deliberately does NOT use Turb % wt_res, w_mean, t_mean, !
      ! because those can contain cumulative temporal statistics and  !
      ! therefore mix different stages of this transient experiment.  !
      ! ------------------------------------------------------------- !
      w_inst_p(i) = w_inst_p(i) + wv * w % n(c)

      ! Instantaneous plane contribution <wT>_A, already normalized
      ! with the Deardorff heat-flux scale.
      w_t(i) = w_t(i) + wv * w % n(c) * t % n(c) / deard_flux_scale

      ! Molecular/conductive contribution: -kappa d<T>/dz
      q_cond(i) = q_cond(i) - wv * kappa_ref * t % z(c) / deard_flux_scale

      var_3(i)  = var_3(i) - wv * Turb % vis_t(c) / Flow % density(c) &
                  / pr_t_c * t % z(c) / th_heat
    end if
    ! Instantaneous velocity in cylindrical components (axis x = y = 0)
    r_c = sqrt(Grid % xc(c)**2 + Grid % yc(c)**2)
    if(r_c > TINY) then
      u_r  = ( u % n(c) * Grid % xc(c) + v % n(c) * Grid % yc(c)) / r_c
      u_th = (-u % n(c) * Grid % yc(c) + v % n(c) * Grid % xc(c)) / r_c
    else
      u_r  = sqrt(u % n(c)**2 + v % n(c)**2)
      u_th = 0.0
    end if
    k_mod_c  = 0.0
    w2_mod_c = 0.0
    if(Turb % model == K_EPS_ZETA_F .or. Turb % model == HYBRID_LES_RANS) then
      k_mod_c  = kin % n(c)
      w2_mod_c = zeta % n(c) * kin % n(c)
    else if(Turb % model == K_EPS) then
      k_mod_c  = kin % n(c)
      w2_mod_c = 2.0/3.0 * kin % n(c)
    end if
    vel_s(1,i) = vel_s(1,i) + wv * w % n(c)
    vel_s(2,i) = vel_s(2,i) + wv * w % n(c)**2
    vel_s(3,i) = vel_s(3,i) + wv * u_r**2
    vel_s(4,i) = vel_s(4,i) + wv * u_th**2
    vel_s(5,i) = vel_s(5,i) + wv * sqrt(u % n(c)**2 + v % n(c)**2 + w % n(c)**2)
    vel_s(6,i) = vel_s(6,i) + wv * k_mod_c
    vel_s(7,i) = vel_s(7,i) + wv * w2_mod_c
    vel_s(8,i) = vel_s(8,i) + wv * u_r
    u_h = sqrt(u % n(c)**2 + v % n(c)**2)
    vel_s( 9,i) = vel_s( 9,i) + wv * abs(w % n(c))
    if(w % n(c) > 0.0) then
      vel_s(10,i) = vel_s(10,i) + wv * w % n(c)
      vel_s(11,i) = vel_s(11,i) + wv
    else
      vel_s(12,i) = vel_s(12,i) + wv * w % n(c)
    end if
    vel_s(13,i) = vel_s(13,i) + wv * u_h
    vel_s(14,i) = vel_s(14,i) + wv * u_h**2
    vel_x(1,i)  = max(vel_x(1,i), u_h)
    vel_x(2,i)  = max(vel_x(2,i), abs(w % n(c)))

    n_count(i) = n_count(i) + 1
    vol_p  (i) = vol_p  (i) + wv
  end do


  ! Average over all processors
  do pl=1, n_prob
    call Global % Sum_Int(n_count(pl))
    call Global % Sum_Real(vol_p(pl))

    call Global % Sum_Real(wall_p(pl))

    call Global % Sum_Real(tz_p(pl))
    call Global % Sum_Real(ti_p(pl))
    call Global % Sum_Real(w_p(pl))
    call Global % Sum_Real(u_p(pl))

    call Global % Sum_Real(uu_p(pl))
    call Global % Sum_Real(vv_p(pl))
    call Global % Sum_Real(ww_p(pl))
    call Global % Sum_Real(uw_p(pl))
    call Global % Sum_Real(kin_p(pl))
    call Global % Sum_Real(kin_w(pl))
    call Global % Sum_Real(kin_mod_p(pl))
    call Global % Sum_Real(kin_tot_p(pl))
    call Global % Sum_Real(Pk_p(pl))
    call Global % Sum_Real(Gk_p(pl))
    call Global % Sum_Real(var_1(pl))
    call Global % Sum_Real(var_2(pl))
    call Global % Sum_Real(var_3(pl))
    call Global % Sum_Real(var_4(pl))
    call Global % Sum_Real(var_5(pl))
    call Global % Sum_Real(var_6(pl))
    call Global % Sum_Real(var_7(pl))
    call Global % Sum_Real(vis_t_p(pl))
    do s = 1, 14
      call Global % Sum_Real(vel_s(s,pl))
    end do
    do s = 1, 2
      call Global % Max_Real(vel_x(s,pl))
    end do

    count =  count + n_count(pl)

    if(Flow % heat_transfer) then
      call Global % Sum_Real(t_p(pl))
      call Global % Sum_Real(t2_p(pl))
      call Global % Sum_Real(t2_mod_p(pl))
      call Global % Sum_Real(ut_p(pl))
      call Global % Sum_Real(vt_p(pl))
      call Global % Sum_Real(wt_p(pl))
      call Global % Sum_Real(ut_mod(pl))
      call Global % Sum_Real(vt_mod(pl))
      call Global % Sum_Real(wt_mod(pl))
      call Global % Sum_Real(q_conv(pl))
      call Global % Sum_Real(q_cond(pl))
      call Global % Sum_Real(w_t(pl))
      call Global % Sum_Real(w_inst_p(pl))
    end if
  end do

  call Global % Wait

  do i = 1, n_prob
    if(n_count(i) .ne. 0) then
      wall_p(i) = wall_p(i) / vol_p(i)
      tz_p  (i) = tz_p (i)  / vol_p(i)
      ti_p  (i) = ti_p (i)  / vol_p(i)
      w_p   (i) = w_p  (i)  / vol_p(i)
      u_p   (i) = u_p  (i)  / vol_p(i)

      uu_p(i) = uu_p(i)   / vol_p(i)
      vv_p(i) = vv_p(i)   / vol_p(i)
      ww_p(i) = ww_p(i)   / vol_p(i)
      uw_p(i) = uw_p(i)   / vol_p(i)
      kin_p(i) = kin_p(i) / vol_p(i)
      kin_w(i) = kin_w(i) / vol_p(i)
      kin_mod_p(i) = kin_mod_p(i) / vol_p(i)
      kin_tot_p(i) = kin_tot_p(i) / vol_p(i)
      Pk_p(i) = Pk_p(i) / vol_p(i)
      Gk_p(i) = Gk_p(i) / vol_p(i)
      vis_t_p(i) = vis_t_p(i) / vol_p(i)
      ! Conditional means of updrafts / downdrafts (before normalizing)
      if(vel_s(11,i) > 0.0)  &
        vel_s(10,i) = vel_s(10,i) / vel_s(11,i)
      if(vol_p(i) - vel_s(11,i) > 0.0)  &
        vel_s(12,i) = vel_s(12,i) / (vol_p(i) - vel_s(11,i))
      vel_s(1:9,i)   = vel_s(1:9,i)   / vol_p(i)
      vel_s(11,i)    = vel_s(11,i)    / vol_p(i)
      vel_s(13:14,i) = vel_s(13:14,i) / vol_p(i)
      var_1(i) = var_1(i) / vol_p(i)
      var_2(i) = var_2(i) / vol_p(i)
      var_3(i) = var_3(i) / vol_p(i)
      var_4(i) = var_4(i) / vol_p(i)
      var_5(i) = var_5(i) / vol_p(i)
      var_6(i) = var_6(i) / vol_p(i)
      var_7(i) = var_7(i) / vol_p(i)

      if(Flow % heat_transfer) then
        t_p (i) = t_p (i) / vol_p(i)
        t2_p(i) = t2_p(i) / vol_p(i)
        t2_mod_p(i) = t2_mod_p(i) / vol_p(i)
        ut_p(i) = ut_p(i) / vol_p(i)
        vt_p(i) = vt_p(i) / vol_p(i)
        ! wt_p and q_conv are formed below from instantaneous plane means.
        ut_mod(i) = ut_mod(i) / vol_p(i)
        vt_mod(i) = vt_mod(i) / vol_p(i)
        wt_mod(i) = wt_mod(i) / vol_p(i)
        q_cond(i) = q_cond(i) / vol_p(i)
        w_t(i) = w_t(i) / vol_p(i)
        w_inst_p(i) = w_inst_p(i) / vol_p(i)

        ! Plane-mean product and instantaneous resolved plane covariance:
        ! q_conv = <w>_A<T>_A/Q_D
        ! wt_p   = (<wT>_A - <w>_A<T>_A)/Q_D
        ! NOTE: wt_p is not a strict turbulence-only flux.  Coherent
        ! large-scale/plume transport can also be contained in wt_p.
        q_conv(i) = w_inst_p(i) * t_p(i) / deard_flux_scale
        wt_p(i)   = w_t(i) - q_conv(i)
      end if
    end if
  end do

  open(fu1, file = res_name)
!  open(fu2, file = res_name_plus)

  if(Flow % heat_transfer) then
    if(First_Proc()) then
      write(*,'(a1,(a12, f12.6))')'#', ' Nu1 number = ',  &
               -tz_p(1) /  (ti_p(1) - ti_p(n_prob-1))
    end if
  end if

  write(fu1,'(a1,2x,a60)') '#', ' z,'                  //  &  !  1
                              ' u,'                    //  &  !  2
                              ' uu, vv, ww, uw'        //  &  !  3 -  6
                              ' kin'                   //  &  !  7
                              ' t, ut, vt, wt'                !  8 - 11

  do i = 1, n_prob
    if(n_count(i) .ne. 0) then
      write(fu1,'(48es15.5e3)') wall_p(i)*45.0/t_diff,         &  !  1
                              (t_p(i) - t_b0)/t_diff,          &  !  2
                              tz_p(i),                         &  !  3
                              kin_p(i),                        &  !  4
                              kin_mod_p(i),                    &  !  5
                              (kin_p(i) + kin_mod_p(i)),       &  !  6
                              kin_w(i),                        &  !  7
                              kin_tot_p(i),                    &  !  8 
                              t2_p(i) / (t_diff*t_diff),       &  !  9
                              t2_mod_p(i) / (t_diff*t_diff),   &  ! 10 
                              (t2_p(i)+t2_mod_p(i))            &
                              / (t_diff*t_diff),               &  ! 11
                              100.0*wt_p(i),                   &  ! 12 resolved plane covariance
                              100.0*wt_mod(i),                 &  ! 13 instantaneous modeled heat flux
                              100.0*q_conv(i),                 &  ! 14 <w>_A<T>_A (not wind flux)
                              100.0*(wt_p(i) + wt_mod(i)),     &  ! 15 resolved+modeled
                              100.0*(wt_p(i) + wt_mod(i)       &
                                   + q_conv(i)),               &  ! 16 total convective
                              100.0*w_t(i),                    &  ! 17 resolved convective <wT>_A
                              w_p(i),                          &  ! 18
                              u_p(i),                          &  ! 19
                              Pk_p(i),                         &  ! 20
                              Gk_p(i),                         &  ! 21
                              vis_t_p(i),                      &  ! 22
                              var_1(i),                        &  ! 23
                              var_2(i),                        &  ! 24
                              var_3(i),                        &  ! 25
                              var_4(i),                        &  ! 26
                              var_5(i),                        &  ! 27
                              var_6(i),                        &  ! 28
                              var_7(i),                        &  ! 29
                              ww_p(i),                          &  ! 30
                              100.0*q_cond(i),                 &  ! 31 molecular: 100*H*
                              100.0*(wt_p(i) + wt_mod(i)      &
                                   + q_cond(i)),               &  ! 32 DEARDORFF TOTAL
                              vel_s(1,i),                      &  ! 33 <w>_A [m/s]
                              sqrt(max(vel_s(2,i)              &
                                     - vel_s(1,i)**2, 0.0)),   &  ! 34 w_rms resolved
                              sqrt(vel_s(3,i)),                &  ! 35 u_r rms resolved
                              sqrt(vel_s(4,i)),                &  ! 36 u_theta rms resolved
                              vel_s(5,i),                      &  ! 37 <|U|>_A resolved
                              vel_s(6,i),                      &  ! 38 modeled k [m^2/s^2]
                              vel_s(7,i),                      &  ! 39 modeled w'w' (zeta k)
                              vel_s(8,i),                      &  ! 40 <u_r>_A [m/s]
                              vel_s(9,i),                      &  ! 41 <|w|>_A
                              vel_s(10,i),                     &  ! 42 <w | w>0> updrafts
                              vel_s(12,i),                     &  ! 43 <w | w<0> downdrafts
                              vel_s(11,i),                     &  ! 44 area fraction w>0
                              vel_s(13,i),                     &  ! 45 <U_h>, U_h=sqrt(u^2+v^2)
                              sqrt(vel_s(14,i)),               &  ! 46 sqrt(<U_h^2>)
                              vel_x(1,i),                      &  ! 47 max U_h in plane
                              vel_x(2,i)                          ! 48 max |w| in plane
                              ! Resolved covariance + modeled (SGS) + molecular.
                              ! <w>_A<T>_A (col. 14) is left out: <w>_A should
                              ! vanish, and the product depends on T reference.

    end if
  end do

  close(fu1)

  deallocate(n_p)
  deallocate(n_count)
  deallocate(vol_p)
  deallocate(vel_s)
  deallocate(vel_x)
  deallocate(tz_p)
  deallocate(ti_p)
  deallocate(w_p)
  deallocate(u_p)
  deallocate(uu_p)
  deallocate(vv_p)
  deallocate(ww_p)
  deallocate(uw_p)
  deallocate(kin_p)
  deallocate(kin_w)
  deallocate(kin_mod_p)
  deallocate(kin_tot_p)
  deallocate(vis_t_p)
  deallocate(Pk_p)
  deallocate(Gk_p)
  deallocate(var_1)
  deallocate(var_2)
  deallocate(var_3)
  deallocate(var_4)
  deallocate(var_5)
  deallocate(var_6)
  deallocate(var_7)
  if(Flow % heat_transfer) then
    deallocate(t_p)
    deallocate(t2_p)
    deallocate(t2_mod_p)
    deallocate(ut_p)
    deallocate(vt_p)
    deallocate(wt_p)
    deallocate(ut_mod)
    deallocate(vt_mod)
    deallocate(wt_mod)
    deallocate(q_conv)
    deallocate(q_cond)
    deallocate(w_t)
    deallocate(w_inst_p)
  end if

  if(First_Proc())  print *, '# Finished with User_Mod_Save_Results.f90.'

  ! Passive scalar diagnostics, at the same cadence and on the same layers
  if(Flow % n_scalars > 0) call User_Mod_Scalar_Profiles(Flow)

  end subroutine
