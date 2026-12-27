!==============================================================================!
  subroutine User_Mod_Beginning_Of_Time_Step(Flow, turb, Vof, Swarm)
!------------------------------------------------------------------------------!
!   Idealised city under a winter inversion.                                   !
!                                                                              !
!   Time step 1: initial (potential) temperature T0 at the ground, gradient    !
!                URB_GAMMA_BELOW (default 0, i.e. mixed) up to URB_Z_INV,      !
!                gradient                                                      !
!                URB_GAMMA up to URB_Z_INV_TOP and URB_GAMMA_ABOVE higher up   !
!                (taken by the reference temperature profile in the first call !
!                of Buoyancy_Forces).                                          !
!   Time step 2: noise of amplitude URB_NOISE below URB_Z_NOISE, after the     !
!                reference profile was taken, so that it is buoyant.  The      !
!                noise depends on the cell centre only (not on the number of   !
!                processors).                                                  !
!   Every step:  above BUOYANCY_CUTOFF_HEIGHT the temperature is held at the   !
!                initial profile (sponge layer).                               !
!   Every step:  with URB_DIURNAL_CYCLE, signal s(t) of the heat sources and   !
!                fluxes (all prescribed values are daytime peaks times s),     !
!                and every URB_DIURNAL_OUTPUT_INTERVAL s the energy budget     !
!                in <problem>-diurnal.dat.                                     !
!   Every step:  heat flux on BUILDING_WALLS faces: URB_Q_ROOFS on horizontal  !
!                faces (roofs), URB_Q_WALLS on the others (Convert puts walls  !
!                and roofs of inserted buildings in one region).  The ground   !
!                flux is prescribed in the control file (wall_flux).  Roofs    !
!                get roughness URB_Z0_ROOFS, vertical walls stay smooth.       !
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  type(Field_Type),    target :: Flow
  type(Turb_Type),     target :: turb
  type(Vof_Type),      target :: Vof
  type(Swarm_Type),    target :: Swarm
!-----------------------------------[Locals]-----------------------------------!
  type(Grid_Type), pointer :: Grid
  type(Var_Type),  pointer :: t
  integer                  :: c, c2, s, reg, fu, k
  real                     :: r, h, l_day, l_night, h_n, rc
  real                     :: e_ex, q_rx, q_gr, a_gr, q_vol, a_plan
  real                     :: t_min, t_max, q_ns, d_min, h_r
  character(SL)            :: name_out
  logical                  :: there
!==============================================================================!

  ! Take aliases
  Grid => Flow % pnt_grid
  call Flow % Alias_Energy(t)

  call User_Mod_Urban_Setup(Flow)

  ! For saving the actual temperature (Get_User_Field_For_Saving)
  urb_theta   => t % n
  urb_theta_z => t % z
  urb_g_cp    =  abs(Flow % grav_z) / Flow % capacity(1)
  urb_vflux   => Flow % v_flux % n

  if(Time % Curr_Dt() == 1) then
    do c = -Grid % n_bnd_cells, Grid % n_cells
      t % n(c) = User_Mod_Urban_T_Init(Grid % zc(c))
    end do
    t % o (:) = t % n(:)
    t % oo(:) = t % n(:)
  end if

  if(Time % Curr_Dt() == 2) then
    do c = 1, Grid % n_cells
      if(Grid % zc(c) < urb_z_noise) then
        ! pseudo-random number in [-1, 1] from the cell centre
        r = sin(12.9898 * Grid % xc(c) + 78.233 * Grid % yc(c)  &
              + 37.719  * Grid % zc(c)) * 43758.5453
        r = 2.0 * (r - floor(r)) - 1.0
        t % n(c) = t % n(c) + urb_noise * r
      end if
    end do
    t % o (:) = t % n(:)
    t % oo(:) = t % n(:)
    call Grid % Exchange_Cells_Real(t % n)
  end if

  !-----------------------------------!
  !   Signal of the diurnal cycle     !
  !-----------------------------------!
  urb_dc_sig   = 1.0
  urb_dc_sig_g = 1.0
  if(urb_dc) then
    h       = modulo(urb_dc_start + Time % Get_Time() / 3600.0, 24.0)
    l_day   = urb_dc_set - urb_dc_rise
    l_night = 24.0 - l_day
    if(h >= urb_dc_rise .and. h < urb_dc_set) then
      urb_dc_sig   = sin(PI * (h - urb_dc_rise) / l_day)
      urb_dc_sig_g = urb_dc_sig
    else
      h_n          = modulo(h - urb_dc_set, 24.0)
      urb_dc_sig   = urb_dc_night   * sin(PI * h_n / l_night)
      urb_dc_sig_g = urb_dc_night_g * sin(PI * h_n / l_night)
    end if
  end if

  !------------------------------------------------------------------!
  !   Night sink: time scale = time left to sunrise, cells where     !
  !   T > T_init at the beginning of the step (see Types.f90)        !
  !------------------------------------------------------------------!
  if(urb_ns) then
    if(.not. allocated(urb_ns_f)) allocate(urb_ns_f(Grid % n_cells))
    urb_ns_f(:) = 0.0
    urb_ns_tau  = HUGE
    if(.not. (h >= urb_dc_rise .and. h < urb_dc_set)) then
      h_r        = modulo(urb_dc_rise - h, 24.0)    ! hours left to sunrise
      urb_ns_tau = max(h_r * 3600.0, urb_ns_tau_min)
      do c = 1, Grid % n_cells
        if(Grid % zc(c) > Flow % buoy_cutoff_z) cycle
        if(t % n(c) > User_Mod_Urban_T_Init(Grid % zc(c)))  &
          urb_ns_f(c) = 1.0 / urb_ns_tau
      end do
    end if
  end if

  !------------------------------------------------------------------!
  !   Night law with the surface temperature: T_ref at the first     !
  !   step of the night, then T_s with the ramp (see Types.f90)      !
  !------------------------------------------------------------------!
  urb_nt_on = .false.
  if(urb_nt) then
    if(.not. (h >= urb_dc_rise .and. h < urb_dc_set)) then
      urb_nt_on = .true.
      if(.not. urb_nt_set) then
        if(.not. allocated(urb_nt_t0f)) allocate(urb_nt_t0f(Grid % n_faces))
        if(.not. allocated(urb_nt_t0c))  &
          allocate(urb_nt_t0c(-Grid % n_bnd_cells:Grid % n_cells))
        urb_nt_t0c(:) = t % n(:)
        urb_nt_t0f(:) = 0.0
        e_ex = 0.0;  a_gr = 0.0
        do s = 1, Grid % n_faces
          urb_nt_t0f(s) = t % n(Grid % faces_c(1,s))
        end do
        do reg = Boundary_Regions()
          if(Grid % region % name(reg) .eq. 'GROUND') then
            do s = Faces_In_Region(reg)
              if(Cell_In_This_Proc(Grid % faces_c(1,s))) then
                e_ex = e_ex + urb_nt_t0f(s) * Grid % s(s)
                a_gr = a_gr + Grid % s(s)
              end if
            end do
          end if
        end do
        call Global % Sum_Real(e_ex);  call Global % Sum_Real(a_gr)
        urb_nt_set = .true.
        if(First_Proc()) print '(a,f9.4)',                                &
          ' # Night with the surface temperature: T_0 stored, mean over'// &
          ' the ground = ', e_ex / max(a_gr, TINY)
      end if
      h_n = modulo(h - urb_dc_set, 24.0)
      r   = min(1.0, h_n * 3600.0 / max(urb_nt_ramp, TINY))
      urb_nt_dd   = urb_nt_dts * r
      urb_nt_dd_w = urb_nt_fw * urb_nt_dts * r
    else
      urb_nt_set = .false.
    end if
  end if

  ! Heat fluxes of the roofs and walls
  do reg = Boundary_Regions()
    if(Grid % region % name(reg) .eq. 'BUILDING_WALLS') then
      do s = Faces_In_Region(reg)
        c2 = Grid % faces_c(2,s)
        if(abs(Grid % sz(s)) > 0.9 * Grid % s(s)) then
          t % q(c2) = urb_q_roofs * urb_dc_sig
          turb % z_o(c2) = urb_z0_roofs
          if(urb_nt_on) t % q(c2) = User_Mod_Urban_Q_Night(Flow, s,           &
                                      urb_nt_t0f(s) - urb_nt_dd)
          if(urb_ht .and. Time % Get_Time() >= urb_ht_t0)                        &
            t % q(c2) = t % q(c2) + urb_ht_ur                         &
                   * (urb_ht_tin - t % n(Grid % faces_c(1,s)))
        else
          t % q(c2) = urb_q_walls * urb_dc_sig
          if(urb_nt_on) t % q(c2) = User_Mod_Urban_Q_Night(Flow, s,           &
                                      urb_nt_t0f(s) - urb_nt_dd_w)
          if(urb_ht .and. Time % Get_Time() >= urb_ht_t0)                        &
            t % q(c2) = t % q(c2)                                              &
                   + (urb_ht_uw + User_Mod_Urban_U_Vent(Flow, Grid % faces_c(1,s))) &
                   * (urb_ht_tin - t % n(Grid % faces_c(1,s)))
        end if
      end do
    end if
    ! Canopy model with the street heat on the ground (not as a volume
    ! source): flux of the streets per plan area.  Set here, because a
    ! backup brings back the q of the boundary from the original run
    if(urb_canopy .and. .not. urb_cn_gr_vol .and.  &
       Grid % region % name(reg) .eq. 'GROUND') then
      do s = Faces_In_Region(reg)
        c2 = Grid % faces_c(2,s)
        t % q(c2) = urb_q_ground * (1.0 - urb_cn_lp) * urb_dc_sig_g
        if(urb_nt_on) t % q(c2) = (1.0 - urb_cn_lp)                          &
                                * User_Mod_Urban_Q_Night(Flow, s,           &
                                    urb_nt_t0f(s) - urb_nt_dd)
      end do
    end if
    ! Ground of a city (wall_flux in the control file is the daytime peak)
    if(urb_dc .and. .not. urb_canopy .and.  &
       Grid % region % name(reg) .eq. 'GROUND') then
      do s = Faces_In_Region(reg)
        c2 = Grid % faces_c(2,s)
        t % q(c2) = urb_q_ground * urb_dc_sig_g
        if(urb_nt_on) t % q(c2) = User_Mod_Urban_Q_Night(Flow, s,           &
                                    urb_nt_t0f(s) - urb_nt_dd)
      end do
    end if
  end do

  !--------------------------------------------------------------!
  !   Energy budget of the diurnal cycle, per unit plan area:    !
  !   excess energy over T_init (below the sponge), heat input   !
  !   by the prescribed fluxes and sources, loss by relaxation   !
  !--------------------------------------------------------------!
  k = max(1, nint(urb_dc_int / Flow % dt))
  if(urb_dc .and. mod(Time % Curr_Dt(), k) .eq. 0) then
    e_ex  = 0.0;  q_rx = 0.0;  q_gr = 0.0;  a_gr = 0.0;  q_vol = 0.0
    q_ns  = 0.0;  d_min = HUGE
    t_min = HUGE; t_max = -HUGE
    do c = Cells_In_Domain()
      if(Grid % zc(c) > Flow % buoy_cutoff_z) cycle
      rc   = Flow % density(c) * Flow % capacity(c) * Grid % vol(c)
      e_ex = e_ex + rc * (t % n(c) - User_Mod_Urban_T_Init(Grid % zc(c)))
      if(urb_rx_tau > 0.0)  &
        q_rx = q_rx - rc * (t % n(c) - User_Mod_Urban_T_Init(Grid % zc(c)))  &
                    / urb_rx_tau
      if(urb_canopy) q_vol = q_vol + Grid % vol(c)                       &
                   * (  (  urb_dc_sig   * urb_cn_qv_w                       &
                         + urb_dc_sig_g * urb_cn_qv_g) * urb_cn_fz(c)       &
                      + urb_dc_sig * urb_cn_qv_r * urb_cn_fr(c) )
      ! night law of the canopy walls and roofs (as in Source.f90)
      if(urb_canopy .and. urb_nt_on) then
        r = sqrt(Flow % u % n(c)**2 + Flow % v % n(c)**2 + Flow % w % n(c)**2)
        q_vol = q_vol + Flow % density(c) * Flow % capacity(c) * Grid % vol(c) &
          * (  4.0 * urb_cn_lf / urb_cn_h * urb_cn_fz(c)                       &
             * User_Mod_Urban_Transfer(Flow, urb_nt_z1,                        &
                 t % n(c) - (urb_nt_t0c(c) - urb_nt_dd_w), r)                  &
             * (urb_nt_t0c(c) - urb_nt_dd_w - t % n(c))                        &
             + urb_cn_lp / urb_cn_roof_d * urb_cn_fr(c)                        &
             * User_Mod_Urban_Transfer(Flow, urb_nt_z1,                        &
                 t % n(c) - (urb_nt_t0c(c) - urb_nt_dd), r)                    &
             * (urb_nt_t0c(c) - urb_nt_dd - t % n(c)) )
      end if
      if(urb_canopy .and. urb_ht .and. Time % Get_Time() >= urb_ht_t0)      &
        q_vol = q_vol + Grid % vol(c)                                        &
          * (urb_ht_tin - t % n(c)) * (                                        &
             4.0 * urb_cn_lf / urb_cn_h * urb_cn_fz(c)                         &
           * (urb_ht_uw + User_Mod_Urban_U_Vent(Flow, c))                      &
           + urb_cn_lp / urb_cn_roof_d * urb_cn_fr(c) * urb_ht_ur )
      if(urb_ns) q_ns = q_ns - rc * urb_ns_f(c)                          &
                   * (t % n(c) - User_Mod_Urban_T_Init(Grid % zc(c)))
      d_min = min(d_min, t % n(c) - User_Mod_Urban_T_Init(Grid % zc(c)))
      t_min = min(t_min, t % n(c));  t_max = max(t_max, t % n(c))
    end do
    do reg = Boundary_Regions()
      if(Grid % region % name(reg) .eq. 'GROUND' .or.  &
         Grid % region % name(reg) .eq. 'BUILDING_WALLS') then
        do s = Faces_In_Region(reg)
          c2 = Grid % faces_c(2,s)
          if(Grid % region % name(reg) .eq. 'GROUND') a_gr = a_gr + Grid % s(s)
          q_gr = q_gr + t % q(c2) * Grid % s(s)
        end do
      end if
    end do
    call Global % Sum_Real(e_ex);  call Global % Sum_Real(q_rx)
    call Global % Sum_Real(q_gr);  call Global % Sum_Real(a_gr)
    call Global % Sum_Real(q_vol);  call Global % Sum_Real(q_ns)
    call Global % Min_Real(d_min)
    call Global % Min_Real(t_min); call Global % Max_Real(t_max)
    ! plan area: ground area plus the footprints of the buildings
    a_plan = a_gr
    if(.not. urb_canopy) a_plan = a_gr / max(1.0 - (urb_cn_b / urb_pitch)**2, TINY)
    if(First_Proc()) then
      call File % Set_Name(name_out, appendix = '-diurnal', extension = '.dat')
      inquire(file = name_out, exist = there)
      open(newunit = fu, file = name_out, position = 'append')
      if(.not. there) then
        write(fu, '(a)') '# Diurnal cycle, per unit plan area'
        write(fu, '(a)') '#  1 t [s]  2 hour  3 signal  4 surface flux [W/m^2]' //  &
                         '  5 volume sources [W/m^2]  6 relaxation [W/m^2]'    //  &
                         '  7 excess energy over T_init [J/m^2]  8 T min  9 T max' //  &
                         '  10 night sink [W/m^2]  11 min(T - T_init) [K]'
      end if
      write(fu, '(f12.1, f9.4, f10.5, 4es15.6, 2f10.4, es15.6, f10.4)')      &
            Time % Get_Time(),                                               &
            modulo(urb_dc_start + Time % Get_Time() / 3600.0, 24.0),         &
            urb_dc_sig, q_gr / a_plan, q_vol / a_plan, q_rx / a_plan,         &
            e_ex / a_plan, t_min, t_max, q_ns / a_plan, d_min
      close(fu)
    end if
  end if

  ! Sponge layer: temperature held at the initial profile
  do c = 1, Grid % n_cells
    if(Grid % zc(c) > Flow % buoy_cutoff_z) then
      t % n (c) = User_Mod_Urban_T_Init(Grid % zc(c))
      t % o (c) = t % n(c)
      t % oo(c) = t % n(c)
    end if
  end do

  end subroutine

!==============================================================================!
  real function User_Mod_Urban_U_Vent(Flow, c)
!------------------------------------------------------------------------------!
!   Ventilation loss of a heated building per wall area as a U [W/m^2K]:       !
!   rho c_p ACH/3600 times the building volume per wall area, b/4.            !
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  type(Field_Type) :: Flow
  integer          :: c
!==============================================================================!

  User_Mod_Urban_U_Vent = Flow % density(c) * Flow % capacity(c)             &
                        * urb_ht_ach / 3600.0 * 0.25 * urb_cn_b

  end function

!==============================================================================!
  real function User_Mod_Urban_Transfer(Flow, z1, dt, u1)
!------------------------------------------------------------------------------!
!   Transfer velocity C_h |U_1| [m/s] of the night law (see Types.f90):        !
!   neutral C_h from the log law with z_0 = z_0h = URB_NIGHT_Z0, reduced in    !
!   stable stratification (dt = T_1 - T_s > 0) with the long-tail function    !
!   f = 1 / (1 + 10 Ri) (Louis-type, avoids a full decoupling at weak wind).  !
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  type(Field_Type) :: Flow
  real             :: z1, dt, u1
!-----------------------------------[Locals]-----------------------------------!
  real :: u, c_hn, ri
!==============================================================================!

  u    = max(u1, urb_nt_umin)
  c_hn = (0.41 / log(max(z1, 1.01 * urb_nt_z0) / urb_nt_z0))**2
  ri   = 9.81 * Flow % beta * z1 * dt / u**2
  if(ri > 0.0) c_hn = c_hn / (1.0 + 10.0 * ri)
  User_Mod_Urban_Transfer = c_hn * u

  end function

!==============================================================================!
  real function User_Mod_Urban_Q_Night(Flow, s, ts)
!------------------------------------------------------------------------------!
!   Heat flux [W/m^2] into the fluid of the boundary face s with the night    !
!   law, surface temperature ts: q = rho c_p C_h |U_1| (T_s - T_1), with T_1,  !
!   the tangential |U_1| and the wall distance of the first cell.              !
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  type(Field_Type), target :: Flow
  integer                  :: s
  real                     :: ts
!-----------------------------------[Locals]-----------------------------------!
  type(Grid_Type), pointer :: Grid
  integer                  :: c1
  real                     :: nx, ny, nz, un, ut, t1
!==============================================================================!

  Grid => Flow % pnt_grid
  c1 = Grid % faces_c(1,s)
  nx = Grid % sx(s) / Grid % s(s)
  ny = Grid % sy(s) / Grid % s(s)
  nz = Grid % sz(s) / Grid % s(s)
  un = Flow % u % n(c1) * nx + Flow % v % n(c1) * ny + Flow % w % n(c1) * nz
  ut = sqrt(max(0.0, Flow % u % n(c1)**2 + Flow % v % n(c1)**2             &
                   + Flow % w % n(c1)**2 - un**2))
  t1 = Flow % t % n(c1)
  User_Mod_Urban_Q_Night = Flow % density(c1) * Flow % capacity(c1)          &
      * User_Mod_Urban_Transfer(Flow, Grid % wall_dist(c1), t1 - ts, ut)    &
      * (ts - t1)

  end function

!==============================================================================!
  real function User_Mod_Urban_T_Init(z)
!------------------------------------------------------------------------------!
!   Initial temperature profile                                                !
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  real :: z
!==============================================================================!

  User_Mod_Urban_T_Init = urb_t0                                              &
      + urb_gamma_below * min(max(z, 0.0), urb_z_inv)                        &
      + urb_gamma       * max(0.0, min(z, urb_z_inv_top) - urb_z_inv)        &
      + urb_gamma_above * max(0.0, z - urb_z_inv_top)
  if(urb_gi_h > 0.0) User_Mod_Urban_T_Init = User_Mod_Urban_T_Init          &
      - urb_gi_dt * max(0.0, 1.0 - max(z, 0.0) / urb_gi_h)

  end function

!==============================================================================!
  subroutine User_Mod_Urban_W_Face(Grid, vflux, wf)
!------------------------------------------------------------------------------!
!   Vertical velocity of the cells reconstructed from the volume fluxes of     !
!   their faces (the fluxes of the pressure-velocity coupling, Rhie-Chow with  !
!   Gu and Choi corrections, which transport T and the scalars):               !
!                                                                              !
!     w_c = 1/V  sum over faces of  F_out (z_f - z_c)                          !
!                                                                              !
!   exact for any divergence-free field linear in the cell.  The cell-centred  !
!   w of the momentum equation may carry an odd-even (checkerboard) mode in    !
!   strong stratification which the face fluxes do not see.  Correct in the   !
!   cells inside the domain (buffer cells miss some faces).                    !
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  type(Grid_Type) :: Grid
  real            :: vflux(:)
  real            :: wf(-Grid % n_bnd_cells:Grid % n_cells)
!-----------------------------------[Locals]-----------------------------------!
  integer :: s, c1, c2
!==============================================================================!

  wf(:) = 0.0
  do s = 1, Grid % n_faces
    c1 = Grid % faces_c(1,s)
    c2 = Grid % faces_c(2,s)
    ! Flux from c1 to c2; z of the face is the same seen from both cells
    ! (periodicity is in x and y only)
    wf(c1) = wf(c1) + vflux(s) * (Grid % zf(s) - Grid % zc(c1))
    if(c2 > 0)  &
      wf(c2) = wf(c2) - vflux(s) * (Grid % zf(s) - Grid % zc(c2))
  end do
  do c1 = 1, Grid % n_cells
    wf(c1) = wf(c1) / Grid % vol(c1)
  end do

  end subroutine
