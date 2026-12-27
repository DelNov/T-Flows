!==============================================================================!
!   Introduce new types to be used with User_Mod                               !
!==============================================================================!

  !------------------------------------------------------------------!
  !   Idealised city under a winter inversion                        !
  !   (Beginning_Of_Time_Step.f90, Source.f90, End_Of_Time_Step.f90, !
  !    Profiles.f90)                                                 !
  !------------------------------------------------------------------!
  ! Initial (potential) temperature: T0 at the ground, gamma_below up to Z_INV,
  ! gamma up to Z_INV_TOP,
  ! gamma_above higher up
  logical            :: urb_ready = .false.
  real               :: urb_t0         ! mixed-layer temperature [deg C]
  real               :: urb_z_inv      ! initial inversion base [m]
  real               :: urb_gamma      ! d(theta)/dz above it [K/m]
  real               :: urb_gamma_below! d(theta)/dz below Z_INV [K/m] (0: mixed)
  real               :: urb_z_inv_top  ! top of the inversion layer [m]
  real               :: urb_gamma_above! d(theta)/dz above the inversion [K/m]
  ! Ground inversion added to the initial profile (2026-12-27): T lower by
  ! urb_gi_dt at the ground, linearly to zero at urb_gi_h (cold air of the
  ! basin already present at the start of the night)
  real               :: urb_gi_dt = 0.0 ! [K]
  real               :: urb_gi_h  = 0.0 ! [m]
  real               :: urb_noise      ! amplitude of the initial T noise [K]
  real               :: urb_z_noise    ! noise below this height [m]
  real               :: urb_q_walls    ! heat flux of walls [W/m^2]
  real               :: urb_q_roofs    ! heat flux of roofs [W/m^2]
  real               :: urb_z0_roofs   ! roughness length of roofs [m]

  ! Diurnal cycle (URB_DIURNAL_CYCLE yes): all prescribed heat sources
  ! (ground, walls, roofs; for the canopy model their volume equivalents)
  ! are the daytime peak values times the signal s(t):
  !   day   (sunrise <= h < sunset):  s = sin(pi (h - rise) / L_day)
  !   night (otherwise):              s = f_night sin(pi h_n / L_night)
  ! with h_n the hours after sunset, L_night = 24 - L_day, f_night < 0
  ! (net long-wave loss of the surfaces at night).  f_night = -L_day/L_night
  ! makes the daily integral of s zero.
  logical            :: urb_dc         ! diurnal cycle on
  real               :: urb_dc_start   ! local hour at t = 0
  real               :: urb_dc_rise    ! sunrise [h]
  real               :: urb_dc_set     ! sunset [h]
  real               :: urb_dc_night   ! f_night
  real               :: urb_dc_sig     ! current signal s(t)
  ! Ground (streets) may have its own night factor (URB_NIGHT_FACTOR_GROUND,
  ! default URB_NIGHT_FACTOR); e.g. 0 for an urban ground whose sensible heat
  ! flux stays about zero at night (stored and anthropogenic heat)
  real               :: urb_dc_night_g ! f_night of the ground
  real               :: urb_dc_sig_g   ! current signal of the ground
  real               :: urb_dc_int     ! diagnostics every that many s
  ! Relaxation of T towards the initial profile (stands for the long-wave
  ! radiation of the air and the large-scale processes keeping the
  ! inversion):  Q = - rho c_p (T - T_init(z)) / tau, implicit, day and night,
  ! below BUOYANCY_CUTOFF_HEIGHT (sponge above).  tau <= 0: off
  real               :: urb_rx_tau     ! relaxation time [s]
  ! Night sink with a deadline (URB_NIGHT_SINK yes): from sunset to sunrise
  !   dT/dt = - (T - T_init(z)) / max(t_sunrise - t, URB_NIGHT_SINK_TAU_MIN)
  ! only where T > T_init (it never cools below the initial profile), below
  ! BUOYANCY_CUTOFF_HEIGHT, implicit.  The excess over T_init decays linearly
  ! and is zero at sunrise: the morning profile is the initial one.  Cells
  ! are selected at the beginning of the time step (urb_ns_f = 1/tau or 0)
  logical            :: urb_ns         ! night sink on
  real               :: urb_ns_tau_min ! smallest time scale [s]
  real               :: urb_ns_tau     ! current time scale [s]
  real, allocatable  :: urb_ns_f(:)    ! 1/tau in the cells it acts on, else 0

  ! Night with a prescribed SURFACE TEMPERATURE (URB_NIGHT_SURFACE_T yes,
  ! 2026-12-27; a prescribed negative flux cools a decoupled first cell
  ! without limit).  From sunset the surfaces (ground, roofs; walls with
  ! the factor urb_nt_fw) tend to T_s = T_0 - dT_s * min(1, t_n / ramp),
  ! t_n time after sunset, T_0 the T of the first cell of each face at
  ! sunset (canopy: of each cell), so every surface starts in equilibrium
  ! with its own air (the air at the roofs is warmer than at the ground in
  ! a stable profile).  T_0 is not in the backup: a restart in the night
  ! takes it from the restart.  The flux is a bulk law
  !   q = rho c_p C_h |U_1| (T_s - T_1),  C_h = (kappa / ln(z_1/z_0))^2 f(Ri)
  !   Ri = g beta z_1 (T_1 - T_s) / |U_1|^2,  f = 1 / (1 + 10 Ri) (Ri > 0)
  ! with T_1, |U_1| (tangential) and z_1 (wall distance) of the first cell.
  ! Canopy: the same law as an implicit volume sink with the wall and roof
  ! areas per volume and the reference distance urb_nt_z1.
  logical            :: urb_nt         ! night law with surface temperature
  logical            :: urb_nt_on      ! it acts in this time step
  real               :: urb_nt_dts     ! T_ref - T_s at the end of the ramp [K]
  real               :: urb_nt_ramp    ! ramp [s]
  real               :: urb_nt_fw      ! walls: fraction of dT_s
  real               :: urb_nt_z0      ! roughness length of the law [m]
  real               :: urb_nt_z1      ! canopy: distance of the air [m]
  real               :: urb_nt_umin    ! smallest |U_1| [m/s]
  logical            :: urb_nt_set = .false.   ! T_0 stored
  real, allocatable  :: urb_nt_t0f(:)  ! T_0 of the boundary faces
  real, allocatable  :: urb_nt_t0c(:)  ! T_0 of the cells (canopy)
  real               :: urb_nt_dd      ! current T_0 - T_s of ground, roofs
  real               :: urb_nt_dd_w    ! current T_0 - T_s of walls

  ! Heating of the buildings (URB_HEATING yes, 2026-12-27), day and night:
  ! heat loss from the interior at urb_ht_tin through the envelope,
  !   walls (incl. windows): q = (U_w + U_v) (T_in - T_air) per wall area
  !   roofs:                 q =  U_r        (T_in - T_air) per roof area
  ! U_v = rho c_p ACH/3600 * b/4 is the ventilation loss (air changes per
  ! hour ACH, building volume per wall area b/4) released at the walls.
  ! City: added to the flux of the BUILDING_WALLS faces with T_air of the
  ! first cell; canopy: implicit volume source with the wall and roof
  ! areas per volume (same weights as the other canopy heat sources).
  logical            :: urb_ht         ! heating of the buildings on
  real               :: urb_ht_tin     ! interior temperature [deg C]
  real               :: urb_ht_uw      ! U of walls incl. windows [W/m^2K]
  real               :: urb_ht_ur      ! U of roofs [W/m^2K]
  real               :: urb_ht_ach     ! air changes per hour [1/h]
  real               :: urb_ht_t0      ! heating starts at this time [s]

  ! Canopy (porosity) model of the buildings on a flat mesh (Force.f90,
  ! Source.f90): drag and equivalent heat sources below urb_cn_h.  The
  ! buildings are cubes of side urb_cn_b and height urb_cn_h on a square
  ! grid of pitch urb_pitch.  Sources are per unit total volume.
  logical            :: urb_canopy     ! the model is on (URB_CANOPY_MODEL)
  real               :: urb_cn_h       ! building (canopy) height [m]
  real               :: urb_cn_b       ! building side [m]
  real               :: urb_cn_cd      ! drag coefficient, horizontal
  real               :: urb_cn_cd_w    ! drag coefficient, vertical
  real               :: urb_cn_cd_top  ! horizontal C_d at H (linear in z
                                       ! from urb_cn_cd at z = 0); < 0: const
  real               :: urb_cn_roof_d  ! roof heat goes into [H - d, H] [m]
  real               :: urb_cn_h_min   ! with urb_cn_h_max > urb_cn_h_min:
  real               :: urb_cn_h_max   ! heights uniform in [h_min, h_max],
                                       ! drag and wall heat weighted with
                                       ! the part of buildings taller than z,
                                       ! roof heat spread over [h_min, h_max]
  real               :: urb_cn_lp      ! plan area fraction lambda_p
  real               :: urb_cn_lf      ! frontal area index lambda_f
  real               :: urb_cn_a       ! frontal area density [1/m]
  real               :: urb_cn_qv_w    ! walls: heat per volume [W/m^3]
  real               :: urb_cn_qv_r    ! roofs: heat per volume [W/m^3]
  logical            :: urb_cn_gr_vol  ! ground heat also as volume source
  real               :: urb_q_ground   ! heat flux of the streets [W/m^2]
  real               :: urb_cn_qv_g    ! ground: heat per volume [W/m^3]
  real, allocatable  :: urb_cn_fz(:)   ! part of the cell in [0, H]
  real, allocatable  :: urb_cn_fr(:)   ! part of the cell in [H - d, H]

  ! Passive scalars (traffic): volume sources over the carriageways, from
  ! the ground to urb_road_h, emission urb_q_road per carriageway area
  !   1: all carriageways;  2, 3: carriageways inside urb_box(:,sc)
  integer, parameter :: N_URB_SC = 3
  real               :: urb_t_rel      ! release time [s]
  real               :: urb_q_road     ! emission [units/(m^2 s)]
  real               :: urb_road_w     ! carriageway width [m]
  real               :: urb_road_h     ! height of the source [m]
  real               :: urb_pitch      ! distance between street centres [m]
  real               :: urb_box(4, 2:N_URB_SC)  ! xmin xmax ymin ymax
  real, allocatable  :: urb_w(:,:)     ! cell volume inside the source (cell, sc)
  real               :: urb_rate(N_URB_SC)      ! total emission [units/s]

  ! Mass budget: expected mass integrated with the time scheme of C
  logical            :: urb_mass_ready = .false.
  real               :: urb_m_exp(N_URB_SC), urb_m_exp_o(N_URB_SC)
  real               :: urb_m_out(N_URB_SC)

  ! Profiles: bins in z
  real               :: urb_prof_int   ! interval of profiles [s]
  real, allocatable  :: urb_z_edge(:)  ! edges of the profile bins [m]
  integer            :: urb_last_prof = -1

  ! Statistics (Statistics.f90): node levels of the aligned mesh, indices of
  ! the cells in them, phase averages, slices, plume diagnostics
  integer, parameter :: NV_PH = 45     ! quantities in the phase averages
  integer, parameter :: NV_SL =  9     ! quantities in the slices
  integer, parameter :: N_SL_Z = 4     ! number of horizontal slices
  integer, parameter :: N_PL   = 12    ! plume diagnostics per scalar
  logical            :: urb_stat_ready = .false.
  integer            :: urb_nx, urb_ny, urb_nz        ! cells in x, y, z
  integer            :: urb_nyp                       ! cells in a pitch in y
  integer            :: urb_nzp, urb_nzv              ! layers in phase avg., slices
  real, allocatable  :: urb_xl(:), urb_yl(:), urb_zl(:)   ! node levels
  integer, allocatable :: urb_ic(:), urb_jc(:), urb_kc(:) ! cell indices
  real               :: urb_h_can      ! height of the canopy (roofs) [m]
  real               :: urb_z_ped      ! pedestrian height [m]
  integer            :: urb_k_ped      ! layer of the pedestrian height
  integer            :: urb_ph_steps, urb_sl_steps    ! intervals [time steps]
  real               :: urb_ph_zmax, urb_sl_zmax
  real, allocatable  :: urb_ph(:,:,:,:)               ! (NV_PH, nx, nyp, nzp)
  integer            :: urb_ph_n  = 0                 ! samples in the window
  real               :: urb_ph_t0 = 0.0               ! start of the window
  real               :: urb_sl_z(N_SL_Z), urb_sl_x, urb_sl_y
  integer            :: urb_sl_kz(2, N_SL_Z), urb_sl_ix(2), urb_sl_jy(2)
  real               :: urb_sl_wz(2, N_SL_Z), urb_sl_wx(2), urb_sl_wy(2)

  ! Output of the actual (absolute) temperature next to the potential one
  ! (Get_User_Field_For_Saving.f90): the energy equation is solved for the
  ! potential temperature theta (referenced to the ground), and the actual
  ! temperature is T = theta - (g/c_p) z.  Pointers to theta and its
  ! z-gradient, and g/c_p, are set in Beginning_Of_Time_Step.
  real, pointer      :: urb_theta(:)   => null()
  real, pointer      :: urb_theta_z(:) => null()
  real               :: urb_g_cp = 0.0   ! dry adiabatic lapse rate [K/m]
  ! Volume fluxes of the faces (for w reconstructed from them, free of the
  ! odd-even (checkerboard) mode of the cell-centred w; set in
  ! Beginning_Of_Time_Step)
  real, pointer      :: urb_vflux(:) => null()
