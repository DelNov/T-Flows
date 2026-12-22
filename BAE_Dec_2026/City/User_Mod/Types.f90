!==============================================================================!
!   Introduce new types to be used with User_Mod                               !
!==============================================================================!

  !------------------------------------------------------------------!
  !   Idealised city under a winter inversion                        !
  !   (Beginning_Of_Time_Step.f90, Source.f90, End_Of_Time_Step.f90, !
  !    Profiles.f90)                                                 !
  !------------------------------------------------------------------!
  ! Initial (potential) temperature: T0 below Z_INV, gamma up to Z_INV_TOP,
  ! gamma_above higher up
  logical            :: urb_ready = .false.
  real               :: urb_t0         ! mixed-layer temperature [deg C]
  real               :: urb_z_inv      ! initial inversion base [m]
  real               :: urb_gamma      ! d(theta)/dz above it [K/m]
  real               :: urb_z_inv_top  ! top of the inversion layer [m]
  real               :: urb_gamma_above! d(theta)/dz above the inversion [K/m]
  real               :: urb_noise      ! amplitude of the initial T noise [K]
  real               :: urb_z_noise    ! noise below this height [m]
  real               :: urb_q_walls    ! heat flux of walls [W/m^2]
  real               :: urb_q_roofs    ! heat flux of roofs [W/m^2]
  real               :: urb_z0_roofs   ! roughness length of roofs [m]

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
