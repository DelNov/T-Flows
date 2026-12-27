!==============================================================================!
  subroutine User_Mod_Source(Flow, phi, a_matrix, b_vector)
!------------------------------------------------------------------------------!
!   Traffic emissions as passive scalars (numerical tracers, arbitrary         !
!   units), switched on at URB_RELEASE_TIME.  All sources are volume sources   !
!   over the carriageway, from the ground to URB_ROAD_HEIGHT (initial mixing   !
!   by the vehicles), with the same emission per unit carriageway area         !
!   URB_ROAD_EMISSION [units/(m^2 s)]:                                         !
!     C_01: all carriageways, URB_ROAD_WIDTH wide, centred in all streets      !
!           (street centres at multiples of URB_PITCH in x and in y;           !
!           intersections counted once)                                        !
!     C_02, C_03: the part of the carriageways inside URB_BOX_02, URB_BOX_03   !
!           (xmin xmax ymin ymax; may cross the periodic boundaries)           !
!   The emission in a cell is proportional to the volume of the cell inside    !
!   the source (cells are assumed aligned with the axes, as in the hexahedral  !
!   city meshes), so that the source geometry does not depend on the mesh.     !
!   The equation for scalars is multiplied by density, hence the density.      !
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  type(Field_Type), target :: Flow
  type(Var_Type),   target :: phi
  type(Matrix_Type)        :: a_matrix
  real, dimension(:)       :: b_vector
!----------------------------------[Locals]------------------------------------!
  type(Grid_Type), pointer :: Grid
  integer                  :: c, sc
  real                     :: rc, cw, cr, u_c, ts_w, ts_r
!==============================================================================!

  ! Take aliases
  Grid => Flow % pnt_grid

  call User_Mod_Urban_Setup(Flow)

  !-------------------------------------------------------------!
  !   Canopy model: heat of the building walls (uniform in the  !
  !   canopy) and of the roofs (in [H - d, H]), per volume      !
  !   [W/m^3] times the volume of the cell in the layer, with   !
  !   the diurnal cycle times the signal s(t) (set in           !
  !   Beginning_Of_Time_Step); relaxation towards T_init        !
  !-------------------------------------------------------------!
  if(phi % name .eq. 'T') then
    if(urb_canopy) then
      do c = Cells_In_Domain()
        b_vector(c) = b_vector(c)                                      &
                    + (  (  urb_dc_sig   * urb_cn_qv_w                 &
                          + urb_dc_sig_g * urb_cn_qv_g) * urb_cn_fz(c) &
                       + urb_dc_sig * urb_cn_qv_r * urb_cn_fr(c) )     &
                    * Grid % vol(c)
      end do
    end if
    if(urb_rx_tau > 0.0) then
      do c = Cells_In_Domain()
        if(Grid % zc(c) > Flow % buoy_cutoff_z) cycle
        rc = Flow % density(c) * Flow % capacity(c) * Grid % vol(c)       &
           / urb_rx_tau
        a_matrix % val(a_matrix % dia(c)) = a_matrix % val(a_matrix % dia(c)) &
                                          + rc
        b_vector(c) = b_vector(c) + rc * User_Mod_Urban_T_Init(Grid % zc(c))
      end do
    end if
    ! Night law with the surface temperature, canopy walls and roofs:
    ! implicit sink rho c_p C_h |U| A (T_s - T) per volume, A the wall and
    ! roof areas per volume (same weights as the daytime heat sources)
    if(urb_canopy .and. urb_nt_on) then
      do c = Cells_In_Domain()
        if(urb_cn_fz(c) <= 0.0 .and. urb_cn_fr(c) <= 0.0) cycle
        u_c = sqrt(Flow % u % n(c)**2 + Flow % v % n(c)**2 + Flow % w % n(c)**2)
        rc = Flow % density(c) * Flow % capacity(c) * Grid % vol(c)
        ts_w = urb_nt_t0c(c) - urb_nt_dd_w
        ts_r = urb_nt_t0c(c) - urb_nt_dd
        cw = rc * 4.0 * urb_cn_lf / urb_cn_h * urb_cn_fz(c)                &
           * User_Mod_Urban_Transfer(Flow, urb_nt_z1,                    &
                                     Flow % t % n(c) - ts_w, u_c)
        cr = rc * urb_cn_lp / urb_cn_roof_d * urb_cn_fr(c)                 &
           * User_Mod_Urban_Transfer(Flow, urb_nt_z1,                    &
                                     Flow % t % n(c) - ts_r, u_c)
        a_matrix % val(a_matrix % dia(c)) = a_matrix % val(a_matrix % dia(c)) &
                                          + cw + cr
        b_vector(c) = b_vector(c) + cw * ts_w + cr * ts_r
      end do
    end if
    ! Heating of the buildings, canopy: implicit volume source
    if(urb_canopy .and. urb_ht .and. Time % Get_Time() >= urb_ht_t0) then
      do c = Cells_In_Domain()
        if(urb_cn_fz(c) <= 0.0 .and. urb_cn_fr(c) <= 0.0) cycle
        cw = Grid % vol(c) * (                                             &
             4.0 * urb_cn_lf / urb_cn_h * urb_cn_fz(c)                       &
           * (urb_ht_uw + User_Mod_Urban_U_Vent(Flow, c))                    &
           + urb_cn_lp / urb_cn_roof_d * urb_cn_fr(c) * urb_ht_ur )
        a_matrix % val(a_matrix % dia(c)) = a_matrix % val(a_matrix % dia(c)) &
                                          + cw
        b_vector(c) = b_vector(c) + cw * urb_ht_tin
      end do
    end if
    ! Night sink (cells and 1/tau chosen in Beginning_Of_Time_Step)
    if(urb_ns .and. allocated(urb_ns_f)) then
      do c = Cells_In_Domain()
        if(urb_ns_f(c) <= 0.0) cycle
        rc = Flow % density(c) * Flow % capacity(c) * Grid % vol(c)       &
           * urb_ns_f(c)
        a_matrix % val(a_matrix % dia(c)) = a_matrix % val(a_matrix % dia(c)) &
                                          + rc
        b_vector(c) = b_vector(c) + rc * User_Mod_Urban_T_Init(Grid % zc(c))
      end do
    end if
    return
  end if

  if(Flow % n_scalars < 1) return

  if(.not. User_Mod_Urban_Source_On(Flow)) return

  sc = 0
  do c = 1, min(Flow % n_scalars, N_URB_SC)
    if(phi % name .eq. Flow % scalar(c) % name) sc = c
  end do
  if(sc .eq. 0) return

  ! Emission density [units/(m^3 s)] times the volume of the cell in the source
  do c = Cells_In_Domain()
    b_vector(c) = b_vector(c) + Flow % density(c)                   &
                * urb_q_road / urb_road_h * urb_w(c, sc)
  end do

  end subroutine

!==============================================================================!
  logical function User_Mod_Urban_Source_On(Flow)
!------------------------------------------------------------------------------!
!   Sources are on in the time steps which end after the release time.        !
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  type(Field_Type) :: Flow
!==============================================================================!

  User_Mod_Urban_Source_On = Time % Get_Time() > urb_t_rel + 0.5 * Flow % dt

  end function

!==============================================================================!
  real function User_Mod_Urban_Rate(Flow, sc)
!------------------------------------------------------------------------------!
!   Total emission rate of scalar sc when the sources are on [units/s]         !
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  type(Field_Type) :: Flow
  integer          :: sc
!==============================================================================!

  User_Mod_Urban_Rate = urb_rate(sc)

  end function

!==============================================================================!
  real function User_Mod_Urban_Overlap(a, b, lo, hi, per)
!------------------------------------------------------------------------------!
!   Length of [a, b] inside [lo, hi], also with [lo, hi] shifted by +- per     !
!   (periodic direction; per <= 0 for none)                                    !
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  real :: a, b, lo, hi, per
!-----------------------------------[Locals]-----------------------------------!
  integer :: k
  real    :: s
!==============================================================================!

  User_Mod_Urban_Overlap = 0.0
  do k = -1, 1
    if(per <= 0.0 .and. k .ne. 0) cycle
    s = k * per
    User_Mod_Urban_Overlap = User_Mod_Urban_Overlap  &
                           + max(0.0, min(b, hi + s) - max(a, lo + s))
  end do

  end function

!==============================================================================!
  real function User_Mod_Urban_Road_Cover(a, b, o, l)
!------------------------------------------------------------------------------!
!   Fraction of [a, b] inside the carriageways, with centres at o + k pitch    !
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  real :: a, b, o, l
!-----------------------------------[Locals]-----------------------------------!
  integer :: k
  real    :: half
!==============================================================================!

  half = 0.5 * urb_road_w
  User_Mod_Urban_Road_Cover = 0.0
  do k = 0, nint(l / urb_pitch)
    User_Mod_Urban_Road_Cover = User_Mod_Urban_Road_Cover                   &
      + User_Mod_Urban_Overlap(a, b, o + k * urb_pitch - half,              &
                               o + k * urb_pitch + half, -1.0)
  end do
  User_Mod_Urban_Road_Cover = min(1.0, User_Mod_Urban_Road_Cover / (b - a))

  end function

!==============================================================================!
  real function User_Mod_Urban_Taller(z)
!------------------------------------------------------------------------------!
!   Integral from 0 to z of the part of the buildings taller than z', for      !
!   heights uniform in [urb_cn_h_min, urb_cn_h_max] (P = 1 below h_min,        !
!   linear to 0 at h_max); for z >= h_max it is the mean height                !
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  real :: z
!-----------------------------------[Locals]-----------------------------------!
  real :: dh, zz
!==============================================================================!

  dh = urb_cn_h_max - urb_cn_h_min
  zz = min(max(z, urb_cn_h_min), urb_cn_h_max) - urb_cn_h_min
  User_Mod_Urban_Taller = min(z, urb_cn_h_min) + zz - 0.5 * zz**2 / dh

  end function

!==============================================================================!
  subroutine User_Mod_Urban_Setup(Flow)
!------------------------------------------------------------------------------!
!   Reads the parameters of the case from the control file, computes the       !
!   volumes of the cells inside the sources, prints a check.                   !
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  type(Field_Type), target :: Flow
!----------------------------------[Locals]------------------------------------!
  type(Grid_Type), pointer :: Grid
  integer                  :: c, i, k, n, sc, n_cells_src(N_URB_SC)
  real                     :: x0, x1, y0, y1, z0, z1, fx, fy, fz
  real                     :: xmin, xmax, ymin, ymax, lx, ly, def(4)
  real                     :: xa, xb, ya, yb
  character(SL)            :: answer
!==============================================================================!

  if(urb_ready) return

  ! Take aliases
  Grid => Flow % pnt_grid

  call Control % Read_Real_Item('URB_T0',          0.0,  urb_t0,      .true.)
  call Control % Read_Real_Item('URB_Z_INV',     100.0,  urb_z_inv,   .true.)
  call Control % Read_Real_Item('URB_GAMMA_BELOW', 0.0, urb_gamma_below,  &
                                .true.)
  call Control % Read_Real_Item('URB_GAMMA',     0.0198, urb_gamma,   .true.)
  call Control % Read_Real_Item('URB_Z_INV_TOP', 400.0,  urb_z_inv_top, .true.)
  call Control % Read_Real_Item('URB_GROUND_INV_DT', 0.0, urb_gi_dt, .true.)
  call Control % Read_Real_Item('URB_GROUND_INV_H',  0.0, urb_gi_h,  .true.)
  call Control % Read_Real_Item('URB_GAMMA_ABOVE', 0.0033, urb_gamma_above,  &
                                .true.)
  call Control % Read_Real_Item('URB_NOISE',       0.1,  urb_noise,   .true.)
  call Control % Read_Real_Item('URB_Z_NOISE',    50.0,  urb_z_noise, .true.)
  call Control % Read_Real_Item('URB_Q_WALLS',    15.0,  urb_q_walls, .true.)
  call Control % Read_Real_Item('URB_Q_ROOFS',    20.0,  urb_q_roofs, .true.)

  ! Diurnal cycle and relaxation (see Types.f90)
  call Control % Read_Char_Item('URB_DIURNAL_CYCLE', 'no', answer, .true.)
  call String % To_Upper_Case(answer)
  urb_dc = answer .eq. 'YES'
  call Control % Read_Real_Item('URB_START_HOUR',   8.0, urb_dc_start, .true.)
  call Control % Read_Real_Item('URB_SUNRISE',      8.0, urb_dc_rise,  .true.)
  call Control % Read_Real_Item('URB_SUNSET',      16.0, urb_dc_set,   .true.)
  call Control % Read_Real_Item('URB_NIGHT_FACTOR',                        &
              -(urb_dc_set - urb_dc_rise) / (24.0 - urb_dc_set + urb_dc_rise),  &
                                urb_dc_night, .true.)
  call Control % Read_Real_Item('URB_NIGHT_FACTOR_GROUND', urb_dc_night,   &
                                urb_dc_night_g, .true.)
  call Control % Read_Real_Item('URB_DIURNAL_OUTPUT_INTERVAL', 60.0,      &
                                urb_dc_int, .true.)
  call Control % Read_Real_Item('URB_RELAX_TAU',   -1.0, urb_rx_tau,   .true.)
  call Control % Read_Char_Item('URB_NIGHT_SURFACE_T', 'no', answer, .true.)
  call String % To_Upper_Case(answer)
  urb_nt = answer .eq. 'YES' .and. urb_dc
  urb_nt_on = .false.
  call Control % Read_Real_Item('URB_NIGHT_DT_SURFACE',  5.0, urb_nt_dts,  .true.)
  call Control % Read_Real_Item('URB_NIGHT_RAMP',     3600.0, urb_nt_ramp, .true.)
  call Control % Read_Real_Item('URB_NIGHT_WALL_FACTOR', 0.5, urb_nt_fw,   .true.)
  call Control % Read_Real_Item('URB_NIGHT_Z0',          0.1, urb_nt_z0,   .true.)
  call Control % Read_Real_Item('URB_NIGHT_Z1',          2.5, urb_nt_z1,   .true.)
  call Control % Read_Real_Item('URB_NIGHT_U_MIN',       0.1, urb_nt_umin, .true.)
  urb_nt_dd = 0.0;  urb_nt_dd_w = 0.0
  call Control % Read_Char_Item('URB_HEATING', 'no', answer, .true.)
  call String % To_Upper_Case(answer)
  urb_ht = answer .eq. 'YES'
  call Control % Read_Real_Item('URB_HEAT_T_IN',   20.0, urb_ht_tin, .true.)
  call Control % Read_Real_Item('URB_HEAT_U_WALLS', 1.9, urb_ht_uw,  .true.)
  call Control % Read_Real_Item('URB_HEAT_U_ROOFS', 0.8, urb_ht_ur,  .true.)
  call Control % Read_Real_Item('URB_HEAT_ACH',     0.5, urb_ht_ach, .true.)
  call Control % Read_Real_Item('URB_HEAT_START',   0.0, urb_ht_t0,  .true.)
  call Control % Read_Char_Item('URB_NIGHT_SINK', 'no', answer, .true.)
  call String % To_Upper_Case(answer)
  urb_ns = answer .eq. 'YES' .and. urb_dc
  call Control % Read_Real_Item('URB_NIGHT_SINK_TAU_MIN', 600.0,           &
                                urb_ns_tau_min, .true.)
  urb_ns_tau = HUGE
  urb_dc_sig   = 1.0
  urb_dc_sig_g = 1.0
  call Control % Read_Real_Item('URB_Z0_ROOFS',    0.0,  urb_z0_roofs, .true.)
  call Control % Read_Real_Item('URB_RELEASE_TIME', 900.0, urb_t_rel, .true.)
  call Control % Read_Real_Item('URB_ROAD_EMISSION', 1.0e-3, urb_q_road,  &
                                .true.)
  call Control % Read_Real_Item('URB_ROAD_WIDTH', 10.0,  urb_road_w,  .true.)
  call Control % Read_Real_Item('URB_ROAD_HEIGHT', 2.0,  urb_road_h,  .true.)
  call Control % Read_Real_Item('URB_PITCH',      40.0,  urb_pitch,   .true.)
  call Control % Read_Real_Item('URB_PROFILE_INTERVAL', 5.0, urb_prof_int,  &
                                .true.)

  ! Canopy (porosity) model of the buildings on a flat mesh
  call Control % Read_Char_Item('URB_CANOPY_MODEL', 'no', answer, .true.)
  call String % To_Upper_Case(answer)
  urb_canopy = answer .eq. 'YES'
  call Control % Read_Real_Item('URB_CANOPY_HEIGHT',   20.0, urb_cn_h,  .true.)
  call Control % Read_Real_Item('URB_BUILDING_SIDE',   20.0, urb_cn_b,  .true.)
  call Control % Read_Real_Item('URB_CANOPY_CD',        1.2, urb_cn_cd, .true.)
  call Control % Read_Real_Item('URB_CANOPY_CD_W',      0.0, urb_cn_cd_w,  &
                                .true.)
  call Control % Read_Real_Item('URB_CANOPY_CD_TOP',   -1.0, urb_cn_cd_top, &
                                .true.)
  call Control % Read_Real_Item('URB_CANOPY_ROOF_DEPTH', urb_cn_h,         &
                                urb_cn_roof_d, .true.)
  call Control % Read_Real_Item('URB_CANOPY_H_MIN',    -1.0, urb_cn_h_min, &
                                .true.)
  call Control % Read_Real_Item('URB_CANOPY_H_MAX',    -1.0, urb_cn_h_max, &
                                .true.)
  if(urb_cn_h_max > urb_cn_h_min .and. urb_cn_h_min >= 0.0) then
    urb_cn_roof_d = urb_cn_h_max - urb_cn_h_min
    if(abs(0.5 * (urb_cn_h_min + urb_cn_h_max) - urb_cn_h) > 1.0e-3) then
      if(First_Proc()) print '(a)', ' # WARNING: URB_CANOPY_HEIGHT is not' //  &
                                    ' the mean of URB_CANOPY_H_MIN and _MAX'
    end if
  end if
  call Control % Read_Char_Item('URB_CANOPY_GROUND_VOLUME', 'yes', answer,  &
                                .true.)
  call String % To_Upper_Case(answer)
  urb_cn_gr_vol = answer .eq. 'YES'
  call Control % Read_Real_Item('URB_Q_GROUND',        15.0, urb_q_ground,  &
                                .true.)
  def = (/195.0, 205.0,   0.0, 400.0/)
  call Control % Read_Real_Vector('URB_BOX_02', 4, def, urb_box(:,2), .true.)
  def = (/ -5.0,   5.0,   0.0, 400.0/)
  call Control % Read_Real_Vector('URB_BOX_03', 4, def, urb_box(:,3), .true.)

  ! Horizontal extent of the domain (periods)
  xmax = maxval(Grid % xn(1:Grid % n_nodes));  call Global % Max_Real(xmax)
  xmin = minval(Grid % xn(1:Grid % n_nodes));  call Global % Min_Real(xmin)
  ymax = maxval(Grid % yn(1:Grid % n_nodes));  call Global % Max_Real(ymax)
  ymin = minval(Grid % yn(1:Grid % n_nodes));  call Global % Min_Real(ymin)
  lx = xmax - xmin
  ly = ymax - ymin

  !-----------------------------------------------------------!
  !   Volume of each cell inside the carriageways (C_01) and  !
  !   inside the carriageways and the boxes (C_02, C_03)      !
  !-----------------------------------------------------------!
  allocate(urb_w(-Grid % n_bnd_cells:Grid % n_cells, N_URB_SC))
  urb_w(:,:)     = 0.0
  n_cells_src(:) = 0
  do c = Cells_In_Domain()

    ! Extent of the cell
    x0 =  HUGE;  x1 = -HUGE;  y0 =  HUGE;  y1 = -HUGE;  z0 =  HUGE;  z1 = -HUGE
    do i = 1, abs(Grid % cells_n_nodes(c))
      n  = Grid % cells_n(i, c)
      x0 = min(x0, Grid % xn(n));  x1 = max(x1, Grid % xn(n))
      y0 = min(y0, Grid % yn(n));  y1 = max(y1, Grid % yn(n))
      z0 = min(z0, Grid % zn(n));  z1 = max(z1, Grid % zn(n))
    end do
    fz = max(0.0, min(z1, urb_road_h) - max(z0, 0.0)) / (z1 - z0)
    if(fz <= 0.0) cycle

    ! Fractions of the cell in the carriageways along y (x = k pitch) and
    ! along x (y = k pitch), union of the two
    fx = User_Mod_Urban_Road_Cover(x0, x1, xmin, lx)
    fy = User_Mod_Urban_Road_Cover(y0, y1, ymin, ly)
    urb_w(c, 1) = Grid % vol(c) * fz * (fx + fy - fx * fy)

    ! Boxes: carriageways (both directions) in the part of the cell inside
    ! the box, also with the box shifted by a period
    do sc = 2, N_URB_SC
      do i = -1, 1
        do k = -1, 1
          xa = max(x0, urb_box(1,sc) + i * lx)
          xb = min(x1, urb_box(2,sc) + i * lx)
          ya = max(y0, urb_box(3,sc) + k * ly)
          yb = min(y1, urb_box(4,sc) + k * ly)
          if(xb <= xa .or. yb <= ya) cycle
          fx = User_Mod_Urban_Road_Cover(xa, xb, xmin, lx)
          fy = User_Mod_Urban_Road_Cover(ya, yb, ymin, ly)
          urb_w(c, sc) = urb_w(c, sc) + Grid % vol(c) * fz                  &
                       * (xb - xa) / (x1 - x0) * (yb - ya) / (y1 - y0)      &
                       * (fx + fy - fx * fy)
        end do
      end do
    end do

    do sc = 1, N_URB_SC
      if(urb_w(c, sc) > 0.0) n_cells_src(sc) = n_cells_src(sc) + 1
    end do
  end do

  !------------------------------------------------------------!
  !   Canopy model: geometry of the array, equivalent heat      !
  !   sources, part of each cell in the canopy and roof layer   !
  !------------------------------------------------------------!
  if(urb_canopy) then
    urb_cn_lp   = urb_cn_b**2 / urb_pitch**2
    urb_cn_lf   = urb_cn_b * urb_cn_h / urb_pitch**2
    urb_cn_a    = urb_cn_lf / urb_cn_h
    ! wall area per plan area is 4 lambda_f, spread over H
    urb_cn_qv_w = urb_q_walls * 4.0 * urb_cn_lf / urb_cn_h
    ! roof area per plan area is lambda_p, spread over the roof depth
    urb_cn_qv_r = urb_q_roofs * urb_cn_lp / urb_cn_roof_d
    ! streets (ground without the footprints), spread over H, if asked;
    ! the ground boundary condition must then have q = 0
    urb_cn_qv_g = 0.0
    if(urb_cn_gr_vol) urb_cn_qv_g = urb_q_ground * (1.0 - urb_cn_lp) / urb_cn_h
    allocate(urb_cn_fz(-Grid % n_bnd_cells:Grid % n_cells))
    allocate(urb_cn_fr(-Grid % n_bnd_cells:Grid % n_cells))
    urb_cn_fz(:) = 0.0
    urb_cn_fr(:) = 0.0
    do c = Cells_In_Domain()
      z0 =  HUGE;  z1 = -HUGE
      do i = 1, abs(Grid % cells_n_nodes(c))
        n  = Grid % cells_n(i, c)
        z0 = min(z0, Grid % zn(n));  z1 = max(z1, Grid % zn(n))
      end do
      if(urb_cn_h_max > urb_cn_h_min .and. urb_cn_h_min >= 0.0) then
        ! Heights uniform in [h_min, h_max]: the part of the buildings
        ! taller than z, averaged over the cell (its integral up to H_max
        ! is the mean height urb_cn_h, so lambda_f and the totals stay);
        ! roofs uniform in [h_min, h_max] (urb_cn_roof_d = h_max - h_min)
        urb_cn_fz(c) = (  User_Mod_Urban_Taller(max(z1, 0.0))              &
                        - User_Mod_Urban_Taller(max(z0, 0.0))) / (z1 - z0)
        urb_cn_fr(c) = max(0.0, min(z1, urb_cn_h_max)                      &
                     - max(z0, urb_cn_h_min)) / (z1 - z0)
      else
        urb_cn_fz(c) = max(0.0, min(z1, urb_cn_h) - max(z0, 0.0)) / (z1 - z0)
        urb_cn_fr(c) = max(0.0, min(z1, urb_cn_h)                          &
                     - max(z0, urb_cn_h - urb_cn_roof_d)) / (z1 - z0)
      end if
    end do
  end if

  do sc = 1, N_URB_SC
    urb_rate(sc) = 0.0
    do c = Cells_In_Domain()
      urb_rate(sc) = urb_rate(sc) + urb_w(c, sc)
    end do
    call Global % Sum_Real(urb_rate(sc))
    call Global % Sum_Int (n_cells_src(sc))
    ! source volume / height = carriageway area; times emission per area
    urb_rate(sc) = urb_rate(sc) / urb_road_h * urb_q_road
  end do

  if(First_Proc()) then
    print '(a)',          ' #================================================'
    print '(a)',          ' # Idealised city under a winter inversion'
    print '(a,3f10.4)',   ' # T0 [C], z_inv [m], gamma [K/m]:   ',  &
                          urb_t0, urb_z_inv, urb_gamma
    print '(a,f10.4)',    ' # gamma below the inversion [K/m]:  ', urb_gamma_below
    print '(a,2f10.4)',   ' # top of inversion [m], gamma above:', urb_z_inv_top,  &
                          urb_gamma_above
    print '(a,2f10.4)',   ' # Initial noise [K], below z [m]:   ', urb_noise,  &
                          urb_z_noise
    print '(a,2f10.4)',   ' # Heat flux walls, roofs [W/m^2]:   ', urb_q_walls,  &
                          urb_q_roofs
    print '(a,f10.4)',    ' # Roughness length of roofs [m]:    ', urb_z0_roofs
    print '(a,f10.2)',    ' # Release time of the scalars [s]:  ', urb_t_rel
    print '(a,es12.4,a,2f8.2)',                                              &
                          ' # Emission per carriageway area:', urb_q_road,   &
                          '   width, height [m]:', urb_road_w, urb_road_h
    print '(a,2f10.2)',   ' # Domain periods in x and y [m]:    ', lx, ly
    do sc = 1, N_URB_SC
      if(sc > 1) print '(a,i2.2,a,4f9.2)', ' # C_', sc, ' box:', urb_box(:,sc)
      print '(a,i2.2,a,i9,a,es12.4,a,es12.4)', ' # C_', sc,                 &
            ' cells:', n_cells_src(sc), '  carriageway area [m^2]:',         &
            urb_rate(sc) / urb_q_road, '  rate [units/s]:', urb_rate(sc)
    end do
    if(urb_dc) then
      print '(a,3f8.2)',  ' # Diurnal cycle: start, sunrise, sunset [h]:',  &
                          urb_dc_start, urb_dc_rise, urb_dc_set
      print '(a,f8.4)',   ' #   night factor:                   ', urb_dc_night
      print '(a,f8.4)',   ' #   night factor of the ground:     ', urb_dc_night_g
    end if
    if(urb_rx_tau > 0.0)  &
      print '(a,f10.1)',  ' # Relaxation to T_init, tau [s]:  ', urb_rx_tau
    if(urb_ns)  &
      print '(a,f10.1)',  ' # Night sink to T_init by sunrise (only T > T_init), tau_min [s]:',  &
                          urb_ns_tau_min
    if(urb_canopy) then
      print '(a)',        ' # Canopy model of the buildings (flat mesh):'
      print '(a,3f10.4)', ' #   H, building side, pitch [m]:    ',  &
                          urb_cn_h, urb_cn_b, urb_pitch
      print '(a,2f10.4)', ' #   lambda_p, lambda_f:             ',  &
                          urb_cn_lp, urb_cn_lf
      print '(a,3f10.4)', ' #   C_d (u,v), C_d (w), a [1/m]:    ',  &
                          urb_cn_cd, urb_cn_cd_w, urb_cn_a
      print '(a,3f10.4)', ' #   walls, roofs, ground [W/m^3]:   ',  &
                          urb_cn_qv_w, urb_cn_qv_r, urb_cn_qv_g
      print '(a,f10.4)',  ' #   roof heat in the top [m]:       ', urb_cn_roof_d
      if(urb_cn_h_max > urb_cn_h_min .and. urb_cn_h_min >= 0.0)  &
        print '(a,2f10.4)', ' #   heights uniform in [m]:        ',  &
                            urb_cn_h_min, urb_cn_h_max
      print '(a,4f10.4)', ' #   walls, roofs, ground, sum [W/m^2 plan]:',  &
                          urb_cn_qv_w * urb_cn_h,                     &
                          urb_cn_qv_r * urb_cn_roof_d,                &
                          urb_cn_qv_g * urb_cn_h,                     &
                          (urb_cn_qv_w + urb_cn_qv_g) * urb_cn_h      &
                          + urb_cn_qv_r * urb_cn_roof_d
      if(urb_cn_gr_vol) then
        print '(a)',      ' #   ground heat in the layer: q = 0 on the ground!'
      else
        print '(a,f10.4)',' #   ground flux to prescribe [W/m^2]:', &
                          urb_q_ground * (1.0 - urb_cn_lp)
      end if
    end if
    print '(a)',          ' #================================================'
  end if

  urb_ready = .true.

  end subroutine
