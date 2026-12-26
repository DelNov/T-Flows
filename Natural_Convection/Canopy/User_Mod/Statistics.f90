!==============================================================================!
!   Statistics of the idealised city, from User_Mod_End_Of_Time_Step.          !
!   They assume an aligned (unsmoothed) city mesh: cells form complete         !
!   columns in x and y and complete layers in z, so that each cell is given    !
!   by its indices (i, j, k) in the node levels of the mesh.                   !
!                                                                              !
!   User_Mod_Urban_Phase:  averages over windows of URB_PHASE_INTERVAL [s],    !
!     in time and over the periods of the city in y (urb_pitch), as functions  !
!     of x (all columns), y within one pitch and z (layers below               !
!     URB_PHASE_Z_MAX).  Raw moments are kept, so that further folding (in x   !
!     for the homogeneous quantities) and fluctuations about any mean are      !
!     exact in post-processing.  <name>-phase-ts<step>.bin                     !
!   User_Mod_Urban_Slices:  instantaneous slices every URB_SLICE_INTERVAL [s]: !
!     horizontal at URB_SLICES_Z (4 heights), vertical at x = URB_SLICE_X and  !
!     y = URB_SLICE_Y up to URB_SLICE_Z_MAX, linear interpolation between the  !
!     two nearest cell centres.  Appended to <name>-slice-*.bin                !
!   User_Mod_Urban_Plume:  integral diagnostics of each scalar, every time     !
!     step, appended to <name>-plume.dat                                       !
!   The layout of the binary files is described in <name>-stat.info           !
!------------------------------------------------------------------------------!

!==============================================================================!
  subroutine User_Mod_Urban_Kappa_T(Flow, Turb, c, kt_t, kt_c)
!------------------------------------------------------------------------------!
!   Kinematic eddy diffusivities of heat and of scalars in cell c, the same    !
!   as in Face_Cond_And_Stress and Face_Diff_And_Stress (the modelled part     !
!   of the fluxes, -kt grad)                                                   !
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  type(Field_Type), target :: Flow
  type(Turb_Type),  target :: Turb
  integer                  :: c
  real                     :: kt_t, kt_c
!-----------------------------------[Locals]-----------------------------------!
  type(Grid_Type), pointer :: Grid
  real                     :: pr, sc, vis, alpha_d
!==============================================================================!

  Grid => Flow % pnt_grid

  kt_t = 0.0
  kt_c = 0.0
  if(Turb % model .eq. NO_TURBULENCE_MODEL .or. Turb % model .eq. DNS) return

  pr  = Turb % Prandtl_Turb(c)             ! PR_T_LES for LES
  sc  = sc_t
  if(Turb % Les()) sc = SC_T_LES
  vis = Turb % vis_t(c)
  if(Turb % model .eq. HYBRID_LES_RANS) then
    alpha_d = Turb % kappa * Grid % wall_dist(c) / Grid % vol(c)**ONE_THIRD
    if(alpha_d > Turb % c_hyb) then
      pr = PR_T_LES
      sc = SC_T_LES
    end if
    vis = Turb % vis_t_eff(c)
  end if
  if(sc_t_from_pr_t) sc = pr

  kt_t = vis / Flow % density(c) / max(pr, TINY)
  kt_c = vis / Flow % density(c) / max(sc, TINY)

  end subroutine

!==============================================================================!
  integer function User_Mod_Urban_Bisect(lev, n, x)
!------------------------------------------------------------------------------!
!   Interval i of the levels lev(1:n+1) with lev(i) <= x < lev(i+1)            !
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  integer :: n
  real    :: lev(n+1), x
!-----------------------------------[Locals]-----------------------------------!
  integer :: lo, hi, mid
!==============================================================================!

  lo = 1
  hi = n + 1
  do while(hi - lo > 1)
    mid = (lo + hi) / 2
    if(x >= lev(mid)) then
      lo = mid
    else
      hi = mid
    end if
  end do
  User_Mod_Urban_Bisect = lo

  end function

!==============================================================================!
  subroutine User_Mod_Urban_Bracket(lev, n, s, i, w)
!------------------------------------------------------------------------------!
!   The two cell centres (of levels lev(1:n+1)) around s, and the weights of   !
!   linear interpolation (i(2) gets weight 0 outside the centres)             !
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  integer :: n, i(2)
  real    :: lev(n+1), s, w(2)
!-----------------------------------[Locals]-----------------------------------!
  integer :: k
  real    :: c1, c2
!==============================================================================!

  i(:) = 1
  w(:) = (/1.0, 0.0/)
  if(s >= 0.5 * (lev(n) + lev(n+1))) then
    i(:) = n
    return
  end if
  do k = 1, n - 1
    c1 = 0.5 * (lev(k)   + lev(k+1))
    c2 = 0.5 * (lev(k+1) + lev(k+2))
    if(s >= c1 .and. s < c2) then
      i(1) = k
      i(2) = k + 1
      w(2) = (s - c1) / (c2 - c1)
      w(1) = 1.0 - w(2)
      return
    end if
  end do

  end subroutine

!==============================================================================!
  subroutine User_Mod_Urban_Node_Levels(coord, n_nodes, lev, n)
!------------------------------------------------------------------------------!
!   Distinct node coordinates over all processors (to 1 mm), sorted;          !
!   n = number of intervals                                                    !
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  integer           :: n_nodes, n
  real              :: coord(n_nodes)
  real, allocatable :: lev(:)
!-----------------------------------[Locals]-----------------------------------!
  real, parameter   :: RES = 1.0e-3
  real, allocatable :: flag(:)
  real              :: lo, hi
  integer           :: m, i
!==============================================================================!

  lo = minval(coord);  call Global % Min_Real(lo)
  hi = maxval(coord);  call Global % Max_Real(hi)
  m  = nint((hi - lo) / RES) + 1
  allocate(flag(m));  flag(:) = 0.0
  do i = 1, n_nodes
    flag(nint((coord(i) - lo) / RES) + 1) = 1.0
  end do
  call Global % Max_Real_Array(m, flag)
  n = count(flag > 0.5) - 1
  allocate(lev(n + 1))
  n = 0
  do i = 1, m
    if(flag(i) > 0.5) then
      n = n + 1
      lev(n) = lo + real(i - 1) * RES
    end if
  end do
  n = n - 1
  deallocate(flag)

  end subroutine

!==============================================================================!
  subroutine User_Mod_Urban_Stat_Setup(Flow)
!------------------------------------------------------------------------------!
!   Levels, cell indices, parameters; describes the output in <name>-stat.info !
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  type(Field_Type), target :: Flow
!-----------------------------------[Locals]-----------------------------------!
  type(Grid_Type), pointer :: Grid
  integer                  :: c, k, fu, n_bad
  real                     :: dt, t_int, def(N_SL_Z), w(2)
  integer                  :: i(2)
  character(SL)            :: name_out
!==============================================================================!

  if(urb_stat_ready) return

  Grid => Flow % pnt_grid
  dt   =  Flow % dt

  call User_Mod_Urban_Setup(Flow)

  call Control % Read_Real_Item('URB_CANOPY_HEIGHT',  20.0, urb_h_can,   .true.)
  call Control % Read_Real_Item('URB_PEDESTRIAN_HEIGHT', 1.5, urb_z_ped, .true.)
  call Control % Read_Real_Item('URB_PHASE_INTERVAL', 300.0, t_int,      .true.)
  urb_ph_steps = max(1, nint(t_int / dt))
  call Control % Read_Real_Item('URB_PHASE_Z_MAX',    200.0, urb_ph_zmax, .true.)
  call Control % Read_Real_Item('URB_SLICE_INTERVAL',  10.0, t_int,      .true.)
  urb_sl_steps = max(1, nint(t_int / dt))
  call Control % Read_Real_Item('URB_SLICE_Z_MAX',    300.0, urb_sl_zmax, .true.)
  def = (/1.5, 10.0, 20.5, 40.0/)
  call Control % Read_Real_Vector('URB_SLICES_Z', N_SL_Z, def, urb_sl_z, .true.)
  call Control % Read_Real_Item('URB_SLICE_X',        200.0, urb_sl_x,   .true.)
  call Control % Read_Real_Item('URB_SLICE_Y',        200.0, urb_sl_y,   .true.)

  ! Node levels
  call User_Mod_Urban_Node_Levels(Grid % xn(1:Grid % n_nodes), Grid % n_nodes,  &
                                  urb_xl, urb_nx)
  call User_Mod_Urban_Node_Levels(Grid % yn(1:Grid % n_nodes), Grid % n_nodes,  &
                                  urb_yl, urb_ny)
  call User_Mod_Urban_Node_Levels(Grid % zn(1:Grid % n_nodes), Grid % n_nodes,  &
                                  urb_zl, urb_nz)

  ! Cells in one pitch in y; the mesh must repeat with the pitch
  urb_nyp = count(urb_yl(2:urb_ny+1) <= urb_yl(1) + urb_pitch + 1.0e-3)
  n_bad = 0
  if(mod(urb_ny, urb_nyp) .ne. 0) n_bad = 1
  do k = 1, urb_ny + 1 - urb_nyp
    if(abs(urb_yl(k + urb_nyp) - urb_yl(k) - urb_pitch) > 2.0e-3) n_bad = n_bad + 1
  end do
  urb_nzp = count(urb_zl(2:urb_nz+1) <= urb_ph_zmax + 1.0e-3)
  urb_nzv = count(urb_zl(2:urb_nz+1) <= urb_sl_zmax + 1.0e-3)
  urb_k_ped = User_Mod_Urban_Bisect(urb_zl, urb_nz, urb_z_ped)

  ! Indices of the cells
  allocate(urb_ic(Grid % n_cells), urb_jc(Grid % n_cells), urb_kc(Grid % n_cells))
  do c = Cells_In_Domain()
    urb_ic(c) = User_Mod_Urban_Bisect(urb_xl, urb_nx, Grid % xc(c))
    urb_jc(c) = User_Mod_Urban_Bisect(urb_yl, urb_ny, Grid % yc(c))
    urb_kc(c) = User_Mod_Urban_Bisect(urb_zl, urb_nz, Grid % zc(c))
  end do

  ! Interpolation in the slices
  do k = 1, N_SL_Z
    call User_Mod_Urban_Bracket(urb_zl, urb_nz, urb_sl_z(k), i, w)
    urb_sl_kz(:,k) = i(:)
    urb_sl_wz(:,k) = w(:)
  end do
  call User_Mod_Urban_Bracket(urb_xl, urb_nx, urb_sl_x, urb_sl_ix, urb_sl_wx)
  call User_Mod_Urban_Bracket(urb_yl, urb_ny, urb_sl_y, urb_sl_jy, urb_sl_wy)

  allocate(urb_ph(NV_PH, urb_nx, urb_nyp, urb_nzp))
  urb_ph(:,:,:,:) = 0.0
  urb_ph_n  = 0
  urb_ph_t0 = Time % Get_Time() - dt

  if(First_Proc()) then
    print '(a,3i6,a,i4,a,2i5)', ' # Statistics: cells in x, y, z:', urb_nx,  &
          urb_ny, urb_nz, ';  in a pitch in y:', urb_nyp,                    &
          ';  layers in phase avg., vertical slices:', urb_nzp, urb_nzv
    if(n_bad > 0) print '(a,i6)', ' # WARNING: the mesh does not repeat with' //  &
                                  ' the pitch in y, intervals: ', n_bad
    print '(a,2i6,a,f8.3)', ' # Phase averages and slices every',          &
          urb_ph_steps, urb_sl_steps, ' steps; pedestrian layer:',         &
          0.5 * (urb_zl(urb_k_ped) + urb_zl(urb_k_ped + 1))

    call File % Set_Name(name_out, appendix = '-stat', extension = '.info')
    open(newunit = fu, file = name_out)
    write(fu, '(a)') '# Statistics of the idealised city (User_Mod/Statistics.f90)'
    write(fu, '(a)') '# All binary files: stream access, little endian'
    write(fu, '(a,3i6)')  'cells nx ny nz      ', urb_nx, urb_ny, urb_nz
    write(fu, '(a,i6,f10.3)') 'pitch cells in y, pitch', urb_nyp, urb_pitch
    write(fu, '(a,2i6)')  'layers phase, slices', urb_nzp, urb_nzv
    write(fu, '(a,2i8,f10.5)') 'steps phase, slices, dt', urb_ph_steps,  &
                                urb_sl_steps, dt
    write(fu, '(a)') 'x node levels:'
    write(fu, '(8f12.4)') urb_xl
    write(fu, '(a)') 'y node levels:'
    write(fu, '(8f12.4)') urb_yl
    write(fu, '(a)') 'z node levels:'
    write(fu, '(8f12.4)') urb_zl
    write(fu, '(a)') ''
    write(fu, '(a)') 'PHASE  <name>-phase-ts<step>.bin, one window per file:'
    write(fu, '(a)') '  int32 nx, nyp, nzp, nv, n_samples;  real64 t_start, t_end'
    write(fu, '(a)') '  real64 a(nv, nx, nyp, nzp) (Fortran order, nv fastest)'
    write(fu, '(a)') '  a(1) = sum of V dt-samples (fluid volume x samples), the'
    write(fu, '(a)') '  others volume-weighted averages over the window and the'
    write(fu, '(a)') '  y-periods: 2 u 3 v 4 w 5 T 6 p 7-9 C1-C3'
    write(fu, '(a)') '  10 uu 11 vv 12 ww 13 uv 14 uw 15 vw 16 uT 17 vT 18 wT 19 TT'
    write(fu, '(a)') '  20-23 uC1 vC1 wC1 C1C1  24-27 (C2)  28-31 (C3)'
    write(fu, '(a)') '  32 k modelled (RANS, hybrid)  33 nu_t/nu (hybrid: effective)'
    write(fu, '(a)') '  34-36 modelled u_iT  37-45 modelled u_iC1, u_iC2, u_iC3'
    write(fu, '(a)') '  (raw moments: fluctuations as <ab> - <a><b>; cells with'
    write(fu, '(a)') '  a(1) = 0 are inside buildings)'
    write(fu, '(a)') ''
    write(fu, '(a)') 'SLICES <name>-slice-z<z>.bin (nx, ny), -slice-x<x>.bin'
    write(fu, '(a)') '  (ny, nzv), -slice-y<y>.bin (nx, nzv); records appended:'
    write(fu, '(a)') '  int32 step; real64 time; real32 a(n1, n2, 9)'
    write(fu, '(a)') '  1 u 2 v 3 w 4 T 5 p 6-8 C1-C3 9 nu_t/nu;  -9999 in buildings'
    write(fu, '(a,4f10.3)') '  z of horizontal slices:', urb_sl_z
    write(fu, '(a,2f10.3)') '  x, y of vertical slices:', urb_sl_x, urb_sl_y
    write(fu, '(a)') ''
    write(fu, '(a)') 'PLUME  <name>-plume.dat, text, every time step'
    close(fu)
  end if

  urb_stat_ready = .true.

  end subroutine

!==============================================================================!
  subroutine User_Mod_Urban_Phase(Flow, Turb)
!------------------------------------------------------------------------------!
!   Accumulates the phase averages every time step, writes them at the end     !
!   of each window                                                             !
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  type(Field_Type), target :: Flow
  type(Turb_Type),  target :: Turb
!-----------------------------------[Locals]-----------------------------------!
  type(Grid_Type), pointer :: Grid
  type(Var_Type),  pointer :: u, v, w, t, ut, vt, wt, phi
  integer                  :: c, i, j, k, sc, ns, fu, b
  real                     :: x(NV_PH), kt_t, kt_c, vol, cc
  real                     :: t_end
  character(SL)            :: name_out
!==============================================================================!

  Grid => Flow % pnt_grid
  call Flow % Alias_Momentum(u, v, w)
  call Flow % Alias_Energy  (t)
  call Turb % Alias_Heat_Fluxes(ut, vt, wt)
  ns = min(Flow % n_scalars, N_URB_SC)

  do c = Cells_In_Domain()
    k = urb_kc(c)
    if(k > urb_nzp) cycle
    i = urb_ic(c)
    j = mod(urb_jc(c) - 1, urb_nyp) + 1
    call User_Mod_Urban_Kappa_T(Flow, Turb, c, kt_t, kt_c)
    x(:) = 0.0
    x( 1) = 1.0
    x( 2) = u % n(c)
    x( 3) = v % n(c)
    x( 4) = w % n(c)
    x( 5) = t % n(c)
    x( 6) = Flow % p % n(c)
    x(10) = u % n(c) * u % n(c)
    x(11) = v % n(c) * v % n(c)
    x(12) = w % n(c) * w % n(c)
    x(13) = u % n(c) * v % n(c)
    x(14) = u % n(c) * w % n(c)
    x(15) = v % n(c) * w % n(c)
    x(16) = u % n(c) * t % n(c)
    x(17) = v % n(c) * t % n(c)
    x(18) = w % n(c) * t % n(c)
    x(19) = t % n(c) * t % n(c)
    if(Turb % model .eq. K_EPS_ZETA_F .or. Turb % model .eq. HYBRID_LES_RANS) then
      x(32) = Turb % kin % n(c)
    end if
    x(33) = Turb % vis_t(c) / Flow % viscosity(c)
    if(Turb % model .eq. HYBRID_LES_RANS)  &
      x(33) = Turb % vis_t_eff(c) / Flow % viscosity(c)
    if(Turb % model .eq. K_EPS_ZETA_F) then
      x(34) = ut % n(c)
      x(35) = vt % n(c)
      x(36) = wt % n(c)
    else
      x(34) = -kt_t * t % x(c)
      x(35) = -kt_t * t % y(c)
      x(36) = -kt_t * t % z(c)
    end if
    do sc = 1, ns
      phi => Flow % scalar(sc)
      cc = phi % n(c)
      b  = 20 + 4 * (sc - 1)
      x(6 + sc) = cc
      x(b    )  = u % n(c) * cc
      x(b + 1)  = v % n(c) * cc
      x(b + 2)  = w % n(c) * cc
      x(b + 3)  = cc * cc
      b  = 37 + 3 * (sc - 1)
      x(b    )  = -kt_c * phi % x(c)
      x(b + 1)  = -kt_c * phi % y(c)
      x(b + 2)  = -kt_c * phi % z(c)
    end do
    vol = Grid % vol(c)
    urb_ph(:,i,j,k) = urb_ph(:,i,j,k) + vol * x(:)
  end do
  urb_ph_n = urb_ph_n + 1

  if(mod(Time % Curr_Dt(), urb_ph_steps) .ne. 0) return

  !--------------------------------!
  !   End of the window: write it  !
  !--------------------------------!
  call Global % Sum_Real_Array(size(urb_ph), urb_ph)
  t_end = Time % Get_Time()

  if(First_Proc()) then
    do k = 1, urb_nzp
      do j = 1, urb_nyp
        do i = 1, urb_nx
          if(urb_ph(1,i,j,k) > 0.0)  &
            urb_ph(2:,i,j,k) = urb_ph(2:,i,j,k) / urb_ph(1,i,j,k)
        end do
      end do
    end do
    call File % Set_Name(name_out, time_step = Time % Curr_Dt(),  &
                         appendix = '-phase', extension = '.bin')
    open(newunit = fu, file = name_out, access = 'stream',  &
         form = 'unformatted', status = 'replace')
    write(fu) int(urb_nx, 4), int(urb_nyp, 4), int(urb_nzp, 4),  &
              int(NV_PH, 4), int(urb_ph_n, 4)
    write(fu) real(urb_ph_t0, 8), real(t_end, 8)
    write(fu) real(urb_ph, 8)
    close(fu)
    print '(a,i6,a,2f10.2)', ' # Phase averages of', urb_ph_n,  &
          ' samples written, t =', urb_ph_t0, t_end
  end if

  urb_ph(:,:,:,:) = 0.0
  urb_ph_n  = 0
  urb_ph_t0 = t_end

  end subroutine

!==============================================================================!
  subroutine User_Mod_Urban_Slices(Flow, Turb)
!------------------------------------------------------------------------------!
!   Instantaneous slices every URB_SLICE_INTERVAL                              !
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  type(Field_Type), target :: Flow
  type(Turb_Type),  target :: Turb
!-----------------------------------[Locals]-----------------------------------!
  type(Grid_Type), pointer :: Grid
  type(Var_Type),  pointer :: u, v, w, t
  real, allocatable        :: hz(:,:,:,:), vx(:,:,:), vy(:,:,:)
  integer                  :: c, i, j, k, l, m, sc, ns, fu
  real                     :: x(NV_SL + 1), wgt
  character(SL)            :: name_out
  character(16)            :: tag
!==============================================================================!

  if(mod(Time % Curr_Dt(), urb_sl_steps) .ne. 0) return

  Grid => Flow % pnt_grid
  call Flow % Alias_Momentum(u, v, w)
  call Flow % Alias_Energy  (t)
  ns = min(Flow % n_scalars, N_URB_SC)

  ! Last component: sum of the interpolation weights
  allocate(hz(NV_SL + 1, urb_nx, urb_ny, N_SL_Z));  hz(:,:,:,:) = 0.0
  allocate(vx(NV_SL + 1, urb_ny, urb_nzv));         vx(:,:,:)   = 0.0
  allocate(vy(NV_SL + 1, urb_nx, urb_nzv));         vy(:,:,:)   = 0.0

  do c = Cells_In_Domain()
    i = urb_ic(c)
    j = urb_jc(c)
    k = urb_kc(c)
    x(:) = 0.0
    x(1) = u % n(c)
    x(2) = v % n(c)
    x(3) = w % n(c)
    x(4) = t % n(c)
    x(5) = Flow % p % n(c)
    do sc = 1, ns
      x(5 + sc) = Flow % scalar(sc) % n(c)
    end do
    x(9)  = Turb % vis_t(c) / Flow % viscosity(c)
    if(Turb % model .eq. HYBRID_LES_RANS)  &
      x(9) = Turb % vis_t_eff(c) / Flow % viscosity(c)
    x(10) = 1.0

    do l = 1, N_SL_Z
      do m = 1, 2
        if(k .eq. urb_sl_kz(m,l) .and. urb_sl_wz(m,l) > 0.0) then
          hz(:,i,j,l) = hz(:,i,j,l) + urb_sl_wz(m,l) * x(:)
        end if
      end do
    end do
    if(k <= urb_nzv) then
      do m = 1, 2
        if(i .eq. urb_sl_ix(m) .and. urb_sl_wx(m) > 0.0)  &
          vx(:,j,k) = vx(:,j,k) + urb_sl_wx(m) * x(:)
        if(j .eq. urb_sl_jy(m) .and. urb_sl_wy(m) > 0.0)  &
          vy(:,i,k) = vy(:,i,k) + urb_sl_wy(m) * x(:)
      end do
    end if
  end do

  call Global % Sum_Real_Array(size(hz), hz)
  call Global % Sum_Real_Array(size(vx), vx)
  call Global % Sum_Real_Array(size(vy), vy)

  if(First_Proc()) then
    call Normalise(hz, size(hz) / (NV_SL + 1))
    call Normalise(vx, size(vx) / (NV_SL + 1))
    call Normalise(vy, size(vy) / (NV_SL + 1))
    do l = 1, N_SL_Z
      write(tag, '(a,f0.2)') '-slice-z', urb_sl_z(l)
      call Append(tag, hz(:,:,:,l), size(hz(:,:,:,l)) / (NV_SL + 1))
    end do
    write(tag, '(a,f0.2)') '-slice-x', urb_sl_x
    call Append(tag, vx, size(vx) / (NV_SL + 1))
    write(tag, '(a,f0.2)') '-slice-y', urb_sl_y
    call Append(tag, vy, size(vy) / (NV_SL + 1))
  end if

  deallocate(hz, vx, vy)

  contains

  !----------------------------------------------------------------------------!
  subroutine Normalise(a, n)
  !----------------------------------------------------------------------------!
  !   Divide by the sum of the weights (buildings: -9999)                      !
  !----------------------------------------------------------------------------!
    integer :: n, p
    real    :: a(NV_SL + 1, n)
    do p = 1, n
      wgt = a(NV_SL + 1, p)
      if(wgt > 1.0e-6) then
        a(1:NV_SL, p) = a(1:NV_SL, p) / wgt
      else
        a(1:NV_SL, p) = -9999.0
      end if
    end do
  end subroutine

  !----------------------------------------------------------------------------!
  subroutine Append(tag, a, n)
  !----------------------------------------------------------------------------!
  !   Variables of each point are first in a; files are point-fastest per      !
  !   variable, i.e. a(n1, n2, 9)                                              !
  !----------------------------------------------------------------------------!
    character(*) :: tag
    integer      :: n, p
    real         :: a(NV_SL + 1, n)
    real(4), allocatable :: b(:,:)
    allocate(b(n, NV_SL))
    do p = 1, n
      b(p, :) = real(a(1:NV_SL, p), 4)
    end do
    call File % Set_Name(name_out, appendix = trim(tag), extension = '.bin')
    open(newunit = fu, file = name_out, access = 'stream',  &
         form = 'unformatted', position = 'append')
    write(fu) int(Time % Curr_Dt(), 4), real(Time % Get_Time(), 8), b
    close(fu)
    deallocate(b)
  end subroutine

  end subroutine

!==============================================================================!
  subroutine User_Mod_Urban_Plume(Flow, Turb)
!------------------------------------------------------------------------------!
!   Integral diagnostics of each scalar, every time step, <name>-plume.dat     !
!   (centroids and spreads in x and y as circular statistics, because of the   !
!   periodicity: sigma = L / 2 pi * sqrt(-2 ln R); for a field spread over     !
!   the whole period R -> 0 and sigma is not meaningful)                       !
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  type(Field_Type), target :: Flow
  type(Turb_Type),  target :: Turb
!-----------------------------------[Locals]-----------------------------------!
  type(Grid_Type), pointer :: Grid
  type(Var_Type),  pointer :: phi
  integer, parameter       :: NA = 10
  real                     :: a(NA, N_URB_SC), cmax(2, N_URB_SC), out(N_PL, N_URB_SC)
  integer                  :: c, c1, c2, s, sc, ns, fu
  real                     :: m, lx, ly, xmin, ymin, th_x, th_y, r
  real                     :: wf, cf, dif_eff, phi_stress, gs, area
  real, save               :: area_roof = -1.0
  character(SL)            :: name_out
  logical                  :: there
!==============================================================================!

  Grid => Flow % pnt_grid
  ns = min(Flow % n_scalars, N_URB_SC)
  if(ns < 1) return

  xmin = urb_xl(1);  lx = urb_xl(urb_nx + 1) - xmin
  ymin = urb_yl(1);  ly = urb_yl(urb_ny + 1) - ymin

  ! Volume integrals:  1 M  2 M below the roofs  3,4 C cos, sin (x)
  ! 5,6 C cos, sin (y)  7 C z  8 C z^2  9,10 advective, diffusive flux
  ! through the roof level (interior faces)
  a(:,:)    = 0.0
  cmax(:,:) = 0.0
  do sc = 1, ns
    phi => Flow % scalar(sc)
    do c = Cells_In_Domain()
      m    = phi % n(c) * Grid % vol(c)
      th_x = 2.0 * PI * (Grid % xc(c) - xmin) / lx
      th_y = 2.0 * PI * (Grid % yc(c) - ymin) / ly
      a(1,sc) = a(1,sc) + m
      if(Grid % zc(c) < urb_h_can) a(2,sc) = a(2,sc) + m
      a(3,sc) = a(3,sc) + m * cos(th_x)
      a(4,sc) = a(4,sc) + m * sin(th_x)
      a(5,sc) = a(5,sc) + m * cos(th_y)
      a(6,sc) = a(6,sc) + m * sin(th_y)
      a(7,sc) = a(7,sc) + m * Grid % zc(c)
      a(8,sc) = a(8,sc) + m * Grid % zc(c)**2
      if(urb_kc(c) .eq. urb_k_ped) cmax(1,sc) = max(cmax(1,sc), phi % n(c))
      cmax(2,sc) = max(cmax(2,sc), phi % n(c))
    end do

    ! Upward flux through the roof level, horizontal interior faces at
    ! z = urb_h_can (faces on a processor boundary are on both sides)
    area = 0.0
    do s = Faces_In_Domain_And_At_Buffers()
      c1 = Grid % faces_c(1,s)
      c2 = Grid % faces_c(2,s)
      if(c2 <= 0) cycle
      if(abs(Grid % sz(s)) < 0.9 * Grid % s(s)) cycle
      if(abs(Grid % zf(s) - urb_h_can) > 1.0e-3) cycle
      wf = 1.0
      if(.not. (Cell_In_This_Proc(c2))) wf = 0.5
      cf = Grid % fw(s) * phi % n(c1) + (1.0 - Grid % fw(s)) * phi % n(c2)
      call Turb % Face_Diff_And_Stress(dif_eff, phi_stress, s, sc)
      gs = ( Grid % fw(s)  * phi % x(c1) + (1.0-Grid % fw(s)) * phi % x(c2) )  &
           * Grid % sx(s)                                                      &
         + ( Grid % fw(s)  * phi % y(c1) + (1.0-Grid % fw(s)) * phi % y(c2) )  &
           * Grid % sy(s)                                                      &
         + ( Grid % fw(s)  * phi % z(c1) + (1.0-Grid % fw(s)) * phi % z(c2) )  &
           * Grid % sz(s)
      a( 9,sc) = a( 9,sc) + wf * sign(1.0, Grid % sz(s))                &
               * Flow % v_flux % n(s) * cf
      a(10,sc) = a(10,sc) + wf * sign(1.0, Grid % sz(s))                &
               * (-dif_eff * gs - phi_stress) / Flow % density(c1)
      area = area + wf * Grid % s(s)
    end do
  end do

  call Global % Sum_Real_Array(NA * N_URB_SC, a)
  call Global % Max_Real_Array(2 * N_URB_SC, cmax)
  if(area_roof < 0.0) then
    call Global % Sum_Real(area)
    area_roof = area
    if(First_Proc()) print '(a,f12.2,a)', ' # Plume: area of the roof level ',  &
                                          area_roof, ' m^2 (interior faces)'
  end if

  if(.not. First_Proc()) return

  out(:,:) = 0.0
  do sc = 1, ns
    m = a(1,sc)
    out(1,sc) = m
    out(2,sc) = a(2,sc)
    if(abs(m) > TINY) then
      r = sqrt(a(3,sc)**2 + a(4,sc)**2) / abs(m)
      out(3,sc) = xmin + modulo(atan2(a(4,sc), a(3,sc)), 2.0 * PI) * lx / (2.0*PI)
      out(5,sc) = lx / (2.0 * PI) * sqrt(-2.0 * log(min(max(r, TINY), 1.0)))
      r = sqrt(a(5,sc)**2 + a(6,sc)**2) / abs(m)
      out(4,sc) = ymin + modulo(atan2(a(6,sc), a(5,sc)), 2.0 * PI) * ly / (2.0*PI)
      out(6,sc) = ly / (2.0 * PI) * sqrt(-2.0 * log(min(max(r, TINY), 1.0)))
      out(7,sc) = a(7,sc) / m
      out(8,sc) = sqrt(max(0.0, a(8,sc) / m - out(7,sc)**2))
    end if
    out( 9,sc) = cmax(1,sc)
    out(10,sc) = cmax(2,sc)
    out(11,sc) = a( 9,sc)
    out(12,sc) = a(10,sc)
  end do

  call File % Set_Name(name_out, appendix = '-plume', extension = '.dat')
  inquire(file = name_out, exist = there)
  open(newunit = fu, file = name_out, position = 'append')
  if(.not. there) then
    write(fu, '(a)') '# Plume diagnostics of the scalars, every time step'
    write(fu, '(a)') '#  1 t [s], then for each scalar:  M, M below the roofs,' //  &
                     ' x_c, y_c (circular), sigma_x, sigma_y, z_c, sigma_z,'
    write(fu, '(a)') '#  max C in the pedestrian layer, max C, upward flux' //      &
                     ' through the roof level: advective, diffusive (modelled)'
  end if
  write(fu, '(f12.4, 99es14.5e3)') Time % Get_Time(), out(:, 1:ns)
  close(fu)

  end subroutine
