!==============================================================================!
  subroutine User_Mod_Profiles(Flow, Turb)
!------------------------------------------------------------------------------!
!   Horizontally averaged profiles for the idealised city, every               !
!   URB_PROFILE_INTERVAL seconds (called each PROFILES_SAVE_INTERVAL), written !
!   to <name>-prof-ts<step>.dat.  Cells are binned by the height of their      !
!   centre.  Bins are the layers of the mesh if the file URB_Z_LEVELS_FILE     !
!   (heights of the node layers, written by city_mesh.py) exists, so that a    !
!   bin is a complete horizontal layer of cells; otherwise 1 m bins up to      !
!   60 m and 5 m bins above.  Averages are over the fluid volume in the bin    !
!   (inside the canopy the buildings are excluded).                            !
!   Fluctuations are taken about the instantaneous bin average, so that the    !
!   "resolved" fluxes contain all horizontal inhomogeneity (plumes, canyons).  !
!   Modelled fluxes: RANS: Turb % wt; LES, hybrid: -kt dT/dz; scalars:        !
!   -kt dC/dz, with the eddy diffusivities of the solver (Kappa_T).            !
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  type(Field_Type), target :: Flow
  type(Turb_Type),  target :: Turb
!-----------------------------------[Locals]-----------------------------------!
  type(Grid_Type), pointer :: Grid
  type(Var_Type),  pointer :: u, v, w, t, ut, vt, wt, phi
  integer, parameter       :: N_LOW = 60, N_HIGH = 108   ! 1 m to 60 m, 5 m to 600 m
  integer, parameter       :: NV = 16 + 3 * N_URB_SC     ! accumulated quantities
  real, allocatable        :: acc(:,:)
  integer                  :: nb, lo, hi, mid, ios
  character(SL)            :: z_file
  logical                  :: there
  real                     :: wv, a_dom, x(NV), kt_t, kt_c
  real, allocatable        :: wf(:)
  real                     :: xmin, xmax, ymin, ymax
  integer                  :: c, i, k, sc, ns, fu
  character(SL)            :: name_out
!==============================================================================!

  ! Take aliases
  Grid => Flow % pnt_grid
  call Flow % Alias_Momentum(u, v, w)
  call Flow % Alias_Energy  (t)
  call Turb % Alias_Heat_Fluxes(ut, vt, wt)

  call User_Mod_Urban_Setup(Flow)

  ! Every URB_PROFILE_INTERVAL seconds only
  ! (first call at or after a multiple of the interval; Main_Pro calls this
  ! in the first time step after each whole second)
  k = floor((Time % Get_Time() + 1.0e-6) / urb_prof_int)
  if(Time % Get_Time() - k * urb_prof_int > Flow % dt + 1.0e-6) return
  if(k .eq. urb_last_prof) return
  urb_last_prof = k

  ns = min(Flow % n_scalars, N_URB_SC)

  ! Bin edges, once
  if(.not. allocated(urb_z_edge)) then
    call Control % Read_Char_Item('URB_Z_LEVELS_FILE', 'z_levels.dat', z_file,  &
                                  .true.)
    inquire(file = z_file, exist = there)
    if(there) then
      open(newunit = fu, file = z_file, action = 'read')
      nb = -1
      do
        read(fu, *, iostat = ios) x(1)
        if(ios .ne. 0) exit
        nb = nb + 1
      end do
      allocate(urb_z_edge(nb + 1))
      rewind(fu)
      do i = 1, nb + 1
        read(fu, *) urb_z_edge(i)
      end do
      close(fu)
      if(First_Proc()) print '(a,i5,2a)', ' # Profiles in ', nb,  &
                                          ' mesh layers from ', trim(z_file)
    else
      nb = N_LOW + N_HIGH
      allocate(urb_z_edge(nb + 1))
      do i = 1, N_LOW + 1
        urb_z_edge(i) = real(i - 1)
      end do
      do i = N_LOW + 2, nb + 1
        urb_z_edge(i) = urb_z_edge(N_LOW + 1) + 5.0 * real(i - N_LOW - 1)
      end do
      if(First_Proc()) print '(a)', ' # Profiles in 1 m / 5 m bins'
    end if
  end if
  nb = size(urb_z_edge) - 1
  allocate(acc(NV, nb))

  ! Columns of acc (all volume integrals):
  !  1 V   2 z   3 T   4 u   5 v   6 w   7 uu+vv   8 ww   9 wT  10 TT
  ! 11 modelled wT  12 kin  13 vis_t/vis  14 |U|  15 w from face fluxes
  ! NV: its square
  ! 16.. C_k, then w C_k, then modelled w C_k
  allocate(wf(-Grid % n_bnd_cells:Grid % n_cells))
  call User_Mod_Urban_W_Face(Grid, Flow % v_flux % n, wf)

  acc(:,:) = 0.0
  do c = Cells_In_Domain()
    ! Bin of the cell: urb_z_edge(i) <= zc < urb_z_edge(i+1) (bisection)
    if(Grid % zc(c) < urb_z_edge(1) .or. Grid % zc(c) >= urb_z_edge(nb+1)) cycle
    lo = 1
    hi = nb + 1
    do while(hi - lo > 1)
      mid = (lo + hi) / 2
      if(Grid % zc(c) >= urb_z_edge(mid)) then
        lo = mid
      else
        hi = mid
      end if
    end do
    i = lo
    wv   = Grid % vol(c)
    x(:) = 0.0
    x( 1) = 1.0
    x( 2) = Grid % zc(c)
    x( 3) = t % n(c)
    x( 4) = u % n(c)
    x( 5) = v % n(c)
    x( 6) = w % n(c)
    x( 7) = u % n(c)**2 + v % n(c)**2
    x( 8) = w % n(c)**2
    x( 9) = w % n(c) * t % n(c)
    x(10) = t % n(c)**2
    call User_Mod_Urban_Kappa_T(Flow, Turb, c, kt_t, kt_c)
    if(Turb % model == K_EPS_ZETA_F) then
      x(11) = wt % n(c)
    else
      x(11) = -kt_t * t % z(c)
    end if
    if(Turb % model == K_EPS_ZETA_F .or. Turb % model == HYBRID_LES_RANS) then
      x(12) = Turb % kin % n(c)
    end if
    x(13) = Turb % vis_t(c) / Flow % viscosity(c)
    x(14) = sqrt(u % n(c)**2 + v % n(c)**2 + w % n(c)**2)
    x(15) = wf(c)
    x(NV) = wf(c)**2
    do sc = 1, ns
      phi => Flow % scalar(sc)
      x(15 +          sc) = phi % n(c)
      x(15 +   ns + sc) = w % n(c) * phi % n(c)
      x(15 + 2*ns + sc) = -kt_c * phi % z(c)
    end do
    acc(:,i) = acc(:,i) + wv * x(:)
  end do

  call Global % Sum_Real_Array(NV * nb, acc)

  ! Horizontal extent of the domain
  xmax = maxval(Grid % xn(1:Grid % n_nodes));  call Global % Max_Real(xmax)
  xmin = minval(Grid % xn(1:Grid % n_nodes));  call Global % Min_Real(xmin)
  ymax = maxval(Grid % yn(1:Grid % n_nodes));  call Global % Max_Real(ymax)
  ymin = minval(Grid % yn(1:Grid % n_nodes));  call Global % Min_Real(ymin)
  a_dom = (xmax - xmin) * (ymax - ymin)

  if(First_Proc()) then
    call File % Set_Name(name_out, time_step = Time % Curr_Dt(),  &
                         appendix = '-prof', extension = '.dat')
    open(newunit = fu, file = name_out)
    write(fu, '(a,f12.3)') '# time [s] ', Time % Get_Time()
    if(urb_dc) write(fu, '(a,f8.3)') '# local hour ',  &
                 modulo(urb_dc_start + Time % Get_Time() / 3600.0, 24.0)
    write(fu, '(a)') '#  1 z  2 fluid fraction  3 <T>  4 <u>  5 <v>  6 <w>' //  &
                     '  7 <u''u''+v''v''>  8 <w''w''>  9 <w''T''> res' //       &
                     '  10 <T''T''>  11 <wT> modelled  12 <k> modelled' //      &
                     '  13 <vis_t/vis>  14 <|U|>'
    write(fu, '(a,i2,a)') '#  15.. <C_k>, <w''C_k''> res, <wC_k> modelled' //   &
                     ' for k = 1 ..', ns, '  (fluctuations about bin averages)'
    write(fu, '(a,i3,a)') '# ', 15 + 3*ns, ' <T> actual = <T> - (g/c_p) z' //    &
                     '  (T is the potential temperature)'
    write(fu, '(a,i3,a,i3,a)') '# ', 16 + 3*ns, ' <w> and ', 17 + 3*ns,     &
                     ' <w''w''> of w from the face fluxes (no checkerboard mode)'
    do i = 1, nb
      if(acc(1,i) <= 0.0) cycle
      x(:) = acc(:,i) / acc(1,i)
      write(fu, '(f9.3, 99es14.5e3)')                                       &
            x(2), acc(1,i) / (a_dom * (urb_z_edge(i+1) - urb_z_edge(i))),           &
            x(3), x(4), x(5), x(6),                                          &
            x(7) - x(4)**2 - x(5)**2, x(8) - x(6)**2,                         &
            x(9) - x(6) * x(3), x(10) - x(3)**2,                             &
            x(11), x(12), x(13), x(14),                                      &
            (x(15 + sc), sc = 1, ns),                                        &
            (x(15 + ns + sc) - x(6) * x(15 + sc), sc = 1, ns),               &
            (x(15 + 2*ns + sc), sc = 1, ns),                                 &
            x(3) - urb_g_cp * x(2), x(15), x(NV) - x(15)**2
    end do
    close(fu)
  end if

  deallocate(acc, wf)

  end subroutine
