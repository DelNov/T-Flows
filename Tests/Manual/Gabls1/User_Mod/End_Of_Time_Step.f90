!==============================================================================!
  subroutine User_Mod_End_Of_Time_Step(Flow, Turb, Vof, Swarm,  &
                                       n_stat_t, n_stat_p)
!------------------------------------------------------------------------------!
!   Time series of surface quantities for GABLS1, written each minute to file  !
!   gabls-surface.dat: time, theta_s, u_star, surface heat flux w't' and       !
!   boundary layer height (where the averaged stress falls to 5% of surface    !
!   value, divided by 0.95 as in Beare et al., 2006).  The latter uses the     !
!   resolved and sub-grid stress, computed on N_Z horizontal layers.           !
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  type(Field_Type), target :: Flow
  type(Turb_Type),  target :: Turb
  type(Vof_Type),   target :: Vof
  type(Swarm_Type), target :: Swarm
  integer,      intent(in) :: n_stat_t  ! start time step for Turb. stat.
  integer,      intent(in) :: n_stat_p  ! start time step for Swarm. stat.
!------------------------------[Local parameters]------------------------------!
# include "Gabls1_Params.f90"
  real, parameter :: DT_SAVE = 60.0  ! saving interval [s]
!-----------------------------------[Locals]-----------------------------------!
  type(Grid_Type), pointer :: Grid
  type(Var_Type),  pointer :: u, v, w, t
  integer                  :: reg, s, c, c1, c2, k, n_z, fu
  real                     :: area, tau_x, tau_y, q_t, t_s, u_tan, z_w
  real                     :: u_star, dz, h, t_phys, nu_t
  real, allocatable        :: uw(:), vw(:), uu(:), vv(:), ww(:), vol(:)
  character(SL)            :: name
  logical                  :: first = .true.
  real,               save :: t_next = 0.0
!==============================================================================!

  t_phys = Time % Get_Time()
  if(t_phys < t_next - 0.5 * Flow % dt) return
  t_next = t_next + DT_SAVE

  Grid => Flow % pnt_grid
  call Flow % Alias_Momentum(u, v, w)
  t => Flow % t

  !-----------------------------------------!
  !   Surface fluxes from the wall faces    !
  !-----------------------------------------!
  area  = 0.0
  tau_x = 0.0
  tau_y = 0.0
  q_t   = 0.0
  t_s   = 0.0
  do reg = Boundary_Regions()
    name = Grid % region % name(reg)
    call String % To_Upper_Case(name)
    if(name .eq. 'GROUND') then
      do s = Faces_In_Region(reg)
        c1 = Grid % faces_c(1,s)
        c2 = Grid % faces_c(2,s)
        if(Grid % Comm % cell_proc(c1) .ne. This_Proc()) cycle
        z_w   = Grid % wall_dist(c1)
        area  = area  + Grid % s(s)
        tau_x = tau_x + Grid % s(s) * Turb % vis_w(c1) * u % n(c1) / z_w
        tau_y = tau_y + Grid % s(s) * Turb % vis_w(c1) * v % n(c1) / z_w
        q_t   = q_t   + Grid % s(s) * Turb % con_w(c1)                &
                      * (t % n(c2) - t % n(c1)) / z_w
        t_s   = t_s   + Grid % s(s) * t % n(c2)
      end do
    end if
  end do
  call Global % Sum_Reals(area, tau_x, tau_y, q_t, t_s)
  tau_x = tau_x / area / Flow % density(1)
  tau_y = tau_y / area / Flow % density(1)
  q_t   = q_t   / area / (Flow % density(1) * Flow % capacity(1))
  t_s   = t_s   / area
  u_star = sqrt(sqrt(tau_x**2 + tau_y**2))

  !-----------------------------------------------!
  !   Boundary layer height from stress profile   !
  !-----------------------------------------------!
  dz = HUGE
  do c = Cells_In_Domain()
    dz = min(dz, 2.0 * Grid % zc(c))
  end do
  call Global % Min_Real(dz)
  n_z = nint(Z_TOP / dz)

  allocate(uw(n_z), vw(n_z), uu(n_z), vv(n_z), ww(n_z), vol(n_z))
  uw = 0.0;  vw = 0.0;  uu = 0.0;  vv = 0.0;  ww = 0.0;  vol = 0.0

  call Flow % Grad_Variable(u)
  call Flow % Grad_Variable(v)

  do c = Cells_In_Domain()
    k = min(max(int(Grid % zc(c) / dz) + 1, 1), n_z)
    nu_t = Turb % vis_t(c) / Flow % density(c)
    vol(k) = vol(k) + Grid % vol(c)
    uu(k)  = uu(k)  + Grid % vol(c) * u % n(c)
    vv(k)  = vv(k)  + Grid % vol(c) * v % n(c)
    ww(k)  = ww(k)  + Grid % vol(c) * w % n(c)
    uw(k)  = uw(k)  + Grid % vol(c) * (u % n(c) * w % n(c) - nu_t * u % z(c))
    vw(k)  = vw(k)  + Grid % vol(c) * (v % n(c) * w % n(c) - nu_t * v % z(c))
  end do
  do k = 1, n_z
    call Global % Sum_Reals(vol(k), uu(k), vv(k), ww(k), uw(k), vw(k))
    uu(k) = uu(k) / vol(k);  vv(k) = vv(k) / vol(k);  ww(k) = ww(k) / vol(k)
    uw(k) = uw(k) / vol(k) - uu(k) * ww(k)
    vw(k) = vw(k) / vol(k) - vv(k) * ww(k)
  end do

  h = Z_TOP
  do k = 1, n_z
    if(sqrt(uw(k)**2 + vw(k)**2) < 0.05 * u_star**2) then
      h = ((k - 0.5) * dz) / 0.95
      exit
    end if
  end do
  deallocate(uw, vw, uu, vv, ww, vol)

  if(First_Proc()) then
    if(first) then
      open(newunit = fu, file = 'gabls-surface.dat', position = 'append')
      write(fu, '(a)') '#  time [s]  theta_s [K]  u_star [m/s]' //  &
                       '  wt_s [K m/s]  h [m]'
      first = .false.
    else
      open(newunit = fu, file = 'gabls-surface.dat', position = 'append')
    end if
    write(fu, '(5es14.6)') t_phys, t_s, u_star, q_t, h
    close(fu)
  end if

  end subroutine
