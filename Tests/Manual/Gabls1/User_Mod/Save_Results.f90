!==============================================================================!
  subroutine User_Mod_Save_Results(Flow, Turb, Vof, Swarm, domain)
!------------------------------------------------------------------------------!
!   Horizontally averaged profiles for GABLS1, written to a .dat file each     !
!   time results are saved.  Fluxes are split into resolved and sub-grid.      !
!   The grid must be uniform in vertical direction, with N_Z cells.            !
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  type(Field_Type), target :: Flow
  type(Turb_Type),  target :: Turb
  type(Vof_Type),   target :: Vof
  type(Swarm_Type), target :: Swarm
  integer,        optional :: domain
!------------------------------[Local parameters]------------------------------!
# include "Gabls1_Params.f90"
  integer, parameter :: NV = 12  ! number of averaged quantities
!-----------------------------------[Locals]-----------------------------------!
  type(Grid_Type), pointer :: Grid
  type(Var_Type),  pointer :: u, v, w, t
  integer                  :: c, k, n_z, fu, iv
  real                     :: dz, nu_t, pr_t
  real,    allocatable     :: prof(:,:), vol(:)
  character(SL)            :: res_name
!==============================================================================!

  Grid => Flow % pnt_grid
  call Flow % Alias_Momentum(u, v, w)
  t => Flow % t

  ! Vertical spacing from the cell next to the ground (uniform grid)
  dz = HUGE
  do c = Cells_In_Domain()
    dz = min(dz, 2.0 * Grid % zc(c))
  end do
  call Global % Min_Real(dz)
  n_z = nint(Z_TOP / dz)

  call Flow % Grad_Variable(t)
  call Flow % Grad_Variable(u)
  call Flow % Grad_Variable(v)

  ! Columns: 1 u, 2 v, 3 theta, 4 w, 5 uw, 6 vw, 7 wt (resolved, still
  ! raw products), 8 uw_sgs, 9 vw_sgs, 10 wt_sgs, 11 u^2+v^2+w^2, 12 nu_t
  allocate(prof(n_z, NV));  prof = 0.0
  allocate(vol (n_z));      vol  = 0.0

  do c = Cells_In_Domain()
    k = min(max(int(Grid % zc(c) / dz) + 1, 1), n_z)
    nu_t = Turb % vis_t(c) / Flow % density(c)
    pr_t = Turb % Prandtl_Turb(c)
    vol(k)     = vol(k) + Grid % vol(c)
    prof(k, 1) = prof(k, 1) + Grid % vol(c) * u % n(c)
    prof(k, 2) = prof(k, 2) + Grid % vol(c) * v % n(c)
    prof(k, 3) = prof(k, 3) + Grid % vol(c) * t % n(c)
    prof(k, 4) = prof(k, 4) + Grid % vol(c) * w % n(c)
    prof(k, 5) = prof(k, 5) + Grid % vol(c) * u % n(c) * w % n(c)
    prof(k, 6) = prof(k, 6) + Grid % vol(c) * v % n(c) * w % n(c)
    prof(k, 7) = prof(k, 7) + Grid % vol(c) * t % n(c) * w % n(c)
    prof(k, 8) = prof(k, 8) - Grid % vol(c) * nu_t * u % z(c)
    prof(k, 9) = prof(k, 9) - Grid % vol(c) * nu_t * v % z(c)
    prof(k,10) = prof(k,10) - Grid % vol(c) * nu_t / pr_t * t % z(c)
    prof(k,11) = prof(k,11) + Grid % vol(c)                         &
               * (u % n(c)**2 + v % n(c)**2 + w % n(c)**2)
    prof(k,12) = prof(k,12) + Grid % vol(c) * nu_t
  end do

  do k = 1, n_z
    call Global % Sum_Real(vol(k))
    do iv = 1, NV
      call Global % Sum_Real(prof(k, iv))
    end do
    prof(k,:) = prof(k,:) / max(vol(k), TINY)
  end do

  ! Turn raw products into covariances
  do k = 1, n_z
    prof(k, 5)  = prof(k, 5) - prof(k, 1) * prof(k, 4)
    prof(k, 6)  = prof(k, 6) - prof(k, 2) * prof(k, 4)
    prof(k, 7)  = prof(k, 7) - prof(k, 3) * prof(k, 4)
    prof(k, 11) = 0.5 * (prof(k, 11) - prof(k, 1)**2 - prof(k, 2)**2  &
                                      - prof(k, 4)**2)
  end do

  if(First_Proc()) then
    call File % Set_Name(res_name, time_step = Time % Curr_Dt(),  &
                         extension = '-prof.dat')
    call File % Open_For_Writing_Ascii(res_name, fu)
    write(fu, '(a,es14.6)') '# time [s] = ', Time % Get_Time()
    write(fu, '(a)') '#  z [m]  u  v  theta  w  uw_res  vw_res  wt_res' //  &
                     '  uw_sgs  vw_sgs  wt_sgs  tke_res  nu_t'
    do k = 1, n_z
      write(fu, '(13es14.6)') (k - 0.5) * dz, prof(k, 1:NV)
    end do
    close(fu)
  end if

  deallocate(prof, vol)

  end subroutine
