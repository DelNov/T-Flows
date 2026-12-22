!==============================================================================!
  subroutine User_Mod_Nu(Flow, Turb)
!------------------------------------------------------------------------------!
!   Subroutine computes Deardorff normalized heat flux for penetrative          !
!   convection case.                                                           !
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  type(Field_Type), target :: Flow
  type(Turb_Type),  target :: Turb
!-----------------------------------[Locals]-----------------------------------!
  type(Var_Type),  pointer :: t
  type(Grid_Type), pointer :: Grid

  integer                  :: reg, s, c1, c2
  integer                  :: n_p
  integer                  :: fu

  character(SL)            :: res_name

  real                     :: dens_const, visc_const
  real                     :: capa_const, cond_const
  real                     :: t_w, t_bo, t_bm

  real                     :: rho, mu, cp, lambda
  real                     :: beta, grav
  real                     :: nu, kappa

  real                     :: q_wall
  real                     :: delta_t_bottom
  real                     :: dtdz_initial
  real                     :: h_over_rhoc
  real                     :: h_norm
!==============================================================================!

  ! Take aliases
  Grid => Flow % pnt_grid
  t    => Flow % t

  ! Get constant physical properties
  call Control % Mass_Density        (dens_const)
  call Control % Dynamic_Viscosity   (visc_const)
  call Control % Heat_Capacity       (capa_const)
  call Control % Thermal_Conductivity(cond_const)

  ! Initialize
  t_w = 0.0
  n_p = 0
  q_wall = 0.0

  ! Average bottom wall temperature
  do reg = Boundary_Regions()
    if(Grid % region % name(reg) .eq. 'BOTTOM') then
      do s = Faces_In_Region(reg)
        c1 = Grid % faces_c(1,s)
        c2 = Grid % faces_c(2,s)

        t_w    = t_w + t % n(c2)
        q_wall = q_wall + t % q(c2)  
        n_p    = n_p + 1
      end do
    end if
  end do

  call Global % Sum_Real(t_w)
  call Global % Sum_Real(q_wall)
  call Global % Sum_Int(n_p)

  if(n_p > 0) then
    t_w    = t_w / real(n_p)
    q_wall = q_wall / real(n_p)
  else
    if(First_Proc()) then
      print *, '# Error in User_Mod_Nu: no faces found in BOTTOM region.'
    end if
    return
  end if

  ! Initial and mean bottom temperatures
  ! (t_bo matches T_b0 = 21.5 from Deardorff, Willis & Lilly (1969),
  ! table 1, experiment A - was 21.3 here, inconsistent with the same
  ! constant in Profiles.f90's t_b0)
  t_bo = 21.5
  t_bm = t_w

  ! Physical properties
  rho    = dens_const
  mu     = visc_const
  cp     = capa_const
  lambda = cond_const
  beta   = Flow % beta
  grav   = abs(Flow % grav_z)

  ! Derived properties
  nu    = mu / rho
  kappa = lambda / (rho * cp)

  ! Problem parameters
  delta_t_bottom = t_bm - t_bo
  dtdz_initial   = 45.0        ! [K/m], initial stable temperature gradient

  ! IMPORTANT:
  ! q_wall must be defined in [W/m2].
  ! If you impose constant heat flux, put that value here.
  ! If you impose wall temperature, q_wall has to be computed from the wall gradient.

  h_over_rhoc = q_wall / (rho * cp)

!  if(delta_t_bottom > 0.0 .and. dtdz_initial > 0.0 .and. h_over_rhoc /= 0.0) then

    h_norm = h_over_rhoc                                      &
           * (grav * beta * kappa**2 / nu)**(-1.0/3.0)       &
           * delta_t_bottom**(-4.0/3.0)                      !&
!           * dtdz_initial**( 1.0/3.0)
!    write(*,*) h_norm
!  else
!    h_norm = 0.0
!  end if

  call File % Set_Name(res_name,                      &
                       time_step = Time % Curr_Dt(),  &
                       appendix  = '-Nu',             &
                       extension = '.dat')

  call File % Open_For_Writing_Ascii(res_name, fu)

  write(fu,*) '# time_step, time (sec), T_wall_average, q_wall, H_norm'
  write(fu,'(i8,4es15.5e3)') Time % Curr_Dt(), Time % Get_Time(), t_w, q_wall, h_norm
  close(fu)

  end subroutine
