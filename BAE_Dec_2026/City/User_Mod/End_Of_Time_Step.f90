!==============================================================================!
  subroutine User_Mod_End_Of_Time_Step(Flow, Turb, Vof, Swarm,  &
                                       n_stat_t, n_stat_p)
!------------------------------------------------------------------------------!
!   Mass budget of the passive scalars, every time step, appended to           !
!   <name>-scalar-mass.dat, for each scalar:                                   !
!                                                                              !
!   M      = integral of C dV over the domain                                  !
!   M_exp  = expected mass, the same discrete time integration as C:           !
!            1.5 M^n+1 - 2 M^n + 0.5 M^n-1 = dt (Q_on - F_out)  (parabolic)    !
!            M^n+1 - M^n                   = dt (Q_on - F_out)  (linear)       !
!            with F_out the advective outflow through the boundaries, so       !
!            that (M - M_exp)/M_exp measures conservation inside the domain    !
!   M_out  = cumulative outflow through the boundaries (top)                   !
!   n(C<0) = number of cells with negative C                                   !
!                                                                              !
!   Then the statistics (Statistics.f90): phase averages, slices and plume     !
!   diagnostics.                                                               !
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  type(Field_Type), target :: Flow
  type(Turb_Type),  target :: Turb
  type(Vof_Type),   target :: Vof
  type(Swarm_Type), target :: Swarm
  integer,      intent(in) :: n_stat_t  ! start time step for Turb. stat.
  integer,      intent(in) :: n_stat_p  ! start time step for Swarm. stat.
!-----------------------------------[Locals]-----------------------------------!
  type(Grid_Type), pointer :: Grid
  type(Var_Type),  pointer :: phi
  integer                  :: c, c1, c2, s, reg, fu, sc, ns
  integer                  :: n_neg(N_URB_SC)
  real                     :: mass(N_URB_SC), f_out(N_URB_SC), q_on, dt, m_new
  character(SL)            :: name_out
  logical                  :: there
!==============================================================================!

  if(Flow % n_scalars < 1) return

  ! Take aliases
  Grid => Flow % pnt_grid
  dt   =  Flow % dt
  ns   =  min(Flow % n_scalars, N_URB_SC)

  call User_Mod_Urban_Setup(Flow)

  do sc = 1, ns
    phi => Flow % scalar(sc)

    mass (sc) = 0.0
    n_neg(sc) = 0
    do c = Cells_In_Domain()
      mass(sc) = mass(sc) + phi % n(c) * Grid % vol(c)
      if(phi % n(c) < 0.0) n_neg(sc) = n_neg(sc) + 1
    end do

    ! Advective flux through boundary faces (v_flux > 0 leaves the domain)
    f_out(sc) = 0.0
    do reg = Boundary_Regions()
      do s = Faces_In_Region(reg)
        c1 = Grid % faces_c(1,s)
        c2 = Grid % faces_c(2,s)
        if(c1 <= Grid % n_cells - Grid % Comm % n_buff_cells) then
          f_out(sc) = f_out(sc) + Flow % v_flux % n(s) * phi % n(c2)
        end if
      end do
    end do

    call Global % Sum_Real(mass(sc))
    call Global % Sum_Real(f_out(sc))
    call Global % Sum_Int (n_neg(sc))

    q_on = 0.0
    if(User_Mod_Urban_Source_On(Flow)) q_on = User_Mod_Urban_Rate(Flow, sc)

    if(.not. urb_mass_ready) then
      urb_m_exp_o(sc) = 0.0
      do c = Cells_In_Domain()
        urb_m_exp_o(sc) = urb_m_exp_o(sc) + phi % o(c) * Grid % vol(c)
      end do
      call Global % Sum_Real(urb_m_exp_o(sc))
      urb_m_exp(sc) = mass(sc)
      urb_m_out(sc) = dt * f_out(sc)
    else
      if(phi % td_scheme .eq. PARABOLIC) then
        m_new = (2.0 * urb_m_exp(sc) - 0.5 * urb_m_exp_o(sc)  &
              + dt * (q_on - f_out(sc))) / 1.5
      else
        m_new = urb_m_exp(sc) + dt * (q_on - f_out(sc))
      end if
      urb_m_exp_o(sc) = urb_m_exp(sc)
      urb_m_exp  (sc) = m_new
      urb_m_out  (sc) = urb_m_out(sc) + dt * f_out(sc)
    end if
  end do
  urb_mass_ready = .true.

  !-------------------!
  !   Write it out    !
  !-------------------!
  if(First_Proc()) then
    call File % Set_Name(name_out, appendix = '-scalar-mass', extension = '.dat')
    inquire(file = name_out, exist = there)
    open(newunit = fu, file = name_out, position = 'append')
    if(.not. there) then
      write(fu, '(a)') '# Passive scalars mass budget, every time step'
      write(fu, '(a)') '#  1 t [s], then for each scalar: M, (M-M_exp)/M_exp,' //  &
                       ' M_out (cumulative outflow), n(C<0)'
    end if
    write(fu, '(f12.4, 3(3es16.7e3, i9))') Time % Get_Time(),            &
          (mass(sc), (mass(sc) - urb_m_exp(sc))                       &
                     / max(abs(urb_m_exp(sc)), TINY),                 &
           urb_m_out(sc), n_neg(sc), sc = 1, ns)
    close(fu)
  end if

  !----------------!
  !   Statistics   !
  !----------------!
  call User_Mod_Urban_Stat_Setup(Flow)
  call User_Mod_Urban_Phase (Flow, Turb)
  call User_Mod_Urban_Slices(Flow, Turb)
  call User_Mod_Urban_Plume (Flow, Turb)

  end subroutine
