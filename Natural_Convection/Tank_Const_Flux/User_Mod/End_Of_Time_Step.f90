!==============================================================================!
  subroutine User_Mod_End_Of_Time_Step(Flow, Turb, Vof, Swarm,  &
                                       n_stat_t, n_stat_p)
!------------------------------------------------------------------------------!
!   Mass budget of the passive scalar C_01, every time step, appended to       !
!   <name>-scalar-mass.dat:                                                    !
!                                                                              !
!   M      = integral of C dV over the domain                                  !
!   M_exp  = expected mass, the same discrete time integration as C:           !
!            1.5 M^n+1 - 2 M^n + 0.5 M^n-1 = dt (Q_on - F_out)  (parabolic)    !
!            M^n+1 - M^n                   = dt (Q_on - F_out)  (linear)       !
!            with F_out the advective outflow through the boundaries, so       !
!            that rel_err measures conservation inside the domain only         !
!   M_out  = cumulative outflow through boundaries (pressure top), dt * F_out  !
!   M_rel  = Q (t - t_rel), the continuous release                             !
!   min(C), number of cells with C < 0 and max(C) for boundedness              !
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
  integer                  :: c, c1, c2, s, reg, n_neg, fu
  real                     :: mass, f_out, c_min, c_max, q_on, dt, m_new
  real                     :: m_rel
  character(SL)            :: name_out
  logical                  :: there
!==============================================================================!


  if(Flow % n_scalars < 1) return

  ! Take aliases
  Grid => Flow % pnt_grid
  phi  => Flow % scalar(1)
  dt   =  Flow % dt

  call User_Mod_Scalar_Source_Setup(Flow)

  !--------------------------------------!
  !   Mass, boundedness and outflow      !
  !--------------------------------------!
  mass  = 0.0
  n_neg = 0
  c_min =  HUGE
  c_max = -HUGE
  do c = Cells_In_Domain()
    mass  = mass + phi % n(c) * Grid % vol(c)
    c_min = min(c_min, phi % n(c))
    c_max = max(c_max, phi % n(c))
    if(phi % n(c) < 0.0) n_neg = n_neg + 1
  end do

  ! Advective flux through boundary faces (v_flux > 0 leaves the domain)
  f_out = 0.0
  do reg = Boundary_Regions()
    do s = Faces_In_Region(reg)
      c1 = Grid % faces_c(1,s)
      c2 = Grid % faces_c(2,s)
      if(c1 <= Grid % n_cells - Grid % Comm % n_buff_cells) then
        f_out = f_out + Flow % v_flux % n(s) * phi % n(c2)
      end if
    end do
  end do

  call Global % Sum_Real(mass)
  call Global % Sum_Real(f_out)
  call Global % Sum_Int (n_neg)
  call Global % Min_Real(c_min)
  call Global % Max_Real(c_max)

  q_on = 0.0
  if(User_Mod_Scalar_Source_On(Flow)) q_on = src_q

  ! Expected mass; start from what is in the domain at the first call,
  ! at this (n+1) and at the previous (n) time level
  if(.not. mass_ready) then
    mass_exp_o = 0.0
    do c = Cells_In_Domain()
      mass_exp_o = mass_exp_o + phi % o(c) * Grid % vol(c)
    end do
    call Global % Sum_Real(mass_exp_o)
    mass_exp   = mass
    mass_out   = dt * f_out
    mass_ready = .true.
  else
    if(phi % td_scheme .eq. PARABOLIC) then
      m_new = (2.0 * mass_exp - 0.5 * mass_exp_o + dt * (q_on - f_out)) / 1.5
    else
      m_new = mass_exp + dt * (q_on - f_out)
    end if
    mass_exp_o = mass_exp
    mass_exp   = m_new
    mass_out   = mass_out + dt * f_out
  end if

  m_rel = src_q * max(Time % Get_Time() - src_t_rel, 0.0)

  !-------------------!
  !   Write it out    !
  !-------------------!
  if(First_Proc()) then
    call File % Set_Name(name_out, appendix = '-scalar-mass', extension = '.dat')
    inquire(file = name_out, exist = there)
    open(newunit = fu, file = name_out, position = 'append')
    if(.not. there) then
      write(fu, '(a)') '# Passive scalar C_01 (numerical tracer) mass budget,' //  &
                       ' every time step'
      write(fu, '(a)') '#  1 t [s]  2 M  3 M_exp (same time scheme, net of' //  &
                       ' outflow)  4 (M-M_exp)/max(M_exp)  5 M_out (cumulative' // &
                       ' boundary outflow)  6 Q(t-t_rel)  7 (M+M_out-Q(t-t_rel))' // &
                       '/(Q(t-t_rel))  8 min(C)  9 n(C<0)  10 max(C)'
    end if
    write(fu, '(f12.5, 5es22.13e3, es14.5e3, es22.13e3, i10, es22.13e3)')        &
          Time % Get_Time(), mass, mass_exp,                              &
          (mass - mass_exp) / max(abs(mass_exp), TINY), mass_out, m_rel,  &
          (mass + mass_out - m_rel) / max(m_rel, TINY),                   &
          c_min, n_neg, c_max
    close(fu)
  end if

  end subroutine
