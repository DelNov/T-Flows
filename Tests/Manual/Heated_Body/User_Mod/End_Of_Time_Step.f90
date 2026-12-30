!==============================================================================!
  subroutine User_Mod_End_Of_Time_Step(Flow, Turb, Vof, Swarm,  &
                                       n_stat_t, n_stat_p)
!------------------------------------------------------------------------------!
!   Computes the surface averaged Nusselt number at the heated body and       !
!   appends it, together with the time, to the file "problem_name-nu.dat".    !
!                                                                              !
!   Heat transfer coefficient is defined with free stream temperature:        !
!                                                                              !
!     q_w = lambda (T_w - T_P) / d_n,   h = q_w / (T_w - T_INF),               !
!     Nu  = h L / lambda                                                       !
!                                                                              !
!   where d_n is the distance of the wall cell centre from the wall, measured  !
!   along the wall normal.                                                     !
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
  real, parameter :: L_REF = 1.0  ! characteristic length (mean diameter)
  real, parameter :: T_INF = 0.0  ! free stream temperature
!-----------------------------------[Locals]-----------------------------------!
  type(Grid_Type), pointer :: Grid
  type(Var_Type),  pointer :: t
  integer                  :: c1, c2, s, reg, fu
  real                     :: d_n, nu, q, area, lambda
  character(SL)            :: res_name
!==============================================================================!

  ! Take aliases
  Grid => Flow % pnt_grid
  t    => Flow % t

  !-------------------------------------------!
  !   Integrate heat flux over the body       !
  !-------------------------------------------!
  nu   = 0.0
  q    = 0.0
  area = 0.0

  do reg = Boundary_Regions()
    if(Grid % region % name(reg) .eq. 'BODY') then
      do s = Faces_In_Region(reg)
        c1 = Grid % faces_c(1,s)
        c2 = Grid % faces_c(2,s)

        if(Cell_In_This_Proc(c1)) then
          d_n = abs(  (Grid % xc(c2) - Grid % xc(c1)) * Grid % sx(s)  &
                    + (Grid % yc(c2) - Grid % yc(c1)) * Grid % sy(s)  &
                    + (Grid % zc(c2) - Grid % zc(c1)) * Grid % sz(s)) &
              / Grid % s(s)
          lambda = Flow % conductivity(c1)

          area = area + Grid % s(s)
          q    = q    + Grid % s(s) * lambda * (t % n(c2) - t % n(c1)) / d_n
          nu   = nu   + Grid % s(s) * (t % n(c2) - t % n(c1)) / d_n  &
                      * L_REF / (t % n(c2) - T_INF)
        end if
      end do  ! faces in this region
    end if    ! region is called 'BODY'
  end do      ! through regions

  call Global % Sum_Real(area)
  call Global % Sum_Real(q)
  call Global % Sum_Real(nu)

  nu = nu / area

  !-------------------------------------!
  !   Write from one processor only     !
  !-------------------------------------!
  if(First_Proc()) then
    call File % Set_Name(res_name, appendix='-nu', extension='.dat')
    open(newunit=fu, file=res_name, position='append')
    if(Time % Curr_Dt() .eq. 1) then
      write(fu, '(a)') '#  1:time_step  2:time  3:Nu_avg  4:Q_total  5:area'
    end if
    write(fu, '(i10,4es15.6)') Time % Curr_Dt(), Time % Get_Time(),  &
                               nu, q, area
    close(fu)

    print '(a,es12.4)', ' # Body averaged Nusselt number : ', nu
  end if

  end subroutine
