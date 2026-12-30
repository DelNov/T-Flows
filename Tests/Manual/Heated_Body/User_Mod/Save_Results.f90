!==============================================================================!
  subroutine User_Mod_Save_Results(Flow, Turb, Vof, Swarm, domain)
!------------------------------------------------------------------------------!
!   Saves distribution of local Nusselt number around the body in the file    !
!   "problem_name-nu-local-ts??????.dat".  Angle theta is measured from the    !
!   front stagnation point (upstream, negative x axis), positive on the upper !
!   side (y > 0) and negative on the lower side.                               !
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  type(Field_Type), target :: Flow
  type(Turb_Type),  target :: Turb
  type(Vof_Type),   target :: Vof
  type(Swarm_Type), target :: Swarm
  integer,          optional  :: domain
!------------------------------[Local parameters]------------------------------!
  real,    parameter :: L_REF  = 1.0  ! characteristic length (mean diameter)
  real,    parameter :: T_INF  = 0.0  ! free stream temperature
  integer, parameter :: N_BINS = 90   ! number of 4 degree wide angular bins
!-----------------------------------[Locals]-----------------------------------!
  type(Grid_Type), pointer :: Grid
  type(Var_Type),  pointer :: t
  integer                  :: c1, c2, s, reg, fu, i
  real                     :: d_n, theta
  real                     :: nu_s(N_BINS), the_s(N_BINS), x_s(N_BINS), y_s(N_BINS)
  integer                  :: n_count(N_BINS)
  character(SL)            :: res_name
!==============================================================================!

  ! Don't save if this is intial condition, nothing is developed yet
  if(Time % Curr_Dt() .eq. 0) return

  ! Take aliases
  Grid => Flow % pnt_grid
  t    => Flow % t

  nu_s    = 0.0
  the_s   = 0.0
  x_s     = 0.0
  y_s     = 0.0
  n_count = 0

  !-------------------------------------------!
  !   Sum local Nusselt numbers in the bins   !
  !-------------------------------------------!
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

          ! Angle from the front stagnation point, in degrees
          theta = atan2(Grid % yc(c2), -Grid % xc(c2)) * 180.0 / PI
          i = min(N_BINS, int((theta + 180.0) / 360.0 * N_BINS) + 1)

          nu_s(i)    = nu_s(i) + (t % n(c2) - t % n(c1)) / d_n  &
                     * L_REF / (t % n(c2) - T_INF)
          the_s(i)   = the_s(i) + theta
          x_s(i)     = x_s(i)   + Grid % xc(c2)
          y_s(i)     = y_s(i)   + Grid % yc(c2)
          n_count(i) = n_count(i) + 1
        end if
      end do  ! faces in this region
    end if    ! region is called 'BODY'
  end do      ! through regions

  !-----------------------------------!
  !   Sum over all processors         !
  !-----------------------------------!
  do i = 1, N_BINS
    call Global % Sum_Int (n_count(i))
    call Global % Sum_Real(nu_s(i))
    call Global % Sum_Real(the_s(i))
    call Global % Sum_Real(x_s(i))
    call Global % Sum_Real(y_s(i))
  end do

  !-----------------------------------!
  !   Write from one processor only   !
  !-----------------------------------!
  if(First_Proc()) then
    call File % Set_Name(res_name, time_step=Time % Curr_Dt(),  &
                         appendix='-nu-local', extension='.dat')
    call File % Open_For_Writing_Ascii(res_name, fu)

    write(fu, '(a)') '#  1:theta [deg]  2:Nu_local  3:x  4:y  5:faces'
    do i = 1, N_BINS
      if(n_count(i) .ne. 0) then
        write(fu, '(4es15.6,i8)') the_s(i) / n_count(i),  &
                                  nu_s(i)  / n_count(i),  &
                                  x_s(i)   / n_count(i),  &
                                  y_s(i)   / n_count(i),  &
                                  n_count(i)
      end if
    end do

    close(fu)
  end if

  end subroutine
