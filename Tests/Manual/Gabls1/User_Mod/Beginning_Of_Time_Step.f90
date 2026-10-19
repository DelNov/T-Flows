!==============================================================================!
  subroutine User_Mod_Beginning_Of_Time_Step(Flow, Turb, Vof, Swarm)
!------------------------------------------------------------------------------!
!   GABLS1 surface cooling: theta at the ground decreases by 0.25 K/h.         !
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  type(Field_Type), target :: Flow
  type(Turb_Type),  target :: Turb
  type(Vof_Type),   target :: Vof
  type(Swarm_Type), target :: Swarm
!------------------------------[Local parameters]------------------------------!
# include "Gabls1_Params.f90"
!-----------------------------------[Locals]-----------------------------------!
  type(Grid_Type), pointer :: Grid
  integer                  :: reg, c2
  real                     :: theta_s
  character(SL)            :: name
!==============================================================================!

  Grid => Flow % pnt_grid

  theta_s = THETA_0 - COOL_RATE * Time % Get_Time() / 3600.0

  do reg = Boundary_Regions()
    name = Grid % region % name(reg)
    call String % To_Upper_Case(name)
    if(name .eq. 'GROUND') then
      do c2 = Cells_In_Region(reg)
        Flow % t % b(c2) = theta_s
        Flow % t % n(c2) = theta_s
      end do
    end if
  end do

  end subroutine
