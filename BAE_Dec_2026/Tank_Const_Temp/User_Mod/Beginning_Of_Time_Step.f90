!==============================================================================!
  subroutine User_Mod_Beginning_Of_Time_Step(Flow, turb, Vof, Swarm)
!------------------------------------------------------------------------------!
!   This function is called at the beginning of time step.                     !
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  type(Field_Type),    target :: Flow
  type(Turb_Type),     target :: turb
  type(Vof_Type),      target :: Vof
  type(Swarm_Type),    target :: Swarm
!-----------------------------------[Locals]-----------------------------------!
  type(Grid_Type), pointer :: Grid
  type(Var_Type),  pointer :: u, v, w, t, phi
  type(Var_Type),  pointer :: kin, eps, zeta, f22
  integer                  :: c, sc, c1, c2, s, reg
  real                     :: kin_vis, day_time, t_ref, t_now, n_ref, tau
!==============================================================================!

  ! Take aliases
  Grid => Flow % pnt_grid
  call Flow % Alias_Energy  (t)
  call Flow % Alias_Momentum(u, v, w)

  if(Time % Curr_Dt() == 1) then
    do c = 1, Grid % n_cells
      t % n(c)  = 21.5 + 45.0 * Grid % zc(c)
      t % o(c)  = t % n(c)
      t % oo(c) = t % n(c)
    end do
  end if

  do c = 1, Grid % n_cells
    if(grid % zc(c) > Flow % buoy_cutoff_z) then
      t % n(c)  = 21.5 + 45.0 * Grid % zc(c)
      t % o(c)  = t % n(c)
      t % oo(c) = t % n(c)
    end if
  end do

  end subroutine

