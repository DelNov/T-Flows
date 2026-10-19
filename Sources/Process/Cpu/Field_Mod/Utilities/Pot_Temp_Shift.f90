!==============================================================================!
  real function Pot_Temp_Shift(Flow, c)
!------------------------------------------------------------------------------!
!>  Returns the difference between potential and actual temperature in cell
!>  (or boundary cell) "c", i.e. theta - T = (g/cp) * (h - h_ref), where the
!>  height h is measured against the gravitational vector.  If potential
!>  temperature is not used, it returns zero, so it can be called always.
!------------------------------------------------------------------------------!
!   Note                                                                       !
!                                                                              !
!   * Energy equation in T-Flows has no pressure work term, so the variable    !
!     it transports is conserved in adiabatic vertical displacements, which    !
!     is the property of potential temperature.  Hence, when potential         !
!     temperature is engaged, Flow % t holds theta, and the actual (thermo-    !
!     dynamic) temperature is T = theta - Pot_Temp_Shift(Flow, c).             !
!   * Linear form is an approximation of theta = T (p_0/p)^(R/c_p) which is    !
!     accurate to within 0.1 K for heights up to approximately 1 km.           !
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  class(Field_Type), target, intent(in) :: Flow  !! parent flow object
  integer,                   intent(in) :: c     !! cell (or boundary cell)
!-----------------------------------[Locals]-----------------------------------!
  type(Grid_Type), pointer :: Grid
  real                     :: g_dot_r, g_mag
!==============================================================================!

  Pot_Temp_Shift = 0.0

  if(.not. Flow % potential_temperature) return

  Grid => Flow % pnt_grid

  g_mag   = sqrt(Flow % grav_x**2 + Flow % grav_y**2 + Flow % grav_z**2)
  g_dot_r = Flow % grav_x * Grid % xc(c)  &
          + Flow % grav_y * Grid % yc(c)  &
          + Flow % grav_z * Grid % zc(c)

  ! Height above the origin is -g.r/|g|, hence (g/cp)*(h - h_ref) gives:
  Pot_Temp_Shift = (-g_dot_r - g_mag * Flow % pot_temp_h_ref) / CP_DRY_AIR

  end function
