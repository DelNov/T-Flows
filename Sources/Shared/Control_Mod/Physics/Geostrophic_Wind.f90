!==============================================================================!
  subroutine Geostrophic_Wind(Control, ug, vg, wg, verbose)
!------------------------------------------------------------------------------!
!>  Reads components of geostrophic wind [m/s] from the control file.  It
!>  defines large-scale pressure gradient balancing Coriolis force.
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  class(Control_Type) :: Control     !! parent class
  real,   intent(out) :: ug, vg, wg  !! geostrophic wind components [m/s]
  logical,   optional :: verbose     !! controls output verbosity
!-----------------------------------[Locals]-----------------------------------!
  real :: def(3)
  real :: val(3)
!==============================================================================!

  data def / 0.0, 0.0, 0.0 /

  call Control % Read_Real_Vector('GEOSTROPHIC_WIND', 3, def, val, verbose)

  ug = val(1)
  vg = val(2)
  wg = val(3)

  end subroutine
