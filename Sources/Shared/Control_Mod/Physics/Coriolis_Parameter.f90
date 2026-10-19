!==============================================================================!
  subroutine Coriolis_Parameter(Control, f_cor, verbose)
!------------------------------------------------------------------------------!
!>  Reads Coriolis parameter f = 2 Omega sin(latitude) [1/s] from the control
!>  file.  It acts about the vertical, defined by the gravitational vector.
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  class(Control_Type) :: Control  !! parent class
  real,   intent(out) :: f_cor    !! Coriolis parameter [1/s]
  logical,   optional :: verbose  !! controls output verbosity
!==============================================================================!

  call Control % Read_Real_Item('CORIOLIS_PARAMETER', 0.0, f_cor, verbose)

  end subroutine
