!==============================================================================!
  subroutine Profiles_Save_Interval(Control, val, verbose)
!------------------------------------------------------------------------------!
!>  Reads the interval of physical time [s] at which User_Mod_Save_Profiles
!>  is called, for light-weight output such as plane-averaged profiles,
!>  more frequent than the results.  Zero (the default) switches it off.
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  class(Control_Type) :: Control  !! parent class
  real                :: val      !! profiles save interval [s]
  logical,   optional :: verbose  !! controls output verbosity
!==============================================================================!

  call Control % Read_Real_Item('PROFILES_SAVE_INTERVAL', 0.0, val, verbose)

  end subroutine
