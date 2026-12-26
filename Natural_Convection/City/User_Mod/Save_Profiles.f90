!==============================================================================!
  subroutine User_Mod_Save_Profiles(Flow, Turb, Vof, Swarm, domain)
!------------------------------------------------------------------------------!
!   Called each PROFILES_SAVE_INTERVAL seconds of physical time (control       !
!   file); writes the horizontally averaged profiles (User_Mod_Profiles,       !
!   which is included in Save_Results.f90).                                    !
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  type(Field_Type), target :: Flow
  type(Turb_Type),  target :: Turb
  type(Vof_Type),   target :: Vof
  type(Swarm_Type), target :: Swarm
  integer,          optional  :: domain
!==============================================================================!

  call User_Mod_Profiles(Flow, Turb)

  end subroutine
