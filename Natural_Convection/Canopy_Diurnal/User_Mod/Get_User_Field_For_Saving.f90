!==============================================================================!
  subroutine User_Mod_Get_User_Field_For_Saving(Grid,                     &
                                                rank,                     &
                                                c_f, c_l, field_to_save,  &
                                                field_name)
!------------------------------------------------------------------------------!
!   Idealised city under a winter inversion.                                   !
!                                                                              !
!   The energy equation is solved for the potential temperature theta          !
!   (referenced to the ground), saved by T-Flows as "Temperature".  Here the   !
!   actual (absolute) temperature, the one a drone or a mast would measure,    !
!   is saved next to it:                                                       !
!                                                                              !
!     rank 1:  T       = theta   - (g/c_p) z                                   !
!     rank 2:  dT/dz   = dtheta/dz - g/c_p                                     !
!     rank 3:  w from the face fluxes (User_Mod_Urban_W_Face): free of the     !
!              checkerboard mode of the cell-centred w in the inversion        !
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  type(Grid_Type) :: Grid
  integer         :: rank                    ! user variable rank (1 - 60)
  integer         :: c_f, c_l
  real            :: field_to_save(c_f:c_l)
  character(SL)   :: field_name
!-----------------------------------[Locals]-----------------------------------!
  integer           :: c
  real, allocatable :: wf(:)
!==============================================================================!

  ! Pointers are set in Beginning_Of_Time_Step; nothing to save before
  if(.not. associated(urb_theta)) return

  if(rank .eq. 1) then
    do c = c_f, c_l
      field_to_save(c) = urb_theta(c) - urb_g_cp * Grid % zc(c)
    end do
    field_name = "Actual Temperature [C]"

  else if(rank .eq. 2) then
    do c = c_f, c_l
      field_to_save(c) = urb_theta_z(c) - urb_g_cp
    end do
    field_name = "Actual Temperature Gradient Z [K/m]"

  else if(rank .eq. 3) then
    if(.not. associated(urb_vflux)) return
    allocate(wf(-Grid % n_bnd_cells:Grid % n_cells))
    call User_Mod_Urban_W_Face(Grid, urb_vflux, wf)
    do c = c_f, c_l
      field_to_save(c) = wf(c)
    end do
    deallocate(wf)
    field_name = "W From Face Fluxes [m/s]"

  end if

  end subroutine
