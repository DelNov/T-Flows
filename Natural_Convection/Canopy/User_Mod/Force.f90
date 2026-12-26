!==============================================================================!
  subroutine User_Mod_Force(Flow, Por, ui, a_matrix, b_vector)
!------------------------------------------------------------------------------!
!   Canopy (porosity) model of the buildings on a flat mesh: form drag of the  !
!   buildings, distributed over the canopy [0, URB_CANOPY_HEIGHT]:             !
!                                                                              !
!     f_i = - rho C_d a |u| u_i        (per unit total volume)                 !
!                                                                              !
!   with the frontal area density a = lambda_f / H.  The force per unit plan   !
!   area, integrated over the canopy, is then rho C_d lambda_f |u| u_i.        !
!   C_d is URB_CANOPY_CD for u and v, and URB_CANOPY_CD_W for w (vertical      !
!   walls give no form drag on w; default 0).  The drag is implicit (added     !
!   to the diagonal), with |u| from the latest iterate.                        !
!   With URB_CANOPY_CD_TOP >= 0, C_d for u and v varies linearly from          !
!   URB_CANOPY_CD at z = 0 to URB_CANOPY_CD_TOP at z = H (from the pressure    !
!   forces on the buildings in the city LES, C_d falls with height).           !
!   It is computed from the resolved velocity (LES), as is usual for canopy    !
!   models.  Off when URB_CANOPY_MODEL is not yes.                             !
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  type(Field_Type)    :: Flow
  type(Porosity_Type) :: Por
  type(Var_Type)      :: ui        ! velocity component
  type(Matrix_Type)   :: a_matrix  ! system matrix
  real, dimension(:)  :: b_vector  ! right hand side vector
!----------------------------------[Locals]------------------------------------!
  type(Grid_Type), pointer :: Grid
  integer                  :: c
  real                     :: cd, cd_c, u_mag, zr
!==============================================================================!

  ! Take aliases
  Grid => Flow % pnt_grid

  call User_Mod_Urban_Setup(Flow)

  if(.not. urb_canopy) return

  cd = urb_cn_cd
  if(ui % name .eq. 'W') cd = urb_cn_cd_w
  if(cd <= 0.0) return

  do c = Cells_In_Domain()
    if(urb_cn_fz(c) <= 0.0) cycle
    cd_c = cd
    if(ui % name .ne. 'W' .and. urb_cn_cd_top >= 0.0) then
      zr   = min(1.0, max(0.0, Grid % zc(c) / urb_cn_h))
      cd_c = urb_cn_cd + (urb_cn_cd_top - urb_cn_cd) * zr
    end if
    u_mag = sqrt(Flow % u % n(c)**2 + Flow % v % n(c)**2 + Flow % w % n(c)**2)
    a_matrix % val(a_matrix % dia(c)) = a_matrix % val(a_matrix % dia(c))  &
                       + Flow % density(c) * cd_c * urb_cn_a * u_mag        &
                       * urb_cn_fz(c) * Grid % vol(c)
  end do

  end subroutine
