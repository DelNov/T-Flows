!==============================================================================!
  subroutine User_Mod_Force(Flow, Por, ui, a_matrix, b_vector)
!------------------------------------------------------------------------------!
!   GABLS1 damping layer: above 300 m, velocities are relaxed to geostrophic   !
!   wind (implicitly) with the rate increasing as sin^2 towards the top.       !
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  type(Field_Type)    :: Flow
  type(Porosity_Type) :: Por
  type(Var_Type)      :: ui        ! velocity component
  type(Matrix_Type)   :: a_matrix  ! system matrix
  real, dimension(:)  :: b_vector  ! right hand side vector
!------------------------------[Local parameters]------------------------------!
# include "Gabls1_Params.f90"
!-----------------------------------[Locals]-----------------------------------!
  type(Grid_Type), pointer :: Grid
  integer                  :: c
  real                     :: z, alpha, u_target, coef
!==============================================================================!

  Grid => Flow % pnt_grid

  u_target = 0.0
  if(ui % name .eq. 'U') u_target = U_GEO

  do c = Cells_In_Domain()
    z = Grid % zc(c)
    if(z > Z_SPONGE) then
      alpha = sin(0.5 * PI * (z - Z_SPONGE) / (Z_TOP - Z_SPONGE))**2  &
            / TAU_SPONGE
      coef  = Flow % density(c) * alpha * Grid % vol(c)
      a_matrix % val(a_matrix % dia(c)) = a_matrix % val(a_matrix % dia(c))  &
                                        + coef
      b_vector(c) = b_vector(c) + coef * u_target
    end if
  end do

  end subroutine
