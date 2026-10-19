!==============================================================================!
  subroutine User_Mod_Source(Flow, phi, a_matrix, b_vector)
!------------------------------------------------------------------------------!
!   GABLS1 damping layer for potential temperature: above 300 m, it is         !
!   relaxed to the initial profile, in the same way as velocities.             !
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  type(Field_Type),  target :: Flow
  type(Var_Type),    target :: phi
  type(Matrix_Type)         :: a_matrix
  real, dimension(:)        :: b_vector
!------------------------------[Local parameters]------------------------------!
# include "Gabls1_Params.f90"
!-----------------------------------[Locals]-----------------------------------!
  type(Grid_Type), pointer :: Grid
  integer                  :: c
  real                     :: z, alpha, t_target, coef
!==============================================================================!

  if(phi % name .ne. 'T') return

  Grid => Flow % pnt_grid

  do c = Cells_In_Domain()
    z = Grid % zc(c)
    if(z > Z_SPONGE) then
      alpha    = sin(0.5 * PI * (z - Z_SPONGE) / (Z_TOP - Z_SPONGE))**2  &
               / TAU_SPONGE
      t_target = THETA_0 + GAMMA_T * max(z - Z_MIX, 0.0)
      coef     = Flow % density(c) * Flow % capacity(c) * alpha * Grid % vol(c)
      a_matrix % val(a_matrix % dia(c)) = a_matrix % val(a_matrix % dia(c))  &
                                        + coef
      b_vector(c) = b_vector(c) + coef * t_target
    end if
  end do

  end subroutine
