!==============================================================================!
  subroutine Grad_Gauss(Flow, Grid, phi_f, phi_x, phi_y, phi_z)
!------------------------------------------------------------------------------!
!>  Calculates gradient of generic variable phi by the Gauss' theorem
!>  and stores its three components in arrays phi_x, phi_y and phi_z.
!>  This subroutine refreshes the buffers of the variable before calculating
!>  the gradients, and of the calculated gradient components.
!------------------------------------------------------------------------------!
!   Notes                                                                      !
!                                                                              !
!   * It heavily relies on the accuracy of values in faces, which are not      !
!     calculated here, and the primary use of this function is to be used as   !
!     embedded in an iterative algorithm which also updates face values.       !
!   * See also it's sister function Interpolate_To_Faces from this module,     !
!     and its parent function Grad_Gauss_Variable, also from this module.      !
!   * With OpenMP, this procedure got a speedup of 3.5 on 1M mesh & 4 threads. !
!------------------------------------------------------------------------------!
  implicit none
!--------------------------------[Arguments]-----------------------------------!
  class(Field_Type), target :: Flow  !! parent flow object
  type(Grid_Type),   target :: Grid  !! grid object
  real                      :: phi_f(1:Grid % n_faces)
    !! face values of the field whose gradients are being calculated
  real                      :: phi_x( -Grid % n_bnd_cells:Grid % n_cells)
    !! x component of the calculated gradient
  real                      :: phi_y( -Grid % n_bnd_cells:Grid % n_cells)
    !! y component of the calculated gradient
  real                      :: phi_z( -Grid % n_bnd_cells:Grid % n_cells)
    !! z component of the calculated gradient
!----------------------------------[Locals]------------------------------------!
  real,    contiguous, pointer :: sx(:), sy(:), sz(:), vol(:)
  integer, contiguous, pointer :: faces_c(:,:), cells_f(:,:), cells_n_faces(:)
  integer                      :: s, c1, c, i_fac
  real                         :: sgn, gx, gy, gz
!------------------------[Avoid unused parent warning]-------------------------!
  Unused(Flow)
!==============================================================================!

  call Profiler % Start('Grad_Gauss')

  ! Take alias
  ! OpenMP doesn't unerstand Fortran's members (%), that's ...
  ! ... why aliases for faces_c, cells_f, sx, sy, sz and vol are needed
  faces_c       => Grid % faces_c
  cells_f       => Grid % cells_f
  cells_n_faces => Grid % cells_n_faces
  sx            => Grid % sx
  sy            => Grid % sy
  sz            => Grid % sz
  vol           => Grid % vol

  !-----------------------------------------------!
  !   Update gradients from the values at faces   !
  !-----------------------------------------------!

  !-------------------------------------------------------------------------!
  !   Browse through cells, and through the faces of each cell, so that     !
  !   each thread writes only into its own cell.  (Browsing through faces   !
  !   and adding to both c1 and c2 was a race condition with OpenMP.)       !
  !   Face normal points from c1 to c2, hence the sign: minus for c1 (and   !
  !   for all boundary faces, where the cell inside is always c1), plus     !
  !   for c2.  The minus in front of all is applied at the end, as before.  !
  !-------------------------------------------------------------------------!
  !$omp parallel do                                                  &
  !$omp private(c, i_fac, s, c1, sgn, gx, gy, gz)                   &
  !$omp shared(cells_n_faces, cells_f, faces_c,                     &
  !$omp        phi_f, phi_x, phi_y, phi_z, sx, sy, sz, vol)
  do c = Cells_In_Domain()
    gx = 0.0
    gy = 0.0
    gz = 0.0

    do i_fac = 1, cells_n_faces(c)
      s  = cells_f(i_fac, c)
      c1 = faces_c(1,s)

      sgn = 1.0
      if(c .eq. c1) sgn = -1.0

      gx = gx + sgn * phi_f(s) * sx(s)
      gy = gy + sgn * phi_f(s) * sy(s)
      gz = gz + sgn * phi_f(s) * sz(s)
    end do

    phi_x(c) = -gx / vol(c)
    phi_y(c) = -gy / vol(c)
    phi_z(c) = -gz / vol(c)
  end do
  !$omp end parallel do

  call Profiler % Stop('Grad_Gauss')

  end subroutine
