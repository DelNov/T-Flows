!==============================================================================!
  subroutine Grad_Three_Components_No_Refresh(Flow, Grid, phi,  &
                                              phi_x, phi_y, phi_z)
!------------------------------------------------------------------------------!
!>  Calculates all three components of a gradient of generic variable phi by
!>  the least squares method, without refreshing the buffers.
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  class(Field_Type), target :: Flow  !! parent flow object
  type(Grid_Type),   target :: Grid  !! grid object
  real,    intent(in)       :: phi  (-Grid % n_bnd_cells:Grid % n_cells)
    !! field whose gradients are being calculated
  real,    intent(out)      :: phi_x(-Grid % n_bnd_cells:Grid % n_cells)
    !! calculated gradient component x
  real,    intent(out)      :: phi_y(-Grid % n_bnd_cells:Grid % n_cells)
    !! calculated gradient component y
  real,    intent(out)      :: phi_z(-Grid % n_bnd_cells:Grid % n_cells)
    !! calculated gradient component z
!-----------------------------------[Locals]-----------------------------------!
  real,    contiguous, pointer :: dx(:), dy(:), dz(:), d(:), grad_c2c(:,:)
  integer, contiguous, pointer :: faces_c(:,:), cells_f(:,:)
  integer, contiguous, pointer :: cells_n_faces(:), reg_type(:), at_cell(:)
  integer                      :: s, c, c1, c2, i_fac
  logical                      :: weighted
  real                         :: dphi, sx, sy, sz
!==============================================================================!

  ! Take alias
  ! OpenMP doesn't unerstand Fortran's members (%), that's why ...
  ! ... aliases for faces_c, cells_f, grad_c2c, dx, dy, dz, etc. are needed
  dx            => Grid % dx
  dy            => Grid % dy
  dz            => Grid % dz
  d             => Grid % d
  grad_c2c      => Flow % grad_c2c
  faces_c       => Grid % faces_c
  cells_f       => Grid % cells_f
  cells_n_faces => Grid % cells_n_faces
  reg_type      => Grid % region % type
  at_cell       => Grid % region % at_cell
  weighted      =  Flow % least_weighted

  !-------------------------------------------------------------------------!
  !   The least squares gradient in cell c is G_c * sum_s (dphi_s * d_s),   !
  !   where G_c is the (symmetric) inverse of the least squares matrix,     !
  !   stored in grad_c2c, and d_s the vector connecting cell centres.       !
  !                                                                         !
  !   The sums are gathered cell by cell, over the faces of each cell, so   !
  !   that each thread writes only into its own cell.  (Browsing through    !
  !   faces and adding to both c1 and c2 was a race condition with OpenMP;  !
  !   the GPU version computes gradients cell-wise for the same reason.)    !
  !   For a cell which is the second cell of face s, both dphi and d_s      !
  !   change sign, so their product is the same as for the first cell.      !
  !   The result is the same as with face-wise sums, up to round off.       !
  !-------------------------------------------------------------------------!

  ! Buffer cells are not computed here, they are refreshed by the caller
  phi_x(1:Grid % n_cells) = 0.
  phi_y(1:Grid % n_cells) = 0.
  phi_z(1:Grid % n_cells) = 0.

  !$omp parallel do                                                  &
  !$omp private(c, i_fac, s, c1, c2, dphi, sx, sy, sz)              &
  !$omp shared(cells_n_faces, cells_f, faces_c, reg_type, at_cell,  &
  !$omp        weighted, d, dx, dy, dz, grad_c2c,                   &
  !$omp        phi, phi_x, phi_y, phi_z)
  do c = Cells_In_Domain()
    sx = 0.0
    sy = 0.0
    sz = 0.0

    do i_fac = 1, cells_n_faces(c)
      s  = cells_f(i_fac, c)
      c1 = faces_c(1,s)
      c2 = faces_c(2,s)

      ! On the boundaries skip symmetry
      if(c2 < 0) then
        if(reg_type(at_cell(c2)) .eq. SYMMETRY) cycle
      end if

      dphi = phi(c2) - phi(c1)
      if(weighted) dphi = dphi / d(s)**2

      sx = sx + dphi * dx(s)
      sy = sy + dphi * dy(s)
      sz = sz + dphi * dz(s)
    end do

    ! Multiply the sums by the inverse of the least squares matrix
    ! (grad_c2c holds its six independent entries: 11, 22, 33, 12, 13, 23)
    phi_x(c) = grad_c2c(1,c) * sx + grad_c2c(4,c) * sy + grad_c2c(5,c) * sz
    phi_y(c) = grad_c2c(4,c) * sx + grad_c2c(2,c) * sy + grad_c2c(6,c) * sz
    phi_z(c) = grad_c2c(5,c) * sx + grad_c2c(6,c) * sy + grad_c2c(3,c) * sz
  end do
  !$omp end parallel do

  end subroutine
