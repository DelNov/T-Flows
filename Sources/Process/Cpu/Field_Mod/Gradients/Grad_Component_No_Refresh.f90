!==============================================================================!
  subroutine Grad_Component_No_Refresh(Flow, Grid, phi, i, phii)
!------------------------------------------------------------------------------!
!>  Calculates one gradient component of generic variable phi by a least
!>  squares method, without refreshing the buffers.  (There is a procedure
!>  which does the same, but it refereshes the buffers.)
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  class(Field_Type), target :: Flow  !! parent flow object
  type(Grid_Type),   target :: Grid  !! grid object
  real,       intent(inout) :: phi (-Grid % n_bnd_cells:Grid % n_cells)
    !! field whose gradients are being calculated
  integer,    intent(in)    :: i     !! gradient component (1 to 3)
  real,       intent(out)   :: phii(-Grid % n_bnd_cells:Grid % n_cells)
    !! calculated gradient component i
!-----------------------------------[Locals]-----------------------------------!
  real,    contiguous, pointer :: dx(:), dy(:), dz(:), d(:), grad_c2c(:,:)
  integer, contiguous, pointer :: faces_c(:,:), cells_f(:,:)
  integer, contiguous, pointer :: cells_n_faces(:), reg_type(:), at_cell(:)
  integer                      :: s, c, c1, c2, i_fac
  logical                      :: weighted
  real                         :: dphi, phii_c
!-----------------------------[Local parameters]-------------------------------!
  integer, dimension(3,3), parameter :: MAP = reshape((/ 1, 4, 5,  &
                                                         4, 2, 6,  &
                                                         5, 6, 3 /), shape(MAP))
!==============================================================================!

  ! Aret these checks overkill?
  Assert(i > 0)
  Assert(i < 4)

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

  ! Initialize gradients
  ! (buffer cells are not computed here, they are refreshed by the caller)
  phii(1:Grid % n_cells) = 0.

  !-------------------------------------------------------------------------!
  !   Browse through cells, and through the faces of each cell, so that     !
  !   each thread writes only into its own cell.  (Browsing through faces   !
  !   and adding to both c1 and c2 was a race condition with OpenMP; the    !
  !   GPU version computes gradients cell-wise for the same reason.)  For   !
  !   a cell which is the second cell of face s, both dphi and d_s change   !
  !   sign, so their product is the same as for the first cell.             !
  !-------------------------------------------------------------------------!
  !$omp parallel do                                                  &
  !$omp private(c, i_fac, s, c1, c2, dphi, phii_c)                  &
  !$omp shared(cells_n_faces, cells_f, faces_c, reg_type, at_cell,  &
  !$omp        weighted, d, dx, dy, dz, grad_c2c, phi, phii)
  do c = Cells_In_Domain()
    phii_c = 0.0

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

      phii_c = phii_c                                     &
             + dphi * (  grad_c2c(MAP(i,1),c) * dx(s)    &
                       + grad_c2c(MAP(i,2),c) * dy(s)    &
                       + grad_c2c(MAP(i,3),c) * dz(s))
    end do

    phii(c) = phii_c
  end do
  !$omp end parallel do

  end subroutine
