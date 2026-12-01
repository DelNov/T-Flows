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
  real,    contiguous, pointer :: dx(:), dy(:), dz(:), grad_c2c(:,:)
  integer, contiguous, pointer :: faces_c(:,:)
  integer                      :: s, c, c1, c2, reg
  real                         :: dphi, sx, sy, sz
!==============================================================================!

  ! Take alias
  ! OpenMP doesn't unerstand Fortran's members (%), that's why ...
  ! ... aliases for faces_c, grad_c2c, dx, dy and dz are needed
  dx       => Grid % dx
  dy       => Grid % dy
  dz       => Grid % dz
  grad_c2c => Flow % grad_c2c
  faces_c  => Grid % faces_c

  !-------------------------------------------------------------------------!
  !   The least squares gradient in cell c is G_c * sum_s (dphi_s * d_s),   !
  !   where G_c is the (symmetric) inverse of the least squares matrix,     !
  !   stored in grad_c2c, and d_s the vector connecting cell centres.       !
  !   The sums over faces are accumulated first (in phi_x, phi_y, phi_z),   !
  !   and multiplied by G_c once per cell at the end, rather than once      !
  !   for every face as before.  The result is the same up to round off.    !
  !-------------------------------------------------------------------------!

  ! Initialize the sums
  phi_x(1:Grid % n_cells) = 0.
  phi_y(1:Grid % n_cells) = 0.
  phi_z(1:Grid % n_cells) = 0.

  ! On the boundaries update only c1 - if not symmetry
  do reg = Boundary_Regions()
    if(Grid % region % type(reg) .ne. SYMMETRY) then
      !$omp parallel do                                &
      !$omp private(s, c1, c2, dphi)                   &
      !$omp shared(faces_c, dx, dy, dz, phi, phi_x, phi_y, phi_z)
      do s = Faces_In_Region(reg)
        c1 = faces_c(1,s)
        c2 = faces_c(2,s)

        dphi = phi(c2)-phi(c1)
        if(Flow % least_weighted) dphi = dphi / Grid % d(s)**2

        phi_x(c1) = phi_x(c1) + dphi * dx(s)
        phi_y(c1) = phi_y(c1) + dphi * dy(s)
        phi_z(c1) = phi_z(c1) + dphi * dz(s)
      end do
      !$omp end parallel do
    end if  ! symmetry
  end do

  ! Inside the domain (for c2, both dphi and d change sign)
  !$omp parallel do                                &
  !$omp private(s, c1, c2, dphi)                   &
  !$omp shared(faces_c, dx, dy, dz, phi, phi_x, phi_y, phi_z)
  do s = Faces_In_Domain_And_At_Buffers()
    c1 = faces_c(1,s)
    c2 = faces_c(2,s)

    dphi = phi(c2)-phi(c1)
    if(Flow % least_weighted) dphi = dphi / Grid % d(s)**2

    phi_x(c1) = phi_x(c1) + dphi * dx(s)
    phi_y(c1) = phi_y(c1) + dphi * dy(s)
    phi_z(c1) = phi_z(c1) + dphi * dz(s)

    phi_x(c2) = phi_x(c2) + dphi * dx(s)
    phi_y(c2) = phi_y(c2) + dphi * dy(s)
    phi_z(c2) = phi_z(c2) + dphi * dz(s)
  end do
  !$omp end parallel do

  ! Multiply the sums by the inverse of the least squares matrix
  ! (grad_c2c holds its six independent entries: 11, 22, 33, 12, 13, 23)
  !$omp parallel do private(c, sx, sy, sz)        &
  !$omp shared(grad_c2c, phi_x, phi_y, phi_z)
  do c = 1, Grid % n_cells
    sx = phi_x(c)
    sy = phi_y(c)
    sz = phi_z(c)
    phi_x(c) = grad_c2c(1,c) * sx + grad_c2c(4,c) * sy + grad_c2c(5,c) * sz
    phi_y(c) = grad_c2c(4,c) * sx + grad_c2c(2,c) * sy + grad_c2c(6,c) * sz
    phi_z(c) = grad_c2c(5,c) * sx + grad_c2c(6,c) * sy + grad_c2c(3,c) * sz
  end do
  !$omp end parallel do

  end subroutine
