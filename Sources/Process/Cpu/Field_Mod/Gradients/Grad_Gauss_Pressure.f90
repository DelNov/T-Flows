!==============================================================================!
  subroutine Grad_Gauss_Pressure(Flow, p)
!------------------------------------------------------------------------------!
!>  This subroutine is responsible for computing the gradient of pressure or
!>  pressure correction using Gauss's theorem. It's an iterative method
!>  designed to refine the calculation of pressure gradients in a flow field.
!------------------------------------------------------------------------------!
!   Functionality                                                              !
!                                                                              !
!   * Initial gradient calculation: The subroutine starts by using a least     !
!     squares method (by calling Grad_Least_Pressure) to initialize the        !
!     gradient computation.                                                    !
!   * Iterative refinement:                                                    !
!     - Boundary gradient extrapolation: Gradients at boundary cells are       !
!       extrapolated from the interior cells.                                  !
!     - Iterative Updates: In several iterations, the subroutine refines the   !!
!       gradient calculation by accumulating and averaging gradient values     !
!       from neighboring cells.                                                !
!     - Final Gauss's theorem application: After refining the gradient         !
!       estimates, Gauss's theorem is applied to compute the final gradient    !
!       of pressure or pressure correction.
!------------------------------------------------------------------------------!
!   * Balanced with body forces (Flow % balanced_p_grad, pressure only):       !
!     as in Grad_Least_Pressure, the gradient is computed as the cell body     !
!     force plus the gradient of the part of pressure which body forces do     !
!     not sustain, here by Gauss's theorem: grad(p) = f_c + (1/V) sum(q_f S),  !
!     where q_f is the deviation of the face pressure from the cell value,     !
!     interpolated from the pressure differences over faces less those the     !
!     face forces sustain at rest (f_s . d), and from the gradient deviations  !
!     grad(p) - f_c in the cells.  The extrapolation to the cells at the       !
!     boundaries also works with gradient deviations.  In hydrostatic          !
!     equilibrium grad(p) = f_c, and without body forces it is the same as     !
!     the standard method (since the face vectors of a cell sum up to zero).   !
!------------------------------------------------------------------------------!
!   Note                                                                       !
!                                                                              !
!   * With OpenMP, this procedure got a speedup of 3.5 on 1M mesh & 4 threads. !
!------------------------------------------------------------------------------!
  implicit none
!--------------------------------[Arguments]-----------------------------------!
  class(Field_Type), target :: Flow  !! parent object class
  type(Var_Type),    target :: p     !! pressure or pressure correction
!----------------------------------[Locals]------------------------------------!
  type(Grid_Type),     pointer :: Grid
  integer                      :: s, c, c1, c2, iter, reg
  integer, contiguous, pointer :: c_computed(:), c_visited(:), faces_c(:,:)
  real,    contiguous, pointer :: p_x(:), p_y(:), p_z(:)
  real,    contiguous, pointer :: f_x(:), f_y(:), f_z(:)
  logical                      :: balanced
  real                         :: fb
!------------------------------[Local parameters]------------------------------!
  integer, parameter :: YES = 1
  integer, parameter :: NO  = YES-1
!==============================================================================!

  call Profiler % Start('Grad_Gauss_Pressure')

  call Work % Connect_Int_Cell(c_computed, c_visited)

  ! Take alias
  ! OpenMP doesn't unerstand Fortran's members (%), that's ...
  ! ... why aliases for faces_c, p_x, p_y and p_z are needed
  Grid    => Flow % pnt_grid
  faces_c => Grid % faces_c
  p_x     => p % x
  p_y     => p % y
  p_z     => p % z
  f_x     => Flow % cell_fx
  f_y     => Flow % cell_fy
  f_z     => Flow % cell_fz

  ! With balanced gradients, cells at boundaries are extrapolated with
  ! gradient deviations from body forces (fb = 1), otherwise fb = 0
  balanced = Flow % balanced_p_grad .and. p % name .eq. 'P'
  fb = 0.0
  if(balanced) fb = 1.0

  ! Initialize with some gradients with the most robust and reliable tool
  ! you have at your disposal - least square cell-based method.  These
  ! gradients should be properly calculated inside the domain.
  call Flow % Grad_Least_Pressure(p)

  !-----------------------------------------------------------------------!
  !   Extrapolate interior gradient values to boundary cells using only   !
  !   values which are known, either from interior cells, or cells near   !
  !   boundaries computed in previous iterations.                         !
  !-----------------------------------------------------------------------!

  ! First assume all are computed although you know the cells near the
  ! bounderies are not computed well; but they will be treated below
  c_computed(:) = YES

  ! Mark cells which are not computed for the 1st time
  ! At this point, these are cells near the boundaries
  do reg = Boundary_Regions()
    do s = Faces_In_Region(reg)
      c1 = Grid % faces_c(1, s)
      c_computed(c1) = NO
    end do  ! faces
  end do    ! all boundary regions

  call Grid % Exchange_Cells_Int(c_computed)

  ! Nullify gradients for cells near boundaries
  ! (where gradients are not computed properly),
  ! and initialize c_visited
  !$omp parallel do                                   &
  !$omp private(c)                                    &
  !$omp shared(c_computed, c_visited, p_x, p_y, p_z)
  do c = Cells_In_Domain()
    if(c_computed(c) .eq. NO) then  ! if not computed
      p_x(c) = 0.0
      p_y(c) = 0.0
      p_z(c) = 0.0
      c_visited(c) = 0
    end if
  end do
  !$omp end parallel do

  !------------------------------------------------!
  !   Extrapolate in several iterations, as long   !
  !   as there are cells which are not computed.   !
  !------------------------------------------------!
  do iter = 1, 3

    ! Browse through faces to find the cells which need ...
    ! ... updating, and accumulate gradients in them as well
    !$omp parallel do                                            &
    !$omp private(s, c1, c2)                                     &
    !$omp shared(faces_c, c_computed, c_visited, p_x, p_y, p_z,  &
    !$omp        f_x, f_y, f_z, fb)
    do s = Faces_In_Domain_And_At_Buffers()
      c1 = faces_c(1, s)
      c2 = faces_c(2, s)

      if(c_computed(c1) .eq. NO .and. c_computed(c2) .eq. YES) then
        p_x(c1) = p_x(c1) + p_x(c2) - fb * f_x(c2)
        p_y(c1) = p_y(c1) + p_y(c2) - fb * f_y(c2)
        p_z(c1) = p_z(c1) + p_z(c2) - fb * f_z(c2)
        c_visited(c1) = c_visited(c1) + 1
      end if

      if(c_computed(c2) .eq. NO .and. c_computed(c1) .eq. YES) then
        p_x(c2) = p_x(c2) + p_x(c1) - fb * f_x(c1)
        p_y(c2) = p_y(c2) + p_y(c1) - fb * f_y(c1)
        p_z(c2) = p_z(c2) + p_z(c1) - fb * f_z(c1)
        c_visited(c2) = c_visited(c2) + 1
      end if
    end do
    !$omp end parallel do

    ! Browse throough cells, and calculate final values ...
    ! ... of gradients in the cells which have been visited
    !$omp parallel do                                       &
    !$omp private(c)                                        &
    !$omp shared(c_computed, c_visited, p_x, p_y, p_z, f_x, f_y, f_z, fb)
    do c = Cells_In_Domain()
      if(c_visited(c) > 0) then
        p_x(c) = p_x(c) / c_visited(c) + fb * f_x(c)
        p_y(c) = p_y(c) / c_visited(c) + fb * f_y(c)
        p_z(c) = p_z(c) / c_visited(c) + fb * f_z(c)
        c_visited(c)  = 0
        c_computed(c) = YES  ! mark it as computed for the next iteration
      end if
    end do
    !$omp end parallel do

    call Grid % Exchange_Cells_Real(p % x)
    call Grid % Exchange_Cells_Real(p % y)
    call Grid % Exchange_Cells_Real(p % z)

  end do    ! iter

  ! Perform Gauss from gradients which are good inside obtained above
  if(.not. balanced) then
    call Flow % Grad_Gauss_Variable(p)
  else
    call Grad_Gauss_Balanced()
  end if

  call Work % Disconnect_Int_Cell(c_computed, c_visited)

  call Profiler % Stop('Grad_Gauss_Pressure')

  contains

  !============================================================================!
    subroutine Grad_Gauss_Balanced()
  !----------------------------------------------------------------------------!
  !   Iterative Gauss's gradient of pressure balanced with body forces (see    !
  !   the comment on top).  It mirrors Grad_Gauss_Variable with                !
  !   Interpolate_To_Faces_Linear and Grad_Gauss, but works with deviations    !
  !   of face values from cell values (dq_n, from cell c1's side), pressure    !
  !   differences over faces not sustained by the body forces (p_res, as in    !
  !   Grad_Least_Pressure) and gradient deviations from the body forces.       !
  !----------------------------------------------------------------------------!
    implicit none
  !----------------------------------[Locals]----------------------------------!
    real, contiguous, pointer :: p_res(:), dq_n(:), dq_o(:)
    real                      :: fs, fx_s, fy_s, fz_s, res, norm
    real                      :: gx1, gy1, gz1, gx2, gy2, gz2
    integer                   :: it
  !============================================================================!

    call Work % Connect_Real_Face(p_res, dq_n, dq_o)

    ! Pressure differences over faces not sustained by body forces at rest
    ! (they do not change during iterations; p % n is exchanged by
    ! Grad_Least_Pressure called above)
    p_res(:) = 0.0
    do s = Faces_In_Domain_And_At_Buffers()
      c1 = faces_c(1,s)
      c2 = faces_c(2,s)

      if(.not. Flow % gu_correction) then
        fs   = Grid % f(s)
        fx_s = fs * f_x(c1) + (1.0 - fs) * f_x(c2)
        fy_s = fs * f_y(c1) + (1.0 - fs) * f_y(c2)
        fz_s = fs * f_z(c1) + (1.0 - fs) * f_z(c2)
      else
        fx_s = Flow % face_fx(s)
        fy_s = Flow % face_fy(s)
        fz_s = Flow % face_fz(s)
      end if

      p_res(s) = p % n(c2) - p % n(c1)       &
               - (  fx_s * Grid % dx(s)      &
                  + fy_s * Grid % dy(s)      &
                  + fz_s * Grid % dz(s) )
    end do

    dq_n(:) = 0.0
    dq_o(:) = 0.0

    norm = max(maxval(p % n) - minval(p % n), MICRO)
    call Global % Max_Real(norm)

    do it = 1, Flow % gauss_miter

      ! Gradients in buffers are needed for the faces at buffers
      call Grid % Exchange_Cells_Real(p_x)
      call Grid % Exchange_Cells_Real(p_y)
      call Grid % Exchange_Cells_Real(p_z)

      !-------------------------------------------------------!
      !   Deviations of face values from the value in c1      !
      !   (as in Interpolate_To_Faces_Linear, with residual   !
      !   differences and gradient deviations)                !
      !-------------------------------------------------------!
      do reg = Boundary_Regions()
        do s = Faces_In_Region(reg)
          c1 = faces_c(1,s)
          dq_n(s) = (p_x(c1) - f_x(c1)) * (Grid % xf(s) - Grid % xc(c1))  &
                  + (p_y(c1) - f_y(c1)) * (Grid % yf(s) - Grid % yc(c1))  &
                  + (p_z(c1) - f_z(c1)) * (Grid % zf(s) - Grid % zc(c1))
        end do
      end do

      do s = Faces_In_Domain_And_At_Buffers()
        c1 = faces_c(1,s)
        c2 = faces_c(2,s)
        fs = Grid % f(s)

        gx1 = p_x(c1) - f_x(c1);  gx2 = p_x(c2) - f_x(c2)
        gy1 = p_y(c1) - f_y(c1);  gy2 = p_y(c2) - f_y(c2)
        gz1 = p_z(c1) - f_z(c1);  gz2 = p_z(c2) - f_z(c2)

        dq_n(s) = (1.0 - fs) * p_res(s)                                 &
                + fs         * (  gx1 * Grid % rx(s)                    &
                                + gy1 * Grid % ry(s)                    &
                                + gz1 * Grid % rz(s) )                  &
                + (1.0 - fs) * (  gx2 * Grid % rx(s)                    &
                                + gy2 * Grid % ry(s)                    &
                                + gz2 * Grid % rz(s) )
      end do

      !---------------------------------------------------!
      !   Gauss's theorem with deviations (as Grad_Gauss)   !
      !---------------------------------------------------!
      do c = Cells_In_Domain()
        p_x(c) = 0.0
        p_y(c) = 0.0
        p_z(c) = 0.0
      end do

      do reg = Boundary_Regions()
        do s = Faces_In_Region(reg)
          c1 = faces_c(1,s)
          p_x(c1) = p_x(c1) + dq_n(s) * Grid % sx(s)
          p_y(c1) = p_y(c1) + dq_n(s) * Grid % sy(s)
          p_z(c1) = p_z(c1) + dq_n(s) * Grid % sz(s)
        end do
      end do

      ! From c2's side, the deviation is dq_n - p_res
      do s = Faces_In_Domain_And_At_Buffers()
        c1 = faces_c(1,s)
        c2 = faces_c(2,s)

        p_x(c1) = p_x(c1) + dq_n(s) * Grid % sx(s)
        p_y(c1) = p_y(c1) + dq_n(s) * Grid % sy(s)
        p_z(c1) = p_z(c1) + dq_n(s) * Grid % sz(s)

        p_x(c2) = p_x(c2) - (dq_n(s) - p_res(s)) * Grid % sx(s)
        p_y(c2) = p_y(c2) - (dq_n(s) - p_res(s)) * Grid % sy(s)
        p_z(c2) = p_z(c2) - (dq_n(s) - p_res(s)) * Grid % sz(s)
      end do

      do c = Cells_In_Domain()
        p_x(c) = f_x(c) + p_x(c) / Grid % vol(c)
        p_y(c) = f_y(c) + p_y(c) / Grid % vol(c)
        p_z(c) = f_z(c) + p_z(c) / Grid % vol(c)
      end do

      ! Residual as in Grad_Gauss_Variable (change of face values)
      res = 0.0
      do s = 1, Grid % n_faces
        res = max(res, abs(dq_n(s) - dq_o(s)))
        dq_o(s) = dq_n(s)
      end do
      res = res / norm
      call Global % Max_Real(res)

      if(res < Flow % gauss_tol) exit

    end do  ! it

    ! Accumulate all Gauss iterations
    Flow % gauss_iters = Flow % gauss_iters + it
    Flow % gauss_calls = Flow % gauss_calls + 1

    call Grid % Exchange_Cells_Real(p % x)
    call Grid % Exchange_Cells_Real(p % y)
    call Grid % Exchange_Cells_Real(p % z)

    call Work % Disconnect_Real_Face(p_res, dq_n, dq_o)

    end subroutine

  end subroutine
