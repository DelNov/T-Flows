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
  integer                      :: s, c, c1, cn, iter, reg, i_fac
  integer, contiguous, pointer :: c_computed(:), c_visited(:), faces_c(:,:)
  integer, contiguous, pointer :: cells_f(:,:), cells_n_faces(:)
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
  ! ... why aliases for faces_c, cells_f, p_x, p_y and p_z are needed
  Grid          => Flow % pnt_grid
  faces_c       => Grid % faces_c
  cells_f       => Grid % cells_f
  cells_n_faces => Grid % cells_n_faces
  p_x           => p % x
  p_y           => p % y
  p_z           => p % z
  f_x           => Flow % cell_fx
  f_y           => Flow % cell_fy
  f_z           => Flow % cell_fz

  ! With balanced gradients, cells at boundaries are extrapolated with ...
  ! ... gradient deviations from body forces (fb = 1), otherwise fb = 0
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

    ! Browse through cells which need updating, and accumulate ...
    ! ... gradients from their computed neighbours over inside faces
    ! (Browsing through faces and adding to both c1 and c2 was a race
    !  condition with OpenMP; here each thread writes only into its
    !  own cell, and only reads from the cells which are computed)
    !$omp parallel do                                               &
    !$omp private(c, i_fac, s, cn)                                  &
    !$omp shared(cells_n_faces, cells_f, faces_c, c_computed,       &
    !$omp        c_visited, p_x, p_y, p_z, f_x, f_y, f_z, fb)
    do c = Cells_In_Domain()
      if(c_computed(c) .eq. NO) then
        do i_fac = 1, cells_n_faces(c)
          s  = cells_f(i_fac, c)
          cn = faces_c(1,s) + faces_c(2,s) - c  ! neighbour across face s
          if(cn < 0) cycle                      ! skip boundary faces
          if(c_computed(cn) .eq. YES) then
            p_x(c) = p_x(c) + p_x(cn) - fb * f_x(cn)
            p_y(c) = p_y(c) + p_y(cn) - fb * f_y(cn)
            p_z(c) = p_z(c) + p_z(cn) - fb * f_z(cn)
            c_visited(c) = c_visited(c) + 1
          end if
        end do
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
  !   As in Grad_Gauss, the sums over faces are done cell by cell, so that     !
  !   each OpenMP thread writes only into its own cell.                        !
  !----------------------------------------------------------------------------!
    implicit none
  !----------------------------------[Locals]----------------------------------!
    real, contiguous, pointer :: p_res(:), dq_n(:), dq_o(:)
    real, contiguous, pointer :: fx_f(:), fy_f(:), fz_f(:), f(:), vol(:)
    real, contiguous, pointer :: dx(:), dy(:), dz(:), rx(:), ry(:), rz(:)
    real, contiguous, pointer :: sx(:), sy(:), sz(:)
    real, contiguous, pointer :: xf(:), yf(:), zf(:), xc(:), yc(:), zc(:)
    real                      :: fs, fx_s, fy_s, fz_s, res, norm, dq, gx, gy, gz
    integer                   :: s, c, c1, c2, reg, i_f, it
    logical                   :: gu
  !============================================================================!

    ! Take aliases (for OpenMP)
    fx_f => Flow % face_fx;  fy_f => Flow % face_fy;  fz_f => Flow % face_fz
    f    => Grid % f;        vol  => Grid % vol
    dx   => Grid % dx;       dy   => Grid % dy;       dz   => Grid % dz
    rx   => Grid % rx;       ry   => Grid % ry;       rz   => Grid % rz
    sx   => Grid % sx;       sy   => Grid % sy;       sz   => Grid % sz
    xf   => Grid % xf;       yf   => Grid % yf;       zf   => Grid % zf
    xc   => Grid % xc;       yc   => Grid % yc;       zc   => Grid % zc
    gu   =  Flow % gu_correction

    call Work % Connect_Real_Face(p_res, dq_n, dq_o)

    ! Pressure differences over faces not sustained by body forces at ...
    ! ... rest (they do not change during iterations; p % n is exchanged ...
    ! ... by Grad_Least_Pressure called above)
    p_res(:) = 0.0
    !$omp parallel do                                                   &
    !$omp private(s, c1, c2, fs, fx_s, fy_s, fz_s)                      &
    !$omp shared(faces_c, f, f_x, f_y, f_z, fx_f, fy_f, fz_f, gu,       &
    !$omp        p_res, p, dx, dy, dz)
    do s = Faces_In_Domain_And_At_Buffers()
      c1 = faces_c(1,s)
      c2 = faces_c(2,s)

      if(.not. gu) then
        fs   = f(s)
        fx_s = fs * f_x(c1) + (1.0 - fs) * f_x(c2)
        fy_s = fs * f_y(c1) + (1.0 - fs) * f_y(c2)
        fz_s = fs * f_z(c1) + (1.0 - fs) * f_z(c2)
      else
        fx_s = fx_f(s)
        fy_s = fy_f(s)
        fz_s = fz_f(s)
      end if

      p_res(s) = p % n(c2) - p % n(c1)  &
               - (fx_s * dx(s) + fy_s * dy(s) + fz_s * dz(s))
    end do
    !$omp end parallel do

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
        !$omp parallel do                                               &
        !$omp private(s, c1)                                            &
        !$omp shared(faces_c, dq_n, p_x, p_y, p_z, f_x, f_y, f_z,       &
        !$omp        xf, yf, zf, xc, yc, zc)
        do s = Faces_In_Region(reg)
          c1 = faces_c(1,s)
          dq_n(s) = (p_x(c1) - f_x(c1)) * (xf(s) - xc(c1))  &
                  + (p_y(c1) - f_y(c1)) * (yf(s) - yc(c1))  &
                  + (p_z(c1) - f_z(c1)) * (zf(s) - zc(c1))
        end do
        !$omp end parallel do
      end do

      !$omp parallel do                                                 &
      !$omp private(s, c1, c2, fs)                                      &
      !$omp shared(faces_c, f, dq_n, p_res, p_x, p_y, p_z,              &
      !$omp        f_x, f_y, f_z, rx, ry, rz)
      do s = Faces_In_Domain_And_At_Buffers()
        c1 = faces_c(1,s)
        c2 = faces_c(2,s)
        fs = f(s)

        dq_n(s) = (1.0 - fs) * p_res(s)                                 &
                + fs         * (  (p_x(c1) - f_x(c1)) * rx(s)           &
                                + (p_y(c1) - f_y(c1)) * ry(s)           &
                                + (p_z(c1) - f_z(c1)) * rz(s) )         &
                + (1.0 - fs) * (  (p_x(c2) - f_x(c2)) * rx(s)           &
                                + (p_y(c2) - f_y(c2)) * ry(s)           &
                                + (p_z(c2) - f_z(c2)) * rz(s) )
      end do
      !$omp end parallel do

      !---------------------------------------------------------------!
      !   Gauss's theorem with deviations, cell by cell (as in        !
      !   Grad_Gauss).  The face normal points from c1 to c2; from    !
      !   c2's side, the deviation of the face value is dq_n - p_res  !
      !---------------------------------------------------------------!
      !$omp parallel do                                                 &
      !$omp private(c, i_f, s, c1, dq, gx, gy, gz)                      &
      !$omp shared(cells_n_faces, cells_f, faces_c, dq_n, p_res,        &
      !$omp        sx, sy, sz, vol, p_x, p_y, p_z, f_x, f_y, f_z)
      do c = Cells_In_Domain()
        gx = 0.0
        gy = 0.0
        gz = 0.0

        do i_f = 1, cells_n_faces(c)
          s  = cells_f(i_f, c)
          c1 = faces_c(1,s)

          if(c .eq. c1) then
            dq =   dq_n(s)
          else
            dq = -(dq_n(s) - p_res(s))
          end if

          gx = gx + dq * sx(s)
          gy = gy + dq * sy(s)
          gz = gz + dq * sz(s)
        end do

        p_x(c) = f_x(c) + gx / vol(c)
        p_y(c) = f_y(c) + gy / vol(c)
        p_z(c) = f_z(c) + gz / vol(c)
      end do
      !$omp end parallel do

      ! Residual as in Grad_Gauss_Variable (change of face values)
      res = 0.0
      !$omp parallel do private(s) shared(dq_n, dq_o) reduction(max : res)
      do s = 1, Grid % n_faces
        res = max(res, abs(dq_n(s) - dq_o(s)))
        dq_o(s) = dq_n(s)
      end do
      !$omp end parallel do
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
