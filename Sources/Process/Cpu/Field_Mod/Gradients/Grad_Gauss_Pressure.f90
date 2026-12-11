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
    !$omp        c_visited, p_x, p_y, p_z)
    do c = Cells_In_Domain()
      if(c_computed(c) .eq. NO) then
        do i_fac = 1, cells_n_faces(c)
          s  = cells_f(i_fac, c)
          cn = faces_c(1,s) + faces_c(2,s) - c  ! neighbour across face s
          if(cn < 0) cycle                      ! skip boundary faces
          if(c_computed(cn) .eq. YES) then
            p_x(c) = p_x(c) + p_x(cn)
            p_y(c) = p_y(c) + p_y(cn)
            p_z(c) = p_z(c) + p_z(cn)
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
    !$omp shared(c_computed, c_visited, p_x, p_y, p_z)
    do c = Cells_In_Domain()
      if(c_visited(c) > 0) then
        p_x(c) = p_x(c) / c_visited(c)
        p_y(c) = p_y(c) / c_visited(c)
        p_z(c) = p_z(c) / c_visited(c)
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
  call Flow % Grad_Gauss_Variable(p)

  call Work % Disconnect_Int_Cell(c_computed, c_visited)

  call Profiler % Stop('Grad_Gauss_Pressure')

  end subroutine
