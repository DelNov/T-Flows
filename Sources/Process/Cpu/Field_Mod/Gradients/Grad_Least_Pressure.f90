!==============================================================================!
  subroutine Grad_Least_Pressure(Flow, p)
!------------------------------------------------------------------------------!
!>  This subroutine calculates gradient of pressure (or pressure correction)
!>  using the least squares method.
!------------------------------------------------------------------------------!
!   Functionality                                                              !
!                                                                              !
!   * Buffer refresh: The subroutine starts by refreshing the buffers for the  !
!     pressure (or pressure correction) variable p % n.                        !
!   * Iterative calculation: It then enters an iterative loop (up to a         !
!     maximum number of iterations defined by Flow % least_miter):             !
!     - Boundary extrapolation: For each boundary region which is not of the   !
!       PRESSURE type, it extrapolates the pressure values to boundary cells   !
!       based on the neighboring cells' pressure and gradient values.          !
!     - Gradient calculation: Individual gradient components (p % x, p % y,    !
!       and p % z for dp/dx, dp/dy, dp/dz respectively) are calculated for     !
!       each cell in the domain without refreshing buffers.                    !
!     - Buffer refresh for gradient components: After calculating the gradient !
!       components, the subroutine refreshes the buffers for each component.   !
!     Since only the boundary values change from one iteration to another,     !
!     the gradients are computed in all cells in the first iteration only,     !
!     and in the further ones updated in cells at the boundaries only, with    !
!     buffers refreshed once at the end.  The result is the same as from       !
!     computing the gradients in all cells in each iteration.                  !
!   * Balanced with body forces (Flow % balanced_p_grad, pressure only):       !
!     the gradient is computed as grad(p) = f_c + G(dp - f_s . d), where f_c   !
!     is the cell-centered body force, G the least squares operator, dp the    !
!     pressure difference over a face and f_s . d the pressure difference      !
!     body forces sustain over that face at rest; f_s is the face force if     !
!     Gu's correction is used and linear interpolation of cell forces if not.  !
!     At boundaries, only the deviation of pressure gradient from the body     !
!     force is extrapolated.  This way, grad(p) equals f_c in hydrostatic      !
!     equilibrium, also in cells next to boundaries, and spurious velocities   !
!     in quiescent, stratified fluid vanish on orthogonal grids and are much   !
!     reduced on non-orthogonal ones (most with Gu's correction).  Without     !
!     body forces, it is the same as the standard method.                      !
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  class(Field_Type), target :: Flow
  type(Var_Type)            :: p
!-----------------------------------[Locals]-----------------------------------!
  type(Grid_Type), pointer :: Grid
  integer                  :: s, c, c1, c2, iter, reg
  logical                  :: balanced
  real                     :: fs, fx_s, fy_s, fz_s, p_sum, a_sum
  real, contiguous, pointer :: p_res(:), dp_b(:)
!-----------------------------[Local parameters]-------------------------------!
  integer, dimension(3,3), parameter :: MAP = reshape((/ 1, 4, 5,    &
                                                         4, 2, 6,    &
                                                         5, 6, 3 /), &
                                                      shape(MAP))
!==============================================================================!

  ! Take aliases
  Grid => Flow % pnt_grid

  ! Refresh buffers for variable
  call Grid % Exchange_Cells_Real(p % n)

  balanced = Flow % balanced_p_grad .and. p % name .eq. 'P'

  !---------------------------!
  !   The standard approach   !
  !---------------------------!
  if(.not. balanced) then

    ! Extrapolation to boundaries
    do reg = Boundary_Regions()
      if(Grid % region % type(reg) .ne. AMBIENT) then
        do s = Faces_In_Region(reg)
          c1 = Grid % faces_c(1,s)
          c2 = Grid % faces_c(2,s)

          p % n(c2) = p % n(c1) + p % x(c1) * Grid % dx(s)  &
                                + p % y(c1) * Grid % dy(s)  &
                                + p % z(c1) * Grid % dz(s)
        end do  ! faces
      end if    ! pressure, ambient or other
    end do      ! regions

    ! Compute individual gradients without refreshing buffers
    ! All three components in one sweep through the faces
    call Flow % Grad_Three_Components_No_Refresh(Grid, p % n,  &
                                                 p % x, p % y, p % z)

    ! Further iterations change only cells at boundaries
    if(Flow % least_miter > 1) then
      call Work % Connect_Real_Face(dp_b)
      do iter = 2, Flow % least_miter
        do reg = Boundary_Regions()
          if(Grid % region % type(reg) .ne. AMBIENT) then
            do s = Faces_In_Region(reg)
              c1 = Grid % faces_c(1,s)
              c2 = Grid % faces_c(2,s)

              dp_b(s) = p % n(c1) + p % x(c1) * Grid % dx(s)  &
                                  + p % y(c1) * Grid % dy(s)  &
                                  + p % z(c1) * Grid % dz(s) - p % n(c2)
            end do
          end if
        end do
        call Update_At_Boundaries()
      end do
      call Work % Disconnect_Real_Face(dp_b)
    end if

    ! At OUTFLOW boundaries, replace the extrapolated values by their ...
    ! ... average over the region.  Extrapolated from the cell itself, ...
    ! ... the boundary value leaves a low pressure in a cell at the ...
    ! ... outlet with a gradient which accelerates the fluid out of it ...
    ! ... even more, and the outflow flux, being extrapolated as well, ...
    ! ... follows.  On skewed cells, this lets spurious sinks and ...
    ! ... checkerboards grow along the outlet.  With the average, such ...
    ! ... a low pressure gets a restoring gradient, while pressure which ...
    ! ... is uniform along the outlet (like in a channel) is unchanged.
    call Work % Connect_Real_Face(dp_b)
    dp_b(:) = 0.0
    do reg = Boundary_Regions()
      if(Grid % region % type(reg) .eq. OUTFLOW) then
        p_sum = 0.0
        a_sum = 0.0
        do s = Faces_In_Region(reg)
          c1 = Grid % faces_c(1,s)
          c2 = Grid % faces_c(2,s)
          if(Cell_In_This_Proc(c1)) then
            p_sum = p_sum + p % n(c2) * Grid % s(s)
            a_sum = a_sum + Grid % s(s)
          end if
        end do
        call Global % Sum_Reals(p_sum, a_sum)
        if(a_sum > TINY) then
          do s = Faces_In_Region(reg)
            c2 = Grid % faces_c(2,s)
            dp_b(s) = p_sum / a_sum - p % n(c2)
          end do
        end if
      end if
    end do
    call Update_At_Boundaries()

    ! At PRESSURE boundaries, the boundary value is prescribed: p % b for ...
    ! ... pressure, and zero for its correction (the pressure correction ...
    ! ... equation keeps it near zero there through its extra diagonal ...
    ! ... term).  Extrapolated instead, it lets the same spurious sinks ...
    ! ... and checkerboards grow along the boundary as at OUTFLOW.
    dp_b(:) = 0.0
    do reg = Boundary_Regions()
      if(Grid % region % type(reg) .eq. PRESSURE) then
        do s = Faces_In_Region(reg)
          c2 = Grid % faces_c(2,s)
          if(p % name .eq. 'PP') then
            dp_b(s) = 0.0 - p % n(c2)
          else
            dp_b(s) = p % b(c2) - p % n(c2)
          end if
        end do
      end if
    end do
    call Update_At_Boundaries()
    call Work % Disconnect_Real_Face(dp_b)

    ! Refresh buffers for gradient components
    call Grid % Exchange_Cells_Real(p % x)
    call Grid % Exchange_Cells_Real(p % y)
    call Grid % Exchange_Cells_Real(p % z)

  !--------------------------------------!
  !   Approach balanced with the body    !
  !   forces (see the comment on top)    !
  !--------------------------------------!
  else

    call Work % Connect_Real_Face(p_res)

    ! Extrapolation to boundaries: hydrostatic part with the face force, and ...
    ! ... only the deviation of the gradient from the body force with the ...
    ! ... gradient (the face force at boundary is the only one available)
    do reg = Boundary_Regions()
      if(Grid % region % type(reg) .ne. AMBIENT) then
        do s = Faces_In_Region(reg)
          c1 = Grid % faces_c(1,s)
          c2 = Grid % faces_c(2,s)

          p % n(c2) = Balanced_Extrapolation(s, c1)
        end do  ! faces
      end if
    end do      ! regions

    ! Pressure differences not sustained by the body forces.  Note ...
    ! ... that Grad_Component_No_Refresh works with differences over faces ...
    ! ... (phi(c2)-phi(c1)), so they are stored here in a face array and ...
    ! ... the gradient is computed from them in Grad_Residual below
    do s = 1, Grid % n_faces
      c1 = Grid % faces_c(1,s)
      c2 = Grid % faces_c(2,s)

      ! Force sustaining pressure difference at rest: linear interpolation ...
      ! ... of cell forces without Gu's correction, face force with it (and ...
      ! ... at boundaries, where the face force is the only one available)
      if(c2 > 0 .and. .not. Flow % gu_correction) then
        fs   = Grid % f(s)
        fx_s = fs * Flow % cell_fx(c1) + (1.0 - fs) * Flow % cell_fx(c2)
        fy_s = fs * Flow % cell_fy(c1) + (1.0 - fs) * Flow % cell_fy(c2)
        fz_s = fs * Flow % cell_fz(c1) + (1.0 - fs) * Flow % cell_fz(c2)
      else
        fx_s = Flow % face_fx(s)
        fy_s = Flow % face_fy(s)
        fz_s = Flow % face_fz(s)
      end if

      p_res(s) = p % n(c2) - p % n(c1)        &
               - (  fx_s * Grid % dx(s)       &
                  + fy_s * Grid % dy(s)       &
                  + fz_s * Grid % dz(s) )
    end do

    ! Gradient is body force plus least squares of the residuals
    call Grad_Residual(1, p % x, Flow % cell_fx)
    call Grad_Residual(2, p % y, Flow % cell_fy)
    call Grad_Residual(3, p % z, Flow % cell_fz)

    ! Further iterations change only cells at boundaries ...
    ! ... (and residuals at boundary faces, by the change of p % n(c2))
    if(Flow % least_miter > 1) then
      call Work % Connect_Real_Face(dp_b)
      do iter = 2, Flow % least_miter
        do reg = Boundary_Regions()
          if(Grid % region % type(reg) .ne. AMBIENT) then
            do s = Faces_In_Region(reg)
              c1 = Grid % faces_c(1,s)
              c2 = Grid % faces_c(2,s)

              dp_b(s) = Balanced_Extrapolation(s, c1) - p % n(c2)
              p_res(s) = p_res(s) + dp_b(s)
            end do
          end if
        end do
        call Update_At_Boundaries()
      end do
      call Work % Disconnect_Real_Face(dp_b)
    end if

    ! Refresh buffers for gradient components
    call Grid % Exchange_Cells_Real(p % x)
    call Grid % Exchange_Cells_Real(p % y)
    call Grid % Exchange_Cells_Real(p % z)

    call Work % Disconnect_Real_Face(p_res)

  end if

  contains

  !============================================================================!
    subroutine Grad_Residual(i, phii, cell_fi)
  !----------------------------------------------------------------------------!
  !   Least squares gradient (component i) from differences over faces in      !
  !   p_res, plus the body force.  Mirrors Grad_Component_No_Refresh.          !
  !----------------------------------------------------------------------------!
    implicit none
  !--------------------------------[Arguments]---------------------------------!
    integer, intent(in) :: i
    real                :: phii   (-Grid % n_bnd_cells:Grid % n_cells)
    real                :: cell_fi(-Grid % n_bnd_cells:Grid % n_cells)
  !----------------------------------[Locals]----------------------------------!
    real, contiguous, pointer :: g(:,:)
  !============================================================================!

    g => Flow % grad_c2c

    do c = Cells_In_Domain()
      phii(c) = cell_fi(c)
    end do

    do reg = Boundary_Regions()
      if(Grid % region % type(reg) .ne. SYMMETRY) then
        do s = Faces_In_Region(reg)
          c1 = Grid % faces_c(1,s)
          phii(c1) = phii(c1)                                  &
                   + p_res(s) * w(s)                           &
                              * (  g(MAP(i,1),c1) * Grid % dx(s)  &
                                 + g(MAP(i,2),c1) * Grid % dy(s)  &
                                 + g(MAP(i,3),c1) * Grid % dz(s))
        end do
      end if
    end do

    do s = Faces_In_Domain_And_At_Buffers()
      c1 = Grid % faces_c(1,s)
      c2 = Grid % faces_c(2,s)

      phii(c1) = phii(c1)                                  &
               + p_res(s) * w(s)                           &
                          * (  g(MAP(i,1),c1) * Grid % dx(s)  &
                             + g(MAP(i,2),c1) * Grid % dy(s)  &
                             + g(MAP(i,3),c1) * Grid % dz(s))

      phii(c2) = phii(c2)                                  &
               + p_res(s) * w(s)                           &
                          * (  g(MAP(i,1),c2) * Grid % dx(s)  &
                             + g(MAP(i,2),c2) * Grid % dy(s)  &
                             + g(MAP(i,3),c2) * Grid % dz(s))
    end do

    end subroutine

  !============================================================================!
    real function W(s)
  !----------------------------------------------------------------------------!
  !   Least squares weight of face s, as in Grad_Component_No_Refresh          !
  !----------------------------------------------------------------------------!
    implicit none
  !--------------------------------[Arguments]---------------------------------!
    integer, intent(in) :: s
  !============================================================================!

    W = 1.0
    if(Flow % least_weighted) W = 1.0 / Grid % d(s)**2

    end function

  !============================================================================!
    real function Balanced_Extrapolation(s, c1)
  !----------------------------------------------------------------------------!
  !   Pressure extrapolated to boundary face s from cell c1 in balance with    !
  !   body forces (see the comment on top)                                     !
  !----------------------------------------------------------------------------!
    implicit none
  !--------------------------------[Arguments]---------------------------------!
    integer, intent(in) :: s, c1
  !============================================================================!

    Balanced_Extrapolation = p % n(c1)                                       &
                           + (p % x(c1) - Flow % cell_fx(c1)) * Grid % dx(s) &
                           + (p % y(c1) - Flow % cell_fy(c1)) * Grid % dy(s) &
                           + (p % z(c1) - Flow % cell_fz(c1)) * Grid % dz(s) &
                           + Flow % face_fx(s) * Grid % dx(s)                &
                           + Flow % face_fy(s) * Grid % dy(s)                &
                           + Flow % face_fz(s) * Grid % dz(s)

    end function

  !============================================================================!
    subroutine Update_At_Boundaries()
  !----------------------------------------------------------------------------!
  !   Changes boundary values by dp_b and updates gradients in cells at the    !
  !   boundaries accordingly.  Since differences over faces inside the domain  !
  !   do not change, this is the same as computing the gradients again, but    !
  !   it browses through boundary faces only, without buffer refreshing.       !
  !   (The changes are computed for all faces first and applied here, as       !
  !   when gradients are computed again.)                                      !
  !----------------------------------------------------------------------------!
    implicit none
  !----------------------------------[Locals]----------------------------------!
    real, contiguous, pointer :: g(:,:)
    real                      :: dp
  !============================================================================!

    g => Flow % grad_c2c

    do reg = Boundary_Regions()
      if(Grid % region % type(reg) .ne. AMBIENT) then
        do s = Faces_In_Region(reg)
          c1 = Grid % faces_c(1,s)
          c2 = Grid % faces_c(2,s)
          dp = dp_b(s)

          p % n(c2) = p % n(c2) + dp

          ! Least squares weight (in the gradient only)
          dp = dp * w(s)

          if(Grid % region % type(reg) .ne. SYMMETRY) then
            p % x(c1) = p % x(c1) + dp * (  g(MAP(1,1),c1) * Grid % dx(s)  &
                                          + g(MAP(1,2),c1) * Grid % dy(s)  &
                                          + g(MAP(1,3),c1) * Grid % dz(s))
            p % y(c1) = p % y(c1) + dp * (  g(MAP(2,1),c1) * Grid % dx(s)  &
                                          + g(MAP(2,2),c1) * Grid % dy(s)  &
                                          + g(MAP(2,3),c1) * Grid % dz(s))
            p % z(c1) = p % z(c1) + dp * (  g(MAP(3,1),c1) * Grid % dx(s)  &
                                          + g(MAP(3,2),c1) * Grid % dy(s)  &
                                          + g(MAP(3,3),c1) * Grid % dz(s))
          end if
        end do
      end if
    end do

    end subroutine

  end subroutine
