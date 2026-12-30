!==============================================================================!
  subroutine Compute_Pressure(Process, Flow, Vof, Sol)
!------------------------------------------------------------------------------!
!>  The subroutine Compute_Pressure in T-Flows is primarily focused on forming
!>  and solving the pressure equation for the SIMPLE method.
!------------------------------------------------------------------------------!
!   Functionality                                                              !
!                                                                              !
!   * Initialization and setup: Commences with initializing essential          !
!     variables and pointers, such as those for the grid, flow field, volume   !
!     fluxes, and pressure variables. Also starts the performance profiler.    !
!   * Equation discretization: This subroutine discretizes the pressure        !
!     equation as per the SIMPLE algorithm. It takes into account the volume   !
!     fluxes at boundaries and implements the Rhie and Chow interpolation to   !
!     avoid checkerboard pressure patterns.                                    !
!   * Spatial discretization and matrix assembly: It iterates through all the  !
!     faces of the computational grid to compute coefficients of the           !
!     discretized pressure equation. It assembles the system matrix,           !
!     considering internal and boundary fluxes, and additional sources due to  !
!     mass transfer in VOF simulations.                                        !
!   * Solving equations: The subroutine employs a linear solver to solve the   !
!     discretized pressure correction equation. It normalizes the pressure     !
!     solution to aid convergence and handles the singularity of the pressure  !
!     matrix in incompressible flow simulations.                               !
!   * Post-processing: After solving the equations, updates the pressure field !
!     by adding pressure corrections. It normalizes the updated pressure field !
!     to remove any arbitrary constants, and recalculates the pressure         !
!     gradients for the updated pressure field.                                !
!   * User-defined functions: Invokes various user-defined functions at        !
!     specific stages for additional customization and integration of specific !
!     behaviors into the pressure computation process.                         !
!   * Performance monitoring: Consistently monitors performance to assist in   !
!     the analysis and optimization of the simulation, helping identify        !
!     potential bottlenecks.                                                   !
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  class(Process_Type)         :: Process  !! parent class
  type(Field_Type),    target :: Flow     !! flow object
  type(Vof_Type),      target :: Vof      !! VOF object
  type(Solver_Type),   target :: Sol      !! solver object
!-----------------------------------[Locals]-----------------------------------!
  type(Grid_Type),   pointer :: Grid
  type(Bulk_Type),   pointer :: bulk
  type(Var_Type),    pointer :: u, v, w, p, pp
  type(Face_Type),   pointer :: v_flux          ! volume flux
  type(Matrix_Type), pointer :: A               ! pressure matrix
  type(Matrix_Type), pointer :: M               ! momentum matrix
  real, contiguous,  pointer :: b(:)
  integer                    :: s, c, c1, c2, reg
  real                       :: p_max, p_min, p_nor, p_nor_c, dt, a12
  real                       :: a12_sum, p_a12, p_mean
!------------------------------------------------------------------------------!
!
!   The form of equations which are being solved:
!
!      /           /
!     |           |
!     | u dS = dt | GRAD pp dS
!     |           |
!    /           /
!
!   Dimension of the system under consideration
!
!     [A] {pp} = {b}     [m^3/s]
!
!   Dimensions of certain variables
!
!     A                     [m^4s/kg]
!     pp                    [kg/(ms^2)]
!     p % x, p % y, p % z   [kg/(m^2 s^2)]
!     px_f, py_f, pz_f      [kg/(m^2 s^2)]
!     b                     [m^3/s]
!     v_flux                [m^3/s]
!
!==============================================================================!

  call Profiler % Start('Compute_Pressure (without solvers)')

  ! Take aliases
  Grid   => Flow % pnt_grid
  bulk   => Flow % bulk
  v_flux => Flow % v_flux
  p      => Flow % p
  pp     => Flow % pp
  dt     =  Flow % dt
  A      => Sol % Nat % A
  M      => Sol % Nat % M
  b      => Sol % Nat % b % val
  call Flow % Alias_Momentum(u, v, w)

  ! Volume balance reporting
  call Flow % Report_Vol_Balance_Start(Iter % Current())

  ! User function
  call User_Mod_Beginning_Of_Compute_Pressure(Flow, Vof, Sol)

  !--------------------------------------------------!
  !   Find the value for normalization of pressure   !
  !--------------------------------------------------!

  ! From control file
  call Control % Normalization_For_Pressure_Solver(p_nor_c)

  ! Calculate pressure magnitude for normalization of pressure solution
  p_max = -HUGE
  p_min = +HUGE
  do c = Cells_In_Domain_And_Buffers()
    p_max = max(p_max, p % n(c))
    p_min = min(p_min, p % n(c))
  end do
  call Global % Max_Real(p_max)
  call Global % Min_Real(p_min)

  ! Normalize pressure with the maximum of pressure difference,
  ! value defined in control file and pressure drops.
  p_nor = max( (p_max-p_min), p_nor_c, abs(bulk % p_drop_x),  &
                                       abs(bulk % p_drop_y),  &
                                       abs(bulk % p_drop_z) )

  ! Initialize matrix and right hand side
  b       = 0.0
  A % val = 0.0

  !--------------------------------------------------------------------!
  !   Initialize pressure corrections to zero for faster convergence   !
  !    Inside the PISO algorithm this is not just an optimization -    !
  !       it is a fundamental requirement for correct operation.       !
  !--------------------------------------------------------------------!
  if(.not. Flow % has_ambient .and. .not. Flow % reached_ambient_pressure) then
    pp % n = 0.0
  end if

  !----------------------------------!
  !   Correct fluxes at boundaries   !
  !----------------------------------!
  call Process % Balance_Volume(Flow, Vof)

  !-------------------------------------------------------------------!
  !   Pressure-weighted (Rhie and Chow like) fluxes at OUTFLOW        !
  !   boundaries.  Their fluxes come from velocities in the           !
  !   cell centers, which leaves cells along an outlet unprotected    !
  !   from pressure-velocity decoupling: on skewed cells there, the   !
  !   one-sided pressure gradient feeds a checkerboard mode in which  !
  !   neighboring outlet cells take turns in accelerating out and     !
  !   in slowing down.  To damp it, add a12 * (p_b - p_mean) to the   !
  !   flux, where p_b is the boundary pressure extrapolated along     !
  !   the face normal (along d, the tangential pressure gradient of   !
  !   the checkerboard would enter the flux on skewed cells) and      !
  !   p_mean its a12-weighted average over the region.  It vanishes   !
  !   for pressure uniform along the outlet and doesn't change the    !
  !   total volume flux through the region.  CONVECT boundaries are   !
  !   left out: with it, backflow through them got several times      !
  !   stronger when vortices were leaving the domain.                 !
  !-------------------------------------------------------------------!
  do reg = Boundary_Regions()
    if(Grid % region % type(reg) .eq. OUTFLOW) then
      a12_sum = 0.0
      p_a12   = 0.0
      do s = Faces_In_Region(reg)
        c1 = Grid % faces_c(1,s)
        if(Cell_In_This_Proc(c1)) then
          a12     = A % fc(s) * M % v_m(c1)
          a12_sum = a12_sum + a12
          p_a12   = p_a12   + a12 * P_Normal(s, c1)
        end if
      end do
      call Global % Sum_Reals(a12_sum, p_a12)
      if(a12_sum > TINY) then
        p_mean = p_a12 / a12_sum
        do s = Faces_In_Region(reg)
          c1 = Grid % faces_c(1,s)
          a12 = A % fc(s) * M % v_m(c1)
          v_flux % n(s) = v_flux % n(s) + a12 * (P_Normal(s, c1) - p_mean)
        end do
      end if
    end if

    ! At PRESSURE boundaries the same, but with the prescribed pressure.  ...
    ! ... Flux is computed anew from velocity in the cell, not from the one ...
    ! ... set in Balance_Volume: if fluid enters through all the faces, that ...
    ! ... one is a uniform outflow opposite to velocities in the cells, and ...
    ! ... with pressure-weighting on top of it, the solution diverges.
    if(Grid % region % type(reg) .eq. PRESSURE) then
      do s = Faces_In_Region(reg)
        c1 = Grid % faces_c(1,s)
        c2 = Grid % faces_c(2,s)
        a12 = A % fc(s) * M % v_m(c1)
        v_flux % n(s) = u % n(c1) * Grid % sx(s)  &
                      + v % n(c1) * Grid % sy(s)  &
                      + w % n(c1) * Grid % sz(s)  &
                      + a12 * (P_Normal(s, c1) - p % b(c2))
      end do
    end if
  end do

  !---------------------------------------!
  !   Compute volume fluxes at internal   !
  !    faces with Rhie and Chow method    !
  !---------------------------------------!
  call Process % Rhie_And_Chow(Flow, Vof, Sol % Nat)

  !-----------------------------------------------!
  !   Update pressure r.h.s. with volume fluxes   !
  !-----------------------------------------------!
  b(:) = 0.0
  do s = 1, Grid % n_faces
    c1 = Grid % faces_c(1,s)
    c2 = Grid % faces_c(2,s)

    ! Internal fluxes fixed with Rhie and Chow method, just update source
    if(c2 > 0) then

      b(c1) = b(c1) - v_flux % n(s)
      b(c2) = b(c2) + v_flux % n(s)

    ! Side is on the boundary
    else

      ! A PRESSURE face's own flux used to be excluded here, on the ...
      ! ... reasoning that p is Dirichlet there so pp shouldn't be pushed ...
      ! ... away from zero by it.  But excluding it leaves c1's mass ...
      ! ... imbalance to be resolved entirely through its other (internal) ...
      ! ... faces, since this face is never touched by the local pp ...
      ! ... correction either (Correct_Velocity only corrects c2 > 0 ...
      ! ... faces) - visible as an over-corrected ring of cells right next ...
      ! ... to a PRESSURE opening (e.g. an eddy's radial velocity getting ...
      ! ... clipped approaching a PRESSURE outlet, but not an OUTFLOW one).
      ! OUTFLOW never excluded its own face here, so treat PRESSURE the ...
      ! ... same way; pp is still kept near zero at the boundary through the ...
      ! ... extra diagonal term "a12" below, not by discarding this term.
      b(c1) = b(c1) - v_flux % n(s)

      ! OUTFLOW fluxes depend on pressure too (see the ...
      ! ... pressure-weighted fluxes above), hence the same term
      if(Grid % Bnd_Cond_Type(c2) .eq. PRESSURE .or.  &
         Grid % Bnd_Cond_Type(c2) .eq. AMBIENT  .or.  &
         Grid % Bnd_Cond_Type(c2) .eq. OUTFLOW) then
        a12 = A % fc(s) * M % v_m(c1)
        A % val(A % dia(c1)) = A % val(A % dia(c1)) + a12
      end if
    end if
  end do

  ! While the pressure field is still building up towards the ambient ...
  ! ... values prescribed in the control file, pull pp at cells next to an ...
  ! ... AMBIENT boundary towards that prescribed value.  Accumulate into ...
  ! ... b(c1) instead of overwriting it - c1 can have other faces (internal ...
  ! ... or other boundaries) whose mass imbalance still needs to be ...
  ! ... corrected, particularly at corners where multiple regions meet (see ...
  ! ... the analogous fix for PRESSURE boundaries).  Once the ambient value ...
  ! ... has been reached, stop forcing pp here so it can go back to being a ...
  ! ... pure mass-conservation correction, consistent with how it is used ...
  ! ... in the pressure update below.
  if(Flow % has_ambient .and. .not. Flow % reached_ambient_pressure) then
    do reg = Boundary_Regions()

      if(Grid % region % type(reg) .eq. AMBIENT) then
        do s = Faces_In_Region(reg)
          c1 = Grid % faces_c(1,s)
          c2 = Grid % faces_c(2,s)
          a12   = A % fc(s) * M % v_m(c1)
          b(c1) = b(c1) + a12 * pp % n(c2)
        end do  ! faces
      end if    ! ambient

    end do      ! regions
  end if

  ! Volume balance reporting
  call Flow % Report_Vol_Balance(Sol, Iter % Current())

  !------------------------------------------!
  !   Cross diffusion fluxes for pressure    !
  !- - - - - - - - - - - - - - - - - - - - - +-------------------------!
  !   They are correct in the present form, but they have very small   !
  !   impact on results while being quite detremental on convergence   !
  !--------------------------------------------------------------------!
  !@  do s = 1, Grid % n_faces
  !@    c1 = Grid % faces_c(1,s)
  !@    c2 = Grid % faces_c(2,s)
  !@    fs = Grid % f(s)
  !@
  !@    if(c2 > 0) then
  !@
  !@      ! Unit: (m^3 s)/kg
  !@      v_m_c1 = M % v_m(c1)
  !@      v_m_c2 = M % v_m(c2)
  !@      v_m_f  = fs * v_m_c1 + (1.0-fs) * v_m_c2
  !@
  !@      ! Interpolate pressure gradients
  !@      ! Unit: kg/(m^2 s^2)
  !@      px_f = fs * pp % x(c1) + (1.0-fs) * pp % x(c2)
  !@      py_f = fs * pp % y(c1) + (1.0-fs) * pp % y(c2)
  !@      pz_f = fs * pp % z(c1) + (1.0-fs) * pp % z(c2)
  !@
  !@      ! Explicit and implicit pressure correction "fluxes"
  !@      ! Unit: (m^3 s)/kg * kg/(m^2 s^2) * m^2 = m^3/s
  !@      f_ex = v_m_f * (   px_f * Grid % sx(s)   &
  !@                       + py_f * Grid % sy(s)   &
  !@                       + pz_f * Grid % sz(s))
  !@
  !@      ! Unit: (m^3 s)/kg * m * kg/(m^2 s^2) * m = m^3/s
  !@      f_im = v_m_f * A % fc(s) * (   px_f * Grid % dx(s)    &
  !@                                   + py_f * Grid % dy(s)    &
  !@                                   + pz_f * Grid % dz(s) )
  !@    end if
  !@  end do

  !-------------------------------------------------------------------------!
  !   In case of mass transfer, add addtional source to pressure equation   !
  !-------------------------------------------------------------------------!
  call Vof % Mass_Transfer_Pressure_Source(b)

  call Profiler % Start(String % First_Upper(pp % solver)  //  &
                        ' (solver for pressure)')

  ! Set singularity to the matrix ...
  ! ... TEST: restored the "has_pressure" exclusion - a PRESSURE boundary ...
  ! ... already pins pp via the a12 diagonal boost above, so the matrix ...
  ! ... isn't singular and shouldn't need this regularization.
  if(.not. Flow % has_ambient .and. .not. Flow % has_pressure) then
    call Sol % Set_Singular(pp)
  end if

  ! Call linear solver
  call Sol % Run(A, pp, b, norm = p_nor)

  ! Remove singularity from the matrix
  if(.not. Flow % has_ambient .and. .not. Flow % has_pressure) then
    call Sol % Remove_Singular(pp)
  end if

  call Profiler % Stop(String % First_Upper(pp % solver)  //  &
                       ' (solver for pressure)')

  call Info % Iter_Fill_At(1, 4, pp % name, pp % res, pp % niter)

  call Flow % Grad_Pressure(pp)

  !-------------------------------!
  !   Update the pressure field   !
  !-------------------------------!
  if(.not. Flow % has_ambient) then
    do c = Cells_In_Domain_And_Buffers()
      p % n(c) =  p % n(c) + pp % urf * pp % n(c)
    end do
  else
    ! Pressure is still building up to values prescribed
    ! as ambient boundary conditions in the control file
    if(.not. Flow % reached_ambient_pressure) then
      do c = Cells_In_Domain_And_Buffers()
        p % n(c) = (1.0 - pp % urf) * p % n(c)  &
                 +        pp % urf * pp % n(c)
      end do
    ! Pressure has reached the values prescribed as the
    ! ambient boundary conditions in the control file,
    ! so you can update the pressure field in the usual way
    else
      do c = Cells_In_Domain_And_Buffers()
        p % n(c) =  p % n(c) + pp % urf * pp % n(c)
      end do
    end if
  end if

  call Flow % Grad_Pressure(p)

  !---------------------------------------------------------------!
  !   Shift the pressure field so that the median value is zero   !
  !---------------------------------------------------------------!
  if(.not. Flow % has_pressure .and.  &
     .not. Flow % has_ambient) then
    p_max  = maxval(p % n(1:Grid % n_cells))
    p_min  = minval(p % n(1:Grid % n_cells))

    call Global % Max_Real(p_max)
    call Global % Min_Real(p_min)

    p % n(:) = p % n(:) - 0.5*(p_max+p_min)
  end if

  ! User function
  call User_Mod_End_Of_Compute_Pressure(Flow, Vof, Sol)

  ! Volume balance reporting
  call Flow % Report_Vol_Balance_Stop()

  call Profiler % Stop('Compute_Pressure (without solvers)')

  contains

  !============================================================================!
    real function P_Normal(s, c1)
  !----------------------------------------------------------------------------!
  !   Pressure at boundary face s, extrapolated from cell c1 along the face    !
  !   normal: p + (grad(p) . n) * (d . n), where (d . n) = |S| / fc            !
  !----------------------------------------------------------------------------!
    implicit none
  !--------------------------------[Arguments]---------------------------------!
    integer, intent(in) :: s, c1
  !============================================================================!

    P_Normal = p % n(c1) + (  p % x(c1) * Grid % sx(s)    &
                            + p % y(c1) * Grid % sy(s)    &
                            + p % z(c1) * Grid % sz(s) )  &
                         / A % fc(s)

    end function

  end subroutine
