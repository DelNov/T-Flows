!==============================================================================!
  subroutine Piso_Algorithm(Process, Flow, Turb, Vof, Por, Sol)
!------------------------------------------------------------------------------!
!>  The subroutine implements the PISO algorithm. This algorithm is designed
!>  for solving fluid flow problems, particularly focusing on pressure-velocity
!>  coupling in CFD.
!------------------------------------------------------------------------------!
!   Functionality                                                              !
!                                                                              !
!   * Initialization: Sets up the necessary variables and pointers, such as    !
!     grid and flow field, for the PISO algorithm execution. It also           !
!     sets aliases for momentum variables (u, v, w) for shorter referencing.   !
!   * Iterative process: Executes the core steps of the PISO algorithm within  !
!     a loop, iterating through a predefined number of correction steps.       !
!     - Momentum computation: Calculates the momentum conservation equations   !
!       for the fluid flow.                                                    !
!     - Pressure computation: Solves the pressure equation using methods       !
!       specific to the SIMPLE algorithm, a precursor to the PISO algorithm.   !
!     - Velocity correction: Adjusts the velocity fields based on the computed !
!       pressure fields to ensure non-divergence of flow and consistent        !
!       pressure-velocity coupling.                                            !
!   * Post-iteration processing: After the iterative process, updates          !
!     iteration information and resets the correction step counter.            !
!   * User-defined functions: Incorporates user-defined functions to allow for !
!     specific customization and behaviors within the algorithm execution.     !
!   * Performance monitoring: Monitors the algorithm's performance throughout  !
!     its execution, contributing to analysis and optimization of the code.    !
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  class(Process_Type)         :: Process  !! parent class
  type(Field_Type),    target :: Flow     !! flow object
  type(Turb_Type),     target :: Turb     !! turbulence object
  type(Vof_Type),      target :: Vof      !! VOF object
  type(Porosity_Type), target :: Por      !! porosity object
  type(Solver_Type),   target :: Sol      !! solver object
!-----------------------------------[Locals]-----------------------------------!
  type(Grid_Type), pointer :: Grid
  type(Var_Type),  pointer :: u, v, w
  integer                  :: corr_steps, c, n_used
  real, contiguous, pointer :: u_old(:), v_old(:), w_old(:)
  real                     :: du_max, du_sum, vol_sum, vel_ref, d2
  real                     :: du_rel(64), du_rms(64)
!==============================================================================!

  ! Take aliases
  Grid => Flow % pnt_grid
  call Flow % Alias_Momentum(u, v, w)

  if (Flow % p_m_coupling == PISO) then

    Flow % inside_piso_loop = .true.
    call Work % Connect_Real_Cell(u_old, v_old, w_old)
    n_used = 0
    do corr_steps = 1, min(Flow % n_piso_corrections, 64)
      Flow % i_corr = corr_steps

      do c = Cells_In_Domain()
        u_old(c) = u % n(c)
        v_old(c) = v % n(c)
        w_old(c) = w % n(c)
      end do

      call Process % Compute_Momentum(Flow, Turb, Vof, Por, Sol)

      ! Change of velocity in this (explicit) corrector, relative to the
      ! largest velocity magnitude: maximum and volume-weighted rms
      du_max  = 0.0
      du_sum  = 0.0
      vol_sum = 0.0
      vel_ref = MICRO
      do c = Cells_In_Domain()
        d2 = (u % n(c) - u_old(c))**2 + (v % n(c) - v_old(c))**2  &
           + (w % n(c) - w_old(c))**2
        du_max  = max(du_max, d2)
        du_sum  = du_sum  + d2 * Grid % vol(c)
        vol_sum = vol_sum + Grid % vol(c)
        vel_ref = max(vel_ref, u % n(c)**2 + v % n(c)**2 + w % n(c)**2)
      end do
      call Global % Max_Real(du_max)
      call Global % Max_Real(vel_ref)
      call Global % Sum_Real(du_sum)
      call Global % Sum_Real(vol_sum)
      du_rel(corr_steps) = sqrt(du_max / vel_ref)
      du_rms(corr_steps) = sqrt(du_sum / vol_sum / vel_ref)

      call Process % Compute_Pressure(Flow,       Vof,      Sol)
      call Process % Correct_Velocity(Flow,       Vof,      Sol)
      n_used = corr_steps

      ! Adaptive PISO: stop when the corrector hardly changes velocity
      if(Flow % piso_tol > 0.0) then
        if(du_rms(corr_steps) < Flow % piso_tol) exit
      end if
    end do
    call Work % Disconnect_Real_Cell(u_old, v_old, w_old)

    if(First_Proc()) then
      write(*,'(a,i3,a,8es10.2)') ' # PISO_ADAPT n_corr =', n_used,  &
        '  du_rms:', du_rms(1:min(n_used,8))
      write(*,'(a,i3,a,8es10.2)') ' # PISO_ADAPT n_corr =', n_used,  &
        '  du_max:', du_rel(1:min(n_used,8))
    end if

    Flow % inside_piso_loop = .false.
    call Info % Iter_Fill_At(1, 1, u % name, u % res, u % niter)
    call Info % Iter_Fill_At(1, 2, v % name, v % res, v % niter)
    call Info % Iter_Fill_At(1, 3, w % name, w % res, w % niter)
    Flow % i_corr = 1

  end if

  end subroutine
