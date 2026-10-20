!==============================================================================!
  subroutine User_Mod_Initialize_Variables(Flow, Turb, Vof, Swarm, Sol)
!------------------------------------------------------------------------------!
!   Initial conditions for GABLS1: geostrophic wind, potential temperature     !
!   of 265 K up to 100 m and 0.01 K/m above, with random perturbations of      !
!   0.1 K below 50 m.  (Flow % t holds potential temperature directly.)        !
!   Velocity perturbations of U_PERT below 50 m are not in GABLS1 definition,  !
!   but help the transition to turbulence (set U_PERT to zero to omit them).   !
!------------------------------------------------------------------------------!
  implicit none
!---------------------------------[Arguments]----------------------------------!
  type(Field_Type),  target :: Flow
  type(Turb_Type),   target :: Turb
  type(Vof_Type),    target :: Vof
  type(Swarm_Type),  target :: Swarm
  type(Solver_Type), target :: Sol
!------------------------------[Local parameters]------------------------------!
# include "Gabls1_Params.f90"
!-----------------------------------[Locals]-----------------------------------!
  type(Grid_Type), pointer :: Grid
  integer                  :: c, n_seed
  integer, allocatable     :: seed(:)
  real                     :: z, r
!==============================================================================!

  Grid => Flow % pnt_grid

  ! Different random numbers in each processor, but reproducible
  call random_seed(size = n_seed)
  allocate(seed(n_seed))
  seed(:) = 12345 + 17 * This_Proc()
  call random_seed(put = seed)

  do c = Cells_In_Domain_And_Buffers()
    z = Grid % zc(c)

    Flow % u % n(c) = U_GEO
    Flow % v % n(c) = 0.0
    Flow % w % n(c) = 0.0

    Flow % t % n(c) = THETA_0 + GAMMA_T * max(z - Z_MIX, 0.0)
    if(z < Z_PERT) then
      call random_number(r)
      Flow % t % n(c) = Flow % t % n(c) + T_PERT * (2.0 * r - 1.0)
      call random_number(r)
      Flow % u % n(c) = Flow % u % n(c) + U_PERT * (2.0 * r - 1.0)
      call random_number(r)
      Flow % v % n(c) = Flow % v % n(c) + U_PERT * (2.0 * r - 1.0)
      call random_number(r)
      Flow % w % n(c) = Flow % w % n(c) + U_PERT * (2.0 * r - 1.0)
    end if

    Flow % u % o(c)  = Flow % u % n(c);  Flow % u % oo(c) = Flow % u % n(c)
    Flow % v % o(c)  = Flow % v % n(c);  Flow % v % oo(c) = Flow % v % n(c)
    Flow % w % o(c)  = Flow % w % n(c);  Flow % w % oo(c) = Flow % w % n(c)
    Flow % t % o(c)  = Flow % t % n(c);  Flow % t % oo(c) = Flow % t % n(c)
  end do

  call Grid % Exchange_Cells_Real(Flow % u % n)
  call Grid % Exchange_Cells_Real(Flow % v % n)
  call Grid % Exchange_Cells_Real(Flow % w % n)
  call Grid % Exchange_Cells_Real(Flow % u % o)
  call Grid % Exchange_Cells_Real(Flow % v % o)
  call Grid % Exchange_Cells_Real(Flow % w % o)
  call Grid % Exchange_Cells_Real(Flow % t % n)
  call Grid % Exchange_Cells_Real(Flow % t % o)
  call Grid % Exchange_Cells_Real(Flow % t % oo)

  end subroutine
