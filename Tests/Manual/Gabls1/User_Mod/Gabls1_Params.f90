!==============================================================================!
!   Parameters of GABLS1 case (Beare et al., Bound.-Layer Meteor. 118, 2006)   !
!   They are included in user functions of this case.                          !
!------------------------------------------------------------------------------!
  real, parameter :: THETA_0    = 265.0     ! initial surface theta [K]
  real, parameter :: Z_MIX      = 100.0     ! top of the initial mixed layer [m]
  real, parameter :: GAMMA_T    = 0.01      ! lapse rate above it [K/m]
  real, parameter :: COOL_RATE  = 0.25      ! surface cooling rate [K/h]
  real, parameter :: U_GEO      = 8.0       ! geostrophic wind [m/s]
  real, parameter :: Z_PERT     = 50.0      ! perturbations below this [m]
  real, parameter :: T_PERT     = 0.1       ! amplitude of perturbations [K]
  real, parameter :: U_PERT     = 0.5       ! velocity perturbations [m/s]
  real, parameter :: Z_SPONGE   = 300.0     ! bottom of damping layer [m]
  real, parameter :: Z_TOP      = 400.0     ! top of the domain [m]
  real, parameter :: TAU_SPONGE = 100.0     ! damping time scale at top [s]
