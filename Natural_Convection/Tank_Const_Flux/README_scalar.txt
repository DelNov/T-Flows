Passive scalar point source (C_01) for the Deardorff-Willis-Lilly cases
=======================================================================

User functions: User_Functions_Const_Flux_Scalar/User_Mod
  = User_Functions_Const_Flux (prescribed bottom heat flux, no dq) plus:
  Types.f90                  module variables of the source and mass budget
  Source.f90                 User_Mod_Source: volumetric source of C_01
                             User_Mod_Scalar_Source_Setup: reads the keys,
                               finds the cells, prints the check at start-up
                             User_Mod_Scalar_Test_Init: initial fields of the
                               verification tests (only if their keys are set)
  End_Of_Time_Step.f90       mass budget every time step
  Scalar_Profiles.f90        profiles and moments, called from Profiles.f90
                             (same cadence, 1 s, and same layers as T)
  Beginning_Of_Time_Step.f90 one line added: call of User_Mod_Scalar_Test_Init
  Profiles.f90, Save_Results.f90: one call / include added

Binary:  Binaries/Cpu/Process_ConstFlux_Scalar
  built with  make MPI=yes DIR_CASE=/media/data/Penetrative_Convection_Deardorf/User_Functions_Const_Flux_Scalar
  With NUMBER_OF_SCALARS 0 (or absent) results are bitwise identical to
  Process_ConstFlux (verified on Hybrid WF, 20 steps from ts000500).

The scalar is a numerical tracer in arbitrary units.  C is a concentration
per unit volume: integral of C dV is the released amount.

Equation (as solved by T-Flows Compute_Scalar, multiplied by density):
  d(rho C)/dt + div(rho U C) = div[(rho D + mu_t/Sc_t) grad C] + rho S
  SCALARS_DIFFUSIVITY is the DYNAMIC diffusivity rho D = mu / Sc
  (7.98e-4 for Sc = 1).

Control-file keys
  NUMBER_OF_SCALARS                1
  SCALARS_DIFFUSIVITY              7.98e-4     mu / Sc
  TURBULENT_SCHMIDT_FROM_PRANDTL   yes         Sc_t = Pr_t of the energy equation:
                                               Kays-Crawford (URANS, RANS zone of
                                               hybrid), 0.4 (LES, LES zone of hybrid).
                                               "no" (default): TURBULENT_SCHMIDT_NUMBER
                                               (0.9) in RANS, 0.7 for SGS.
  SCALARS_IN_SIMPLE_RESIDUAL       no          the scalar residual does not steer the
                                               SIMPLE iterations, so the flow is the
                                               same with and without the scalar
  ADVECTION_SCHEME_FOR_SCALARS     superbee | smart   (as for energy in the run)
  SIMPLE_UNDERRELAXATION_FOR_SCALARS 1.0
  TOLERANCE_FOR_SCALARS_SOLVER     1.e-6
  SCALAR_SOURCE_POSITION           0.0 0.0 0.02    [m]
  SCALAR_SOURCE_RADIUS             0.015           [m]
  SCALAR_SOURCE_SHAPE              top_hat | gaussian  (gaussian: sigma = R/2,
                                                        truncated at R)
  SCALAR_SOURCE_RATE               1.0             Q [units/s]
  SCALAR_RELEASE_TIME              t_rel [s]       source on in the time steps
                                                   ending after t_rel
  SCALAR_GROUND_RADIUS             0.05            [m] for ground-level C
  Boundary conditions: q_01 = 0 on wall_flux boundaries (zero flux),
                       c_01 = 0 on the open top (pressure / outflow).
  Test-only keys: SCALAR_TEST_CONSTANT c0, SCALAR_TEST_GAUSSIAN sigma0.

Source weights: w_c = V_c / sum(V) over cells with centres in the sphere
(top hat), S_c V_c = Q w_c, so sum(S_c V_c) = Q to round-off on any mesh.
Printed at start-up: number of cells, their volume, achieved sum(S_c V_c);
warning if fewer than 4 cells.

Restart: the run starts from an existing backup of the flow; C_01 is not in
it, so it starts from C = 0 ("Variable: C_01 not found!" in the log is
expected).  The source switches on at SCALAR_RELEASE_TIME.

Output files (<name> = PROBLEM_NAME, cylind_dual)
  <name>-scalar-mass.dat     every time step (appended)
     1 t  2 M = int C dV  3 M_exp  4 (M - M_exp)/M_exp  5 M_out  6 Q (t - t_rel)
     7 (M + M_out - Q(t - t_rel)) / (Q(t - t_rel))  8 min(C)  9 n(C<0)  10 max(C)
     M_exp: expected mass integrated with the same time scheme as C
       (parabolic: 1.5 M^n+1 - 2 M^n + 0.5 M^n-1 = dt (Q - F_out)),
       so column 4 measures conservation inside the domain.  Column 7 also
       contains the time-discretization lag of the release (about Q dt/2).
     M_out: cumulative advective outflow through the boundaries (open top).
  <name>-scalar-moments.dat  every second (appended)
     1 t  2 M  3 z_c  4 sigma_z^2  5 sigma_r^2 (about the axis x = y = 0)
     6 <C> in the first cell layer  7 <C> in it within SCALAR_GROUND_RADIUS
     8 Q (t - t_rel)
  <name>-scalar-ts<step>.dat every second, per layer (layers of the T profiles)
     1 z  2 dz  3 V  4 int(C dV)  5 int(C dV)/dz (cross-section integral)  6 <C>
  3D fields: C_01 is in the usual .pvtu/.vtu results (RESULTS_SAVE_INTERVAL,
     set to 10 s in the prepared cases) and in backups.
