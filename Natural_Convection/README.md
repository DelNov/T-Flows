# Natural convection: penetrative convection, urban canopy, diurnal cycle

User functions and example control files for buoyancy-driven flows in
stable stratification: penetrative convection in a water tank (Deardorff
et al., 1969), an idealised city and an urban canopy under a temperature
inversion, and the diurnal cycle over the canopy in winter (Sarajevo).
Compile Process with

    make MPI=yes OMP=yes DIR_CASE=<path>/Natural_Convection/<case>

(run `touch User_Mod.f90` first when switching cases: the makefile does
not track the user functions).

| Directory         | Cases                                                    |
|-------------------|----------------------------------------------------------|
| `Tank_Const_Flux` | tank, prescribed bottom heat flux (InW and WF), scalar   |
| `Tank_Const_Temp` | tank, prescribed bottom temperature (InW and WF)         |
| `City`            | idealised city with resolved buildings (BAE paper)       |
| `Canopy`          | flat urban canopy (drag and heat sources), steady heating|
| `Canopy_Diurnal`  | flat urban canopy, diurnal cycle (case Masic3)           |

`Tank_Const_Flux`, `Tank_Const_Temp` and `City` are those of the paper in
Building and Environment (December 2026), branch `Code_BAE_Dec_2026`,
directory `BAE_Dec_2026`.  `Canopy` and `Canopy_Diurnal` were developed
after it with the same code.

Example control files: `Tank_Const_Flux/control.LES_InW_Coarse` and
`Canopy_Diurnal/control.Masic3`.

## Keywords of this branch for these flows

- `PROFILES_SAVE_INTERVAL` [s]: calls `User_Mod_Save_Profiles` each so many
  seconds of physical time (default 0, off).  In all the cases here it
  calls `User_Mod_Profiles`, the horizontally averaged profiles.  Tank:
  1.0 (profiles every second).  City and canopy: equal to
  `URB_PROFILE_INTERVAL`.  (In `Code_BAE_Dec_2026`, `Main_Pro` called
  `User_Mod_Profiles` every second, hard-coded.)
- `BALANCED_PRESSURE_GRADIENT yes`: pressure gradients in balance with the
  buoyancy, with least squares and with Gauss's theorem.  Recommended for
  stratified flows: it removes spurious velocities in quiescent stratified
  fluid (checkerboard w in the inversion, spurious w in the first cells),
  at a cost within the noise (tank, 240 s, December 2026).  Off by default.
- `LEAST_SQUARES_GRADIENTS_WEIGHTING none`: the default on this branch is
  inverse distance squared; the runs of the paper and Masic3 were without
  weights.  Set `none` to reproduce them.
- `REFERENCE_TEMPERATURE_PROFILE yes` and `BUOYANCY_CUTOFF_HEIGHT`:
  buoyancy relative to the initial profile, and zero above a height.

## Differences from the code of the paper

The numerics of this branch (from `hamo_adaptive_piso`) differ from
`Code_BAE_Dec_2026`: adaptive PISO, BiCGSTAB with DILU, cell-wise
gradients for OpenMP, the weighting of least squares gradients above.
Not taken over: the reset `b(c1) = 0` of the pressure correction on a
PRESSURE region named `TOP` in `Compute_Pressure` (a case-specific
hack; in the cases here the top is convective or symmetry, so it does
not apply).  `Turb % energy_in_cum` and `Flow % source_sink` of the BAE code
are not used by any of the user functions here and were left out.

## Night and building heating in `Canopy_Diurnal` (December 2026)

Keys read by the user functions of `Canopy_Diurnal`, for the city with
buildings and for the canopy.  Example: `Canopy_Diurnal/control.S_Heat`
(canopy, 3 h from 16:30, wind 1.5 m/s, ground inversion, heating from
17:30).

- `URB_NIGHT_SURFACE_T yes`: at night the surfaces tend to
  T_s = T_0 - dT min(1, t/ramp), with T_0 the first-cell temperature of
  each face (canopy: each cell) at sunset.  The flux follows a bulk law,
  q = rho c_p C_h |U_1| (T_s - T_1), with
  C_h = (kappa / ln(z1/z0))^2 / (1 + 10 Ri).  The canopy takes it as an
  implicit volume sink.  Keys: `URB_NIGHT_DT_SURFACE` (5 K),
  `URB_NIGHT_WALL_FACTOR` (0.5, walls), `URB_NIGHT_RAMP` (3600 s),
  `URB_NIGHT_Z0` (use 0.01), `URB_NIGHT_Z1` (2.5 m, canopy),
  `URB_NIGHT_U_MIN` (0.1 m/s).  Do not prescribe a negative surface flux
  at night instead: the first cell decouples and cools without limit.
- `URB_HEATING yes`: heat loss of heated buildings,
  q = (U_w + U_v)(T_in - T_air) on walls and U_r (T_in - T_air) on roofs.
  U_v = rho c_p ACH/3600 b/4 is the ventilation, released at the walls.
  Keys: `URB_HEAT_T_IN` (20), `URB_HEAT_U_WALLS` (1.9),
  `URB_HEAT_U_ROOFS` (0.8), `URB_HEAT_ACH` (0.5), `URB_HEAT_START`
  (0 s).  The U-values come from the typology of residential buildings
  in Bosnia and Herzegovina (TABULA).  They give about 100 W/m^2 of plan
  area for the idealised city.  In a periodic domain this heat
  accumulates, so keep heating runs short.
- `URB_GROUND_INV_DT`, `URB_GROUND_INV_H`: initial ground inversion, the
  initial profile minus dT max(0, 1 - z/H).
