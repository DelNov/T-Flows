# Sources for the paper in Building and Environment (December 2026)

Penetrative convection (Deardorff et al., 1969, water tank) and pollutant
dispersion in an idealised city under a temperature inversion, computed
with URANS (k-eps-zeta-f), hybrid RANS/LES and LES.

The sources in `Sources/` on this branch are those with which the
computations of the paper were run.  The user functions of the cases are
in the directories below; compile Process with

    make DIR_CASE=<path>/BAE_Dec_2026/<case>

| Directory         | Cases in the paper                                  |
|-------------------|-----------------------------------------------------|
| `Tank_Const_Flux` | tank, prescribed surface heat flux (InW and WF)     |
| `Tank_Const_Temp` | tank, prescribed surface temperature (InW and WF)   |
| `City`            | idealised city, URANS, coarse LES and LES           |

The user functions write the horizontally averaged profiles (temperature,
heat fluxes, velocity variances, scalars), the Nusselt number at the
bottom of the tank and, in the city, the statistics on horizontal and
vertical slices, the scalar mass and the plume diagnostics.
