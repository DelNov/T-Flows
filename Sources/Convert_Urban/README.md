# Convert_Urban

Convert with the urban version of `Insert_Buildings`, for flows over cities
placed on a terrain given by an STL file.

Only `Convert_Mod/Insert_Buildings.f90` is a real file here.  All the other
sources are symbolic links to `../Convert`, and the makefile which compiles
them is generated from `../Convert/makefile` (only the program name is
changed), so fixes in Convert get here automatically.  Links to sources
added to `../Convert/Convert_Mod` later are made by `make`.

```
cd Sources/Convert_Urban
make                 # same options as for Convert
```
creates `Binaries/Convert_Urban`.

## Procedure

1. **Buildings** from GIS into `buildings.gmsh` (footprints, integer heights,
   SOLID or POROUS).  Height goes into region name `building_HHH_RRR`.

2. **`urban.city.geo`** (see `Template/`): domain extents, horizontal
   resolution, top of domain `SKY_HIGH`, and vertical resolution:
   ```
   H_FIRST      = 1.0;   // height of the first cell at the ground [m]
   DZ_BUILDINGS = 1.5;   // largest cell in the zone of buildings [m]
   GROWTH       = 1.15;  // growth of cells from H_FIRST to DZ_BUILDINGS
   N_ABOVE      = 15;    // number of cells above the tallest building
   CHIMNEY_HEIGHT = 33;  // inner part of a building with a courtyard
   ```
   The script finds the tallest building and computes the layers in the
   zone of buildings (`N_LAYERS_1`) itself.

3. **GMSH**: `gmsh -3 urban.city.geo -o name.city.msh`.  The name must
   contain `.city.`, that's how Convert knows it is an urban case.

4. **Convert_Urban** (`Template/convert.scr`).  After the STL file it asks
   only for the largest roughness of the terrain allowed (`skip` keeps the
   terrain as it is).  It:
   - reads the terrain, reports its roughness, the largest step between
     neighboring ground nodes and the safe height of the first cell (for
     least squares gradients of pressure),
   - optionally smooths the terrain locally, reports every moved ground node
     (20 largest on screen, all of them in `terrain_smoothing.csv`),
   - keeps the layers in the zone of buildings as they come from GMSH, and
     places them on the terrain; above the tallest building, cells grow
     geometrically from the last cell in the zone to the top,
   - makes the roofs flat, at nominal height above average ground beneath
     the building (raised only if the uphill wall would be lower than half
     of the height), and spreads the deformation up to the top,
   - keeps the first cell at `H_FIRST` (except on the uphill side of low
     buildings on slopes), and reports the distance of the centers of the
     cells next to the ground from it (min/avg/max).

5. **Check** the output of Convert_Urban: warnings about the first cell,
   growth of the cells above the tallest building (add `N_ABOVE` if warned),
   table of buildings, and the verdict in `*-mesh_report.txt`.

6. **Control file**: `GRADIENT_METHOD_FOR_PRESSURE  gauss_theorem` is a must
   if the first cell is thinner than the safe height, and recommended always
   (least squares diverged with thin first cells on the Jezero terrain).

7. **Divide** and **Process** as usual.
