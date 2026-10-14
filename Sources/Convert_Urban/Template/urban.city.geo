/*******************************************************************************
*                                                                              *
*  Benchmark city mesh                                                         *
*                                                                              *
*  This script reads file "5_obstacles.geo"                                    *
*                                                                              *
*******************************************************************************/

//------------------------------------------------------------------------------
//
// Parameters defining domain extents, obstacles and mesh resolution
// (This should be fiddled with, but with care)
//
//------------------------------------------------------------------------------

n_obstacles = 33;

// Height of the volume
SKY_HIGH    =  800.0;      // max height of the domain

// Vertical resolution.  From the ground, cells grow from H_FIRST by
// GROWTH up to DZ_BUILDINGS, until the tallest building is reached
// (zone of buildings, first volume).  Above it, there are N_ABOVE
// cells (second volume).  Convert takes the layers in the zone of
// buildings as they are, places them on the terrain, and makes the
// N_ABOVE cells grow geometrically from the last cell in the zone
// to the top of the domain.  (Distribution in the second volume
// defined here, with PR_TYPE_2 and PROG_2, is not used by Convert.)
H_FIRST      = 1.0;   // height of the first cell at the ground [m]
DZ_BUILDINGS = 1.5;   // largest cell in the zone of buildings [m]
GROWTH       = 1.15;  // growth of cells from H_FIRST to DZ_BUILDINGS
N_ABOVE      = 15;    // number of cells above the tallest building

// Height of the inner part of a building with a courtyard ("chimney")
CHIMNEY_HEIGHT = 33;

N_LAYERS_2 = N_ABOVE;  // layers in second volume

PR_TYPE_2 = 2;	// type of stretching in the second volume
		// 1 -> hyperbolic in both directions
		// 2 -> hyperbolic to the origin

PROG_2 = 1.50;	// stretching parameter, ranges from 0 to +inf
		// closer to zero the more uniform mesh is
		// however, can't be exactLy zero
		// 0.01 is good enough for uniform mesh

// Coordinates of the problem domain (the whole piece of simulated land)
GROUND_X_MIN = 10.0;
GROUND_X_MAX = 740.0;
GROUND_Y_MIN = 10.0;
GROUND_Y_MAX = 440.0;

// Coordinates of the city (where buildings will reside)
CITY_X_MIN =  200.0;
CITY_X_MAX =  300.0;
CITY_Y_MIN =  200.0;
CITY_Y_MAX =  300.0;

// Resolutions in the city (min) and country side (max)
DELTA_MIN      = 10.0;
DELTA_MAX      = 10.0;
DELTA_BUILDING = DELTA_MIN;
DELTA_OBSTACLE = DELTA_MAX;

// Transition between fine and coarse mesh, ...
// ... between city and the rest of the domain
CITY_LIMIT_WIDTH = 20.0;

// Terrain elevation adjustment
// Since we are conforming mesh to the terrain some buildings have lower height than
// they should have, so we have to increase their height here, so they have correct height
// after mesh conversion to T-Flows format
// However this is not needed when using Insert_Buildings.f90_robust
//Z_GROUND = 582;         // average height of the terrain
//Z_SCALE = (SKY_HIGH - Z_GROUND) / (SKY_HIGH - 0.0);
// Also URBAN_HIGH needs to be adjusted
//URBAN_HIGH = URBAN_HIGH / Z_SCALE;

// Needed for mesh extrusion
//DELTA_H_MIN = URBAN_HIGH / N_LAYERS;
//L_TARGET    = SKY_HIGH - URBAN_HIGH;

// Shifting of buildings
SHIFT_X = 0.0;
SHIFT_Y = -162.3;

// Rotation of buildings
PERIODIC  =   0;  // or 0
ANGLE_DEG =   12.5;

// Two different types of obstacles (buildings or porous zones)
SOLID  = 1;
POROUS = 0;

//------------------------------------------------------------------------------
//
// Parameters for the problem definition algorithms
// (These are better kept untouched)
//
//------------------------------------------------------------------------------
GROUND_LOOP         = 100;                	     // ground loop number
BLD_LOOP_START      = GROUND_LOOP + 1;    	     // buildings' base definitions
CHM_LOOP_START      = BLD_LOOP_START + n_obstacles;  // chimney loop start

GROUND_SURF         = 100;                	     // ground surface number
BLD_SURF_START      = GROUND_SURF + 1;      	     // start of building surfaces
CHM_SURF_START      = BLD_SURF_START + n_obstacles;  // start of chimney surfaces

MAX_BUILDING_HEIGHT = 1000;
MAXN                =   50;                // max nodes per obstacle
TINY                =   1.0e-3;
HUGE                =   1.0e+9;
ANGLE_RAD           = ANGLE_DEG * Pi / 180.0;
CS  = 1000;  // chimney start

//------------------------------------------------------------------------------
//
// Points and lines defining the extents of the ground domain
//
//------------------------------------------------------------------------------

//SetFactory("OpenCASCADE");

Printf("Defining ground");
Point(1) = {GROUND_X_MIN, GROUND_Y_MIN, 0};
Point(2) = {GROUND_X_MAX, GROUND_Y_MIN, 0};
Point(3) = {GROUND_X_MAX, GROUND_Y_MAX, 0};
Point(4) = {GROUND_X_MIN, GROUND_Y_MAX, 0};
Line(1) = {1, 2};
Line(2) = {2, 3};
Line(3) = {3, 4};
Line(4) = {4, 1};
Curve Loop(GROUND_LOOP) = {1, 2, 3, 4};

//---------------------------------
// Define all obstacles' positions
//---------------------------------
Printf("Including file buildings.geo");
Include "buildings.gmsh";

// Height of the tallest building (Convert takes it from the names
// of the boundary conditions, which are defined from these heights)
H_MAX = 0;
For o In { 1 : n_obstacles }
  If(height_o(o) > H_MAX)
    H_MAX = height_o(o);
  EndIf
  If(node_c(o) > 0 && CHIMNEY_HEIGHT > H_MAX)
    H_MAX = CHIMNEY_HEIGHT;
  EndIf
EndFor
Printf("Tallest building: %g m", H_MAX);

// Rotate the entire building group rigidly in the X-Y plane around
// (ROT_CENTER_X, ROT_CENTER_Y), then translate by (SHIFT_X, SHIFT_Y).
// Use temporary coordinates: do NOT overwrite x before computing y.
//ROT_CENTER_X = 0.5 * (GROUND_X_MIN + GROUND_X_MAX);
//ROT_CENTER_Y = 0.5 * (GROUND_Y_MIN + GROUND_Y_MAX);
ROT_CENTER_X = 0.0;
ROT_CENTER_Y = 0.0;

For o In { 1 : n_obstacles }
  For n In { 1 : node_b(o) }
    i = MAXN * o + n;

    // First shift
    x_shift = xo(i) + SHIFT_X;
    y_shift = yo(i) + SHIFT_Y;

    // Then calculate coordinates relative to rotation center
    x_rel = x_shift - ROT_CENTER_X;
    y_rel = y_shift - ROT_CENTER_Y;

    // Rotate around the specified center
    xo(i) = ROT_CENTER_X + x_rel * Cos(ANGLE_RAD) - y_rel * Sin(ANGLE_RAD);
    yo(i) = ROT_CENTER_Y + x_rel * Sin(ANGLE_RAD) + y_rel * Cos(ANGLE_RAD);
  EndFor

  // Apply the same transformation to inner courtyards/chimneys
  If(node_c(o) > 0)
    For n In { 1 : node_c(o) }
      i = CS + MAXN * o + n;

      // First shift
      x_shift = xc(i) + SHIFT_X;
      y_shift = yc(i) + SHIFT_Y;

      // Coordinates relative to rotation center
      x_rel = x_shift - ROT_CENTER_X;
      y_rel = y_shift - ROT_CENTER_Y;

      // Rotate around the specified center
      xc(i) = ROT_CENTER_X + x_rel * Cos(ANGLE_RAD) - y_rel * Sin(ANGLE_RAD);
      yc(i) = ROT_CENTER_Y + x_rel * Sin(ANGLE_RAD) + y_rel * Cos(ANGLE_RAD);
    EndFor
  EndIf
EndFor

//For o In { 1 : n_obstacles }
//  For n In { 1 : node_b(o) }
//    i = MAXN * o + n;
//
//    x_rel = xo(i) - ROT_CENTER_X;
//    y_rel = yo(i) - ROT_CENTER_Y;
//
//    xo(i) = ROT_CENTER_X + x_rel * Cos(ANGLE_RAD) - y_rel * Sin(ANGLE_RAD) + SHIFT_X;
//    yo(i) = ROT_CENTER_Y + x_rel * Sin(ANGLE_RAD) + y_rel * Cos(ANGLE_RAD) + SHIFT_Y;
//  EndFor
//
//  // Apply exactly the same transformation to any inner courtyards/chimneys.
//  If(node_c(o) > 0)
//    For n In { 1 : node_c(o) }
//      i = CS + MAXN * o + n;
//
//      x_rel = xc(i) - ROT_CENTER_X;
//      y_rel = yc(i) - ROT_CENTER_Y;
//
//      xc(i) = ROT_CENTER_X + x_rel * Cos(ANGLE_RAD) - y_rel * Sin(ANGLE_RAD) + SHIFT_X;
//      yc(i) = ROT_CENTER_Y + x_rel * Sin(ANGLE_RAD) + y_rel * Cos(ANGLE_RAD) + SHIFT_Y;
//    EndFor
//  EndIf
//EndFor

//-----------------------------------------------------------------------
// Browse through all obstacles to define points and lines defining them
//-----------------------------------------------------------------------
Printf("Defining all obstacles");
For o In { 1 : n_obstacles }

  // Browse through nodes of the obstacle "o"
  For n In{ 1 : node_b(o) }
    delta = 0.0;  // ?DELTA_MAX; I hope it neglects it if it's zero
    If(type_o(o) == SOLID)
      delta = DELTA_MIN;
      If( d(MAXN*o + n)/3.0 < delta )
        delta = d(MAXN*o + n)/6.0;
      EndIf
    EndIf
    delta = delta * 2.0;
    Point(MAXN*o + n) = {xo(MAXN*o + n),
                         yo(MAXN*o + n),
                         0,
                         delta};
  EndFor

  // Lines defining the obstacle
  For n In{ 1 : node_b(o)-1 }
    Line(MAXN*o + n) = {MAXN*o + n, MAXN*o + n + 1};
  EndFor
  Line(MAXN*o + node_b(o)) = {MAXN*o + node_b(o), MAXN*o + 1};

  // Curve defining the building
  Curve Loop(BLD_LOOP_START + o) = {MAXN*o + 1 : MAXN*o + node_b(o)};

EndFor

//-----------------------------------------------------------------------
// Browse through all chimneys to define points and lines defining them
//-----------------------------------------------------------------------
Printf("Defining all chimneys");
For o In { 1 : n_obstacles }
  If(node_c(o) > 0)

  // Browse through nodes of the chimney belonging to obstacle "o"
//  For c In { chm_start(o) : chm_end(o) }
  For n In{ 1 : node_c(o) }
    delta = DELTA_MIN;
    If( d(CS + MAXN*o + n)/3.0 < delta )
      delta = d(CS+MAXN*o + n)/3.0;
    EndIf
//    delta = 1.1*delta;
    Point(CS + MAXN*o + n) = {xc(CS + MAXN*o + n),
                              yc(CS + MAXN*o + n),
                              0,
                              delta};
  EndFor

  // Lines defining the chimneys
  For n In{ 1 : node_c(o)-1 }
    Line(CS + MAXN*o + n) = {CS + MAXN*o + n, CS + MAXN*o + n + 1};
  EndFor
  Line(CS + MAXN*o + node_c(o)) = {CS + MAXN*o + node_c(o), CS + MAXN*o + 1};

  // Curve defining the chimney
  Curve Loop(CHM_LOOP_START + o) = {CS + MAXN*o + 1 : CS + MAXN*o + node_c(o)};

//  EndFor
  EndIf
EndFor

//------------------------------------------------------------------------------
//
// Define surfaces
//
//------------------------------------------------------------------------------


//----------------------------------------
// Define ground surface witout buildings
//----------------------------------------
Printf("Defining ground surface %g", GROUND_SURF);
If(n_obstacles > 0)
  Plane Surface(GROUND_SURF) = {GROUND_LOOP,
                                BLD_LOOP_START + 1:
                                BLD_LOOP_START + n_obstacles};
Else
  Plane Surface(GROUND_SURF) = {GROUND_LOOP};
EndIf
Printf("Defined ground surface %g", GROUND_SURF);

//------------------------------------
// Add individual obstacles' surfaces
//------------------------------------
For o In { 1 : n_obstacles }

  // If the building has a chimney
  If(node_c(o) > 0)

  // Bulding alone, without a chimney
    Plane Surface(BLD_SURF_START + o) = {BLD_LOOP_START + o, CHM_LOOP_START + o};
    Printf("Defined building surface %g", BLD_SURF_START + o);
//    Plane Surface(BLD_SURF_START + o) = {BLD_LOOP_START + o, CHM_LOOP_START + o + chm_start(o) : CHM_LOOP_START + o + chm_end(o)};
//    Printf("Defined building surface %g", BLD_SURF_START + c);

  // Chimney
    Plane Surface(CHM_SURF_START + o) = {CHM_LOOP_START + o};
    Printf("Defined chimney surface %g", CHM_SURF_START + o);
//   For c In { chm_start(o) : chm_end(o) }
//    Plane Surface(CHM_SURF_START + o + c) = {CHM_LOOP_START + o + c};
//    Printf("Defined chimney surface %g", CHM_SURF_START + c);
//   EndFor

  // Buliding is without a chimney
  Else
    Plane Surface(BLD_SURF_START + o) = {BLD_LOOP_START + o};
  EndIf
  Printf("Defining building surface %g", BLD_SURF_START + o);

EndFor

//------------------------------------------------------------------------------
//
// Define mesh
//
//------------------------------------------------------------------------------

//----------------------------
// First the spacing function
//----------------------------
Printf("Defining spacing function with DELTA_MIN - DELTA_MAX: %g - %g",
       DELTA_MIN, DELTA_MAX);
Field[1] = MathEval;
Field[1].F = Sprintf("  (%5.2g)
                      + (%5.2g) * (1.0-(0.5*(  tanh((x-(%5.2g))/(%5.2g))
                                             - tanh((x-(%5.2g))/(%5.2g))))
                                      *(0.5*(  tanh((y-(%5.2g))/(%5.2g))
                                             - tanh((y-(%5.2g))/(%5.2g)))) )",
  DELTA_MIN,
  DELTA_MAX - DELTA_MIN,
  CITY_X_MIN, CITY_LIMIT_WIDTH,
  CITY_X_MAX, CITY_LIMIT_WIDTH,
  CITY_Y_MIN, CITY_LIMIT_WIDTH,
  CITY_Y_MAX, CITY_LIMIT_WIDTH);
Background Field = 1;


//---------------------------------------------------
// Generate mesh on the ground, and on all the bases
//---------------------------------------------------
Recombine Surface{GROUND_SURF};
For o In { 1 : n_obstacles }
  Recombine Surface{BLD_SURF_START + o};
  If(node_c(o) > 0)
    Recombine Surface{CHM_SURF_START + o};
//  For c In { chm_start(o) : chm_end(o) }
//    Recombine Surface{CHM_SURF_START + o + c};
//  EndFor
  EndIf
EndFor

// This experimental algorithm could give better results
Mesh.Algorithm = 8;

// Uncomment the following line to try the full-quad algorithm:
// Mesh.RecombinationAlgorithm = 2; // or 3

//---------------
// Create volume
//---------------

// Layers in the zone of buildings: grow from H_FIRST by GROWTH up to
// DZ_BUILDINGS.  The zone ends at the first level which is above the
// tallest building, or below it by less than half of the last cell.
// (Convert uses the same criterion to find the zone in the grid.)
N_LAYERS_1 = 0;
z_lay  = 0;
t_lay  = H_FIRST;
t_last = 0;
For i In {0 : 9999}
  If(z_lay < H_MAX - 0.5 * t_last)
    z_lay = z_lay + t_lay;
    s_lay[N_LAYERS_1] = z_lay;
    N_LAYERS_1 = N_LAYERS_1 + 1;
    t_last = t_lay;
    t_lay  = Min(t_lay * GROWTH, DZ_BUILDINGS);
  EndIf
EndFor
URBAN_HIGH = z_lay;  // height of the first volume
Printf("Zone of buildings: %g cells, %g m high", N_LAYERS_1, URBAN_HIGH);

lay_prev = 0;
For i In {0 : N_LAYERS_1-1}
  one_1[i] = 1;				// vector of ones, creates 1 cell for 1 layer
  lay_1[i] = s_lay[i] / URBAN_HIGH;	// relative heights of levels
  Printf("First Volume Cell: %g; Cell center: %g", i, (lay_prev + (lay_1[i] - lay_prev)/2) *URBAN_HIGH);
  lay_prev = lay_1[i];
EndFor

eta_prev = 0;
lay_prev = 0;
For i In {0 : N_LAYERS_2-1}
  eta[i] = eta_prev + 1/N_LAYERS_2;     // eta varies uniformly from 0 to 1
  one_2[i] = 1;                           // vector of ones, creates 1 cell for 1 layer
  If(PR_TYPE_2 == 1)
    lay_2[i] = URBAN_HIGH/2 * ( 1 - Tanh(PROG_2*(1-2*eta[i])) / Tanh(PROG_2) );   // tanh stretching function
  ElseIf(PR_TYPE_2 == 2)
    lay_2[i] = URBAN_HIGH * ( 1 - Tanh(PROG_2*(1-eta[i])) / Tanh(PROG_2) );
  EndIf
  lay_2[i] = lay_2[i] / URBAN_HIGH;                                         // varies hyperbolically from almost 0 to 1
                                                                        // this is basically the height of the cell in percentages
                                                                        // gmsh does not accept first height to be 0 (cell height eq 0 makes no sense)
                                                                        // hence 'almost zero'
  eta_prev = eta[i];
  Printf("Seconda Volume Cell: %g; Cell center: %g", i, (lay_prev + (lay_2[i] - lay_prev)/2) *URBAN_HIGH);
  lay_prev = lay_2[i];
EndFor


Extrude {0,0, URBAN_HIGH} {
  Surface{Surface In BoundingBox{-HUGE, -HUGE, 0-TINY,
                                 +HUGE, +HUGE, 0+TINY}};
  Layers { one_1[], lay_1[] };
  Recombine;
}

ABOVE_URBAN = SKY_HIGH-URBAN_HIGH;
Extrude {0,0, ABOVE_URBAN} {
  Surface{Surface In BoundingBox{-HUGE, -HUGE, URBAN_HIGH-TINY,
                                 +HUGE, +HUGE, URBAN_HIGH+TINY}};
  Layers { one_2[], lay_2[] };
  Recombine;
}

//--------------------------------------------
// Progressivelly expand more towards the sky
//--------------------------------------------
//p           = 0.99;  // initial progression
//d           = 0.05;  // initial increment in progression
//
//// Initial length
//DELTA_H_MIN = (lay[N_LAYERS-1] - lay[N_LAYERS-2]) * URBAN_HIGH ;
//
//l = DELTA_H_MIN * (1 - p^(N_SKY_LAYERS)) / (1 - p);
//Printf("Length with progression %g is %g", p, l);
//
//// Length through iterations
//For iter In{1:60}
//  If(l > L_TARGET)  // if current length is larger than the target ...
//    p = p - d;      // ... reduce the progression
//    l = DELTA_H_MIN * (1 - p^(N_SKY_LAYERS)) / (1 - p);
//    If(l < L_TARGET) d = d * 0.5; EndIf
//  EndIf
//  If(l < L_TARGET)  // if current length is smaller than the target ...
//    p = p + d;      // ... increase the progression
//    l = DELTA_H_MIN * (1 - p^(N_SKY_LAYERS)) / (1 - p);
//    If(l > L_TARGET) d = d * 0.5; EndIf
//  EndIf
//  Printf("Iteration %g; Length with progression %g is %g", iter, p, l);
//EndFor
//
//For lay In{ 1 : N_SKY_LAYERS }
//  If(lay == 1)
//    delta_cur = DELTA_H_MIN;  // current delta
//    z_cur     = URBAN_HIGH;
//  Else
//    z_cur     += delta_cur;
//    delta_cur *= p;
//  EndIf
//  Printf("Layer %g; height %g", lay, z_cur);
//  Extrude {0, 0, delta_cur} {
//    Surface{Surface In BoundingBox{-HUGE, -HUGE, z_cur-TINY,
//                                   +HUGE, +HUGE, z_cur+TINY}};
//    Layers {1};
//    Recombine;
//  }
//EndFor

//------------------------------------------------------------------------------
//
// Define boundary conditions
//
//------------------------------------------------------------------------------

//--------
// Ground
//--------
Physical Surface("ground") = {GROUND_SURF};

//-----------
// Obstacles
//-----------

nb = 0;
np = 0;
For o In { 1 : n_obstacles }            // browse through all buildings
 If(o < 61)
  For h In { 0 : MAX_BUILDING_HEIGHT }  // browse through all heights

    // Add the obstacles whose height matches "h"
    If(height_o(o) == h)  // found an obstacle with matching height
      If(type_o(o) == SOLID)
        nb++;
        Physical Surface(Sprintf("building_%03g_%03g",h,nb)) = {BLD_SURF_START+o};
//        Physical Surface(Sprintf("building_%03g_%03g",Round(h/Z_SCALE),nb)) = {BLD_SURF_START+o};
      Else
        np++;
        Physical Surface(Sprintf("porosity_%03g_%03g",h,np)) = {BLD_SURF_START+o};
//        Physical Surface(Sprintf("porosity_%03g_%03g",Round(h/Z_SCALE),np)) = {BLD_SURF_START+o};
      EndIf
    
      If(node_c(o) > 0)
//        Physical Surface(Sprintf("chimney_%03g_%03g", h, o)) = {CHM_SURF_START + o};
//        Physical Surface(Sprintf("chimney_%03g_%03g_%03g",Round(h/Z_SCALE),c,nb)) = {CHM_SURF_START + o + c};
        Physical Surface(Sprintf("building_%03g_034", CHIMNEY_HEIGHT)) = {CHM_SURF_START + o};
//        Physical Surface(Sprintf("building_121_035")) = {CHM_SURF_START + o};
//        Physical Surface("ground") += {CHM_SURF_START + o};  // as this is a courtyard, add it to the ground b.c.

//      For c In { chm_start(o) : chm_end(o) }
//        Physical Surface(Sprintf("chimney_%03g_%03g_%03g",h,c,nb)) = {CHM_SURF_START + o + c};
//        Physical Surface("ground") += {CHM_SURF_START + o + c};  // as this is a courtyard, add it to the ground b.c.
//	EndFor

      EndIf
    EndIf

  EndFor    // through all heights
 EndIf
EndFor  // through all obstacles

//---------------------------------------------
// East, west, south, north and eventually top
//---------------------------------------------

If( PERIODIC == 0 )
  Physical Surface("west")
    = {Surface In BoundingBox{GROUND_X_MIN-TINY, -HUGE, -HUGE,
                              GROUND_X_MIN+TINY, +HUGE, +HUGE}};
  Physical Surface("east")
    = {Surface In BoundingBox{GROUND_X_MAX-TINY, -HUGE, -HUGE,
                              GROUND_X_MAX+TINY, +HUGE, +HUGE}};
  Physical Surface("south")
    = {Surface In BoundingBox{-HUGE, GROUND_Y_MIN-TINY, -HUGE,
                              +HUGE, GROUND_Y_MIN+TINY, +HUGE}};
  Physical Surface("north")
    = {Surface In BoundingBox{-HUGE, GROUND_Y_MAX-TINY, -HUGE,
                              +HUGE, GROUND_Y_MAX+TINY, +HUGE}};
Else
  Physical Surface("east-west")
    = {Surface In BoundingBox{GROUND_X_MIN-TINY, -HUGE, -HUGE,
                              GROUND_X_MIN+TINY, +HUGE, +HUGE},
      {Surface In BoundingBox{GROUND_X_MAX-TINY, -HUGE, -HUGE,
                              GROUND_X_MAX+TINY, +HUGE, +HUGE}};
  Physical Surface("north-south")
    = {Surface In BoundingBox{-HUGE, GROUND_Y_MIN-TINY, -HUGE,
                              +HUGE, GROUND_Y_MIN+TINY, +HUGE},
      {Surface In BoundingBox{-HUGE, GROUND_Y_MAX-TINY, -HUGE,
                              +HUGE, GROUND_Y_MAX+TINY, +HUGE}};
EndIf
Physical Surface("top")
  = {Surface In BoundingBox{-HUGE, -HUGE, SKY_HIGH-TINY,
                            +HUGE, +HUGE, SKY_HIGH+TINY}};

//------------------------------------------------------------------------------
//
// Create pysical volume
//
//------------------------------------------------------------------------------
Physical Volume("interior") = { 1 : 1 + n_obstacles + 1000};
