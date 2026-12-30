//==============================================================================
//  Heated body in a cross flow - two-dimensional (one cell thick) grid
//
//  The body is centred at the origin, flow is in +x direction.
//  Choose the shape with SHAPE, or put your own contour in SHAPE = 4.
//
//    SHAPE = 1  circular cylinder, D = 1
//    SHAPE = 2  square cylinder, side = 1
//    SHAPE = 3  ellipse, axes 2 x 1 (major axis along the flow)
//    SHAPE = 4  arbitrary closed spline through user given points
//    SHAPE = 5  wavy cylinder, r = R (1 + EPS cos(N_WAVES phi)), mean D = 1
//
//  Run with:  gmsh -3 -format msh41 -setnumber SHAPE 5 body.geo -o body.msh
//==============================================================================
DefineConstant[ SHAPE = 1, N_WAVES = 8, EPS = 0.06, N_BL = 12, H_BODY = 0.02 ];

// Domain extents (in body lengths)
X_IN  = -10.0;
X_OUT =  25.0;
Y_LAT =  10.0;
DEPTH =   0.1;

// Mesh parameters
H_WALL  = 0.004;   // first cell height at the body
RATIO   = 1.10;    // growth ratio in the boundary layer region
H_WAKE  = 0.06;    // cell size in the wake
H_FAR   = 0.5;     // cell size in the far field

//------------------------------------------------------------------------------
//  Body contour
//------------------------------------------------------------------------------
If(SHAPE == 1)
  R = 0.5;
  Point(1) = {0, 0, 0, H_BODY};
  Point(2) = { R,  0, 0, H_BODY};
  Point(3) = { 0,  R, 0, H_BODY};
  Point(4) = {-R,  0, 0, H_BODY};
  Point(5) = { 0, -R, 0, H_BODY};
  Circle(1) = {2, 1, 3};
  Circle(2) = {3, 1, 4};
  Circle(3) = {4, 1, 5};
  Circle(4) = {5, 1, 2};
  body_curves[] = {1, 2, 3, 4};
  fan_points[]  = {};
EndIf

If(SHAPE == 2)
  A = 0.5;
  Point(2) = { A, -A, 0, H_BODY};
  Point(3) = { A,  A, 0, H_BODY};
  Point(4) = {-A,  A, 0, H_BODY};
  Point(5) = {-A, -A, 0, H_BODY};
  Line(1) = {2, 3};
  Line(2) = {3, 4};
  Line(3) = {4, 5};
  Line(4) = {5, 2};
  body_curves[] = {1, 2, 3, 4};
  fan_points[]  = {2, 3, 4, 5};
EndIf

If(SHAPE == 3)
  A = 1.0;  B = 0.5;
  Point(1) = { 0,  0, 0, H_BODY};
  Point(2) = { A,  0, 0, H_BODY};
  Point(3) = { 0,  B, 0, H_BODY};
  Point(4) = {-A,  0, 0, H_BODY};
  Point(5) = { 0, -B, 0, H_BODY};
  Ellipse(1) = {2, 1, 2, 3};
  Ellipse(2) = {3, 1, 4, 4};
  Ellipse(3) = {4, 1, 4, 5};
  Ellipse(4) = {5, 1, 2, 2};
  body_curves[] = {1, 2, 3, 4};
  fan_points[]  = {};
EndIf

If(SHAPE == 4)
  // Your own body: list the contour points counter-clockwise, the first
  // point is not repeated at the end.  Example: a smooth "egg"
  n = 0;
  pts[] = {};
  For i In {0:35}
    phi = 2*Pi*i/36;
    n = newp;
    Point(n) = {0.6*Cos(phi) + 0.1*Cos(2*phi), 0.45*Sin(phi), 0, H_BODY};
    pts[] += n;
  EndFor
  Spline(1) = {pts[], pts[0]};
  body_curves[] = {1};
  fan_points[]  = {};
EndIf

If(SHAPE == 5)
  R = 0.5;
  pts[] = {};
  n_pts = 20 * N_WAVES;
  For i In {0:n_pts-1}
    phi = 2*Pi*i/n_pts;
    r   = R * (1 + EPS * Cos(N_WAVES * phi));
    n   = newp;
    Point(n) = {r*Cos(phi), r*Sin(phi), 0, H_BODY};
    pts[] += n;
  EndFor
  Spline(1) = {pts[], pts[0]};
  body_curves[] = {1};
  fan_points[]  = {};
EndIf

//------------------------------------------------------------------------------
//  Outer boundary
//------------------------------------------------------------------------------
// The last part of the domain, from X_S to the outlet, is a structured
// strip of rectangular cells.  Skewed unstructured cells at the outlet
// let a pressure-velocity decoupling (checkerboard) mode grow along it,
// which ruins outflow and, later, convective outflow simulations.
X_S = 22.0;
Point(1101) = {X_IN,  -Y_LAT, 0, H_FAR};
Point(1102) = {X_S,   -Y_LAT, 0, H_FAR};
Point(1103) = {X_S,    Y_LAT, 0, H_FAR};
Point(1104) = {X_IN,   Y_LAT, 0, H_FAR};
Point(1105) = {X_OUT, -Y_LAT, 0, H_FAR};
Point(1106) = {X_OUT,  Y_LAT, 0, H_FAR};
Line(1101) = {1101, 1102};   // bottom (unstructured part)
Line(1102) = {1102, 1103};   // interface
Line(1103) = {1103, 1104};   // top (unstructured part)
Line(1104) = {1104, 1101};   // inlet
Line(1105) = {1102, 1105};   // bottom (strip)
Line(1106) = {1105, 1106};   // outlet
Line(1107) = {1106, 1103};   // top (strip)
Transfinite Curve {1102, 1106} = 81;
Transfinite Curve {1105, 1107} = 13;

Curve Loop(1) = {1101, 1102, 1103, 1104};
Curve Loop(2) = {body_curves[]};
Plane Surface(1) = {1, 2};
Curve Loop(3) = {1105, 1106, 1107, -1102};
Plane Surface(2) = {3};
Transfinite Surface {2};
Recombine Surface {2};

//------------------------------------------------------------------------------
//  Mesh size fields: boundary layer around the body and refined wake
//------------------------------------------------------------------------------
Field[1] = BoundaryLayer;
Field[1].CurvesList    = {body_curves[]};
Field[1].FanPointsList = {fan_points[]};
Field[1].Size          = H_WALL;
Field[1].Ratio         = RATIO;
Field[1].Thickness     = H_WALL * (RATIO^N_BL - 1) / (RATIO - 1);
Field[1].SizeFar       = H_BODY;
Field[1].Quads         = 1;
BoundaryLayer Field = 1;

Field[2] = Distance;
Field[2].CurvesList = {body_curves[]};
Field[2].NNodesByEdge = 400;

Field[3] = Threshold;
Field[3].InField = 2;
Field[3].SizeMin = H_BODY;
Field[3].SizeMax = H_FAR;
Field[3].DistMin = 0.15;
Field[3].DistMax = 6.0;

Field[4] = Box;
Field[4].VIn       = H_WAKE;
Field[4].VOut      = H_FAR;
Field[4].XMin      = -1.0;
Field[4].XMax      = 15.0;
Field[4].YMin      = -2.0;
Field[4].YMax      =  2.0;
Field[4].Thickness =  3.0;

Field[5] = Min;
Field[5].FieldsList = {3, 4};
Background Field = 5;

Mesh.MeshSizeExtendFromBoundary = 0;
Mesh.MeshSizeFromPoints         = 0;
Mesh.MeshSizeFromCurvature      = 0;
Mesh.Algorithm                  = 6;   // frontal-Delaunay (8 crashes with BL)
Mesh.RecombinationAlgorithm     = 1;
Recombine Surface {1};

//------------------------------------------------------------------------------
//  Extrude one cell in z and name the boundaries
//------------------------------------------------------------------------------
// ext[0] is the top (front) surface, ext[1] the volume, then lateral
// surfaces in the order of the curves in the loops: 1101..1104, body curves
// (ext[3] is the interface with the strip).  Same holds for exs[] and the
// curves 1105, 1106, 1107 and 1102.
ext[] = Extrude {0, 0, DEPTH} { Surface{1}; Layers{1}; Recombine; };
exs[] = Extrude {0, 0, DEPTH} { Surface{2}; Layers{1}; Recombine; };

Physical Surface("BOTTOM_TOP") = {ext[2], ext[4], exs[2], exs[4]};
Physical Surface("OUTLET")     = {exs[3]};
Physical Surface("INLET")      = {ext[5]};
Physical Surface("BODY")       = {ext[{6:#ext[]-1}]};
Physical Surface("FRONT_BACK") = {1, ext[0], 2, exs[0]};
Physical Volume("FLUID")       = {ext[1], exs[1]};
