// Cranked plate wing (half model, metres) for configs/trim/ex10: two shell panels joined at the crank.
// inboard  : root LE (0, 0)    chord 0.60  ->  crank LE (0.15, 0.65) chord 0.40  (LE sweep 13.0 deg)
// outboard : crank LE (0.15, 0.65) chord 0.40 -> tip LE (0.45, 1.10) chord 0.20 (LE sweep 33.7 deg)
nc = 6;  ni = 7;  no = 6;
Point(1) = {0.00, 0.00, 0};  Point(2) = {0.60, 0.00, 0};
Point(3) = {0.55, 0.65, 0};  Point(4) = {0.15, 0.65, 0};
Point(5) = {0.65, 1.10, 0};  Point(6) = {0.45, 1.10, 0};
Line(1) = {1, 2};  Line(2) = {2, 3};  Line(3) = {3, 4};  Line(4) = {4, 1};
Line(5) = {3, 5};  Line(6) = {5, 6};  Line(7) = {6, 4};
Curve Loop(1) = {1, 2, 3, 4};
Curve Loop(2) = {-3, 5, 6, 7};
Plane Surface(1) = {1};
Plane Surface(2) = {2};
Transfinite Curve{1, 3, 6} = nc + 1;
Transfinite Curve{2, 4} = ni + 1;
Transfinite Curve{5, 7} = no + 1;
Transfinite Surface{1};
Transfinite Surface{2};
Recombine Surface{1, 2};
Physical Curve("Root") = {1};
Physical Surface("Inboard") = {1};
Physical Surface("Outboard") = {2};
