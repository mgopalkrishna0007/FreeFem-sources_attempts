// simple cubic lattice, 3D
// lattice constant, inclusion radius
a=1.0;
r=0.221; // max = 0.288
// lattice base vectors
a11=a/2.0; a12=0.0; a13=a/2.0;
a21=a/2.0; a22=a/2.0; a23=0.0;
a31=0.0; a32=a/2.0; a33=a/2.0;
// volume of the unit-cell:
// v=abs(a11*(a22*a33-a23*a32)+a12*(a23*a31-a21*a33)+a13*(a21*a32-a22*a31));
// inclusion center
c1=a/2.0; c2=a/2.0; c3=a/2.0;

// Points defining the unit-cell
lc=a/10.0; // mesh density
Point(1) = {0,0,0,lc};
Point(2) = {a11,a12,a13,lc};
Point(3) = {a21,a22,a23,lc};
Point(4) = {a31,a32,a33,lc};

Point(5) = {a11+a21,a12+a22,a13+a23,lc};
Point(6) = {a11+a31,a12+a32,a13+a33,lc};
Point(7) = {a21+a31,a22+a32,a23+a33,lc};
Point(8) = {a11+a21+a31,a12+a22+a32,a13+a23+a33,lc};

// Vertices
Line(1) = {1,2};
Line(2) = {2,5};
Line(3) = {5,3};
Line(4) = {3,1};
Line(5) = {4,6};
Line(6) = {6,8};
Line(7) = {8,7};
Line(8) = {7,4};
Line(9) = {1,4};
Line(10) = {2,6};
Line(11) = {5,8};
Line(12) = {3,7};

// Surfaces
Line Loop(1) = {4,-12,-8,9};
Plane Surface(1) = {1}; Physical Surface(1) = {1}; Transfinite Surface{1} = {1,4,7,3};
Line Loop(2) = {2,11,-6,-10};
Plane Surface(2) = {2}; Physical Surface(2) = {2}; Transfinite Surface{2} = {2,6,8,5};
Line Loop(3) = {1,10,-5,-9};
Plane Surface(3) = {3}; Physical Surface(3) = {3}; Transfinite Surface{3} = {1,2,6,4};
Line Loop(4) = {3,-11,-7,12};
Plane Surface(4) = {4}; Physical Surface(4) = {4}; Transfinite Surface{4} = {3,5,8,7};
Line Loop(5) = {-1,-2,-3,-4};
Plane Surface(5) = {5}; Physical Surface(5) = {5}; Transfinite Surface{5} = {1,2,5,3};
Line Loop(6) = {5,6,7,8};
Plane Surface(6) = {6}; Physical Surface(6) = {6}; Transfinite Surface{6} = {4,6,8,7};

///////////////////////////////////////////////////////
// spherical inclusion
///////////////////////////////////////////////////////
lc2=a/20.0; // mesh density
Point(11) = {c1,c2,c3,lc2};
Point(12) = {c1+r,c2,c3,lc2};
Point(13) = {c1,c2+r,c3,lc2};
Circle(21) = {12,11,13};
Point(14) = {c1-r,c2,c3,lc2};
Point(15) = {c1,c2-r,c3,lc2};
Circle(22) = {13,11,14};
Circle(23) = {14,11,15};
Circle(24) = {15,11,12};
Point(16) = {c1,c2,c3-r,lc2};
Point(17) = {c1,c2,c3+r,lc2};
Circle(25) = {13,11,16};
Circle(26) = {16,11,15};
Circle(27) = {15,11,17};
Circle(28) = {17,11,13};
Circle(29) = {12,11,17};
Circle(30) = {17,11,14};
Circle(31) = {14,11,16};
Circle(32) = {16,11,12};
Line Loop(11) = {22,28,-30};
Ruled Surface(11) = {11};
Line Loop(12) = {30,23,27};
Ruled Surface(12) = {12};
Line Loop(13) = {-28,-29,21};
Ruled Surface(13) = {13};
Line Loop(14) = {-31,-22,25};
Ruled Surface(14) = {14};
Line Loop(15) = {-25,-32,-21};
Ruled Surface(15) = {15};
Line Loop(16) = {-23,31,26};
Ruled Surface(16) = {16};
Line Loop(17) = {-27,24,29};
Ruled Surface(17) = {17};
Line Loop(18) = {-24,32,-26};
Ruled Surface(18) = {18};
Physical Surface(7) = {11,12,13,14,15,16,17,18};

///////////////////////////////////////////////////////
// Volume (domain regions)
///////////////////////////////////////////////////////
sl1=newreg;
Surface Loop(sl1) = {1,2,3,4,5,6,-11,-12,-13,-14,-15,-16,-17,-18};
Volume(1) = {sl1};
Physical Volume(1) = {1};

sl2=newreg;
Surface Loop(sl2) = {11,12,13,14,15,16,17,18};
Volume(2) = {sl2};
Physical Volume(2) = {2};
Coherence;
Coherence;
Coherence;
