// fcc lattice, 3D, WS cell
// lattice constant
a=1.0;
//r=0.35; // compact condition for figure 6.20
r=0.221; // for figure 6.19
// lattice base vectors
a11=a/2.0; a12=0.0; a13=a/2.0;
a21=a/2.0; a22=a/2.0; a23=0.0;
a31=0.0; a32=a/2.0; a33=a/2.0;
// volume of the unit-cell:
// v=abs(a11*(a22*a33-a23*a32)+a12*(a23*a31-a21*a33)+a13*(a21*a32-a22*a31));
// inclusion center
c1=0.0; c2=0.0; c3=0.0;

// Points defining the unit-cell
lc=a/12.0; // mesh density
p1=newp; Point(p1) = {-a/2.0,0.0,0.0,lc};
p2=newp; Point(p2) = {+a/2.0,0.0,0.0,lc};
p3=newp; Point(p3) = {0.0,-a/2.0,0.0,lc};
p4=newp; Point(p4) = {0.0,+a/2.0,0.0,lc};
p5=newp; Point(p5) = {0.0,0.0,-a/2.0,lc};
p6=newp; Point(p6) = {0.0,0.0,+a/2.0,lc};
p7=newp; Point(p7)   = {-a/4.0,-a/4.0,-a/4.0,lc};
p8=newp; Point(p8)   = {+a/4.0,-a/4.0,-a/4.0,lc};
p9=newp; Point(p9)   = {-a/4.0,+a/4.0,-a/4.0,lc};
p10=newp; Point(p10) = {-a/4.0,-a/4.0,+a/4.0,lc};
p11=newp; Point(p11) = {+a/4.0,+a/4.0,-a/4.0,lc};
p12=newp; Point(p12) = {+a/4.0,-a/4.0,+a/4.0,lc};
p13=newp; Point(p13) = {-a/4.0,+a/4.0,+a/4.0,lc};
p14=newp; Point(p14) = {+a/4.0,+a/4.0,+a/4.0,lc};

// Lines
l1=newl; Line(l1) = {p2,p14};
l2=newl; Line(l2) = {p4,p14};
l3=newl; Line(l3) = {p6,p14};
l4=newl; Line(l4) = {p2,p11};
l5=newl; Line(l5) = {p4,p11};
l6=newl; Line(l6) = {p4,p13};
l7=newl; Line(l7) = {p6,p13};
l8=newl; Line(l8) = {p2,p12};
l9=newl; Line(l9) = {p6,p12};
l10=newl; Line(l10) = {p4,p9};
l11=newl; Line(l11) = {p1,p9};
l12=newl; Line(l12) = {p1,p13};
l13=newl; Line(l13) = {p5,p9};
l14=newl; Line(l14) = {p5,p11};
l15=newl; Line(l15) = {p2,p8};
l16=newl; Line(l16) = {p5,p8};
l17=newl; Line(l17) = {p3,p8};
l18=newl; Line(l18) = {p3,p12};
l19=newl; Line(l19) = {p3,p7};
l20=newl; Line(l20) = {p5,p7};
l21=newl; Line(l21) = {p1,p7};
l22=newl; Line(l22) = {p1,p10};
l23=newl; Line(l23) = {p3,p10};
l24=newl; Line(l24) = {p6,p10};

// Surfaces
ll1=newll; Line Loop(ll1) = {l4,-l5,l2,-l1};
s1=news; Plane Surface(s1) = {ll1}; Physical Surface(1) = {s1}; Transfinite Surface{s1}; // 
ll2=newll; Line Loop(ll2) = {-l19,l21,-l22,l23};
s2=news; Plane Surface(s2) = {ll2}; Physical Surface(7) = {s2}; Transfinite Surface{s2};
ll3=newll; Line Loop(ll3) = {-l2,l6,-l7,l3};
s3=news; Plane Surface(s3) = {ll3}; Physical Surface(2) = {s3}; Transfinite Surface{s3};
ll4=newll; Line Loop(ll4) = {l16,-l20,l19,-l17};
s4=news; Plane Surface(s4) = {ll4}; Physical Surface(8) = {s4}; Transfinite Surface{s4};
ll5=newll; Line Loop(ll5) = {-l8,l1,-l3,l9};
s5=news; Plane Surface(s5) = {ll5}; Physical Surface(3) = {s5}; Transfinite Surface{s5};
ll6=newll; Line Loop(ll6) = {l20,-l13,l11,-l21};
s6=news; Plane Surface(s6) = {ll6}; Physical Surface(9) = {s6}; Transfinite Surface{s6};
ll7=newll; Line Loop(ll7) = {l15,-l4,l14,-l16};
s7=news; Plane Surface(s7) = {ll7}; Physical Surface(4) = {s7}; Transfinite Surface{s7};
ll8=newll; Line Loop(ll8) = {-l24,l7,-l12,l22};
s8=news; Plane Surface(s8) = {ll8}; Physical Surface(10) = {s8}; Transfinite Surface{s8};
ll9=newll; Line Loop(ll9) = {l18,-l9,l24,-l23};
s9=news; Plane Surface(s9) = {ll9}; Physical Surface(5) = {s9}; Transfinite Surface{s9};
ll10=newll; Line Loop(ll10) = {-l14,l5,-l10,l13};
s10=news; Plane Surface(s10) = {ll10}; Physical Surface(11) = {s10}; Transfinite Surface{s10};
ll11=newll; Line Loop(ll11) = {-l15,l8,-l18,l17};
s11=news; Plane Surface(s11) = {ll11}; Physical Surface(6) = {s11}; Transfinite Surface{s11};
ll12=newll; Line Loop(ll12) = {l10,-l6,l12,-l11};
s12=news; Plane Surface(s12) = {ll12}; Physical Surface(12) = {s12}; Transfinite Surface{s12};

///////////////////////////////////////////////////////
// spherical inclusion
///////////////////////////////////////////////////////
lc2=a/12.0; // mesh density
Point(111) = {c1,c2,c3,lc2};
Point(112) = {c1+r,c2,c3,lc2};
Point(113) = {c1,c2+r,c3,lc2};
Circle(121) = {112,111,113};
Point(114) = {c1-r,c2,c3,lc2};
Point(115) = {c1,c2-r,c3,lc2};
Circle(122) = {113,111,114};
Circle(123) = {114,111,115};
Circle(124) = {115,111,112};
Point(116) = {c1,c2,c3-r,lc2};
Point(117) = {c1,c2,c3+r,lc2};
Circle(125) = {113,111,116};
Circle(126) = {116,111,115};
Circle(127) = {115,111,117};
Circle(128) = {117,111,113};
Circle(129) = {112,111,117};
Circle(130) = {117,111,114};
Circle(131) = {114,111,116};
Circle(132) = {116,111,112};
Line Loop(111) = {122,128,-130};
Ruled Surface(111) = {111};
Line Loop(112) = {130,123,127};
Ruled Surface(112) = {112};
Line Loop(113) = {-128,-129,121};
Ruled Surface(113) = {113};
Line Loop(114) = {-131,-122,125};
Ruled Surface(114) = {114};
Line Loop(115) = {-125,-132,-121};
Ruled Surface(115) = {115};
Line Loop(116) = {-123,131,126};
Ruled Surface(116) = {116};
Line Loop(117) = {-127,124,129};
Ruled Surface(117) = {117};
Line Loop(118) = {-124,132,-126};
Ruled Surface(118) = {118};
Physical Surface(13) = {111,112,113,114,115,116,117,118};

// Volume
sl1=newsl;
Surface Loop(sl1) = {s1,s2,s3,s4,s5,s6,s7,s8,s9,s10,s11,s12,-111,-112,-113,-114,-115,-116,-117,-118};
v1=newv;
Volume(v1) = {sl1};
Physical Volume(1) = {v1}; // matrix

sl2=newsl;
Surface Loop(sl2) = {111,112,113,114,115,116,117,118};
Volume(2) = {sl2};
Physical Volume(2) = {2};

