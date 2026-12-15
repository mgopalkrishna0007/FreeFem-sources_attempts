// slab with SQ lattice: cubic matrix with spherical inclusion, e.g., Hsiao PRE 2007
a=1.0;
h=1.0;
d=0.98;
r=d/2.0;
c1=0.0; c2=0.0; c3=0.0;

// Points defining the unit-cell (cube)
lc=a/10.0; // mesh density
p1=newp; Point(p1) = {-a/2.0,-a/2.0,-h/2.0,lc};
p2=newp; Point(p2) = {+a/2.0,-a/2.0,-h/2.0,lc};
p3=newp; Point(p3) = {+a/2.0,+a/2.0,-h/2.0,lc};
p4=newp; Point(p4) = {-a/2.0,+a/2.0,-h/2.0,lc};

// Lines
l1=newl; Line(l1) = {p1,p2};
l2=newl; Line(l2) = {p2,p3};
l3=newl; Line(l3) = {p3,p4};
l4=newl; Line(l4) = {p4,p1};

// Surfaces
ll1=newll; Line Loop(ll1)={-l1,-l4,-l3,-l2};
s1=news; Plane Surface(s1) = {ll1};

Extrude{0,0,h}{ Surface{s1}; }
Delete{Volume{1};}

s1=19; s2=15; s3=23; s4=27; s5=6; s6=28;

Transfinite Surface{s5}={1,2,3,4}; Physical Surface(5) = {s5};
Transfinite Surface{s6}={6,5,14,10}; Physical Surface(6) = {s6};
Transfinite Surface{s2}={1,2,5,6}; Physical Surface(2) = {s2};
Transfinite Surface{s1}={4,1,6,10}; Physical Surface(1) = {s1};
Transfinite Surface{s3}={4,3,14,10}; Physical Surface(3) = {s3};
Transfinite Surface{s4}={3,2,5,14}; Physical Surface(4) = {s4};

// The spherical inclusion
p11=newp; Point(p11) = {c1,c2,c3,lc};
p12=newp; Point(p12) = {c1+r,c2,c3,lc};
p13=newp; Point(p13) = {c1,c2+r,c3,lc};
l21=newl; Circle(l21) = {p12,p11,p13};
p14=newp; Point(p14) = {c1-r,c2,c3,lc};
p15=newp; Point(p15) = {c1,c2-r,c3,lc};
l22=newl; Circle(l22) = {p13,p11,p14};
l23=newl; Circle(l23) = {p14,p11,p15};
l24=newl; Circle(l24) = {p15,p11,p12};
p16=newp; Point(p16) = {c1,c2,c3-r,lc};
p17=newp; Point(p17) = {c1,c2,c3+r,lc};
l25=newl; Circle(l25) = {p13,p11,p16};
l26=newl; Circle(l26) = {p16,p11,p15};
l27=newl; Circle(l27) = {p15,p11,p17};
l28=newl; Circle(l28) = {p17,p11,p13};
l29=newl; Circle(l29) = {p12,p11,p17};
l30=newl; Circle(l30) = {p17,p11,p14};
l31=newl; Circle(l31) = {p14,p11,p16};
l32=newl; Circle(l32) = {p16,p11,p12};
ll11=newll; Line Loop(ll11) = {l22,l28,-l30};
s11=news; Ruled Surface(s11) = {ll11};
ll12=newll; Line Loop(ll12) = {l30,l23,l27};
s12=news; Ruled Surface(s12) = {ll12};
ll13=newll; Line Loop(ll13) = {-l28,-l29,l21};
s13=news; Ruled Surface(s13) = {ll13};
ll14=newll; Line Loop(ll14) = {-l31,-l22,l25};
s14=news; Ruled Surface(s14) = {ll14};
ll15=newll; Line Loop(ll15) = {-l25,-l32,-l21};
s15=news; Ruled Surface(s15) = {ll15};
ll16=newll; Line Loop(ll16) = {-l23,l31,l26};
s16=news; Ruled Surface(s16) = {ll16};
ll17=newll; Line Loop(ll17) = {-l27,l24,l29};
s17=news; Ruled Surface(s17) = {ll17};
ll18=newll; Line Loop(ll18) = {-l24,l32,-l26};
s18=news; Ruled Surface(s18) = {ll18};
Physical Surface(7) = {s11,s12,s13,s14,s15,s16,s17,s18};

// Volumes
sl1=newreg;
Surface Loop(sl1) = {s1,s2,s3,s4,s5,s6,-s11,-s12,-s13,-s14,-s15,-s16,-s17,-s18};
Volume(1) = {sl1};
Physical Volume(1) = {1};

sl2=newreg;
Surface Loop(sl2) = {s11,s12,s13,s14,s15,s16,s17,s18};
Volume(2) = {sl2};
Physical Volume(2) = {2};

