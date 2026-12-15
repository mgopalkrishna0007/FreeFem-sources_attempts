# gnuplot script to generate band structure
# From: Phononic Crystals, 2nd Ed., Vincent Laude (De Gruyter, 2020)

set term post eps enhanced color 20
#set term epslatex size 10cm,10cm

unset key
set border 4095

set style data dots
set style line 1 lt 1 lw 4
set style line 2 lt 3 lw 7

set output "fig9_3b.eps"

th = 0.0001

set xr [0:2]
set xl "Im(k)a/(2{/Symbol p})" #offset -6,0,0
set xtics 0,1 #offset -6,0,0
set yr [0:0.51]
set ytics ("{/Symbol G}" 0, "X" 0.5) #offset -2,0,0
set yl "Re(k)a/(2{/Symbol p})" #offset -4,0,0
set zrange [ 0.00000 : 3000.00 ]
set ztics 1000,1000 #offset -6,0,0
set zl "{/Symbol w}a/2{/Symbol p} (m/s)" offset 6,7,0

set view 45,45
set xyplane at 0
set size 0.8,1
set origin 0.2,0
splot "bc_fluid_sq_s_X.dat" u (abs($2)):(abs($1)):($7<th?$5:NaN) ls 1, "" u (abs($2)):(abs($1)):($7>th?$5:NaN) ls 2
