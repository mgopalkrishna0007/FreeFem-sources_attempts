# gnuplot script to generate band structure
# From: Phononic Crystals, 2nd Ed., Vincent Laude (De Gruyter, 2020)

set term post eps enhanced color 20
#set term epslatex size 12cm,7cm

set yrange [ 0.00000 : 3000.00 ]
set yl "{/Symbol w}a/(2{/Symbol p}) (m/s)"
unset key

set style data dots
set style line 1 lt 1 lw 4
set style line 2 lt 3 lw 7

set output "fig9_3a.eps"

th = 0.0001

set multiplot
set size 0.55,1
set origin 0,0
set xr [-3:0]
set xtics -3,1
set xl "Im(k)a/(2{/Symbol p})"
set label 1 "0" at -0.2,200 tc rgbcolor "blue"
set label 2 "1" at -0.9,200 tc rgbcolor "blue"
set label 3 "1" at -1.5,200 tc rgbcolor "red"
set label 4 "2" at -1.9,500 tc rgbcolor "red"
set label 5 "2" at -2.5,500 tc rgbcolor "blue"
set label 6 "3" at -2.6,2800 tc rgbcolor "red"
set label 7 "3" at -2.99,2800 tc rgbcolor "blue"
plot "bc_fluid_sq_s_X.dat" u ($2<=0?$2:NaN):($7<th?$5:NaN) ls 1, "" u ($2<=0?$2:NaN):($7>th?$5:NaN) ls 2
set size 0.45,1
set origin 0.55,0
set xr [0:0.51]
set xtics auto
set yl ""
set ytics format ""
set xtics ("{/Symbol G}" 0, "X" 0.5)
set xl "Re(k)a/(2{/Symbol p})"
unset label 1
unset label 2
unset label 3
unset label 4
unset label 5
unset label 6
unset label 7
plot "bc_fluid_sq_s_X.dat" u ($1>=0?$1:NaN):($7<th?$5:NaN) ls 1, "" u ($1>=0?$1:NaN):($7>th?$5:NaN) ls 2
