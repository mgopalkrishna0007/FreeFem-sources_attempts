set term post eps enhanced 20
#set term epslatex size 12cm,7cm

set yrange [ 0.00000 : 8000.00 ]
set yl "{/Symbol w}a/2\{/Symbol p} (m/s)"
unset key

#set style data dots
#set style line 1 lt 1 lw 4
#set style line 2 lt 3 lw 7

set output "fig9_8b.eps"

th = 0.9
a=1e-6
set palette grey
unset colorbox

set multiplot
set size 0.55,1
set origin 0,0
set xr [-3:0]
set xtics -3,1
set xl "Im(k)a/(2{/Symbol p})"
plot "cbs_M.dat" u ($2<=0?-sqrt($2**2+$4**2):NaN):($8<th?$5*a:NaN):6 palette lt 7, "" u ($2<=0?-sqrt($2**2+$4**2):NaN):($8<th?$5*a:NaN) w d lw 3

set size 0.45,1
set origin 0.55,0
set xr [0:0.51]
set xtics auto
set yl ""
set ytics format ""
set xtics ("{/Symbol G}" 0, "M" 0.5)
set xl "Re(k)a/(2{/Symbol p})"
plot "cbs_M.dat" u ($1>=0?$1:NaN):($8<th?$5*a:NaN):6 palette lt 7, "" u ($1>=0?$1:NaN):($8<th?$5*a:NaN) w d lw 3
