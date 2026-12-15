set term post eps enhanced color 20

set output "cbs.eps"
set yrange [ 270.000 : 320.000 ]
c = 343.0
f(x)=x*c

set yl "{/Symbol w}a/(2{/Symbol p}) (m/s)"
unset key

set style data dots
set style line 1 lt 1 lw 4
set style line 2 lt 3 lw 7

set multiplot
set size 0.4,1
set origin 0,0
set xr [-3:0]
set xtics -3,1
set xl "Im(k)a/(2{/Symbol p})"
plot "cbs.dat" u ($2<=0?$2:NaN):5 ls 1, "" u ($2<=0?$2:NaN):5 ls 2
set size 0.3,1
set origin 0.4,0
set xr [0:0.51]
set xtics auto
set yl ""
set ytics format ""
set xtics ("{/Symbol G}" 0, "X" 0.5)
set xl "Re(k)a/(2{/Symbol p})"
plot "cbs.dat" u ($1>=0?$1:NaN):5 ls 1, "" u ($1>=0?$1:NaN):5 ls 2

set style data lines
set xl "Transmission"
set size 0.3,1
set origin 0.7,0
set xr [0:1]
set xtics 0,1
plot "source.dat" u 3:1 lw 5
