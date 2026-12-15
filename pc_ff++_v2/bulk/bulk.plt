# gnuplot script to generate slowness surfaces and wave surfaces for bulk elastic waves
# From: Phononic Crystals, 2nd Ed., Vincent Laude (De Gruyter, 2020)

set polar
set grid polar
set size square
set style data lines
set xl "slowness s_1 (10^{-4} s/m)"
set yl "slowness s_2 (10^{-4} s/m)"

#set term epslatex size 8cm,8cm
set term post eps enhanced color

set output "fig5_4a.eps"
smax=2.5
set xr [-smax:smax]
set yr [-smax:smax]
plot "bulk1.dat" u 1:(1/$2*1e4) lw 5 t "QS", "bulk2.dat" u 1:(1/$2*1e4) lw 5 t "S", "bulk3.dat" u 1:(1/$2*1e4) lw 5 t "QL"

set output "fig5_8.eps"
smax=3.0
set xr [-smax:smax]
set yr [-smax:smax]
set xl "slowness s_2 (10^{-4} s/m)"
set yl "slowness s_3 (10^{-4} s/m)"
plot "bulkp1.dat" u 1:(1/$2*1e4) lw 5 t "QS1", "bulkp2.dat" u 1:(1/$2*1e4) lw 5 t "QS2", "bulkp3.dat" u 1:(1/$2*1e4) lw 5 t "QL"

unset polar
set grid
set output "fig5_4b.eps"
vmax=10000
set xr [-vmax:vmax]
set yr [-vmax:vmax]
set xl "group velocity V^e_1 (m/s)"
set yl "group velocity V^e_2 (m/s)"
plot "bulk1.dat" u 3:4 lw 5 t "QS", "bulk2.dat" u 3:4 lw 5 t "S", "bulk3.dat" u 3:4 lw 5 t "QL"
