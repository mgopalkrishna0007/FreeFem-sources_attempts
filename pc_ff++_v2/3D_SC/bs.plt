# gnuplot script to generate band structures
# From: Phononic Crystals, 2nd Ed., Vincent Laude (De Gruyter, 2020)

a=1.0e-6 # lattice constant in m

#set term epslatex size 10cm,8cm
set term post eps enhanced

set xl "Reduced wavenumber, ka/2\{/Symbol p}"
set yl "Reduced frequency, {/Symbol w}a/2\{/Symbol p} (m/s)"
set style data dots
set grid

###############################################################################
# water/air
set output "fig24.eps"
set xr [*:*]
set xtics ("R" -1.0, "{/Symbol G}" 0.0, "X" 1.0, "M" 2.0)
set yr [0:1200]
#set object 1 rectangle from -1.0,160 to 2.0,228 back fc rgb "gray"
#set label 1 "1" at 0.3,100 center front
plot "bs3d_sc_sc_water_air.dat" i 0 u (2.0*$1):($4*a) lw 5 not, "" i 1 u (-2.0*$1):($4*a) lw 5 not, "" i 2 u (2.0*$2+1.0):($4*a) lw 5 not

set output "fig25.eps"
set xr [*:*]
set xtics ("U" -2.0, "L" -1.0, "{/Symbol G}" 0.0, "X" 1.0, "W" 2.0, "K" 3.0)
set yr [0:1200]
#set object 1 rectangle from -2.0,160 to 3.0,228 back fc rgb "gray"
#set label 1 "1" at 0.3,100 center front
plot "bs3d_sc_fcc_water_air.dat" i 0 u ($2):($4*a) lw 5 not, "" i 1 u (2.0*$1+1.0):($4*a) lw 5 not, "" i 2 u (4.0*($1-0.5)+2.0):($4*a) lw 5 not, "" i 3 u (-2.0*$1):($4*a) lw 5 not, "" i 4 u (4.0*($1-0.5)-1.0):($4*a) lw 5 not

###############################################################################
# water/steel
set output "fig26.eps"
set xtics ("U" -2.0, "L" -1.0, "{/Symbol G}" 0.0, "X" 1.0, "W" 2.0, "K" 3.0)
set yr [0:2500]
set object 1 rectangle from -2.0,1221.5 to 3.0,1465 back fc rgb "gray"
#set label 1 "1" at 0.3,280 center front
plot "bs3d_sc_fcc_water_tc_c.dat" i 0 u ($2):($4*a) lw 5 not, "" i 1 u (2.0*$1+1.0):($4*a) lw 5 not, "" i 2 u (4.0*($1-0.5)+2.0):($4*a) lw 5 not, "" i 3 u (-2.0*$1):($4*a) lw 5 not, "" i 4 u (4.0*($1-0.5)-1.0):($4*a) lw 5 not


