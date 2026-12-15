# gnuplot script to generate band structures
# From: Phononic Crystals, Vincent Laude (De Gruyter, 2020)

a=1.0e-6 # lattice constant in m

#set term epslatex size 10cm,8cm
set term post eps enhanced

set xl "Reduced wavenumber, ka/2\{/Symbol p}"
set yl "Reduced frequency, {/Symbol w} a/2\{/Symbol p} (m/s)"
set style data dots
set grid

###############################################################################
# air/rigid
set output "fig4_8a.eps"
set xr [*:*]
set xtics ("M" -1, "{/Symbol G}" 0.0, "X" 1, "M" 2)
set yr [0:600]
set object 1 rectangle from -1.0,160 to 2.0,228 back fc rgb "gray"
plot "bs2d_sc_sq_air_rigid.dat" i 0 u ($1*2.0):($4*a) lw 5 not, "" i 1 u (-$1*2.0):($4*a) lw 5 not, "" i 2 u ($2*2.0+1.0):($4*a) lw 5 not
unset object 1

set output "fig4_10a.eps"
set xr [*:*]
set yr [0:600]
set xtics ("M" 1.0, "{/Symbol G}" 0.0, "K" 2.0, "K" -1.0, "M'" -2.0, "K'" -1.5)
plot "bs2d_sc_hex_air_rigid.dat" i 0 u (-$1*3.0/2.0):($4*a) lw 5 not, "" i 1 u ($1*2.0):($4*a) lw 5 not, "" i 2 u (-$2*2.0*sqrt(3.0)+2.0):($4*a) lw 5 not

set output "fig4_11a.eps"
set xr [*:*]
set yr [0:600]
set xtics ("M" 1.0, "{/Symbol G}" 0.0, "K" 2.0, "K" -1.0)
set object 1 rectangle from -1.0,170 to 2.0,211 back fc rgb "gray"
set object 2 rectangle from -1.0,332 to 2.0,351 back fc rgb "gray"
plot "bs2d_sc_hc_air_rigid.dat" i 0 u (-$1*3.0/2.0):($4*a) lw 5 not, "" i 1 u ($1*2.0):($4*a) lw 5 not, "" i 2 u (-$2*2.0*sqrt(3.0)+2.0):($4*a) lw 5 not
unset object 1
unset object 2

###############################################################################
# water/steel
set output "fig4_13a.eps"
set xtics ("M" -1, "{/Symbol G}" 0.0, "X" 1, "M" 2)
set yr [0:2500]
set object 1 rectangle from -1.0,800 to 2.0,1023 back fc rgb "gray"
plot "bs2d_sc_sq_water_steel.dat" i 0 u ($1*2.0):($4*a) lw 5 not, "" i 1 u (-$1*2.0):($4*a) lw 5 not, "" i 2 u ($2*2.0+1.0):($4*a) lw 5 not

set output "fig4_15a.eps"
set xr [*:*]
set xtics ("M" 1.0, "{/Symbol G}" 0.0, "K" 2.0, "K" -1.0)
set object 1 rectangle from -1.0,1445 to 2.0,1600 back fc rgb "gray"
plot "bs2d_sc_hex_water_steel.dat" i 0 u (-$1*3.0/2.0):($4*a) lw 5 not, "" i 1 u ($1*2.0):($4*a) lw 5 not, "" i 2 u (-$2*2.0*sqrt(3.0)+2.0):($4*a) lw 5 not

set output "fig4_17a.eps"
set xr [*:*]
set object 1 rectangle from -1.0,709 to 2.0,1020 back fc rgb "gray"
set object 2 rectangle from -1.0,1525 to 2.0,1575 back fc rgb "gray"
plot "bs2d_sc_hc_water_steel.dat" i 0 u (-$1*3.0/2.0):($4*a) lw 5 not, "" i 1 u ($1*2.0):($4*a) lw 5 not, "" i 2 u (-$2*2.0*sqrt(3.0)+2.0):($4*a) lw 5 not

###############################################################################
