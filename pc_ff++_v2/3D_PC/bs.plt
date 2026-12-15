# gnuplot script to generate band structure
# From: Phononic Crystals, 2nd Ed., Vincent Laude (De Gruyter, 2020)

a=1.0e-6 # lattice constant in m

#set term epslatex size 12cm,8cm
set term post eps enhanced

set xl "Reduced wavenumber, ka/2\{/Symbol p}"
set yl "Reduced frequency, {/Symbol w} a/2\{/Symbol p} (m/s)"
set style data dots
set grid

###############################################################################
# polyester/steel
set output "fig6_19.eps"
set yr [0:2500]
set xr [-2.0:3.0]
set xtics ("U" -2.0, "L" -1.0, "{/Symbol G}" 0.0, "X" 1.0, "W" 2.0, "K" 3.0)
plot "bs3d_pc_fcc_polyester_steel.dat" i 0 u ($2):($4*a) lw 5 not, "" i 1 u (2.0*$1+1.0):($4*a) lw 5 not, "" i 2 u (4.0*($1-0.5)+2.0):($4*a) lw 5 not, "" i 3 u (-2.0*$1):($4*a) lw 5 not, "" i 4 u (4.0*($1-0.5)-1.0):($4*a) lw 5 not

###############################################################################
# epoxy/steel
set output "fig6_20.eps"
set yr [0:4500]
plot "bs3d_pc_fcc_epoxy_steel.dat" i 0 u ($2):($4*a) lw 5 not, "" i 1 u (2.0*$1+1.0):($4*a) lw 5 not, "" i 2 u (4.0*($1-0.5)+2.0):($4*a) lw 5 not, "" i 3 u (-2.0*$1):($4*a) lw 5 not, "" i 4 u (4.0*($1-0.5)-1.0):($4*a) lw 5 not


