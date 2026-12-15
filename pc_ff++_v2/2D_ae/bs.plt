# gnuplot script to generate band structure, acousto-elastic interaction
# From: Phononic Crystals, 2nd Ed., Vincent Laude (De Gruyter, 2020)

a=1.0e-6 # lattice constant in m

#set term epslatex size 10cm,7cm
set term post eps enhanced

set xl "Reduced wavenumber, ka/2\{/Symbol p}"
set yl "Reduced frequency, {/Symbol w}a/2\{/Symbol p} (m/s)"
set style data dots
set grid

################# water/steel
# sq
set output "fig8_4.eps"
set xr [*:*]
set xtics ("M" -1, "{/Symbol G}" 0.0, "X" 1, "M" 2)
set yr [0:2500]
set yl "Reduced frequency, {/Symbol w} a/2\{/Symbol p} (m/s)"
set object 1 rectangle from -1,800 to 2,1023 back fc rgb "gray"
unset key
plot "bs2d_ae_sq_water_steel.dat" i 0 u ($1*2.0):($4*a) lw 5 not, "" i 1 u (-$1*2.0):($4*a) lw 5 not, "" i 2 u ($2*2.0+1.0):($4*a) lw 5 not
unset object 1

# hex
set output "fig8_5.eps"
set xr [*:*]
set xtics ("K" 1.0, "{/Symbol G}" 0.0, "M" 2.0, "M" -1.0)
set yr [0:2500]
set object 1 rectangle from -1,1445 to 2,1600 back fc rgb "gray"
set yl "Reduced frequency, {/Symbol w} a/2\{/Symbol p} (m/s)"
unset key
plot "bs2d_ae_hex2_water_steel.dat" i 0 u ($1*3.0/2.0):($4*a) lw 5 not, "" i 1 u (-$1*2.0):($4*a) lw 5 not, "" i 2 u ($2*2.0*sqrt(3.0)+1.0):($4*a) lw 5 not
unset object 1

# hc
set output "fig8_6.eps"
set xr [*:*]
set xtics ("K" 1.0, "{/Symbol G}" 0.0, "M" 2.0, "M" -1.0)
set yr [0:2500]
set object 1 rectangle from -1,709 to 2,1020 back fc rgb "gray"
set object 2 rectangle from -1,1525 to 2,1575 back fc rgb "gray"
set yl "Reduced frequency, {/Symbol w} a/2\{/Symbol p} (m/s)"
unset key
plot "bs2d_ae_hc_water_steel.dat" i 0 u ($1*3.0/2.0):($4*a) lw 5 not, "" i 1 u (-$1*2.0):($4*a) lw 5 not, "" i 2 u ($2*2.0*sqrt(3.0)+1.0):($4*a) lw 5 not
unset object 1
unset object 2

