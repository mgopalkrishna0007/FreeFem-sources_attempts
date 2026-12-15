# gnuplot script to generate band structures
# From: Phononic Crystals, Vincent Laude (De Gruyter, 2020)

a=1.0e-6 # lattice constant in m

#set term epslatex size 12cm,8cm
set term post eps enhanced color

set xl "Reduced wavenumber, ka/2\{/Symbol p}"
set yl "Reduced frequency, {/Symbol w} a/2\{/Symbol p} (m/s)"
set style data dots
set grid
set palette grey

# voids in si, sq
set output "fig7_4.eps"
set xr [-1:2]
set xtics ("M" -1, "{/Symbol G}" 0.0, "X" 1, "M" 2)
set yr [0:5000]
set yl "Reduced frequency, {/Symbol w} a/2\{/Symbol p} (m/s)"
set ytics format "%g"
set object 1 rectangle from -1,2931 to 2,3189 back fc rgb "gray40"
unset key
plot "bs2d_slab_sq_si_void.dat" i 0 u ($1*2.0):($4*a) lw 5 not, "" i 1 u (-$1*2.0):($4*a) lw 5 not, "" i 2 u ($2*2.0+1.0):($4*a) lw 5 not
unset object 1

# voids in si, hex
set output "fig7_5.eps"
set xr [-1:2]
set xtics ("K" 1.0, "{/Symbol G}" 0.0, "M" 2.0, "M" -1.0)
set yr [0:5000]
set yl "Reduced frequency, {/Symbol w} a/2\{/Symbol p} (m/s)"
set ytics format "%g"
#set object 1 rectangle from -1,3067 to 2,3642 back fc rgb "gray"
unset key
plot "bs2d_slab_hex_si_void.dat" i 0 u ($1*3.0/2.0):($4*a) lw 5 not, "" i 1 u (-$1*2.0):($4*a) lw 5 not, "" i 2 u ($2*2.0*sqrt(3.0)+1.0):($4*a) lw 5 not
unset object 1

# voids in si, hc
set output "fig7_6.eps"
set xr [-1:2]
set xtics ("K" 1.0, "{/Symbol G}" 0.0, "M" 2.0, "M" -1.0)
set yr [0:5000]
set yl "Reduced frequency, {/Symbol w} a/2\{/Symbol p} (m/s)"
set ytics format "%g"
set object 1 rectangle from -1,2981 to 2,3969 back fc rgb "gray"
unset key
plot "bs2d_slab_hc_si_void.dat" i 0 u ($1*3.0/2.0):($4*a) lw 5 not, "" i 1 u (-$1*2.0):($4*a) lw 5 not, "" i 2 u ($2*2.0*sqrt(3.0)+1.0):($4*a) lw 5 not
unset object 1

# w in sio2, sq
set output "fig7_8.eps"
set xr [-1:2]
set xtics ("M" -1, "{/Symbol G}" 0.0, "X" 1, "M" 2)
set yr [0:3000]
set yl "Reduced frequency, {/Symbol w} a/2\{/Symbol p} (m/s)"
set ytics format "%g"
set object 1 rectangle from -1,1568 to 2,1870 back fc rgb "gray"
unset key
plot "bs2d_slab_sq_sio2_w.dat" i 0 u ($1*2.0):($4*a) lw 5 not, "" i 1 u (-$1*2.0):($4*a) lw 5 not, "" i 2 u ($2*2.0+1.0):($4*a) lw 5 not
unset object 1

# w in sio2, hex
set output "fig7_9.eps"
set xr [-1:2]
set xtics ("K" 1.0, "{/Symbol G}" 0.0, "M" 2.0, "M" -1.0)
set yr [0:3000]
set yl "Reduced frequency, {/Symbol w} a/2\{/Symbol p} (m/s)"
set ytics format "%g"
set object 1 rectangle from -1,1601 to 2,1955 back fc rgb "gray"
unset key
plot "bs2d_slab_hex_sio2_w.dat" i 0 u ($1*3.0/2.0):($4*a) lw 5 not, "" i 1 u (-$1*2.0):($4*a) lw 5 not, "" i 2 u ($2*2.0*sqrt(3.0)+1.0):($4*a) lw 5 not
unset object 1

# w in sio2, hc
set output "fig7_10.eps"
set xr [-1:2]
set xtics ("K" 1.0, "{/Symbol G}" 0.0, "M" 2.0, "M" -1.0)
set yr [0:4000]
set yl "Reduced frequency, {/Symbol w} a/2\{/Symbol p} (m/s)"
set ytics format "%g"
set object 1 rectangle from -1,3093 to 2,3259 back fc rgb "gray"
unset key
plot "bs2d_slab_hc_sio2_w.dat" i 0 u ($1*3.0/2.0):($4*a) lw 5 not, "" i 1 u (-$1*2.0):($4*a) lw 5 not, "" i 2 u ($2*2.0*sqrt(3.0)+1.0):($4*a) lw 5 not
unset object 1
