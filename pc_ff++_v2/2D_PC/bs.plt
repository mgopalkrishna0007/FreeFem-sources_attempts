# gnuplot script to generate band structures
# From: Phononic Crystals, 2nd Ed., Vincent Laude (De Gruyter, 2020)

a=1.0e-6 # lattice constant in m

#set term epslatex size 12cm,7cm
set term post eps enhanced
set mono

set xl "Reduced wavenumber, ka/2\{/Symbol p}"
set yl "Reduced frequency, {/Symbol w} a/2\{/Symbol p} (m/s)"
#set xl "Reduced wavenumber, $ka/2\\pi$"
#set yl "Reduced frequency, $\\omega a/2\\pi$ (m/s)"
set style data dots
set grid

###############################################################################
# steel in epoxy, hex
set output "fig6_4a.eps"
set xr [*:*]
set xtics ("K" 1.0, "{/Symbol G}" 0.0, "M" 2.0, "M" -1.0)
#set xtics ("K" 1.0, "$\\Gamma$" 0.0, "M" 2.0, "M" -1.0)
set yr [0:3000]
set object 1 rectangle from -1,724 to 2,1586 back fc rgb "gray"
set object 2 rectangle from -1,2584 to 2,2859 back fc rgb "gray"
set yl "Reduced frequency, {/Symbol w} a/2\{/Symbol p} (m/s)"
#set yl "Reduced frequency, $\\omega a/2\\pi$ (m/s)"
unset key
set ytics format "%g"
set multiplot
set size 0.56,1
plot "bs2d_pc_hex_epoxy_steel.dat" i 0 u ($1*3.0/2.0):($7<0.9?$4*a:NaN) lw 5 not, "" i 1 u (-$1*2.0):($7<0.9?$4*a:NaN) lw 5 not, "" i 2 u ($2*2.0*sqrt(3.0)+1.0):($7<0.9?$4*a:NaN) lw 5 not
unset yl
set ytics format ""
set origin 0.56,0
set size 0.44,1
set object 1 rectangle from -1,389 to 2,1329 back fc rgb "gray"
set object 2 rectangle from -1,1567 to 2,1855 back fc rgb "gray"
set object 3 rectangle from -1,2466 to 2,2587 back fc rgb "gray"
plot "bs2d_pc_hex_epoxy_steel.dat" i 0 u ($1*3.0/2.0):($7>0.9?$4*a:NaN) lw 5 not, "" i 1 u (-$1*2.0):($7>0.9?$4*a:NaN) lw 5 not, "" i 2 u ($2*2.0*sqrt(3.0)+1.0):($7>0.9?$4*a:NaN) lw 5 not
unset multiplot
set size 1,1
set origin 0,0
unset object 1
unset object 2
unset object 3

# hc
set output "fig6_7.eps"
set xr [*:*]
set xtics ("K" 1.0, "{/Symbol G}" 0.0, "M" 2.0, "M" -1.0)
#set xtics ("K" 1.0, "$\\Gamma$" 0.0, "M" 2.0, "M" -1.0)
set yr [0:3000]
set object 1 rectangle from -1,1104 to 2,1860 back fc rgb "gray"
set object 2 rectangle from -1,1990 to 2,2644 back fc rgb "gray"
set object 3 rectangle from -1,2778 to 2,3000 back fc rgb "gray"
set yl "Reduced frequency, {/Symbol w} a/2\{/Symbol p} (m/s)"
#set yl "Reduced frequency, $\\omega a/2\\pi$ (m/s)"
unset key
set ytics format "%g"
set multiplot
set size 0.56,1
plot "bs2d_pc_hc_epoxy_steel.dat" i 0 u ($1*3.0/2.0):($7<0.9?$4*a:NaN) lw 5 not, "" i 1 u (-$1*2.0):($7<0.9?$4*a:NaN) lw 5 not, "" i 2 u ($2*2.0*sqrt(3.0)+1.0):($7<0.9?$4*a:NaN) lw 5 not
unset yl
set ytics format ""
set origin 0.56,0
set size 0.44,1
set object 1 rectangle from -1,721 to 2,1170 back fc rgb "gray"
set object 2 rectangle from -1,1238 to 2,1829 back fc rgb "gray"
set object 3 rectangle from -1,1886 to 2,2409 back fc rgb "gray"
set object 4 rectangle from -1,2463 to 2,2597 back fc rgb "gray"
set object 5 rectangle from -1,2668 to 2,2819 back fc rgb "gray"
set object 6 rectangle from -1,2845 to 2,3000 back fc rgb "gray"
plot "bs2d_pc_hc_epoxy_steel.dat" i 0 u ($1*3.0/2.0):($7>0.9?$4*a:NaN) lw 5 not, "" i 1 u (-$1*2.0):($7>0.9?$4*a:NaN) lw 5 not, "" i 2 u ($2*2.0*sqrt(3.0)+1.0):($7>0.9?$4*a:NaN) lw 5 not
unset multiplot
set size 1,1
set origin 0,0
unset object 1
unset object 2
unset object 3
unset object 4
unset object 5
unset object 6

# sq
set output "fig6_6.eps"
set xr [*:*]
set xtics ("M" -1, "{/Symbol G}" 0.0, "X" 1, "M" 2)
#set xtics ("X" 1.0, "$\\Gamma$" 0.0, "M" 2.0, "M" -1.0)
set yr [0:3000]
set yl "Reduced frequency, {/Symbol w} a/2\{/Symbol p} (m/s)"
#set yl "Reduced frequency, $\\omega a/2\\pi$ (m/s)"
set object 1 rectangle from -1,716 to 2,1898 back fc rgb "gray"
set object 2 rectangle from -1,2057 to 2,2148 back fc rgb "gray"
set object 3 rectangle from -1,2208 to 2,2419 back fc rgb "gray"
set object 4 rectangle from -1,2547 to 2,2768 back fc rgb "gray"
unset key
set ytics format "%g"
set multiplot
set size 0.56,1
plot "bs2d_pc_sq_epoxy_steel.dat" i 0 u ($1*2.0):($7<0.9?$4*a:NaN) lw 5 not, "" i 1 u (-$1*2.0):($7<0.9?$4*a:NaN) lw 5 not, "" i 2 u ($2*2.0+1.0):($7<0.9?$4*a:NaN) lw 5 not
unset yl
set ytics format ""
set origin 0.56,0
set size 0.44,1
set object 1 rectangle from -1,457 to 2,1288 back fc rgb "gray"
set object 2 rectangle from -1,1370 to 2,1929 back fc rgb "gray"
set object 3 rectangle from -1,2067 to 2,2191 back fc rgb "gray"
set object 4 rectangle from -1,2503 to 2,2728 back fc rgb "gray"
set object 5 rectangle from -1,2862 to 2,2923 back fc rgb "gray"
plot "bs2d_pc_sq_epoxy_steel.dat" i 0 u ($1*2.0):($7>0.9?$4*a:NaN) lw 5 not, "" i 1 u (-$1*2.0):($7>0.9?$4*a:NaN) lw 5 not, "" i 2 u ($2*2.0+1.0):($7>0.9?$4*a:NaN) lw 5 not
unset multiplot
set size 1,1
set origin 0,0
unset object 1
unset object 2
unset object 3
unset object 4
unset object 5

###############################################################################
# epoxy in steel, hex
set output "fig6_8.eps"
set xr [*:*]
set xtics ("K" 1.0, "{/Symbol G}" 0.0, "M" 2.0, "M" -1.0)
#set xtics ("K" 1.0, "$\\Gamma$" 0.0, "M" 2.0, "M" -1.0)
set yr [0:3000]
#set object 1 rectangle from -1,2054 to 2,2597 back fc rgb "gray"
set yl "Reduced frequency, {/Symbol w} a/2\{/Symbol p} (m/s)"
#set yl "Reduced frequency, $\\omega a/2\\pi$ (m/s)"
unset key
set ytics format "%g"
set multiplot
set size 0.56,1
plot "bs2d_pc_hex_steel_epoxy.dat" i 0 u ($1*3.0/2.0):($7<0.9?$4*a:NaN) lw 5 not, "" i 1 u (-$1*2.0):($7<0.9?$4*a:NaN) lw 5 not, "" i 2 u ($2*2.0*sqrt(3.0)+1.0):($7<0.9?$4*a:NaN) lw 5 not
unset yl
set ytics format ""
set origin 0.56,0
set size 0.44,1
#set object 1 rectangle from -1,1360 to 2,1749 back fc rgb "gray"
plot "bs2d_pc_hex_steel_epoxy.dat" i 0 u ($1*3.0/2.0):($7>0.9?$4*a:NaN) lw 5 not, "" i 1 u (-$1*2.0):($7>0.9?$4*a:NaN) lw 5 not, "" i 2 u ($2*2.0*sqrt(3.0)+1.0):($7>0.9?$4*a:NaN) lw 5 not
unset object 1
unset object 2
unset object 3
unset multiplot
set size 1,1
set origin 0,0

# hc
set output "fig6_10.eps"
set xr [*:*]
set xtics ("K" 1.0, "{/Symbol G}" 0.0, "M" 2.0, "M" -1.0)
#set xtics ("K" 1.0, "$\\Gamma$" 0.0, "M" 2.0, "M" -1.0)
set yr [0:3000]
set object 1 rectangle from -1,2054 to 2,2597 back fc rgb "gray"
set yl "Reduced frequency, {/Symbol w} a/2\{/Symbol p} (m/s)"
#set yl "Reduced frequency, $\\omega a/2\\pi$ (m/s)"
unset key
set ytics format "%g"
set multiplot
set size 0.56,1
plot "bs2d_pc_hc_steel_epoxy.dat" i 0 u ($1*3.0/2.0):($7<0.9?$4*a:NaN) lw 5 not, "" i 1 u (-$1*2.0):($7<0.9?$4*a:NaN) lw 5 not, "" i 2 u ($2*2.0*sqrt(3.0)+1.0):($7<0.9?$4*a:NaN) lw 5 not
unset yl
set ytics format ""
set origin 0.56,0
set size 0.44,1
set object 1 rectangle from -1,1360 to 2,1749 back fc rgb "gray"
set object 2 rectangle from -1,1933 to 2,2291 back fc rgb "gray"
set object 3 rectangle from -1,2819 to 2,2913 back fc rgb "gray"
plot "bs2d_pc_hc_steel_epoxy.dat" i 0 u ($1*3.0/2.0):($7>0.9?$4*a:NaN) lw 5 not, "" i 1 u (-$1*2.0):($7>0.9?$4*a:NaN) lw 5 not, "" i 2 u ($2*2.0*sqrt(3.0)+1.0):($7>0.9?$4*a:NaN) lw 5 not
unset object 1
unset object 2
unset object 3
unset multiplot
set size 1,1
set origin 0,0

# sq
set output "fig6_9.eps"
set xr [*:*]
set xtics ("M" -1, "{/Symbol G}" 0.0, "X" 1, "M" 2)
#set xtics ("X" 1.0, "$\\Gamma$" 0.0, "M" 2.0, "M" -1.0)
set yr [0:3000]
set yl "Reduced frequency, {/Symbol w} a/2\{/Symbol p} (m/s)"
#set yl "Reduced frequency, $\\omega a/2\\pi$ (m/s)"
set object 1 rectangle from -1,2036 to 2,2355 back fc rgb "gray"
unset key
set ytics format "%g"
set multiplot
set size 0.56,1
plot "bs2d_pc_sq_steel_epoxy.dat" i 0 u ($1*2.0):($7<0.9?$4*a:NaN) lw 5 not, "" i 1 u (-$1*2.0):($7<0.9?$4*a:NaN) lw 5 not, "" i 2 u ($2*2.0+1.0):($7<0.9?$4*a:NaN) lw 5 not
unset yl
set ytics format ""
set origin 0.56,0
set size 0.44,1
set object 1 rectangle from -1,1715 to 2,2022 back fc rgb "gray"
plot "bs2d_pc_sq_steel_epoxy.dat" i 0 u ($1*2.0):($7>0.9?$4*a:NaN) lw 5 not, "" i 1 u (-$1*2.0):($7>0.9?$4*a:NaN) lw 5 not, "" i 2 u ($2*2.0+1.0):($7>0.9?$4*a:NaN) lw 5 not
unset object 1
unset multiplot
set size 1,1
set origin 0,0

###############################################################################
# voids in steel, hex
set output "fig6_11.eps"
set xr [*:*]
set xtics ("K" 1.0, "{/Symbol G}" 0.0, "M" 2.0, "M" -1.0)
#set xtics ("K" 1.0, "$\\Gamma$" 0.0, "M" 2.0, "M" -1.0)
set yr [0:3500]
#set object 1 rectangle from -1,2054 to 2,2597 back fc rgb "gray"
set yl "Reduced frequency, {/Symbol w} a/2\{/Symbol p} (m/s)"
#set yl "Reduced frequency, $\\omega a/2\\pi$ (m/s)"
unset key
set ytics format "%g"
set multiplot
set size 0.56,1
plot "bs2d_pc_hex_steel_void.dat" i 0 u ($1*3.0/2.0):($7<0.9?$4*a:NaN) lw 5 not, "" i 1 u (-$1*2.0):($7<0.9?$4*a:NaN) lw 5 not, "" i 2 u ($2*2.0*sqrt(3.0)+1.0):($7<0.9?$4*a:NaN) lw 5 not
unset yl
set ytics format ""
set origin 0.56,0
set size 0.44,1
#set object 1 rectangle from -1,1360 to 2,1749 back fc rgb "gray"
plot "bs2d_pc_hex_steel_void.dat" i 0 u ($1*3.0/2.0):($7>0.9?$4*a:NaN) lw 5 not, "" i 1 u (-$1*2.0):($7>0.9?$4*a:NaN) lw 5 not, "" i 2 u ($2*2.0*sqrt(3.0)+1.0):($7>0.9?$4*a:NaN) lw 5 not
unset multiplot
set size 1,1
set origin 0,0

# hc
set output "fig6_13.eps"
set xr [*:*]
set xtics ("K" 1.0, "{/Symbol G}" 0.0, "M" 2.0, "M" -1.0)
set yr [0:3500]
set object 1 rectangle from -1,1989 to 2,2799 back fc rgb "gray"
#set yl "Reduced frequency, {/Symbol w} a/2\{/Symbol p} (m/s)"
set yl "Reduced frequency, $\\omega a/2\\pi$ (m/s)"
unset key
set ytics format "%g"
set multiplot
set size 0.56,1
plot "bs2d_pc_hc_steel_void.dat" i 0 u ($1*3.0/2.0):($7<0.9?$4*a:NaN) lw 5 not, "" i 1 u (-$1*2.0):($7<0.9?$4*a:NaN) lw 5 not, "" i 2 u ($2*2.0*sqrt(3.0)+1.0):($7<0.9?$4*a:NaN) lw 5 not
unset yl
set ytics format ""
set origin 0.56,0
set size 0.44,1
set object 1 rectangle from -1,1354 to 2,2188 back fc rgb "gray"
plot "bs2d_pc_hc_steel_void.dat" i 0 u ($1*3.0/2.0):($7>0.9?$4*a:NaN) lw 5 not, "" i 1 u (-$1*2.0):($7>0.9?$4*a:NaN) lw 5 not, "" i 2 u ($2*2.0*sqrt(3.0)+1.0):($7>0.9?$4*a:NaN) lw 5 not
unset object 1
unset object 2
unset object 3
unset multiplot
set size 1,1
set origin 0,0

# voids in steel, sq
set output "fig6_12.eps"
set xr [*:*]
set xtics ("M" -1, "{/Symbol G}" 0.0, "X" 1, "M" 2)
#set xtics ("X" 1.0, "$\\Gamma$" 0.0, "M" 2.0, "M" -1.0)
set yr [0:3500]
set yl "Reduced frequency, {/Symbol w} a/2\{/Symbol p} (m/s)"
#set yl "Reduced frequency, $\\omega a/2\\pi$ (m/s)"
set ytics format "%g"
set object 1 rectangle from -1,1986 to 2,2447 back fc rgb "gray"
unset key
set multiplot
set size 0.56,1
plot "bs2d_pc_sq_steel_void.dat" i 0 u ($1*2.0):($7<0.9?$4*a:NaN) lw 5 not, "" i 1 u (-$1*2.0):($7<0.9?$4*a:NaN) lw 5 not, "" i 2 u ($2*2.0+1.0):($7<0.9?$4*a:NaN) lw 5 not
unset yl
set ytics format ""
set origin 0.56,0
set size 0.44,1
set object 1 rectangle from -1,1575 to 2,2166 back fc rgb "gray"
plot "bs2d_pc_sq_steel_void.dat" i 0 u ($1*2.0):($7>0.9?$4*a:NaN) lw 5 not, "" i 1 u (-$1*2.0):($7>0.9?$4*a:NaN) lw 5 not, "" i 2 u ($2*2.0+1.0):($7>0.9?$4*a:NaN) lw 5 not
unset object 1
unset multiplot
set size 1,1
set origin 0,0

###############################################################################
# voids in si, sq
set output "fig6_14.eps"
set xr [*:*]
set xtics ("M" -1, "{/Symbol G}" 0.0, "X" 1, "M" 2)
#set xtics ("X" 1.0, "$\\Gamma$" 0.0, "M" 2.0, "M" -1.0)
set yr [0:6000]
set yl "Reduced frequency, {/Symbol w} a/2\{/Symbol p} (m/s)"
#set yl "Reduced frequency, $\\omega a/2\\pi$ (m/s)"
set ytics format "%g"
set object 1 rectangle from -1,3067 to 2,3642 back fc rgb "gray"
unset key
set multiplot
set size 0.56,1
plot "bs2d_pc_sq_si_void.dat" i 0 u ($1*2.0):($7<0.9?$4*a:NaN) lw 3 not, "" i 1 u (-$1*2.0):($7<0.9?$4*a:NaN) lw 3 not, "" i 2 u ($2*2.0+1.0):($7<0.9?$4*a:NaN) lw 3 not, "bs2d_pc_sq_si_void2.dat" i 0 u ($1*2.0):($7<0.9?$4*a:NaN) lw 5 not, "" i 1 u (-$1*2.0):($7<0.9?$4*a:NaN) lw 5 not, "" i 2 u ($2*2.0+1.0):($7<0.9?$4*a:NaN) lw 5 not
unset yl
set ytics format ""
set origin 0.56,0
set size 0.44,1
set object 1 rectangle from -1,2800 to 2,3860 back fc rgb "gray"
plot "bs2d_pc_sq_si_void.dat" i 0 u ($1*2.0):($7>0.9?$4*a:NaN) lw 5 not, "" i 1 u (-$1*2.0):($7>0.9?$4*a:NaN) lw 5 not, "" i 2 u ($2*2.0+1.0):($7>0.9?$4*a:NaN) lw 5 not
unset object 1
unset multiplot
set size 1,1
set origin 0,0

###############################################################################
# voids in teo2, sq
set output "fig6_15.eps"
set xr [*:*]
set xtics ("M" -1, "{/Symbol G}" 0.0, "X" 1, "M" 2)
#set xtics ("X" 1.0, "$\\Gamma$" 0.0, "M" 2.0, "M" -1.0)
set yr [0:5000]
set yl "Reduced frequency, {/Symbol w} a/2\{/Symbol p} (m/s)"
#set yl "Reduced frequency, $\\omega a/2\\pi$ (m/s)"
set ytics format "%g"
unset key
set multiplot
set size 0.56,1
plot "bs2d_pc_sq_teo2_void.dat" i 0 u ($1*2.0):($7<0.9?$4*a:NaN) lw 3 not, "" i 1 u (-$1*2.0):($7<0.9?$4*a:NaN) lw 3 not, "" i 2 u ($2*2.0+1.0):($7<0.9?$4*a:NaN) lw 3 not, "bs2d_pc_sq_teo2_void2.dat" i 0 u ($1*2.0):($7<0.9?$4*a:NaN) lw 5 not, "" i 1 u (-$1*2.0):($7<0.9?$4*a:NaN) lw 5 not, "" i 2 u ($2*2.0+1.0):($7<0.9?$4*a:NaN) lw 5 not
unset yl
set ytics format ""
set origin 0.56,0
set size 0.44,1
set object 1 rectangle from -1,2585 to 2,3550 back fc rgb "gray"
plot "bs2d_pc_sq_teo2_void.dat" i 0 u ($1*2.0):($7>0.9?$4*a:NaN) lw 5 not, "" i 1 u (-$1*2.0):($7>0.9?$4*a:NaN) lw 5 not, "" i 2 u ($2*2.0+1.0):($7>0.9?$4*a:NaN) lw 5 not
unset object 1
unset multiplot
set size 1,1
set origin 0,0

####################################### piezo
# voids in LNO ZX, sq
set output "fig6_16.eps"
set xr [*:*]
set xtics ("{/Symbol G}" 0, "X" 1, "M" 2, "Y" 3, "{/Symbol G}" 4)
#set xtics ("$\\Gamma$" 0, "X" 1, "M" 2, "Y" 3, "$\\Gamma$" 4)
set yr [0:4500]
set yl "Reduced frequency, {/Symbol w} a/2\{/Symbol p} (m/s)"
#set yl "Reduced frequency, $\\omega a/2\\pi$ (m/s)"
set ytics format "%g"
unset key
set multiplot
set size 0.56,1
set object 1 rectangle from 0,1916 to 4,2724 back fc rgb "gray"
plot "bs2d_pc_sq_lno_void.dat" i 0 u ($1*2.0):($4*a) lw 5 not, "" i 1 u ($2*2.0+1.0):($4*a) lw 5 not, "" i 3 u (-$1*2.0+3.0):($4*a) lw 5 not, "" i 2 u (-$2*2.0+4.0):($4*a) lw 5 not
unset yl
set ytics format ""
set origin 0.56,0
set size 0.44,1
unset object 1
set object 1 rectangle from 0,1811 to 4,2499 back fc rgb "gray"
plot "bs2d_pc_sq_lnonp_void.dat" i 0 u ($1*2.0):($4*a) lw 3 not, "" i 1 u ($2*2.0+1.0):($4*a) lw 3 not, "" i 3 u (-$1*2.0+3.0):($4*a) lw 3 not, "" i 2 u (-$2*2.0+4.0):($4*a) lw 3 not
unset multiplot
set size 1,1
set origin 0,0

# voids in LNO YX, sq
set output "fig6_17.eps"
set xr [*:*]
set xtics ("{/Symbol G}" 0, "X" 1, "M" 2, "Y" 3, "{/Symbol G}" 4)
#set xtics ("$\\Gamma$" 0, "X" 1, "M" 2, "Y" 3, "$\\Gamma$" 4)
set yr [0:4500]
set yl "Reduced frequency, {/Symbol w} a/2\{/Symbol p} (m/s)"
#set yl "Reduced frequency, $\\omega a/2\\pi$ (m/s)"
set ytics format "%g"
unset key
set multiplot
set size 0.56,1
set object 1 rectangle from 0,1942 to 4,2568 back fc rgb "gray"
plot "bs2d_pc_sq_lnoYX_void.dat" i 0 u ($1*2.0):($4*a) lw 5 not, "" i 1 u ($2*2.0+1.0):($4*a) lw 5 not, "" i 3 u (-$1*2.0+3.0):($4*a) lw 5 not, "" i 2 u (-$2*2.0+4.0):($4*a) lw 5 not
unset yl
set ytics format ""
set origin 0.56,0
set size 0.44,1
unset object 1
set object 1 rectangle from 0,1884 to 4,2487.2 back fc rgb "gray"
plot "bs2d_pc_sq_lnoYXnp_void.dat" i 0 u ($1*2.0):($4*a) lw 3 not, "" i 1 u ($2*2.0+1.0):($4*a) lw 3 not, "" i 3 u (-$1*2.0+3.0):($4*a) lw 3 not, "" i 2 u (-$2*2.0+4.0):($4*a) lw 3 not
unset multiplot
set size 1,1
set origin 0,0

# voids in LNO XY, sq
set output "fig6_18.eps"
set xr [*:*]
set xtics ("{/Symbol G}" 0, "X" 1, "M" 2, "Y" 3, "{/Symbol G}" 4)
#set xtics ("$\\Gamma$" 0, "X" 1, "M" 2, "Y" 3, "$\\Gamma$" 4)
set yr [0:4500]
set yl "Reduced frequency, {/Symbol w} a/2\{/Symbol p} (m/s)"
#set yl "Reduced frequency, $\\omega a/2\\pi$ (m/s)"
set ytics format "%g"
unset key
set multiplot
set size 0.56,1
set object 1 rectangle from 0,1947 to 4,2489 back fc rgb "gray"
plot "bs2d_pc_sq_lnoXY_void.dat" i 0 u ($1*2.0):($4*a) lw 5 not, "" i 1 u ($2*2.0+1.0):($4*a) lw 5 not, "" i 3 u (-$1*2.0+3.0):($4*a) lw 5 not, "" i 2 u (-$2*2.0+4.0):($4*a) lw 5 not
unset yl
set ytics format ""
set origin 0.56,0
set size 0.44,1
unset object 1
set object 1 rectangle from 0,1884 to 4,2489 back fc rgb "gray"
plot "bs2d_pc_sq_lnoXYnp_void.dat" i 0 u ($1*2.0):($4*a) lw 3 not, "" i 1 u ($2*2.0+1.0):($4*a) lw 3 not, "" i 3 u (-$1*2.0+3.0):($4*a) lw 3 not, "" i 2 u (-$2*2.0+4.0):($4*a) lw 3 not
unset multiplot
set size 1,1
set origin 0,0

