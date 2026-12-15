# gnuplot script to generate band structures
# From: Phononic Crystals, Vincent Laude (De Gruyter, 2020)

set term post eps enhanced solid color 20

set xl "ka/2\{/Symbol p}"
set yl "{/Symbol w}a/2\{/Symbol p} (m/s)"
unset grid
set yr [0:2000]
set style data d
unset key
set xr [-1.4:0.8]
set label 1 "Re" at 0.5,-230
set label 2 "Im" at -1,-230

f1(x)= 514
f2(x)= 743
f3(x)=1110
f4(x)=1144

# PC
set output "fig9_14a.eps"
set object 1 rectangle from -1.4,f2(0) to 0.8,f3(0) back fc rgb "gray"
plot "cbs.dat" i 0 u 1:($1>=0?$5:NaN) lw 7, "" i 0 u 2:($2<=0?$5:NaN) lw 7, "bs_fluid.dat" i 0 u 1:4 lw 4, f1(x) ls 7, f2(x) ls 7, f3(x) ls 7, f4(x) ls 7

set output "fig9_14b.eps"
plot "cbs.dat" i 1 u 1:($1>=0?$5:NaN) lw 7, "" i 1 u (-sqrt($2**2+$4**2)):($2<=0?$5:NaN) lw 7, "bs_fluid.dat" i 1 u 1:4 lw 4, f1(x) ls 7, f2(x) ls 7, f3(x) ls 7, f4(x) ls 7

# waveguide
set xr [-0.3:0.8]
set yr [300:1300]
set label 1 "Re" at 0.6,100
set label 2 "Im" at -0.2,100
set output "fig9_15a.eps"
plot "bc_fluid_wg_ww=0.dat" i 0 u 1:($1>=0?$5:NaN) lw 7, "" i 0 u 2:($2<=0?$5:NaN) lw 7, "bs_wg_ww=0.dat" i 0 u 1:4 lw 4, f1(x) ls 7, f2(x) ls 7, f3(x) ls 7, f4(x) ls 7

set output "fig9_15b.eps"
plot "bc_fluid_wg_ww=a.dat" i 0 u 1:($1>=0?$5:NaN) lw 7, "" i 0 u 2:($2<=0?$5:NaN) lw 7, "bs_wg_ww=a.dat" i 0 u 1:4 lw 4, f1(x) ls 7, f2(x) ls 7, f3(x) ls 7, f4(x) ls 7

set xtics ("{/Symbol G}" 0, "X" 0.5)
set grid
unset label 1
unset label 2
set output "fig9_15c.eps"
plot "bs_wg_ww=a.dat" i 0 u 1:4 lw 7, f1(x) ls 7, f2(x) ls 7, f3(x) ls 7, f4(x) ls 7
