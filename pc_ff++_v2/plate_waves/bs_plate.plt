# gnuplot script to generate band structures
# From: Phononic Crystals, Vincent Laude (De Gruyter, 2020)

#set term epslatex size 12cm,8cm
set term post eps enhanced

set xl "Reduced wavenumber, k_2h/(2{/Symbol p})"
set yl "Reduced frequency, {/Symbol w}a/2\{/Symbol p} (m/s)"
set style data dots
set grid
set yr [0:11000]
set xr [0:2]

set output "fig14a.eps"
plot "bs_silicon_plate.dat" u 1:($3>0.99?$2:NaN) lw 4 not, "" u 1:($3<0.01?$2:NaN) lw 7 not

# Uncomment the following lines to generate the bottom of figure 5.14
#set output "fig14b.eps"
#set auto
#set style data lines
#unset grid
#set xl "disp. (norm.)"
#set xr [-1:1]
#set xtics -1,1
#set yl "plate thickness (norm.)"
#unset yl
#set ytics format ""
#set yr [-0.5:0.5]
#unset key
#set multiplot layout 2,4
#set label 1 "1" at -0.5,-0.4
#plot "u1.txt" u ($3/2.0):1 lw 5
#set label 1 "3" at -0.5,-0.4
#set label 2 "0" at -1.6,0.5
#set label 3 "$-h$" at -2,-0.5
#plot "u3.txt" u ($3/2.5):1 lw 5
#set label 1 "6" at -0.5,-0.4
#unset label 2
#unset label 3
#plot "u6.txt" u ($3/3.0):1 lw 5
#set label 1 "9" at 0.5,-0.4
#plot "u9.txt" u ($3/5.0):1 lw 5
#set label 1 "0" at 0.3,-0.4
#plot "u0.txt" u ($5/4.0):1 lw 5, "" u ($6/4.0):1 lw 5
#set label 1 "2" at 0.3,-0.4
#set label 2 "0" at -1.6,0.5
#set label 3 "$-h$" at -2,-0.5
#plot "u2.txt" u ($5/4.0):1 lw 5, "" u ($6/4.0):1 lw 5
#set label 1 "4" at -0.5,-0.4
#unset label 2
#unset label 3
#plot "u4.txt" u ($5/4.0):1 lw 5, "" u ($6/4.0):1 lw 5
#set label 1 "5" at 0.2,-0.4
#plot "u5.txt" u ($5/5.0):1 lw 5, "" u ($6/5.0):1 lw 5

