# plot_pade_total.gp -- total current: Broyden vs Taylor vs Pade, from pade.dat
# usage:  gnuplot plot_pade_total.gp
#         gnuplot -e "f='path/to/pade.dat'" plot_pade_total.gp
# columns of pade.dat (pade_ntaylor = 6):
#   1 V | 14 J_total_direct (Broyden) | 15 total Taylor | 16-18 total Pade [1/1],[2/2],[3/3]
#   19-21 = sum of the spin Pades [1/1],[2/2],[3/3]
if (!exists("f")) f = 'pade.dat'
set encoding utf8

set terminal qt 0 title 'Total current' size 1000,650 persist
set title 'Total current J_{total}(V): Broyden vs Taylor vs Padé (full U)'
set xlabel 'V'
set ylabel 'J_{total}'
set grid
set key left top
set xzeroaxis lt -1

plot f u 1:14 w lp lw 2 pt 7 t 'Broyden', \
     f u 1:15 w lp pt 5 t 'Taylor', \
     f u 1:16 w lp pt 9 t 'Padé [1/1]', \
     f u 1:17 w lp pt 11 t 'Padé [2/2]', \
     f u 1:18 w lp pt 13 t 'Padé [3/3]', \
     f u 1:19 w lp dt 2 pt 8 t 'sum of spin Padé [1/1]', \
     f u 1:20 w lp dt 2 pt 10 t 'sum of spin Padé [2/2]', \
     f u 1:21 w lp dt 2 pt 12 t 'sum of spin Padé [3/3]'
