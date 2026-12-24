# plot_pade_diff.gp -- total current: (estimate - Broyden), signed difference, from pade.dat
# usage:  gnuplot plot_pade_diff.gp
#         gnuplot -e "f='path/to/pade.dat'" plot_pade_diff.gp
# Broyden = column 14 (J_total_direct); estimates = columns 15-21 (see plot_pade_total.gp)
if (!exists("f")) f = 'pade.dat'
set encoding utf8

set terminal qt 1 title 'Difference from Broyden' size 1000,650 persist
set title 'Total current: (estimate - Broyden) vs V'
set xlabel 'V'
set ylabel 'J_{estimate} - J_{Broyden}'
set grid
set key left top
set xzeroaxis lt -1

plot f u 1:($15-$14) w lp pt 5 t 'Taylor - Broyden', \
     f u 1:($16-$14) w lp pt 9 t 'Padé [1/1] - Broyden', \
     f u 1:($17-$14) w lp pt 11 t 'Padé [2/2] - Broyden', \
     f u 1:($18-$14) w lp pt 13 t 'Padé [3/3] - Broyden', \
     f u 1:($19-$14) w lp dt 2 pt 8 t 'sum of spin Padé [1/1] - Broyden', \
     f u 1:($20-$14) w lp dt 2 pt 10 t 'sum of spin Padé [2/2] - Broyden', \
     f u 1:($21-$14) w lp dt 2 pt 12 t 'sum of spin Padé [3/3] - Broyden'
