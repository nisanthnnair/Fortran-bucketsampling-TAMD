# gnuplot plot_example.gp -> example_F1d.png : program output vs. the exact profiles
set terminal pngcairo size 1500,600 font 'Helvetica,14'
set output 'example_F1d.png'
set border 3 lc rgb '#8a8a8a'; set tics nomirror; set grid ytics lc rgb '#e6e6e6'
set key top center reverse Left samplen 2.5 box lc rgb '#dddddd' opaque
set xrange [0:1]; set xlabel 's_1'; set ylabel 'F (kJ/mol)'
do for [x in "0.35 0.7"] { set arrow from x, graph 0 to x, graph 1 nohead dt 3 lc rgb '#b0b0b0' back }
set multiplot layout 1,2
set title 'F(s_1) = -kT_{ext} ln P_h(s_1), stitched  (free\_energy\_1D.dat; same for both grids)'
plot 'run_fine/free_energy_1D.dat' u 1:($2-$3):($2+$3) w filledcurves lc rgb '#cce3fd' t '±σ (exact stitching)', \
     'truth_1D.dat' u 1:3 w l lw 3 lc rgb '#222222' t 'exact profile (truth)', \
     'run_fine/free_energy_1D.dat' u 1:2 w lp lw 2 pt 7 ps 0.7 lc rgb '#257de0' t 'GAUSS, exact stitching (column 2)', \
     'run_fine/free_energy_1D.dat' u 1:5 w lp lw 2 pt 5 ps 0.7 lc rgb '#f47230' t 'GAUSS, trapezoid stitching (column 5)', \
     'run_fine/free_energy_1D.dat' u 1:7 w lp lw 2 pt 9 ps 0.7 lc rgb '#2a9d55' t 'GAUSS, hybrid stitching (column 7)'
set title 'T_{phys} projection from the 4D histogram  (free\_energy\_1D\_phys.dat)'
plot 'run_coarse/free_energy_1D_phys.dat' u 1:($2-$3):($2+$3) w filledcurves lc rgb '#cce3fd' t '±σ (coarse)', \
     'truth_1D.dat' u 1:2 w l lw 3 lc rgb '#222222' t 'exact', \
     'run_coarse/free_energy_1D_phys.dat' u 1:2 w lp lw 2 pt 7 ps 0.7 lc rgb '#257de0' t 'other CVs: bins 0.1', \
     'run_fine/free_energy_1D_phys.dat' u 1:2 w lp lw 2 pt 5 ps 0.7 lc rgb '#f47230' t 'other CVs: bins 0.05'
unset multiplot
