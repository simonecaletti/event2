#!/usr/bin/gnuplot

# Gnuplot script for theta_g spectrum

# Set terminal and output
set terminal pdfcairo enhanced color font 'Arial,12' size 6,4.5
set output 'beta_comparison.pdf'

# Set normalization
sigma_born = 0.043896

# res expanded
alphas = 0.118
cf = 4.0/3.0
pi = 3.14159265358979
logzc = -2.30259
Bq = -0.75
beta = 1.0

m = - 2.0*alphas*beta*cf/pi
q = 2.0*alphas*cf*(Bq-logzc)/pi

# Set plot style
set style line 1 lc rgb '#0060ad' lt 1 lw 2 pt 7 ps 0.8

# Labels and title
set xlabel 'θ_g'
set ylabel 'θ_g/σ_0 dσ/dθ_g'
set title 'θ_g spectrum - SoftDrop groomed leading jet'

# Log scale
set logscale x
set yrange [0.3:0.4]
set ytics (0.3, 0.31, 0.32, 0.33, 0.34, 0.35, 0.36, 0.37, 0.38, 0.39, 0.4)
set xrange [0.01:1.0]
set xtics (0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0)

# Grid
set grid

# Key/legend
set key top right

# Plot the data using bin centers (column 2) and bin values (column 4)
# with error bars (column 5)
plot 'JADE/thetag_beta0/merge/thetag_LO.dat' using 2:($2*$4/sigma_born):5 with yerrorbars ls 1 title 'LO with beta=0', \
     '' using 2:($2*$4/sigma_born) with lines ls 1 notitle, \
     'CA/thetag_beta0/merge/thetag_LO.dat' using 2:($2*$4/sigma_born):5 with yerrorbars ls 2 title 'LO with beta=0', \
     '' using 2:($2*$4/sigma_born) with lines ls 2 notitle, \
     2*q title 'expanded beta=0' with lines ls 3 lw 2

# Display on screen (comment out if running in batch mode)
# set terminal qt
# replot
