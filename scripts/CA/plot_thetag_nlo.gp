#!/usr/bin/gnuplot

# Gnuplot script for theta_g spectrum

# Set terminal and output
set terminal pdfcairo enhanced color font 'Arial,12' size 6,4.5
set output 'thetag_NLO.pdf'

# Set normalization
sigma_born = 0.043896

# res expanded
alphas = 0.118
cf = 4.0/3.0
pi = 3.14159265358979
logzc = -2.30259
Bq = -0.75
beta = 1.0
alphas2 = alphas**2
cf2 = cf**2
beta2 = beta**2
pi2 = pi**2
B1 = 2*Bq*cf
beta05 = 0.610094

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
set yrange [-1.0:1.0]
#set ytics (0.1, 0.2, 0.3, 0.35, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0)
set ytics (-1, -0.9, -0.8, -0.7, -0.6, -0.5, -0.4, -0.35, -0.3, -0.2, -0.1, 0.0, 0.1, 0.2, 0.3, 0.35, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0)
set xrange [0.01:1.0]
set xtics (0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0)

# Grid
set grid

# Key/legend
set key top right

# Plot the data using bin centers (column 2) and bin values (column 4)
# with error bars (column 5)
plot 'thetag_beta1/merge/thetag_LO.dat' using 2:($2*$4/sigma_born):5 with yerrorbars ls 1 title 'LO with beta=1', \
     '' using 2:($2*$4/sigma_born) with lines ls 1 notitle, \
     '< paste thetag_beta1/merge/thetag_LO.dat thetag_beta1/merge/thetag_NLO.dat' using 2:($2*($4+$9)/sigma_born):($5+$10) with yerrorbars ls 2 title 'NLO with beta=1', \
     '' using 2:($2*($4+$9)/sigma_born) with lines ls 2 notitle, \
     'thetag_beta0/merge/thetag_LO.dat' using 2:($2*$4/sigma_born):5 with yerrorbars ls 3 title 'LO with beta=0', \
     '' using 2:($2*$4/sigma_born) with lines ls 3 notitle, \
     '< paste thetag_beta0/merge/thetag_LO.dat thetag_beta0/merge/thetag_NLO.dat' using 2:($2*($4+$9)/sigma_born):($5+$10) with yerrorbars ls 4 title 'NLO with beta=0', \
     '' using 2:($2*($4+$9)/sigma_born) with lines ls 4 notitle, \
     2*m*log(x)+2*q title 'expanded beta=1' with lines ls 5 lw 2, \
     2*q title 'expanded beta=0' with lines ls 6 lw 2, \
     (8*alphas2*cf2*beta2*log(x)**3)/pi2 - (4*alphas*cf*beta*log(x))/pi title 'expanded NLO beta=1' with lines ls 7 lw 2, \
     (2*alphas*(B1-2*cf*logzc))/pi + (2*alphas2*(2*B1*(B1-pi*beta05)-4*cf*logzc)*(2*B1-pi*beta05-2*cf*logzc)*log(x))/pi2 title 'expanded NLO beta=0' with lines ls 8 lw 2 

# Display on screen (comment out if running in batch mode)
# set terminal qt
# replot
