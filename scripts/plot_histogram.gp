#!/usr/bin/env gnuplot
#
# Generic gnuplot script for plotting histogram data
#
# Format: This script expects data files with columns:
#   1: bin_low_edge
#   2: bin_center
#   3: bin_up_edge
#   4: bin_value
#   5: error (optional)
#
# Usage:
#   gnuplot plot_histogram.gp
#   gnuplot -e "input_file='data.dat'" plot_histogram.gp
#   gnuplot -e "input_file='data.dat'; output_file='plot.pdf'" plot_histogram.gp
#   gnuplot -e "input_file='data.dat'; show_errors=0" plot_histogram.gp
#
# Customizable parameters (set with -e flag):
#   input_file   : Input data file (default: 'zg_spectrum.dat')
#   output_file  : Output file (default: 'histogram.pdf')
#   show_errors  : Show error bars (1=yes, 0=no, default: 1)
#   title_text   : Plot title (default: auto-detect from file)
#   xlabel_text  : X-axis label (default: auto-detect or 'Variable')
#   ylabel_text  : Y-axis label (default: auto-detect or 'Value')
#   xmin         : X-axis minimum (default: auto)
#   xmax         : X-axis maximum (default: auto)
#   ymin         : Y-axis minimum (default: auto)
#   ymax         : Y-axis maximum (default: auto)
#   use_boxes    : Use boxes instead of points (1=yes, 0=no, default: 0)
#   line_color   : Line color (default: '#0072BD')
#   line_width   : Line width (default: 2)
#

# Set default values if not provided
if (!exists("input_file")) input_file = 'zg_spectrum.dat'
if (!exists("output_file")) output_file = 'histogram.pdf'
if (!exists("show_errors")) show_errors = 1
if (!exists("title_text")) title_text = ''
if (!exists("xlabel_text")) xlabel_text = ''
if (!exists("ylabel_text")) ylabel_text = ''
if (!exists("use_boxes")) use_boxes = 0
if (!exists("line_color")) line_color = '#0072BD'
if (!exists("line_width")) line_width = 2

# Terminal settings
set terminal pdfcairo enhanced color font "Helvetica,12" size 6,4.5
set output output_file

# Grid and style
set grid xtics ytics mxtics mytics lt -1 lc rgb "#CCCCCC" lw 0.5, lt -1 lc rgb "#E0E0E0" lw 0.5
set style line 1 lc rgb line_color lw line_width pt 7 ps 0.8
set style line 2 lc rgb '#D95319' lw line_width pt 7 ps 0.8
set style line 3 lc rgb '#EDB120' lw line_width pt 7 ps 0.8

# Borders
set border lw 1.5

# Key (legend)
set key top right box lw 1

# Auto-detect labels from file comments if not provided
if (strlen(title_text) == 0) {
    # Try to extract title from comments
    title_text = 'Histogram'
}

if (strlen(xlabel_text) == 0) {
    xlabel_text = 'x'
}

if (strlen(ylabel_text) == 0) {
    ylabel_text = 'Value'
}

set xlabel xlabel_text font "Helvetica,14"
set ylabel ylabel_text font "Helvetica,14"
set title title_text font "Helvetica,16"

# Tics settings
set xtics font "Helvetica,11"
set ytics font "Helvetica,11"
set mxtics 5
set mytics 5

# Range settings (if specified)
if (exists("xmin") && exists("xmax")) set xrange [xmin:xmax]
if (exists("ymin") && exists("ymax")) set yrange [ymin:ymax]

# Plotting
if (use_boxes == 1) {
    # Box plot style
    set style fill solid 0.3 border
    set boxwidth 0.8 relative

    if (show_errors == 1) {
        plot input_file using 2:4:5 with boxerrorbars ls 1 title 'Data with MC errors', \
             '' using 2:4 with boxes ls 1 notitle
    } else {
        plot input_file using 2:4 with boxes ls 1 fill solid 0.5 title 'Data'
    }
} else {
    # Line/point plot style
    if (show_errors == 1) {
        plot input_file using 2:4:5 with yerrorbars ls 1 pt 7 ps 0.6 title 'Data with MC errors', \
             '' using 2:4 with lines ls 1 notitle
    } else {
        plot input_file using 2:4 with linespoints ls 1 title 'Data'
    }
}

# Print info
print sprintf("Plot created: %s", output_file)
print sprintf("Input file: %s", input_file)
print sprintf("Error bars: %s", show_errors ? "shown" : "hidden")
