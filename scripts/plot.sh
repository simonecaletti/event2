#!/bin/bash
#
# Wrapper script for plotting histograms with gnuplot
#
# Usage:
#   ./plot.sh <input_file> [options]
#
# Examples:
#   ./plot.sh ../analyses/zg_spectrum/zg_spectrum.dat
#   ./plot.sh data.dat --output my_plot.pdf
#   ./plot.sh data.dat --no-errors
#   ./plot.sh data.dat --title "My Distribution" --xlabel "z_g" --ylabel "d#sigma/dz_g"
#   ./plot.sh data.dat --boxes --color '#FF5733'
#   ./plot.sh data.dat --xrange 0:1 --yrange 0:2
#

# Default values
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
GNUPLOT_SCRIPT="$SCRIPT_DIR/plot_histogram.gp"
INPUT_FILE=""
OUTPUT_FILE=""
SHOW_ERRORS=1
TITLE=""
XLABEL=""
YLABEL=""
USE_BOXES=0
LINE_COLOR=""
LINE_WIDTH=""
XMIN=""
XMAX=""
YMIN=""
YMAX=""

# Help function
show_help() {
    cat << EOF
Histogram Plotting Script
=========================

Usage: $0 <input_file> [options]

Options:
    -o, --output FILE       Output file (default: histogram.pdf)
    -t, --title TEXT        Plot title
    -x, --xlabel TEXT       X-axis label
    -y, --ylabel TEXT       Y-axis label
    --no-errors             Hide error bars
    --boxes                 Use box plot style instead of lines
    --color COLOR           Line/box color (e.g., '#0072BD')
    --linewidth WIDTH       Line width (default: 2)
    --xrange MIN:MAX        X-axis range (e.g., 0:1)
    --yrange MIN:MAX        Y-axis range (e.g., 0:2)
    -h, --help              Show this help message
EOF
}

# Parse command line arguments
if [ $# -eq 0 ]; then
    show_help
    exit 1
fi

INPUT_FILE="$1"
shift

while [[ $# -gt 0 ]]; do
    case $1 in
        -h|--help)
            show_help
            exit 0
            ;;
        -o|--output)
            OUTPUT_FILE="$2"
            shift 2
            ;;
        -t|--title)
            TITLE="$2"
            shift 2
            ;;
        -x|--xlabel)
            XLABEL="$2"
            shift 2
            ;;
        -y|--ylabel)
            YLABEL="$2"
            shift 2
            ;;
        --no-errors)
            SHOW_ERRORS=0
            shift
            ;;
        --boxes)
            USE_BOXES=1
            shift
            ;;
        --color)
            LINE_COLOR="$2"
            shift 2
            ;;
        --linewidth)
            LINE_WIDTH="$2"
            shift 2
            ;;
        --xrange)
            IFS=':' read -r XMIN XMAX <<< "$2"
            shift 2
            ;;
        --yrange)
            IFS=':' read -r YMIN YMAX <<< "$2"
            shift 2
            ;;
        *)
            echo "Unknown option: $1"
            echo "Use --help for usage information"
            exit 1
            ;;
    esac
done

# Check if input file exists
if [ ! -f "$INPUT_FILE" ]; then
    echo "Error: Input file '$INPUT_FILE' not found"
    exit 1
fi

# Check if gnuplot is available
if ! command -v gnuplot &> /dev/null; then
    echo "Error: gnuplot is not installed or not in PATH"
    echo "Please install gnuplot: sudo apt-get install gnuplot (Ubuntu/Debian)"
    exit 1
fi

# Check if gnuplot script exists
if [ ! -f "$GNUPLOT_SCRIPT" ]; then
    echo "Error: Gnuplot script '$GNUPLOT_SCRIPT' not found"
    exit 1
fi

# Set default output file if not specified
if [ -z "$OUTPUT_FILE" ]; then
    OUTPUT_FILE="histogram.pdf"
fi

# Build gnuplot command
GNUPLOT_CMD="gnuplot -e \"input_file='$INPUT_FILE'; output_file='$OUTPUT_FILE'; show_errors=$SHOW_ERRORS; use_boxes=$USE_BOXES"

if [ -n "$TITLE" ]; then
    GNUPLOT_CMD="$GNUPLOT_CMD; title_text='$TITLE'"
fi

if [ -n "$XLABEL" ]; then
    GNUPLOT_CMD="$GNUPLOT_CMD; xlabel_text='$XLABEL'"
fi

if [ -n "$YLABEL" ]; then
    GNUPLOT_CMD="$GNUPLOT_CMD; ylabel_text='$YLABEL'"
fi

if [ -n "$LINE_COLOR" ]; then
    GNUPLOT_CMD="$GNUPLOT_CMD; line_color='$LINE_COLOR'"
fi

if [ -n "$LINE_WIDTH" ]; then
    GNUPLOT_CMD="$GNUPLOT_CMD; line_width=$LINE_WIDTH"
fi

if [ -n "$XMIN" ] && [ -n "$XMAX" ]; then
    GNUPLOT_CMD="$GNUPLOT_CMD; xmin=$XMIN; xmax=$XMAX"
fi

if [ -n "$YMIN" ] && [ -n "$YMAX" ]; then
    GNUPLOT_CMD="$GNUPLOT_CMD; ymin=$YMIN; ymax=$YMAX"
fi

GNUPLOT_CMD="$GNUPLOT_CMD\" '$GNUPLOT_SCRIPT'"

# Execute gnuplot
echo "Plotting '$INPUT_FILE'..."
eval $GNUPLOT_CMD

if [ $? -eq 0 ]; then
    echo "Success! Plot saved to: $OUTPUT_FILE"
else
    echo "Error: Plotting failed"
    exit 1
fi
