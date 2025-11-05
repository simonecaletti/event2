#!/usr/bin/env python3
"""
Minimal script to merge parallel EVENT2 analysis results.
Combines histogram data files with proper Monte Carlo error propagation.
"""

import sys
import os
import glob
import re
from pathlib import Path
import argparse


def parse_histogram_file(filepath):
    """
    Parse a .dat histogram file and extract bin data.
    Returns: (header_lines, bin_data)
    where bin_data is a list of (bin_low, bin_center, bin_up, value, error)
    """
    header_lines = []
    bin_data = []

    with open(filepath, "r") as f:
        for line in f:
            line = line.rstrip("\n")

            # Skip empty lines
            if not line.strip():
                continue

            # Store header/comment lines
            if line.startswith("#"):
                header_lines.append(line)
                continue

            # Parse data line (bin_low_edge, bin_center, bin_up_edge, bin_value, error)
            parts = line.split()
            if len(parts) >= 5:
                try:
                    bin_low = float(parts[0])
                    bin_center = float(parts[1])
                    bin_up = float(parts[2])
                    value = float(parts[3])
                    error = float(parts[4])
                    bin_data.append((bin_low, bin_center, bin_up, value, error))
                except ValueError:
                    # Skip lines that can't be parsed as floats
                    continue

    return header_lines, bin_data


def merge_histograms(file_list):
    """
    Merge multiple histogram files.
    Combines bin values by averaging and propagates errors in quadrature
    weighted by bin width.

    Returns: (header_lines, merged_bin_data)
    """
    if not file_list:
        return [], []

    # Parse all files
    all_data = []
    for filepath in file_list:
        header, bins = parse_histogram_file(filepath)
        if bins:
            all_data.append((filepath, header, bins))

    if not all_data:
        print("Error: No valid data found in input files")
        return [], []

    # Use first file's header as template
    merged_header = all_data[0][1]

    # Create dictionary to accumulate bin data
    # Key: (bin_low, bin_center, bin_up), Value: list of (value, error, width) tuples
    bin_dict = {}

    for filepath, header, bins in all_data:
        for bin_low, bin_center, bin_up, value, error in bins:
            key = (bin_low, bin_center, bin_up)
            width = bin_up - bin_low

            if key not in bin_dict:
                bin_dict[key] = []

            bin_dict[key].append((value, error, width))

    # Merge bins: average values and combine errors in quadrature weighted by bin width
    merged_bins = []
    for (bin_low, bin_center, bin_up), entries in sorted(bin_dict.items()):
        n_entries = len(entries)

        # Calculate weighted average of values
        total_value = sum(value for value, error, width in entries)
        avg_value = total_value / n_entries

        # Propagate errors in quadrature weighted by bin width
        # error_merged = sqrt(sum((width * error_i)^2)) / n_entries
        width = bin_up - bin_low
        error_squared_sum = sum((width * error) ** 2 for value, error, w in entries)
        merged_error = (error_squared_sum**0.5) / n_entries

        merged_bins.append((bin_low, bin_center, bin_up, avg_value, merged_error))

    return merged_header, merged_bins


def write_merged_histogram(output_path, header_lines, bin_data):
    """
    Write merged histogram to output file.
    """
    with open(output_path, "w") as f:
        # Write header
        for line in header_lines:
            f.write(line + "\n")

        # Write merged data
        f.write("#\n")
        f.write("# MERGED from multiple parallel runs\n")
        f.write("#\n")
        f.write(
            f"# {'bin_low_edge':>13} {'bin_center':>14} {'bin_up_edge':>14} {'bin_value':>14} {'error':>14}\n"
        )

        for bin_low, bin_center, bin_up, value, error in bin_data:
            f.write(
                f"  {bin_low:13.6e} {bin_center:14.6e} {bin_up:14.6e} {value:14.6e} {error:14.6e}\n"
            )


def merge_directories(input_dirs, output_dir):
    """
    Merge all .dat files from multiple input directories.
    """
    # Create output directory
    os.makedirs(output_dir, exist_ok=True)

    # Find all unique .dat filenames across all directories
    dat_files = set()
    for input_dir in input_dirs:
        if not os.path.isdir(input_dir):
            print(f"Warning: Skipping non-directory: {input_dir}")
            continue

        for filepath in glob.glob(os.path.join(input_dir, "*.dat")):
            filename = os.path.basename(filepath)
            dat_files.add(filename)

    if not dat_files:
        print("Error: No .dat files found in input directories")
        return

    print(f"Found {len(dat_files)} unique .dat file(s) to merge")
    print()

    # Merge each .dat file
    for filename in sorted(dat_files):
        print(f"Merging {filename}...")

        # Collect all instances of this file from input directories
        file_list = []
        for input_dir in input_dirs:
            filepath = os.path.join(input_dir, filename)
            if os.path.isfile(filepath):
                file_list.append(filepath)

        if not file_list:
            print(f"  Warning: No files found for {filename}")
            continue

        print(f"  Found {len(file_list)} file(s) to merge")

        # Merge histograms
        header, bins = merge_histograms(file_list)

        if not bins:
            print(f"  Warning: No data to merge for {filename}")
            continue

        # Write output
        output_path = os.path.join(output_dir, filename)
        write_merged_histogram(output_path, header, bins)
        print(f"  Written to {output_path}")
        print()


def main():
    parser = argparse.ArgumentParser(
        description="Merge parallel EVENT2 analysis results",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Merge all output_* directories into merged_results
  %(prog)s output_* merged_results

  # Merge specific directories
  %(prog)s output_001 output_002 output_003 merged_results
        """,
    )

    parser.add_argument(
        "paths", nargs="+", help="Input directories followed by output directory"
    )

    args = parser.parse_args()

    # Last argument is output directory, rest are input directories
    if len(args.paths) < 2:
        print("Error: Need at least one input directory and one output directory")
        sys.exit(1)

    input_dirs = args.paths[:-1]
    output_dir = args.paths[-1]

    print("=" * 60)
    print("EVENT2 Parallel Results Merger")
    print("=" * 60)
    print(f"Input directories: {len(input_dirs)}")
    for d in input_dirs:
        print(f"  - {d}")
    print(f"Output directory: {output_dir}")
    print("=" * 60)
    print()

    merge_directories(input_dirs, output_dir)

    print("=" * 60)
    print("Merge complete!")
    print("=" * 60)


if __name__ == "__main__":
    main()
