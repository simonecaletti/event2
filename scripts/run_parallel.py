#!/usr/bin/env python3
"""
Parallel EVENT2 Analysis Orchestration Script

This script runs multiple instances of an EVENT2 analysis in parallel using
Python's multiprocessing, with different random seeds for each run.

Usage:
    python run_parallel.py <executable> [options]

Example:
    python run_parallel.py ../analyses/thetag_spectrum/thetag_spectrum \\
        --total-events 1000000 \\
        --njobs 10 \\
        --output parallel_run_001 \\
        --args "-beta 1.0 -zcut 0.1"
"""

import argparse
import subprocess
import multiprocessing as mp
import os
import sys
import time
from pathlib import Path
from typing import List, Tuple
import json


def generate_seeds(njobs: int, base_seed: int = None) -> List[Tuple[int, int]]:
    """
    Generate pairs of random seeds for EVENT2.

    Args:
        njobs: Number of jobs (seed pairs to generate)
        base_seed: Base seed for reproducibility (uses time if None)

    Returns:
        List of (seed1, seed2) tuples
    """
    if base_seed is None:
        base_seed = int(time.time())

    seeds = []
    for i in range(njobs):
        # Generate two different seeds per job
        # Use simple arithmetic to ensure seeds are different but deterministic
        seed1 = base_seed + i * 1000
        seed2 = base_seed + i * 1000 + 500
        seeds.append((seed1, seed2))

    return seeds


def run_single_job(args_tuple):
    """
    Run a single EVENT2 analysis job.

    Args:
        args_tuple: Tuple containing (job_id, executable, nevents, seed1, seed2,
                                      output_dir, extra_args)

    Returns:
        Tuple of (job_id, return_code, stdout, stderr)
    """
    job_id, executable, nevents, seed1, seed2, output_dir, extra_args = args_tuple

    # Create job-specific output directory
    job_output_dir = os.path.join(output_dir, f"job_{job_id:04d}")
    os.makedirs(job_output_dir, exist_ok=True)

    # Build command
    cmd = [
        executable,
        "-nev",
        str(nevents),
        "-seed1",
        str(seed1),
        "-seed2",
        str(seed2),
        "-out",
        job_output_dir,
    ]

    # Add extra arguments if provided
    if extra_args:
        cmd.extend(extra_args.split())

    # Log file for this job
    log_file = os.path.join(job_output_dir, "run.log")

    try:
        start_time = time.time()

        # Run the command
        with open(log_file, "w") as log:
            result = subprocess.run(
                cmd, stdout=log, stderr=subprocess.STDOUT, text=True
            )

        elapsed_time = time.time() - start_time

        # Save job metadata
        metadata = {
            "job_id": job_id,
            "command": " ".join(cmd),
            "nevents": nevents,
            "seed1": seed1,
            "seed2": seed2,
            "return_code": result.returncode,
            "elapsed_time_seconds": elapsed_time,
            "success": result.returncode == 0,
        }

        metadata_file = os.path.join(job_output_dir, "metadata.json")
        with open(metadata_file, "w") as f:
            json.dump(metadata, f, indent=2)

        status = "SUCCESS" if result.returncode == 0 else "FAILED"
        print(
            f"Job {job_id:04d}: {status} (seeds: {seed1}, {seed2}, time: {elapsed_time:.1f}s)"
        )

        return (job_id, result.returncode, elapsed_time)

    except Exception as e:
        print(f"Job {job_id:04d}: ERROR - {str(e)}")
        return (job_id, -1, 0)


def check_executable_supports_seeds(executable: str) -> bool:
    """
    Check if the executable accepts -seed1 and -seed2 arguments.

    Args:
        executable: Path to the executable

    Returns:
        True if seeds are supported, False otherwise
    """
    try:
        result = subprocess.run(
            [executable, "-h"], capture_output=True, text=True, timeout=5
        )

        output = result.stdout + result.stderr
        return "-seed1" in output and "-seed2" in output

    except Exception:
        # If we can't check, assume it doesn't support seeds
        return False


def main():
    parser = argparse.ArgumentParser(
        description="Run EVENT2 analysis in parallel with different random seeds",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Run thetag_spectrum with 1M events split into 10 jobs
  python run_parallel.py ../analyses/thetag_spectrum/thetag_spectrum \\
      --total-events 1000000 --njobs 10 --output results/thetag_run1

  # Run with custom analysis parameters
  python run_parallel.py ../analyses/zg_spectrum/zg_spectrum \\
      --total-events 5000000 --njobs 20 --output results/zg_beta0 \\
      --args "-beta 0.0 -zcut 0.1 -R 0.4"

  # Use specific base seed for reproducibility
  python run_parallel.py ../analyses/example/example \\
      --total-events 500000 --njobs 5 --output results/example \\
      --base-seed 12345

Output Structure:
  <output_dir>/
    ├── job_0000/
    │   ├── run.log
    │   ├── metadata.json
    │   └── [analysis output files]
    ├── job_0001/
    │   └── ...
    ├── ...
    └── parallel_run_info.json
        """,
    )

    parser.add_argument("executable", help="Path to the EVENT2 analysis executable")

    parser.add_argument(
        "-n",
        "--total-events",
        type=int,
        required=True,
        help="Total number of events to generate (split across all jobs)",
    )

    parser.add_argument(
        "-j",
        "--njobs",
        type=int,
        default=None,
        help="Number of parallel jobs (default: number of CPU cores)",
    )

    parser.add_argument(
        "-o",
        "--output",
        type=str,
        default="parallel_output",
        help="Output directory for all jobs (default: parallel_output)",
    )

    parser.add_argument(
        "-a",
        "--args",
        type=str,
        default="",
        help="Additional arguments to pass to the analysis (quoted string)",
    )

    parser.add_argument(
        "-s",
        "--base-seed",
        type=int,
        default=None,
        help="Base random seed for reproducibility (default: use current time)",
    )

    parser.add_argument(
        "--ncores",
        type=int,
        default=None,
        help="Number of CPU cores to use (default: all available)",
    )

    parser.add_argument(
        "--no-seed-support",
        action="store_true",
        help="Skip seed support check (use if executable doesn't implement -seed1/-seed2)",
    )

    args = parser.parse_args()

    # Validate executable exists
    if not os.path.isfile(args.executable):
        print(f"ERROR: Executable not found: {args.executable}", file=sys.stderr)
        sys.exit(1)

    if not os.access(args.executable, os.X_OK):
        print(f"ERROR: File is not executable: {args.executable}", file=sys.stderr)
        sys.exit(1)

    # Check if executable supports seeds (unless user overrides)
    if not args.no_seed_support:
        if not check_executable_supports_seeds(args.executable):
            print(
                f"WARNING: Executable does not appear to support -seed1/-seed2 arguments.",
                file=sys.stderr,
            )
            print(
                f"         The analysis must be modified to use event2extended_() or event2full_().",
                file=sys.stderr,
            )
            print(
                f"         See analyses/ptmmdt/ptmmdt.cc for an example.",
                file=sys.stderr,
            )
            print(
                f"         Use --no-seed-support to skip this check.", file=sys.stderr
            )
            sys.exit(1)

    # Determine number of jobs
    njobs = args.njobs
    if njobs is None:
        njobs = mp.cpu_count()
        print(f"Number of jobs not specified, using {njobs} (number of CPU cores)")

    # Determine number of cores to use
    ncores = args.ncores
    if ncores is None:
        ncores = mp.cpu_count()

    # Calculate events per job
    events_per_job = args.total_events // njobs
    events_remainder = args.total_events % njobs

    print("\n" + "=" * 70)
    print("EVENT2 Parallel Run Configuration")
    print("=" * 70)
    print(f"Executable:       {args.executable}")
    print(f"Total events:     {args.total_events:,}")
    print(f"Number of jobs:   {njobs}")
    print(
        f"Events per job:   {events_per_job:,}"
        + (f" ({events_remainder} extra in last job)" if events_remainder > 0 else "")
    )
    print(f"CPU cores:        {ncores}")
    print(f"Output directory: {args.output}")
    print(
        f"Base seed:        {args.base_seed if args.base_seed else 'auto (time-based)'}"
    )
    if args.args:
        print(f"Extra arguments:  {args.args}")
    print("=" * 70 + "\n")

    # Create output directory
    os.makedirs(args.output, exist_ok=True)

    # Generate seeds
    seeds = generate_seeds(njobs, args.base_seed)

    # Save run information
    run_info = {
        "executable": os.path.abspath(args.executable),
        "total_events": args.total_events,
        "njobs": njobs,
        "events_per_job": events_per_job,
        "ncores_used": ncores,
        "base_seed": seeds[0][0] if not args.base_seed else args.base_seed,
        "extra_args": args.args,
        "seeds": [
            {"job_id": i, "seed1": s1, "seed2": s2} for i, (s1, s2) in enumerate(seeds)
        ],
        "start_time": time.strftime("%Y-%m-%d %H:%M:%S"),
    }

    run_info_file = os.path.join(args.output, "parallel_run_info.json")
    with open(run_info_file, "w") as f:
        json.dump(run_info, f, indent=2)

    print(f"Run information saved to: {run_info_file}\n")

    # Prepare job arguments
    job_args = []
    for i, (seed1, seed2) in enumerate(seeds):
        # Give the last job any remaining events
        nevents = events_per_job + (events_remainder if i == njobs - 1 else 0)
        job_args.append(
            (i, args.executable, nevents, seed1, seed2, args.output, args.args)
        )

    # Run jobs in parallel
    print(f"Starting {njobs} parallel jobs...\n")
    start_time = time.time()

    with mp.Pool(processes=ncores) as pool:
        results = pool.map(run_single_job, job_args)

    total_time = time.time() - start_time

    # Analyze results
    successful = sum(1 for _, rc, _ in results if rc == 0)
    failed = njobs - successful

    print("\n" + "=" * 70)
    print("Parallel Run Complete")
    print("=" * 70)
    print(f"Total time:       {total_time:.1f} seconds ({total_time / 60:.1f} minutes)")
    print(f"Successful jobs:  {successful}/{njobs}")
    print(f"Failed jobs:      {failed}/{njobs}")

    if successful > 0:
        avg_time = sum(t for _, rc, t in results if rc == 0) / successful
        print(f"Avg time per job: {avg_time:.1f} seconds")
        print(f"Speedup factor:   ~{avg_time * njobs / total_time:.1f}x")

    print(f"\nOutput directory: {args.output}")
    print(f"Run info:         {run_info_file}")

    # Update run info with completion data
    run_info["end_time"] = time.strftime("%Y-%m-%d %H:%M:%S")
    run_info["total_time_seconds"] = total_time
    run_info["successful_jobs"] = successful
    run_info["failed_jobs"] = failed
    run_info["job_results"] = [
        {"job_id": jid, "return_code": rc, "elapsed_time": t} for jid, rc, t in results
    ]

    with open(run_info_file, "w") as f:
        json.dump(run_info, f, indent=2)

    print("\nNext step: Use merge_results.py to combine the outputs")
    print("=" * 70 + "\n")

    # Exit with error code if any jobs failed
    if failed > 0:
        sys.exit(1)


if __name__ == "__main__":
    main()
