#!/usr/bin/env python
"""
Relative Density Analyzer for CryoEM/ET 3D Volumes.

This program measures total average density in 3D image files (HDF/MRC formats)
using various statistical criteria. It supports optional preprocessing filters
including lowpass, FSC-based filtering, and phase randomization.

The primary use case is computing density ratios between two volumes as a proxy
for occupancy measurements (e.g., comparing antibody binding to glycoprotein trimers).

Author: Jesus G. Galaz-Montoya
Date: October 2021
Last Update: February 2025
License: GPL v3
"""

import os
import sys
import time
from pathlib import Path
from typing import List, Optional, Tuple

from EMAN2 import EMData, E2init, E2end, EMArgumentParser, EMANVERSION
from EMAN2_utils import makepath


def parse_arguments():
    """
    Parse and validate command-line arguments.

    Returns:
        Namespace: Parsed command-line arguments with validated options.
    """
    usage = (
        "relative_density.py <options>\n\n"
        "This program measures the total average density in 3D image files "
        "(HDF/MRC formats) using various statistical criteria after optional "
        "preprocessing filters."
    )

    parser = EMArgumentParser(usage=usage, version=EMANVERSION)

    parser.add_argument(
        "--fscfile",
        type=str,
        default=None,
        help="FSC .txt file to apply Wiener filtering before analysis. "
             "Mutually exclusive with --lowpassres."
    )

    parser.add_argument(
        "--input",
        type=str,
        default=None,
        required=True,
        help="Name of file or common string in all files to process. "
             "Example: --input .mrc processes all .mrc files in directory."
    )

    parser.add_argument(
        "--lowpassres",
        type=float,
        default=None,
        help="Resolution in angstroms to lowpass filter the maps before analysis. "
             "Use with --randomphase for phase randomization."
    )

    parser.add_argument(
        "--onlymean",
        action="store_true",
        help="Store only mean values (exclude sigma)."
    )

    parser.add_argument(
        "--onlysigma",
        action="store_true",
        help="Store only sigma values (exclude mean)."
    )

    parser.add_argument(
        "--output",
        type=str,
        default="results.txt",
        help="Name of output file to save results (default: results.txt)."
    )

    parser.add_argument(
        "--path",
        type=str,
        default='relativedensity',
        help="Directory to store results (default: relativedensity)."
    )

    parser.add_argument(
        "--ppid",
        type=int,
        default=-1,
        help="Parent process ID for cross-platform compatibility (default: -1)."
    )

    parser.add_argument(
        "--randomphase",
        action="store_true",
        help="Apply phase randomization at --lowpassres instead of simple lowpass."
    )

    parser.add_argument(
        "--verbose", "-v",
        type=int,
        default=0,
        help="Verbosity level [0-9], higher number means more verbose output."
    )

    # EMAN2's EMArgumentParser returns (options, args) tuple
    (options, args) = parser.parse_args()

    # Validate mutually exclusive options
    if options.fscfile and options.lowpassres:
        parser.error("--fscfile and --lowpassres are mutually exclusive.")

    if options.onlymean and options.onlysigma:
        parser.error("--onlymean and --onlysigma are mutually exclusive.")

    return options


def apply_preprocessing(
    img: EMData,
    options,
    filename: str
) -> EMData:
    """
    Apply optional preprocessing filters to the image.

    Args:
        img: Input EMData object to be filtered.
        options: Parsed command-line arguments containing filter parameters.
        filename: Name of the file being processed (for logging).

    Returns:
        EMData: Filtered image (or original if no filtering requested).
    """
    processed_img = img.copy()

    if options.fscfile:
        if options.verbose > 0:
            print(f"  Applying FSC-based Wiener filter using: {options.fscfile}")
        processed_img.process_inplace(
            "filter.wiener.byfsc",
            {"fscfile": options.fscfile}
        )

    elif options.lowpassres:
        cutoff_freq = 1.0 / options.lowpassres

        if options.randomphase:
            if options.verbose > 0:
                print(f"  Applying phase randomization at {options.lowpassres} Å")
            processed_img.process_inplace(
                "filter.lowpass.randomphase",
                {"cutoff_freq": cutoff_freq}
            )
        else:
            if options.verbose > 0:
                print(f"  Applying Gaussian lowpass at {options.lowpassres} Å")
            processed_img.process_inplace(
                "filter.lowpass.gauss",
                {"cutoff_freq": cutoff_freq}
            )

    return processed_img


def calculate_density_statistics(
    img: EMData,
    options,
    filename: str
) -> List[str]:
    """
    Calculate density statistics for a 3D volume.

    The function computes mean and sigma of non-zero voxels after thresholding
    negative values to zero.

    Args:
        img: Input EMData object (preprocessed if applicable).
        options: Parsed command-line arguments.
        filename: Name of the file being processed.

    Returns:
        List of formatted strings containing the calculated statistics.
    """
    lines = [f"# File: {filename}\n"]

    # Threshold negative values to zero
    img_positive = img.copy()
    img_positive.process_inplace("threshold.belowtozero", {"minval": 0.0})

    # Extract statistics (scaled by 1000 for better readability)
    mean_nonzero = img_positive['mean_nonzero'] * 1000
    sigma_nonzero = img_positive['sigma_nonzero'] * 1000

    # Standard statistics
    if not options.onlysigma:
        lines.append(f"mpnz = {mean_nonzero:.6f}\n")
        if options.verbose > 0:
            print(f"  Mean (positive, non-zero) = {mean_nonzero:.6f}")

    if not options.onlymean:
        lines.append(f"spnz = {sigma_nonzero:.6f}\n")
        if options.verbose > 0:
            print(f"  Sigma (positive, non-zero) = {sigma_nonzero:.6f}")

    lines.append("\n")  # Blank line between files
    return lines


def process_file(
    file_path: str,
    options
) -> List[str]:
    """
    Process a single 3D volume file.

    Args:
        file_path: Path to the input file (HDF or MRC format).
        options: Parsed command-line arguments.

    Returns:
        List of strings containing calculated statistics for this file.

    Raises:
        RuntimeError: If file cannot be read or processed.
    """
    try:
        if options.verbose > 0:
            print(f"\nProcessing: {file_path}")

        # Read the volume
        img = EMData(file_path, 0)

        # Apply preprocessing if requested
        img_processed = apply_preprocessing(img, options, file_path)

        # Calculate statistics
        results = calculate_density_statistics(img_processed, options, file_path)

        return results

    except Exception as e:
        raise RuntimeError(f"Error processing {file_path}: {str(e)}")


def process_files(
    file_list: List[str],
    options
) -> List[str]:
    """
    Process multiple 3D volume files.

    Args:
        file_list: List of file paths to process.
        options: Parsed command-line arguments.

    Returns:
        List of strings containing all calculated statistics.
    """
    all_results = []
    successful = 0
    failed = 0

    for file_path in file_list:
        try:
            results = process_file(file_path, options)
            all_results.extend(results)
            successful += 1
        except RuntimeError as e:
            print(f"WARNING: {e}", file=sys.stderr)
            failed += 1
            continue

    print(f"\n{'='*60}")
    print(f"Processing complete: {successful} succeeded, {failed} failed")
    print(f"{'='*60}")

    return all_results


def save_results(
    lines: List[str],
    output_path: str
) -> None:
    """
    Save calculated statistics to output file.

    Args:
        lines: List of strings to write to file.
        output_path: Path to the output file.
    """
    # Create directory if it doesn't exist
    output_dir = os.path.dirname(output_path)
    if output_dir and not os.path.exists(output_dir):
        os.makedirs(output_dir)

    with open(output_path, 'w') as f:
        f.writelines(lines)

    print(f"\nResults saved to: {output_path}")


def main() -> int:
    """
    Main execution function.

    Returns:
        int: Exit code (0 for success, 1 for error).
    """
    start_time = time.perf_counter()

    try:
        # Parse arguments
        options = parse_arguments()

        # Initialize EMAN2 logging
        logger = E2init(sys.argv, options.ppid)

        # Create output directory
        options = makepath(options, 'relativedensity')

        # Find files to process
        all_files = os.listdir(os.getcwd())
        file_list = sorted([f for f in all_files if options.input in f])

        if not file_list:
            print(f"ERROR: No files found matching pattern: {options.input}",
                  file=sys.stderr)
            return 1

        print(f"Found {len(file_list)} file(s) to process:")
        for f in file_list:
            print(f"  - {f}")

        # Process all files
        results = process_files(file_list, options)

        if not results:
            print("ERROR: No results generated", file=sys.stderr)
            return 1

        # Save results
        output_path = os.path.join(options.path, options.output)
        save_results(results, output_path)

        # Cleanup
        E2end(logger)

        elapsed_time = time.perf_counter() - start_time
        print(f"\nTotal execution time: {elapsed_time:.2f} seconds")

        return 0

    except KeyboardInterrupt:
        print("\n\nInterrupted by user", file=sys.stderr)
        return 1
    except Exception as e:
        print(f"\nFATAL ERROR: {e}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
