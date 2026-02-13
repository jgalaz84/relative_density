#!/usr/bin/env python
"""
Test suite for relative_density.py using simulated CryoEM/ET volumes.

This script creates dummy 3D volumes with known densities to validate
the density measurement approach and demonstrate typical use cases.

Author: Jesus G. Galaz-Montoya
Date: February 2025
"""

import os
import sys
import shutil
import subprocess
import numpy as np
from pathlib import Path

try:
    from EMAN2 import EMData, EMNumPy
    EMAN2_AVAILABLE = True
except ImportError:
    print("WARNING: EMAN2 not available. Cannot run tests.")
    EMAN2_AVAILABLE = False
    sys.exit(1)


def create_test_volume_sphere(
    size: int,
    apix: float,
    radius: int,
    density_value: float,
    noise_level: float = 0.0
) -> EMData:
    """
    Create a 3D volume containing a sphere with specified density.

    Args:
        size: Volume size in pixels (cubic volume).
        apix: Angstroms per pixel.
        radius: Sphere radius in pixels.
        density_value: Mean density value for the sphere.
        noise_level: Standard deviation of Gaussian noise to add.

    Returns:
        EMData object containing the sphere.
    """
    # Create empty volume
    vol = EMData(size, size, size)
    vol.set_value_at(0, 0, 0, 0.0)  # Initialize
    vol.to_zero()

    # Set voxel size
    vol['apix_x'] = apix
    vol['apix_y'] = apix
    vol['apix_z'] = apix

    # Create sphere using numpy for efficiency
    numpy_vol = EMNumPy.em2numpy(vol)
    center = size // 2

    # Create coordinate grids
    x, y, z = np.ogrid[:size, :size, :size]
    distance = np.sqrt((x - center)**2 + (y - center)**2 + (z - center)**2)

    # Set sphere density
    sphere_mask = distance <= radius
    numpy_vol[sphere_mask] = density_value

    # Add Gaussian noise if requested
    if noise_level > 0:
        noise = np.random.normal(0, noise_level, numpy_vol.shape)
        numpy_vol += noise

    # Convert back to EMData
    vol = EMNumPy.numpy2em(numpy_vol)
    vol['apix_x'] = apix
    vol['apix_y'] = apix
    vol['apix_z'] = apix

    return vol


def create_test_volume_gaussian(
    size: int,
    apix: float,
    sigma: float,
    amplitude: float
) -> EMData:
    """
    Create a 3D volume with a Gaussian density distribution.

    Args:
        size: Volume size in pixels (cubic volume).
        apix: Angstroms per pixel.
        sigma: Standard deviation of Gaussian in pixels.
        amplitude: Peak amplitude of the Gaussian.

    Returns:
        EMData object containing the Gaussian.
    """
    vol = EMData(size, size, size)
    vol.to_zero()
    vol['apix_x'] = apix
    vol['apix_y'] = apix
    vol['apix_z'] = apix

    numpy_vol = EMNumPy.em2numpy(vol)
    center = size // 2

    # Create coordinate grids
    x, y, z = np.ogrid[:size, :size, :size]
    distance_sq = (x - center)**2 + (y - center)**2 + (z - center)**2

    # Gaussian distribution
    numpy_vol = amplitude * np.exp(-distance_sq / (2 * sigma**2))

    # Convert back to EMData
    vol = EMNumPy.numpy2em(numpy_vol)
    vol['apix_x'] = apix
    vol['apix_y'] = apix
    vol['apix_z'] = apix

    return vol


def setup_test_environment() -> Path:
    """
    Create a temporary test directory with dummy volumes.

    Returns:
        Path to the test directory.
    """
    test_dir = Path("test_density_analysis")

    # Clean up if exists
    if test_dir.exists():
        shutil.rmtree(test_dir)

    test_dir.mkdir()
    return test_dir


def generate_test_files(test_dir: Path) -> dict:
    """
    Generate test volumes with different characteristics.

    Test strategy:
    - vol1_high (HDF + MRC): Tests format compatibility (HDF vs MRC)
    - vol2_low (HDF): Tests density ratios (vol2/vol1 ≈ 0.5)
    - vol3_gaussian (HDF): Tests diffuse vs. sharp density features
    - vol4_noise (MRC): Negative control (pure noise, very low density)

    Only vol1 exists in both formats - sufficient to prove format support
    without duplicating all volumes unnecessarily.

    Args:
        test_dir: Directory to save test files.

    Returns:
        Dictionary containing file paths and expected density values.
    """
    test_cases = {}

    print("Generating test volumes...")
    print("="*60)

    # Test 1: High-density volume (HDF format)
    print("\n1. Creating 'vol1_high' (large sphere, high density)...")
    vol1 = create_test_volume_sphere(
        size=64,
        apix=2.0,
        radius=15,
        density_value=0.050,  # Relatively high density
        noise_level=0.005
    )
    vol1_hdf = test_dir / "vol1_high.hdf"
    vol1.write_image(str(vol1_hdf), 0)
    print(f"   Saved: {vol1_hdf}")
    print(f"   Large sphere (r=15 pixels), high density")

    test_cases['vol1_hdf'] = {
        'file': str(vol1_hdf),
        'expected_mean': 50.0,
        'description': 'High-density sphere (HDF)'
    }

    # Test 2: Same volume in MRC format
    vol1_mrc = test_dir / "vol1_high.mrc"
    vol1.write_image(str(vol1_mrc), 0)
    print(f"   Saved: {vol1_mrc} (same volume, MRC format)")

    test_cases['vol1_mrc'] = {
        'file': str(vol1_mrc),
        'expected_mean': 50.0,
        'description': 'High-density sphere (MRC)'
    }

    # Test 3: Lower density volume (smaller sphere)
    print("\n2. Creating 'vol2_low' (small sphere, lower density)...")
    vol2 = create_test_volume_sphere(
        size=64,
        apix=2.0,
        radius=8,
        density_value=0.030,  # Lower density
        noise_level=0.005
    )
    vol2_hdf = test_dir / "vol2_low.hdf"
    vol2.write_image(str(vol2_hdf), 0)
    print(f"   Saved: {vol2_hdf}")
    print(f"   Small sphere (r=8 pixels), lower density")
    print(f"   Expected density ratio vol2/vol1: ~0.5")

    test_cases['vol2_hdf'] = {
        'file': str(vol2_hdf),
        'expected_mean': 30.0,
        'description': 'Lower-density sphere',
        'ratio_vs_vol1': 0.5
    }

    # Test 4: Gaussian blob (diffuse density)
    print("\n3. Creating 'vol3_gaussian' (Gaussian blob)...")
    vol3 = create_test_volume_gaussian(
        size=64,
        apix=2.0,
        sigma=10.0,
        amplitude=0.025
    )
    vol3_hdf = test_dir / "vol3_gaussian.hdf"
    vol3.write_image(str(vol3_hdf), 0)
    print(f"   Saved: {vol3_hdf}")
    print(f"   Gaussian blob (tests diffuse vs. sharp density)")

    test_cases['vol3_hdf'] = {
        'file': str(vol3_hdf),
        'expected_mean': 25.0,
        'description': 'Gaussian blob (diffuse density)'
    }

    # Test 5: Noise-only volume (negative control)
    print("\n4. Creating 'vol4_noise' (negative control)...")
    noise_vol = EMData(64, 64, 64)
    noise_vol.to_zero()
    noise_vol['apix_x'] = 2.0
    noise_vol['apix_y'] = 2.0
    noise_vol['apix_z'] = 2.0
    numpy_noise = np.random.normal(0, 0.002, (64, 64, 64))
    noise_vol = EMNumPy.numpy2em(numpy_noise)
    noise_vol['apix_x'] = 2.0
    noise_vol['apix_y'] = 2.0
    noise_vol['apix_z'] = 2.0

    vol4_mrc = test_dir / "vol4_noise.mrc"
    noise_vol.write_image(str(vol4_mrc), 0)
    print(f"   Saved: {vol4_mrc}")
    print(f"   Pure Gaussian noise (negative control)")

    test_cases['vol4_mrc'] = {
        'file': str(vol4_mrc),
        'expected_mean': 2.0,
        'description': 'Noise-only volume (negative control)'
    }

    print("\n" + "="*60)
    print("Test volume generation complete!\n")

    return test_cases


def run_density_analysis(
    test_dir: Path,
    pattern: str,
    additional_args: list = None
) -> int:
    """
    Run the relative_density.py script on test files.

    Args:
        test_dir: Directory containing test files.
        pattern: File pattern to process (e.g., '.hdf', '.mrc').
        additional_args: Additional command-line arguments.

    Returns:
        Exit code from the script.
    """
    script_path = Path(__file__).parent / "relative_density.py"

    if not script_path.exists():
        print(f"ERROR: Script not found: {script_path}")
        return 1

    cmd = [
        sys.executable,
        str(script_path),
        "--input", pattern,
        "--path", str(test_dir / "results"),
        "--verbose", "1"
    ]

    if additional_args:
        cmd.extend(additional_args)

    print(f"\nRunning command:")
    print(f"  {' '.join(cmd)}")
    print("="*60)

    # Change to test directory
    original_dir = os.getcwd()
    os.chdir(test_dir)

    try:
        result = subprocess.run(cmd, capture_output=False, text=True)
        return result.returncode
    finally:
        os.chdir(original_dir)


def demonstrate_occupancy_calculation(test_dir: Path) -> None:
    """
    Demonstrate how to calculate density ratios from results.

    Args:
        test_dir: Directory containing test results.
    """
    print("\n" + "="*60)
    print("DENSITY RATIO CALCULATION EXAMPLE")
    print("="*60)

    print("""
This demonstrates how to use density measurements to estimate the fraction
of particles containing a specific component in a particle-averaged structure.

Example scenario: Particle-averaged map of viral glycoprotein complexes
- Reference volume: Masked glycoprotein trimer (always present)
- Query volume: Masked antibody Fab (may or may not be present)

INTERPRETATION:
The density ratio directly reflects the FRACTION OF PARTICLES with each
component. For example, if antibody density / trimer density = 0.6, this
indicates that 60% of particles had antibody bound, while 40% did not.

IMPORTANT REQUIREMENTS:
1. Both volumes must be from the SAME particle-averaged reconstruction
2. Must filter to the same resolution (use --lowpassres)
3. Requires tight masking (exclude background/solvent)
    """)


def main():
    """Main test execution."""
    print("\n" + "="*60)
    print("RELATIVE DENSITY ANALYZER - TEST SUITE")
    print("="*60)

    if not EMAN2_AVAILABLE:
        print("ERROR: EMAN2 is required for testing")
        return 1

    # Setup
    test_dir = setup_test_environment()
    print(f"\nTest directory: {test_dir}")

    # Generate test volumes
    test_cases = generate_test_files(test_dir)

    # Test 1: Process all HDF files
    print("\n" + "="*60)
    print("TEST 1: Processing HDF files")
    print("="*60)
    ret1 = run_density_analysis(
        test_dir,
        ".hdf",
        ["--path", "results", "--output", "hdf_results.txt"]
    )

    # Test 2: Process all MRC files
    print("\n" + "="*60)
    print("TEST 2: Processing MRC files")
    print("="*60)
    ret2 = run_density_analysis(
        test_dir,
        ".mrc",
        ["--path", "results", "--output", "mrc_results.txt"]
    )

    # Test 3: Process with lowpass filter
    print("\n" + "="*60)
    print("TEST 3: Processing with lowpass filter at 10Å")
    print("="*60)
    ret3 = run_density_analysis(
        test_dir,
        "vol1",
        ["--path", "results", "--output", "lowpass_results.txt", "--lowpassres", "10"]
    )

    # Demonstrate density ratio calculation
    demonstrate_occupancy_calculation(test_dir)

    # Summary
    print("\n" + "="*60)
    print("TEST SUMMARY")
    print("="*60)
    all_passed = all([ret1 == 0, ret2 == 0, ret3 == 0])

    if all_passed:
        print("✓ All tests completed successfully!")
        print(f"\nTest files and results saved in: {test_dir}/")
        print("\nYou can inspect:")
        print(f"  - Input volumes: {test_dir}/*.hdf, *.mrc")
        print(f"  - Results: {test_dir}/results/*.txt")
    else:
        print("✗ Some tests failed. Check output above for details.")
        return 1

    return 0


if __name__ == "__main__":
    sys.exit(main())
