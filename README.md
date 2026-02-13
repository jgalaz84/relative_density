# Relative Density Analyzer for CryoEM/ET

**Author:** Jesus G. Galaz-Montoya
**Date:** October 2021
**Last Update:** February 2025
**License:** GNU General Public License v3.0 (GPL-3.0)
**Repository:** https://github.com/jgalaz84/relative_density

## Overview

This program measures total average density in 3D image files (HDF/MRC formats)
using various statistical criteria. It supports optional preprocessing filters
including lowpass, FSC-based filtering, and phase randomization.

The primary use case is computing density ratios between two volumes as a proxy
for occupancy measurements (e.g., comparing antibody binding to glycoprotein trimers).

**Citation:** If you use this tool, please cite:
*Galaz-Montoya, J.G. (2025). Relative Density Analyzer for CryoEM/ET. https://github.com/jgalaz84/relative_density*

---

## System Requirements

### Software Dependencies

**Required:**
- Python 3.7 or higher
- EMAN2 (version 2.91 or higher)
  - Available at: https://blake.bcm.edu/emanwiki/EMAN2/Install
  - Provides: EMData, E2init, E2end, EMArgumentParser, EMAN2_utils

**Optional (for testing):**
- NumPy (usually included with EMAN2)

### Operating Systems

The software has been tested on:
- macOS 10.15+ (Catalina and later)
- Linux Ubuntu 18.04+
- Linux CentOS 7+

**Note:** EMAN2 is required and must be properly installed. The software will work on any platform where EMAN2 is available.

### Hardware Requirements

- Standard desktop/laptop computer
- Minimum 4 GB RAM (8 GB recommended for large volumes)
- No GPU required
- No other non-standard hardware required

---

## Installation Guide

### Installation Time

**Typical installation time:** < 5 minutes on a standard desktop computer (excluding EMAN2 installation)

### Instructions

**1. Install EMAN2 (if not already installed):**

```bash
# Follow instructions at: https://blake.bcm.edu/emanwiki/EMAN2/Install
# Or using conda:
conda create -n eman2 eman2 -c cryoem -c conda-forge
conda activate eman2
```

**2. Download this software:**

```bash
# From GitHub (once published):
git clone https://github.com/[username]/relative_density.git
cd relative_density

# Or download and extract the release archive
```

**3. Make the script executable:**

```bash
chmod +x relative_density.py
```

**4. Verify installation:**

```bash
# Activate EMAN2 environment
conda activate eman2  # or your EMAN2 environment name

# Check help message
./relative_density.py --help

# Run test suite
./test_relative_density.py
```

---

## Demo

### Quick Demo Instructions

**1. Generate test data and run demo:**

```bash
conda activate eman2
./test_relative_density.py
```

### Expected Output

The demo will:
1. Create test volumes (4 files: .hdf and .mrc formats)
2. Process them with various options
3. Display results and validation

**Console output excerpt:**
```
Found 3 file(s) to process:
  - antibody_fab.hdf
  - glycoprotein_trimer.hdf
  - partial_occupancy.hdf

Processing: glycoprotein_trimer.hdf
  Mean (positive, non-zero) = 8.702138
  Sigma (positive, non-zero) = 14.313747

============================================================
Processing complete: 3 succeeded, 0 failed
============================================================

Results saved to: test_density_analysis/results_01/hdf_results.txt

✓ All tests completed successfully!
```

**Result files will be created in:** `test_density_analysis/results_*/`

**Result file format:**
```
# File: glycoprotein_trimer.hdf
mpnz = 8.702138
spnz = 14.313747
```

### Expected Run Time

- **Test suite:** ~10-20 seconds on a standard desktop computer
- **Single volume analysis:** < 1 second per file (for typical 64³ to 256³ volumes)
- **Large volumes (512³):** 2-5 seconds per file

---

## Instructions for Use

### Basic Usage

**Minimal command (process all MRC files):**
```bash
./relative_density.py --input .mrc
```

**Process specific file:**
```bash
./relative_density.py --input my_volume.hdf
```

**Process with verbose output:**
```bash
./relative_density.py --input .mrc --verbose 1
```

### Complete Workflow: Occupancy Estimation

This example demonstrates estimating antibody occupancy on viral glycoprotein trimers.

#### Prerequisites

You must have:
1. Masked volume of reference structure (e.g., `trimer_masked.mrc`)
2. Masked volume of query structure (e.g., `antibody_masked.mrc`)
3. Both volumes from the **same particle-averaged reconstruction**
4. Masks should be tight (exclude background/solvent)

#### Step-by-Step Protocol

**Step 1: Prepare masked volumes** (done externally in Chimera/ChimeraX/EMAN2)

```bash
# Example using e2proc3d.py to apply masks:
e2proc3d.py average_map.mrc trimer_masked.mrc --mult=trimer_mask.mrc
e2proc3d.py average_map.mrc antibody_masked.mrc --mult=antibody_mask.mrc
```

**Step 2: Filter both volumes to same resolution** (CRITICAL!)

```bash
./relative_density.py --input trimer_masked.mrc \
                      --lowpassres 15 \
                      --output trimer_density.txt \
                      --verbose 1

./relative_density.py --input antibody_masked.mrc \
                      --lowpassres 15 \
                      --output antibody_density.txt \
                      --verbose 1
```

**Step 3: Extract density values**

```bash
# trimer_density.txt contains:
# mpnz = 45.231

# antibody_density.txt contains:
# mpnz = 27.139
```

**Step 4: Calculate occupancy fraction**

```
Occupancy = antibody_density / trimer_density
          = 27.139 / 45.231
          = 0.60
          = 60%
```

**Interpretation:** This indicates that approximately 60% of particles in the dataset had antibody bound, while 40% did not. In the particle-averaged structure, the trimer is always present (contributing to its full density), but the antibody is only present in 60% of particles, resulting in 60% relative density.

**Alternative interpretation:** All particles could have antibody bound, but with high flexibility, resulting in lower observed density. Distinguishing between partial occupancy and flexibility requires additional experiments (e.g., classification, crosslinking).

### Command-Line Options Reference

| Option | Type | Description |
|--------|------|-------------|
| `--input` | string | **Required.** File name or pattern (e.g., `.mrc`, `masked`) |
| `--output` | string | Output filename (default: `results.txt`) |
| `--path` | string | Output directory (default: `relativedensity`) |
| `--lowpassres` | float | Resolution in Å for lowpass filter (CRITICAL for comparisons) |
| `--fscfile` | string | FSC file for Wiener filtering (exclusive with --lowpassres) |
| `--randomphase` | flag | Phase randomization at --lowpassres (for controls) |
| `--onlymean` | flag | Output only mean values |
| `--onlysigma` | flag | Output only sigma values |
| `--verbose` | int | Verbosity level 0-9 (default: 0) |

### Advanced Usage Examples

**Process multiple files with pattern:**
```bash
./relative_density.py --input _masked.mrc --output all_masked.txt
```

**Apply phase randomization (negative control):**
```bash
./relative_density.py --input map.mrc \
                      --lowpassres 20 \
                      --randomphase \
                      --output randomized.txt
```

**FSC-based filtering:**
```bash
./relative_density.py --input halfmap1.hdf \
                      --fscfile fsc_curve.txt \
                      --output filtered.txt
```

**Custom output directory:**
```bash
./relative_density.py --input .mrc \
                      --path analysis_results \
                      --output density_stats.txt
```

### Output Format

**Standard output file format:**
```
# File: volume_name.mrc
mpnz = 8.702138
spnz = 14.313747

# File: another_volume.mrc
mpnz = 4.397220
spnz = 4.468962
```

**Metric definitions:**
- `mpnz`: Mean of positive (≥0) non-zero voxels, scaled ×1000
- `spnz`: Standard deviation of positive non-zero voxels, scaled ×1000

**Note:** All values are scaled by 1000 for readability.

---

## Scientific Considerations

### Method Overview

This tool measures the mean density within masked regions of particle-averaged cryoEM/ET reconstructions. By comparing densities between different structural components in the same averaged map, we can estimate the **fraction of particles** containing each component.

### Critical Assumptions

1. **Same particle average:** Both compared volumes must come from the same particle-averaged reconstruction
2. **Proper masking:** Masks must tightly define regions of interest, excluding background
3. **Matched resolution:** Volumes must be filtered to the same resolution before comparison
4. **Normalized reconstruction:** Standard cryoEM reconstruction normalization applied

### Correct Interpretation of Results

**Example:** Trimer density = 100, Antibody density = 60

**Correct interpretation:**
- 60% of particles in the dataset had antibody bound
- 40% of particles had no antibody (or very flexible antibody)
- In the averaged structure, the antibody appears with 60% of the "strength" of the trimer

**INCORRECT interpretation:**
- ❌ "1.8 of 3 binding sites are occupied"
- ❌ "Each particle has 60% antibody"

**Why the correct interpretation?**

Because we use `mean_nonzero`, the density is normalized by the number of non-zero voxels within each mask. The mask size is determined by the structure itself, not by occupancy. Therefore:

- The trimer mask encompasses the trimer volume
- The antibody mask encompasses the antibody volume
- Different mask sizes are accounted for by the mean_nonzero normalization
- The ratio directly reflects the **fraction of particles** with each component present

### Ambiguity: Occupancy vs. Flexibility

**Important caveat:** A 60% density ratio could mean:

1. **Partial occupancy:** 60% of particles have rigidly-bound antibody, 40% have none
2. **Full occupancy with flexibility:** 100% of particles have antibody, but it's very flexible/mobile

**Distinguishing between these requires:**
- 3D classification (gold standard)
- Local resolution analysis
- Focused refinement
- Crosslinking experiments
- Biochemical validation

### Limitations

1. **Not absolute occupancy:** Provides relative measurements only
2. **Resolution-dependent:** Must filter to matched resolution
3. **Masking-sensitive:** Incorrect masks will bias results
4. **B-factor effects:** Flexible regions appear low-density regardless of occupancy
5. **No statistical testing:** Does not provide confidence intervals or p-values

### Best Practices

**DO:**
- ✓ Always filter to same resolution (`--lowpassres`)
- ✓ Use tight, accurate masks
- ✓ Validate with 3D classification
- ✓ Report filtering and masking procedures
- ✓ Use as preliminary/screening tool

**DON'T:**
- ✗ Compare volumes at different resolutions
- ✗ Use for publication-quality occupancy without validation
- ✗ Over-interpret small differences (< 10-20%)
- ✗ Assume low density = low occupancy (could be flexibility)

### Recommended Validation

For publication-quality results, combine with:
1. **3D classification** - Separate occupied vs. unoccupied states
2. **Focused refinement** - Improve local resolution
3. **Model-based refinement** - Refine occupancy parameters in atomic models
4. **Biochemical data** - Cross-validate with binding assays

---

## Troubleshooting

**Problem:** "No files found matching pattern"
```bash
# Solution: Verify files exist and pattern is correct
ls *.mrc  # Check files
./relative_density.py --input .mrc  # Include the dot!
```

**Problem:** Very different densities than expected
```bash
# Solution: Check normalization and masking
e2display.py your_volume.mrc  # Visualize first
# Ensure both volumes from same reconstruction
```

**Problem:** Results inconsistent between runs
```bash
# Solution: Always use same resolution filtering
./relative_density.py --input vol1.mrc --lowpassres 15
./relative_density.py --input vol2.mrc --lowpassres 15
```

---

## License

This software is released under the GNU General Public License v3.0 (GPL-3.0), an Open Source Initiative (OSI) approved license.

**Key permissions:**
- ✓ Commercial use
- ✓ Modification
- ✓ Distribution
- ✓ Private use

**Conditions:**
- License and copyright notice must be included
- Source code must be made available when distributing
- Modifications must be released under same license

Full license text: https://www.gnu.org/licenses/gpl-3.0.en.html

---

## Support and Contributing

**Bug reports and feature requests:**
Please open an issue on the GitHub repository: https://github.com/jgalaz84/relative_density/issues

**Questions:**
Contact: Jesus G. Galaz-Montoya (jgalaz@gmail.com)

**Contributing:**
Contributions are welcome! Please submit pull requests to the GitHub repository.

---

## Acknowledgments

This tool uses the EMAN2 software package:
- Tang, G., Peng, L., Baldwin, P.R., Mann, D.S., Jiang, W., Rees, I., Ludtke, S.J. (2007). EMAN2: an extensible image processing suite for electron microscopy. *J Struct Biol* 157(1):38-46.

---

## Version History

- **v1.0 (February 2025)**: Initial public release
  - Core density measurement functionality
  - HDF/MRC format support
  - Lowpass, FSC, and phase randomization filtering
  - RMS calculation option
  - Comprehensive documentation and testing

- **v0.1 (October 2021)**: Initial development version
