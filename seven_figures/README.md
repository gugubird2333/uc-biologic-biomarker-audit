# Seven-figure audit

From the repository root, first run the original redraw workflow with its documented R dependencies. Use two fresh output directories.

    python redraw.py legacy
    python seven_figures/assemble.py legacy seven

The second step needs Python with ReportLab, Pillow and pypdfium2. Tested versions are listed in requirements.txt. The default redraw.py preserves historical numbering. This step assembles the current layout from the original panels and frozen aggregate tables without fitting models. F1 includes the original raster panels at 300 dpi. Selected annotation counts and RNA medians are fixed display values from the audited summaries. Use the same font and rendering environment when comparing pixels.

| New | Content | Source |
|---|---|---|
| F1 | Longitudinal matching | Fig01 plus relinking summaries |
| F2 | Duplicate screening | S1a, S1b and S2 |
| F3 | Validation bias | Fig02 |
| F4 | Two-gene case | Fig06 |
| F5 | Mapping and scores | Reliability, annotation counts and correlations |
| F6 | Donor-separated simulations | Calibration rates and S7 |
| F7 | Trial interactions | Fig04 |
| FS1 | Conditional permutations | FigS4 |
| FS2 | Extended benchmark | FigS1 |

The tables folder holds the current supplementary data in Chinese. S1 has two parts. S10 and S11 are the former main tables 1 and 2. The historical publication directory is unchanged. The files are aggregate summaries. No patient identity is inferred from expression matches. The sensitivity analyses use the same samples across settings.
