# EBSD sampling-area sensitivity in LPBF Ti-6Al-4V

Code for deriving and visualizing orientation-tensor sampling errors from three publicly archived stitched EBSD maps. This repository does not redistribute the maps or derived output files.

## Source

NIST, *Dataset of Additive Manufacturing Laser Powder Bed Fusion Ti-6Al-4V Subjected to Various Novel Hot Isostatic Pressing (HIP) Treatments*: <https://doi.org/10.18434/mds2-3402>. The selected maps are HT0 XZ, HT4 XZ, and HT9 XZ. They are from one build. The dominant numerical phase code is analyzed without a definitive physical phase assignment.

## Reproduce

Run in a working directory with Python 3 and curl. Dependencies are listed in requirements.txt.

1. Run `python -m pip install -r requirements.txt`.
2. Run `python fetch_nist_members.py`. The script retrieves only the three required archive members, verifies their HTTP byte ranges and ZIP CRCs, and creates a sparse ZIP.
3. Run `python nist_window_analysis.py` to compute the main results.
4. On Linux/macOS, run `MIN_CI=.1 OUTPUT_CSV=nist_sampling_ci01.csv python nist_window_analysis.py`. On PowerShell, set `$env:MIN_CI='.1'` and `$env:OUTPUT_CSV='nist_sampling_ci01.csv'` before running the same script. These settings produce the confidence-index sensitivity run.
5. Run `python plot_results.py` to reproduce the plot locally.

The sparse ZIP is not a complete copy of the NIST archive. Use the original repository for other maps. Overlapping windows are not independent specimen replicates.
