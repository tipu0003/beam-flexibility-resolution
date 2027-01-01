# Resolving the spatial extent of stiffness loss in a beam

This repository accompanies the study by Rupesh Kumar Tipu on resolving the spread of additional beam flexibility from static deflections. It contains numerical displacement data from ANSYS Mechanical APDL 2024 R1, the input generators, a reanalysis of one published experiment, and the scripts that reproduce the figures and tables.

The [optical and finite-element validation](extension/README.md) adds 20 progressive notch states, 21 individual load records, the 48-frame image-noise study, independent checks, the literature table and ten additional native solver views. Run `python extension/run_checks.py` separately after installing the extra packages noted there. The optical beam states come from one beam. The camera-noise replay combines measured image errors with numerical beam signals.

See [SINGLE_SCAN.md](SINGLE_SCAN.md) for the one-profile method, numerical checks, limitations and five native ANSYS graphics. The original two-stage gauge analysis remains available.

## Reproduce the analysis

Use Python 3.12 in a virtual environment and run these commands in this folder.

```sh
python -m pip install -r requirements.txt
python run.py
```

The default run uses the archived arrays. It redraws the analytical diagram, geometry schematic, statistical plots and experiment comparison and recalculates the CSV tables in results. The analysis environment used NumPy 2.3.5, SciPy 1.17.0, pandas 2.2.3 and Matplotlib 3.10.8. Seeds appear in the scripts. Results can differ slightly with numerical libraries. Running in a separate copy preserves the supplied arrays and tables.

To rebuild the displacements, use a licensed installation of ANSYS Mechanical APDL 2024 R1 with AWP_ROOT241 set. The scripts use its Windows executable. N_WORKERS limits concurrent solves. The default campaign uses up to seven independent jobs of four threads each. Lower N_WORKERS to fit the available licence, memory and cores.

```sh
python run.py --ansys
```

Each solver job writes its APDL input and log under jobs. The solver run regenerates the NPZ and CSV data. The repository excludes executable binaries, the solver installation and scratch files. The beam span is 3,000 mm. Model units are N, mm and MPa. The two applied loads are 1,000 N each except in the individual-load verification. Elastic moduli use an additive change in normalized compliance.

## Where to find the evidence

| Source | Contents |
| --- | --- |
| mapdl.py, pack.py, ansys.npz | 96 solves. Three batches of 20 changed beams plus one intact reference each. Fourteen comparisons of one and two zones plus one reference. Eighteen plane-stress solves on three meshes. Keys combine job and case. Each array is downward neutral-axis displacement in mm from left to right, including supports. |
| checks.py, checks.npz | 21 enhanced-strain plane-stress solves. Full neutral-axis arrays in mm. Cases include four rectangular cuts. |
| transfer.py, transfer.npz, notch.npz | 11 further solves. One amplitude correction from the left loading station on the 800 mesh, tested at higher resolution. The 1600 cut60 rerun exports U in mm with rows from bottom to top, columns from 1,140 to 1,440 mm at 1.875 mm spacing, and components x,y. The current figures use only native solver exports for fields and mesh. |
| fresh.py, fresh.npz | 78 solves, including six reference solves, 24 uniform zones, 24 symmetric pairs and 24 narrow zones. Arrays keep every sixth station of the 1,200-element mesh. |
| design.py, audit.py | Linear contrasts, support covariance, interval tests by quadratic subdivision and a separate polynomial check. |
| analyse.py | Case-wise verification, mesh checks, digitized displacements and exterior fits. |
| simulate.py | Grid comparison, point controls and two-atom boundary controls. The deliberately misspecified omit and reuse cases have no guaranteed level. |
| robustness.py, followup.py, resolution.py | Continuous mechanical simulations, independent FE cases, calibration endpoint checks and repeat averaging. |
| geometry.py, figures.py, scan_figure.py | Schematics and statistical or experimental figures. The legacy notch.py reconstruction is excluded from the manuscript and build. |

The arrays count individual static solves, including repeated reference solutions. The original 206 solves plus 75 new ones give 281 computations, excluding reruns for graphics. Each is a deterministic calculation. The reported limits concern the distance between the extremes of positive extra flexibility. They cannot establish the total length of damaged material, the number of cracks or structural capacity. A non-rejection is inconclusive.

## Physical data and credit

The file ma2017_differences.csv contains coordinates digitized from Figs. 4 and 5 of Ma and Solís (2017), https://doi.org/10.1088/1742-6596/842/1/012007, under CC BY 3.0. See ATTRIBUTION_2017.md. The negative sign in the source indicates downward movement. The analysis reverses this sign, sums paired load cases and subtracts the line between support readings. The source comprises one specimen. To repeat digitization, run extract_ma.py with PyMuPDF and access to the University of Seville repository. The source document is not included.

## Interpretation

protocol.md records the initial design. Additional comparisons include a noise-weighted shift, new FE locations, the proportional plane-stress correction and drift interval sensitivity. The code checks measurement uncertainty under a stated model. No safety assessment or field deployment has been undertaken. See the accompanying manuscript for the assumptions and the distinction between statistical and model errors.


## Camera registration and sensitivity to the second cut

[Data, code and replication instructions](resolution_checks/README.md) cover the pairing diagnostic, 115 dependent stage differences, two-view tests, 232 further MAPDL solutions and a separate test for aligned profiles. The revised view analysis identified 13/15 multiple-notch states on one beam and missed the 1 and 2 mm second cuts. The original single-scan experiment remains separate.


## Shallow second slots in registered profiles

The [registered-profile extension](shallow/README.md) includes the analysis plan, probability bounds, design-specific limits, 144 new ANSYS solutions, 15 native field views and paired comparisons against the screen and combined rule. The new layouts test numerical transfer. The optical records concern one specimen.


## Aligned profiles with correlated spatial errors

See [colored](colored/README.md) for the adaptive single-profile test, its simultaneous Gaussian model check, 360 new MAPDL solutions, and the separate numerical study of four simultaneous measurement lines. The aligned procedure does not apply across an unregistered camera join.
