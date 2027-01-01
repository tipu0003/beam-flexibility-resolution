# Does the profile require changes on both sides of the camera join?

The measured profiles concern successive saw cuts on one beam and multiple static loads. This retrospective analysis keeps the calibrated single-scan study intact. See [design.md](design.md) for the development sequence. Numerical transfer tests do not add independent specimens to the experiment.

## Reproduce

Use Python 3.12, NumPy 2, SciPy, pandas, Matplotlib and PyMuPDF 1.26.6 as in the repository requirements. Run from the repository root.

    python resolution_checks/run.py

The entry point calls the existing extractor when the aggregate CSV is missing. This downloads the thesis from the University of Seville and validates its SHA-256. For offline use place the original PDF at extension/ma_thesis.pdf before running. The thesis itself is not redistributed.\n\nThe scripts read the earlier [Ma data and attribution](../extension/README.md) and [individual load measurements](../ATTRIBUTION_2017.md). The original exterior diagnostic has a redundant differenced column. Numerical completion of that column can change a borderline decision. The reproduction assertions use the archived study environment. The side scores do not depend on that diagnostic.

* check.py examines the pairing choices and one fixed template per side. audit.py uses a second calculation of bending work and a separate seven-hinge full-span residual test. external.py checks the first 76 solutions, mesh sensitivity and the fixed-direction bound.
* scan.py implements the two-view procedure and the 12-position numerical challenge. direct.py independently calculates the scores with quadrature and explicit hinge regressions. differences.py classifies same-setup stage changes. registered.py tests a separate combined procedure for aligned profiles. figures.py redraws the two statistical figures.
* The split column means one fixed template per side. The scan column means 12 positions per side. The historical column uses the original exterior screen. The whole column uses seven additional hinges and level 0.025. The joint column uses allocated levels 0.020 and 0.005. For a new survey choose the analysis in advance according to registration and covariance assumptions.
* tables/comparison.csv and tables/registered_records.csv contain the 20 states, 115 same-setup differences, and 21 separate load records in that order. tables/direct.csv gives winning locations for calculation checks. The selected templates need not locate the actual cuts. tables/sides.csv supplies the comparison classifications and smaller side increment. tables/alignment.csv uses offsets in station units, starting at 0 and 900 mm. tables/simulation.csv and tables/registered_sims.csv include paired disagreements and raw counts.
* Increments compare later and earlier damaged profiles with the same viewing arrangement. They share observations. The one-site increments are controls for change at one site. All 13 positive states include at least two separated cuts. Ten already contain two deep cuts. The two smallest second cuts were missed. The separate views can miss multiple changes on the same side. A negative cannot establish the absence of damage.

## Rebuild plane-stress solutions (optional)

Use a licensed Windows MAPDL 2024 R1 installation with AWP_ROOT241 or MAPDL_EXE. Each job requests four threads. N_WORKERS controls simultaneous jobs. Run in separate empty output folders. In order, the three generated slot.csv files correspond to slot.csv, followup.csv and registered.csv here.

    python resolution_checks/mapdl_checks.py jobs_a
    python resolution_checks/mapdl_checks.py jobs_b --followup
    python resolution_checks/mapdl_checks.py jobs_c --registered

Each row is one solution. Station ordinates y0 through y240 are downward displacements in mm at the bottom face from x = 0 to 1200 mm in 5 mm steps. The first slot has a depth of 10 mm. The column depth specifies the second slot depth. Zero denotes intact and -1 denotes one slot only. Simulations subtract an intact profile with matching mesh from the first archive. The bottom load line and the open slot widths are modeling assumptions. The solver creates the input files and logs in the stated folders.
