# Spatial correlation in aligned beam profiles

This directory extends the numerical study in [shallow](../shallow). The new rule only applies to aligned profiles of the 1,200 mm beam. Separate fits remain necessary at an unknown camera join. A report rejects an ideal single flexible section under the stated assumptions. It does not identify the number or depth of cracks.

## Reproduction

Run the following commands from this directory in a complete checkout of the repository. The comparisons used Python with NumPy 2.3.5, SciPy 1.17.0 and pandas 2.2.3. Matplotlib is needed for the figure. The CSV outputs are included. Use a disposable checkout to regenerate them. Set WORKERS to control the process count.

    python compare.py archive24 archive12 stress fresh
    python certify.py
    python verify_certificate.py
    python verify_adaptive.py
    python alignment.py
    python lines.py
    python figures.py

The finite element solver is optional for reproducing the statistics. To repeat the 264 plane-stress analyses set MAPDL_EXE to the licensed ANSYS MAPDL 2024 R1 executable and run python new_models.py NEW_DIRECTORY. Set N_WORKERS for the number of concurrent four-thread analyses. Compare NEW_DIRECTORY/transport.csv with transport.csv. The generator uses ../resolution_checks/mapdl_checks.py. The two intact references are in ../resolution_checks/slot.csv. Inputs are in mm and N. The profiles y0 through y240 give downward displacement in mm at 5 mm spacing. Negative depth denotes a single 10 mm slot. The two slots have equal kerf. The sampling script fixes the sites before solving.

## Decision and scope

Use Adaptive().evaluate(Y)['final'] from adaptive.py for an array with 241 columns. Subtract the matched intact deflection first. The default load shape uses 19 equal forces from 150 to 1,050 mm. No true correlation, scale or damage labels enter this decision. The two end columns are omitted in the fits. Each candidate cell is rejected by an unfiltered contrast and one of two correlation checks. All 120 cells must fail. The lag calculation is a nuisance adjustment for each candidate fit. The median over cells is a diagnostic that can be strongly biased under incorrect cell locations.

The fixed-correlation comparator in spherical.py uses the generating coefficient. It is a benchmark, not a result obtained from camera calibration. See theory.md for the probability calculation. The adaptive rule uses the full simultaneous simulation bound in tables/certificate.csv, not the fixed-coefficient p values. That 99% confidence result covers an ideal hinge and Gaussian AR(1) noise with correlation from 0 to 0.75. It does not bound finite slot model error, a camera join or an arbitrary optical covariance.

## Reading the tables

- archive12, archive24 and stress repeat already inspected layouts and reproduce the earlier decisions before comparing methods. The 24 layouts served as validation for the earlier extension and informed the adaptive rule.
- fresh uses 48 different first-slot positions and new errors. The 36 one-millimeter layouts form the primary transfer test. The other 12 change both position and kerf. See plan.md for the internal comparison plan.
- old is the complete spectral extension, half the side component, whole9 the inflated whole-span test, ungated the spectral criterion before the residual check, spectral the same criterion after that check and signed the earlier directional scan. given_rho uses the true correlation. floor, local and edge retain the initial contrast alone, the contrast with the lag correction, and the contrast with the fixed filter, respectively. final combines the branches within each cell. lost and added compare individual reports against old. Counts on controls are alarms. Intervals resample positions within side strata.
- lines is a separate exploratory simulation after the single-line analysis. It uses four lines in one exposure with equal underlying motion and a common plus independent Gaussian error component. The same first line enters both single-line tests. This is not an additional specimen or a measured camera result.
- registration_stress deliberately applies the aligned test at a camera join. Its old column is the aligned procedure from shallow, not the recommended separate-view test. State differences overlap.
- direct.jsonl records a dense implementation check. null_cells.csv records per-cell rejection counts under the ideal model. verify_certificate.py independently inverts the binomial CDF. figures.py draws only a statistical summary.
- confirmation is a further 24-layout test with four lines, cross-line correlation 0.25 and new errors. Run python confirm.py with the included confirmation.csv. The optional command python confirm_models.py ANOTHER_NEW_DIRECTORY repeats the 96 MAPDL solves. See confirmation_plan.md. The input confirmation.csv contains displacements and tables/confirmation.csv contains decisions.
