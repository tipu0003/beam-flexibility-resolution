# Detecting a second slot from registered deflections

The [analysis plan](plan.md) defines the data split and decision. The [probability argument](dct_proof.md) derives the thresholds. The comparison uses the same measurements and random errors for all rules in a given trial. Each 1,200 mm plane-stress beam has a 10 mm first slot. The outcome is incompatibility with any one hinge, not localization of a second slot.

| Numerical set | Adjacent correlation | Screen at 4 mm | Combined at 4 mm | Extended at 4 mm | Combined and extended single-slot alarms, each |
|---|---:|---:|---:|---:|---:|
| Development, 12 pairs | 0 | 16,324 | 1,618 | 19,768 | 0 / 24,000 |
| Development, 12 pairs | 0.50 | 5,136 | 4,760 | 8,203 | 131 / 24,000 |
| Validation, 24 other pairs | 0 | 33,223 | 10,276 | 33,205 | 0 / 48,000 |
| Validation, 24 other pairs | 0.50 | 10,174 | 14,968 | 20,530 | 215 / 48,000 |

The denominators for 4 mm match the last column. The extension preserves all combined positives, including false alarms. It need not preserve individual screen positives. New layouts test geometry under the same physical assumptions. The earlier screen and extension detected nearly equal fractions with independent errors in the validation set. The screen gave 941 alarms there. At correlation 0.75 both methods based on the combined test exceeded 9% alarms in a separate stress exercise. Do not apply the probability guarantee outside the stated model.

A continuous profile needs a common spatial and displacement reference. For a camera join of unknown slope, retain the separate half-span test in [resolution_checks](../resolution_checks). In the retrospective optical data a change of slope at the join strongly affects the extra flag at a 1 mm second notch. These records do not establish detection of a 1 mm cut. The original 105 mm weak-zone results use a different experiment.

## Run

Use Python 3.12 with NumPy 2, SciPy, pandas and Matplotlib. From the repository root run the following commands. All numerical tests read archived solutions. One BLAS thread suffices. The historical screen has a redundant column and may vary with the numerical library.

    python shallow/attribution.py
    python shallow/evaluate.py --development
    python shallow/evaluate.py
    python shallow/dct_check.py
    python shallow/resolution_limit.py
    python shallow/intermediate.py
    python shallow/stress.py
    python shallow/plot.py

For measured data first run the extraction instructions in [extension](../extension/README.md). The source thesis is not redistributed. The independent check needs both the extracted data and held.csv.

    python shallow/evaluate.py --lab
    python shallow/join_sensitivity.py
    python shallow/independent_check.py

The detector accepts a two-dimensional array of difference profiles with a downward-positive convention and 241 equally spaced stations including both supports. Use ProfileTest().evaluate(Y) from detector.py. The returned field final is the extended decision. The field prior is the previous combined decision, joint includes its spectral extension and signed is the directional check. The CSV files under tables contain counts and paired decisions. The bootstrap samples layouts within each side stratum, with replacement, for 30,000 draws. The plot shows report frequencies. Table order.csv starts at index 0 and the corresponding figure starts at 1.

## ANSYS reproduction

Run the following in new output directories with licensed Mechanical APDL 2024 R1. Set AWP_ROOT241 and optionally N_WORKERS. Each job uses four threads. The scripts use the solver setup in [mapdl_checks.py](../resolution_checks/mapdl_checks.py).

    python shallow/new_models.py new_cases
    python shallow/fields.py new_fields

The 144 rows in held.csv give downward displacements in mm at 5 mm steps along the bottom face. Column depth is −1 for controls. The intact reference comes from slot.csv. Each nominal field export checks the vertical displacement at 775 mm against a separate run. The 15 unmodified PNGs under native show a 40 mm window about the second slot. Axial stress uses a common range. All other contour scales are local. The fields represent the sum of 19 responses in a linear calculation. The corner peaks depend on the mesh and have no strength interpretation.
