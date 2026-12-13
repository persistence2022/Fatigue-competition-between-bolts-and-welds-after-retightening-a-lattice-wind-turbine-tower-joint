# Data definitions and numerical checks

Scientific file paths refer to the working tree assembled by `run_study.py`. In the archive, prefix these paths with `Inputs/` or `Derived/` as indicated by the two CSV files in `Data_catalog`. Program paths are under `Code/`. CSV files are UTF-8 text with a header. Readers should accept an optional byte order mark. Identifiers such as `main_04` denote a specific bolt. Preserve leading zeros in display labels. Units apply before any scale factors printed on an axis.

## Load support and assembly

| Source | Contents and conventions |
|---|---|
| `loading/inputs/record_index.csv` and `section_records.zip` | The member name links each simulated record to its design load case, occurrence weight, number of samples and hash. Each NPY array contains time in seconds, moments Mx, My and Mz in N m and forces Fx, Fy and Fz in N, in that order. There are 342 records and 2,976,342 time samples. |
| `loading/inputs/spectrum_My.csv` | Mean and range of signed bending moments in kN m and cell counts. The support calculation selects the 1,516 cells with positive counts. |
| `loading/inputs/bolt_targets.csv` and `assembly_sections.csv` | Prescribed force and section output at the terminal assembly state, in N. Keep the input command distinct from the equilibrated axial force. |

The load coordinate is `q = -My / (200 L)` for My in kN m, a reference force of 200 kN and lever arm L in m. The records at 11.5 m use L = 168.5 m. The spectrum at 11.7 m uses L = 168.3 m. The diagnostic column `lever168p3` applies the shorter lever to the record data. The centred record removes the record mean before conversion. The peak concurrence ratio divides the absolute torsion at the first absolute bending maximum by the maximum absolute torsion over that record. The relative time gap divides the separation of the first absolute peaks by the elapsed record duration. Figure S1 assigns one vote to each trajectory. Quartiles use linear interpolation at ranks `1 + (N - 1) p`.

U prescribes 558.6 kN per main bolt. W45 and W225 prescribe 279.3 kN on six main bolts centred about 45° and 225°, respectively, and 651.7 kN on each of the other 18. Each of the 72 side bolts receives 290 kN. L and H denote low and high uniform main-bolt commands at 0.30 and 1.00 of the 931 kN reference preload. Suffixes 0 and 1 denote allowable elastic slip fractions of 0.005 and 0.001. These field names serve a different purpose from the action labels H, R and C in Table S1.

## Contact, section forces and stress

The reduced contact calculation in `intervention/protocol.json` uses tributary areas in square millimetres, a pressure envelope, a projected tangential drive and clipped slider states. The reduced histories reach opposite endpoints of magnitude 5. The two probe amplitudes are 0.5 and 3. The reduced pressure variants and the one-element solver benchmark test the contact approximation. The stored return fields permit direct checks of pressure and shear errors. `benchmark_abaqus.csv` contains the solver output consumed by the calculation.

The coupled calculations use `intervention/kk_protocol.json` and `intervention/rplus_protocol.json`. The two loading orders reach endpoints of magnitude 0.5 and return to zero. Two probes of amplitude 0.25 follow in the held branches. The retightening branch starts at the first return of AB. Six positive axial force targets act on bolts 03, 04, 05, 19, 20 and 21. The other 90 bolts retain their locked lengths. All lengths are locked before the subsequent probe.

Each `intervention/kk_pair/*_fields.npz` file uses the frame order in its companion frame table. The beam and weld key files identify the material locations. The contact node IDs match `intervention/patch_geometry.csv`.

| Array | Meaning |
|---|---|
| `beam` | One row per section in each frame. The first three components are local section forces in N. The last three are local section moments in N mm. |
| `contact` | Each of 5,358 surface nodes has pressure and two shear stresses in MPa, opening and two slips in mm, three tangential force components in N and three normal force components in N. Missing opening values remain unavailable. |
| `weld` | Each of 1,396 stations has two local in-plane normal stress components and one shear stress component in MPa. |

At a bolt section of radius r, the stress is `SF1 / A + SM1 sin(theta) / Z - SM2 cos(theta) / Z`, with `A = pi r²` and `Z = pi r³ / 4`. The effective radii are 21.653 mm for main bolts and 12.095 mm for side bolts. Material angles run from −180° to 177.5° in 2.5° increments. The fixed-normal weld calculation uses zero rotation. The sector calculation projects the in-plane tensor in 49 directions from −60° to 60° in 2.5° increments. The DNV calculations use the station thickness in `intervention/kk_pair/sn/weld_stations.csv` and the factor `max(1, t / 25)^0.2` with t in mm. The finite-record rainflow kernel retains residual half cycles. The characteristic curves, thresholds and slopes for this calculation are in `intervention/kk_pair/sn/curves.json`.

## Registered damage fields

The 30 gzip-compressed decimal tables in `primary_tables` provide an independent read path for the numerical checks. `competition/data/source.csv` identifies the three tables for each channel. `competition/data/binary.csv` gives its row count and hashes. Each `.keys.gz` file contains one JSON key per line. Each matching `.bin` file stores seven columns of dimensionless damage per specified block in the order U, W45, W225, L0, L1, H0 and H1. The ten channels contain 555,120 rows and 3,885,840 rates. Several channels evaluate different resistance definitions at the same material locations.

The arrays use little-endian binary64 in MATLAB column order. The following Python example reads the W3 main-bolt rates from the assembled working directory.

```python
import gzip
import json
from pathlib import Path
import numpy as np

directory = Path("competition/data")
rates = np.fromfile(directory / "main_W3.bin", dtype="<f8").reshape((-1, 7), order="F")
with gzip.open(directory / "main_W3.keys.gz", "rt", encoding="utf8") as source:
    keys = [json.loads(line) for line in source]
assert rates.shape == (len(keys), 7) == (34560, 7)
```

The files in `intervention/kk_pair/sn` use the same key order after applying their zero-based little-endian signed int32 permutations in `*_old_to_native_i32.bin`. Each permutation maps a registered row to its native point index. Eight channels cover the three bolt resistance curves for each bolt population and the two DNV weld measures. The IIW weld fields enter the field-pair screen only.

| Array suffix | Columns in storage order |
|---|---|
| `_damage_f64.bin` | Held probe, retightened probe, adjustment alone, adjustment joined to the first retightened probe, two consecutive probes from the held trajectory |
| `_stream_f64.bin` | Cumulative damage after adjustment joined to one, two, three and four copies of the retightened waveform, followed by one held probe, two copies of the held waveform and two consecutive probes from the held trajectory |

## Decisions and interpretation

The field screen in `results/decision.csv` contains 20,160 rows marked `grid` and 64 separate comparisons at fixed absolute exposure. The 15 ordered field pairs, resistance choices, prior exposures, radii and numerical settings are in `competition/config.json`. The exposure x equals the largest accumulated prior damage among the participating points. Each main bolt has one angular shift for its ten sections. Independent shifts permit different rotations across bolts. The coupled comparison assigns a common shift. Side-bolt and weld locations remain registered.

The columns `lower` and `upper` maximise the guaranteed and attainable horizon ratio separately over 24 clearance choices. The strict decision threshold is 1.10 with a numerical guard of 10⁻¹² for discrete comparisons. A status of 1 denotes guaranteed success, 0 denotes a decision that depends on registration, and −1 denotes an upper bound below or at the guarded threshold. The group masks assign 1 to main bolts, 2 to side bolts and 4 to weld toes. Ties at the relative tolerance of 10⁻⁹ share a mask. Controlled group omissions retain all other inputs.

In Table S1, H holds the attained lengths, R retightens six existing bolts and C clears the prior damage on main bolt 04 before applying the same adjustment and first probe as R. The intervention must be reached with a surviving prior history. A crossing in the initial operation and first probe is recorded as `prefix_crossing`. A blank ratio lacks an admissible comparison. In particular, C divided by H can remain defined when R cannot sustain its first record. The 42 conditions comprise 12 specified comparisons and 30 exploratory near-limit comparisons. All three ratios are defined together in 38 conditions.

Table S2 summarises the nonempty strict intervals in `analysis/writing/Exposure_windows.csv`. Its JSON companion records direct boundary checks. The complete results include all 12 combinations of bolt curve, DNV weld measure and counting rule. The finite-record calculation uses a one-probe prefix. Continuous replay uses a two-probe prefix and the subsequent increment in cumulative damage. Both interval endpoints are excluded. The rate-change columns give `(endpoint / 44528 - 1) × 10⁶` in parts per million at fixed prior exposure.

Table S3 groups the 20,736 reports in `results/sensor_budget.csv` by six field pairs. Each pair combines eight exposures, three angular half-widths and 144 centres. The target is fixed before testing the report. `minSensors` is the least number of observed main bolts that certify the strict threshold. Zero means the criterion holds without observations. A value of −1 means that even full observation fails. `bestOne` allows zero or one observed bolt. The counts describe the enumerated reports and carry no frequency weights.


## Comparisons at fixed probe amplitude

The 54 rows in `analysis/writing/Net_horizons.csv` cover 42 conditions in Table S1 and 12 additional comparisons at 44,530 and 44,531 prior blocks. The columns held, adjusted, adjusted_clear and held_clear denote unchanged preload with retained damage, retightening with retained damage, virtual renewal of bolt 04 before retightening and virtual renewal at unchanged preload. Both renewal histories clear only prior damage. The key columns identify the governing bolt or weld, section or station, and direction. The 54 rows form a single set. Adding the 42 rows in Table S1 would count those conditions twice. A prefix crossing makes ratios involving that branch undefined. The other comparisons retain their own survival domains.

The file `analysis/writing/Net_windows.csv` covers five comparisons for each of three bolt curves and two weld assessments. Each row specifies the joint survival endpoint for that pair, the strict gain interval above 10% and the admissible integer count. A blank gain interval and zero width indicate that no exposure exceeded the threshold. The upper limit for a surviving initial probe can be slightly earlier than the prior limit at full precision.

## Comparisons across reference actions

For Table 4, H holds the attained bolt lengths, R retightens six bolts, V clears the prior damage on main bolt 04 at unchanged lengths and C combines this clearance with the adjustment in R. All four actions require survival up to intervention. They share the same subsequent load probe. For finite counting, charge the initial record once and use the damage of the isolated subsequent probe as the repeat increment. For continuous replay, charge the first two probes together with any adjustment. Use the difference between cumulative records for three and two probes for R and C, and between two and one for H and V. The checks in `intervention/kk_pair/sn/held_increments.csv` compare successive increments through the fourth held probe.

In `analysis/writing/Common_bounds.csv`, the reference sets V, HR and HRV compare C with V, the longer of H and R, and the longest of H, R and V, respectively. Each comparison ends at the first loss of survival among the required actions. The endpoint is excluded. The 36 rows combine three reference sets with twelve choices of bolt curve, weld measure and counting rule. The supremum includes the limiting ratio at the excluded endpoint. The column `attained` distinguishes a maximum from a limit. The integer comparison tests the adjacent admissible whole blocks, with the smallest maximising exposure reported for a tie.

Each row of `analysis/writing/Common_segments.csv` gives an interval in prior blocks. The columns identify the binding reference and the active material points inside that interval. End values follow the continuous extension of the two horizons. For the W3 comparison against HR, the first internal boundary is the change of governing point in R and the second is the equality of H and R. The last boundary is the survival endpoint of R. The final column of Table 4 is the excess of the maximum ratio over one in parts per million. Use full precision when locating the two closely spaced internal boundaries.

## Measurement coverage

In `results/reading_locations.csv`, a row fixes the field pair, prior exposure and report half-width. Each bolt column counts how many of the 144 equally spaced report centres certify a gain above 10% with that location alone. Counts include reports that already qualify without a reading. The selected location maximises the count for the row, with ties assigned first to the target and then to the smallest index. The reportWise column counts the union across locations and allows the location to depend on the report centre. The fixedLocation column uses one choice for all centres in a row. These counts describe grid coverage. No probability distribution is assigned to the report centre.


## Mapping the calculations to the paper

The four action columns refer to a common prehistory. A virtual renewal removes prior damage from bolt 04 and keeps the future stress history of the corresponding action. The ratio `adjusted_clear_over_held_clear` isolates the increment from retightening with renewal already applied. For an incremental gain in percent, subtract one from the unrounded ratio and multiply by 100. The admissible interval for a ratio is the intersection of the survival domains of its two branches.

For a single location across all groups, sum each of the 24 bolt columns down the 144 rows before taking the maximum. Bolts 03, 04 and 21 cover 3,884, 3,072 and 2,214 reports, respectively. Each of the other 21 locations covers 1,296. These sums weight every report equally.

The prior field alone selects bolt 04 for W225 and bolt 03 for L0 and L1. The respective counts are 2,208, 1,743 and 1,709. To check this choice, compare each selected entry against the maximum across that row. The sum of the row maxima is `fixedLocation` summed over groups. It allows the choice to vary by group while fixing the location across all 144 report centres within each group. The prior field rule matches each row maximum, including 59 ties across all locations. For a report-dependent choice, sum `reportWise` over groups. A report that already meets the criterion without measuring a bolt contributes to all four comparisons.

`Data_catalog/Inputs.csv` and `Data_catalog/Derived.csv` separate the inputs to this calculation from the results it generates. The classification uses the computational role of each file. Stored finite element fields are simulated responses, even when they serve as inputs. Of the 117 numerical fingerprints in `Code/SHA256.txt`, the full calculation checks 100 on entry and all 117 after reconstructing the remaining 17 files. The Python verification route checks all 117 on entry. The two data catalogues also cover auxiliary inputs, scientific configuration, detailed results and numerical display tables.
