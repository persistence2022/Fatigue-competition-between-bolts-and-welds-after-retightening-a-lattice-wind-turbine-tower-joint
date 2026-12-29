# Fatigue damage competition between bolts and welds following retightening of lattice wind turbine tower joints

The comparison in Figures 4–9 starts at the same return state. One path keeps all pretension sections locked. The other retightens six bolts at the same external load. Clearing the prior damage of bolt 04 on each path gives two additional actions at unchanged stresses. A separate calculation screens virtual renewal across pairs of independently equilibrated preload fields under diagnostic bending, with no intervening adjustment. [Data definitions](Data_guide.md) specify the histories, variables, units and interpretation of each comparison. [Evidence index](Evidence.csv) maps the figures and tables to their numerical sources.

## Contents

- `Inputs` contains simulated section histories, the load spectrum, solver fields, model definitions, geometry, resistance curves and the published stud measurements used for comparison. The four consecutive `section_records.zip.part` files belong together. The entry point reconstructs the full archive in the working directory.
- `Derived` contains the unrounded analysis tables and their input-resolution diagnostics. The graphics programs use these tables and the original geometry and loading inputs.
- `Code` contains the numerical routines, the MATLAB graphics programs and the optional native solver reader.
- `Files.csv` contains relative paths, byte counts and SHA-256 digests of all other files. Preserve the stored line endings.

## Setup

Use a short local path on a 64-bit machine with room for the extracted fields and dense response grids. The reference environment uses Windows, Python 3.12, MATLAB R2024b and, for the optional finite element solution, Abaqus/Standard 2025. The solver output supplied in the archive is sufficient to reproduce all postprocessing without a solver licence. The `requirements.txt` file lists the Python packages for calculations. `requirements-figures.txt` adds the vector export utilities. Install them in a separate Python environment. MATLAB and the finite element solver use their own installations. Use a standard Python process with assertions enabled.

Run these commands from the folder containing this file.

~~~text
python -m pip install -r requirements.txt
python -B run_study.py --stage verify --work ../Checks
~~~

The verification command reads the archived fields and checks the manifest, range identities, fixed-point rainflow sums, survival bounds, reading counts, load balance, record inequalities, mixtures, continuation lives and instrumented stud data. It recomputes the tables in `Derived/comparisons`, including the angular sweep on bolt 04, the bounds on continuous exposure intervals, the fixed weld projections, the 342-record damage bounds, the weight permutations, the main-bolt comparison across an intervention, the conditional effect of orthogonal bending and the controls for zero prior damage, stress transfer and variable weights. This step also enumerates bounded short histories and locates the loss of separation for the positive bending allowance in DLC 2.4a. It uses Python alone. To repeat the full postprocessing, use a separate writable directory and set `MATLAB_EXECUTABLE` to the full path of MATLAB if it is absent from PATH.

~~~text
python -B run_study.py --stage all --work ../Calculation
~~~

The principal calculations are deterministic. Auxiliary numerical tests initialise their own random generators with fixed seeds in the supplied code. The default calculation calls MATLAB in batch mode. The Python entry point coordinates data checks, stress projection, angular bounding and loading comparisons. MATLAB calculates the registration and selection results. The full calculation reads the inputs and writes new numerical results to `../Calculation/Derived`. It retains intermediate grids in that workspace for reuse. The grids at 0.05° and 0.025° use much more space than the compressed input fields. A 30 GB workspace is recommended for postprocessing. Native output databases require additional storage. The reference calculation uses up to three MATLAB computational threads and one BLAS thread in each Python subprocess. Set `STUDY_FREE_MB` on Windows to defer memory-intensive stages until the physical and commit headroom both exceed the specified amount in MB.

## Reading the main comparisons

For Eq. (2), use the rows for a full charge in `Derived/comparisons/probe_balance.csv`. For Figure 6, the other rows vary the initial charge and `Derived/sensitivity/thread_joint.csv` varies the thread classes. For Figure 9, the scale in `Derived/comparisons/timing.csv` distinguishes a change of response at a fixed prior from a change of both histories. For Table 2, use `mesh_alignment.csv` to compare fixed counts with fixed fractions of prior life. For Eq. (7) and Figure 10(a), use the endpoint histories in `threshold_example.csv`. The maximum at each threshold is exact. Figure 10(b) plots the bound through one intervention, with numerical brackets in `screen_crossing.csv`. For Tables 4 and 5, use `record_caps.csv` and `allocation_extrema.csv` in `Derived/comparisons`. For Table S11 use `regional_bounds.csv`. For Table S12 combine `timing.csv` and `projected_actions.csv`. For Eq. (10) and Table S13, use `path_competition.csv` and `partial_mixture.csv`. For Table S14 use `bending_totals.csv` and `occurrence_intervals.csv`. The comparison at zero prior damage is in `zero_prior.csv`. The [data guide](Data_guide.md) gives the selections and rounding rules. The two bolt columns refer to upper bounds per fibre. The weld denominator is a lower bound for one station. The calculation uses no retightened full-record fit.

## Running stages separately

Use the same work directory across these stage calls with unchanged inputs and code. A signature covers the model definitions, histories, numerical programs and Python environment. Action and engineering stages also identify their own response fields. The collection step checks each recorded set of tables against its digest and checks that the MATLAB executable agrees across the two stages that use it. Figure exports read the supplied results separately. The input digests, curve settings, script, numerical environment and output digests also control reuse of the directional rate cache. Choose a fresh location for a new input set.

~~~text
python -B run_study.py --stage controls --work ../Study
python -B run_study.py --stage screen --work ../Study
python -B run_study.py --stage intervention --work ../Study
python -B run_study.py --stage engineering --work ../Study
python -B run_study.py --stage collect --work ../Study
~~~

| Stage | Operation |
|---|---|
| controls | Restore all 342 records, check the three sets of decimal rate tables, reconstruct the contact and loading-order controls and check the matched probes |
| screen | Project seven complete sectional histories, run the MATLAB grids and fixed-shift calculation, then independently evaluate the two finest angular grids in Python |
| intervention | Evaluate the four actions using the finite, replay and alternative counts, track changes of control, bound the angular and prior-data effects and assess the open endpoints where both reference actions survive |
| engineering | Prepare the paired load histories, assess the finite element fields and stress bounds, compare repeated histories and both measures of prior exposure, omit one DLC at a time for response transfer and calculate the strain thresholds |
| collect | Assemble the new tables and check the numerical relationships using the generated data |

For a Python-only comparison of registrations and reading counts, use `--stage screen --python-only`. Add `--primary-only` to stop after the 0.05° calculation. These partial routes omit some inputs to the collection stage. The full screen uses fixed 2.5° spacing between the report centres across every grid. The material spacing and admissible shift spacing are separate parameters. The complete screen also bounds the benefit of each bolt over continuous prior exposures, tests constructive examples and checks the exclusion inequalities with rational arithmetic.

## Quantitative graphics

Install the figure dependencies, make Times New Roman available to MATLAB and run the graphics stage with a fresh work directory. The vector utility reads times.ttf, timesi.ttf, timesbd.ttf and timesbi.ttf from the Windows Fonts folder. Set `STUDY_FONTS` to a different installation directory when necessary.

~~~text
python -m pip install -r requirements-figures.txt
python -B run_study.py --stage figures --work ../Artwork
~~~

The graphics stage produces EMF, PDF and SVG files for 42 quantitative figures in ../Artwork/Figures. The stage also saves MATLAB FIG files for 36 figures. These six commands draw Figures 6, 8, 9, 10, 12 and S27 directly from the numerical tables in Python.

~~~text
python -B Code/art/draw_balance.py ../WindowFigure
python -B Code/art/draw_windows.py ../WindowFigure
python -B Code/art/draw_timing.py ../WindowFigure
python -B Code/art/draw_uncertainty.py ../WindowFigure
python -B Code/art/draw_order.py ../WindowFigure
python -B Code/art/draw_support.py ../WindowFigure
~~~

To recalculate the action ratios, load comparisons and exposure intervals from the supplied fields and tables, use the following commands.

~~~text
python -B Code/comparisons/actions_and_exposure.py --results Derived --out ../Comparisons
python -B Code/comparisons/timing.py --results Derived --out ../Comparisons
python -B Code/comparisons/weld_directions.py --results Derived --timing ../Comparisons --out ../Comparisons
python -B Code/comparisons/record_bounds.py --results Derived --out ../Comparisons
python -B Code/comparisons/exposure_conditions.py --results Derived --out ../Comparisons
python -B Code/comparisons/record_order.py --results Derived --out ../Comparisons
python -B Code/comparisons/stress_channels.py --results Derived --out ../Comparisons
python -B Code/comparisons/path_competition.py --results Derived --out ../Comparisons
python -B Code/comparisons/orthogonal_bending.py --results Derived --out ../Comparisons
python -B Code/comparisons/intervention_checks.py --results Derived --out ../Comparisons
python -B Code/comparisons/fatigue_bounds.py --results Derived --out ../Comparisons
~~~

The full graphics stage writes the stress contributions and the bound used in Figure S24(f) to `../Artwork/Weld_response.csv`. The figure entry point reads `Derived` in the research package. To draw from a fresh calculation, compare the tables, then use those tables in a separate copy with the same directory structure. The editable Microsoft PowerPoint sources for Figures 1, 2 and S33 and the graphical abstract accompany the article separately.

## Optional structural calculations

To reconstruct the input decks from the compact package, use the following commands.

~~~text
python -B run_study.py --stage decks --work ../Joint
python -B native_fields.py --work ../Joint
~~~

The second command prints the job dependencies. Each call below solves one named job or extracts one result. Only the `solve` task launches a finite element calculation. An installation is also required for the output database reader in the `extract` task. Set `ABAQUS_COMMAND` to its launcher if the command `abaqus` is unavailable. Adjust the processor count, GPU setting and memory to the machine and licence.

~~~text
python -B native_fields.py --work ../Joint --job p225 --task solve --cpus 8 --gpus 1 --memory 12000
python -B native_fields.py --work ../Joint --job hold --task solve
python -B native_fields.py --work ../Joint --job hold --task extract
python -B native_fields.py --work ../Joint --job retighten --task solve
python -B native_fields.py --work ../Joint --job retighten --task extract
~~~

Use a short solver directory on a local drive with adequate disk space and retain the parent restart files. The force-controlled assembly, locking and permanent loading steps end at Step 4, increment 11. The AB return on the held path is Step 7, increment 4. The post-adjustment lock on the retightened path is Step 9, increment 1. Check these endpoints if an installation introduces a cutback. The local model uses N, mm and MPa. The nonlinear static steps preserve the contact state. The load multipliers encode prescribed equilibrium paths.

The 39 response jobs include a matched pair named `basisH` and `basisR`. The two paths start at the same equilibrated return in `hold`. Their probe coefficients come from member force and moment tables. The two `D4x` jobs test a separate window with high leverage in DLC 2.4c. The coefficient and leverage comparisons are calculated by the engineering stage.

The pair `D2pH` and `D2pR` applies the 17 synchronous pairs of DLC 2.4a three times. Both return transitions are solved under load. The `return_paths` and `continuation` calculations use the full sequence of accepted increments. The 39 response jobs exclude the common assembly `p225`. In addition to the jobs used in the comparisons, the deck builder writes intermediate files for the spatial discretisation. Follow the dependency list when selecting jobs.

The two `coupledD2` jobs reuse the input load pairs of DLC 2.4a with the equilibria of the modified mesh. The matched `slipD2H` and `slipD2R` pair uses those loads after assembly and intervention at half the elastic slip allowance on that mesh. Run the other jobs in the order printed by the job planner. Use full output precision. The output database reader checks section indices, weld geometry, duplicate contributions, contact nodes where present, precision and completion. It writes `response` arrays in the external work directory. To read an existing database, add `--database` followed by the folder containing the named ODB file. Run `--task compare` to read the extracted arrays again. The program reports absolute differences and differences divided point by point by the larger of one and the absolute reference value. An exact match is expected when reading the same database with the same extraction settings. A new solver run can follow a different equilibrium path. Compare the increment states and reaction balance before comparing small changes of range. Keep the supplied arrays intact.

The `coupledH` analysis writes a restart at the permanent load. The diagnostic branch `coupledPrior` and the loading path to intervention both start from this equilibrium on the modified mesh. The `slipH` analysis starts a separate assembly with the smaller elastic slip fraction. The seven stored diagnostic histories are inputs to the screening calculation. Each history scales prior damage. It is independent of the subsequent mechanical path to the return state. The assembly and local intervention decks regenerate the matched mechanical responses. The survival test in Section S7.4 covers one record after the diagnostic history. The cumulative comparison in Sections S10.7 and S10.8 counts the 342 records separately and combines their damage by occurrence weight.

To reconstruct the compact equilibrium table from new solver output, call `Code/models/iteration.py extract` with the folder containing the solver message and status files, a destination CSV and the response job names in the order printed by `native_fields.py`, omitting p225. Use a different destination from the supplied file. Equilibrium evaluations use the last iteration of each accepted increment. The model data include all load increments used for stress recovery.

## Dependencies and rights

The [stud comparison](Inputs/comparison/Attribution.md) carries its own attribution and redistribution terms. The dependencies are installed separately and retain their own licensing terms. NumPy, pandas, pypdf and ReportLab use BSD licences. See the [pypdfium2 notices](https://pypdfium2.readthedocs.io/en/stable/readme.html#licensing) for the included PDFium components. [PyMuPDF](https://pypi.org/project/PyMuPDF/) is available under the AGPL or a commercial agreement. Use MATLAB, Abaqus, Microsoft PowerPoint and system fonts under their respective licences.
