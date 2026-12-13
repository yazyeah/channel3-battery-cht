# Reproducing the results

## Read the released data

~~~text
git clone https://github.com/yazyeah/channel3-battery-cht.git
cd channel3-battery-cht
python verify.py
~~~

The verification command uses Python 3.11 or later and its standard library. It does not launch a solver. It checks the numerical tables against the field data in the atlas. To serve the atlas locally, run the following command from this directory and visit [the local site](http://127.0.0.1:8713/).

~~~text
python -m http.server --bind 127.0.0.1 --directory docs 8713
~~~

The [online atlas](https://yazyeah.github.io/channel3-battery-cht/) requests only the arrays used by the selected view. The unmodified Fluent images are available in [docs/fluent](docs/fluent). The single-file offline edition can also be reconstructed without a solver.

~~~text
python standalone.py
~~~

## Rebuild the field integrals without Fluent

Use the Python dependencies in [requirements.txt](requirements.txt) from the project root. A compact set of [released temperatures and heat fluxes](data/field_integrals) and [discharge faces](data/sensitivity/outlet_faces.csv.gz) is sufficient for this analysis.

~~~text
python src/field_integrals.py --published
~~~

The program writes the passage powers, changes at the six sheet feet, volume percentiles and threshold fractions to `results/field_integrals`. It also renders three figures in PDF, SVG and PNG under `report/figures`. The released data remain unchanged. The numerical outputs can be compared with the corresponding tables in `data/field_integrals`. Font availability and the graphics backend can affect image bytes.

To repeat the extraction after the full solver workflow, complete the outlet, sheet interface and design analyses first. Run the same command without `--published`. It reads the mapped control volumes and the surface exports, tests geometric weights against native volumes, and writes the compact inputs together with the derived tables.

## Interactive geometry and model checks

Four Node.js checks measure the display solids, reconstruct the liquid and metal mesh at 43 planes, integrate finite measurement areas over 11,776 exposed faces and test the reduced-order thickness model.

```shell
node viewer/check_assembly.cjs
node viewer/check_plate.cjs
node viewer/check_sampling.cjs
node viewer/check_gauges.cjs
```

Open **Channel3_Atlas.html** in a current browser. The static website's index alone cannot read sibling arrays through a file URL. The standalone edition embeds those data.

## Recompute the cell field without Fluent

For a direct calculation with the published contact boundary, install the Python dependencies below and run the following commands. They use the original face temperatures and the cell grid. The first command also compares the reconstructed temperatures to all 107,712 released control volumes. The other two use Node.js and Python to test 33 sets of contact conditions.

~~~powershell
.\.venv\Scripts\python.exe src/spreading.py --released
node viewer/check_base.cjs
.\.venv\Scripts\python.exe src/base_study.py --released --verify
~~~

Each of the completed three-dimensional spreader designs can also be evaluated without Ansys. The next command reconstructs the temperatures of the cells and sheets using the given contact temperatures. It compares every control volume in every section, each cell's minimum, mean, maximum and contact heat, and each face's basal heat rate with the distributed tables.

~~~powershell
.\.venv\Scripts\python.exe src/layer_check.py --released
~~~

These runs use the prescribed contact temperature. A different inlet condition, plate or coolant requires a new conjugate solution.

## Generate a fresh mesh

The recorded environment used Windows 11, 64-bit CPython 3.12.10 and Ansys Fluent 2025 R2 in double precision. Use a local checkout in a short directory without quotation marks. The numerical grid is constructed analytically. The installation of Ansys is needed for solver runs and native rendering only.

~~~powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe prepare.py coarse medium fine
~~~

These steps compare the three new Fluent mesh files against SHA-256 digests in [data/meshes.json](data/meshes.json). The mesh also has a NumPy connectivity file and a JSON record of physical stations. Do not regenerate an existing mesh with different settings beneath an old solution.

## Solve the reference case

The launch utility reads the Ansys installation root from the standard environment variable **AWP_ROOT252**. It uses Fluent's embedded Python settings interface, tied to 25.2. The mesh and result checks use the external Python environment. Keep the two environments separate.

~~~powershell
.\.venv\Scripts\python.exe src/sequence.py plans/baseline.json
.\.venv\Scripts\python.exe src/process_results.py --plan plans/baseline.json
.\.venv\Scripts\python.exe src/stability.py
.\.venv\Scripts\python.exe src/refinement.py sst a
.\.venv\Scripts\python.exe src/refinement.py sst b
.\.venv\Scripts\python.exe src/outflow.py sst_fine
~~~

The baseline plan runs the three mesh levels twice in independent single-session launches. Each solve uses four processes and writes under **work**. A completed directory is protected against accidental reuse. Keep the solution folders and the geometry files from the same checkout. The full study takes hours and several gigabytes. To run only the principal fine-grid case in another clean checkout, substitute the following commands for the full baseline and refinement commands.

~~~powershell
.\.venv\Scripts\python.exe prepare.py fine
.\.venv\Scripts\python.exe src/run.py sst_fine_a --mesh fine --worker solve
.\.venv\Scripts\python.exe src/process_results.py sst_fine_a
~~~

In Fluent, read the case and its matching data from the same run. The reference settings, convergence criteria and interpretation of the computed fields are in [METHODS.md](METHODS.md). Use [data/reference/summary.json](data/reference/summary.json) to compare values. Floating-point reductions and graphics drivers can vary across machines. Compare engineering measures and residuals before considering local extremes.

## Export the images and build the atlas

After the full reference plan, the following commands build section plots and native images. They require Times New Roman and an OpenGL graphics context. The first command generates machine-specific paths from this checkout's absolute location.

~~~powershell
.\.venv\Scripts\python.exe src/scene_plans.py
.\.venv\Scripts\python.exe src/sequence.py work/reference_images.json
.\.venv\Scripts\python.exe src/reload_check.py native_fine_a native_fine_b
.\.venv\Scripts\python.exe src/native_qa.py native_fine_a native_fine_b
.\.venv\Scripts\python.exe src/native_plates.py native_fine_a report/native
.\.venv\Scripts\python.exe src/plates.py all sst_fine_a
.\.venv\Scripts\python.exe src/maps.py sst_fine_a
.\.venv\Scripts\python.exe src/balance_plot.py sst_fine_a
.\.venv\Scripts\python.exe src/parametric.py --stl
.\.venv\Scripts\python.exe src/solid_views.py
.\.venv\Scripts\python.exe src/volumes.py sst_fine_a report/figures 1.2
.\.venv\Scripts\python.exe src/internal_flow.py sst_coarse sst_medium sst_fine
.\.venv\Scripts\python.exe src/reversal_views.py
.\.venv\Scripts\python.exe src/atlas_data.py
node viewer/check_plate.cjs a
node viewer/check_plate.cjs b
.\.venv\Scripts\python.exe src/plate_cuts.py
~~~

The atlas exporter compares the two solutions' payloads and writes **review/Atlas.html** and **review/site**. If an inter-machine or graphics-driver difference prevents a byte match, inspect the comparison tables and use the released static assets for viewing. The parametric CAD builder creates two independent solid constructions of the plate and liquid domains. It compares STEP solids by Boolean intersection, writes the neutral models under **work/rebuilt**, and exports the two context surfaces used in the three-dimensional plots under **work/cad/display**. These surfaces provide visual context only. They are constructed from the analytic plate in a fresh Gmsh session even if an equivalent external STEP file is present. The numerical fields use the separate Fluent mesh. Rendering a new cover is optional and separate from the physical post-processing. After the CAD step, use Blender 4.5.3 with Python 3.11 for the illustration.

~~~powershell
py -3.11 -m venv .render
.\.render\Scripts\python.exe -m pip install bpy==4.5.3 numpy==1.26.4
.\.render\Scripts\python.exe viewer/cover.py --name alternate
~~~

The rotatable assembly is a separate orthographic drawing. Its surfaces come from the same analytic centreline as the swept meshes. The sectional face triangles and the portal edges are stored together. After installing the Python dependencies, check the included display geometry and the volumes of the JavaScript solids with the two commands below.

```sh
python src/assembly_web.py --check
node viewer/check_assembly.cjs
```

The checked-in cover provides geometry context only. A different tessellation or render device can change its pixels without changing any field.

## Laminar comparison and placement screen

The laminar plan uses the same geometries and boundary conditions as the SST reference at each grid size. Complete the reference workflow above to compare the local fields at matching resolution. The volume comparison uses the finest grid.

~~~powershell
.\.venv\Scripts\python.exe src/sequence.py plans/laminar.json
.\.venv\Scripts\python.exe src/process_results.py --plan plans/laminar.json
.\.venv\Scripts\python.exe src/closure.py
.\.venv\Scripts\python.exe src/design.py
.\.venv\Scripts\python.exe src/recheck_screen.py
.\.venv\Scripts\python.exe src/count_screen.py
~~~

The final three commands solve width-averaged conduction problems. They need no Fluent licence. A separate comparison of prescribed gap positions in three dimensions uses the same initial and boundary conditions as the reference. The scalar objective in the screen is maximum cell temperature for a fixed amount of aluminium.

## Reconstruct the spatial analyses

After creating the full reference solution and the local atlas, use the following sequence to regenerate the competing elbow maxima, clipped plate balances, isothermal-base comparison and hot-volume figures. The last command uses Node.js 20 or later to compare the face geometry of the interactive cutaway to the control volumes.

~~~powershell
.\.venv\Scripts\python.exe src/turns.py
.\.venv\Scripts\python.exe src/plate_balance.py
.\.venv\Scripts\python.exe src/ideal.py
.\.venv\Scripts\python.exe src/ideal_maps.py
.\.venv\Scripts\python.exe src/hot_volume.py
.\.venv\Scripts\python.exe src/regions.py
node viewer/check_interior.cjs
~~~

The ideal-base comparison uses both cosine modes and an independently discretised finite-volume operator. The clipping procedure integrates a constant flux on the portion of each polygon lying upstream of the x cut. The region selector uses the centre temperature and the exact volume of every retained grid element.

The following commands replace the released contact data with temperatures extracted from the new local solutions and update the web application. Regenerate the viewer only after the complete reference workflow.

~~~powershell
.\.venv\Scripts\python.exe src/spreading.py
.\.venv\Scripts\python.exe src/spreading_maps.py
.\.venv\Scripts\python.exe src/base_study.py
node viewer/check_base.cjs
.\.venv\Scripts\python.exe src/base_study.py --verify
.\.venv\Scripts\python.exe src/web_atlas.py
~~~

## Repeat the design study

The optional sheet study uses the original liquid passages. Films of solid aluminium occupy selected gaps. A gap number denotes the cell immediately preceding it in increasing x. As the stack lengthens, the two end margins decrease equally.

The browser solves the width-averaged problem locally. To rebuild all 1,486 records after the three conduction commands above, run the first three commands below. The last two, which require Node.js, are optional and compare the browser temperatures with the two Python methods.

~~~powershell
.\.venv\Scripts\python.exe src/thickness.py
.\.venv\Scripts\python.exe src/appendix_plots.py
.\.venv\Scripts\python.exe src/study_data.py
node viewer/validate.cjs
.\.venv\Scripts\python.exe src/study_data.py --verify
~~~

After the complete three-grid reference plan, use this sequence to generate each additional mesh, run the coupled designs, and rebuild the selected y sections. The supplied [case list](plans/design.json) contains only the designs in the published comparison. The mesh names, checksums and thicknesses are given in the [mesh records](data/design/meshes.json). A fresh mesh needs no imported geometry.

~~~powershell
.\.venv\Scripts\python.exe prepare.py --design
.\.venv\Scripts\python.exe src/sequence.py plans/design.json
.\.venv\Scripts\python.exe src/process_results.py --plan plans/design.json
.\.venv\Scripts\python.exe src/variant_fields.py
$cases = Import-Csv data/design/solutions.csv
foreach ($case in $cases) {
    .\.venv\Scripts\python.exe src/layer_check.py $case.study
    if ($LASTEXITCODE -ne 0) { throw "Solid conduction failed" }
    if ($case.gaps) {
        .\.venv\Scripts\python.exe src/footprint.py $case.study
        if ($LASTEXITCODE -ne 0) { throw "Sheet balance failed" }
    }
}
.\.venv\Scripts\python.exe src/exchange_maps.py
~~~

The files under **viewer** store the placement rankings and sections shipped with this release. The section exporter replaces the section file and writes both independent three-dimensional arrays under **work/atlas**. Repack the atlas data after changing the set of designs. This includes all temperatures across the width of each stack.

~~~powershell
.\.venv\Scripts\python.exe src/atlas_data.py
~~~

The following example constructs the modified CAD independently in STEP format. The numeric inputs are millimetres. Supply a single width for all selected gaps, or a list containing one width per gap.

~~~powershell
.\.venv\Scripts\python.exe src/parametric.py --tag alternating1 --gaps 1 3 5 7 9 11 --mm 1
~~~

## Repeat the fixed-mass search

Use the plate traces supplied with this release to repeat both resolutions. The first two commands select a single CPU thread for the numerical libraries. No Fluent installation is needed. The results directory is local to the checkout. The quick browser test samples the trade-off points and selected additional cases. The complete test solves every fine-grid allocation.

~~~powershell
$env:OPENBLAS_NUM_THREADS = '1'
$env:OMP_NUM_THREADS = '1'
$gauges = Get-ChildItem data/design -Filter 'boundary_tailored?.csv'
foreach ($file in $gauges) {
    $mm = [int]($file.BaseName.Substring($file.BaseName.Length-1))
    .\.venv\Scripts\python.exe src/graded_design.py --released --nominal $mm
    if ($LASTEXITCODE -ne 0) { throw "Allocation study failed" }
    .\.venv\Scripts\python.exe src/gauge_data.py $mm
    if ($LASTEXITCODE -ne 0) { throw "Allocation export failed" }
}
node viewer/check_gauges.cjs
node viewer/check_gauges.cjs --all
~~~

To use a locally solved plate, complete the coupled design plan and omit **--released** above. Then repeat the atlas export and build. The browser table is keyed by the six thicknesses, so it contains only unique fixed-mass allocations. The coupled temperature sections remain a separate dataset.

To repeat the one-step sensitivity analysis at both masses, run these commands from the repository root. It enumerates the perturbations in two ways and compares the optimal responses with the supplied tables. The diagrams require a working plotting environment. The numerical results are in **results/screen**.

~~~powershell
.\.venv\Scripts\python.exe src/tolerance.py --released --output review/transfer
.\.venv\Scripts\python.exe src/allocation_maps.py --source public --coupled --output review/transfer
~~~


## Grid differences on the outlet planes

With just the [outlet face data](data/sensitivity/outlet_faces.csv.gz), reconstruct all three common apertures, the velocity and temperature changes and the [profile table](data/sensitivity/profile_rms.csv). The comparison uses the intersection of the three faceted perimeters so that no values are extrapolated beyond the wall.

~~~powershell
.\.venv\Scripts\python.exe src/port_projection.py --released
~~~

After processing the six SST and laminar cases at the three grid sizes, omit `--released` to read the case and data pairs directly.

~~~powershell
.\.venv\Scripts\python.exe src/port_projection.py
~~~

## Simultaneous improvement at fixed mass

Use both resolutions of the released candidate tables. This command selects the design with the largest minimum fraction of the available peak and spread reductions. It compares the full search with a second calculation on the nondominated allocations.

~~~powershell
.\.venv\Scripts\python.exe src/joint_design.py --released
~~~

## Rank the layouts across all grids

The first command computes the three-objective rankings from the published grid records and from the twelve cell temperatures for each case. The second uses locally extracted results after creating the design sections. The set of layouts is the intersection across all three grids. The [decision record](data/design/grid_decisions.json) lists all three memberships and the designs that dominate a given layout on every grid.

~~~powershell
.\.venv\Scripts\python.exe src/decision.py --released
.\.venv\Scripts\python.exe src/decision.py
~~~

## Compare the same material after redistributing aluminium

The fixed-mass search above exports the trade-off curves and the [coupled sections](figures/coupled_changes.png) from the released fields. The latter compare the same column within each cell and each sheet, since the global positions shift when metal moves between gaps. To replace the released fields with local coarse solutions, extract the sections and use both sets of independent runs.

~~~powershell
.\.venv\Scripts\python.exe src/variant_fields.py
.\.venv\Scripts\python.exe src/allocation_maps.py --coupled
.\.venv\Scripts\python.exe src/allocation_maps.py --source check --coupled --output review/transfer
~~~

## Redistribute the sheet thicknesses

Use the [local-coordinate differences](data/design/response_medium.csv) to compare each of the twelve cells in the same material coordinates. The published calculation uses the full medium-grid array. After running both three-dimensional solutions and extracting the solid fields, the second command performs the calculation from those local files.

~~~powershell
.\.venv\Scripts\python.exe src/design_response.py --grid medium --released
.\.venv\Scripts\python.exe src/design_response.py --grid medium
~~~

## Compare the twelve cells

The [cell-by-cell table](data/design/cell_offsets.csv) gives the mean and maximum temperatures and deviations from the corresponding average for that layout. Reconstruct the map from the released cell data and the full temperature arrays with the first command. The second uses local paired solutions and rebuilt sections.

~~~powershell
.\.venv\Scripts\python.exe src/choice_maps.py --released
.\.venv\Scripts\python.exe src/choice_maps.py
~~~

## Reconstruct temperatures over a finite area

The [face temperatures](data/thermometry/faces.json) are piecewise constant on the exterior of the cells. Rows increase in the second in-plane coordinate and columns in the first, using the remaining axes in x, y, z order. The [area means and patch centres](data/thermometry/locations.csv) use millimetres and kelvin. The first command rebuilds the map from these tables. The second reads both local reference solutions.

~~~powershell
.\.venv\Scripts\python.exe src/aperture.py --released
.\.venv\Scripts\python.exe src/aperture.py
~~~

## Rebuild the operating comparisons

The [operating data](data/conditions/results.csv) include the corresponding reference on the same grid. Recompute the station and interface values from the tables alone with the first command.

~~~powershell
.\.venv\Scripts\python.exe src/operating.py --released
~~~

The full sequence below requires the original coarse solution and the coarse sheet designs from the preceding sections. It recomputes each operating point from a separate initialisation. The footprint comparison uses the stack side of every interface.

~~~powershell
.\.venv\Scripts\python.exe src/sequence.py plans/loads.json
.\.venv\Scripts\python.exe src/process_results.py --plan plans/loads.json
.\.venv\Scripts\python.exe src/layer_check.py low_coarse high_coarse ambient_coarse ratio_coarse
.\.venv\Scripts\python.exe src/boundary_maps.py speed
~~~

~~~powershell
.\.venv\Scripts\python.exe src/sequence.py plans/port_direction.json
.\.venv\Scripts\python.exe src/process_results.py --plan plans/port_direction.json
.\.venv\Scripts\python.exe src/layer_check.py inner_coarse counter_coarse outer_coarse reverse_coarse
.\.venv\Scripts\python.exe src/boundary_maps.py direction
~~~

~~~powershell
.\.venv\Scripts\python.exe src/sequence.py plans/contact.json
.\.venv\Scripts\python.exe src/process_results.py --plan plans/contact.json
.\.venv\Scripts\python.exe src/layer_check.py foot_coarse_even foot_coarse_thick4
.\.venv\Scripts\python.exe src/footprint.py foot_coarse_even
.\.venv\Scripts\python.exe src/footprint.py foot_coarse_thick4
.\.venv\Scripts\python.exe src/boundary_maps.py contact
~~~

~~~powershell
.\.venv\Scripts\python.exe src/operating.py
~~~

## Regenerate the additional Fluent views

Complete the laminar comparison, reference and design runs before exporting the corresponding images. The public gallery uses the raw Fluent PNGs. The plate exporter retains the contour colours and replaces the legend lettering for print. Parameters for each cut and camera are stored with the analysis code. The file paths are constructed from the local checkout.

~~~powershell
.\.venv\Scripts\python.exe src/scene_plans.py
.\.venv\Scripts\python.exe src/sequence.py work/fine_details.json
.\.venv\Scripts\python.exe src/native_qa.py native_detail_a native_detail_b
.\.venv\Scripts\python.exe src/native_plates.py native_detail_a report/native --prefix detail-
.\.venv\Scripts\python.exe src/native_qa.py native_lam_a native_lam_b
.\.venv\Scripts\python.exe src/native_plates.py native_lam_a report/native --prefix lam-
.\.venv\Scripts\python.exe src/sequence.py work/layout_images.json
.\.venv\Scripts\python.exe src/native_qa.py native_layout_bank_a native_layout_bank_b
.\.venv\Scripts\python.exe src/native_plates.py native_layout_bank_a report/native --prefix layout_bank-
.\.venv\Scripts\python.exe src/native_qa.py native_layout_near_a native_layout_near_b
.\.venv\Scripts\python.exe src/native_plates.py native_layout_near_a report/native --prefix layout_near-
.\.venv\Scripts\python.exe src/native_qa.py native_layout_even_a native_layout_even_b
.\.venv\Scripts\python.exe src/native_plates.py native_layout_even_a report/native --prefix layout_even-
.\.venv\Scripts\python.exe src/sequence.py work/sheet_images.json
.\.venv\Scripts\python.exe src/reload_check.py native_even_a native_even_b
.\.venv\Scripts\python.exe src/native_qa.py native_even_a native_even_b
.\.venv\Scripts\python.exe src/native_plates.py native_even_a report/native --prefix even-
.\.venv\Scripts\python.exe src/sequence.py work/heavy_images.json
.\.venv\Scripts\python.exe src/reload_check.py native_thick_a native_thick_b
.\.venv\Scripts\python.exe src/native_qa.py native_thick_a native_thick_b
.\.venv\Scripts\python.exe src/native_plates.py native_thick_a report/native --prefix thick-
.\.venv\Scripts\python.exe src/sequence.py work/eight_images.json
.\.venv\Scripts\python.exe src/reload_check.py native_eight_a native_eight_b
.\.venv\Scripts\python.exe src/native_qa.py native_eight_a native_eight_b
.\.venv\Scripts\python.exe src/native_plates.py native_eight_a report/native --prefix eight-
~~~

## Reconstruct the three-dimensional spreader views

Run these commands after extracting the matching fields. The equal-thickness layouts use the fine grids. The six-sheet joint design with a total thickness of 24 mm uses the medium grid.

~~~powershell
.\.venv\Scripts\python.exe src/volumes.py fin_fine_even_a report/figures 1.2 stack,pairs
.\.venv\Scripts\python.exe src/volumes.py fin_fine_thick4_a report/figures 1.2 stack,pairs
.\.venv\Scripts\python.exe src/volumes.py fin_fine_eight_a report/figures 1.2 stack,pairs
.\.venv\Scripts\python.exe src/volumes.py fin_medium_joint4_a report/figures 1.2 stack,pairs
~~~

The matched-position analysis also works without Fluent. The first command reads the distributed fields. Use the second only after generating both modified and original fine-grid results locally.

~~~powershell
.\.venv\Scripts\python.exe src/redistribution.py --released
.\.venv\Scripts\python.exe src/redistribution.py
~~~

## Package the local results

Rebuild the gallery, packed fields and offline HTML after completing the steps for all included studies. A new Fluent run may differ slightly in the final decimal places. The SHA-256 list identifies the distributed release.

~~~powershell
.\.venv\Scripts\python.exe src/atlas_data.py
~~~

