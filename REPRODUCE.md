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

Open **Channel3_Atlas.html** in a current browser. The static website's index alone cannot read sibling arrays through a file URL. The standalone edition embeds those data.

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
.\.venv\Scripts\python.exe src/volumes.py sst_fine_a report/figures 1.2
.\.venv\Scripts\python.exe src/atlas_data.py
~~~

The atlas exporter compares the two solutions' payloads and writes **review/Atlas.html** and **review/site**. If an inter-machine or graphics-driver difference prevents a byte match, inspect the comparison tables and use the released static assets for viewing. The checked-in cover provides context only. Its optional rendering source uses Blender 4.5.3 with Python 3.11 and a sectioned CAD surface from the supplied geometry. Recreating the cover is independent of the computational workflow.

## Laminar comparison and placement screen

The laminar model uses the same mesh as the reference. Use the full reference workflow above before comparing their local fields.

~~~powershell
.\.venv\Scripts\python.exe src/sequence.py plans/laminar.json
.\.venv\Scripts\python.exe src/process_results.py --plan plans/laminar.json
.\.venv\Scripts\python.exe src/closure.py
.\.venv\Scripts\python.exe src/design.py
.\.venv\Scripts\python.exe src/recheck_screen.py
.\.venv\Scripts\python.exe src/count_screen.py
~~~

The final three commands solve width-averaged conduction problems. They need no Fluent licence. A separate comparison of prescribed gap positions in three dimensions uses the same initial and boundary conditions as the reference. The scalar objective in the screen is maximum cell temperature for a fixed amount of aluminium.

