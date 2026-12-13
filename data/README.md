# Data dictionary

The [reference](reference) folder contains tabular data from the fine-grid, steady SST solution. The 50 graphics in the reference case use that same field. The [gallery catalogue](gallery.csv) links every archive entry to its configuration and reports the SHA-256 digest of the original PNG. The numbers stored in the tables carry more digits than the discretisation justifies for engineering interpretation.

| File | Content |
|:--|:--|
| [summary.json](reference/summary.json) | Counts and aggregate results for the stack, plate, liquid, exterior and contacts |
| [branches.csv](reference/branches.csv) | Port integrals, pressure drops and wall statistics for A, B and C |
| [stations.csv](reference/stations.csv) | 1,298 local cross-sections in order from each inlet, including the centreline distance and velocity moments |
| [bend.csv](reference/bend.csv) | Six marked cuts in B along the pair of remote turns |
| [Plate cuts](reference/plate_cuts.csv) | Geometric intersections of the liquid and metal grids with 43 coordinate planes. Columns give the number of cut elements, area and temperature statistics for each material present |
| [Internal planes](normal) | One row per internal face plane on the fine reference grid and one row per branch at peak flow reversal on the four grid and flow-model combinations |
| [outlets.csv](reference/outlets.csv) | Outward normal velocity and temperature on discharge faces |
| [outflow_moments.csv](reference/outflow_moments.csv) | Kinetic energy, loss coefficients and offsets of the mass-flow centroid |
| [cell_summary.csv](reference/cell_summary.csv) | Temperature and downward heat transfer for each physical cell |
| [exterior.csv](reference/exterior.csv) | Boundary temperatures and coordinates of maximum-temperature faces |
| [wall_stats.json](reference/wall_stats.json) | Wetted-wall statistics by passage |
| [base.csv](reference/base.csv) | Contact-face centres, temperature in K and power conducted into the plate in W. Each face has the same area |
| [base_layers.csv](sensitivity/base_layers.csv) | Effect of base non-uniformity at fixed mean. Original minus uniform-base temperatures on each horizontal layer |
| [footprints.csv](sensitivity/footprints.csv) | Temperature sensitivity at the reference peak to each of the twelve footprint temperatures |
| [regions.csv](reference/regions.csv) | Number, total volume, percentage and volume-weighted mean of cell control volumes above each temperature |
| [cell_regions.csv](reference/cell_regions.csv) | Volume above each indicated temperature as a percentage of the individual cell |
| [plate_sections.csv](reference/plate_sections.csv) | Port-side cumulative heat balance and axial conduction through x-normal plate sections |
| [turns.csv](sensitivity/turns.csv) | Speed maxima in the last elbow, outlet leg and full passage. Signed arc length is relative to the end of that elbow |
| [isothermal.csv](sensitivity/isothermal.csv) | Uniform-base analytical solutions. Top, sides and base powers are positive out of the stack |
| [residuals.csv](reference/residuals.csv) | Scaled iterative residuals |
| [views.csv](reference/views.csv) | Native image key, quantity, range, object, camera and pixel dimensions |
| [sst_grid.csv](sensitivity/sst_grid.csv) | Unequally spaced grid comparisons and absolute and relative grid indices |
| [closure.csv](sensitivity/closure.csv) | Signed local SST minus laminar differences in the liquid |
| [level2.csv](screen/level2.csv) | The 462 six-sheet layouts. A number denotes the gap after that physical cell |
| [counts_high.csv](screen/counts_high.csv) | A separate 24 mm total thickness screen covering six to eleven sheets |

## Conventions

- Coordinates, radii and arc lengths are recorded in mm. Other units are K, m/s, Pa, kg/s, W, W/m² and mW for hydraulic power unless a header indicates a different unit.
- Temperature means in volumes are volume weighted. Mixed temperatures at ports are weighted with mass flux. Static pressure drops are area means at the inlet minus those at the outlet.
- Heat uptake by the liquid is positive. Heat from solid surfaces to the surroundings is positive. The ambient term for the colder plate is negative.
- Cell indices ascend from the port end. The local normal in a liquid section points to the left looking downstream. The vertical axis follows the stack height.
- The entrance heat-flux and wall-shear maxima depend on resolution. Empty extrapolation cells indicate that the three measurements did not identify a positive order.

The [contact boundary](design/boundary) for each tabulated configuration lists all faces at the foot of the stack. Column **cell** is zero for a sheet and 1–12 for a cell. Heat is positive into the plate. The division into grid columns and cells follows the [displayed sections](../viewer/variants.json). The thermal field can be recovered for the entire stack by solving the two-material conduction equation on this grid.

The [sheet tables](design/sheets) resolve each gap separately. **left_in_W** and **right_in_W** are signed net powers into a sheet. **received_W** and **returned_W** integrate just the positive and negative magnitudes across both faces. **to_top_W** and **to_sides_W** are positive out to air, and **to_plate_W** is positive down through the foot. The last heat balance uses the sum of all five signed terms, with received and returned power provided as a decomposition.

## Interactive arrays

[The atlas](../docs/index.html) carries metadata for the field files and the original PNGs. Values under **docs/fields** are gzip-compressed, little-endian float64 values, except **planIDs** which contains unsigned 32-bit indices. All five temperatures in the field arrays are represented relative to 293.15 K. The display restores the offset. The variable **q** is in kW/m².

| Key | Interpretation |
|:--|:--|
| plan, planIDs | Horizontal mid-plane quadrilaterals in x, y and indices of the corresponding liquid volumes |
| metal | Aluminium temperatures relative to 293.15 K, in collar, triangular prism and cap order |
| prisms | Three x,y corner pairs per triangular column in mm. The vertical coordinates, tube profiles and top layer grid are stored under **plate** in the metadata |
| disc | Four local corner pairs for each of the 477 section elements |
| normal | Signed velocity in m/s through transverse faces, in passage, station and disc-element order. **planes** gives a zero-based field offset, a zero-based peak index and each station's distance, x, y, tangent x and y, net and reverse flow in kg/s and reversed area in percent |
| speed, p, t | Speed magnitude, static gauge pressure and coolant temperature in the swept volumes |
| wall, wt, yp, shear, q | Wetted-face corners and corresponding wall quantities |
| outer, exterior | Triangles with the final vertex repeated, or quadrilaterals, and exterior temperatures |
| solid | Cell volume temperatures ordered with x fastest, then y, then z |
| stacks | Absolute temperatures of the complete cell and spreader grids, varying fastest in z, then x, then y. Every case begins at the element offset listed in the section metadata |

Plane positions, mesh edges and station indices are included in the atlas metadata. Loading a field verifies its length and, in a secure browser context, its SHA-256 digest.

The [base problem](../viewer/base.json) contains the horizontal eigenvalues and eigenvectors of the finite-volume diffusion operators, the z edges in metres and the original contact temperatures in x-fastest order. [Numerical reference cases](sensitivity/base_solver.json) record temperature extrema and mean base conditions. The web view recalculates the three-dimensional solid temperature at each adjustment.

## Spreader study

[Coupled results](design/solutions.csv) use whole-volume peaks, volume-weighted cell means and a mass-flow-weighted outlet. For each row, **gaps** lists the cells followed by aluminium sheets. **widths_mm** follows the same order. Net air heat is positive out of the module. Heat reaching the plate through the sheets and directly through the cells is positive into the plate. The difference between their sum and the coolant heat is the signed external heat loss from the plate. **section_y_mm** is the sampled layer centre.

[The interactive sections](../viewer/variants.json) use absolute kelvin and millimetres. The horizontal and vertical edges are **edges** and **z**. The temperature array **T** varies fastest in z. Each horizontal column has **owner** equal to its cell number or zero for aluminium. The full array **stacks** has **layers** sections per design. Sections are ordered from −74 to +74 mm, each at its control-volume centre. To compare different arrangements the viewer removes sheet columns, aligns the remaining 28 mm cell widths and subtracts A from B. Each difference therefore describes matched material coordinates. Cell-by-cell whole-volume records accompany each solution under **design/cells**.

[The placement data](../viewer/layouts.json) comprise seven families. Each uses the same combined thickness and number of sheets throughout that family. Peak and spread are ranked at seven decimal places, then by the identifier for tied positions. Reflected placements have the same physical response in the symmetric two-dimensional model. The temperature arrays are solved in the browser from these positions and material properties. Heat to the 296 K base and heat to 300 K air are in watts. The selected three-dimensional solutions have their own base temperatures, determined by the coupled problem.

## Fixed-mass thickness allocation

For each nominal thickness **m** in mm the design folder contains the following records, with **1** replacing **m** in the links below.

* [Plate trace](design/boundary_tailored1.csv) gives x in mm and contact temperature in K at 60 column centres. Each point averages 20 equal-width samples in y from the matching coarse-grid equal-gauge case.
* [Summary](design/tailored1.json) gives extrema, selected dimensions and trade-off points at each resolution. [Browser comparison](design/tailored1_client.json) identifies the data and algorithms used to test the independent web solver.
* The [24-layer](design/tailored1_24.csv.gz) and [48-layer](design/tailored1_48.csv.gz) tables contain all 32,661 ordered six-tuples with cell peak, range of means and mean temperature in K, followed by heat to the base and to air in W. Each column tⱼ_mm gives the thickness immediately after cell j. A value of 1 in **frontier** identifies a new minimum spread in peak order.

The binary point cloud **widths1** (and **widths4** for the heavier study) contains six little-endian Float64 numbers per fine-resolution row. They are a base-nine code, peak, spread, mean, base heat and air heat. Reading the code from least to most significant digit gives the thickness in successive odd-numbered gaps as m(16 + digit)/20 mm.

### Steady solution monitors

The [monitor table](sensitivity/stability.csv) gives the range of each quantity sampled at the first converged iteration, 25 steps later and 50 steps later. Mean outlet temperature here averages the three individual bulk temperatures. Static drop is the difference between the mean inlet pressure and the mean outlet pressure. Peak speed is taken across the entire fluid. The heat column gives the largest absolute imbalance of the three samples. The **max_ratio** column uses every iteration from the first to the final sample, including both endpoints. It is the largest scaled residual divided by its own convergence target. **last_ratio** uses only the last step.

### Response to a single transfer

The [24-layer](design/tolerance1_24.json) and [48-layer](design/tolerance1_48.json) records retain the worst peak and spread for equal gauges and for the two nominal and minimax selections on the interior of the allocation grid. Responses start with the unchanged geometry and then give ordered transfers by increasing donor and recipient gap, excluding the diagonal. Each pair is the peak and the range of cell means in K. Each objective has its own optimiser. The maximum over the two measures need not occur for the same transfer.

## Matching the wetted walls

[Changes at the wet surface](design/wet.json) compare the same 46,728 mesh faces in each fine-grid configuration. Arrays **wt1** and **q1** contain fluid-side wall temperatures relative to 293.15 K and heat flux into the liquid in kW/m² for six 1 mm sheets. Other numerical suffixes designate thickness in mm. The viewer subtracts the original face value when displaying the change. The area used for averaging is the vector area of each quadrilateral face.

Inside the cells the reference and aluminium variants share the same local grid. **shift_mm** gives the horizontal translation of each cell relative to its initial position. The comparison omits aluminium volumes. **cooled_pct** is the fraction of cell volume in percent whose temperature declined. This is a volume integral, independent of the local mesh density.

## Native cut planes

The [27 Fluent sections](reference/native_sections.csv) give the requested coordinates in metres, the measured plane bounds in metres and the areas in square metres. Each temperature interval spans interpolated section nodes in kelvin. For example, the horizontal sections through the cells at 5, 57.5 and 92 mm are labelled `slice-stack-z5`, `slice-stack-z57p5` and `slice-stack-z92`. Their extrema can differ slightly from the maximum control-volume temperature in the stack.

## Discharge, foot flux and hot volume

The [field integrals](field_integrals) use the same fine SST outlets, medium-grid graded sheets and three-grid uniform layouts as the main results. The [rebuild command](../REPRODUCE.md#rebuild-the-field-integrals-without-fluent) uses these inputs without a flow solver.

| File | Definitions |
|:--|:--|
| [Outlet power](field_integrals/outlet_power.csv) | One row per outlet. The three shares refer to faces with outward normal velocity at least 0.128 m/s. Sensible power sums mass flow times heat capacity times the rise above 293.15 K. Bias equals the area-based estimate minus that sum. The spatial covariance integral has the opposite sign. |
| [Foot data](field_integrals/feet.csv.gz) | Four consecutive blocks of six rows, in gap order 1, 3, 5, 7, 9, 11. The blocks are equal and jointly graded sheets at 6 mm total, then equal and jointly graded sheets at 24 mm. Fluxes in W/m² follow the two half widths in increasing x and 28 equal intervals from y = −74 to 74 mm. Heat flow into the plate is positive. |
| [Foot changes](field_integrals/graded_feet.csv) | The change in total power (W) includes the change in area. Local changes (kW/m²) compare the same half width and y interval in the two footprints at each gap. |
| Active material on the [coarse](field_integrals/active_coarse.csv.gz), [medium](field_integrals/active_medium.csv.gz) and [fine](field_integrals/active_fine.csv.gz) grids | Temperatures in kelvin for the six-sheet and eight-sheet designs. The rows follow increasing z, y, cell number, then local x from slowest to fastest. Grid sizes (z, y, cells, x) are (24,20,12,4), (34,28,12,5) and (44,34,12,6). At edge fraction u the height is 115 [u − 0.38 sin(2πu)/(2π)] mm. The other two spacings are uniform within each cell. |
| [Active volume](field_integrals/active_volume.csv) | Volume-weighted temperature percentiles use the smallest sampled temperature at which the cumulative volume fraction reaches the indicated percentile. Hot regions use a strict greater-than comparison. All cell volumes sum to 0.00571872 m³ in each design. |
| [Integrals](field_integrals/integrals.json) | Combined quantities, ideal directional conduction scales and SHA-256 digests of the three tables and three reference images. |

### Outlet profiles on a shared cross-section

[Boundary faces](sensitivity/outlet_faces.csv.gz) stores one quadrilateral per row for the three discharges on all three grids with the SST and laminar models. The two versions use the same physical grid. Indices start at zero within each model, grid and port. The four vertices are counterclockwise with positive horizontal x and upward z, viewed from negative y. Coordinates are offsets in millimetres from the bore centre at y = −79 mm, z = −7.5 mm and x = 20, 40 or 60 mm for A, B and C. The normal velocity and mass flow rate are positive outwards.

The [common patches](sensitivity/outlet_patches.csv) use the same 1-based patch numbers as the [interactive outlet comparison](https://yazyeah.github.io/channel3-battery-cht/#/outlets). Each row contains the centroid, area and three pairs of values at that location. Temperatures are in K and outward velocity in mm/s.

The [RMS table](sensitivity/profile_rms.csv) reports area-weighted changes in normal velocity (mm/s) and temperature (mK) for coarse to medium (**cm**) and medium to fine (**mf**). The common opening is the intersection of the three faceted perimeters. Each coarse face within that opening forms a bin. Weights are intersection areas divided by the bin area. This transfer preserves area integrals on the shared opening. Temperature is area averaged here, while the bulk temperature uses a mass-weighted average across each full port. The [map](../figures/outlet_refinement.png) retains the sign of the changes in the SST model.

## Operating and bond variations

The [operating table](conditions/results.csv) gives a common set of coarse-grid results. Each run folder contains the inputs, heat balance, passage integrals, cell summaries, contact faces and compressed section data. [Map coordinates](conditions/index.json) include the analytic centreline points and tangents. Ordered arcs run from the positive-y edge to the negative-y edge in all cases. **reverse** lists the passages whose inlets are at the negative-y edge. For those passages the signed axial velocity uses the original geometric direction and **Qcum_W** accumulates heat in reverse index order.

The map of coolant temperature uses the section area mean **Tarea_K**. The pressure is the area mean **p_area_Pa**. The wall heat flux, shear magnitude and wall coordinate are area averages over one ring. A strip fills the nominal bore width at the corresponding station. Cell temperatures and heat rates on the second pair of maps are stack-side bottom-face values. Positive heat enters the plate. At resistive bonds the temperature on the upper surface of the plate differs from that on the foot.

The packed array uses little-endian 64-bit floats. **offset** indexes the first value for a study. The entries first follow **columns**, each ordered by A, B and C, then by increasing geometric arc length. Two blocks follow the rings, with **base_K** and **to_plate_W** ordered by increasing x, then y. Multiply the latter by 1,000 divided by the local face area in mm² to get kW/m².

In the table, **U** is given in m/s, **ambient** in K, **ratio** is the prescribed turbulence viscosity ratio, **sheet** is the nominal gauge in mm, and **resistance** is the additional bond resistance in m² K/W. A zero gauge denotes the original stack.
