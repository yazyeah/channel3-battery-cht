# Model and numerical methods

## Coordinates and boundaries

The origin lies at the middle of the short edge of the plate nearest the ports, on its upper surface. Dimensions below are in mm. The plate occupies [0, 366] × [−79, 79] × [−15, 0]. The twelve adjacent 28 × 148 × 115 cells extend from x = 15 to 351 and from y = −74 to 74. Perfect contacts and a common material permit a single orthotropic zone. Planes at multiples of 28 mm from x = 15 identify each individual cell.

The channels have four quarter turns of centreline radius 10 and circular cross-sections of diameter 10. All axes lie at z = −7.5. Each inlet and outlet is on a y edge at the port coordinate in the table.

| Passage | Port x | Outward y | Returning y | Remote x | Straight after final turn |
|:--|--:|--:|--:|--:|--:|
| A | 20 | 19 | −19 | 300 | 50 |
| B | 40 | 39 | −39 | 323 | 30 |
| C | 60 | 59 | −59 | 343 | 10 |

![Locations, cell numbers and direction of flow](figures/architecture.png)

At each port, the ratio of four times area to wetted perimeter gives a hydraulic diameter of 10 mm. Each inlet prescribes 0.128 m/s normal to the face and a liquid temperature of 293.15 K. Each pressure outlet prescribes zero gauge pressure and a backflow total temperature of 300 K. Operating pressure is 101,325 Pa. Turbulence intensity is 5% and the dynamic eddy-to-molecular viscosity ratio is 10 at inlets and for backflow. All outlet faces carry flow out in the reference solution. Exterior surfaces exchange heat with air at 300 K through a film coefficient of 5 W m⁻² K⁻¹. Air temperature, viscosity ratio, port assignment and the absence of thermal contact resistance close the model.

| Material | Density (kg/m³) | Heat capacity (J/kg/K) | Conductivity (W/m/K) | Dynamic viscosity (Pa s) |
|:--|--:|--:|--:|--:|
| Cell | 1993.5 | 1405 | (14.9, 14.9, 0.9) in x, y, z | — |
| Aluminium | 2698 | 921 | 225.94 | — |
| 50% ethylene glycol solution | 1073.55 | 3281 | 0.38 | 0.00208 |

## Equations and discretisation

Fluent solves steady incompressible continuity, momentum and sensible energy with coupled energy conduction in solids. The reference closure is SST k–ω. The additional laminar comparison suppresses the eddy viscosity and turbulent heat transport. The heat source is 24,000 W/m³ in the cells and zero in the plate. Radiation, gravity, property variation and viscous heating are omitted. Temperature and normal conductive flux are continuous at bonded interfaces.

Swept hexahedra follow each passage. The first radial rings continue through the elbows. The polygonal bore preserves the nominal opening area. The liquid shares faces with the surrounding aluminium. Extruded triangles fill the remaining space between collars. A 0.70 mm upper partition moves a non-conformal connection inside the aluminium. The cell bases share the upper partition mesh. The fine cell grid has 6 × 34 × 44 control volumes per physical cell.

![Grid cross-sections at three resolutions](figures/grid_triplet.png)

The pressure-based solver runs in double precision on four processes. Hybrid initialisation precedes pressure–velocity coupled iterations with a flow Courant number of 200, explicit pressure and momentum relaxation factors of 0.68 and pseudo-time disabled. Gradients use cell-based least squares. Pressure is second order and the convected variables use second-order upwinding. Scaled residual targets are 10⁻⁸ for energy and 2 × 10⁻⁷ for the other equations. The reference solution continues for 50 iterations beyond initial convergence. The final conservation errors and histories are available in the [reference data](data/reference).

## Interpreting the output

- Wall heat is positive from the plate into the liquid. Ambient heat is positive out of the whole module. The cool plate absorbs some heat from air.
- Sensible gain follows mass flow times heat capacity times bulk temperature rise. Diffusion across the inlet planes accounts for the small difference from integrated wall heat.
- Static pressure drop uses area means. The kinetic-energy correction uses the full velocity vector weighted by mass flux. Face-based stagnation pressure and Fluent's adjacent-cell total pressure are tabulated separately.
- Temperatures described as volume extrema are control-volume values. Native Fluent contours can be interpolated to nodes. A local wall maximum close to a sharp velocity inlet depends on spatial resolution.
- Grid estimates fit a power law to unequal effective spacings proportional to the inverse cube root of the total grid count. Set the extrapolated value and grid index aside when no positive fitted order exists.

### Passage-normal velocities

An internal face between two successive layers has a signed mass rate from the pressure correction. Orient the rate towards increasing arc length, then divide by the density and the polygon area to obtain a face-normal velocity. The liquid grid has 1,298 layers distributed among three passages. Removing the port planes leaves 1,295 internal cuts. These lie between the layers sampled in the coolant view. Each has 477 quadrilaterals.

The [flow reversal view](https://yazyeah.github.io/channel3-battery-cht/#/reverse) uses the sum of the magnitudes of all negative mass rates on a cut divided by the net rate. The colour scale for the local velocity assigns half its extent to each sign. The plan uses a separate linear scale for the integrated fraction. At each of the 196 planes containing reversed faces, the net mass rate remains positive. The largest fraction in B increases from 0.328% on the coarse grid to 0.736% on the medium grid and 0.906% on the fine grid. With laminar flow it reaches 0.954% at a different elbow. The exact strength and position are sensitive to resolution and closure.

### Orthogonal sections of the cooling plate

The [plate explorer](https://yazyeah.github.io/channel3-battery-cht/#/plate) reconstructs the geometry of every liquid and metal control volume. It sweeps the 477 liquid and 144 collar quadrilaterals at the original station positions, extrudes each triangle between the collars and adds the conformal top layer. Each cut intersects the element edges with a plane and retains the original temperature on the resulting polygon. Area averages use the intersection areas in each material separately. A plane coincident with an internal face takes the trace on the side of increasing coordinate. The common range enables direct trace-to-trace comparisons. A narrower range in the metal-only mode resolves smaller differences in aluminium.

At x = 183 mm the transverse plane meets six circular passages. At y = 78.8 mm a section near the inlet intersects only the three entrance legs. The [integrated sections](data/reference/plate_cuts.csv) include 43 cuts along three axes. They sample volume-centred temperatures, so values at exposed or coupled faces must be read from the separate boundary fields.

## The hot region and the plate

For each temperature level the atlas selects full cell control volumes with a centre value strictly above that level. The volume fraction is the sum of their volumes divided by 5,718.72 cm³. Neighbouring selected elements share no visible face. The visible boundary follows the mesh and can therefore be stepped. A cutaway removes just the nearer half of cells 4 through 9 above the selected layer. Temperatures on newly exposed faces are those of the retained elements.

To find the heat crossing a plane at x, integrate the heat entering the aluminium between the ports and x, then subtract the heat removed by the liquid there. Positive values indicate conduction in increasing x. Where a plane intersects a face, the flux is weighted by the area on the port side. The [integrated load](data/reference/plate_sections.csv) tends to zero at the end of the plate.

## Ideal base and spreaders

A second problem retains the original material and heating in the 336 × 148 × 115 mm stack and replaces the cold plate by a spatially uniform base. Symmetry about both horizontal midpoints permits a cosine expansion. For half-width a and in-plane conductivity k, the wavenumbers solve kλ tan(λa) = h. The z-dependent modes satisfy fixed temperature at the bottom and convective cooling at the top. A uniform base at 293.15 K gives the coldest possible bound within this passive model. Setting the base to the minimum or maximum contact temperature in the conjugate solution brackets the corresponding non-uniform conjugate prediction. [Series convergence](data/sensitivity/isothermal_modes.csv) and a [separate finite-volume solution](data/sensitivity/isothermal_fv.csv) quantify the approximation.

### Prescribed contact study

The [base experiment](https://yazyeah.github.io/channel3-battery-cht/#/contact) uses the same rectangular grid as the reference cells. In the two horizontal directions the finite-volume diffusion operators have orthonormal eigenvectors. For each pair of modes the remaining temperature equations form a tridiagonal system along z, with the original non-uniform layer thicknesses. One solution gives the response to volumetric heating. A second gives the response to a unit boundary input. The web application recombines them for the selected base. A constant base and the continuum cosine expansion above can differ slightly because of spatial discretisation.

Three controls set the contact temperatures. Smoothing multiplies the departure of each face from the overall mean by the fraction left unsmoothed. Local cooling subtracts a common temperature increment from the 204 faces directly beneath one cell. The uniform option sets all 2,448 faces to the same temperature. The plate and liquid remain outside this prescribed-base calculation. The [sensitivity table](data/sensitivity/footprints.csv) gives the derivative at the original hottest volume, even when a perturbation moves the peak.

### Intercell spreaders

The placement model averages the energy equation over the 148 mm cell width. A distributed term 2h(T − 300 K)/0.148 m accounts for convection on the two broad external sides. The top and two ends retain their film conditions. Heat generation occurs only in the cells. The base is fixed at 296 K. The mesh resolves each cell by eight columns and 48 vertical layers at the finer screening resolution. The ranking minimises peak temperature at fixed total added thickness. For ties within the stated rounding, the spread of cell means and then the gap identifier set the order.

In the 3-D design runs a coupled aluminium plate replaces the prescribed base. Sheets of full height and width conduct directly to their narrow feet. Their volume increases the stack length, while the volume and power of the twelve cells remain unchanged. The liquid geometry stays fixed. The reported mass is the additional aluminium only. The sheet study is thermal and idealises electrical isolation, mechanical fit, cell swelling and contact construction.

### Thickness redistribution

A separate study fixes the positions at gaps 1, 3, 5, 7, 9 and 11. Each thickness is a multiple of 5% of the nominal gauge and lies between 80% and 120% of that gauge. The sum stays at six times the nominal gauge. These constraints yield 32,661 ordered six-tuples, the coefficient of x²⁴ in (1 + x + … + x⁸)⁶. This design space permits gauges above 4 mm for the heavier budget. The 4 mm limit in the earlier equal-gauge count study applies only to that study.

For each mass the coarse coupled equal-gauge solution supplies the width-averaged temperature along the contact. Linear interpolation gives the boundary value under each column of the new stack. The first and last values extend to the ends. One column resolves each sheet. Each cell uses four columns and 24 layers, then eight columns and 48 layers. Both grids retain the same side convection and generation. The ranking orders peak temperature and then the range of the twelve volume means at seven decimal places. A record on the trade-off curve improves the lowest spread among all preceding rows. The map of changes subtracts temperatures at the same fractional coordinate within each cell or sheet, accounting for the displacement of the interfaces.

The frozen boundary isolates in-plane redistribution but omits feedback to the plate. A selected coupled calculation can therefore have a different spread or ranking. The minima apply to the enumerated widths and the stated model.

### One-step sensitivity

At each mass a transfer reduces one sheet by 5% of the nominal gauge and increases a different sheet by the same amount. A starting allocation with all thicknesses in the interval 85–115% permits all 30 ordered transfers. Exactly 9,331 starts qualify. The largest peak, or largest spread, is taken over the 30 changes and the unmodified start. Minimising this maximum is a finite search for each objective separately. For ties the next criteria are the other worst-case objective, the two unperturbed objectives in the same order and finally the six thicknesses in gap order. This is a deterministic perturbation test. There is no fitted probability model for production tolerances.

## Literature

The input dimensions, material properties and prescribed operating conditions follow the University of Dundee DI41015 Computer Aided Engineering I conjugate heat-transfer exercise. The provided brief and CAD file are omitted from this repository.

1. F. R. Menter (1994). [Two-equation eddy-viscosity turbulence models for engineering applications](https://doi.org/10.2514/3.12149). *AIAA Journal* 32, 1598–1605.
2. M. M. Enayet, M. M. Gibson, A. M. K. P. Taylor and M. Yianneskis (1982). [Laser-Doppler measurements of laminar and turbulent flow in a pipe bend](https://doi.org/10.1016/0142-727X(82)90024-8). *International Journal of Heat and Fluid Flow* 3, 213–219.
3. I. B. Celik et al. (2008). [Procedure for estimation and reporting of uncertainty due to discretization in CFD applications](https://doi.org/10.1115/1.2960953). *Journal of Fluids Engineering* 130, 078001.
4. H. Teng, Y. Ma, K. Yeow and M. Thelliez (2011). [Thermal characterization of a Li-ion battery module cooled through aluminum heat-sink plates](https://doi.org/10.4271/2011-01-2248). *SAE International Journal of Passenger Cars – Mechanical Systems* 4, 1331–1342.
5. C. Wu et al. (2024). [A review on the liquid cooling thermal management system of lithium-ion batteries](https://doi.org/10.1016/j.apenergy.2024.124173). *Applied Energy* 375, 124173.
6. Ansys, Inc. (2025). [Fluent Theory Guide](https://ansyshelp.ansys.com/public/Views/Secured/corp/v252/en/flu_th/flu_th.html), 2025 R2, with the corresponding [boundary-condition documentation](https://ansyshelp.ansys.com/public/Views/Secured/corp/v252/en/flu_ug/flu_ug_bcs_sec_bound_cond.html).
