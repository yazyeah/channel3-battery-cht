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

## Literature

The input dimensions, material properties and prescribed operating conditions follow the University of Dundee DI41015 Computer Aided Engineering I conjugate heat-transfer exercise. The provided brief and CAD file are omitted from this repository.

1. F. R. Menter (1994). [Two-equation eddy-viscosity turbulence models for engineering applications](https://doi.org/10.2514/3.12149). *AIAA Journal* 32, 1598–1605.
2. M. M. Enayet, M. M. Gibson, A. M. K. P. Taylor and M. Yianneskis (1982). [Laser-Doppler measurements of laminar and turbulent flow in a pipe bend](https://doi.org/10.1016/0142-727X(82)90024-8). *International Journal of Heat and Fluid Flow* 3, 213–219.
3. I. B. Celik et al. (2008). [Procedure for estimation and reporting of uncertainty due to discretization in CFD applications](https://doi.org/10.1115/1.2960953). *Journal of Fluids Engineering* 130, 078001.
4. H. Teng, Y. Ma, K. Yeow and M. Thelliez (2011). [Thermal characterization of a Li-ion battery module cooled through aluminum heat-sink plates](https://doi.org/10.4271/2011-01-2248). *SAE International Journal of Passenger Cars – Mechanical Systems* 4, 1331–1342.
5. C. Wu et al. (2024). [A review on the liquid cooling thermal management system of lithium-ion batteries](https://doi.org/10.1016/j.apenergy.2024.124173). *Applied Energy* 375, 124173.
6. Ansys, Inc. (2025). [Fluent Theory Guide](https://ansyshelp.ansys.com/public/Views/Secured/corp/v252/en/flu_th/flu_th.html), 2025 R2, with the corresponding [boundary-condition documentation](https://ansyshelp.ansys.com/public/Views/Secured/corp/v252/en/flu_ug/flu_ug_bcs_sec_bound_cond.html).
