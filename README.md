# Conjugate heat transfer in a twelve-cell LiFePO₄ module

[![Open the interactive field atlas](figures/navigation/atlas.svg)](https://yazyeah.github.io/channel3-battery-cht/) [![Reading guide](figures/navigation/guide.svg)](https://yazyeah.github.io/channel3-battery-cht/#/guide) [![Model and numerical methods](figures/navigation/methods.svg)](METHODS.md) [![Reproduction guide](figures/navigation/reproduce.svg)](REPRODUCE.md) [![Data dictionary](figures/navigation/data.svg)](data/README.md)

<p align="center">
<a href="https://yazyeah.github.io/channel3-battery-cht/"><img src="docs/cover.png" width="480" alt="Exploded view of the cells, three return channels and the sectioned aluminium plate"></a>
</p>

A 366 × 158 × 15 mm aluminium cold plate serves twelve prismatic cells. Three separate 10 mm return channels carry a 50% ethylene glycol solution. The principal result is a large **through-height temperature gradient**. The aluminium remains below 297 K while the cell material reaches 380.36 K, about 92 mm above the plate. The peaks in the two central cells differ by less than 0.001 K.

**Design comparison.** Among the configurations with aluminium sheets on the fine mesh, the lowest peak is **306.808 K** (8 sheets of 3 mm, 1.1021 kg added). The smallest range of mean cell temperatures is **0.593 K** with 6 sheets of 4 mm. All [coupled designs](#coupled-response) retain the original coolant circuit and assume perfect thermal contact.

[Assembly](figures/assembled.png) · [Sectioned plate](figures/exposed.png) · [Coolant passages](figures/ducts.png) · [Aluminium spreaders](figures/fins.png)

## Explore the atlas

The atlas opens without an account or an Ansys installation. [Build a single offline HTML file](REPRODUCE.md#read-the-released-data) from this checkout if needed. Select a point on the plan or move the distance slider to follow the flow through a bend. The six numbered cuts on passage B correspond to the paper. On a phone, tap an element to inspect its value.

| View | Content |
|:--|:--|
| [Coolant](https://yazyeah.github.io/channel3-battery-cht/#/flow) | 1,298 swept sections, 477 volumes per section, with speed, static gauge pressure and temperature |
| [Flow reversal](https://yazyeah.github.io/channel3-battery-cht/#/reverse) | Local axial velocities on 1,295 internal planes. Select a peak and open **Five cuts** to see how flow changes through an elbow |
| [Surfaces](https://yazyeah.github.io/channel3-battery-cht/#/surface) | Rotatable wetted surfaces and module exterior, with individual face probes for temperature, shear stress, heat flux and wall y⁺ |
| [Plate sections](https://yazyeah.github.io/channel3-battery-cht/#/plate) | Move orthogonal cutting planes through 886,716 liquid and metal volumes, isolate the aluminium and zoom in on individual bores |
| [Cells](https://yazyeah.github.io/channel3-battery-cht/#/cells) | 107,712 solid temperatures on 44 horizontal, 34 longitudinal and 72 transverse planes |
| [Surface sampling](https://yazyeah.github.io/channel3-battery-cht/#/sampling) | Move a square over the five exposed cell faces or find its warmest position for any whole-millimetre width between 4 and 60 mm |
| [Base study](https://yazyeah.github.io/channel3-battery-cht/#/contact) | Recalculate the temperature field after smoothing the contact temperature, setting a uniform base or cooling one footprint |
| [Cutaway](https://yazyeah.github.io/channel3-battery-cht/#/cutaway) | Open the central six cells at any of 44 levels to expose the vertical temperature gradient |
| [Hot volume](https://yazyeah.github.io/channel3-battery-cht/#/hot) | Select a temperature and inspect the material above it, including its volume, mean and surface geometry |
| [Fluent](https://yazyeah.github.io/channel3-battery-cht/#/original) | 109 original exports with graphics-object and camera names. The reference case stores 50 of these views. The [gallery index](data/gallery.csv) identifies the solution behind each image |
| [Outlet profiles](https://yazyeah.github.io/channel3-battery-cht/#/outlets) | Compare normal velocity and temperature over matching [outlet patches](data/sensitivity/outlet_patches.csv) on three meshes with two flow models |
| [Conditions](https://yazyeah.github.io/channel3-battery-cht/#/conditions) | Compare local section and contact values when the coolant supply and boundary conditions change |
| [Design](https://yazyeah.github.io/channel3-battery-cht/#/design) | Move heat spreaders in a two-dimensional model or traverse every cell and sheet in selected three-dimensional Fluent solutions |
| [Rank designs](https://yazyeah.github.io/channel3-battery-cht/#/performance) | Filter by aluminium mass, inspect individual cells and compare the same two layouts on each available grid. Open the corresponding pair of three-dimensional sections |
| [Thickness allocation](https://yazyeah.github.io/channel3-battery-cht/#/gauges) | Redistribute a fixed mass across six sheets, inspect the temperature change relative to equal gauges and explore the two thermal objectives |

In **Surfaces**, choose wetted wall temperature or heat flux and then a stack design. A difference map subtracts the original value on the same face. The [wall comparison](data/design/wet.json) reports surface averages and changes through the full cell volume. Warm bands on the bores develop beneath the sheet feet.

[Rotate the assembly](https://yazyeah.github.io/channel3-battery-cht/#/assembly) to see how the three bores fit inside the plate. The exploded view removes the upper 7.5 mm of metal and separates the components in height. The fitted view restores the original dimensions. Changing the sheet layout updates the mass and plate clearance.

The orange volumes in the cover illustration mark the channels. Quantitative colours appear in each data view with a scale and units. The interactive viewer uses control-volume and face data. Native contour images can use nodal interpolation.

## Main result

The prescribed speed is 0.128 m/s at each inlet. The reference model uses 293.15 K inlet liquid, 300 K ambient air, a film coefficient of 5 W m⁻² K⁻¹ and a volumetric source of 24,000 W m⁻³. The external air temperature and turbulence viscosity ratio of 10 are modelling assumptions. The three inlets are on the positive-y edge.

| Quantity | Fine-grid result | Interpretation |
|:--|--:|:--|
| Heat generated | 137.249 W | 12 cells at 11.43744 W each |
| Coolant heat uptake | 88.993 W | Integral over the wetted faces |
| Net heat to air | 48.257 W | Includes heat absorbed by the cool plate |
| Mixed outlet | 293.9877 K | Mass-flow weighted over the three ports |
| Peak speed | 0.25253 m/s | Passage B, just downstream of the final bend |
| Mean static pressure drop | 110.66 Pa | Area-weighted pressure at each port |
| Static hydraulic power | 3.337 mW | Excludes the external manifold and pump losses |
| Aluminium maximum | 296.18 K | Control-volume maximum |
| Cell maximum | 380.36 K | In the central pair of cells |
| Spread of cell means | 1.372 K | Largest minus smallest volume mean |
| Stack temperature range | 84.229 K | Hottest minus coldest cell control volume |

The mean contact temperature is 295.65 K. Nearly all of the rise from the inlet to the internal maximum therefore occurs above the plate. The cells conduct heat at 14.9 W m⁻¹ K⁻¹ in plane and 0.9 W m⁻¹ K⁻¹ towards the plate.

![Interior layers and exteriors from the reference solution](figures/stack3d.png)

### Where the peak occurs

The hottest exposed face is on the long side, 0.98 K below the internal peak. A measurement on the upper surface would miss the peak by at least 4.74 K. The [volume statistics](data/reference/regions.csv) weight each element by its physical volume. At a threshold of 373.15 K the selected material spans all twelve cells and occupies **42.47%** of the stack. Only **1.46%** exceeds 380 K, entirely inside cells 4–9. The two temperatures are descriptive levels.

[![Cell material above 373.15, 378 and 380 K](figures/thresholds.png)](https://yazyeah.github.io/channel3-battery-cht/#/hot)

A [12 mm square](https://yazyeah.github.io/channel3-battery-cht/#/sampling) on either long side averages at most 379.27 K. At 40 mm the maximum reading falls to 378.16 K, about 2.20 K below the hottest control volume. The [five exposed faces](figures/apertures.png) and [optimal sampling locations](data/thermometry/locations.csv) isolate spatial averaging from sensor contact effects.

In the aluminium, heat flows back towards the ports at x = 110 mm (3.16 W) and towards the far bends at x = 320 mm (2.95 W). The [section balances](data/reference/plate_sections.csv) follow the energy entering the plate from the cells and air and leaving through the wetted wall.

### The return bends

| Passage | Length (mm) | Peak speed (m/s) | Static drop (Pa) | Outlet (K) | Wall heat (W) |
|:--|--:|--:|--:|--:|--:|
| A | 700.832 | 0.2504 | 109.18 | 293.9896 | 29.732 |
| B | 706.832 | 0.2525 | 112.29 | 293.9883 | 29.684 |
| C | 706.832 | 0.2510 | 110.51 | 293.9852 | 29.577 |

The three mixed outlet temperatures span just 0.0044 K. The local distributions differ substantially. Passage C has only one bore diameter of straight length downstream of its last turn.

![Positions of the six sections on the middle return](figures/locator.png)
![Speed and cross-stream motion in six sections through the two remote elbows of passage B](figures/bend_speed.png)

### Resolution and model dependence

The [steady-state monitors](data/sensitivity/stability.csv) give the ranges of peak temperature, speed and pressure drop over three samples spanning the final 50 iterations of each solution.

The three full conjugate grids contain 189,459, 496,789 and 994,428 control volumes. The final refinement changes the maximum cell temperature by 0.0127 K and the static pressure drop by 0.377%. The fine-grid area-weighted mean wall y⁺ is 0.173 and its maximum is 0.445. The three peak-speed values do not yield a positive fitted order of convergence. The [grid table](data/sensitivity/sst_grid.csv) reports results for integral and local quantities separately.

The fastest region moves from the last bend of C to the last bend of B and finally into the outlet leg of B. The [two local maxima](data/sensitivity/turns.csv) compete as the mesh changes.

![Final turns of B and C at each mesh resolution](figures/last_turns.png)

At mid-length, the [transverse cut](https://yazyeah.github.io/channel3-battery-cht/#/plate) intersects six straight bores. It has 471.24 mm² of coolant and 1,898.76 mm² of aluminium. The area means are 293.937 and 296.010 K, respectively. These values describe a geometric cut that includes flow in both directions. They differ from a bulk temperature weighted by the mass flow.

At a bore Reynolds number of 660.65 the turbulence treatment merits scrutiny. Replacing SST with laminar flow on the fine grid changes the cell maximum by 0.0019 K. Local differences in speed and coolant temperature reach 46.06 mm/s and 0.693 K, respectively, over the full liquid volume.

![Signed differences in liquid speed and temperature, SST minus laminar at bore mid-height](figures/closure.png)

The [discharge maps](https://yazyeah.github.io/channel3-battery-cht/#/outlets) compare 165 common patches covering 99.60% of the bore. In the SST calculation, outlet C has the largest area-weighted RMS changes on the final refinement. The [paired profiles](data/sensitivity/profile_rms.csv) give 3.522 mm/s in normal velocity and 44.41 mK in temperature.

![Change in discharge velocity and temperature across the two refinement steps](figures/outlet_refinement.png)

Integrating the face mass fluxes gives **88.989 W** of sensible heating. Using area-mean outlet temperatures would give **98.794 W**, an overestimate of **11.02%**. The [passage balance](data/field_integrals/outlet_power.csv) separates this bias from the small diffusive contribution at the inlet. In the lower row below, each half of the colour scale is linear, spanning −600 to 0 and 0 to 50 kW m⁻².

[![Outlet sensible flux and local velocity–temperature covariance for all three passages](figures/outlet_power.png)](https://yazyeah.github.io/channel3-battery-cht/#/outlets)

### How much can the plate alone achieve?

A hypothetical uniform base at the liquid inlet temperature gives **379.23 K** at the hottest point of the unchanged stack. Even this ideal boundary lowers the maximum by only 1.13 K. The [conduction solution](data/sensitivity/isothermal.csv) holds the conductivity tensor, generation and film boundary fixed. It motivates a shorter heat path inside the module.

![Temperature and its response to a uniform change in base temperature](figures/ideal.png)

The [interactive base study](https://yazyeah.github.io/channel3-battery-cht/#/contact) solves the cell conduction problem in the browser. It retains the 2,448 temperatures at the cell–plate interface as the starting condition. Smoothing that pattern to the same mean changes the peak by **0.0018 K** on this grid. The variation due to the pattern contracts from 1.737 K at the base to 0.0034 K in the hottest layer. These small differences describe a perturbation on one mesh.

[![Influence of local base temperatures on several horizontal layers](figures/spreading.png)](https://yazyeah.github.io/channel3-battery-cht/#/contact)

### Reversed flow near the elbows

The largest reverse-to-net mass-flow ratio occurs 3.6 mm downstream of the last elbow in passage B. Fluid moves upstream on 5.30% of the section and carries 0.906% of the net flow in reverse. Every outlet face discharges. The [section data](data/normal) include the net and upstream mass rates and the affected area.

[![Velocity projected along the passage from internal mass fluxes](figures/reverse_flow.png)](https://yazyeah.github.io/channel3-battery-cht/#/reverse)

## Intercell heat spreaders

A separate design study keeps the channel geometry, generating volume and inlet conditions fixed. A width-averaged conduction model compares all 462 ways of placing six identical 1 mm aluminium sheets in eleven internal gaps. A fixed base at 296 K makes the initial ranking inexpensive to compute. Sheets after cells 1, 3, 5, 7, 9 and 11 give the lowest peak in this design space. The [screening table](data/screen/level2.csv) lists every candidate. The reduced model and the three-dimensional conjugate model have different thermal boundary conditions.

![The 462 layouts and three temperature sections computed with the reduced model](figures/screen_layouts.png)

### Coupled response

The [design view](https://yazyeah.github.io/channel3-battery-cht/#/design) separates two calculations. **Placement model** solves an averaged conduction equation in the browser. Select two gaps to move a sheet. **Fluent comparison** shows completed three-dimensional runs on the same grid level. Choose a shared temperature scale to compare the fields directly. The slider moves the same section through both stacks. The archive includes all **1,636,416 solid temperatures** in the cells and sheets of **29 paired configurations**, covering 724 layers in y. Expand **Temperature change inside each cell** to subtract two solutions at matching local coordinates. Reported extrema and averages use the entire volume.

The second placement screen distributes 24 mm of combined thickness among six to eleven equal sheets. A 4 mm maximum sheet thickness and 3 mm end margins define this separate study. [All 1,024 arrangements](data/screen/counts_high.csv) are included.

| Grid | Layout | Sheets × mm | Added kg | Peak K | Spread K | Heat to liquid W | Static drop Pa |
|:--|:--|--:|--:|--:|--:|--:|--:|
| fine | Reference | — | 0.0000 | 380.361 | 1.372 | 88.993 | 110.66 |
| fine | Alternating | 6 × 1 | 0.2755 | 324.583 | 0.654 | 123.896 | 110.66 |
| fine | Alternating | 6 × 4 | 1.1021 | 306.914 | 0.593 | 134.723 | 110.66 |
| fine | Eight sheets | 8 × 3 | 1.1021 | 306.808 | 0.788 | 134.876 | 110.66 |

<details><summary>Coarse and medium-grid results for all tested placements and thicknesses</summary>

| Grid | Layout | Sheets × mm | Added kg | Peak K | Spread K | Heat to liquid W | Static drop Pa |
|:--|:--|--:|--:|--:|--:|--:|--:|
| coarse | Reference | — | 0.0000 | 380.396 | 1.381 | 88.907 | 109.25 |
| coarse | Clustered | 6 × 1 | 0.2755 | 338.460 | 14.998 | 120.644 | 109.25 |
| coarse | Offset | 6 × 1 | 0.2755 | 325.239 | 1.286 | 123.501 | 109.25 |
| coarse | Alternating | 6 × 1 | 0.2755 | 324.723 | 0.679 | 123.734 | 109.25 |
| coarse | Alternating | 6 × 2 | 0.5510 | 314.103 | 0.625 | 130.236 | 109.25 |
| coarse | Alternating | 6 × 3 | 0.8266 | 309.565 | 0.625 | 133.018 | 109.25 |
| coarse | Alternating | 6 × 4 | 1.1021 | 307.047 | 0.620 | 134.568 | 109.25 |
| coarse | Eight sheets | 8 × 3 | 1.1021 | 306.941 | 0.819 | 134.723 | 109.25 |
| coarse | Peak target, 6 mm | Variable | 0.2755 | 324.586 | 0.353 | 123.670 | 109.25 |
| coarse | Spread target, 6 mm | Variable | 0.2755 | 324.669 | 0.131 | 123.643 | 109.25 |
| coarse | Peak target, 24 mm | Variable | 1.1021 | 306.937 | 0.392 | 134.537 | 109.25 |
| coarse | Spread target, 24 mm | Variable | 1.1021 | 307.169 | 0.060 | 134.486 | 109.25 |
| coarse | Joint target, 6 mm | Variable | 0.2755 | 324.595 | 0.228 | 123.663 | 109.25 |
| coarse | Joint target, 24 mm | Variable | 1.1021 | 306.967 | 0.265 | 134.519 | 109.25 |
| medium | Reference | — | 0.0000 | 380.374 | 1.375 | 88.966 | 110.24 |
| medium | Offset | 6 × 1 | 0.2755 | 325.134 | 1.295 | 123.611 | 110.24 |
| medium | Alternating | 6 × 1 | 0.2755 | 324.631 | 0.661 | 123.841 | 110.24 |
| medium | Alternating | 6 × 4 | 1.1021 | 306.957 | 0.600 | 134.672 | 110.24 |
| medium | Eight sheets | 8 × 3 | 1.1021 | 306.851 | 0.797 | 134.826 | 110.24 |
| medium | Peak target, 6 mm | Variable | 0.2755 | 324.492 | 0.336 | 123.778 | 110.24 |
| medium | Spread target, 6 mm | Variable | 0.2755 | 324.581 | 0.113 | 123.751 | 110.24 |
| medium | Peak target, 24 mm | Variable | 1.1021 | 306.859 | 0.371 | 134.640 | 110.24 |
| medium | Spread target, 24 mm | Variable | 1.1021 | 307.096 | 0.075 | 134.588 | 110.24 |
| medium | Joint target, 6 mm | Variable | 0.2755 | 324.506 | 0.223 | 123.771 | 110.24 |
| medium | Joint target, 24 mm | Variable | 1.1021 | 306.890 | 0.242 | 134.622 | 110.24 |

</details>

At 0.2755 kg of added aluminium, alternating gaps lower the coarse-grid peak by 13.74 K relative to the clustered layout and 0.52 K relative to the offset layout. The spread is the range of the twelve cell volume means.

On the fine grid, the lowest peak among the coupled configurations is **306.81 K**, a reduction of **73.55 K** from the unmodified module. The corresponding layout uses 8 sheets of 3 mm. The smallest cell-mean range is **0.593 K** with 6 sheets of 4 mm. Aluminium improves the conduction path to the plate. It adds mass and leaves less space at the ends. These results assume perfect bonding.

[Coupled results and exact sheet positions](data/design/solutions.csv) · [Sheet meshes and widths](data/design/meshes.json) · [Design reproduction](REPRODUCE.md#repeat-the-design-study)

![Temperature inside the cell stack with six 1 mm sheets](figures/spreader3d.png)

![Changes in cell and bore temperature for the two fine-grid spreader geometries](figures/redistribution.png)

The [cell-by-cell offsets](data/design/cell_offsets.csv) subtract each design’s own average. A smaller spread therefore appears as a more neutral band of colour.

![Cell means and peaks relative to each configuration's average](figures/choice_maps.png)

### Designs that remain nondominated on all three grids

Only the **4 layouts** solved on all three grids enter this comparison. A layout is dominated if another has no greater added mass, peak temperature or range of cell means, and strictly improves at least one. Comparing before rounding gives the following set.

the original module · 6 sheets of 1 mm · 6 sheets of 4 mm · 8 sheets of 3 mm

The [grid-by-grid rankings](data/design/matched_layouts.csv) give each design’s excess over the lowest peak and range at its own mass. They also identify the cells with the highest peak and highest mean. All **36 signed comparisons** in the [pair table](data/design/matched_pairs.csv) subtract the second layout from the first. Small differences can be sensitive to discretisation. Use [Grid sensitivity](https://yazyeah.github.io/channel3-battery-cht/#/performance) to inspect the same pair after refinement.


### Distributing a fixed mass

Each row is a **two-dimensional prediction** for six sheets in gaps 1, 3, 5, 7, 9 and 11. The plate temperature along the contact comes from the equal-gauge coarse Fluent solution at the same mass. It stays fixed when the gauges change. [Explore the predictions](https://yazyeah.github.io/channel3-battery-cht/#/gauges) by moving aluminium between sheets or selecting a point on the trade-off curve.

| Study | Objective | Thicknesses in ascending gap order (mm) | Peak (K) | Spread of means (K) |
|:--|:--|:--|--:|--:|
| [6 mm](data/design/tailored1_48.csv.gz) | Equal gauges | 1.00 · 1.00 · 1.00 · 1.00 · 1.00 · 1.00 | 324.640 | 0.679 |
| [6 mm](data/design/tailored1_48.csv.gz) | Minimum peak | 0.90 · 1.05 · 1.05 · 1.00 · 1.15 · 0.85 | 324.484 | 0.320 |
| [6 mm](data/design/tailored1_48.csv.gz) | Minimum spread | 0.85 · 1.05 · 1.10 · 1.05 · 1.10 · 0.85 | 324.562 | 0.083 |
| [6 mm](data/design/tailored1_48.csv.gz) | Joint target | 0.85 · 1.10 · 1.05 · 1.05 · 1.05 · 0.90 | 324.491 | 0.189 |
| [24 mm](data/design/tailored4_48.csv.gz) | Equal gauges | 4.00 · 4.00 · 4.00 · 4.00 · 4.00 · 4.00 | 307.028 | 0.620 |
| [24 mm](data/design/tailored4_48.csv.gz) | Minimum peak | 3.80 · 3.80 · 4.40 · 4.00 · 4.20 · 3.80 | 306.909 | 0.366 |
| [24 mm](data/design/tailored4_48.csv.gz) | Minimum spread | 3.40 · 4.00 · 4.40 · 4.40 · 4.20 · 3.60 | 307.148 | 0.053 |
| [24 mm](data/design/tailored4_48.csv.gz) | Joint target | 3.60 · 4.00 · 4.40 · 4.20 · 4.00 · 3.80 | 306.940 | 0.226 |

Each search covers all **32,661** allocations at 5% increments between 80% and 120% of the nominal thickness. The allowed thickness range is specific to this search. The two objectives have separate minima. As the plate responds to the heat distribution, coupled three-dimensional temperatures can differ from these predictions.

The [joint target](data/design/joint.json) measures each improvement from the equal-sheet design as a fraction of the largest available reduction at that mass. It maximises the smaller of the two fractions. The 24- and 48-layer screens select the same thicknesses at each mass.

#### Sensitivity to a single transfer

An allocation with all six gauges between 85% and 115% of nominal permits every ordered transfer of one 5% step. The search compares 9,331 such starting points. It minimises the largest response over 30 transfers and the unperturbed configuration, separately for each objective. Select **How sensitive is this allocation** in the thickness view to explore these changes.

| Total | Largest peak, equal (K) | Lowest worst peak (K) | Largest spread, equal (K) | Lowest worst spread (K) |
|:--|--:|--:|--:|--:|
| [6 mm](data/design/tolerance1_48.json) | 324.717 | 324.645 | 0.946 | 0.485 |
| [24 mm](data/design/tolerance4_48.json) | 307.109 | 307.042 | 0.832 | 0.335 |

![Competing objectives at both mass budgets](figures/allocations.png)

![Temperature changes in the conjugate solutions](figures/coupled_changes.png)

### How the twelve cells respond

On the medium grid, redistributing six 4 mm sheets at fixed mass lowers the peak by **0.067 K** and the range of the twelve cell means by **0.358 K** with the joint objective. The cutaway shows the cell field on the left and the sheets alone on the right. The grey plate locates the channels.

![Twenty-four millimetres of aluminium redistributed between six gaps, coloured by temperature](figures/joint4-3d.png)

The six medium-grid designs include two aluminium masses and three thermal objectives. The half of each cell at negative *y* is removed. Changes are relative to equal sheets of the same mass, at the same position within each cell. Blue regions cool and red regions warm. Each column uses its own scale. [Download mean changes, changes of peak and extrema of the local differences](data/design/response_medium.csv).

![Cell temperature changes on the medium meshes](figures/response_medium.png)

### Sensitivity to operating conditions

[Inspect the passage and contact maps](https://yazyeah.github.io/channel3-battery-cht/#/conditions) or [download the summary](data/conditions/results.csv). All changes are relative to the matching coarse-grid solution. The two resistive joints use the corresponding perfectly bonded design.

| Change | Peak (K) | Δ peak (K) | Mixed outlet (K) | Heat to liquid (W) | Static drop (Pa) | Hydraulic power (mW) |
|:--|--:|--:|--:|--:|--:|--:|
| Slower supply · 0.064 m/s | 380.9440 | +0.5481 | 294.8048 | 87.904 | 43.12 | 0.650 |
| Faster supply · 0.192 m/s | 380.1423 | -0.2535 | 293.7108 | 89.366 | 193.62 | 8.759 |
| Cooler air · 293.15 K | 376.5982 | -3.7976 | 293.9337 | 83.260 | 109.25 | 3.295 |
| Viscosity ratio of one | 380.3962 | +0.0004 | 293.9869 | 88.907 | 109.24 | 3.295 |
| Reverse A | 380.4074 | +0.0116 | 293.9867 | 88.888 | 109.25 | 3.295 |
| Reverse B | 380.4145 | +0.0187 | 293.9866 | 88.875 | 109.25 | 3.295 |
| Reverse C | 380.4109 | +0.0151 | 293.9867 | 88.881 | 109.25 | 3.295 |
| Reverse all passages | 380.3958 | +0.0000 | 293.9869 | 88.907 | 109.25 | 3.295 |
| Bond resistance · 1 mm | 327.4761 | +2.7533 | 294.2934 | 121.473 | 109.25 | 3.295 |
| Bond resistance · 4 mm | 309.0375 | +1.9909 | 294.4010 | 132.904 | 109.25 | 3.295 |

A pressure drop multiplied by the volume flow gives the hydraulic power. It excludes motor and pump losses. The contact study uses 0.0001 m² K/W at the feet of the sheets.

![Section and mid-plane values at three inlet velocities](figures/speed_variation.png)

Changing the direction of a single stream shifts local base temperatures by up to 0.565 K. The [contact maps](figures/direction_variation.png) show the redistribution at the twelve cell bases.

For the 4 mm sheets, resistance at each foot raises the peak by 1.99 K but narrows the range of cell means from 0.620 to 0.575 K. All twelve cells become warmer on average.

![Response to finite thermal resistance at the sheet feet](figures/contact_variation.png)


### Local heat paths

A sheet can carry heat into the plate and also return some heat to a neighbouring cell. The six clustered sheets return 36.90 W on the coarse grid. Alternating gaps reduce the return to 4.32 W and deliver 88.41 W through the feet. The [individual sheet balances](data/design/sheets) report both directions and the heat lost from exposed edges.

![Signed transfer on both broad faces and at each sheet foot for three layouts](figures/sheet_transfer.png)

The [medium-grid foot maps](figures/graded_feet.png) compare the two graded designs with their equal-gauge counterparts. At the first gap, the mean flux rises as each foot narrows, even though the integrated heat rate falls. [The changes by gap](data/field_integrals/graded_feet.csv) distinguish the two effects.

### How much active material is hot?

With 24 mm of added aluminium, the fraction of active material above 306 K falls from **26.70%** with six sheets to **20.89%** with eight. This corresponds to **332.2 cm³** on the fine grid. The [volume distributions](data/field_integrals/active_volume.csv) show the same ordering on all three grids. The temperature is a comparison level, with no safety rating attached. Six sheets still produce the smaller spread of cell means.

[![Fractions of the vertical columns above 306 K, with six and eight equal sheets](figures/active_height.png)](data/field_integrals/active_volume.csv)

[Recreate all three maps from released fields](REPRODUCE.md#rebuild-the-field-integrals-without-fluent).

## Reproduction

Python 3.11 or newer can verify the release directly from the root of a clean checkout.

~~~text
python verify.py
~~~

The standard-library check reconstructs cell averages and hot volumes, integrates the wetted surface and all 617,715 transverse faces, weights outlet temperatures and compares section and sheet balances. It also checks every design volume, the placement and thickness tables, and the one-transfer minimax responses against the web application. [Recompute the cell and sheet temperatures](REPRODUCE.md#recompute-the-cell-field-without-fluent) directly from the released contact data with Python and SciPy. [Full regeneration](REPRODUCE.md) uses Python 3.12 and Ansys Fluent 2025 R2 on Windows. The mesh generator constructs the three passages analytically. It needs no external CAD file. The native case and data pair accompany the course submission separately.

The reference calculation describes steady flow with constant properties, ideal thermal contacts and prescribed heat generation. No experimental measurements are used. The thermal predictions apply to the stated assumptions.

[Methods and literature](METHODS.md) · [Software and acknowledgements](ACKNOWLEDGEMENTS.md)
