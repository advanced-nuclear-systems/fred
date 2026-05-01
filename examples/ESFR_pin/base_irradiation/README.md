# ESFR-SIMPLE T8.1 — Base Irradiation of a Fuel Pin

Base irradiation of a MOX fuel pin representative of the ESFR (European Sodium Fast Reactor) project.
The pin is irradiated from fresh fuel to 600 days of full-power operation. 

Note that this simulation takes approximately 5 hours. 

---

## Case Summary

| Parameter | Value |
|---|---|
| Fuel material | MOX (mixed U–Pu oxide) |
| Cladding material | T91 martensitic steel |
| Gap fill gas | Helium |
| Active fuel length | 1.0 m (20 × 50 mm axial nodes) |
| Irradiation duration | 600 days (5.184 × 10⁷ s) |

---

## Physics Options (Card 000001)

Each option is activated by listing its keyword on a card numbered `000001`.

| Keyword | Value | Description |
|---|---|---|
| `FGR` | — | Enable fission gas release model |
| `FUEL_CREEP` | — | Enable fuel thermal/irradiation creep |
| `FUEL_SWEL` | 0.8 | Enable fuel solid swelling; multiplier of 0.8 applied to the swelling correlation |
| `CLAD_CREEP` | — | Enable cladding thermal and irradiation creep |
| `CLAD_PLAS` | — | Enable cladding plasticity |
| `VERBOSITY` | 2 | Console output verbosity level (1 = minimal, 10 = maximum; default 1) |
| `MAXNEF_IDA` | 100 | Maximum number of error-test failures per time step allowed by the IDA solver (default 10) |
| `MAXCOR_IDA` | 40 | Maximum number of nonlinear corrector iterations per time step in IDA (default 4) |

---

## Initial Temperature (Card 000002)

| Variable | Symbol | Value | Unit | Description |
|---|---|---|---|---|
| `tem0` | $T_0$ | 668.0 | K | Uniform initial temperature of the entire pin at $t = 0$ (≈ 395 °C, sodium inlet temperature) |

---

## Axial Discretisation (Card 000003)

| Variable | Symbol | Value | Unit | Description |
|---|---|---|---|---|
| `dz0` | $\Delta z$ | 0.05 | m | Uniform height of each axial finite-volume node |
| `nz` | $n_z$ | 20 | — | Number of axial nodes; active length = $n_z \times \Delta z = 1.0$ m |

---

## Fuel Pellet (Card 100001)

The pellet is annular (hollow centre) MOX.  
Derived inner cladding radius: $r_{ci} = r_{fo} + \delta_{gap} = 4.680 + 0.155 = 4.835$ mm.

| Variable | Symbol | Value | Unit | Description |
|---|---|---|---|---|
| `fmat` | — | `mox` | — | Fuel material identifier; selects MOX property correlations |
| `fden` | $\rho_{f,0}$ | 10 542 | kg m⁻³ | Initial (as-fabricated) fuel density |
| `pucont` | $y_{Pu}$ | 0.1799 | — | Plutonium content (mass fraction; 17.99 % Pu) |
| `rfi` | $r_{fi,0}$ | 1.56 × 10⁻³ | m | Fuel pellet inner (central void) radius = 1.560 mm |
| `rfo` | $r_{fo,0}$ | 4.68 × 10⁻³ | m | Fuel pellet outer radius = 4.680 mm (diameter 9.36 mm) |
| `ruff` | $\bar{R}_{a,f}$ | 2.0 × 10⁻⁶ | m | Arithmetic mean surface roughness of the fuel outer surface = 2 µm |
| `stoch` | O/M | 1.97 | — | Initial fuel oxygen-to-metal (stoichiometry) ratio (slightly sub-stoichiometric) |
| `nf` | $n_f$ | 22 | — | Number of radial finite-volume nodes in the fuel pellet |

---

## Gas Gap (Card 100002)

| Variable | Symbol | Value | Unit | Description |
|---|---|---|---|---|
| `gmat` | — | `he` | — | Gap fill gas; `he` = helium, `ar` = argon |
| `dgap` | $\delta_{gap,0}$ | 1.55 × 10⁻⁴ | m | Initial (cold) radial gap width = 0.155 mm |
| `pin` | $p_{gas,0}$ | 0.1 | MPa | Initial gas fill (plenum) pressure at fabrication |
| `vpl` | $V_{pl}$ | 7.19 × 10⁻⁵ | m³ | Gas plenum volume (reservoir for fission gases) |

---

## Cladding Tube (Card 100003)

Inner cladding radius (derived): $r_{ci,0} = r_{fo,0} + \delta_{gap,0} = 4.835$ mm.  
Cladding thickness: $t_c = r_{co,0} - r_{ci,0} = 5.335 - 4.835 = 0.500$ mm.

| Variable | Symbol | Value | Unit | Description |
|---|---|---|---|---|
| `cmat` | — | `t91` | — | Cladding material identifier; `t91` = T91 9Cr–1Mo martensitic steel, `aim1` = AIM1 |
| `rco` | $r_{co,0}$ | 5.335 × 10⁻³ | m | Outer cladding radius = 5.335 mm (diameter 10.670 mm) |
| `roc0` | $\rho_{c,0}$ | 7790 | kg m⁻³ | Initial cladding density |
| `rufc` | $\bar{R}_{a,c}$ | 2.0 × 10⁻⁶ | m | Arithmetic mean surface roughness of the cladding inner surface = 2 µm |
| `nc` | $n_c$ | 5 | — | Number of radial finite-volume nodes in the cladding |

---

## Time Control (Card 200000)

| Variable | Symbol | Value | Equivalent | Description |
|---|---|---|---|---|
| `tend` | $t_{end}$ | 5.184 × 10⁷ | s (600 days) | End time of the simulation |
| `dtout` | $\Delta t_{out}$ | 86 400 | s (1 day) | Time interval between output snapshots written to file |
| `hmax` | $h_{max}$ | 180 | s (3 min) | Maximum internal time-step size allowed by the IDA solver |

---

## Cladding Outer Temperature vs Time (Card 200001)

Prescribed boundary condition: outer cladding temperature at each of the 20 axial nodes as a function of time.
Values are in Kelvin; the table is linearly interpolated by the solver between the listed time points.
Axial node 1 is at the bottom of the pin (coolant inlet side, coolest); node 20 is at the top (outlet side, hottest).

| Time | Equivalent | Axial range (nodes 1 → 20) |
|---|---|---|
| 0.000 × 10⁰ s | 0 h (pre-start) | 668.0 K uniform (pin at rest, sodium inlet temperature) |
| 3.600 × 10³ s | 1 h (ramp start) | 668.0 K uniform (power not yet raised) |
| 8.640 × 10⁴ s | 1 day | 668.5 K (inlet) → 824.3 K (outlet) |
| 2.592 × 10⁷ s | 300 days | 669.2 K (inlet) → 824.2 K (outlet) |
| 5.184 × 10⁷ s | 600 days | 669.9 K (inlet) → 824.0 K (outlet) |

---

## Volumetric Power Density vs Time (Card 200002)

Prescribed internal heat source in the fuel at each axial node as a function of time (W m⁻³).
An axially shaped neutron flux profile is imposed; central nodes carry the highest power.

| Time | Equivalent | Peak axial node power density |
|---|---|---|
| 0.000 × 10⁰ s | 0 h | 0 W m⁻³ (pin cold state) |
| 3.600 × 10³ s | 1 h | 0 W m⁻³ (before warm up) |
| 8.640 × 10⁴ s | 1 day | ≈ 6.93 × 10⁸ W m⁻³ (node 13, peak) |
| 2.592 × 10⁷ s | 300 days | ≈ 6.86 × 10⁸ W m⁻³ (node 13, peak) |
| 5.184 × 10⁷ s | 600 days | ≈ 6.75 × 10⁸ W m⁻³ (node 13, peak) |


---

## Fuel Creep Rate Law Constants (Card 200003)

The fuel creep rate follows:

$$\dot{\varepsilon}_{cr} = C_1 \cdot \sigma^{C_2} \cdot \exp\!\left(-\frac{C_3}{R T}\right)$$

where $\sigma$ is the Von Mises effective stress (Pa), $T$ is temperature (K), and $R$ is the universal gas constant (J mol⁻¹ K⁻¹).

| Variable | Symbol | Value | Description |
|---|---|---|---|
| `C1` | $C_1$ | 1.0 × 10⁻³⁶ | Pre-exponential creep coefficient |
| `C2` | $C_2$ | 1.0 | Stress exponent |
| `C3` | $C_3$ | 0.0 | Activation energy (J mol⁻¹); 0.0 disables temperature dependence |

---

## Fuel Stoichiometry vs Burnup (Card 200004)

Tabulated O/M ratio as a function of fuel burnup; linearly interpolated.

| Burnup (MWd kgU⁻¹) | O/M ratio |
|---|---|
| 0 | 1.97 |
| 100 | 1.97 |

The O/M ratio is held constant.

---

## Coolant Pressure (Card 200005)

| Variable | Symbol | Value | Unit | Description |
|---|---|---|---|---|
| `press` | $p_{cool}$ | 0.2 | MPa | External (coolant-side) pressure acting on the outer cladding surface |

---

## Gas Plenum Temperature vs Time (Card 200006)

Temperature of the gas plenum used to calculate the gas equation of state and plenum pressure evolution.

| Time | Equivalent | Plenum temperature |
|---|---|---|
| 0.000 × 10⁰ s | 0 h | 668.00 K |
| 3.600 × 10³ s | 1 h | 668.00 K |
| 8.640 × 10⁴ s | 1 day | 668.50 K |
| 2.592 × 10⁷ s | 300 days | 669.19 K |
| 5.184 × 10⁷ s | 600 days | 669.85 K |

---

## Running the Case

### 1. Execute FRED

Run the simulation from the case directory:

```bash
bash run.sh
```

> **Note:** This simulation takes approximately 5 hours to complete.

### 2. Expected outputs

#### Output snapshots — `outfrd*`

FRED writes one output file per snapshot interval.  With `dtout = 86400 s` (1 day)
and `tend = 5.184 × 10⁷ s` (600 days), the run produces **601 files**:

```
outfrd000000000000   ← t = 0 d (initial state)
outfrd000000000001   ← t = 1 d
...
outfrd000000000600   ← t = 600 d (end of irradiation)
```

Each file contains a full snapshot of all field variables (temperatures, radii,
gap conductance, stresses, …) at that instant.  The output interval is set by
the `dtout` parameter on the **Time Control card (Card 200000)** in `fred.inp`.

#### Restart files — `rstfrd*`

Alongside the output snapshots, FRED writes human readable restart files (`rstfrd000000000000`
to `rstfrd000000000600`) at the same interval.  These allow a subsequent transient
calculation to resume from any saved state without re-running the base irradiation.
The restart frequency is also controlled by `dtout`.

### 3. Post-processing with pyfred

Once the run is complete, extract data and generate plots with:

```bash
python3 plot_results.py
```

`plot_results.py` uses the `pyfred` package to:

1. Read all `outfrd*` files and assemble time-series arrays (`pyfred.extract_data`).
2. Plot the **fuel centreline (inner-surface) temperature** vs time for all 20 axial nodes → `tfin_centreline.png / .pdf`
3. Plot the **total gap conductance** vs time for all 20 axial nodes → `hgap_conductance.png / .pdf`
4. Plot the **total axial fuel elongation** vs time → `axial_swell.png / .pdf`

### 4. Verification against reference results

Compare your output against the reference files in `ref_results/`:

| Your file | Reference |
|---|---|
| `outfrd000000000600` | `ref_results/outfrd000000000600` |
| `tfin_centreline.png` | `ref_results/tfin_centreline.png` |
| `hgap_conductance.png` | `ref_results/hgap_conductance.png` |
| `axial_swell.png` | `ref_results/axial_swell.png` |

The final output file `outfrd000000000600` and all three plots should match the
reference results to within numerical precision.  Visible differences in the plots
or significant deviations in field values indicate a problem with the build or
input deck.

