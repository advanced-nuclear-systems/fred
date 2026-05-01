# ESFR-SIMPLE — ULOF Transient (Unprotected Loss of Flow)

> **See also:** [`../base_irradiation/README.md`](../base_irradiation/README.md) for a full
> description of the `fred.inp` format, card numbering conventions, and all geometry/material
> options that are shared between the base irradiation and transient cases.

---

## 1. Phenomenon studied

This case simulates an **Unprotected Loss-of-Flow (ULOF)** accident on the ESFR-SMART fuel pin
following 600 days of base irradiation.

**Initiating event:** the primary pump fails and the flow coast-down is modelled with a
**10-second pump halving time** — i.e. the sodium flow rate (and hence the heat-removal
capacity) decays exponentially with a half-life of 10 s.  The reactor is assumed to remain
at power.

The transient is run for **43 s** (card 200000: `tend = 43.0 s`), the simulation will take approximately **6 hours**. 

The boundary conditions imposed on the pin are shown below:

| Power density | Coolant temperature | Gas plenum temperature |
|:---:|:---:|:---:|
| ![Power density](ref_results/power_density.png) | ![Coolant temperature](ref_results/coolant_temperature.png) | ![Gas plenum temperature](ref_results/gas_plenum_temperature.png) |

---

## 2. Boundary conditions

FRED is a **fuel-pin thermal-mechanics code**: it does not compute neutron flux or
sodium thermal-hydraulics internally.  The three time-dependent boundary conditions below
must be supplied by **external system codes** (e.g. a reactor-physics code for power and a
thermal-hydraulics code for sodium temperatures) and
are tabulated directly in `fred.inp`.

### Card 200001 — Clad outer temperature / sodium temperature ($T_{Na}$)

Each row gives one time point; the 20 columns that follow are the clad outer temperatures
(K) at each axial node (bottom → top).  During a ULOF, the sodium temperature rises as
the flow rate falls, producing the characteristic monotonic increase seen across all nodes.

```
200001    <time (s)>   T_node1   T_node2   …   T_node20
```

### Card 200006 — Gas plenum temperature ($T_{\text{ple}}$)

Each row gives one time point with a single temperature value (K) for the gas plenum.
During a ULOF, the plenum temperature follows the inlet sodium temperature and decreases
slightly as the flow coast-down reduces heat input from below.

```
200006    <time (s)>   T_plenum
```

### Card 200002 — Volumetric power density (W m⁻³)

Each row gives one time point; the 20 columns are the volumetric power density at each
axial node.  In a ULOF the neutron power decreases slightly due to reactivity feedback
(Doppler, sodium void, pin expansion), producing a gradual decay of the axial power profile.

```
200002    <time (s)>   Q_node1   Q_node2   …   Q_node20
```

> **These boundary conditions must be provided by coupled system-level codes.**
> They are not computed by FRED itself.

### Reference plots

| Quantity | Plot |
|---|---|
| Coolant / clad outer temperature vs time | ![T_Na](ref_results/coolant_temperature.png) |
| Gas plenum temperature vs time | ![T_ple](ref_results/gas_plenum_temperature.png) |
| Volumetric power density vs time | ![Power](ref_results/power_density.png) |

Plots produced by [`../plot_transient_bcs.py`](../plot_transient_bcs.py) (uses the
`fred-dev` conda environment).

### Result plots

| Quantity | Plot |
|---|---|
| Centreline fuel temperature vs time | ![T_fin](ref_results/tfin_centreline.png) |
| Gap conductance vs time | ![h_gap](ref_results/hgap_conductance.png) |
| Axial fuel swelling vs time | ![axial swell](ref_results/axial_swell.png) |

Plots produced by [`plot_results.py`](plot_results.py) (uses the `fred-dev` conda environment).

---

## 3. Restart mode

### Why restart?

The transient starts from a **pre-irradiated** pin state (geometry changes, gap closure,
fission-gas inventory, etc.) accumulated over the 600-day base irradiation.  A fresh-start
from as-fabricated geometry would be physically incorrect.

### Relevant cards

```
000001    INIT_MODE STATE_RESTART
000001    RESTART_STEP 000
```

| Card | Value | Meaning |
|---|---|---|
| `INIT_MODE` | `STATE_RESTART` | Read pin state from a restart file, then **reset time to zero** and restart output indexing from step 0 for a new transient. |
| `RESTART_STEP` | `000` | Read from the restart file indexed `000`, i.e. `rstfrd000000000000`. |

### What `INIT_MODE STATE_RESTART` does (from `main.f90`)

```fortran
else if(init_mode .eq. INIT_STATE_RESTART)then
    nnn = restart_step
    ! read y/yp from restart file, then reset time and output index
    call rstfrd('read ', t, nnn, yval, ypval)
    t   = 0.d0   ! <-- time reset to 0 for the new transient
    nnn = 0      ! <-- output counter reset to 0
    do i = 1,neq
        ypval(i) = 0.0d0
    end do
```

In contrast to `CONTINUE_RESTART` (which resumes from the saved time, used to extend a
run), `STATE_RESTART` **resets the clock and output counter to zero** while keeping the
full mechanical and thermal state of the pin.  This is the correct mode for initiating a
transient from an irradiated state.

The three available modes are:

| `INIT_MODE` value | Behaviour |
|---|---|
| `FRESH` | Start from as-fabricated geometry at $t = 0$ (no restart file read) |
| `STATE_RESTART` | Read pin state from `rstfrd<NNN>`; reset $t = 0$ and output index |
| `CONTINUE_RESTART` | Read pin state **and time** from `rstfrd<NNN>`; continue the run |

### `STATE_RESTART` vs `CONTINUE_RESTART`

`STATE_RESTART` reads the pin state (geometry, fission gas, stresses, etc.) from the
restart file, then **resets** time, output counter, and time-derivatives to zero:

```fortran
call rstfrd('read ', t, nnn, yval, ypval)
t        = 0.d0   ! clock reset → new transient starts at t = 0
nnn      = 0      ! output files re-indexed from outfrd000000000000
ypval(:) = 0.d0   ! time-derivatives zeroed; IDA re-solves consistent ICs
```

`CONTINUE_RESTART` reads everything — state, time, output counter, *and*
time-derivatives — and resumes exactly:

```fortran
call rstfrd('read ', t, nnn, yval, ypval)
! nothing is reset; t, nnn, ypval are all kept as read from file
```

| | `STATE_RESTART` | `CONTINUE_RESTART` |
|---|---|---|
| Pin state (y) | ✅ read from file | ✅ read from file |
| Time ($t$) | ❌ reset to 0 | ✅ kept from file |
| Output step (nnn) | ❌ reset to 0 | ✅ kept from file |
| Time-derivatives ($\dot{y}$) | ❌ zeroed (IDA re-solves) | ✅ kept from file |
| **Use case** | Start a **new transient** from an irradiated state | **Resume** an interrupted run |

For transient initiations from an irradiated pin, always use `STATE_RESTART`.
`CONTINUE_RESTART` is reserved for resuming a run that was interrupted mid-way.

### Preparing the restart file

The base irradiation ends at step **600**, producing `rstfrd000000000600`.  
This file must be **copied and re-indexed to step 0** before running the transient:

```bash
cp ../base_irradiation/rstfrd000000000600 rstfrd000000000000
```

With `RESTART_STEP 000`, FRED opens `rstfrd000000000000` to initialise the pin state.
