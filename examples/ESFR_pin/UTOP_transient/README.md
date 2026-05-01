# ESFR-SIMPLE — UTOP Transient (Unprotected Transient Over-Power)

> **See also:** [`../base_irradiation/README.md`](../base_irradiation/README.md) for a full
> description of the `fred.inp` format, card numbering conventions, and all geometry/material
> options that are shared between the base irradiation and transient cases.


> **See also:** [`../ULOF_transient/README.md`](../ULOF_transient/README.md) for a full
> description of the `fred.inp` format for restarts from transients.


---

## 1. Phenomenon studied

This case simulates an **Unprotected Transient Over-Power (UTOP)** accident on the
ESFR-SMART fuel pin following 600 days of base irradiation.

**Initiating event:** a control-rod withdrawal (or equivalent positive reactivity insertion)
adds **+280 pcm** of reactivity.  The reactor is assumed to remain unprotected (no scram),
so the neutron power rises above the nominal level.  The resulting increase in fuel and
cladding temperatures drives thermomechanical responses including fuel thermal expansion,
gap behaviour changes, and cladding stress evolution.

The transient is run for **1000 s** (card 200000: `tend = 1000.0 s`) and will take approximately **2 hours**. 

The boundary conditions imposed on the pin are shown below:

| Power density | Coolant temperature | Gas plenum temperature |
|:---:|:---:|:---:|
| ![Power density](ref_results/power_density.png) | ![Coolant temperature](ref_results/coolant_temperature.png) | ![Gas plenum temperature](ref_results/gas_plenum_temperature.png) |

Boundary condition plots produced by [`../plot_transient_bcs.py`](../plot_transient_bcs.py) (uses the
`fred-dev` conda environment).

### Result plots

| Quantity | Plot |
|---|---|
| Centreline fuel temperature vs time | ![T_fin](ref_results/tfin_centreline.png) |
| Gap conductance vs time | ![h_gap](ref_results/hgap_conductance.png) |
| Axial fuel swelling vs time | ![axial swell](ref_results/axial_swell.png) |

Plots produced by [`plot_results.py`](plot_results.py) (uses the `fred-dev` conda environment).

---