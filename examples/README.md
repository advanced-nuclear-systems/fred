# FRED — Example Cases

This directory contains example and verification cases for the FRED fuel-performance code.

```
examples/
├── primitive_cases/        # Simple verification tests
│   └── gapclose_reopen/
└── ESFR_pin/               # Realistic full calculation chain
    ├── base_irradiation/
    ├── ULOF_transient/
    └── UTOP_transient/
```

---

## `primitive_cases/`

Simple single-physics or single-effect cases used for verification and regression
testing.  These are used in lieu of a more comprehensive automated testing and
integration process.

| Subfolder | Description |
|---|---|
| `gapclose_reopen/` | Demonstrates gap closure and reopening under cyclic thermal loading |

---

## `ESFR_pin/`

A realistic multi-step calculation chain for a MOX fuel pin representative of the
ESFR (European Sodium Fast Reactor) project.  The three cases are designed to be
run in sequence and together demonstrate the full FRED workflow:

```
base_irradiation  →  ULOF_transient
                  →  UTOP_transient
```

The base irradiation produces restart files (`rstfrd*`) that are used as the
starting point for each transient.  The base irradiation case (`base_irradiation/`)
contains the most complete explanation of the FRED input card format and is the
recommended starting point for new users.

| Subfolder | Description |
|---|---|
| `base_irradiation/` | Base irradiation of the ESFR pin from fresh fuel to 600 days at full power.  Full input card documentation in its own `README.md`. |
| `ULOF_transient/` | Unprotected Loss-Of-Flow (ULOF) transient initiated at 600 days, restarting from the end of the base irradiation. |
| `UTOP_transient/` | Unprotected Transient Over-Power (UTOP) initiated at 600 days, restarting from the end of the base irradiation. |
