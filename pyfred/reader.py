"""
pyfred.reader
=============
Parse FRED outfrd* output files into NumPy arrays.

The FRED output format uses a fixed 27-character label field followed by
space-separated floating-point values.  Labels for axial+radial variables
embed the axial index as "iz: N" (1-based).

Array shapes returned by extract_data()
----------------------------------------
- Scalar per-timestep quantities  (e.g. gpres, rof0):  (nt,)
- Axial quantities                (e.g. tfin, hgap):   (nt, nz)
- Axial + radial quantities       (e.g. temperature):  (nt, nz, nr)

The special key ``'z'`` has shape (nz,) because axial-node centres do not
change with time.
"""

import glob
import os
import re

import numpy as np

# ---------------------------------------------------------------------------
# Label → Python key mapping.
# The keys match the exact stripped content of the first 27 characters of
# each output line (unit specifier included).  Radial lines additionally
# contain "iz: N"; the base label (before "iz:") is used for lookup.
# ---------------------------------------------------------------------------
_LABEL_MAP = {
    # -- scalars (one value per timestep) -----------------------------------
    "time (s)":      "time_s",
    "time (d)":      "time_d",
    "rof0 (kg/m3)":  "rof0",
    "fggen (cm3)":   "fggen",
    "fgrel (cm3)":   "fgrel_cm3",
    "fgrel (%)":     "fgrel_pct",
    "gpres (MPa)":   "gpres",
    # -- axial (nz values per timestep) -------------------------------------
    "z (m)":          "z",
    "tfin (C)":       "tfin",
    "tfout (C)":      "tfout",
    "tcin (C)":       "tcin",
    "tcout (C)":      "tcout",
    "rfi (m)":        "rfi",
    "rfo (m)":        "rfo",
    "rci (m)":        "rci",
    "rco (m)":        "rco",
    "dzf (m)":        "dzf",
    "dzc (m)":        "dzc",
    "reloc (-)":      "reloc",
    "qv (W/m3)":      "qv",
    "ql (W/cm)":      "ql",
    "ql2 (W/cm)":     "ql2",
    "bup (MWd/kg)":   "bup",
    "gap (m)":        "gap",
    "gapth (m)":      "gapth",
    "hgap (W/m2K)":   "hgap",
    "hgap1 (W/m2K)":  "hgap1",
    "hgap2 (W/m2K)":  "hgap2",
    "hgap3 (W/m2K)":  "hgap3",
    "ajump (m)":      "ajump",
    "gask (W/m-K)":   "gask",
    "pfc (MPa)":      "pfc",
    # -- axial + radial base labels (nz × nr values per timestep) -----------
    "r (m)":           "r",
    "temperature (C)": "temperature",
    "sig h (MPa)":     "sig_h",
    "sig r (MPa)":     "sig_r",
    "sig z (MPa)":     "sig_z",
}

# Regex to detect and extract "iz: N" (handles single and double-digit N).
_IZ_RE = re.compile(r"\biz:\s*(\d+)", re.IGNORECASE)

# Scalars: only one value expected per timestep line.
_SCALAR_KEYS = {
    "time_s", "time_d", "rof0", "fggen", "fgrel_cm3", "fgrel_pct", "gpres"
}


def _parse_line(line: str):
    """
    Parse a single output line.

    Returns
    -------
    (key: str, iz: int | None, values: list[float])
        ``iz`` is 0-based; ``None`` for non-radial lines.
    Returns ``None`` for separator lines, blank lines, or unrecognised labels.
    """
    # Skip blank and separator lines.
    stripped = line.rstrip("\n")
    if not stripped or stripped.lstrip().startswith("-"):
        return None

    label_raw = stripped[:27]
    value_str = stripped[27:]
    if not value_str.strip():
        return None

    label = label_raw.strip()

    # Check for iz: pattern (axial + radial lines).
    iz_match = _IZ_RE.search(label)
    if iz_match:
        iz_1based = int(iz_match.group(1))
        base_label = label[: iz_match.start()].strip()
    else:
        iz_1based = None
        base_label = label

    key = _LABEL_MAP.get(base_label)
    if key is None:
        return None  # unknown variable — skip

    try:
        values = [float(v) for v in value_str.split()]
    except ValueError:
        return None

    if not values:
        return None

    iz = (iz_1based - 1) if iz_1based is not None else None
    return key, iz, values


def extract_data(case_dir: str) -> dict:
    """
    Read all outfrd* files from *case_dir* and return a dictionary of NumPy
    arrays with the following shapes:

    ===================== ============= ======================================
    Key                   Shape         Description
    ===================== ============= ======================================
    ``time_s``            (nt,)         Time [s]
    ``time_d``            (nt,)         Time [d]
    ``rof0``              (nt,)         Initial fuel density [kg/m³]
    ``fggen``             (nt,)         Fission gas generated [cm³]
    ``fgrel_cm3``         (nt,)         Fission gas released [cm³]
    ``fgrel_pct``         (nt,)         Fission gas released [%]
    ``gpres``             (nt,)         Gas plenum pressure [MPa]
    ``z``                 (nz,)         Axial node centres [m]  (constant)
    ``tfin``              (nt, nz)      Fuel inner surface temperature [°C]
    ``tfout``             (nt, nz)      Fuel outer surface temperature [°C]
    ``tcin``              (nt, nz)      Clad inner surface temperature [°C]
    ``tcout``             (nt, nz)      Clad outer surface temperature [°C]
    ``rfi``               (nt, nz)      Fuel inner radius [m]
    ``rfo``               (nt, nz)      Fuel outer radius [m]
    ``rci``               (nt, nz)      Clad inner radius [m]
    ``rco``               (nt, nz)      Clad outer radius [m]
    ``dzf``               (nt, nz)      Axial fuel node height [m]
    ``dzc``               (nt, nz)      Axial clad node height [m]
    ``reloc``             (nt, nz)      Fuel relocation [-]
    ``qv``                (nt, nz)      Volumetric power density [W/m³]
    ``ql``                (nt, nz)      Linear power [W/cm]
    ``ql2``               (nt, nz)      Linear power (fuel only) [W/cm]
    ``bup``               (nt, nz)      Burnup [MWd/kgU]
    ``gap``               (nt, nz)      Mechanical gap width [m]
    ``gapth``             (nt, nz)      Thermal gap width [m]
    ``hgap``              (nt, nz)      Total gap conductance [W/m²·K]
    ``hgap1``             (nt, nz)      Gap conductance – gas conduction [W/m²·K]
    ``hgap2``             (nt, nz)      Gap conductance – radiation [W/m²·K]
    ``hgap3``             (nt, nz)      Gap conductance – contact [W/m²·K]
    ``ajump``             (nt, nz)      Temperature-jump distance [m]
    ``gask``              (nt, nz)      Gap gas thermal conductivity [W/m·K]
    ``pfc``               (nt, nz)      Pellet–cladding contact pressure [MPa]
    ``r``                 (nt, nr)      Radial node positions [m]
    ``temperature``       (nt, nz, nr)  Temperature field [°C]
    ``sig_h``             (nt, nz, nr)  Hoop stress [MPa]
    ``sig_r``             (nt, nz, nr)  Radial stress [MPa]
    ``sig_z``             (nt, nz, nr)  Axial stress [MPa]
    ===================== ============= ======================================

    Parameters
    ----------
    case_dir : str
        Path to the FRED run directory containing ``outfrd*`` files.

    Returns
    -------
    dict
        Dictionary mapping variable names to NumPy arrays.

    Raises
    ------
    FileNotFoundError
        If no ``outfrd*`` files are found.
    ValueError
        If no timestep data could be parsed.
    """
    outfrd_files = sorted(glob.glob(os.path.join(case_dir, "outfrd*")))
    if not outfrd_files:
        raise FileNotFoundError(f"No outfrd* files found in: {case_dir}")

    # Each entry is one timestep: maps key -> list[float] (scalar/axial)
    # or key -> dict{iz_0based -> list[float]} (radial).
    timesteps: list[dict] = []
    current: dict | None = None

    for file_path in outfrd_files:
        with open(file_path, "r") as fh:
            for line in fh:
                parsed = _parse_line(line)
                if parsed is None:
                    continue
                key, iz, values = parsed

                if key == "time_s":
                    current = {}
                    timesteps.append(current)

                if current is None:
                    # Lines before the first time stamp — skip.
                    continue

                if iz is not None:
                    # Axial + radial block: accumulate rows by iz index.
                    if key not in current:
                        current[key] = {}
                    current[key][iz] = values
                else:
                    current[key] = values

    if not timesteps:
        raise ValueError(
            f"No timestep data found in the outfrd* files under: {case_dir}"
        )

    # ------------------------------------------------------------------
    # Convert accumulated lists → NumPy arrays.
    # ------------------------------------------------------------------
    result: dict[str, np.ndarray] = {}
    nt = len(timesteps)

    # Collect all keys present across all timesteps.
    all_keys: set[str] = set()
    for step in timesteps:
        all_keys.update(step.keys())

    for key in all_keys:
        # Gather the per-timestep data (may be None for missing steps).
        step_data = [step.get(key) for step in timesteps]
        first = next((d for d in step_data if d is not None), None)
        if first is None:
            continue

        if isinstance(first, dict):
            # ---- axial + radial: {iz: [nr floats]} ----------------
            nz = max(iz for d in step_data if d for iz in d) + 1
            nr = max(len(v) for d in step_data if d for v in d.values())
            arr = np.full((nt, nz, nr), np.nan)
            for it, step in enumerate(step_data):
                if step is not None:
                    for iz_idx, vals in step.items():
                        arr[it, iz_idx, : len(vals)] = vals
            result[key] = arr

        elif len(first) == 1:
            # ---- scalar: single float per timestep ----------------
            result[key] = np.array(
                [step[key][0] if step.get(key) else np.nan for step in timesteps]
            )

        else:
            # ---- axial: nz floats per timestep --------------------
            nz = len(first)
            arr = np.full((nt, nz), np.nan)
            for it, step in enumerate(step_data):
                if step is not None:
                    arr[it, : len(step)] = step
            result[key] = arr

    # z (axial node centres) is constant in time: collapse to 1D.
    if "z" in result and result["z"].ndim == 2:
        result["z"] = result["z"][0]

    return result
