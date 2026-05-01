import sys
import os

# Allow running even if pyfred is not pip-installed (fall back to repo path).
script_dir = os.path.dirname(os.path.abspath(__file__))
fred_root = os.path.join(script_dir, "..", "..")
sys.path.insert(0, os.path.abspath(fred_root))

import pyfred

if __name__ == "__main__":

    case_dir = os.getcwd()
    data = pyfred.extract_data(case_dir)

    fig0 = pyfred.plot_centerline_fuel_temperature(data, time_unit="s")
    fig0.savefig(os.path.join(case_dir, "ref_results/tfin_centreline.png"), dpi=300)
    # fig0.savefig(os.path.join(case_dir, "tfin_centreline.pdf"))

    fig1 = pyfred.plot_gap_conductance(data, time_unit="s")
    fig1.savefig(os.path.join(case_dir, "ref_results/hgap_conductance.png"), dpi=300)
    # fig1.savefig(os.path.join(case_dir, "hgap_conductance.pdf"))

    fig2 = pyfred.plot_axial_swell(data, time_unit="s")
    fig2.savefig(os.path.join(case_dir, "ref_results/axial_swell.png"), dpi=300)
    # fig2.savefig(os.path.join(case_dir, "axial_swell.pdf"))

    print("=== All plots saved ===")