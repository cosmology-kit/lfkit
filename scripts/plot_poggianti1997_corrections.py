import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path

import pyccl as ccl
from lfkit.style import apply_style, get_colors

from lfkit.corrections import make_poggianti_corrections
from lfkit.corrections import (
    POGGIANTI1997_PKG,
    available_pairs,
)
from lfkit.utils import load_packaged_csv

output_dir = Path("output") / "plots" / "poggianti1997"
output_dir.mkdir(parents=True, exist_ok=True)

apply_style()

colors = get_colors(3, scheme="both")

z = np.linspace(0.0, 3.5, 400)

# Cosmology used only for mapped E(z)
cosmo = ccl.Cosmology(
    Omega_c=0.27,
    Omega_b=0.045,
    h=0.67,
    sigma8=0.8,
    n_s=0.96,
)

# Discover available band/SED pairs from packaged CSV
ktab = load_packaged_csv("kcorr.csv", pkg=POGGIANTI1997_PKG)
pairs = available_pairs(ktab)

method = "pchip"
extrapolate = True

for band, gal_types in pairs.items():
    for gal_type in gal_types:
        fig, ax = plt.subplots()

        k_func, e_func_original = make_poggianti_corrections(
            band=band,
            gal_type=gal_type,
            cosmo=cosmo,
            original_z_for_e=True,
            method=method,
            extrapolate=extrapolate,
            e_model="poggianti",  # explicit (default anyway)
        )
        _, e_func_mapped = make_poggianti_corrections(
            band=band,
            gal_type=gal_type,
            cosmo=cosmo,
            original_z_for_e=False,
            method=method,
            extrapolate=extrapolate,
            e_model="poggianti",
        )

        K = k_func(z)
        E_original = e_func_original(z)
        E_mapped = e_func_mapped(z)

        KE_original = K + E_original
        KE_mapped = K + E_mapped

        # Plot
        ax.plot(z, K, label=r"$K(z)$", color=colors[1])
        ax.plot(z, E_original, label=r"$E(z)$ original", ls="--", color=colors[2])
        ax.plot(z, E_mapped, label=r"$E(z)$ mapped", ls="-", color=colors[2])
        ax.plot(z, KE_original, label=r"$K+E$ original", color=colors[0], ls="--")
        ax.plot(z, KE_mapped, label=r"$K+E$ mapped", color=colors[0], ls="-")

        ax.set_xlabel(r"Redshift $z$")
        ax.set_ylabel("Correction [mag]")
        ax.set_title(f"Poggianti 1997 — band: {band}, type: {gal_type}")
        ax.legend()

        plt.tight_layout()
        plt.savefig(
            output_dir / f"ke_pogg1997_band_{band}_type_{gal_type}.pdf",
            bbox_inches="tight",
        )
        plt.close(fig)
