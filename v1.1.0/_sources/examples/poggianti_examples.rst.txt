.. |lfkitlogo| image:: /_static/logos/lfkit_logo-icon.png
   :alt: LFKit logo
   :width: 50px

|lfkitlogo| Poggianti (1997) examples
=====================================

This page provides basic, executable examples showing how to use
``make_poggianti_corrections`` to compute **k-corrections** :math:`k(z)`,
**e-corrections** :math:`e(z)`, and their sum :math:`k(z)+e(z)` using the
**Poggianti (1997) backend**.

Plotting examples below are executable via ``.. plot::``.


Basic Poggianti k(z), e(z), and k(z)+e(z)
-----------------------------------------

Compute :math:`k(z)`, :math:`e(z)`, and :math:`k(z)+e(z)` for a single band and
galaxy type.

.. plot::
   :include-source: True
   :width: 520

   import numpy as np
   import matplotlib.pyplot as plt
   from lfkit.style import apply_style, get_colors

   from lfkit.corrections import (
       evaluate_e_correction,
       evaluate_k_correction,
       evaluate_ke_correction,
       make_poggianti_corrections,
   )

   # Build Poggianti correction callables
   k_func, e_func = make_poggianti_corrections(band="V", gal_type="E")

   z = np.linspace(0.0, 1.5, 300)
   k = evaluate_k_correction(z, k_func)
   e = evaluate_e_correction(z, e_func)
   ke = evaluate_ke_correction(z, k_func, e_func)

   c_red    = get_colors(3)[1]
   c_blue   = get_colors(3, scheme="blue")[1]
   c_purple = get_colors(3, cmap_range=(0.35, 0.65))[1]

   apply_style()

   plt.figure(figsize=(7.0, 5.0))
   plt.plot(z, k, color=c_red,    label=r"$k(z)$")
   plt.plot(z, e, color=c_blue,   label=r"$e(z)$")
   plt.plot(z, ke, color=c_purple, label=r"$k(z)+e(z)$")
   plt.xlabel("Redshift $z$")
   plt.ylabel("Correction [mag]")
   plt.title("Poggianti (1997): $k(z)$ and $e(z)$")
   plt.legend()
   plt.tight_layout()


Galaxy type dependence: E vs Sc
-------------------------------

Compare two Poggianti galaxy types at fixed band.

.. plot::
   :include-source: True
   :width: 520

   import numpy as np
   import matplotlib.pyplot as plt
   from lfkit.style import apply_style, get_colors

   from lfkit.corrections import make_poggianti_corrections

   z = np.linspace(0.0, 1.5, 300)

   k_E, _ = make_poggianti_corrections(band="V", gal_type="E")
   k_Sc, _ = make_poggianti_corrections(band="V", gal_type="Sc")

   c_red  = get_colors(3)[1]
   c_blue = get_colors(3, scheme="blue")[1]

   apply_style()

   plt.figure(figsize=(7.0, 5.0))

   plt.plot(z, k_E(z), color=c_red,  label=r"$k(z): E$")
   plt.plot(z, k_Sc(z), color=c_blue, label=r"$k(z): Sc$")

   plt.xlabel("Redshift $z$")
   plt.ylabel("$k$-correction [mag]")
   plt.title("Poggianti (1997): galaxy-type dependence")
   plt.legend()
   plt.tight_layout()


Band dependence: B, V, R, I
---------------------------

Compare multiple Poggianti bands for a fixed galaxy type.

.. plot::
   :include-source: True
   :width: 620

   import numpy as np
   import matplotlib.pyplot as plt
   from lfkit.style import apply_style, get_colors

   from lfkit.corrections import make_poggianti_corrections

   z = np.linspace(0.0, 1.5, 300)
   bands = ["B", "V", "R", "I"]

   cols = get_colors(len(bands), scheme="both")

   apply_style()

   plt.figure(figsize=(8.0, 5.4))

   for band, c in zip(bands, cols):
       k_func, _ = make_poggianti_corrections(band=band, gal_type="E")
       plt.plot(z, k_func(z), color=c, label=f"${band}$")

   plt.xlabel("Redshift $z$")
   plt.ylabel("$k$-correction [mag]")
   plt.title("Poggianti (1997): band dependence (E)")
   plt.legend( loc="upper left")
   plt.tight_layout()


Compare Poggianti vs kcorrect in a shared band
----------------------------------------------

This example compares Poggianti (1997) :math:`k(z)` to kcorrect-based :math:`k(z)`
for the same nominal output band.

.. plot::
   :include-source: True
   :width: 620

   import numpy as np
   import matplotlib.pyplot as plt
   from lfkit.style import apply_style, get_colors

   from lfkit.corrections import (
       make_poggianti_corrections,
       make_kcorrect_correction,
   )

   z = np.linspace(0.0, 1.5, 300)

   # Poggianti curve
   k_pog_func, _ = make_poggianti_corrections(
       band="V",
       gal_type="E",
       method="pchip",
       extrapolate=True,
   )
   k_pog = k_pog_func(z)

   # kcorrect curve (anchored by a rest-frame color)
   k_kc_func = make_kcorrect_correction(
       response_out="bessell_V",
       color=("bessell_B", "bessell_V"),
       color_value=0.9,
       anchor_z0=True,
   )
   k_kc = k_kc_func(z)

   c_red  = get_colors(3)[1]

   apply_style()

   plt.figure(figsize=(8.0, 5.4))

   plt.plot(z, k_pog, ls="--", color=c_red,  label="Poggianti (1997)")
   plt.plot(z, k_kc, ls="-",  color=c_red, label="kcorrect (anchored)")

   plt.xlabel("Redshift $z$")
   plt.ylabel("$k$-correction [mag]")
   plt.title("Poggianti vs kcorrect (example)")
   plt.legend( loc="upper left")
   plt.tight_layout()


Loading the raw Poggianti tables (advanced)
-------------------------------------------

If you need the underlying tabulated data (e.g. for validation), you can load it
directly from the Poggianti backend.

.. code-block:: python

   from lfkit.corrections import load_poggianti1997_tables

   z_k, kcorr, z_e, ecorr = load_poggianti1997_tables(band="V", sed="E")

   print("k table:", z_k[:5], kcorr[:5])
   print("e table:", z_e[:5], ecorr[:5])


Cosmology-dependent evolution corrections
-----------------------------------------

The original Poggianti evolution corrections were computed using
a particular background cosmology.

LFKit can remap the evolution corrections to a different cosmology
by matching lookback times between the original and target cosmologies.

This example compares the original evolution corrections with those
remapped to the Planck18 and WMAP9 cosmologies.

The galaxy population model and photometric band are held fixed.

.. plot::
   :include-source: True
   :width: 620

   import numpy as np
   import matplotlib.pyplot as plt
   from lfkit.style import apply_style, get_colors

   from astropy.cosmology import Planck18, WMAP9

   from lfkit.corrections import (
       evaluate_e_correction,
       make_poggianti_corrections,
   )


   redshift = np.linspace(0.0, 1.5, 300)

   cosmologies = {
       "Original Poggianti": None,
       "Planck18": Planck18,
       "WMAP9": WMAP9,
   }

   colors = get_colors(len(cosmologies), scheme="both")

   apply_style()

   fig, axes = plt.subplots(
       2, 1,
       figsize=(8.0, 7.0),
       sharex=True,
       gridspec_kw={"height_ratios": [2, 1]},
   )

   _, e_original = make_poggianti_corrections(
       band="V",
       gal_type="E",
   )

   reference = evaluate_e_correction(redshift, e_original)

   for (label, cosmo), color in zip(cosmologies.items(), colors):
       _, e_func = make_poggianti_corrections(
           band="V",
           gal_type="E",
           cosmo=cosmo,
           original_z_for_e=cosmo is None,
       )

       correction = evaluate_e_correction(redshift, e_func)

       axes[0].plot(
           redshift,
           correction,
           color=color,
           label=label,
       )

       axes[1].plot(
           redshift,
           correction - reference,
           color=color,
       )

   axes[0].set_ylabel(
       r"$e(z)$ [mag]"
   )
   axes[0].set_title(
       "Cosmology-dependent evolution corrections",
   )
   axes[0].legend()

   axes[1].axhline(0.0, color="black", ls=":", alpha=0.5)
   axes[1].set_xlabel("Redshift $z$")
   axes[1].set_ylabel(
       r"$\Delta e(z)$ [mag]"
   )


   fig.tight_layout()


Rest-frame spectral energy distributions
-----------------------------------------

The packaged Poggianti data also include rest-frame spectral energy
distributions.

The ``extract_sed_spectrum`` function converts the tabulated wavelengths
to Angstroms and logarithmic fluxes to linear flux values.

The following example compares the eight spectral columns available
in the packaged SED table.

Each spectrum is normalized by its maximum flux to emphasize differences
in spectral shape rather than overall normalization.

.. plot::
   :include-source: True
   :width: 620

   import numpy as np
   import matplotlib.pyplot as plt
   from lfkit.style import apply_style

   from lfkit.corrections import (
       POGGIANTI1997_PKG,
       extract_sed_spectrum,
   )
   from lfkit.utils import load_packaged_csv

   sed_table = load_packaged_csv(
       "sed.csv",
       pkg=POGGIANTI1997_PKG,
   )

   columns = [
       "logF03",
       "logF04",
       "logF05",
       "logF06",
       "logF07",
       "logF08",
       "logF09",
       "logF10",
   ]

   apply_style(scheme="both", n_colors=len(columns))

   fig, ax = plt.subplots(figsize=(8.0, 5.5))

   for column in columns:
       wavelength, flux = extract_sed_spectrum(
           sed_table,
           column,
       )

       ax.plot(
           wavelength,
           flux / np.max(flux),
           lw=2,
           label=column,
       )

   ax.set_xscale("log")
   ax.set_yscale("log")
   ax.set_xlabel(
       r"Rest-frame wavelength [$\mathrm{\AA}$]",
   )
   ax.set_ylabel("Normalized flux")
   ax.set_title(
       "Poggianti (1997) spectral energy distributions",
   )
   ax.legend(ncol=2)

   fig.tight_layout()
