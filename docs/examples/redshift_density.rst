.. |lfkitlogo| image:: /_static/logos/lfkit_logo-icon.png
   :alt: LFKit logo
   :width: 50px

|lfkitlogo| LF-weighted redshift density
========================================

Luminosity functions can be used to predict the redshift dependence
of magnitude-selected galaxy populations.

LFKit distinguishes the comoving number density of selected galaxies
from their volume-weighted redshift distribution.

For an apparent magnitude limit, the limiting absolute magnitude is

.. math::

   M_{\rm lim}(z) =
   m_{\rm lim}
   -5\log_{10}\left(\frac{D_L(z)}{\mathrm{Mpc}}\right)
   -25-K(z)-E(z).

The selected comoving number density is

.. math::

   n_{\rm gal}(z) =
   \int_{M_{\rm bright}}^{M_{\rm lim}(z)}
   \phi(M,z)\,\mathrm{d}M.

The ``lf_integrated_number_density`` function evaluates this
quantity directly. Its units follow the volume convention of
the supplied luminosity function.

Multiplying the number density by the differential comoving
volume and an additional redshift selection probability gives

.. math::

   \frac{\mathrm{d}N}{\mathrm{d}z}
   =
   n_{\rm gal}(z)
   \frac{\mathrm{d}V}{\mathrm{d}z}
   S(z).

The ``lf_weighted_redshift_density`` function applies a supplied
redshift or volume weight and optionally normalizes the result,

.. math::

   p(z) =
   \frac{\mathrm{d}N/\mathrm{d}z}
   {\int_{z_{\min}}^{z_{\max}}
   (\mathrm{d}N/\mathrm{d}z')\,\mathrm{d}z'}.

Normalization is performed over the supplied redshift range.

Luminosity distances and differential comoving volumes can be
evaluated using the cosmology utilities in ``lfkit.cosmology``
and supplied directly as arrays.

A physical survey prediction requires consistent luminosity
function and volume units, the appropriate survey footprint,
and any additional observational selection effects.

All examples below are executable via ``.. plot::``.


Magnitude-limited number density
--------------------------------

This example computes the comoving number density of galaxies
selected by different apparent magnitude limits.
No cosmological volume weighting or normalization is applied.
Fainter apparent magnitude limits retain more galaxies at a given
redshift.

.. plot::
   :include-source: True
   :width: 520

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from astropy.cosmology import Planck18

   from lfkit.cosmology import luminosity_distance_mpc
   from lfkit.models import evolving_schechter
   from lfkit.lf import lf_integrated_number_density

   LABEL_SIZE = 15
   TICK_SIZE = 13
   TITLE_SIZE = 17
   LEGEND_SIZE = 15

   lf_model = evolving_schechter
   lf_kwargs = {
       "phi_model": "linear_p",
       "phi_kwargs": {"phi_0_star": 1.0e-3, "p": 0.7},
       "m_star_model": "linear_q",
       "m_star_kwargs": {"m_0_star": -20.5, "q": 0.8, "z_ref": 0.1},
       "alpha_model": "constant",
       "alpha_kwargs": {"alpha": -1.1},
   }

   redshift = np.linspace(0.05, 1.5, 180)

   luminosity_distance = luminosity_distance_mpc(
       Planck18,
       redshift,
   )

   limits = [23.5, 24.5, 25.5]
   colors = cmr.take_cmap_colors("cmr.guppy", len(limits), cmap_range=(0.0, 0.2))

   fig, ax = plt.subplots(figsize=(7.0, 5.0))

   for m_lim, color in zip(limits, colors):
       number_density = lf_integrated_number_density(
           redshift,
           lf_model,
           m_lim=m_lim,
           m_bright=-24.0,
           luminosity_distance_mpc=luminosity_distance,
           n_m=800,
           lf_kwargs=lf_kwargs,
       )

       ax.plot(
           redshift,
           number_density,
           lw=3,
           color=color,
           label=rf"$m_{{\rm lim}}={m_lim}$",
       )

   ax.set_xlabel("Redshift $z$", fontsize=LABEL_SIZE)
   ax.set_ylabel(r"Number density [$\mathrm{Mpc}^{-3}$]", fontsize=LABEL_SIZE)
   ax.set_title("Magnitude-limited number density", fontsize=TITLE_SIZE)
   ax.tick_params(axis="both", labelsize=TICK_SIZE)
   ax.legend(frameon=True, fontsize=LEGEND_SIZE, loc="best")
   plt.tight_layout()


LF-weighted redshift trend
--------------------------

The weighted version multiplies the magnitude-integrated luminosity function by
a redshift or volume weight. Here we compare the normalized LF selection with
the normalized redshift distribution obtained using the differential
comoving volume of the Planck18 cosmology.

.. plot::
   :include-source: True
   :width: 520

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from astropy.cosmology import Planck18

   from lfkit.cosmology import (
       differential_comoving_volume,
       luminosity_distance_mpc,
   )
   from lfkit.models import evolving_schechter
   from lfkit.lf import lf_weighted_redshift_density

   LABEL_SIZE = 15
   TICK_SIZE = 13
   TITLE_SIZE = 17
   LEGEND_SIZE = 15

   lf_model = evolving_schechter
   lf_kwargs = {
       "phi_model": "linear_p",
       "phi_kwargs": {"phi_0_star": 1.0e-3, "p": 0.7},
       "m_star_model": "linear_q",
       "m_star_kwargs": {"m_0_star": -20.5, "q": 0.8, "z_ref": 0.1},
       "alpha_model": "constant",
       "alpha_kwargs": {"alpha": -1.1},
   }

   redshift = np.linspace(0.05, 1.5, 180)

   luminosity_distance = luminosity_distance_mpc(
       Planck18,
       redshift,
   )

   volume_weight = differential_comoving_volume(
       Planck18,
       redshift,
   )

   number_density = lf_weighted_redshift_density(
       redshift,
       lf_model,
       m_lim=24.0,
       m_bright=-24.0,
       luminosity_distance_mpc=luminosity_distance,
       volume_weight=1.0,
       normalize=True,
       n_m=800,
       lf_kwargs=lf_kwargs,
   )

   weighted_density = lf_weighted_redshift_density(
       redshift,
       lf_model,
       m_lim=24.0,
       m_bright=-24.0,
       luminosity_distance_mpc=luminosity_distance,
       volume_weight=volume_weight,
       normalize=True,
       n_m=800,
       lf_kwargs=lf_kwargs,
   )

   red = cmr.take_cmap_colors("cmr.guppy", 3, cmap_range=(0.0, 0.2))[1]
   blue = cmr.take_cmap_colors("cmr.guppy", 3, cmap_range=(0.8, 1.0))[1]

   fig, ax = plt.subplots(figsize=(7.0, 5.0))
   ax.plot(
       redshift,
       number_density,
       lw=3,
       color=red,
       label="LF selection only",
   )
   ax.plot(
       redshift,
       weighted_density,
       lw=3,
       color=blue,
       label="LF selection + comoving volume",
   )

   ax.set_xlabel("Redshift $z$", fontsize=LABEL_SIZE)
   ax.set_ylabel("Normalized redshift density", fontsize=LABEL_SIZE)
   ax.set_title("LF redshift density with volume weighting", fontsize=TITLE_SIZE)
   ax.tick_params(axis="both", labelsize=TICK_SIZE)
   ax.legend(frameon=True, fontsize=LEGEND_SIZE, loc="best")
   plt.tight_layout()


Cosmological volume and redshift selection
------------------------------------------

A survey redshift distribution can include both cosmological volume and
additional redshift-dependent selection effects. This example compares
differential comoving volume with the same volume multiplied by
an illustrative exponential selection function.

.. plot::
   :include-source: True
   :width: 520

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from astropy.cosmology import Planck18

   from lfkit.cosmology import (
       differential_comoving_volume,
       luminosity_distance_mpc,
   )
   from lfkit.models import evolving_schechter
   from lfkit.lf import lf_weighted_redshift_density

   LABEL_SIZE = 15
   TICK_SIZE = 13
   TITLE_SIZE = 17
   LEGEND_SIZE = 15

   lf_model = evolving_schechter
   lf_kwargs = {
       "phi_model": "linear_p",
       "phi_kwargs": {"phi_0_star": 1.0e-3, "p": 0.6},
       "m_star_model": "linear_q",
       "m_star_kwargs": {"m_0_star": -20.5, "q": 0.8, "z_ref": 0.1},
       "alpha_model": "constant",
       "alpha_kwargs": {"alpha": -1.1},
   }

   redshift = np.linspace(0.05, 1.8, 220)

   luminosity_distance = luminosity_distance_mpc(
       Planck18,
       redshift,
   )

   volume_weight = differential_comoving_volume(
       Planck18,
       redshift,
   )

   selection = np.exp(-redshift / 0.8)
   tapered_volume_weight = volume_weight * selection

   volume_trend = lf_weighted_redshift_density(
       redshift,
       lf_model,
       m_lim=24.5,
       m_bright=-24.0,
       luminosity_distance_mpc=luminosity_distance,
       volume_weight=volume_weight,
       normalize=True,
       n_m=800,
       lf_kwargs=lf_kwargs,
   )

   tapered_trend = lf_weighted_redshift_density(
       redshift,
       lf_model,
       m_lim=24.5,
       m_bright=-24.0,
       luminosity_distance_mpc=luminosity_distance,
       volume_weight=tapered_volume_weight,
       normalize=True,
       n_m=800,
       lf_kwargs=lf_kwargs,
   )

   red = cmr.take_cmap_colors("cmr.guppy", 3, cmap_range=(0.0, 0.2))[1]
   blue = cmr.take_cmap_colors("cmr.guppy", 3, cmap_range=(0.8, 1.0))[1]

   fig, ax = plt.subplots(figsize=(7.0, 5.0))
   ax.plot(redshift, volume_trend, lw=3, color=red, label=r"$\mathrm{d}V/\mathrm{d}z$")
   ax.plot(redshift, tapered_trend, lw=3, color=blue, label=r"$(\mathrm{d}V/\mathrm{d}z)e^{-z/0.8}$")

   ax.set_xlabel("Redshift $z$", fontsize=LABEL_SIZE)
   ax.set_ylabel("Normalized weighted trend", fontsize=LABEL_SIZE)
   ax.set_title("Effect of additional redshift selection", fontsize=TITLE_SIZE)
   ax.tick_params(axis="both", labelsize=TICK_SIZE)
   ax.legend(frameon=True, fontsize=LEGEND_SIZE, loc="best")
   plt.tight_layout()


Effect of photometric corrections
---------------------------------

K-corrections and evolution corrections modify the absolute magnitude
limit of a magnitude-selected galaxy population.

This example compares the normalized redshift distributions obtained
without photometric corrections, with K-corrections alone, and with
both K-corrections and evolution corrections.

The corrections are taken from the Poggianti (1997) elliptical galaxy
model in the B band. The luminosity function parameters are illustrative.

.. plot::
   :include-source: True
   :width: 520

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from astropy.cosmology import Planck18

   from lfkit.corrections import make_poggianti_corrections
   from lfkit.cosmology import (
       differential_comoving_volume,
       luminosity_distance_mpc,
   )
   from lfkit.models import evolving_schechter
   from lfkit.lf import lf_weighted_redshift_density

   LABEL_SIZE = 15
   TICK_SIZE = 13
   TITLE_SIZE = 17
   LEGEND_SIZE = 15

   redshift = np.linspace(0.05, 1.5, 220)

   distance = luminosity_distance_mpc(Planck18, redshift)
   volume = differential_comoving_volume(Planck18, redshift)

   k_correction, e_correction = make_poggianti_corrections(
       band="B",
       gal_type="E",
       cosmo=Planck18,
   )

   lf_kwargs = {
       "phi_model": "linear_p",
       "phi_kwargs": {"phi_0_star": 1.0e-3, "p": 0.7},
       "m_star_model": "linear_q",
       "m_star_kwargs": {"m_0_star": -20.5, "q": 0.8, "z_ref": 0.1},
       "alpha_model": "constant",
       "alpha_kwargs": {"alpha": -1.1},
   }

   scenarios = [
       ("No corrections", None, None),
       ("K-correction", k_correction, None),
       ("K + E corrections", k_correction, e_correction),
   ]

   colors = cmr.take_cmap_colors(
       "cmr.guppy", len(scenarios), cmap_range=(0.0, 1.0)
   )

   fig, ax = plt.subplots(figsize=(7.0, 5.0))

   for (label, k_corr, e_corr), color in zip(scenarios, colors):
       density = lf_weighted_redshift_density(
           redshift,
           evolving_schechter,
           m_lim=24.5,
           m_bright=-24.0,
           luminosity_distance_mpc=distance,
           volume_weight=volume,
           k_correction=k_corr,
           e_correction=e_corr,
           normalize=True,
           n_m=800,
           lf_kwargs=lf_kwargs,
       )

       ax.plot(redshift, density, lw=3, color=color, label=label)

   ax.set_xlabel("Redshift $z$", fontsize=LABEL_SIZE)
   ax.set_ylabel("Normalized redshift density", fontsize=LABEL_SIZE)
   ax.set_title("Effect of photometric corrections", fontsize=TITLE_SIZE)
   ax.tick_params(axis="both", labelsize=TICK_SIZE)
   ax.legend(frameon=True, fontsize=LEGEND_SIZE)
   plt.tight_layout()
