.. |lfkitlogo| image:: /_static/logos/lfkit_logo-icon.png
   :alt: LFKit logo
   :width: 50px

|lfkitlogo| LF-weighted redshift density
========================================

This page shows how to convert a luminosity function into a redshift-dependent
selection or weighting factor.

The redshift density functions in ``lfkit.lf`` are useful when constructing
LF-dependent redshift trends for survey forecasting. They combine an apparent
magnitude limit with luminosity distances, integrate the luminosity function
over the visible absolute magnitude range, and can optionally apply a
redshift or volume weight.

Luminosity distances and volume weights can be supplied directly as arrays
evaluated using the cosmology utilities in ``lfkit.cosmology``.

This is not required to be a complete survey :math:`n(z)` by itself. It is the
LF-dependent ingredient that can be combined with survey geometry, volume
weights, or tomography code.

All examples below are executable via ``.. plot::``.


Magnitude-limited LF redshift density
-------------------------------------

This example computes the luminosity function number density selected
by an apparent magnitude limit and normalizes its redshift dependence.
A unit volume weight isolates the luminosity function contribution from
cosmological volume effects.

.. plot::
   :include-source: True
   :width: 520

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from astropy.cosmology import Planck18

   from lfkit.cosmology import luminosity_distance_mpc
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

   limits = [23.5, 24.5, 25.5]
   colors = cmr.take_cmap_colors("cmr.guppy", len(limits), cmap_range=(0.0, 0.2))

   fig, ax = plt.subplots(figsize=(7.0, 5.0))

   for m_lim, color in zip(limits, colors):
       number_density = lf_weighted_redshift_density(
           redshift,
           lf_model,
           m_lim=m_lim,
           m_bright=-24.0,
           luminosity_distance_mpc_fn=luminosity_distance,
           volume_weight_fn=1.0,
           normalize=True,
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
   ax.set_ylabel("Normalized LF selection", fontsize=LABEL_SIZE)
   ax.set_title("Magnitude-limited LF redshift density", fontsize=TITLE_SIZE)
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
       luminosity_distance_mpc_fn=luminosity_distance,
       volume_weight_fn=1.0,
       normalize=True,
       n_m=800,
       lf_kwargs=lf_kwargs,
   )

   weighted_density = lf_weighted_redshift_density(
       redshift,
       lf_model,
       m_lim=24.0,
       m_bright=-24.0,
       luminosity_distance_mpc_fn=luminosity_distance,
       volume_weight_fn=volume_weight,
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
physical differential comoving volume with the same volume multiplied by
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
       luminosity_distance_mpc_fn=luminosity_distance,
       volume_weight_fn=volume_weight,
       normalize=True,
       n_m=800,
       lf_kwargs=lf_kwargs,
   )

   tapered_trend = lf_weighted_redshift_density(
       redshift,
       lf_model,
       m_lim=24.5,
       m_bright=-24.0,
       luminosity_distance_mpc_fn=luminosity_distance,
       volume_weight_fn=tapered_volume_weight,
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
