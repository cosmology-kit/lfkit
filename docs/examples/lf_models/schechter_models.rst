.. |lfkitlogo| image:: /_static/logos/lfkit_logo-icon.png
   :alt: LFKit logo
   :width: 50px

|lfkitlogo| Schechter family models
===================================

The Schechter family contains luminosity functions with a power law faint end
and a bright-end cutoff. These models are commonly used when the abundance of
faint galaxies rises approximately as a power law, while the most luminous
galaxies are exponentially rare.

Standard Schechter luminosity function
--------------------------------------

A Schechter luminosity function can be evaluated directly using
:func:`lfkit.lf.models.schechter.schechter`.
The function returns :math:`\Phi(M)` for the supplied model parameters.

The Schechter luminosity function is evaluated in absolute magnitude. A
secondary *x*-axis can show the corresponding apparent magnitude at a fixed
luminosity distance using the LFKit magnitude converters.

.. plot::
   :include-source: True
   :width: 560

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from lfkit.lf.models.schechter import schechter, double_schechter
   from lfkit.photometry.magnitudes import (
       apparent_magnitude_from_luminosity_distance,
       absolute_magnitude_from_luminosity_distance,
   )


   LABEL_SIZE = 15
   TICK_SIZE = 13
   TITLE_SIZE = 17

   phi_star = 1.0e-3
   m_star = -20.5
   alpha = -1.1

   luminosity_distance_mpc = 3500.0
   absolute_mag = np.linspace(-24.0, -14.0, 500)
   phi = schechter(
       absolute_mag,
       phi_star=phi_star,
       m_star=m_star,
       alpha=alpha,
   )

   fig, ax = plt.subplots(figsize=(7.2, 5.0))
   ax.plot(
       absolute_mag,
       phi,
       lw=3,
       color=cmr.take_cmap_colors("cmr.guppy", 3, cmap_range=(0.0, 0.2))[1],
   )

   secax = ax.secondary_xaxis(
       "top",
       functions=(
           lambda absolute_mag: apparent_magnitude_from_luminosity_distance(
               absolute_mag,
               luminosity_distance_mpc,
           ),
           lambda apparent_mag: absolute_magnitude_from_luminosity_distance(
               apparent_mag,
               luminosity_distance_mpc,
           ),
       ),
   )

   ax.set_yscale("log")
   ax.invert_xaxis()
   ax.set_xlabel("Absolute magnitude $M$", fontsize=LABEL_SIZE)
   ax.set_ylabel(
       r"$\Phi(M)$ [$\mathrm{Mpc}^{-3}\,\mathrm{mag}^{-1}$]",
       fontsize=LABEL_SIZE,
   )
   ax.set_title("Schechter luminosity function", fontsize=TITLE_SIZE, pad=0.5)
   ax.tick_params(axis="both", labelsize=TICK_SIZE)

   secax.set_xlabel("Apparent magnitude $m$", fontsize=LABEL_SIZE)
   secax.tick_params(axis="x", labelsize=TICK_SIZE)

   plt.tight_layout()


Comparing Schechter slopes
--------------------------

Changing :math:`\alpha` modifies the faint-end behaviour of the luminosity
function. More negative values of :math:`\alpha` produce a steeper rise toward
faint magnitudes.

.. plot::
   :include-source: True
   :width: 520

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from lfkit.lf.models.schechter import schechter, double_schechter

   LABEL_SIZE = 15
   TICK_SIZE = 13
   TITLE_SIZE = 17
   LEGEND_SIZE = 15

   absolute_mag = np.linspace(-24.0, -14.0, 500)
   alphas = [-0.5, -0.75, -1.0, -1.25, -1.5]
   colors = cmr.take_cmap_colors("cmr.guppy", len(alphas), cmap_range=(0.0, 0.2))

   fig, ax = plt.subplots(figsize=(7.0, 5.0))

   for alpha, color in zip(alphas, colors):

       ax.plot(
           absolute_mag,
           schechter(absolute_mag, phi_star=1.0e-3, m_star=-20.5, alpha=alpha),
           lw=3,
           color=color,
           label=rf"$\alpha={alpha}$",
       )

   ax.set_yscale("log")
   ax.invert_xaxis()
   ax.set_xlabel("Absolute magnitude $M$", fontsize=LABEL_SIZE)
   ax.set_ylabel(
       r"$\Phi(M)$ [$\mathrm{Mpc}^{-3}\,\mathrm{mag}^{-1}$]",
       fontsize=LABEL_SIZE,
   )
   ax.set_title("Effect of the faint-end slope", fontsize=TITLE_SIZE)
   ax.tick_params(axis="both", labelsize=TICK_SIZE)
   ax.legend(frameon=True, fontsize=LEGEND_SIZE, loc="best")
   plt.tight_layout()


Double Schechter luminosity function
------------------------------------

The double-Schechter model adds a second Schechter-like component. This is
useful when one faint-end slope is not flexible enough to describe the galaxy
population.

.. plot::
   :include-source: True
   :width: 520

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from lfkit.lf.models.schechter import schechter, double_schechter

   LABEL_SIZE = 15
   TICK_SIZE = 13
   TITLE_SIZE = 17
   LEGEND_SIZE = 15





   absolute_mag = np.linspace(-24.0, -14.0, 500)
   colors = cmr.take_cmap_colors("cmr.guppy", 2, cmap_range=(0.0, 0.2))

   fig, ax = plt.subplots(figsize=(7.0, 5.0))
   ax.plot(
       absolute_mag,
       schechter(absolute_mag, phi_star=1.0e-3, m_star=-20.5, alpha=-1.1),
       lw=3,
       color=colors[0],
       label="Schechter",
   )
   ax.plot(
       absolute_mag,
       double_schechter(
           absolute_mag,
           phi_star=1.0e-3,
           m_star=-20.5,
           alpha=-1.1,
           beta=-1.5,
           m_transition=-19.5,
       ),
       lw=3,
       color=colors[1],
       label="Double Schechter",
   )

   ax.set_yscale("log")
   ax.invert_xaxis()
   ax.set_xlabel("Absolute magnitude $M$", fontsize=LABEL_SIZE)
   ax.set_ylabel(
       r"$\Phi(M)$ [$\mathrm{Mpc}^{-3}\,\mathrm{mag}^{-1}$]",
       fontsize=LABEL_SIZE,
   )
   ax.set_title("Schechter and double-Schechter models", fontsize=TITLE_SIZE)
   ax.tick_params(axis="both", labelsize=TICK_SIZE)
   ax.legend(frameon=True, fontsize=LEGEND_SIZE, loc="best")
   plt.tight_layout()


Evolving Schechter luminosity function
--------------------------------------

An evolving Schechter luminosity function lets the Schechter parameters depend
on redshift through LFKit's registered parameter models.

.. plot::
   :include-source: True
   :width: 520

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from lfkit.lf.models.schechter import schechter, double_schechter

   LABEL_SIZE = 15
   TICK_SIZE = 13
   TITLE_SIZE = 17
   LEGEND_SIZE = 15

   from lfkit.lf.models.schechter import evolving_schechter

   evolution_kwargs = {
       "phi_model": "linear_p",
       "phi_kwargs": {"phi_0_star": 1.0e-3, "p": 0.7},
       "m_star_model": "linear_q",
       "m_star_kwargs": {"m_0_star": -20.5, "q": 0.8, "z_ref": 0.1},
       "alpha_model": "constant",
       "alpha_kwargs": {"alpha": -1.1},
   }

   absolute_mag = np.linspace(-24.0, -14.0, 500)
   redshifts = [0.1, 0.6, 1.1]
   colors = cmr.take_cmap_colors("cmr.guppy", len(redshifts), cmap_range=(0.0, 0.2))

   fig, ax = plt.subplots(figsize=(7.0, 5.0))

   for z_value, color in zip(redshifts, colors):
       ax.plot(
           absolute_mag,
           evolving_schechter(absolute_mag, z_value, **evolution_kwargs),
           lw=3,
           color=color,
           label=rf"$z={z_value}$",
       )

   ax.set_yscale("log")
   ax.invert_xaxis()
   ax.set_xlabel("Absolute magnitude $M$", fontsize=LABEL_SIZE)
   ax.set_ylabel(
       r"$\Phi(M, z)$ [$\mathrm{Mpc}^{-3}\,\mathrm{mag}^{-1}$]",
       fontsize=LABEL_SIZE,
   )
   ax.set_title("Evolving Schechter luminosity function", fontsize=TITLE_SIZE)
   ax.tick_params(axis="both", labelsize=TICK_SIZE)
   ax.legend(frameon=True, fontsize=LEGEND_SIZE, loc="best")
   plt.tight_layout()