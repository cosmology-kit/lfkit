.. |lfkitlogo| image:: /_static/logos/lfkit_logo-icon.png
   :alt: LFKit logo
   :width: 50px

|lfkitlogo| Composite models
=============================

Composite models combine multiple luminosity function components. They are
useful when a population is better described as a mixture rather than by one
single analytic shape.

Composite luminosity functions
------------------------------

The :func:`lfkit.models.composite_lf` model combines any number of
independently parameterized luminosity functions.

Each component can have a different functional form and its own
parameters. Here, a lognormal population is combined with a Schechter
population with a generalized bright-end cutoff.

.. plot::
   :include-source: True
   :width: 520

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from lfkit.models import composite_lf, lognormal_lf, schechter
   from lfkit.photometry import magnitude_difference_from_luminosity_ratio

   LABEL_SIZE = 15
   TICK_SIZE = 13
   TITLE_SIZE = 17
   LEGEND_SIZE = 15

   absolute_mag = np.linspace(-24.0, -14.0, 500)
   colors = cmr.take_cmap_colors(
       "cmr.guppy", 3, cmap_range=(0.0, 0.3)
   )

   lognormal_kwargs = {
       "mean_absolute_mag": -21.0,
       "sigma_log_luminosity": 0.25,
       "amplitude": 6.0e-4,
   }

   schechter_kwargs = {
       "phi_star": 1.0e-3,
       "m_star": (
           lognormal_kwargs["mean_absolute_mag"]
           + magnitude_difference_from_luminosity_ratio(0.562)
       ),
       "alpha": -1.1,
       "cutoff_power": 2.0,
   }

   components = [
       (lognormal_lf, lognormal_kwargs),
       (schechter, schechter_kwargs),
   ]

   fig, ax = plt.subplots(figsize=(7.0, 5.0))

   ax.plot(
       absolute_mag,
       lognormal_lf(absolute_mag, **lognormal_kwargs),
       lw=2.5,
       ls="--",
       color=colors[0],
       label="Lognormal component",
   )
   ax.plot(
       absolute_mag,
       schechter(absolute_mag, **schechter_kwargs),
       lw=2.5,
       ls="--",
       color=colors[1],
       label="Schechter component",
   )
   ax.plot(
       absolute_mag,
       composite_lf(absolute_mag, components=components),
       lw=3,
       color=colors[2],
       label="Total luminosity function",
   )

   ax.set_yscale("log")
   ax.set_ylim(1e-8, 1e-1)
   ax.invert_xaxis()
   ax.set_xlabel("Absolute magnitude $M$", fontsize=LABEL_SIZE)
   ax.set_ylabel(
       r"$\Phi(M)$ [$\mathrm{Mpc}^{-3}\,\mathrm{mag}^{-1}$]",
       fontsize=LABEL_SIZE,
   )
   ax.set_title("Composite luminosity function", fontsize=TITLE_SIZE)
   ax.tick_params(axis="both", labelsize=TICK_SIZE)
   ax.legend(frameon=True, fontsize=LEGEND_SIZE, loc="best")
   plt.tight_layout()


Luminosity cutoff modifier
--------------------------

A luminosity cutoff can be applied to an existing luminosity function
using :func:`lfkit.models.apply_luminosity_cutoff`.
The modifier evaluates the supplied base model and multiplies its values
by a bright-end cutoff without changing the underlying model function.
The base model parameters and cutoff parameters are supplied directly,
so no parameter-binding functions are needed.

.. plot::
   :include-source: True
   :width: 520

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from lfkit.models import (
       apply_luminosity_cutoff,
       double_power_law_lf,
       double_schechter,
       schechter,
   )

   LABEL_SIZE = 15
   TICK_SIZE = 13
   TITLE_SIZE = 17
   LEGEND_SIZE = 14

   absolute_mag = np.linspace(-24.0, -14.0, 500)

   models = {
       "Schechter": (
           schechter,
           {
               "phi_star": 1.0e-3,
               "m_star": -20.5,
               "alpha": -1.1,
           },
       ),
       "Double Schechter": (
           double_schechter,
           {
               "phi_star": 1.0e-3,
               "m_star": -20.5,
               "alpha": -1.1,
               "beta": -0.6,
               "m_transition": -18.5,
           },
       ),
       "Double power law": (
           double_power_law_lf,
           {
               "phi_star": 1.0e-3,
               "m_star": -20.5,
               "alpha": -1.4,
               "beta": -0.4,
           },
       ),
   }

   colors = cmr.take_cmap_colors(
       "cmr.guppy",
       len(models),
       cmap_range=(0.0, 0.35),
   )

   fig, ax = plt.subplots(figsize=(7.0, 5.0))

   for (label, (model, model_kwargs)), color in zip(
       models.items(),
       colors,
       strict=True,
   ):
       phi = model(absolute_mag, **model_kwargs)

       cutoff_phi = apply_luminosity_cutoff(
           absolute_mag,
           base_lf=model,
           cutoff_power=1.0,
           cutoff_amplitude=0.08,
           **model_kwargs,
       )

       ax.plot(
           absolute_mag,
           phi,
           lw=2.5,
           ls="--",
           color=color,
           label=label,
       )
       ax.plot(
           absolute_mag,
           cutoff_phi,
           lw=3,
           color=color,
           label=f"{label} + cutoff",
       )

   ax.set_yscale("log")
   ax.set_ylim(1e-8, 1e-1)
   ax.invert_xaxis()
   ax.set_xlabel("Absolute magnitude $M$", fontsize=LABEL_SIZE)
   ax.set_ylabel(
       r"$\Phi(M)$ [$\mathrm{Mpc}^{-3}\,\mathrm{mag}^{-1}$]",
       fontsize=LABEL_SIZE,
   )
   ax.set_title("Applying one luminosity cutoff to multiple LF models", fontsize=TITLE_SIZE)
   ax.tick_params(axis="both", labelsize=TICK_SIZE)
   ax.legend(frameon=True, fontsize=LEGEND_SIZE, loc="best")
   plt.tight_layout()
