.. |lfkitlogo| image:: /_static/logos/lfkit_logo-icon.png
   :alt: LFKit logo
   :width: 50px

|lfkitlogo| Saunders family models
==================================

The Saunders luminosity function combines a power-law faint end
with a logarithmic bright-end cutoff.
It is particularly useful for populations whose bright-end
abundance declines more gradually than a standard Schechter
luminosity function.


Standard and generalized Saunders models
----------------------------------------

The :func:`lfkit.models.generalized_saunders_lf` function evaluates

.. math::

   \Phi(M)
   =
   0.4\ln(10)\,\phi_\star x^\alpha
   \exp\left[
       -\left(
           \frac{\log_{10}(1+x)}{\sqrt{2}\sigma}
       \right)^\beta
   \right],

where

.. math::

   x = 10^{0.4(M_\star-M)}.

The normalization is controlled by :math:`\phi_\star`,
the characteristic magnitude by :math:`M_\star`,
and the faint-end behaviour by :math:`\alpha`.
The parameter :math:`\sigma>0` controls the width of the
logarithmic cutoff, while :math:`\beta>0` controls its shape.

The standard :func:`lfkit.models.saunders_lf` model corresponds
to :math:`\beta=2`.

.. note::

   LFKit defines the faint-end exponent directly as
   :math:`x^\alpha`.
   In the Saunders convention using
   :math:`x^{1-\alpha_{\rm S}}`, the conversion is
   :math:`\alpha=1-\alpha_{\rm S}`.

   To match the faint-end power of a Schechter model,
   use :math:`\alpha=\alpha_{\rm Schechter}+1`.

The following example compares the effect of the cutoff width
and the generalized cutoff exponent.

.. plot::
   :include-source: True
   :width: 700

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from lfkit.models import (
       generalized_saunders_lf,
       saunders_lf,
   )

   LABEL_SIZE = 15
   TICK_SIZE = 13
   TITLE_SIZE = 17
   LEGEND_SIZE = 13

   absolute_mag = np.linspace(-26.0, -14.0, 500)

   parameters = {
       "phi_star": 1.0e-3,
       "m_star": -20.5,
       "alpha": -0.2,
   }

   colors = cmr.take_cmap_colors(
       "cmr.guppy", 3, cmap_range=(0.0, 0.3)
   )

   fig, axes = plt.subplots(1, 2, figsize=(12.0, 5.0))

   for sigma, color in zip(
       [0.3, 0.5, 0.7], colors, strict=True
   ):
       phi = saunders_lf(
           absolute_mag,
           sigma=sigma,
           **parameters,
       )

       axes[0].plot(
           absolute_mag,
           phi,
           color=color,
           lw=3,
           label=rf"$\sigma={sigma}$",
       )

   for beta, color in zip(
       [1.5, 2.0, 3.0], colors, strict=True
   ):
       phi = generalized_saunders_lf(
           absolute_mag,
           sigma=0.5,
           beta=beta,
           **parameters,
       )

       axes[1].plot(
           absolute_mag,
           phi,
           color=color,
           lw=3,
           label=rf"$\beta={beta}$",
       )

   titles = [
       "Logarithmic cutoff width",
       "Generalized cutoff exponent",
   ]

   for ax, title in zip(axes, titles, strict=True):
       ax.set_yscale("log")
       ax.set_ylim(1e-8, 1e-1)
       ax.invert_xaxis()
       ax.set_xlabel("Absolute magnitude $M$", fontsize=LABEL_SIZE)
       ax.set_ylabel(
           r"$\Phi(M)$ [$\mathrm{Mpc}^{-3}\,\mathrm{mag}^{-1}$]",
           fontsize=LABEL_SIZE,
       )
       ax.set_title(title, fontsize=TITLE_SIZE)
       ax.tick_params(axis="both", labelsize=TICK_SIZE)
       ax.legend(frameon=True, fontsize=LEGEND_SIZE)

   plt.tight_layout()


Evolving Saunders luminosity functions
--------------------------------------

The :func:`lfkit.models.evolving_saunders_lf` function supports
redshift evolution in the normalization and characteristic
magnitude,

.. math::

   \phi_\star(z) = \phi_\star(0)(1+z)^p,

.. math::

   M_\star(z) = M_\star(0)-qz.

Positive :math:`p` increases the normalization with redshift,
while positive :math:`q` shifts the characteristic magnitude
toward brighter values.

The faint-end exponent and cutoff width remain fixed when
scalar values are supplied for these parameters.

.. plot::
   :include-source: True
   :width: 560

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from lfkit.models import evolving_saunders_lf

   LABEL_SIZE = 15
   TICK_SIZE = 13
   TITLE_SIZE = 17
   LEGEND_SIZE = 15

   absolute_mag = np.linspace(-26.0, -14.0, 500)

   parameters = {
       "phi_star": 1.0e-3,
       "m_star": -20.5,
       "alpha": -0.2,
       "sigma": 0.5,
       "p": 1.2,
       "q": 0.8,
   }

   redshifts = [0.0, 0.5, 1.0, 1.5]

   colors = cmr.take_cmap_colors(
       "cmr.guppy", len(redshifts), cmap_range=(0.0, 0.3)
   )

   fig, ax = plt.subplots(figsize=(7.2, 5.0))

   for z, color in zip(redshifts, colors, strict=True):
       phi = evolving_saunders_lf(
           absolute_mag,
           z,
           **parameters,
       )

       ax.plot(
           absolute_mag,
           phi,
           color=color,
           lw=3,
           label=rf"$z={z}$",
       )

   ax.set_yscale("log")
   ax.set_ylim(1e-8, 1e-1)
   ax.invert_xaxis()
   ax.set_xlabel("Absolute magnitude $M$", fontsize=LABEL_SIZE)
   ax.set_ylabel(
       r"$\Phi(M,z)$ [$\mathrm{Mpc}^{-3}\,\mathrm{mag}^{-1}$]",
       fontsize=LABEL_SIZE,
   )
   ax.set_title("Evolving Saunders model", fontsize=TITLE_SIZE)
   ax.tick_params(axis="both", labelsize=TICK_SIZE)
   ax.legend(frameon=True, fontsize=LEGEND_SIZE)
   plt.tight_layout()


Double Saunders luminosity functions
------------------------------------

The :func:`lfkit.models.double_saunders_lf` function combines
two independently parametrized Saunders luminosity functions,

.. math::

   \Phi_{\mathrm{total}}(M)
   =
   \Phi_1(M)+\Phi_2(M).

Each population has its own normalization, characteristic
magnitude, faint-end exponent, and cutoff width.

For more general combinations of luminosity function models,
use :func:`lfkit.models.composite_lf`.

.. plot::
   :include-source: True
   :width: 560

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from lfkit.models import double_saunders_lf, saunders_lf

   LABEL_SIZE = 15
   TICK_SIZE = 13
   TITLE_SIZE = 17
   LEGEND_SIZE = 15

   absolute_mag = np.linspace(-26.0, -14.0, 500)

   population_1 = {
       "phi_star": 1.2e-3,
       "m_star": -21.0,
       "alpha": 0.3,
       "sigma": 0.4,
   }

   population_2 = {
       "phi_star": 6.0e-4,
       "m_star": -19.5,
       "alpha": -0.4,
       "sigma": 0.6,
   }

   phi_1 = saunders_lf(absolute_mag, **population_1)
   phi_2 = saunders_lf(absolute_mag, **population_2)

   phi_total = double_saunders_lf(
       absolute_mag,
       phi_star_1=population_1["phi_star"],
       m_star_1=population_1["m_star"],
       alpha_1=population_1["alpha"],
       sigma_1=population_1["sigma"],
       phi_star_2=population_2["phi_star"],
       m_star_2=population_2["m_star"],
       alpha_2=population_2["alpha"],
       sigma_2=population_2["sigma"],
   )

   colors = cmr.take_cmap_colors(
       "cmr.guppy", 2, cmap_range=(0.0, 0.3)
   )

   fig, ax = plt.subplots(figsize=(7.2, 5.0))

   ax.plot(
       absolute_mag,
       phi_1,
       color=colors[0],
       linestyle="--",
       lw=2.5,
       label="Population 1",
   )

   ax.plot(
       absolute_mag,
       phi_2,
       color=colors[1],
       linestyle="--",
       lw=2.5,
       label="Population 2",
   )

   ax.plot(
       absolute_mag,
       phi_total,
       color="black",
       lw=3,
       label="Total",
   )

   ax.set_yscale("log")
   ax.set_ylim(1e-8, 1e-1)
   ax.invert_xaxis()
   ax.set_xlabel("Absolute magnitude $M$", fontsize=LABEL_SIZE)
   ax.set_ylabel(
       r"$\Phi(M)$ [$\mathrm{Mpc}^{-3}\,\mathrm{mag}^{-1}$]",
       fontsize=LABEL_SIZE,
   )
   ax.set_title("Double Saunders model", fontsize=TITLE_SIZE)
   ax.tick_params(axis="both", labelsize=TICK_SIZE)
   ax.legend(frameon=True, fontsize=LEGEND_SIZE)
   plt.tight_layout()
