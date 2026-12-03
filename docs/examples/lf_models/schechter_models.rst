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
:func:`lfkit.models.schechter`.
The function returns :math:`\Phi(M)` for the supplied model parameters.

In luminosity space, the standard Schechter function is

.. math::

   \Phi_L(L)
   =
   \frac{\phi_\star}{L_\star}
   \left(\frac{L}{L_\star}\right)^\alpha
   \exp\left(-\frac{L}{L_\star}\right).

The corresponding magnitude-space luminosity function is

.. math::

   \Phi(M)
   =
   0.4\ln(10)\,\phi_\star
   x^{\alpha+1}\exp(-x),

where

.. math::

   x = \frac{L}{L_\star} = 10^{0.4(M_\star-M)}.

The normalization :math:`\phi_\star` sets the characteristic number
density, :math:`M_\star` determines the characteristic magnitude, and
:math:`\alpha` controls the faint-end slope.

The magnitude-space luminosity function is obtained using the absolute
Jacobian :math:`|\mathrm{d}L/\mathrm{d}M|`.
For a normalization expressed in :math:`\mathrm{Mpc}^{-3}`, the
resulting luminosity function has units of
:math:`\mathrm{Mpc}^{-3}\,\mathrm{mag}^{-1}`.

.. plot::
   :include-source: True
   :width: 560

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from lfkit.models import schechter


   LABEL_SIZE = 15
   TICK_SIZE = 13
   TITLE_SIZE = 17

   phi_star = 1.0e-3
   m_star = -20.5
   alpha = -1.1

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

   ax.set_yscale("log")
   ax.invert_xaxis()
   ax.set_xlabel("Absolute magnitude $M$", fontsize=LABEL_SIZE)
   ax.set_ylabel(
       r"$\Phi(M)$ [$\mathrm{Mpc}^{-3}\,\mathrm{mag}^{-1}$]",
       fontsize=LABEL_SIZE,
   )
   ax.set_title("Schechter luminosity function", fontsize=TITLE_SIZE, pad=0.5)
   ax.tick_params(axis="both", labelsize=TICK_SIZE)

   plt.tight_layout()


Comparing Schechter slopes
--------------------------

Changing :math:`\alpha` modifies the faint-end behaviour of the luminosity
function.

In magnitude space, the faint-end asymptotic behaviour is

.. math::

   \Phi(M) \propto 10^{0.4(\alpha+1)(M_\star-M)}.

For :math:`\alpha < -1`, the luminosity function rises toward faint
magnitudes.
For :math:`\alpha=-1`, it approaches a constant.
For :math:`\alpha>-1`, it decreases toward faint magnitudes.

A divergent total number density does not prevent the model from
being integrated over a finite magnitude interval.

.. plot::
   :include-source: True
   :width: 520

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from lfkit.models import schechter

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


Generalized bright-end cutoff
-----------------------------

The Schechter model supports a generalized exponential cutoff through
the ``cutoff_power`` parameter.

Writing the luminosity ratio as

.. math::

   x = 10^{0.4(M_\star-M)},

the magnitude-space luminosity function becomes

.. math::

   \Phi(M)
   =
   0.4\ln(10)\,\phi_\star
   x^{\alpha+1}\exp(-x^p),

where :math:`p` is the cutoff power.

The standard Schechter model corresponds to :math:`p=1`.
Values greater than one produce a sharper bright-end cutoff, while
values between zero and one produce a more gradual cutoff.
The modified Schechter form commonly used for satellite galaxies
corresponds to :math:`p=2`.

.. plot::
   :include-source: True
   :width: 520

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from lfkit.models import schechter

   LABEL_SIZE = 15
   TICK_SIZE = 13
   TITLE_SIZE = 17
   LEGEND_SIZE = 15

   absolute_mag = np.linspace(-24.0, -14.0, 500)
   cutoff_powers = [0.5, 1.0, 2.0, 3.0]

   colors = cmr.take_cmap_colors(
       "cmr.guppy",
       len(cutoff_powers),
       cmap_range=(0.0, 0.3),
   )

   fig, ax = plt.subplots(figsize=(7.0, 5.0))

   for power, color in zip(cutoff_powers, colors, strict=True):
       phi = schechter(
           absolute_mag,
           phi_star=1.0e-3,
           m_star=-20.5,
           alpha=-1.1,
           cutoff_power=power,
       )

       ax.plot(
           absolute_mag,
           phi,
           lw=3,
           color=color,
           label=rf"$p={power}$",
       )

   ax.set_yscale("log")
   ax.set_ylim(1e-8, 1e-2)
   ax.invert_xaxis()
   ax.set_xlabel("Absolute magnitude $M$", fontsize=LABEL_SIZE)
   ax.set_ylabel(
       r"$\Phi(M)$ [$\mathrm{Mpc}^{-3}\,\mathrm{mag}^{-1}$]",
       fontsize=LABEL_SIZE,
   )
   ax.set_title("Effect of the bright-end cutoff", fontsize=TITLE_SIZE)
   ax.tick_params(axis="both", labelsize=TICK_SIZE)
   ax.legend(frameon=True, fontsize=LEGEND_SIZE, loc="best")
   plt.tight_layout()


Double Schechter luminosity function
------------------------------------

The :func:`lfkit.models.double_schechter` model implements the
Loveday/GAMA-style faint-end extension,

.. math::

   \Phi(M)
   =
   0.4\ln(10)\,\phi_\star x^{\alpha+1}\exp(-x)
   \left[1+\left(\frac{x}{x_t}\right)^\beta\right],

where

.. math::

   x_t = 10^{0.4(M_\star-M_t)}.

The transition magnitude :math:`M_t` controls where the additional
power-law contribution becomes comparable to the original component.

For negative :math:`\beta`, the additional contribution becomes
increasingly important toward faint magnitudes.

This parametrization is equivalent to the sum of two Schechter
components sharing the same characteristic magnitude, with slopes
:math:`\alpha` and :math:`\alpha+\beta` and normalizations
:math:`\phi_\star` and :math:`\phi_\star x_t^{-\beta}`.

For independently specified component normalizations, characteristic
magnitudes, and slopes, use :func:`lfkit.models.multi_schechter`.

.. plot::
   :include-source: True
   :width: 520

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from lfkit.models import schechter, double_schechter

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

   from lfkit.models import evolving_schechter

   LABEL_SIZE = 15
   TICK_SIZE = 13
   TITLE_SIZE = 17
   LEGEND_SIZE = 15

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


Multiple Schechter populations
------------------------------

The :func:`lfkit.models.multi_schechter` function evaluates a sum of
independent Schechter components,

.. math::

   \Phi_{\mathrm{total}}(M)
   =
   \sum_{i=1}^{N}\Phi_i(M).

Each component has its own normalization, characteristic magnitude,
and faint-end slope.

This is useful for modelling multiple galaxy populations whose
luminosity functions have different shapes.
Unlike the double-Schechter parametrization above, the components
do not need to share a characteristic magnitude.

.. plot::
   :include-source: True
   :width: 560

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from lfkit.models import multi_schechter, schechter

   LABEL_SIZE = 15
   TICK_SIZE = 13
   TITLE_SIZE = 17
   LEGEND_SIZE = 15

   absolute_mag = np.linspace(-24.0, -14.0, 500)

   phi_stars = [1.2e-3, 8.0e-4, 3.0e-4]
   m_stars = [-21.0, -20.0, -18.5]
   alphas = [-0.5, -1.1, -1.5]

   colors = cmr.take_cmap_colors(
       "cmr.guppy", 3, cmap_range=(0.0, 0.3)
   )

   fig, ax = plt.subplots(figsize=(7.2, 5.0))

   for i, (phi_star, m_star, alpha, color) in enumerate(
       zip(phi_stars, m_stars, alphas, colors, strict=True),
       start=1,
   ):
       phi = schechter(
           absolute_mag,
           phi_star=phi_star,
           m_star=m_star,
           alpha=alpha,
       )

       ax.plot(
           absolute_mag,
           phi,
           lw=2.5,
           color=color,
           linestyle="--",
           label=f"Population {i}",
       )

   phi_total = multi_schechter(
       absolute_mag,
       phi_stars=phi_stars,
       m_stars=m_stars,
       alphas=alphas,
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
   ax.set_title("Multiple Schechter populations", fontsize=TITLE_SIZE)
   ax.tick_params(axis="both", labelsize=TICK_SIZE)
   ax.legend(frameon=True, fontsize=LEGEND_SIZE)
   plt.tight_layout()


Truncated Schechter luminosity functions
----------------------------------------

The :func:`lfkit.models.truncated_schechter` function restricts the
standard Schechter luminosity function to a specified magnitude range.

.. math::

   \Phi_{\mathrm{trunc}}(M)
   =
   \begin{cases}
   \Phi(M), & M_{\mathrm{bright}}\leq M\leq M_{\mathrm{faint}},\\
   0, & \text{otherwise}.
   \end{cases}

Either magnitude boundary may be omitted to obtain a one-sided
truncation.

Truncation changes the support of the luminosity function but does
not renormalize it.
It is useful when a population is defined only over a restricted
magnitude interval.

To calculate the integrated number density over a magnitude interval,
use :func:`lfkit.lf.integrated_number_density` instead.

.. plot::
   :include-source: True
   :width: 560

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from lfkit.models import schechter, truncated_schechter

   LABEL_SIZE = 15
   TICK_SIZE = 13
   TITLE_SIZE = 17
   LEGEND_SIZE = 13

   absolute_mag = np.linspace(-24.0, -14.0, 1000)

   parameters = {
       "phi_star": 1.0e-3,
       "m_star": -20.5,
       "alpha": -1.1,
   }

   configurations = [
       {"m_bright": -22.0},
       {"m_faint": -17.0},
       {"m_bright": -22.0, "m_faint": -17.0},
   ]

   labels = [
       "Bright truncation",
       "Faint truncation",
       "Two-sided truncation",
   ]

   colors = cmr.take_cmap_colors(
       "cmr.guppy", 3, cmap_range=(0.0, 0.3)
   )

   phi = schechter(absolute_mag, **parameters)

   fig, axes = plt.subplots(
       3, 1, figsize=(7.2, 9.0), sharex=True, sharey=True
   )

   for ax, limits, label, color in zip(
       axes, configurations, labels, colors, strict=True
   ):
       phi_truncated = truncated_schechter(
           absolute_mag,
           **parameters,
           **limits,
       )

       ax.plot(
           absolute_mag,
           phi,
           color="black",
           linestyle="--",
           lw=2,
           label="Unrestricted",
       )

       ax.plot(
           absolute_mag,
           phi_truncated,
           color=color,
           lw=3,
           label=label,
       )

       ax.set_ylabel(
           r"$\Phi(M)$ [$\mathrm{Mpc}^{-3}\,\mathrm{mag}^{-1}$]",
           fontsize=LABEL_SIZE,
       )
       ax.tick_params(axis="both", labelsize=TICK_SIZE)
       ax.legend(frameon=True, fontsize=LEGEND_SIZE)
       ax.set_ylim(bottom=0.0)

   axes[0].set_title("Magnitude truncation", fontsize=TITLE_SIZE)
   axes[-1].invert_xaxis()
   axes[-1].set_xlabel("Absolute magnitude $M$", fontsize=LABEL_SIZE)

   plt.tight_layout()


Cumulative Schechter number densities
-------------------------------------

The :func:`lfkit.models.schechter_cumulative` function computes the
number density of galaxies brighter or fainter than a specified
magnitude threshold.

For the brighter-than integral,

.. math::

   n_{\mathrm{bright}}(M_{\mathrm{lim}})
   =
   \int_{-\infty}^{M_{\mathrm{lim}}}
   \Phi(M)\,\mathrm{d}M
   =
   \phi_\star\Gamma(\alpha+1,x_{\mathrm{lim}}),

whereas for the fainter-than integral,

.. math::

   n_{\mathrm{faint}}(M_{\mathrm{lim}})
   =
   \int_{M_{\mathrm{lim}}}^{\infty}
   \Phi(M)\,\mathrm{d}M
   =
   \phi_\star\gamma(\alpha+1,x_{\mathrm{lim}}).

Here :math:`\Gamma(s,x)` and :math:`\gamma(s,x)` denote the upper and
lower incomplete gamma functions, respectively.

The brighter-than integral converges for any finite faint-end slope
at a finite magnitude threshold.
The fainter-than integral requires :math:`\alpha>-1`.

When both integrals converge, their sum is the total number density,

.. math::

   n_{\mathrm{total}}
   =
   \phi_\star\Gamma(\alpha+1).

The :func:`lfkit.models.schechter_cumulative_evolving` function
generalizes these calculations to redshift-dependent Schechter
parameters.

.. plot::
   :include-source: True
   :width: 700

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from lfkit.models import (
       schechter_cumulative,
       schechter_cumulative_evolving,
   )

   LABEL_SIZE = 15
   TICK_SIZE = 13
   TITLE_SIZE = 17
   LEGEND_SIZE = 13

   magnitude_limit = np.linspace(-24.0, -14.0, 300)

   parameters = {
       "phi_star": 1.0e-3,
       "m_star": -20.5,
   }

   alphas = [-0.5, -1.0, -1.5]
   colors = cmr.take_cmap_colors(
       "cmr.guppy", 3, cmap_range=(0.0, 0.3)
   )

   fig, axes = plt.subplots(1, 3, figsize=(16.0, 4.8))

   for alpha, color in zip(alphas, colors, strict=True):
       n_bright = schechter_cumulative(
           magnitude_limit,
           alpha=alpha,
           **parameters,
       )

       axes[0].plot(
           magnitude_limit,
           n_bright,
           lw=3,
           color=color,
           label=rf"$\alpha={alpha}$",
       )

   n_bright = schechter_cumulative(
       magnitude_limit,
       alpha=-0.5,
       brighter_than=True,
       **parameters,
   )

   n_faint = schechter_cumulative(
       magnitude_limit,
       alpha=-0.5,
       brighter_than=False,
       **parameters,
   )

   axes[1].plot(
       magnitude_limit,
       n_bright,
       color=colors[0],
       lw=3,
       label="Brighter",
   )

   axes[1].plot(
       magnitude_limit,
       n_faint,
       color=colors[1],
       lw=3,
       label="Fainter",
   )

   axes[1].plot(
       magnitude_limit,
       n_bright + n_faint,
       color="black",
       linestyle="--",
       lw=2,
       label="Total",
   )

   evolution_kwargs = {
       "phi_model": "linear_p",
       "phi_kwargs": {"phi_0_star": 1.0e-3, "p": 0.7},
       "m_star_model": "linear_q",
       "m_star_kwargs": {
           "m_0_star": -20.5,
           "q": 0.8,
           "z_ref": 0.1,
       },
       "alpha_model": "constant",
       "alpha_kwargs": {"alpha": -1.1},
   }

   for z, color in zip([0.1, 0.6, 1.1], colors, strict=True):
       n_evolving = schechter_cumulative_evolving(
           magnitude_limit,
           z,
           **evolution_kwargs,
       )

       axes[2].plot(
           magnitude_limit,
           n_evolving,
           color=color,
           lw=3,
           label=rf"$z={z}$",
       )

   titles = [
       "Brighter-than density",
       r"Both branches ($\alpha=-0.5$)",
       "Redshift evolution",
   ]

   for ax, title in zip(axes, titles, strict=True):
       ax.set_yscale("log")
       ax.invert_xaxis()
       ax.set_xlabel("Magnitude threshold", fontsize=LABEL_SIZE)
       ax.set_ylabel(
           r"$n$ [$\mathrm{Mpc}^{-3}$]",
           fontsize=LABEL_SIZE,
       )
       ax.set_title(title, fontsize=TITLE_SIZE)
       ax.tick_params(axis="both", labelsize=TICK_SIZE)
       ax.legend(frameon=True, fontsize=LEGEND_SIZE)

   plt.tight_layout()


Evaluating Schechter models from apparent magnitudes
----------------------------------------------------

LFKit provides convenience functions for evaluating Schechter models
directly from apparent magnitudes:

* :func:`lfkit.models.schechter_from_m`
* :func:`lfkit.models.double_schechter_from_m`
* :func:`lfkit.models.evolving_schechter_from_m`

These functions convert apparent magnitude to rest-frame absolute
magnitude using

.. math::

   M = m-\mu-k-e,

where :math:`\mu` is the distance modulus, :math:`k` is the
k-correction, and :math:`e` is the evolution correction.

The corresponding luminosity function is then evaluated at the
converted absolute magnitude.

The returned values remain luminosity function densities rather
than observed galaxy counts.
Calculating observed counts additionally requires the survey volume
and any relevant selection effects.

In this example, all models use the same cosmology and redshift.
The explicit choice ``h=1.0`` uses the physical-distance convention
for the magnitude conversion.

The k-correction is illustrative rather than calibrated to a
particular photometric band.
No separate evolution correction is applied, since the evolving
model already includes luminosity evolution through its
characteristic magnitude.

.. plot::
   :include-source: True
   :width: 560

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from astropy.cosmology import Planck18

   from lfkit.models import (
       double_schechter_from_m,
       evolving_schechter_from_m,
       schechter_from_m,
   )

   LABEL_SIZE = 15
   TICK_SIZE = 13
   TITLE_SIZE = 17
   LEGEND_SIZE = 13

   apparent_mag = np.linspace(17.0, 28.0, 500)
   z = 0.6

   parameters = {
       "phi_star": 1.0e-3,
       "m_star": -20.5,
       "alpha": -1.1,
   }

   photometry_kwargs = {
       "h": 1.0,
       "k_correction": 0.3,
   }

   evolution_kwargs = {
       "phi_model": "linear_p",
       "phi_kwargs": {"phi_0_star": 1.0e-3, "p": 0.7},
       "m_star_model": "linear_q",
       "m_star_kwargs": {
           "m_0_star": -20.5,
           "q": 0.8,
           "z_ref": 0.1,
       },
       "alpha_model": "constant",
       "alpha_kwargs": {"alpha": -1.1},
   }

   phi_standard = schechter_from_m(
       Planck18,
       z,
       apparent_mag,
       **parameters,
       **photometry_kwargs,
   )

   phi_double = double_schechter_from_m(
       Planck18,
       z,
       apparent_mag,
       **parameters,
       beta=-1.0,
       m_transition=-19.5,
       **photometry_kwargs,
   )

   phi_evolving = evolving_schechter_from_m(
       Planck18,
       z,
       apparent_mag,
       **evolution_kwargs,
       **photometry_kwargs,
   )

   colors = cmr.take_cmap_colors(
       "cmr.guppy", 3, cmap_range=(0.0, 0.3)
   )

   fig, ax = plt.subplots(figsize=(7.2, 5.0))

   for phi, label, color in zip(
       [phi_standard, phi_double, phi_evolving],
       ["Standard", "Double", "Evolving"],
       colors,
       strict=True,
   ):
       ax.plot(
           apparent_mag,
           phi,
           color=color,
           lw=3,
           label=label,
       )

   ax.set_yscale("log")
   ax.set_ylim(1e-8, 1e-1)
   ax.invert_xaxis()
   ax.set_xlabel("Apparent magnitude $m$", fontsize=LABEL_SIZE)
   ax.set_ylabel(
       r"$\Phi(M(m,z))$ [$\mathrm{Mpc}^{-3}\,\mathrm{mag}^{-1}$]",
       fontsize=LABEL_SIZE,
   )
   ax.set_title(
       rf"Schechter models at $z={z}$",
       fontsize=TITLE_SIZE,
   )
   ax.tick_params(axis="both", labelsize=TICK_SIZE)
   ax.legend(frameon=True, fontsize=LEGEND_SIZE)
   plt.tight_layout()
