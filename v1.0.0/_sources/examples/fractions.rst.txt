.. |lfkitlogo| image:: /_static/logos/lfkit_logo-icon.png
   :alt: LFKit logo
   :width: 50px

|lfkitlogo| Luminosity function fractions
=========================================

This page demonstrates how to compute galaxy population fractions from
luminosity functions.

A population fraction describes the relative abundance of a selected galaxy
population within a larger galaxy population. For example, the red galaxy
fraction describes the proportion of galaxies classified as red within
the full galaxy sample.

The integrated number density of the selected population is

.. math::

   n_{\mathrm{pop}}(z) =
   \int_{M_{\mathrm{bright}}}^{M_{\mathrm{faint}}}
   \phi_{\mathrm{pop}}(M,z)\,\mathrm{d}M,

while the integrated number density of the total population is

.. math::

   n_{\mathrm{tot}}(z) =
   \int_{M_{\mathrm{bright}}}^{M_{\mathrm{faint}}}
   \phi_{\mathrm{tot}}(M,z)\,\mathrm{d}M.

The population fraction is then

.. math::

   f_{\mathrm{pop}}(z) =
   \frac{n_{\mathrm{pop}}(z)}{n_{\mathrm{tot}}(z)}.

Both luminosity functions are integrated over the same absolute magnitude
range. The resulting fraction can depend on redshift, magnitude selection,
sample depth, and the assumed luminosity function models.

Although the examples below primarily consider red and blue galaxies,
the same calculations apply to other galaxy populations, including
star-forming and quenched galaxies, central and satellite galaxies,
and emission-line galaxies.

The selected and total populations may be described by different luminosity
function models or by the same model with independent parameter dictionaries.
Custom luminosity function callables are also supported.

In the general fraction functions, the ``population_lf_kwargs`` argument
configures the selected population, while ``total_lf_kwargs``
configures the total population.

All examples below are executable via ``.. plot::``.


Red galaxy fraction
-------------------

The ``fraction`` function computes the relative abundance
of a selected galaxy population within a total population.

In this example, the selected population consists of red galaxies.
The plotted curve shows how the integrated red galaxy fraction evolves
with redshift for a fixed absolute magnitude range.

This is useful for studying population evolution under a fixed
magnitude selection.

.. plot::
   :include-source: True
   :width: 520

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from lfkit.models import evolving_schechter
   from lfkit.lf import fraction

   LABEL_SIZE = 15
   TICK_SIZE = 13
   TITLE_SIZE = 17
   LEGEND_SIZE = 15

   red_lf_kwargs = {
       "phi_model": "linear_p",
       "phi_kwargs": {"phi_0_star": 5.0e-4, "p": -0.2},
       "m_star_model": "linear_q",
       "m_star_kwargs": {"m_0_star": -20.4, "q": 0.5, "z_ref": 0.1},
       "alpha_model": "constant",
       "alpha_kwargs": {"alpha": -0.8},
   }
   red_lf = evolving_schechter

   total_lf_kwargs = {
       "phi_model": "linear_p",
       "phi_kwargs": {"phi_0_star": 1.2e-3, "p": 0.4},
       "m_star_model": "linear_q",
       "m_star_kwargs": {"m_0_star": -20.6, "q": 0.7, "z_ref": 0.1},
       "alpha_model": "constant",
       "alpha_kwargs": {"alpha": -1.1},
   }
   total_lf = evolving_schechter

   redshift = np.linspace(0.05, 1.4, 120)

   f_red = fraction(
       redshift,
       red_lf,
       total_lf,
       population_lf_kwargs=red_lf_kwargs,
       total_lf_kwargs=total_lf_kwargs,
       m_bright=-24.0,
       m_faint=-18.0,
       n_m=600,
   )

   red = cmr.take_cmap_colors("cmr.guppy", 3, cmap_range=(0.0, 0.2))[1]

   fig, ax = plt.subplots(figsize=(7.0, 5.0))
   ax.plot(
       redshift,
       f_red,
       lw=3,
       color=red,
       label="Red fraction",
   )

   ax.set_xlabel("Redshift $z$", fontsize=LABEL_SIZE)
   ax.set_ylabel("Galaxy population fraction", fontsize=LABEL_SIZE)
   ax.set_title("Fraction from red and total luminosity functions", fontsize=TITLE_SIZE)
   ax.tick_params(axis="both", labelsize=TICK_SIZE)
   ax.set_ylim(0.0, 1.0)
   ax.legend(frameon=True, fontsize=LEGEND_SIZE, loc="best")
   plt.tight_layout()


Red and blue galaxy fractions
-----------------------------

When independent luminosity functions are available for red, blue,
and total galaxy populations, their fractions can be evaluated using
``red_fraction`` and ``blue_fraction``.

Both fractions are computed relative to the same total galaxy
population.

.. math::

   f_{\mathrm{red}}(z) =
   \frac{n_{\mathrm{red}}(z)}{n_{\mathrm{tot}}(z)},

.. math::

   f_{\mathrm{blue}}(z) =
   \frac{n_{\mathrm{blue}}(z)}{n_{\mathrm{tot}}(z)}.

If the red and blue populations are mutually exclusive and exhaustive,
and their luminosity functions are consistent with the total luminosity
function, their fractions sum to one.

Independently specified luminosity function models need not satisfy
this condition exactly. Comparing their combined fraction with unity
provides a useful consistency diagnostic.

.. plot::
   :include-source: True
   :width: 520

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from lfkit.models import evolving_schechter
   from lfkit.lf import (
       blue_fraction,
       red_fraction,
   )

   LABEL_SIZE = 15
   TICK_SIZE = 13
   TITLE_SIZE = 17
   LEGEND_SIZE = 15

   red_lf_kwargs = {
       "phi_model": "linear_p",
       "phi_kwargs": {"phi_0_star": 3.5e-4, "p": -0.4},
       "m_star_model": "linear_q",
       "m_star_kwargs": {"m_0_star": -20.3, "q": 0.4, "z_ref": 0.1},
       "alpha_model": "constant",
       "alpha_kwargs": {"alpha": -0.7},
   }
   red_lf = evolving_schechter

   blue_lf_kwargs = {
       "phi_model": "linear_p",
       "phi_kwargs": {"phi_0_star": 8.0e-4, "p": 0.5},
       "m_star_model": "linear_q",
       "m_star_kwargs": {"m_0_star": -20.8, "q": 0.9, "z_ref": 0.1},
       "alpha_model": "constant",
       "alpha_kwargs": {"alpha": -1.25},
   }
   blue_lf = evolving_schechter

   total_lf_kwargs = {
       "phi_model": "linear_p",
       "phi_kwargs": {"phi_0_star": 1.4e-3, "p": 0.3},
       "m_star_model": "linear_q",
       "m_star_kwargs": {"m_0_star": -20.7, "q": 0.7, "z_ref": 0.1},
       "alpha_model": "constant",
       "alpha_kwargs": {"alpha": -1.1},
   }
   total_lf = evolving_schechter

   redshift = np.linspace(0.05, 1.4, 120)

   f_red = red_fraction(
       redshift,
       red_lf,
       total_lf,
       red_lf_kwargs=red_lf_kwargs,
       total_lf_kwargs=total_lf_kwargs,
       m_bright=-24.0,
       m_faint=-18.0,
       n_m=600,
   )

   f_blue = blue_fraction(
       redshift,
       blue_lf,
       total_lf,
       blue_lf_kwargs=blue_lf_kwargs,
       total_lf_kwargs=total_lf_kwargs,
       m_bright=-24.0,
       m_faint=-18.0,
       n_m=600,
   )

   red = cmr.take_cmap_colors("cmr.guppy", 3, cmap_range=(0.0, 0.2))[1]
   blue = cmr.take_cmap_colors("cmr.guppy", 3, cmap_range=(0.8, 1.0))[1]

   fig, ax = plt.subplots(figsize=(7.0, 5.0))
   ax.plot(
       redshift,
       f_blue,
       lw=3,
       color=blue,
       label="Blue fraction",
   )
   ax.plot(
       redshift,
       f_red,
       lw=3,
       color=red,
       label="Red fraction",
   )
   ax.plot(
       redshift,
       f_red + f_blue,
       lw=2,
       color="0.35",
       label="Red plus blue fraction",
   )
   ax.axhline(
       1.0,
       color="k",
       lw=2,
       ls="--",
       alpha=0.6,
       label="Total galaxy fraction",
   )

   ax.set_xlabel("Redshift $z$", fontsize=LABEL_SIZE)
   ax.set_ylabel("Galaxy population fraction", fontsize=LABEL_SIZE)
   ax.set_title("Red and blue galaxy fractions", fontsize=TITLE_SIZE)
   ax.tick_params(axis="both", labelsize=TICK_SIZE)
   ax.set_ylim(bottom=0.0)
   ax.legend(frameon=True, fontsize=LEGEND_SIZE, loc="best")
   plt.tight_layout()


Remaining galaxy population
---------------------------

When only the luminosity function of a selected population and
that of the total population are available, the remaining population
fraction can be inferred without specifying a separate luminosity
function for the remaining galaxies.

The ``complement_fraction`` function computes

.. math::

   f_{\mathrm{remaining}}(z) = 1 - f_{\mathrm{pop}}(z).

For example, the complement of the red galaxy fraction represents
the fraction of all galaxies not classified as red. This corresponds
to the blue galaxy fraction only when red and blue galaxies form
a complete and mutually exclusive classification.

.. plot::
   :include-source: True
   :width: 520

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from lfkit.models import evolving_schechter
   from lfkit.lf import (
       complement_fraction,
       red_fraction,
   )

   LABEL_SIZE = 15
   TICK_SIZE = 13
   TITLE_SIZE = 17
   LEGEND_SIZE = 15

   red_lf_kwargs = {
       "phi_model": "linear_p",
       "phi_kwargs": {"phi_0_star": 3.5e-4, "p": -0.4},
       "m_star_model": "linear_q",
       "m_star_kwargs": {"m_0_star": -20.3, "q": 0.4, "z_ref": 0.1},
       "alpha_model": "constant",
       "alpha_kwargs": {"alpha": -0.7},
   }
   red_lf = evolving_schechter

   total_lf_kwargs = {
       "phi_model": "linear_p",
       "phi_kwargs": {"phi_0_star": 1.4e-3, "p": 0.3},
       "m_star_model": "linear_q",
       "m_star_kwargs": {"m_0_star": -20.7, "q": 0.7, "z_ref": 0.1},
       "alpha_model": "constant",
       "alpha_kwargs": {"alpha": -1.1},
   }
   total_lf = evolving_schechter

   redshift = np.linspace(0.05, 1.4, 120)

   f_red = red_fraction(
       redshift,
       red_lf,
       total_lf,
       red_lf_kwargs=red_lf_kwargs,
       total_lf_kwargs=total_lf_kwargs,
       m_bright=-24.0,
       m_faint=-18.0,
       n_m=600,
   )

   f_complement = complement_fraction(
       redshift,
       red_lf,
       total_lf,
       population_lf_kwargs=red_lf_kwargs,
       total_lf_kwargs=total_lf_kwargs,
       m_bright=-24.0,
       m_faint=-18.0,
       n_m=600,
   )

   red = cmr.take_cmap_colors("cmr.guppy", 3, cmap_range=(0.0, 0.2))[1]
   blue = cmr.take_cmap_colors("cmr.guppy", 3, cmap_range=(0.8, 1.0))[1]

   fig, ax = plt.subplots(figsize=(7.0, 5.0))
   ax.plot(
       redshift,
       f_red,
       lw=3,
       color=red,
       label="Red fraction",
   )
   ax.plot(
       redshift,
       f_complement,
       lw=3,
       color=blue,
       label="Remaining galaxy fraction",
   )

   ax.set_xlabel("Redshift $z$", fontsize=LABEL_SIZE)
   ax.set_ylabel("Galaxy population fraction", fontsize=LABEL_SIZE)
   ax.set_title("Selected and remaining galaxy fractions", fontsize=TITLE_SIZE)
   ax.tick_params(axis="both", labelsize=TICK_SIZE)
   ax.set_ylim(0.0, 1.0)
   ax.legend(frameon=True, fontsize=LEGEND_SIZE, loc="best")
   plt.tight_layout()


Population fractions in magnitude bins
--------------------------------------

Galaxy population fractions depend on the absolute magnitude
range used in the integration.

Different magnitude intervals can contain different relative abundances
of galaxy populations because their luminosity functions need not have
the same shape.

In this example, the red and total galaxy luminosity functions evolve
with redshift. The resulting red galaxy fractions are compared across
bright, intermediate, and faint magnitude intervals.

.. plot::
   :include-source: True
   :width: 520

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from lfkit.models import evolving_schechter
   from lfkit.lf import fraction

   LABEL_SIZE = 15
   TICK_SIZE = 13
   TITLE_SIZE = 17
   LEGEND_SIZE = 15

   red_lf_kwargs = {
       "phi_model": "linear_p",
       "phi_kwargs": {"phi_0_star": 3.5e-4, "p": -0.6},
       "m_star_model": "linear_q",
       "m_star_kwargs": {"m_0_star": -20.2, "q": 0.2, "z_ref": 0.1},
       "alpha_model": "constant",
       "alpha_kwargs": {"alpha": -0.6},
   }
   red_lf = evolving_schechter

   total_lf_kwargs = {
       "phi_model": "linear_p",
       "phi_kwargs": {"phi_0_star": 1.4e-3, "p": 0.5},
       "m_star_model": "linear_q",
       "m_star_kwargs": {"m_0_star": -20.8, "q": 1.0, "z_ref": 0.1},
       "alpha_model": "constant",
       "alpha_kwargs": {"alpha": -1.25},
   }
   total_lf = evolving_schechter

   redshift = np.linspace(0.05, 1.4, 120)

   magnitude_windows = [
       (-24.0, -21.0, "Bright"),
       (-21.0, -19.0, "Intermediate"),
       (-19.0, -17.0, "Faint"),
   ]

   colors = cmr.take_cmap_colors("cmr.guppy", 3, cmap_range=(0.0, 0.2))

   fig, ax = plt.subplots(figsize=(7.0, 5.0))

   for (m_bright, m_faint, label), color in zip(
       magnitude_windows,
       colors,
       strict=True,
   ):
       f_population = fraction(
           redshift,
           red_lf,
           total_lf,
           population_lf_kwargs=red_lf_kwargs,
           total_lf_kwargs=total_lf_kwargs,
           m_bright=m_bright,
           m_faint=m_faint,
           n_m=600,
       )

       ax.plot(
           redshift,
           f_population,
           lw=3,
           color=color,
           label=label,
       )

   ax.set_xlabel("Redshift $z$", fontsize=LABEL_SIZE)
   ax.set_ylabel("Galaxy population fraction", fontsize=LABEL_SIZE)
   ax.set_title("Population fractions in magnitude bins", fontsize=TITLE_SIZE)
   ax.tick_params(axis="both", labelsize=TICK_SIZE)
   ax.legend(frameon=True, fontsize=LEGEND_SIZE, loc="best")
   plt.tight_layout()


Dependence on sample depth
--------------------------

Galaxy population fractions can also be evaluated as a function
of the faint absolute magnitude limit at fixed redshift.

In this example, the bright magnitude limit is held fixed while the
faint limit is varied. Extending the sample to fainter magnitudes
includes additional galaxies in both the selected and total populations.

A changing fraction indicates that the relative abundance of the
selected population depends on sample depth. A nearly constant fraction
indicates that the relative abundance is approximately insensitive
to the magnitude selection over the range considered.

.. plot::
   :include-source: True
   :width: 520

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from lfkit.models import evolving_schechter
   from lfkit.lf import red_fraction

   LABEL_SIZE = 15
   TICK_SIZE = 13
   TITLE_SIZE = 17
   LEGEND_SIZE = 15

   red_lf_kwargs = {
       "phi_model": "linear_p",
       "phi_kwargs": {"phi_0_star": 4.0e-4, "p": -0.3},
       "m_star_model": "linear_q",
       "m_star_kwargs": {"m_0_star": -20.4, "q": 0.4, "z_ref": 0.1},
       "alpha_model": "constant",
       "alpha_kwargs": {"alpha": -0.7},
   }
   red_lf = evolving_schechter

   total_lf_kwargs = {
       "phi_model": "linear_p",
       "phi_kwargs": {"phi_0_star": 1.4e-3, "p": 0.3},
       "m_star_model": "linear_q",
       "m_star_kwargs": {"m_0_star": -20.7, "q": 0.7, "z_ref": 0.1},
       "alpha_model": "constant",
       "alpha_kwargs": {"alpha": -1.2},
   }
   total_lf = evolving_schechter

   faint_limits = np.linspace(-22.5, -17.0, 120)
   redshifts = [0.2, 0.6, 1.0]

   colors = cmr.take_cmap_colors("cmr.guppy", 3, cmap_range=(0.0, 0.2))

   fig, ax = plt.subplots(figsize=(7.0, 5.0))

   for z, color in zip(redshifts, colors, strict=True):
       f_population = red_fraction(
           z,
           red_lf,
           total_lf,
           red_lf_kwargs=red_lf_kwargs,
           total_lf_kwargs=total_lf_kwargs,
           m_bright=-24.0,
           m_faint=faint_limits,
           n_m=600,
       )

       ax.plot(
           faint_limits,
           f_population,
           lw=3,
           color=color,
           label=rf"$z={z}$",
       )

   ax.set_xlabel(r"Faint absolute magnitude limit $M_{\rm faint}$", fontsize=LABEL_SIZE)
   ax.set_ylabel("Red fraction", fontsize=LABEL_SIZE)
   ax.set_title("Red fraction dependence on sample depth", fontsize=TITLE_SIZE)
   ax.tick_params(axis="both", labelsize=TICK_SIZE)
   ax.legend(frameon=True, fontsize=LEGEND_SIZE, loc="best")
   plt.tight_layout()


Galaxy population densities and fractions
-----------------------------------------

The ``population_densities`` function returns the integrated
number densities of two galaxy populations and their sum.

For red and blue galaxy populations, this gives

.. math::

   n_{\mathrm{sum}}(z) =
   n_{\mathrm{red}}(z) + n_{\mathrm{blue}}(z).

Unlike the fraction functions, this calculation returns the number
densities themselves rather than their ratio.

If the two populations are mutually exclusive and exhaustive, their
sum represents the total galaxy number density.

This is useful for comparing population abundances and checking
whether independently modelled galaxy populations reconstruct
the expected total abundance.

When only the red and blue luminosity functions are available,
``red_blue`` computes both population fractions
relative to their combined number density:

.. math::

   f_{\mathrm{red}}(z) =
   \frac{n_{\mathrm{red}}(z)}
        {n_{\mathrm{red}}(z)+n_{\mathrm{blue}}(z)},

.. math::

   f_{\mathrm{blue}}(z) =
   \frac{n_{\mathrm{blue}}(z)}
        {n_{\mathrm{red}}(z)+n_{\mathrm{blue}}(z)}.

Unlike fractions computed relative to an independently specified
total luminosity function, these fractions sum to one wherever
the combined number density is positive.

The example below shows both the integrated number densities and
the corresponding population fractions.

.. plot::
   :include-source: True
   :width: 520

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from lfkit.models import evolving_schechter
   from lfkit.lf import (
       population_densities,
       red_blue,
   )

   LABEL_SIZE = 15
   TICK_SIZE = 13
   TITLE_SIZE = 17
   LEGEND_SIZE = 15

   red_lf_kwargs = {
       "phi_model": "linear_p",
       "phi_kwargs": {"phi_0_star": 3.5e-4, "p": -0.4},
       "m_star_model": "linear_q",
       "m_star_kwargs": {"m_0_star": -20.3, "q": 0.4, "z_ref": 0.1},
       "alpha_model": "constant",
       "alpha_kwargs": {"alpha": -0.7},
   }
   red_lf = evolving_schechter

   blue_lf_kwargs = {
       "phi_model": "linear_p",
       "phi_kwargs": {"phi_0_star": 8.0e-4, "p": 0.5},
       "m_star_model": "linear_q",
       "m_star_kwargs": {"m_0_star": -20.8, "q": 0.9, "z_ref": 0.1},
       "alpha_model": "constant",
       "alpha_kwargs": {"alpha": -1.25},
   }
   blue_lf = evolving_schechter

   redshift = np.linspace(0.05, 1.4, 120)

   red_density, blue_density, total_density = population_densities(
       redshift,
       red_lf,
       blue_lf,
       first_lf_kwargs=red_lf_kwargs,
       second_lf_kwargs=blue_lf_kwargs,
       m_bright=-24.0,
       m_faint=-18.0,
       n_m=600,
   )

   f_red, f_blue = red_blue(
       redshift,
       red_lf,
       blue_lf,
       red_lf_kwargs=red_lf_kwargs,
       blue_lf_kwargs=blue_lf_kwargs,
       m_bright=-24.0,
       m_faint=-18.0,
       n_m=600,
   )

   red = cmr.take_cmap_colors("cmr.guppy", 3, cmap_range=(0.0, 0.2))[1]
   blue = cmr.take_cmap_colors("cmr.guppy", 3, cmap_range=(0.8, 1.0))[1]
   total = cmr.take_cmap_colors("cmr.guppy", 3, cmap_range=(0.2, 0.8))[1]

   fig, (ax, ax_fraction) = plt.subplots(
       2, 1,
       figsize=(7.0, 8.0),
       sharex=True,
   )
   ax.plot(
       redshift,
       total_density,
       lw=3,
       color=total,
       label="Combined number density",
   )
   ax.plot(
       redshift,
       blue_density,
       lw=3,
       color=blue,
       label="Blue galaxy number density",
   )
   ax.plot(
       redshift,
       red_density,
       lw=3,
       color=red,
       label="Red galaxy number density",
   )

   ax.set_ylabel(r"Integrated number density", fontsize=LABEL_SIZE)
   ax.set_title("Population densities from luminosity functions", fontsize=TITLE_SIZE)
   ax.tick_params(axis="both", labelsize=TICK_SIZE)
   ax.legend(frameon=True, fontsize=LEGEND_SIZE, loc="best")
   ax_fraction.plot(
       redshift,
       f_red,
       lw=3,
       color=red,
       label="Red galaxy fraction",
   )
   ax_fraction.plot(
       redshift,
       f_blue,
       lw=3,
       color=blue,
       label="Blue galaxy fraction",
   )
   ax_fraction.axhline(
       1.0,
       color="0.35",
       ls="--",
       label="Combined fraction",
   )
   ax_fraction.set_xlabel("Redshift $z$", fontsize=LABEL_SIZE)
   ax_fraction.set_ylabel("Galaxy population fraction", fontsize=LABEL_SIZE)
   ax_fraction.set_ylim(0.0, 1.08)
   ax_fraction.tick_params(axis="both", labelsize=TICK_SIZE)
   ax_fraction.legend(frameon=True, fontsize=LEGEND_SIZE)
   plt.tight_layout()


Understanding population fractions
----------------------------------

A galaxy population fraction is determined by the integrated
number densities of the selected and total populations over the same
absolute magnitude interval.

This example shows the red and total galaxy luminosity functions
before integration. The shaded regions identify the magnitude
interval used to calculate the red galaxy fraction.

Inspecting the underlying luminosity functions helps explain how
their relative normalizations, characteristic magnitudes, and
faint-end slopes influence the resulting fraction.

The vertical axis is logarithmic, so the displayed shaded areas
should not be interpreted directly as integrated number densities.

.. plot::
   :include-source: True
   :width: 520

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from lfkit.models import evolving_schechter
   from lfkit.lf import red_fraction

   LABEL_SIZE = 15
   TICK_SIZE = 13
   TITLE_SIZE = 17
   LEGEND_SIZE = 15

   red_lf_kwargs = {
       "phi_model": "linear_p",
       "phi_kwargs": {"phi_0_star": 4.0e-4, "p": -0.3},
       "m_star_model": "linear_q",
       "m_star_kwargs": {"m_0_star": -20.4, "q": 0.4, "z_ref": 0.1},
       "alpha_model": "constant",
       "alpha_kwargs": {"alpha": -0.7},
   }
   red_lf = evolving_schechter

   total_lf_kwargs = {
       "phi_model": "linear_p",
       "phi_kwargs": {"phi_0_star": 1.4e-3, "p": 0.3},
       "m_star_model": "linear_q",
       "m_star_kwargs": {"m_0_star": -20.7, "q": 0.7, "z_ref": 0.1},
       "alpha_model": "constant",
       "alpha_kwargs": {"alpha": -1.2},
   }
   total_lf = evolving_schechter

   z = 0.6
   absolute_mag = np.linspace(-24.5, -16.5, 400)
   m_bright = -24.0
   m_faint = -18.0

   red_phi = red_lf(absolute_mag, z, **red_lf_kwargs)
   total_phi = total_lf(absolute_mag, z, **total_lf_kwargs)

   mask = (absolute_mag >= m_bright) & (absolute_mag <= m_faint)

   red = cmr.take_cmap_colors("cmr.guppy", 3, cmap_range=(0.0, 0.2))[1]
   total_color = "0.35"

   fig, ax = plt.subplots(figsize=(7.0, 5.0))
   ax.plot(
       absolute_mag,
       total_phi,
       lw=3,
       color=total_color,
       label="Total galaxy LF",
   )
   ax.plot(
       absolute_mag,
       red_phi,
       lw=3,
       color=red,
       label="Red galaxy LF",
   )

   ax.fill_between(
       absolute_mag[mask],
       0.0,
       total_phi[mask],
       color=total_color,
       alpha=0.18,
       linewidth=0.0,
   )
   ax.fill_between(
       absolute_mag[mask],
       0.0,
       red_phi[mask],
       color=red,
       alpha=0.35,
       linewidth=0.0,
   )

   f_population = red_fraction(
       z,
       red_lf,
       total_lf,
       red_lf_kwargs=red_lf_kwargs,
       total_lf_kwargs=total_lf_kwargs,
       m_bright=m_bright,
       m_faint=m_faint,
       n_m=800,
   )

   ax.set_xlabel(r"Absolute magnitude $M$", fontsize=LABEL_SIZE)
   ax.set_ylabel(r"$\phi(M, z)$", fontsize=LABEL_SIZE)
   ax.set_title(rf"Fraction as a ratio of LF integrals, $f={f_population:.2f}$", fontsize=TITLE_SIZE)
   ax.tick_params(axis="both", labelsize=TICK_SIZE)
   ax.set_yscale("log")
   ax.invert_xaxis()
   ax.legend(frameon=True, fontsize=LEGEND_SIZE, loc="best")
   plt.tight_layout()


Independently configured population models
------------------------------------------

The selected and total galaxy populations can follow the same
luminosity function family while using independent parameter dictionaries.

In this example, both populations follow a Saunders luminosity
function. The normalization of the total galaxy luminosity function
is twice that of the selected population, while all other parameters
are identical.

The selected population therefore represents half of the total
population at every magnitude. Its integrated fraction is 0.5,
independent of redshift and magnitude selection.

.. plot::
   :include-source: True
   :width: 520

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from lfkit.models import saunders_lf
   from lfkit.lf import fraction

   LABEL_SIZE = 15
   TICK_SIZE = 13
   TITLE_SIZE = 17
   LEGEND_SIZE = 15

   red_lf_kwargs = {
       "phi_star": 6.0e-4,
       "m_star": -20.4,
       "alpha": -0.9,
       "sigma": 0.6,
   }
   red_lf = saunders_lf

   total_lf = saunders_lf
   total_lf_kwargs = {
       **red_lf_kwargs,
       "phi_star": 1.2e-3,
   }

   redshift = np.linspace(0.05, 1.4, 120)

   f_red = fraction(
       redshift,
       red_lf,
       total_lf,
       population_lf_kwargs=red_lf_kwargs,
       total_lf_kwargs=total_lf_kwargs,
       m_bright=-24.0,
       m_faint=-18.0,
       n_m=600,
   )

   red = cmr.take_cmap_colors("cmr.guppy", 3, cmap_range=(0.0, 0.2))[1]

   fig, ax = plt.subplots(figsize=(7.0, 5.0))
   ax.plot(
       redshift,
       f_red,
       lw=3,
       color=red,
       label="Selected galaxy fraction",
   )

   ax.set_xlabel("Redshift $z$", fontsize=LABEL_SIZE)
   ax.set_ylabel("Galaxy population fraction", fontsize=LABEL_SIZE)
   ax.set_title("Independently configured galaxy populations", fontsize=TITLE_SIZE)
   ax.tick_params(axis="both", labelsize=TICK_SIZE)
   ax.set_ylim(0.0, 1.0)
   ax.legend(frameon=True, fontsize=LEGEND_SIZE, loc="best")
   plt.tight_layout()


.. note::

   Galaxy population fractions have a physical interpretation when
   the selected population is a subset of the total population and
   both luminosity functions use consistent units, photometric bands,
   redshifts, and magnitude selections.

   A physical population fraction lies between zero and one, provided
   the total population has a positive integrated number density.
   Independently specified luminosity function models are not
   necessarily guaranteed to satisfy these conditions.

   When the integrated total population number density is zero,
   the population fraction is mathematically undefined. LFKit
   returns zero in this case for all fraction functions, including
   the complement fraction.

   Fractions are not clipped to the interval from zero to one.
   Values outside this interval can indicate inconsistent
   population luminosity function models.

   The red and blue galaxy examples are illustrative population
   classifications and should not be interpreted as a complete
   description of galaxy morphology or evolution.
