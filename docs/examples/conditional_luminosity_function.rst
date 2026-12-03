.. |lfkitlogo| image:: /_static/logos/lfkit_logo-icon.png
   :alt: LFKit logo
   :width: 50px

|lfkitlogo| Conditional luminosity functions
============================================

This page shows how to evaluate conditional luminosity functions with LFKit's
public API. A conditional luminosity function describes the abundance of
galaxies as a function of absolute magnitude while allowing the model to depend
on another variable.

A conditional luminosity function has the form :math:`\Phi(M \mid x)`, where
:math:`M` is absolute magnitude and :math:`x` is the conditioning variable. The
quantity

.. math::

   \Phi(M \mid x)\,dM

describes the abundance of galaxies with absolute magnitudes between
:math:`M` and :math:`M+dM` at fixed :math:`x`.
Its normalization determines whether this abundance represents a
comoving number density or a mean galaxy occupation per halo. The conditioning variable is generic: it
can represent redshift, halo mass, environment, galaxy type, richness, stellar
mass, or another quantity.

LFKit exposes conditional luminosity functions through
``make_conditional_lf`` in ``lfkit.models``. The returned callable
accepts absolute magnitude, conditioning variables, and model parameters.
Parameters may be constant numerical values or dictionaries specifying
named evolution models.

The built-in evolution models include ``linear``, ``power_law``,
``log_linear``, ``exponential10``, ``quadratic``,
``exponential10_quadratic``, and ``double_power_law``. Conditional luminosity functions
can be evaluated and integrated using the public functions in
``lfkit.lf``.

Two complementary integration interfaces are available:

* ``evaluate_conditional_lf`` evaluates a conditional luminosity
  function on supplied coordinates.
* ``integrate_conditional_lf`` integrates over an explicit magnitude grid.
* ``integrate_weighted_conditional_lf`` integrates a weighted conditional
  luminosity function over an explicit magnitude grid.
* ``conditional_number_density`` integrates between supplied magnitude limits.
* ``conditional_weighted_density`` integrates a weighted conditional
  luminosity function between supplied magnitude limits.

The explicit-grid interface is useful when magnitude coordinates are
already available, including nonuniform grids. The integration axis
must correspond to the magnitude dimension.

The magnitude-limit interface constructs the integration grid internally
and supports magnitude limits that vary with the conditioning variables.

The examples below use redshift as the conditioning variable because this is
the most common use case for luminosity function evolution. In that case,
:math:`\Phi(M \mid z)` describes how the magnitude distribution of galaxies
changes with redshift. The same API can be used with any other conditioning
variable by replacing ``z`` with the desired quantity.

The examples include:

* a conditional Schechter luminosity function,
* a conditional Schechter model using declarative parameter evolution,
* a lognormal component,
* a composite lognormal plus generalized Schechter model,
* integrated number densities and component fractions,
* a halo-mass conditional example,
* selection-limited number densities,
* Cacciato central and satellite conditional luminosity functions,
* halo occupation numbers.

The units follow the normalization supplied to the luminosity function.
For a redshift-dependent comoving luminosity function,
:math:`\Phi(M \mid z)` has units of
:math:`{\rm Mpc}^{-3}\,{\rm mag}^{-1}`.
For a halo occupation model, :math:`\Phi(M \mid M_{\rm h})`
has units of inverse magnitude per halo.


Conditional Schechter luminosity function
-----------------------------------------

A conditional Schechter luminosity function is a Schechter model whose
parameters depend on an external variable. Instead of using one fixed
normalization, characteristic magnitude, and faint-end slope, the model can let
one or more of these quantities vary with the condition.

This example uses redshift as the condition. The normalization
:math:`\phi_\star(z)` and characteristic magnitude :math:`M_\star(z)` evolve
with redshift, while the faint-end slope :math:`\alpha` is kept fixed. Each
curve is therefore a Schechter luminosity function at one redshift. Comparing
the curves shows how the abundance and bright-end turnover shift as the
population evolves.

.. plot::
   :include-source: True
   :width: 520

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from lfkit.models import make_conditional_lf
   from lfkit.models import schechter

   LABEL_SIZE = 15
   TICK_SIZE = 13
   TITLE_SIZE = 17
   LEGEND_SIZE = 15

   absolute_mag = np.linspace(-24.0, -14.0, 500)
   redshifts = [0.1, 0.6, 1.1]

   colors = cmr.take_cmap_colors(
       "cmr.guppy",
       len(redshifts),
       cmap_range=(0.0, 0.2),
   )

   lf = make_conditional_lf(schechter)
   lf_kwargs = {
       "phi_star": {
           "model": "power_law",
           "amplitude": 1.0e-3,
           "exponent": 0.8,
           "offset": 1.0,
       },
       "m_star": {
           "model": "linear",
           "intercept": -20.5,
           "slope": -0.7,
           "x_ref": 0.1,
       },
       "alpha": -1.1,
   }

   fig, ax = plt.subplots(figsize=(7.0, 5.0))

   for z_value, color in zip(redshifts, colors):
       z = np.full_like(absolute_mag, z_value)
       phi = lf(absolute_mag, z, **lf_kwargs)

       ax.plot(
           absolute_mag,
           phi,
           lw=3,
           color=color,
           label=rf"$z={z_value}$",
       )

   ax.set_yscale("log")
   ax.set_ylim(1.0e-8, 1.0e-1)
   ax.invert_xaxis()
   ax.set_xlabel("Absolute magnitude $M$", fontsize=LABEL_SIZE)
   ax.set_ylabel(
       r"$\Phi(M \mid z)$ [$\mathrm{Mpc}^{-3}\,\mathrm{mag}^{-1}$]",
       fontsize=LABEL_SIZE,
   )
   ax.set_title("Conditional Schechter luminosity function", fontsize=TITLE_SIZE)
   ax.tick_params(axis="both", labelsize=TICK_SIZE)
   ax.legend(frameon=True, fontsize=LEGEND_SIZE, loc="best")

   plt.tight_layout()


Conditional Schechter surface
-----------------------------

The same conditional luminosity function model can be evaluated over the full
magnitude-redshift plane rather than at a few selected redshifts.
The ``evaluate_conditional_lf`` function evaluates the model on
the supplied magnitude and redshift coordinates and validates the
resulting luminosity function values.

The filled colour scale shows :math:`\log_{10}\Phi(M \mid z)`. The contours
mark constant abundance levels. This view is useful for checking the global
behaviour of the model: smooth contours indicate that the parameter evolution
produces a smooth luminosity function, while abrupt features would signal a
problem with the chosen parameterization or redshift dependence.

.. plot::
   :include-source: True
   :width: 560

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from lfkit.models import make_conditional_lf
   from lfkit.models import schechter
   from lfkit.lf import evaluate_conditional_lf

   LABEL_SIZE = 15
   TICK_SIZE = 13
   TITLE_SIZE = 17

   absolute_mag = np.linspace(-24.0, -16.0, 220)
   redshift = np.linspace(0.0, 1.5, 180)

   mag_grid, z_grid = np.meshgrid(absolute_mag, redshift)

   lf = make_conditional_lf(schechter)
   lf_kwargs = {
       "phi_star": {
           "model": "power_law",
           "amplitude": 1.0e-3,
           "exponent": 0.8,
           "offset": 1.0,
       },
       "m_star": {
           "model": "linear",
           "intercept": -20.5,
           "slope": -0.7,
           "x_ref": 0.1,
       },
       "alpha": -1.1,
   }

   phi = evaluate_conditional_lf(
       mag_grid,
       z_grid,
       conditional_lf=lf,
       conditional_lf_kwargs=lf_kwargs,
   )

   log_phi = np.log10(np.clip(phi, 1.0e-8, 1.0e-1))

   fig, ax = plt.subplots(figsize=(7.2, 5.0))

   mesh = ax.pcolormesh(
       absolute_mag,
       redshift,
       log_phi,
       shading="auto",
       cmap="cmr.guppy",
   )

   contour_levels = [-5.0, -4.0, -3.0, -2.0]
   contours = ax.contour(
       absolute_mag,
       redshift,
       log_phi,
       levels=contour_levels,
       colors="white",
       linewidths=1.5,
       linestyles="solid",
   )
   ax.clabel(contours, inline=True, fontsize=TICK_SIZE, fmt=r"$10^{%.0f}$")

   ax.invert_xaxis()
   ax.set_xlabel("Absolute magnitude $M$", fontsize=LABEL_SIZE)
   ax.set_ylabel("Redshift $z$", fontsize=LABEL_SIZE)
   ax.set_title("Conditional Schechter LF surface", fontsize=TITLE_SIZE)
   ax.tick_params(axis="both", labelsize=TICK_SIZE)

   cbar = fig.colorbar(mesh, ax=ax)
   cbar.set_label(
       r"$\log_{10}\Phi(M \mid z)$ "
       r"[$\log_{10}(\mathrm{Mpc}^{-3}\,\mathrm{mag}^{-1})$]",
       fontsize=LABEL_SIZE,
   )
   cbar.ax.tick_params(labelsize=TICK_SIZE)

   plt.tight_layout()


Toy SFR-conditioned Schechter luminosity function
-------------------------------------------------

The conditioning variable does not have to be redshift. The same conditional
Schechter API can be used with any external galaxy or environment property. For
example, one can write a luminosity function conditioned on star-formation rate,

.. math::

   \Phi(M \mid \mathrm{SFR}).

In this case, each value of ``sfr`` selects a different Schechter luminosity
function. The example below is a toy model where galaxies with larger
star-formation rates have a brighter characteristic magnitude and a larger
normalization.

.. plot::
   :include-source: True
   :width: 520

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from lfkit.models import make_conditional_lf
   from lfkit.models import schechter

   LABEL_SIZE = 15
   TICK_SIZE = 13
   TITLE_SIZE = 17
   LEGEND_SIZE = 15

   absolute_mag = np.linspace(-24.0, -14.0, 500)
   sfr_values = [0.3, 1.0, 3.0, 10.0]

   colors = cmr.take_cmap_colors(
       "cmr.guppy",
       len(sfr_values),
       cmap_range=(0.0, 0.2),
   )

   lf = make_conditional_lf(schechter)
   lf_kwargs = {
       "phi_star": {
           "model": "power_law",
           "amplitude": 8.0e-4,
           "exponent": 0.35,
       },
       "m_star": {
           "model": "log_linear",
           "intercept": -20.2,
           "slope": -0.7,
       },
       "alpha": {
           "model": "log_linear",
           "intercept": -1.05,
           "slope": -0.08,
       },
   }

   fig, ax = plt.subplots(figsize=(7.0, 5.0))

   for sfr_value, color in zip(sfr_values, colors):
       sfr = np.full_like(absolute_mag, sfr_value)
       phi = lf(absolute_mag, sfr, **lf_kwargs)

       ax.plot(
           absolute_mag,
           phi,
           lw=3,
           color=color,
           label=rf"$\mathrm{{SFR}}={sfr_value}\ M_\odot\,\mathrm{{yr}}^{{-1}}$",
       )

   ax.set_yscale("log")
   ax.set_ylim(1.0e-8, 1.0e-1)
   ax.invert_xaxis()
   ax.set_xlabel("Absolute magnitude $M$", fontsize=LABEL_SIZE)
   ax.set_ylabel(
       r"$\Phi(M \mid \mathrm{SFR})$ "
       r"[$\mathrm{Mpc}^{-3}\,\mathrm{mag}^{-1}$]",
       fontsize=LABEL_SIZE,
   )
   ax.set_title("SFR-conditioned Schechter LF", fontsize=TITLE_SIZE)
   ax.tick_params(axis="both", labelsize=TICK_SIZE)
   ax.legend(frameon=True, fontsize=LEGEND_SIZE, loc="best")

   plt.tight_layout()


Lognormal conditional component
-------------------------------

A lognormal conditional component describes a population concentrated around a
characteristic luminosity at fixed condition. In magnitude space, this appears
as a relatively narrow feature centred on a mean absolute magnitude.

This example lets the mean absolute magnitude become brighter with redshift,
while the scatter is fixed. The peak therefore shifts to brighter magnitudes as
redshift increases, but the width of the component remains similar. This kind
of component is useful for representing a population with a preferred luminosity
scale rather than a broad Schechter-like faint-end tail.

.. plot::
   :include-source: True
   :width: 520

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from lfkit.models import make_conditional_lf
   from lfkit.models import lognormal_lf

   LABEL_SIZE = 15
   TICK_SIZE = 13
   TITLE_SIZE = 17
   LEGEND_SIZE = 15

   absolute_mag = np.linspace(-24.0, -16.0, 500)
   redshifts = [0.1, 0.6, 1.1]

   colors = cmr.take_cmap_colors(
       "cmr.guppy",
       len(redshifts),
       cmap_range=(0.0, 0.2),
   )

   lf = make_conditional_lf(lognormal_lf)
   lf_kwargs = {
       "mean_absolute_mag": {
           "model": "linear",
           "intercept": -20.8,
           "slope": -0.6,
           "x_ref": 0.1,
       },
       "sigma_log_luminosity": 0.18,
       "amplitude": {
           "model": "power_law",
           "amplitude": 8.0e-4,
           "exponent": 0.4,
           "offset": 1.0,
       },
   }

   fig, ax = plt.subplots(figsize=(7.0, 5.0))

   for z_value, color in zip(redshifts, colors):
       z = np.full_like(absolute_mag, z_value)
       phi = lf(absolute_mag, z, **lf_kwargs)

       ax.plot(
           absolute_mag,
           phi,
           lw=3,
           color=color,
           label=rf"$z={z_value}$",
       )

   ax.set_yscale("log")
   ax.set_ylim(1.0e-8, 1.0e-1)
   ax.invert_xaxis()
   ax.set_xlabel("Absolute magnitude $M$", fontsize=LABEL_SIZE)
   ax.set_ylabel(
       r"$\Phi_{\rm lognormal}(M \mid z)$ "
       r"[$\mathrm{Mpc}^{-3}\,\mathrm{mag}^{-1}$]",
       fontsize=LABEL_SIZE,
   )
   ax.set_title("Lognormal conditional LF component", fontsize=TITLE_SIZE)
   ax.tick_params(axis="both", labelsize=TICK_SIZE)
   ax.legend(frameon=True, fontsize=LEGEND_SIZE, loc="best")

   plt.tight_layout()


Double Schechter conditional component
--------------------------------------

The double Schechter component combines two Schechter-like terms with a shared
characteristic magnitude. This gives more flexibility than a single Schechter
function because the two components can have different normalizations and
faint-end slopes.

This example lets both component normalizations and slopes vary with redshift.
The model therefore changes both in amplitude and in shape.

.. plot::
   :include-source: True
   :width: 520

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from lfkit.models import make_conditional_lf
   from lfkit.models import double_schechter

   LABEL_SIZE = 15
   TICK_SIZE = 13
   TITLE_SIZE = 17
   LEGEND_SIZE = 15

   absolute_mag = np.linspace(-24.0, -14.0, 500)
   redshifts = [0.1, 0.6, 1.1]

   colors = cmr.take_cmap_colors(
       "cmr.guppy",
       len(redshifts),
       cmap_range=(0.0, 0.2),
   )

   lf = make_conditional_lf(double_schechter)
   lf_kwargs = {
       "phi_star": {
           "model": "power_law",
           "amplitude": 1.2e-3,
           "exponent": 0.5,
           "offset": 1.0,
       },
       "m_star": {
           "model": "linear",
           "intercept": -20.3,
           "slope": -0.5,
           "x_ref": 0.1,
       },
       "alpha": {
           "model": "linear",
           "intercept": -1.15,
           "slope": -0.10,
       },
       "beta": {
           "model": "linear",
           "intercept": -0.45,
           "slope": -0.05,
       },
       "m_transition": {
           "model": "linear",
           "intercept": -19.0,
           "slope": -0.3,
           "x_ref": 0.1,
       },
   }

   fig, ax = plt.subplots(figsize=(7.0, 5.0))

   for z_value, color in zip(redshifts, colors):
       z = np.full_like(absolute_mag, z_value)
       phi = lf(absolute_mag, z, **lf_kwargs)
       ax.plot(absolute_mag, phi, lw=3, color=color, label=rf"$z={z_value}$")

   ax.set_yscale("log")
   ax.set_ylim(1.0e-8, 1.0e-1)
   ax.invert_xaxis()
   ax.set_xlabel("Absolute magnitude $M$", fontsize=LABEL_SIZE)
   ax.set_ylabel(
       r"$\Phi_{\rm double}(M \mid z)$ "
       r"[$\mathrm{Mpc}^{-3}\,\mathrm{mag}^{-1}$]",
       fontsize=LABEL_SIZE,
   )
   ax.set_title("Double Schechter conditional LF component", fontsize=TITLE_SIZE)
   ax.tick_params(axis="both", labelsize=TICK_SIZE)
   ax.legend(frameon=True, fontsize=LEGEND_SIZE, loc="best")

   plt.tight_layout()


Standard, alternative, and lognormal component shapes
-----------------------------------------------------

It is useful to compare the component shapes at fixed condition before combining
them into more complicated models. This separates differences in functional
form from differences caused by redshift or halo-mass evolution.

The standard Schechter form has a power-law faint end and an exponential
bright-end cutoff. The alternative Schechter component has a different
faint-end slope. The lognormal component is localized around a characteristic
luminosity.
Together, these examples show the kinds of galaxy populations each component is
best suited to describe.

.. plot::
   :include-source: True
   :width: 520

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from lfkit.models import make_conditional_lf
   from lfkit.models import lognormal_lf
   from lfkit.models import schechter

   LABEL_SIZE = 15
   TICK_SIZE = 13
   TITLE_SIZE = 17
   LEGEND_SIZE = 15

   colors_blue = cmr.take_cmap_colors("cmr.guppy", 3, cmap_range=(0.8, 1.0))
   colors_red = cmr.take_cmap_colors("cmr.guppy", 3, cmap_range=(0.0, 0.2))
   colors_all = cmr.take_cmap_colors("cmr.guppy", 3, cmap_range=(0.0, 1.0))

   absolute_mag = np.linspace(-24.0, -14.0, 600)
   z_value = 0.6
   z = np.full_like(absolute_mag, z_value)

   schechter_lf = make_conditional_lf(schechter)
   schechter_lf_kwargs = {
       "phi_star": 1.0e-3,
       "m_star": -20.5,
       "alpha": -1.1,
   }

   modified_lf = make_conditional_lf(schechter)
   modified_lf_kwargs = {
       "phi_star": 1.0e-3,
       "m_star": -20.5,
       "alpha": -1.25,
   }

   lognormal_lf = make_conditional_lf(lognormal_lf)
   lognormal_lf_kwargs = {
       "mean_absolute_mag": -20.5,
       "sigma_log_luminosity": 0.20,
       "amplitude": 1.0e-3,
   }

   phi_schechter = schechter_lf(absolute_mag, z, **schechter_lf_kwargs)
   phi_modified = modified_lf(absolute_mag, z, **modified_lf_kwargs)
   phi_lognormal = lognormal_lf(absolute_mag, z, **lognormal_lf_kwargs)

   fig, ax = plt.subplots(figsize=(7.0, 5.0))

   ax.plot(
       absolute_mag,
       phi_schechter,
       lw=3,
       color=colors_blue[1],
       label="Standard Schechter",
   )
   ax.plot(
       absolute_mag,
       phi_modified,
       lw=3,
       color=colors_red[1],
       label="Alternative Schechter",
   )
   ax.plot(
       absolute_mag,
       phi_lognormal,
       lw=3,
       color=colors_all[1],
       label="Lognormal",
   )

   ax.set_yscale("log")
   ax.set_ylim(1.0e-8, 1.0e-1)
   ax.invert_xaxis()
   ax.set_xlabel("Absolute magnitude $M$", fontsize=LABEL_SIZE)
   ax.set_ylabel(
       r"$\Phi(M \mid z=0.6)$ "
       r"[$\mathrm{Mpc}^{-3}\,\mathrm{mag}^{-1}$]",
       fontsize=LABEL_SIZE,
   )
   ax.set_title("Conditional LF component shapes", fontsize=TITLE_SIZE)
   ax.tick_params(axis="both", labelsize=TICK_SIZE)
   ax.legend(frameon=True, fontsize=LEGEND_SIZE, loc="best")

   plt.tight_layout()


Composite conditional LF
------------------------

The composite luminosity function can combine any number of components.
Here, a lognormal component is combined with a generalized Schechter
component. This is useful
when one component is intended to describe a relatively narrow population and
the other describes a broader luminosity distribution.

This plot compares the lognormal component with the full two-component model at
a fixed redshift. The comparison shows where the narrow component contributes
most strongly and where the full model receives additional contribution from
the broader component.

.. plot::
   :include-source: True
   :width: 520

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from lfkit.models import make_conditional_lf
   from lfkit.models import composite_lf, lognormal_lf, schechter

   LABEL_SIZE = 15
   TICK_SIZE = 13
   TITLE_SIZE = 17
   LEGEND_SIZE = 15

   colors_blue = cmr.take_cmap_colors("cmr.guppy", 3, cmap_range=(0.8, 1.0))
   colors_all = cmr.take_cmap_colors("cmr.guppy", 3, cmap_range=(0.0, 1.0))

   absolute_mag = np.linspace(-24.0, -14.0, 500)
   z_value = 0.6
   z = np.full_like(absolute_mag, z_value)

   conditional_lognormal = make_conditional_lf(lognormal_lf)
   lognormal_lf_kwargs = {
       "mean_absolute_mag": {
           "model": "linear",
           "intercept": -20.8,
           "slope": -0.6,
           "x_ref": 0.1,
       },
       "sigma_log_luminosity": 0.18,
       "amplitude": {
           "model": "power_law",
           "amplitude": 8.0e-4,
           "exponent": 0.4,
           "offset": 1.0,
       },
   }

   total_lf = make_conditional_lf(composite_lf)
   schechter_lf_kwargs = {
       "phi_star": {
           "model": "power_law",
           "amplitude": 1.2e-3,
           "exponent": 0.5,
           "offset": 1.0,
       },
       "m_star": {
           "model": "linear",
           "intercept": -19.9,
           "slope": -0.5,
           "x_ref": 0.1,
       },
       "alpha": {
           "model": "linear",
           "intercept": -1.05,
           "slope": -0.10,
       },
       "cutoff_power": 2.0,
   }

   total_lf_kwargs = {
       "components": [
           (lognormal_lf, lognormal_lf_kwargs),
           (schechter, schechter_lf_kwargs),
       ],
   }

   lognormal_phi = conditional_lognormal(absolute_mag, z, **lognormal_lf_kwargs)
   total_phi = total_lf(absolute_mag, z, **total_lf_kwargs)

   fig, ax = plt.subplots(figsize=(7.0, 5.0))

   ax.plot(
       absolute_mag,
       lognormal_phi,
       lw=3,
       color=colors_blue[1],
       label="Lognormal component",
   )
   ax.plot(
       absolute_mag,
       total_phi,
       lw=3,
       color=colors_all[1],
       label="Composite total",
   )

   ax.set_yscale("log")
   ax.set_ylim(1.0e-8, 1.0e-1)
   ax.invert_xaxis()
   ax.set_xlabel("Absolute magnitude $M$", fontsize=LABEL_SIZE)
   ax.set_ylabel(
       r"$\Phi(M \mid z)$ [$\mathrm{Mpc}^{-3}\,\mathrm{mag}^{-1}$]",
       fontsize=LABEL_SIZE,
   )
   ax.set_title(r"Composite conditional LF at $z=0.6$", fontsize=TITLE_SIZE)
   ax.tick_params(axis="both", labelsize=TICK_SIZE)
   ax.legend(frameon=True, fontsize=LEGEND_SIZE, loc="best")

   plt.tight_layout()


Composite LF evolution
----------------------

The two-component conditional luminosity function can also be evaluated at
several redshifts. This shows how the total population changes when both
components depend on the conditioning variable.

Each curve is the sum of the lognormal and generalized Schechter components at one
redshift. Changes in the curves reflect the combined evolution of the component
amplitudes, characteristic magnitudes, and faint-end behaviour. This plot is a
compact way to check whether the full conditional model evolves in the expected
direction.

.. plot::
   :include-source: True
   :width: 520

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from lfkit.models import make_conditional_lf
   from lfkit.models import composite_lf, lognormal_lf, schechter

   LABEL_SIZE = 15
   TICK_SIZE = 13
   TITLE_SIZE = 17
   LEGEND_SIZE = 15

   absolute_mag = np.linspace(-24.0, -14.0, 500)
   redshifts = [0.1, 0.6, 1.1]

   colors = cmr.take_cmap_colors(
       "cmr.guppy",
       len(redshifts),
       cmap_range=(0.0, 0.2),
   )

   lf = make_conditional_lf(composite_lf)
   lognormal_lf_kwargs = {
       "mean_absolute_mag": {
           "model": "linear",
           "intercept": -20.8,
           "slope": -0.6,
           "x_ref": 0.1,
       },
       "sigma_log_luminosity": 0.18,
       "amplitude": {
           "model": "power_law",
           "amplitude": 8.0e-4,
           "exponent": 0.4,
           "offset": 1.0,
       },
   }

   schechter_lf_kwargs = {
       "phi_star": {
           "model": "power_law",
           "amplitude": 1.2e-3,
           "exponent": 0.5,
           "offset": 1.0,
       },
       "m_star": {
           "model": "linear",
           "intercept": -19.9,
           "slope": -0.5,
           "x_ref": 0.1,
       },
       "alpha": {
           "model": "linear",
           "intercept": -1.05,
           "slope": -0.10,
       },
       "cutoff_power": 2.0,
   }

   lf_kwargs = {
       "components": [
           (lognormal_lf, lognormal_lf_kwargs),
           (schechter, schechter_lf_kwargs),
       ],
   }

   fig, ax = plt.subplots(figsize=(7.0, 5.0))

   for z_value, color in zip(redshifts, colors):
       z = np.full_like(absolute_mag, z_value)
       phi = lf(absolute_mag, z, **lf_kwargs)

       ax.plot(
           absolute_mag,
           phi,
           lw=3,
           color=color,
           label=rf"$z={z_value}$",
       )

   ax.set_yscale("log")
   ax.set_ylim(1.0e-8, 1.0e-1)
   ax.invert_xaxis()
   ax.set_xlabel("Absolute magnitude $M$", fontsize=LABEL_SIZE)
   ax.set_ylabel(
       r"$\Phi_{\rm total}(M \mid z)$ "
       r"[$\mathrm{Mpc}^{-3}\,\mathrm{mag}^{-1}$]",
       fontsize=LABEL_SIZE,
   )
   ax.set_title("Composite conditional LF", fontsize=TITLE_SIZE)
   ax.tick_params(axis="both", labelsize=TICK_SIZE)
   ax.legend(frameon=True, fontsize=LEGEND_SIZE, loc="best")

   plt.tight_layout()


Integrated conditional number density
-------------------------------------

A conditional luminosity function can be integrated over absolute magnitude at
each value of the conditioning variable. The result is an integrated number
density,

.. math::

   n(x) = \int_{M_{\rm bright}}^{M_{\rm faint}} \Phi(M \mid x)\,\mathrm{d}M.

For redshift as the conditioning variable, this gives the number density of
galaxies inside the chosen magnitude range as a function of redshift.
The ``conditional_number_density`` function evaluates this integral directly
from the conditioning values and magnitude limits.

Alternatively, ``integrate_conditional_lf`` integrates over an
explicitly supplied magnitude grid. In this example, the redshift
array has shape ``(n_z, 1)`` and the magnitude array has shape
``(n_m,)``. Broadcasting produces a luminosity function array of
shape ``(n_z, n_m)``.

Integrating along the last axis returns one number density per
redshift. Both integration interfaces agree when they use the
same magnitude grid.

This example integrates the lognormal component and the full two-component
model. The gap between the curves shows the contribution from the broader
component in the two-component model.

.. plot::
   :include-source: True
   :width: 520

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from lfkit.models import make_conditional_lf
   from lfkit.models import composite_lf, lognormal_lf, schechter
   from lfkit.lf import (
       conditional_number_density,
       integrate_conditional_lf,
   )

   LABEL_SIZE = 15
   TICK_SIZE = 13
   TITLE_SIZE = 17
   LEGEND_SIZE = 15

   colors_blue = cmr.take_cmap_colors("cmr.guppy", 3, cmap_range=(0.8, 1.0))
   colors_all = cmr.take_cmap_colors("cmr.guppy", 3, cmap_range=(0.0, 1.0))

   redshift = np.linspace(0.05, 1.5, 180)

   conditional_lognormal = make_conditional_lf(lognormal_lf)
   lognormal_lf_kwargs = {
       "mean_absolute_mag": {
           "model": "linear",
           "intercept": -20.8,
           "slope": -0.6,
           "x_ref": 0.1,
       },
       "sigma_log_luminosity": 0.18,
       "amplitude": {
           "model": "power_law",
           "amplitude": 8.0e-4,
           "exponent": 0.4,
           "offset": 1.0,
       },
   }

   total_lf = make_conditional_lf(composite_lf)
   schechter_lf_kwargs = {
       "phi_star": {
           "model": "power_law",
           "amplitude": 1.2e-3,
           "exponent": 0.5,
           "offset": 1.0,
       },
       "m_star": {
           "model": "linear",
           "intercept": -19.9,
           "slope": -0.5,
           "x_ref": 0.1,
       },
       "alpha": {
           "model": "linear",
           "intercept": -1.05,
           "slope": -0.10,
       },
       "cutoff_power": 2.0,
   }

   total_lf_kwargs = {
       "components": [
           (lognormal_lf, lognormal_lf_kwargs),
           (schechter, schechter_lf_kwargs),
       ],
   }

   n_lognormal = conditional_number_density(
       redshift,
       conditional_lf=conditional_lognormal,
       conditional_lf_kwargs=lognormal_lf_kwargs,
       m_bright=-24.0,
       m_faint=-14.0,
       n_m=800,
   )

   n_total = conditional_number_density(
       redshift,
       conditional_lf=total_lf,
       conditional_lf_kwargs=total_lf_kwargs,
       m_bright=-24.0,
       m_faint=-14.0,
       n_m=800,
   )

   absolute_mag = np.linspace(-24.0, -14.0, 800)

   n_total_grid = integrate_conditional_lf(
       absolute_mag,
       redshift[:, None],
       conditional_lf=total_lf,
       conditional_lf_kwargs=total_lf_kwargs,
       axis=-1,
   )

   np.testing.assert_allclose(
       n_total_grid,
       n_total,
       rtol=1.0e-12,
   )

   fig, ax = plt.subplots(figsize=(7.0, 5.0))

   ax.plot(
       redshift,
       n_lognormal,
       lw=3,
       color=colors_blue[1],
       label="Lognormal component",
   )
   ax.plot(
       redshift,
       n_total,
       lw=3,
       color=colors_all[1],
       label="Composite total",
   )

   ax.set_yscale("log")
   ax.set_ylim(1.0e-4, 1.0e-1)
   ax.set_xlabel("Redshift $z$", fontsize=LABEL_SIZE)
   ax.set_ylabel(r"Integrated number density [$\mathrm{Mpc}^{-3}$]", fontsize=LABEL_SIZE)
   ax.set_title(r"Integrated conditional LF over $-24 \leq M \leq -14$", fontsize=TITLE_SIZE)
   ax.tick_params(axis="both", labelsize=TICK_SIZE)
   ax.legend(frameon=True, fontsize=LEGEND_SIZE, loc="best")

   plt.tight_layout()


Component fractions
-------------------

The relative contribution of the lognormal component can be summarized as a
fraction of the integrated two-component luminosity function,

.. math::

   f_{\rm lognormal}(z) = \frac{n_{\rm lognormal}(z)}{n_{\rm total}(z)}.

The remaining fraction is the contribution from the broader component in the
two-component model. This is often easier to interpret than comparing raw
number densities alone.

.. plot::
   :include-source: True
   :width: 520

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from lfkit.models import make_conditional_lf
   from lfkit.models import composite_lf, lognormal_lf, schechter
   from lfkit.lf import conditional_number_density

   LABEL_SIZE = 15
   TICK_SIZE = 13
   TITLE_SIZE = 17
   LEGEND_SIZE = 15

   colors_blue = cmr.take_cmap_colors("cmr.guppy", 3, cmap_range=(0.8, 1.0))
   colors_red = cmr.take_cmap_colors("cmr.guppy", 3, cmap_range=(0.0, 0.2))

   redshift = np.linspace(0.05, 1.5, 180)

   conditional_lognormal = make_conditional_lf(lognormal_lf)
   lognormal_lf_kwargs = {
       "mean_absolute_mag": {
           "model": "linear",
           "intercept": -20.8,
           "slope": -0.6,
           "x_ref": 0.1,
       },
       "sigma_log_luminosity": 0.18,
       "amplitude": {
           "model": "power_law",
           "amplitude": 8.0e-4,
           "exponent": 0.4,
           "offset": 1.0,
       },
   }

   total_lf = make_conditional_lf(composite_lf)
   schechter_lf_kwargs = {
       "phi_star": {
           "model": "power_law",
           "amplitude": 1.2e-3,
           "exponent": 0.5,
           "offset": 1.0,
       },
       "m_star": {
           "model": "linear",
           "intercept": -19.9,
           "slope": -0.5,
           "x_ref": 0.1,
       },
       "alpha": {
           "model": "linear",
           "intercept": -1.05,
           "slope": -0.10,
       },
       "cutoff_power": 2.0,
   }

   total_lf_kwargs = {
       "components": [
           (lognormal_lf, lognormal_lf_kwargs),
           (schechter, schechter_lf_kwargs),
       ],
   }

   n_lognormal = conditional_number_density(
       redshift,
       conditional_lf=conditional_lognormal,
       conditional_lf_kwargs=lognormal_lf_kwargs,
       m_bright=-24.0,
       m_faint=-14.0,
       n_m=800,
   )

   n_total = conditional_number_density(
       redshift,
       conditional_lf=total_lf,
       conditional_lf_kwargs=total_lf_kwargs,
       m_bright=-24.0,
       m_faint=-14.0,
       n_m=800,
   )

   lognormal_fraction = n_lognormal / n_total
   broad_fraction = 1.0 - lognormal_fraction

   fig, ax = plt.subplots(figsize=(7.0, 5.0))

   ax.plot(
       redshift,
       lognormal_fraction,
       lw=3,
       color=colors_blue[1],
       label="Lognormal fraction",
   )
   ax.plot(
       redshift,
       broad_fraction,
       lw=3,
       color=colors_red[1],
       label="Broad component fraction",
   )

   ax.set_ylim(-0.05, 1.05)
   ax.set_xlabel("Redshift $z$", fontsize=LABEL_SIZE)
   ax.set_ylabel("Fraction of integrated LF", fontsize=LABEL_SIZE)
   ax.set_title(r"Component fractions over $-24 \leq M \leq -14$", fontsize=TITLE_SIZE)
   ax.tick_params(axis="both", labelsize=TICK_SIZE)
   ax.legend(frameon=True, fontsize=LEGEND_SIZE, loc="center right")

   plt.tight_layout()


Composite LF surface
--------------------

The full two-component conditional luminosity function can be shown as a
surface in the magnitude-redshift plane. This combines the component structure
and the redshift evolution in a single diagnostic plot.

The filled colour scale shows :math:`\log_{10}\Phi_{\rm total}(M \mid z)`.
The contours mark constant abundance levels. This view is useful for checking
whether the narrow component, broad component, and redshift dependence combine
smoothly across the full domain. It also makes it easier to identify where the
model predicts the largest abundance of galaxies.

.. plot::
   :include-source: True
   :width: 560

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from lfkit.models import make_conditional_lf
   from lfkit.models import composite_lf, lognormal_lf, schechter

   LABEL_SIZE = 15
   TICK_SIZE = 13
   TITLE_SIZE = 17

   absolute_mag = np.linspace(-24.0, -14.0, 220)
   redshift = np.linspace(0.0, 1.5, 180)

   mag_grid, z_grid = np.meshgrid(absolute_mag, redshift)

   lf = make_conditional_lf(composite_lf)
   lognormal_lf_kwargs = {
       "mean_absolute_mag": {
           "model": "linear",
           "intercept": -20.8,
           "slope": -0.6,
           "x_ref": 0.1,
       },
       "sigma_log_luminosity": 0.18,
       "amplitude": {
           "model": "power_law",
           "amplitude": 8.0e-4,
           "exponent": 0.4,
           "offset": 1.0,
       },
   }

   schechter_lf_kwargs = {
       "phi_star": {
           "model": "power_law",
           "amplitude": 1.2e-3,
           "exponent": 0.5,
           "offset": 1.0,
       },
       "m_star": {
           "model": "linear",
           "intercept": -19.9,
           "slope": -0.5,
           "x_ref": 0.1,
       },
       "alpha": {
           "model": "linear",
           "intercept": -1.05,
           "slope": -0.10,
       },
       "cutoff_power": 2.0,
   }

   lf_kwargs = {
       "components": [
           (lognormal_lf, lognormal_lf_kwargs),
           (schechter, schechter_lf_kwargs),
       ],
   }

   phi = np.clip(lf(mag_grid, z_grid, **lf_kwargs), 1.0e-8, 1.0e-1)
   log_phi = np.log10(phi)

   fig, ax = plt.subplots(figsize=(7.2, 5.0))

   mesh = ax.pcolormesh(
       absolute_mag,
       redshift,
       log_phi,
       shading="auto",
       cmap="cmr.guppy",
   )

   contour_levels = [-5.0, -4.0, -3.0, -2.0]
   contours = ax.contour(
       absolute_mag,
       redshift,
       log_phi,
       levels=contour_levels,
       colors="white",
       linewidths=1.5,
       linestyles="solid",
   )
   ax.clabel(contours, inline=True, fontsize=TICK_SIZE, fmt=r"$10^{%.0f}$")

   ax.invert_xaxis()
   ax.set_xlabel("Absolute magnitude $M$", fontsize=LABEL_SIZE)
   ax.set_ylabel("Redshift $z$", fontsize=LABEL_SIZE)
   ax.set_title("Composite conditional LF surface", fontsize=TITLE_SIZE)
   ax.tick_params(axis="both", labelsize=TICK_SIZE)

   cbar = fig.colorbar(mesh, ax=ax)
   cbar.set_label(
       r"$\log_{10}\Phi_{\rm total}(M \mid z)$ "
       r"[$\log_{10}(\mathrm{Mpc}^{-3}\,\mathrm{mag}^{-1})$]",
       fontsize=LABEL_SIZE,
   )
   cbar.ax.tick_params(labelsize=TICK_SIZE)

   plt.tight_layout()


Halo-mass conditional luminosity function
-----------------------------------------

The conditioning variable does not need to be redshift. In halo-model
applications, a conditional luminosity function is often written as
:math:`\Phi(M \mid M_h)`, where :math:`M_h` is halo mass. This describes the
luminosity distribution of galaxies hosted by halos of a given mass.

This example uses log halo mass as the conditioning variable. The lognormal
mean magnitude becomes brighter in more massive halos, and the amplitude also
increases with halo mass. The interpretation is that more massive halos host
brighter and more abundant galaxies in this toy model.

.. plot::
   :include-source: True
   :width: 520

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from lfkit.models import make_conditional_lf
   from lfkit.models import lognormal_lf

   LABEL_SIZE = 15
   TICK_SIZE = 13
   TITLE_SIZE = 17
   LEGEND_SIZE = 15

   absolute_mag = np.linspace(-24.0, -16.0, 600)
   log_halo_masses = [11.5, 12.0, 12.5, 13.0]

   colors = cmr.take_cmap_colors(
       "cmr.guppy",
       len(log_halo_masses),
       cmap_range=(0.0, 0.2),
   )

   lf = make_conditional_lf(lognormal_lf)
   lf_kwargs = {
       "mean_absolute_mag": {
           "model": "linear",
           "intercept": -20.0,
           "slope": -0.8,
           "x_ref": 12.0,
       },
       "sigma_log_luminosity": 0.18,
       "amplitude": {
           "model": "exponential10",
           "amplitude": 5.0e-4,
           "exponent": 0.3,
           "x_ref": 12.0,
       },
   }

   fig, ax = plt.subplots(figsize=(7.0, 5.0))

   for log_mh, color in zip(log_halo_masses, colors):
       condition = np.full_like(absolute_mag, log_mh)
       phi = lf(absolute_mag, condition, **lf_kwargs)

       ax.plot(
           absolute_mag,
           phi,
           lw=3,
           color=color,
           label=rf"$\log_{{10}} M_h={log_mh}$",
       )

   ax.set_yscale("log")
   ax.set_ylim(1.0e-8, 1.0e-1)
   ax.invert_xaxis()
   ax.set_xlabel("Absolute magnitude $M$", fontsize=LABEL_SIZE)
   ax.set_ylabel(
       r"$\Phi(M \mid M_h)$ [$\mathrm{Mpc}^{-3}\,\mathrm{mag}^{-1}$]",
       fontsize=LABEL_SIZE,
   )
   ax.set_title("Halo-mass conditional lognormal LF", fontsize=TITLE_SIZE)
   ax.tick_params(axis="both", labelsize=TICK_SIZE)
   ax.legend(frameon=True, fontsize=LEGEND_SIZE, loc="best")

   plt.tight_layout()


Mean luminosity ratio from a conditional luminosity function
------------------------------------------------------------

Weighted integrals can be used to compute summary statistics of a
conditional luminosity function. Instead of only counting galaxies, the
integral can weight each magnitude by a physically meaningful quantity.

For a general set of conditioning variables :math:`\boldsymbol{x}`, the
weighted integral is

.. math::

   I_w(\boldsymbol{x}) =
   \int_{M_{\rm bright}}^{M_{\rm faint}}
   w(M,\boldsymbol{x})\,
   \Phi(M\mid\boldsymbol{x})\,\mathrm{d}M.

The functions ``conditional_weighted_density`` and
``integrate_weighted_conditional_lf`` accept arbitrary finite real weights,
including positive, negative, and zero values.

The former integrates between specified magnitude limits, while the latter
integrates over an explicitly supplied magnitude grid.

Both follow the same weighting convention as ``lf_weighted_integral``.
When a weight represents a physical selection probability, its values should
lie between zero and one. General conditional weighted integrals do not
enforce this probability constraint.

For example, the mean luminosity ratio relative to a reference magnitude is

.. math::

   \left\langle \frac{L}{L_{\rm ref}} \right\rangle(x)
   =
   \frac{
   \int (L/L_{\rm ref}) \Phi(M \mid x)\,\mathrm{d}M
   }{
   \int \Phi(M \mid x)\,\mathrm{d}M
   }.

This example uses ``conditional_weighted_density`` and
``conditional_number_density`` on a two-component conditional luminosity
function. The numerator is a luminosity-weighted integral and the
denominator is the number density. Their ratio gives the average luminosity of
the selected population relative to the chosen reference luminosity.

The example also evaluates the weighted integral using
``integrate_weighted_conditional_lf`` on an explicit magnitude grid.
The two weighted integration interfaces produce equivalent results
when evaluated on the same grid.

.. plot::
   :include-source: True
   :width: 520

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from lfkit.models import make_conditional_lf
   from lfkit.models import composite_lf, lognormal_lf, schechter
   from lfkit.lf import (
       conditional_number_density,
       conditional_weighted_density,
       integrate_weighted_conditional_lf,
       luminosity_weight,
   )

   LABEL_SIZE = 15
   TICK_SIZE = 13
   TITLE_SIZE = 17

   redshift = np.linspace(0.05, 1.5, 180)
   reference_mag = -20.5

   lf = make_conditional_lf(composite_lf)
   lognormal_lf_kwargs = {
       "mean_absolute_mag": {
           "model": "linear",
           "intercept": -20.8,
           "slope": -0.6,
           "x_ref": 0.1,
       },
       "sigma_log_luminosity": 0.18,
       "amplitude": {
           "model": "power_law",
           "amplitude": 8.0e-4,
           "exponent": 0.4,
           "offset": 1.0,
       },
   }

   schechter_lf_kwargs = {
       "phi_star": {
           "model": "power_law",
           "amplitude": 1.2e-3,
           "exponent": 0.5,
           "offset": 1.0,
       },
       "m_star": {
           "model": "linear",
           "intercept": -19.9,
           "slope": -0.5,
           "x_ref": 0.1,
       },
       "alpha": {
           "model": "linear",
           "intercept": -1.05,
           "slope": -0.10,
       },
       "cutoff_power": 2.0,
   }

   lf_kwargs = {
       "components": [
           (lognormal_lf, lognormal_lf_kwargs),
           (schechter, schechter_lf_kwargs),
       ],
   }

   number_density = conditional_number_density(
       redshift,
       conditional_lf=lf,
       conditional_lf_kwargs=lf_kwargs,
       m_bright=-24.0,
       m_faint=-14.0,
       n_m=800,
   )

   weighted_luminosity_ratio = conditional_weighted_density(
       redshift,
       conditional_lf=lf,
       conditional_lf_kwargs=lf_kwargs,
       weight=luminosity_weight,
       weight_kwargs={"m_reference": reference_mag},
       m_bright=-24.0,
       m_faint=-14.0,
       n_m=800,
   )

   absolute_mag = np.linspace(-24.0, -14.0, 800)

   weighted_luminosity_grid = integrate_weighted_conditional_lf(
       absolute_mag,
       redshift[:, None],
       conditional_lf=lf,
       conditional_lf_kwargs=lf_kwargs,
       weight=luminosity_weight,
       weight_kwargs={"m_reference": reference_mag},
       axis=-1,
   )

   np.testing.assert_allclose(
       weighted_luminosity_grid,
       weighted_luminosity_ratio,
       rtol=1.0e-12,
   )

   mean_luminosity_ratio = weighted_luminosity_ratio / number_density

   fig, ax = plt.subplots(figsize=(7.0, 5.0))

   ax.plot(
       redshift,
       mean_luminosity_ratio,
       lw=3,
       color=cmr.take_cmap_colors("cmr.guppy", 3, cmap_range=(0.0, 0.2))[1],
   )

   ax.set_xlabel("Redshift $z$", fontsize=LABEL_SIZE)
   ax.set_ylabel(r"Mean luminosity ratio $\langle L/L_{\rm ref} \rangle$", fontsize=LABEL_SIZE)
   ax.set_title("Mean luminosity ratio of the conditional LF", fontsize=TITLE_SIZE)
   ax.tick_params(axis="both", labelsize=TICK_SIZE)

   plt.tight_layout()


Selection-limited conditional number density
--------------------------------------------

The LFKit API can integrate a conditional luminosity function over finite
magnitude bounds. This is useful for survey-like selections where only galaxies
brighter than a limiting absolute magnitude contribute to the observed sample.

Here, the limiting absolute magnitude becomes brighter with redshift. The
example compares the full number density over a fixed reference magnitude range
with the number density brighter than the redshift-dependent limit. The gap
between the two curves shows how much of the luminosity function is excluded by
the selection.

.. plot::
   :include-source: True
   :width: 520

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from lfkit.models import make_conditional_lf
   from lfkit.models import composite_lf, lognormal_lf, schechter
   from lfkit.lf import conditional_number_density

   LABEL_SIZE = 15
   TICK_SIZE = 13
   TITLE_SIZE = 17
   LEGEND_SIZE = 15

   redshift = np.linspace(0.05, 1.5, 180)

   lf = make_conditional_lf(composite_lf)
   lognormal_lf_kwargs = {
       "mean_absolute_mag": {
           "model": "linear",
           "intercept": -20.8,
           "slope": -0.6,
           "x_ref": 0.1,
       },
       "sigma_log_luminosity": 0.18,
       "amplitude": {
           "model": "power_law",
           "amplitude": 8.0e-4,
           "exponent": 0.4,
           "offset": 1.0,
       },
   }

   schechter_lf_kwargs = {
       "phi_star": {
           "model": "power_law",
           "amplitude": 1.2e-3,
           "exponent": 0.5,
           "offset": 1.0,
       },
       "m_star": {
           "model": "linear",
           "intercept": -19.9,
           "slope": -0.5,
           "x_ref": 0.1,
       },
       "alpha": {
           "model": "linear",
           "intercept": -1.05,
           "slope": -0.10,
       },
       "cutoff_power": 2.0,
   }

   lf_kwargs = {
       "components": [
           (lognormal_lf, lognormal_lf_kwargs),
           (schechter, schechter_lf_kwargs),
       ],
   }

   limiting_mag = -18.5 - 1.2 * redshift

   n_total = conditional_number_density(
       redshift,
       conditional_lf=lf,
       conditional_lf_kwargs=lf_kwargs,
       m_bright=-24.0,
       m_faint=-14.0,
       n_m=800,
   )

   n_selected = conditional_number_density(
       redshift,
       conditional_lf=lf,
       conditional_lf_kwargs=lf_kwargs,
       m_bright=-24.0,
       m_faint=limiting_mag,
       n_m=800,
   )

   colors_blue = cmr.take_cmap_colors("cmr.guppy", 3, cmap_range=(0.8, 1.0))
   colors_red = cmr.take_cmap_colors("cmr.guppy", 3, cmap_range=(0.0, 0.2))

   fig, ax = plt.subplots(figsize=(7.0, 5.0))

   ax.plot(
       redshift,
       n_total,
       lw=3,
       color=colors_blue[1],
       label="Full magnitude range",
   )
   ax.plot(
       redshift,
       n_selected,
       lw=3,
       color=colors_red[1],
       label="Brighter than limit",
   )

   ax.set_yscale("log")
   ax.set_ylim(1.0e-4, 1.0e-1)
   ax.set_xlabel("Redshift $z$", fontsize=LABEL_SIZE)
   ax.set_ylabel(
       r"Integrated number density [$\mathrm{Mpc}^{-3}$]",
       fontsize=LABEL_SIZE,
   )
   ax.set_title("Selection-limited conditional number density", fontsize=TITLE_SIZE)
   ax.tick_params(axis="both", labelsize=TICK_SIZE)
   ax.legend(frameon=True, fontsize=LEGEND_SIZE, loc="best")

   plt.tight_layout()


Selection fraction
------------------

The selected fraction is the ratio between the number density brighter than the
redshift-dependent limiting magnitude and the number density over the full
reference magnitude range,

.. math::

   f_{\rm selected}(z)
   =
   \frac{
   n(M_{\rm bright} \leq M \leq M_{\rm lim}(z))
   }{
   n(M_{\rm bright} \leq M \leq M_{\rm faint})
   }.

This diagnostic compresses the selection effect into a number between zero and
one. Values close to one mean that most of the reference luminosity function is
included by the selection. Smaller values mean that the limiting magnitude
removes a larger fraction of the population.

.. plot::
   :include-source: True
   :width: 520

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from lfkit.models import make_conditional_lf
   from lfkit.models import composite_lf, lognormal_lf, schechter
   from lfkit.lf import conditional_number_density

   LABEL_SIZE = 15
   TICK_SIZE = 13
   TITLE_SIZE = 17

   redshift = np.linspace(0.05, 1.5, 180)

   lf = make_conditional_lf(composite_lf)
   lognormal_lf_kwargs = {
       "mean_absolute_mag": {
           "model": "linear",
           "intercept": -20.8,
           "slope": -0.6,
           "x_ref": 0.1,
       },
       "sigma_log_luminosity": 0.18,
       "amplitude": {
           "model": "power_law",
           "amplitude": 8.0e-4,
           "exponent": 0.4,
           "offset": 1.0,
       },
   }

   schechter_lf_kwargs = {
       "phi_star": {
           "model": "power_law",
           "amplitude": 1.2e-3,
           "exponent": 0.5,
           "offset": 1.0,
       },
       "m_star": {
           "model": "linear",
           "intercept": -19.9,
           "slope": -0.5,
           "x_ref": 0.1,
       },
       "alpha": {
           "model": "linear",
           "intercept": -1.05,
           "slope": -0.10,
       },
       "cutoff_power": 2.0,
   }

   lf_kwargs = {
       "components": [
           (lognormal_lf, lognormal_lf_kwargs),
           (schechter, schechter_lf_kwargs),
       ],
   }

   limiting_mag = -18.5 - 1.2 * redshift

   n_total = conditional_number_density(
       redshift,
       conditional_lf=lf,
       conditional_lf_kwargs=lf_kwargs,
       m_bright=-24.0,
       m_faint=-14.0,
       n_m=800,
   )

   n_selected = conditional_number_density(
       redshift,
       conditional_lf=lf,
       conditional_lf_kwargs=lf_kwargs,
       m_bright=-24.0,
       m_faint=limiting_mag,
       n_m=800,
   )

   selected_fraction = n_selected / n_total

   color = cmr.take_cmap_colors("cmr.guppy", 3, cmap_range=(0.0, 0.2))[1]

   fig, ax = plt.subplots(figsize=(7.0, 5.0))

   ax.plot(redshift, selected_fraction, lw=3, color=color)

   ax.set_ylim(-0.05, 1.05)
   ax.set_xlabel("Redshift $z$", fontsize=LABEL_SIZE)
   ax.set_ylabel("Selected fraction", fontsize=LABEL_SIZE)
   ax.set_title("Fraction brighter than the limiting magnitude", fontsize=TITLE_SIZE)
   ax.tick_params(axis="both", labelsize=TICK_SIZE)

   plt.tight_layout()


Cacciato conditional luminosity functions
-----------------------------------------

A physically motivated halo-mass conditional luminosity function is
provided by the Cacciato et al. model
(`arXiv:1207.0503 <https://arxiv.org/abs/1207.0503>`_).

The total conditional luminosity function is the sum of central and
satellite galaxy populations,

.. math::

   \Phi(M \mid M_{\rm h})
   =
   \Phi_{\rm c}(M \mid M_{\rm h})
   +
   \Phi_{\rm s}(M \mid M_{\rm h}).

The central population follows a lognormal luminosity distribution,
while the satellite population follows a Schechter distribution
with a quadratic exponential cutoff.

The characteristic central luminosity follows a double power law,

.. math::

   L_{\rm c}(M_{\rm h})
   =
   L_0
   \frac{(M_{\rm h}/M_1)^{\gamma_1}}
        {(1+M_{\rm h}/M_1)^{\gamma_1-\gamma_2}}.

The characteristic satellite luminosity is related to the central
luminosity through

.. math::

   L_{\rm s}^{\star}(M_{\rm h})
   =
   0.562 L_{\rm c}(M_{\rm h}).

The satellite normalization follows

.. math::

   \log_{10}\phi_{\rm s}^{\star}
   =
   b_0+b_1u+b_2u^2,

where

.. math::

   u
   =
   \log_{10}
   \left(
   \frac{M_{\rm h}}{10^{12}h^{-1}M_\odot}
   \right).

LFKit provides three directly callable models:

* :func:`lfkit.models.cacciato_central_clf`,
* :func:`lfkit.models.cacciato_satellite_clf`,
* :func:`lfkit.models.cacciato_clf`.

All model parameters can be supplied explicitly. The default parameters
follow the reference Cacciato-style model.

Halo masses are supplied in units of :math:`h^{-1}M_\odot`.
The luminosity convention is :math:`h^{-2}L_\odot`.
The ``m_reference`` parameter specifies the magnitude corresponding to
unit luminosity in this convention. The examples below use
``m_reference=0.0`` as a reference convention rather than a physical
solar absolute magnitude.

.. plot::
   :include-source: True
   :width: 700

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from lfkit.models import (
       cacciato_central_clf,
       cacciato_satellite_clf,
       cacciato_clf,
   )

   LABEL_SIZE = 15
   TICK_SIZE = 13
   TITLE_SIZE = 17
   LEGEND_SIZE = 12

   absolute_mag = np.linspace(-32.0, -15.0, 800)
   halo_masses = [1e12, 1e13, 1e14]

   colors = cmr.take_cmap_colors(
       "cmr.guppy", 3, cmap_range=(0.0, 0.3)
   )

   fig, axes = plt.subplots(
       1, 3, figsize=(15.0, 4.8), sharey=True
   )

   for ax, halo_mass in zip(axes, halo_masses, strict=True):
       central = cacciato_central_clf(absolute_mag, halo_mass)
       satellite = cacciato_satellite_clf(absolute_mag, halo_mass)
       total = cacciato_clf(absolute_mag, halo_mass)

       ax.plot(
           absolute_mag, central,
           color=colors[0], lw=2.5, ls="--", label="Central",
       )
       ax.plot(
           absolute_mag, satellite,
           color=colors[1], lw=2.5, ls=":", label="Satellite",
       )
       ax.plot(
           absolute_mag, total,
           color=colors[2], lw=3, label="Total",
       )

       ax.set_yscale("log")
       ax.set_ylim(1e-5, 1e2)
       ax.invert_xaxis()
       ax.set_xlabel("Magnitude $M$", fontsize=LABEL_SIZE)
       ax.set_title(
           rf"$M_{{\rm h}}=10^{{{np.log10(halo_mass):.0f}}}"
           r"h^{-1}M_\odot$",
           fontsize=TITLE_SIZE,
       )
       ax.tick_params(axis="both", labelsize=TICK_SIZE)

   axes[0].set_ylabel(
       r"$\Phi(M\mid M_{\rm h})$ [$\mathrm{mag}^{-1}$]",
       fontsize=LABEL_SIZE,
   )
   axes[0].legend(frameon=True, fontsize=LEGEND_SIZE)

   plt.tight_layout()


Halo occupation from conditional luminosity functions
-----------------------------------------------------

Integrating a halo-mass conditional luminosity function over a
magnitude interval gives the mean number of galaxies per halo,

.. math::

   \langle N \mid M_{\rm h}\rangle
   =
   \int_{M_{\rm bright}}^{M_{\rm faint}}
   \Phi(M \mid M_{\rm h})\,\mathrm{d}M.

The central occupation is bounded by one, while the satellite
occupation can exceed one. The total occupation is the sum of
both populations.

The generic ``conditional_number_density`` integration function
can be used directly with the Cacciato models. In this case,
the result represents a dimensionless mean occupation rather
than a comoving number density.

.. plot::
   :include-source: True
   :width: 520

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from lfkit.lf import conditional_number_density
   from lfkit.models import (
       cacciato_central_clf,
       cacciato_satellite_clf,
       cacciato_clf,
   )

   LABEL_SIZE = 15
   TICK_SIZE = 13
   TITLE_SIZE = 17
   LEGEND_SIZE = 15

   halo_mass = np.geomspace(1e10, 1e15, 200)

   integration_kwargs = {
       "m_bright": -35.0,
       "m_faint": -20.0,
       "n_m": 2048,
   }

   models = {
       "Central": cacciato_central_clf,
       "Satellite": cacciato_satellite_clf,
       "Total": cacciato_clf,
   }

   colors = cmr.take_cmap_colors(
       "cmr.guppy", 3, cmap_range=(0.0, 0.3)
   )

   fig, ax = plt.subplots(figsize=(7.0, 5.0))

   for (label, model), color, style in zip(
       models.items(), colors, ["--", ":", "-"], strict=True
   ):
       occupation = conditional_number_density(
           halo_mass,
           conditional_lf=model,
           **integration_kwargs,
       )

       ax.plot(
           halo_mass,
           occupation,
           lw=3,
           ls=style,
           color=color,
           label=label,
       )

   ax.set_xscale("log")
   ax.set_yscale("log")
   ax.set_ylim(1e-4, 1e3)
   ax.set_xlabel(
       r"Halo mass $M_{\rm h}$ [$h^{-1}M_\odot$]",
       fontsize=LABEL_SIZE,
   )
   ax.set_ylabel(
       r"$\langle N\mid M_{\rm h}\rangle$",
       fontsize=LABEL_SIZE,
   )
   ax.set_title("Halo occupation", fontsize=TITLE_SIZE)
   ax.tick_params(axis="both", labelsize=TICK_SIZE)
   ax.legend(frameon=True, fontsize=LEGEND_SIZE, loc="best")

   plt.tight_layout()


Multiple conditioning variables
-------------------------------

A conditional luminosity function may depend on multiple physical
variables simultaneously.

This example constructs a Schechter luminosity function conditioned
on both halo mass and redshift.

The normalization follows a power law in halo mass, while the
characteristic magnitude evolves linearly with redshift.

The parameters are illustrative and do not represent a calibrated
galaxy population model.

.. plot::
   :include-source: True
   :width: 720

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from lfkit.models import make_conditional_lf
   from lfkit.models import schechter
   from lfkit.parameters import linear, power_law

   LABEL_SIZE = 15
   TICK_SIZE = 13
   TITLE_SIZE = 17
   LEGEND_SIZE = 13

   magnitude = np.linspace(-25.0, -17.0, 400)
   halo_masses = np.array([1.0e12, 1.0e13, 1.0e14])
   redshifts = np.array([0.0, 0.5, 1.0])

   conditional_lf = make_conditional_lf(schechter)

   phi_star = power_law(
       halo_masses,
       amplitude=0.5,
       exponent=0.8,
       x_ref=1.0e12,
   )

   m_star = linear(
       redshifts,
       intercept=-20.5,
       slope=-0.8,
   )

   phi = conditional_lf(
       magnitude[None, None, :],
       halo_masses[:, None, None],
       redshifts[None, :, None],
       phi_star=phi_star[:, None, None],
       m_star=m_star[None, :, None],
       alpha=-1.1,
   )

   colors = cmr.take_cmap_colors(
       "cmr.guppy", len(halo_masses), cmap_range=(0.0, 1.0)
   )

   fig, axes = plt.subplots(
       1, 3,
       figsize=(13.0, 4.5),
       sharex=True,
       sharey=True,
   )

   for j, (ax, z) in enumerate(zip(axes, redshifts)):
       for i, (mass, color) in enumerate(zip(halo_masses, colors)):
           ax.plot(
               magnitude,
               phi[i, j],
               lw=3,
               color=color,
               label=rf"$\log_{{10}} M_h={np.log10(mass):.0f}$",
           )

       ax.set_yscale("log")
       ax.set_ylim(1.0e-3, 1.0e3)
       ax.set_xlabel("Absolute magnitude", fontsize=LABEL_SIZE)
       ax.set_title(rf"$z={z:.1f}$", fontsize=TITLE_SIZE)
       ax.tick_params(axis="both", labelsize=TICK_SIZE)

   axes[0].set_ylabel(
       r"$\Phi(M\mid M_h,z)$ [galaxies per halo per mag]",
       fontsize=LABEL_SIZE,
   )

   axes[-1].legend(frameon=True, fontsize=LEGEND_SIZE)
   fig.tight_layout()
