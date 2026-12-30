.. |lfkitlogo| image:: /_static/logos/lfkit_logo-icon.png
   :alt: LFKit logo
   :width: 50px

|lfkitlogo| Magnitude integrals
===============================

This page shows how to integrate a luminosity-function model
over absolute magnitude.

The examples use the public functional API in ``lfkit.lf``.
Each function accepts a luminosity-function callable and its model
parameters explicitly.

Magnitude integrals are useful when a luminosity function is used to predict
number densities, luminosity-weighted summaries, or selected fractions over a
finite magnitude range.

The number-density units follow the normalization supplied to the luminosity
function. For example, if the Schechter normalization ``phi_star`` is supplied
in :math:`{\rm Mpc}^{-3}`, the luminosity function has units of
:math:`{\rm Mpc}^{-3}\,{\rm mag}^{-1}`, and magnitude-integrated number
densities have units of :math:`{\rm Mpc}^{-3}`.


Weighted integration
--------------------

A general weighted luminosity function integral has the form

.. math::

   I_w(z) =
   \int_{M_{\rm bright}}^{M_{\rm faint}}
   w(M,z)\,\phi(M,z)\,\mathrm{d}M.

The weight determines which property of the galaxy population is integrated.
LFKit provides the following functions in ``lfkit.lf``:

* ``integrated_number_density`` integrates the luminosity function without
  additional weighting.
* ``lf_weighted_integral`` accepts arbitrary finite real weights, including
  positive, negative, and zero values.
* ``integrated_luminosity_density`` weights galaxies by their luminosity
  relative to a reference luminosity.
* ``selection_weighted_number_density`` weights galaxies by their selection
  probability, which must lie between zero and one.

Weights may be numerical scalars, arrays, or callables.
Callable parameters can be supplied through the corresponding keyword
argument dictionary.

General weights are not restricted to probabilities.
For example, inverse-completeness weights greater than one and signed
statistical weights can be used with ``lf_weighted_integral``.
The luminosity function itself must remain finite and non-negative.


Integrated number density
-------------------------

The integrated number density is the luminosity function integrated over a
finite absolute magnitude range. It gives the abundance of galaxies retained by
a chosen magnitude selection.

This example compares a bright sample to a broader sample that also includes
fainter galaxies. The broader magnitude range gives a larger number density
because more of the faint end of the luminosity function is included. In
practice, these magnitude limits can be changed to match a survey cut, a
science sample definition, or a test range used for model comparisons.

.. plot::
   :include-source: True
   :width: 520

   import numpy as np
   import matplotlib.pyplot as plt
   from lfkit.style import apply_style, get_colors
   from matplotlib.ticker import LogLocator, LogFormatterMathtext

   from lfkit.models import evolving_schechter
   from lfkit.lf import integrated_number_density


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

   n_bright = integrated_number_density(
       redshift,
       lf_model,
       m_bright=-24.0,
       m_faint=-20.0,
       n_m=800,
       lf_kwargs=lf_kwargs,
   )

   n_total = integrated_number_density(
       redshift,
       lf_model,
       m_bright=-24.0,
       m_faint=-16.0,
       n_m=800,
       lf_kwargs=lf_kwargs,
   )

   red = get_colors(3)[1]
   blue = get_colors(3, scheme="blue")[1]

   apply_style()

   fig, ax = plt.subplots()
   ax.plot(
       redshift,
       n_bright,
       color=red,
       label=r"$-24 \leq M \leq -20$",
   )
   ax.plot(
       redshift,
       n_total,
       color=blue,
       label=r"$-24 \leq M \leq -16$",
   )

   ax.set_yscale("log")
   ax.yaxis.set_major_locator(LogLocator(base=10.0, numticks=5))
   ax.yaxis.set_major_formatter(LogFormatterMathtext(base=10.0))
   ax.yaxis.set_minor_locator(
       LogLocator(base=10.0, subs=np.arange(2, 10) * 0.1, numticks=12)
   )

   ax.set_xlabel("Redshift $z$")
   ax.set_ylabel(r"Number density [$\mathrm{Mpc}^{-3}$]")
   ax.set_title("Integrated LF number density")
   ax.legend()
   plt.tight_layout()


Cumulative number density
-------------------------

The number density can also be viewed as a cumulative function of the faint
absolute magnitude limit. Here the bright limit is held fixed, while the faint
limit is moved across the luminosity function.

This diagnostic is useful for checking how much faint galaxies contribute to
the total abundance. As the faint limit moves to less negative magnitudes, more
galaxies are included and the cumulative number density increases. The shape of
this curve shows where most of the abundance is coming from in magnitude space.

.. plot::
   :include-source: True
   :width: 520

   import numpy as np
   import matplotlib.pyplot as plt
   from lfkit.style import apply_style, get_colors

   from lfkit.models import schechter
   from lfkit.lf import cumulative_number_density


   lf_model = schechter
   lf_kwargs = {
       "phi_star": 1.0e-3,
       "m_star": -20.5,
       "alpha": -1.1,
   }

   magnitude_limits = np.linspace(-23.0, -15.0, 120)

   number_density = cumulative_number_density(
       0.0,
       lf_model,
       m_threshold=magnitude_limits,
       m_bright=-25.0,
       m_faint=-15.0,
       brighter_than=True,
       n_m=800,
       lf_kwargs=lf_kwargs,
   )

   apply_style()

   fig, ax = plt.subplots()
   ax.plot(
       magnitude_limits,
       number_density,
       color=get_colors(3)[1],)

   ax.set_yscale("log")
   ax.invert_xaxis()
   ax.set_xlabel(
       r"Faint absolute magnitude limit $M_{\rm faint}$",
   )
   ax.set_ylabel(
       r"$n(M < M_{\rm faint})$ [$\mathrm{Mpc}^{-3}$]",
   )
   ax.set_title("Cumulative LF number density")
   plt.tight_layout()


Luminosity density and mean luminosity
--------------------------------------

The same namespace can compute luminosity-weighted summaries such as luminosity
density and mean luminosity over a selected magnitude range. These quantities
weight the luminosity function by luminosity before integrating, so they are
more sensitive to the bright end than the number density alone.

The curves below are normalized by their first redshift value to emphasize the
relative redshift trend rather than the absolute normalization. This makes it
easier to compare how the luminosity density and mean luminosity evolve across
redshift for the same underlying luminosity function model.

.. plot::
   :include-source: True
   :width: 520

   import numpy as np
   import matplotlib.pyplot as plt
   from lfkit.style import apply_style, get_colors

   from lfkit.models import evolving_schechter
   from lfkit.lf import (
       integrated_luminosity_density,
       mean_luminosity,
   )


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

   luminosity_density = integrated_luminosity_density(
       redshift,
       lf_model,
       m_bright=-24.0,
       m_faint=-16.0,
       n_m=800,
       lf_kwargs=lf_kwargs,
   )

   mean_luminosity_arr = mean_luminosity(
       redshift,
       lf_model,
       m_bright=-24.0,
       m_faint=-16.0,
       n_m=800,
       lf_kwargs=lf_kwargs,
   )

   red = get_colors(3)[1]
   blue = get_colors(3, scheme="blue")[1]

   apply_style()

   fig, ax = plt.subplots()
   ax.plot(
       redshift,
       luminosity_density / luminosity_density[0],
       color=red,
       label="Luminosity density",
   )
   ax.plot(
       redshift,
       mean_luminosity_arr / mean_luminosity_arr[0],
       color=blue,
       label="Mean luminosity",
   )

   ax.set_xlabel("Redshift $z$")
   ax.set_ylabel("Value relative to first redshift bin")
   ax.set_title("Luminosity-weighted LF summaries")
   ax.legend()
   plt.tight_layout()


Selection-weighted number density
---------------------------------

Selection probabilities can be applied directly through the integrals API.
This is useful when a sample is not selected by a hard magnitude cut alone,
but instead has a gradual completeness or targeting probability.

The selected number density is

.. math::

   n_{\rm sel}(z) =
   \int_{M_{\rm bright}}^{M_{\rm faint}}
   S(M,z)\,\phi(M,z)\,\mathrm{d}M,

where the selection probability satisfies

.. math::

   0 \leq S(M,z) \leq 1.

Consequently, the selected number density satisfies

.. math::

   0 \leq n_{\rm sel}(z) \leq n(z),

where :math:`n(z)` is the unweighted number density over the same magnitude
range.

Values outside the unit interval are rejected rather than clipped.

This example uses the built-in ``smooth_magnitude_selection`` function
with a redshift-dependent limiting magnitude and a fixed transition width.
The limiting magnitude is configured using a named parameter evolution model.
Custom selection callables are also supported.
The selected number density is lower than the total number density in this
example because the selection downweights part of the magnitude range
instead of retaining every galaxy equally.

.. plot::
   :include-source: True
   :width: 520

   import numpy as np
   import matplotlib.pyplot as plt
   from lfkit.style import apply_style, get_colors
   from matplotlib.ticker import LogLocator, LogFormatterMathtext

   from lfkit.models import evolving_schechter
   from lfkit.lf import (
       integrated_number_density,
       selection_weighted_number_density,
       smooth_magnitude_selection,
   )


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

   n_total = integrated_number_density(
       redshift,
       lf_model,
       m_bright=-24.0,
       m_faint=-14.0,
       n_m=800,
       lf_kwargs=lf_kwargs,
   )

   n_selected = selection_weighted_number_density(
       redshift,
       lf_model,
       selection=smooth_magnitude_selection,
       selection_kwargs={
           "m_limit": {
               "model": "linear",
               "intercept": -18.5,
               "slope": -1.2,
           },
           "width": 0.35,
       },
       m_bright=-24.0,
       m_faint=-14.0,
       n_m=800,
       lf_kwargs=lf_kwargs,
   )

   red = get_colors(3)[1]
   blue = get_colors(3, scheme="blue")[1]

   apply_style()

   fig, ax = plt.subplots()
   ax.plot(redshift, n_total, color=red, label="Total")
   ax.plot(
       redshift,
       n_selected,
       color=blue,
       label="Selection weighted",
   )

   ax.set_yscale("log")
   ax.yaxis.set_major_locator(LogLocator(base=10.0, numticks=5))
   ax.yaxis.set_major_formatter(LogFormatterMathtext(base=10.0))
   ax.yaxis.set_minor_locator(
       LogLocator(base=10.0, subs=np.arange(2, 10) * 0.1, numticks=12)
   )

   ax.set_xlabel("Redshift $z$")
   ax.set_ylabel(r"Number density [$\mathrm{Mpc}^{-3}$]")
   ax.set_title("Selection-weighted LF number density")
   ax.legend()
   plt.tight_layout()


Fraction retained by a soft selection
-------------------------------------

The selected fraction is the ratio between the selection-weighted number density
and the total number density over the same reference magnitude range. It is a
dimensionless diagnostic of how much of the available luminosity function remains
after applying a selection function.

This diagnostic is useful for checking how strongly a soft selection changes the
effective sample abundance as a function of redshift. A value close to one means
that most of the luminosity function within the reference magnitude range is
retained, while a value close to zero means that the selection removes most of
the available population.

The surface below repeats the calculation for several values of the selection
threshold. For each threshold, the parameters of the built-in smooth selection
function are updated and the retained fraction is computed relative to the same
total number density. Brighter thresholds retain a smaller fraction of the luminosity
function, while fainter thresholds retain more of the reference magnitude range.
The contours mark constant retained fractions.

In this example the effective limiting magnitude becomes brighter with
redshift, so the retained fraction generally decreases toward larger redshift at
fixed threshold. Moving to fainter threshold values increases the retained
fraction because more of the faint end of the luminosity function passes the
selection. Users can replace the threshold model, redshift dependence, or width
of the soft transition to represent a different survey selection.

.. plot::
   :include-source: True
   :width: 560

   import numpy as np
   import matplotlib.pyplot as plt
   from lfkit.style import apply_style, cmap

   from lfkit.models import evolving_schechter
   from lfkit.lf import (
       integrated_number_density,
       selection_weighted_number_density,
       smooth_magnitude_selection,
   )

   TICK_SIZE = 13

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
   selection_thresholds = np.linspace(-22.0, -15.5, 160)

   n_total = integrated_number_density(
       redshift,
       lf_model,
       m_bright=-24.0,
       m_faint=-14.0,
       n_m=800,
       lf_kwargs=lf_kwargs,
   )

   selected_fraction = []

   for threshold in selection_thresholds:
       n_selected = selection_weighted_number_density(
           redshift,
           lf_model,
           selection=smooth_magnitude_selection,
           selection_kwargs={
               "m_limit": {
                   "model": "linear",
                   "intercept": threshold,
                   "slope": -1.2,
               },
               "width": 0.35,
           },
           m_bright=-24.0,
           m_faint=-14.0,
           n_m=800,
           lf_kwargs=lf_kwargs,
       )

       selected_fraction.append(n_selected / n_total)

   selected_fraction = np.asarray(selected_fraction)

   apply_style()

   fig, ax = plt.subplots(figsize=(7.2, 5.0))

   mesh = ax.pcolormesh(
       redshift,
       selection_thresholds,
       selected_fraction,
       shading="auto",
       cmap=cmap.reversed(),
       vmin=0.0,
       vmax=1.0,
   )

   contour_levels = [0.1, 0.25, 0.5, 0.75, 0.9]

   contours = ax.contour(
       redshift,
       selection_thresholds,
       selected_fraction,
       levels=contour_levels,
       colors="white",
       linewidths=1.1,
       alpha=0.95,
   )

   ax.clabel(
       contours,
       inline=True,
       fontsize=TICK_SIZE - 1,
       fmt="%.2f",
   )

   ax.invert_yaxis()
   ax.set_xlabel("Redshift $z$")
   ax.set_ylabel(r"Selection threshold $M_0$")
   ax.set_title(
       "Fraction retained by the soft selection",
       pad=0.5,
   )

   cbar = fig.colorbar(mesh, ax=ax)
   cbar.set_label("Selected fraction")

   plt.tight_layout()


Luminosity weights, integrals and averages
------------------------------------------

The luminosity weight associated with an absolute magnitude is

.. math::

   w_L(M;\beta) =
   \left(\frac{L(M)}{L_{\rm ref}}\right)^\beta
   = 10^{-0.4\beta(M-M_{\rm ref})}.

The exponent ``beta`` defaults to unity. Positive exponents give
larger weights to brighter galaxies, negative exponents give larger
weights to fainter galaxies, and zero gives uniform weights.

The general ``lf_weighted_integral`` function can be combined with
``luminosity_weight`` to calculate luminosity density directly.
For ``beta=1``, this is equivalent to using
``integrated_luminosity_density`` with the same reference magnitude
and integration bounds.

The normalized ``lf_weighted_average`` gives the mean weight
per galaxy. For ``beta=1``, this is equivalent to
``mean_luminosity``.

For arbitrary exponents, the weighted average gives the normalized
luminosity moment

.. math::

   \left\langle
   \left(\frac{L}{L_{\rm ref}}\right)^\beta
   \right\rangle(z)
   =
   \frac{
       \int_{M_{\rm bright}}^{M_{\rm faint}}
       w_L(M;\beta)\,\phi(M,z)\,\mathrm{d}M
   }{
       \int_{M_{\rm bright}}^{M_{\rm faint}}
       \phi(M,z)\,\mathrm{d}M
   }.

The exponent can be supplied directly through
``weight_kwargs={"m_reference": -22.0, "beta": 1.1}``.
This is useful, for example, when averaging luminosity-dependent
intrinsic alignment amplitudes over a galaxy population.

.. plot::
   :include-source: True
   :width: 760

   import numpy as np
   import matplotlib.pyplot as plt
   from lfkit.style import apply_style, get_colors

   from lfkit.models import evolving_schechter
   from lfkit.lf import (
       luminosity_weight,
       lf_weighted_integral,
       lf_weighted_average,
       mean_luminosity,
       integrated_luminosity_density,
   )

   lf_kwargs = {
       "phi_model": "linear_p",
       "phi_kwargs": {"phi_0_star": 1.0e-3, "p": 0.7},
       "m_star_model": "linear_q",
       "m_star_kwargs": {"m_0_star": -20.5, "q": 0.8, "z_ref": 0.1},
       "alpha_model": "constant",
       "alpha_kwargs": {"alpha": -1.1},
   }

   magnitude = np.linspace(-24.0, -16.0, 300)
   redshift = np.linspace(0.05, 1.5, 180)
   m_reference = -20.5

   weights = luminosity_weight(
       magnitude,
       m_reference=m_reference,
   )

   weighted_density = lf_weighted_integral(
       redshift,
       evolving_schechter,
       m_bright=-24.0,
       m_faint=-16.0,
       weight=luminosity_weight,
       weight_kwargs={"m_reference": m_reference},
       n_m=800,
       lf_kwargs=lf_kwargs,
   )

   luminosity_density = integrated_luminosity_density(
       redshift,
       evolving_schechter,
       m_bright=-24.0,
       m_faint=-16.0,
       m_reference=m_reference,
       n_m=800,
       lf_kwargs=lf_kwargs,
   )

   weighted_average = lf_weighted_average(
       redshift,
       evolving_schechter,
       m_bright=-24.0,
       m_faint=-16.0,
       weight=luminosity_weight,
       weight_kwargs={"m_reference": m_reference},
       n_m=800,
       lf_kwargs=lf_kwargs,
   )

   mean_luminosity_arr = mean_luminosity(
       redshift,
       evolving_schechter,
       m_bright=-24.0,
       m_faint=-16.0,
       m_reference=m_reference,
       n_m=800,
       lf_kwargs=lf_kwargs,
   )

   colors = get_colors(3)

   apply_style()

   fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.8))

   axes[0].plot(magnitude, weights, color=colors[0])
   axes[0].axvline(m_reference, color="gray", ls="--")
   axes[0].set_yscale("log")
   axes[0].set_xlabel("Absolute magnitude $M$")
   axes[0].set_ylabel(r"$L/L_{\rm ref}$")
   axes[0].set_title("Luminosity weights")

   axes[1].plot(
       redshift,
       weighted_density,
       color=colors[0],
       label="General weighted integral",
   )
   axes[1].plot(
       redshift,
       luminosity_density,
       color=colors[2],
       lw=2,
       ls="--",
       label="Luminosity density",
   )
   axes[1].set_xlabel("Redshift $z$")
   axes[1].set_ylabel(
       r"Luminosity density [$L_{\rm ref}\,\mathrm{Mpc}^{-3}$]",
   )
   axes[1].set_title("Equivalent weighted integrals")
   axes[1].legend()


   axes[2].plot(
       redshift,
       weighted_average,
       color=colors[0],
       label="Weighted average",
   )
   axes[2].plot(
       redshift,
       mean_luminosity_arr,
       color=colors[2],
       lw=2,
       ls="--",
       label="Mean luminosity",
   )
   axes[2].set_xlabel("Redshift $z$")
   axes[2].set_ylabel(r"$\langle L/L_{\rm ref}\rangle$")
   axes[2].set_title("Equivalent weighted averages")
   axes[2].legend()

   plt.tight_layout()


Hard magnitude selection fractions
----------------------------------

A hard magnitude selection retains all galaxies within a specified
magnitude window.

The fraction of galaxies retained relative to a reference magnitude
range is

.. math::

   f_{\rm sel}(z) =
   \frac{
       \int_{M_{\rm sel,bright}}^{M_{\rm sel,faint}}
       \phi(M,z)\,\mathrm{d}M
   }{
       \int_{M_{\rm tot,bright}}^{M_{\rm tot,faint}}
       \phi(M,z)\,\mathrm{d}M
   }.

The selected window must lie within the reference window whenever
the selected window is nonempty.

The ``selection_fraction`` function evaluates a finite magnitude
window, while ``cumulative_selection_function`` evaluates the
fraction brighter or fainter than a magnitude threshold.

The brighter and fainter cumulative fractions sum to one, up to
numerical integration accuracy, when the reference number density
is positive.

.. plot::
   :include-source: True
   :width: 760

   import numpy as np
   import matplotlib.pyplot as plt
   from lfkit.style import apply_style, get_colors

   from lfkit.models import evolving_schechter
   from lfkit.lf import (
       selection_fraction,
       cumulative_selection_function,
   )

   lf_kwargs = {
       "phi_model": "linear_p",
       "phi_kwargs": {"phi_0_star": 1.0e-3, "p": 0.7},
       "m_star_model": "linear_q",
       "m_star_kwargs": {"m_0_star": -20.5, "q": 0.8, "z_ref": 0.1},
       "alpha_model": "constant",
       "alpha_kwargs": {"alpha": -1.1},
   }

   redshift = np.linspace(0.05, 1.5, 180)
   thresholds = np.linspace(-24.0, -16.0, 250)
   colors = get_colors(3)

   apply_style()

   fig, axes = plt.subplots(1, 2, figsize=(12.0, 4.8))

   for faint_limit, color in zip(
       [-21.0, -19.0, -17.0],
       colors,
   ):
       selected = selection_fraction(
           redshift,
           evolving_schechter,
           m_selected_bright=-24.0,
           m_selected_faint=faint_limit,
           m_total_bright=-24.0,
           m_total_faint=-16.0,
           n_m=800,
           lf_kwargs=lf_kwargs,
       )

       axes[0].plot(
           redshift,
           selected,
           color=color,
           label=fr"$M_{{\rm faint}}={faint_limit:.0f}$",
       )

   for brighter_than, color, label in zip(
       [True, False],
       [colors[0], colors[2]],
       ["Brighter", "Fainter"],
   ):
       cumulative = cumulative_selection_function(
           0.5,
           evolving_schechter,
           m_threshold=thresholds,
           m_bright=-24.0,
           m_faint=-16.0,
           brighter_than=brighter_than,
           n_m=800,
           lf_kwargs=lf_kwargs,
       )

       axes[1].plot(
           thresholds,
           cumulative,
           color=color,
           label=label,
       )

   axes[0].set_xlabel("Redshift $z$")
   axes[0].set_title("Finite-window fractions")

   axes[1].set_xlabel("Magnitude threshold")
   axes[1].set_title("Cumulative fractions at $z=0.5$")

   for ax in axes:
       ax.set_ylabel("Selected fraction")
       ax.set_ylim(-0.02, 1.02)
       ax.legend()

   plt.tight_layout()


Smooth magnitude selection probabilities
----------------------------------------

A smooth selection replaces a sharp magnitude threshold with a
continuous probability of retaining a galaxy.

LFKit provides a logistic selection function,

.. math::

   S(M,z) =
   \frac{1}{
       1+\exp[(M-M_{\rm lim}(z))/w]
   },

where :math:`M_{\rm lim}(z)` is the magnitude at which the
selection probability equals one half and :math:`w` controls
the transition width.

Smaller widths produce sharper transitions.
Both the limiting magnitude and the transition width may be supplied
as numerical values, arrays, callables, or named parameter evolution
models.

For example, both parameters can evolve with redshift:

.. code-block:: python

   selection = smooth_magnitude_selection(
       magnitude,
       redshift,
       m_limit={
           "model": "linear",
           "intercept": -18.5,
           "slope": -1.2,
       },
       width={
           "model": "linear",
           "intercept": 0.3,
           "slope": 0.1,
       },
   )

Alternatively, parameter evolution functions can be passed directly
with their keyword arguments:

.. code-block:: python

   from lfkit.parameters import linear

   selection = smooth_magnitude_selection(
       magnitude,
       redshift,
       m_limit=linear,
       m_limit_kwargs={"intercept": -18.5, "slope": -1.2},
       width=linear,
       width_kwargs={"intercept": 0.3, "slope": 0.1},
   )

The two configurations are equivalent. The evaluated transition width
must remain strictly positive.

.. plot::
   :include-source: True
   :width: 760

   import numpy as np
   import matplotlib.pyplot as plt
   from lfkit.style import apply_style, get_colors

   from lfkit.lf import smooth_magnitude_selection

   magnitude = np.linspace(-24.0, -14.0, 400)
   colors = get_colors(3)

   apply_style()

   fig, axes = plt.subplots(1, 2, figsize=(12.0, 4.8))

   for width, color in zip([0.1, 0.35, 0.8], colors):
       selection = smooth_magnitude_selection(
           magnitude,
           m_limit=-19.0,
           width=width,
       )

       axes[0].plot(
           magnitude,
           selection,
           color=color,
           label=f"Width = {width}",
       )

   for redshift, color in zip([0.1, 0.7, 1.5], colors):
       selection = smooth_magnitude_selection(
           magnitude,
           redshift,
           m_limit={
               "model": "linear",
               "intercept": -18.5,
               "slope": -1.2,
           },
           width=0.35,
       )

       axes[1].plot(
           magnitude,
           selection,
           color=color,
           label=fr"$z={redshift}$",
       )

   axes[0].set_title("Transition width")
   axes[1].set_title("Redshift-dependent selection")

   for ax in axes:
       ax.axhline(0.5, color="gray", ls="--", alpha=0.5)
       ax.set_xlabel("Absolute magnitude $M$")
       ax.set_ylabel("Selection probability")
       ax.set_ylim(-0.02, 1.02)
       ax.legend()

   plt.tight_layout()


Apparent and absolute magnitude windows
---------------------------------------

Galaxy samples can be defined using absolute magnitude bounds,
apparent magnitude bounds, or a combination of both.

An apparent magnitude bound is converted to absolute magnitude
according to

.. math::

   M(z) = m-\mu(z)-k(z)-e(z),

where

.. math::

   \mu(z) =
   5\log_{10}\left(\frac{D_L(z)}{\mathrm{Mpc}}\right)+25.

The ``integrated_number_density`` function performs this
conversion and integrates the luminosity function over the
resulting absolute magnitude interval.

Each bound must be supplied either as an absolute magnitude or
as an apparent magnitude, but not both.
Empty magnitude windows return zero.

The following example uses the Planck18 cosmology and neglects
k-corrections and evolution corrections to isolate the effect
of the magnitude selection.

.. plot::
   :include-source: True
   :width: 520

   import numpy as np
   import matplotlib.pyplot as plt
   from lfkit.style import apply_style, get_colors

   from astropy.cosmology import Planck18

   from lfkit.cosmology import luminosity_distance_mpc
   from lfkit.models import evolving_schechter
   from lfkit.lf import integrated_number_density

   lf_kwargs = {
       "phi_model": "linear_p",
       "phi_kwargs": {"phi_0_star": 1.0e-3, "p": 0.7},
       "m_star_model": "linear_q",
       "m_star_kwargs": {"m_0_star": -20.5, "q": 0.8, "z_ref": 0.1},
       "alpha_model": "constant",
       "alpha_kwargs": {"alpha": -1.1},
   }

   redshift = np.linspace(0.05, 1.5, 180)
   distance = luminosity_distance_mpc(Planck18, redshift)

   n_absolute = integrated_number_density(
       redshift,
       evolving_schechter,
       m_bright=-24.0,
       m_faint=-18.0,
       n_m=800,
       lf_kwargs=lf_kwargs,
   )

   n_apparent = integrated_number_density(
       redshift,
       evolving_schechter,
       apparent_m_bright=18.0,
       apparent_m_faint=24.0,
       luminosity_distance_mpc=distance,
       n_m=800,
       lf_kwargs=lf_kwargs,
   )

   n_mixed = integrated_number_density(
       redshift,
       evolving_schechter,
       m_bright=-24.0,
       apparent_m_faint=24.0,
       luminosity_distance_mpc=distance,
       n_m=800,
       lf_kwargs=lf_kwargs,
   )

   colors = get_colors(3)

   apply_style()

   fig, ax = plt.subplots()

   ax.plot(
       redshift,
       n_absolute,
       color=colors[0],
       label="Absolute magnitude window",
   )
   ax.plot(
       redshift,
       n_apparent,
       color=colors[1],
       label="Apparent magnitude window",
   )
   ax.plot(
       redshift,
       n_mixed,
       color=colors[2],
       label="Mixed magnitude window",
   )

   ax.set_yscale("log")
   ax.set_xlabel("Redshift $z$")
   ax.set_ylabel(
       r"Number density [$\mathrm{Mpc}^{-3}$]",
   )
   ax.set_title("Magnitude-selected galaxy populations")
   ax.legend()

   plt.tight_layout()
