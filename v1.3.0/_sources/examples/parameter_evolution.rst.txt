.. |lfkitlogo| image:: /_static/logos/lfkit_logo-icon.png
   :alt: LFKit logo
   :width: 50px

|lfkitlogo| Parameter evolution
===============================

Parameter evolution models describe how physical quantities depend on
redshift, halo mass, stellar mass, or another independent variable.

These models can be evaluated independently of luminosity functions
or used to construct evolving and conditional galaxy populations.

See :doc:`../about/parameters_overview` for mathematical definitions,
reference conventions, and parameter domains.


Linear, quadratic, and logarithmic evolution
--------------------------------------------

Linear and quadratic models describe parameter evolution relative to
a reference coordinate.

Log-linear models describe evolution with the logarithm of a positive
physical quantity, such as halo mass.

.. plot::
   :include-source: True

   import numpy as np
   import matplotlib.pyplot as plt
   from lfkit.style import apply_style, get_colors

   from lfkit.parameters import linear, quadratic, log_linear

   x = np.linspace(0.1, 3.0, 300)
   colors = get_colors(3)

   apply_style()

   fig, ax = plt.subplots(figsize=(7, 4.5))

   ax.plot(
       x,
       linear(x, intercept=1.0, slope=0.6, x_ref=1.0),
       color=colors[0],
       label="Linear",
   )

   ax.plot(
       x,
       quadratic(
           x,
           intercept=1.0,
           slope=0.6,
           curvature=0.4,
           x_ref=1.0,
       ),
       color=colors[1],
       label="Quadratic",
   )

   ax.plot(
       x,
       log_linear(x, intercept=1.0, slope=0.6, x_ref=1.0),
       color=colors[2],
       label="Log-linear",
   )

   ax.axvline(1.0, color="gray", linestyle="--", alpha=0.6)
   ax.set_xlabel("Independent variable")
   ax.set_ylabel("Parameter value")
   ax.legend()
   fig.tight_layout()
   plt.show()

All three models recover their specified intercept at the reference
coordinate.


Power-law and exponential evolution
-----------------------------------

Power-law and exponential models are useful for describing
multiplicative changes in physical parameters.

The double power law provides a continuous transition between
different asymptotic slopes.

.. plot::
   :include-source: True

   import numpy as np
   import matplotlib.pyplot as plt
   from lfkit.style import apply_style, get_colors

   from lfkit.parameters import (
       power_law,
       exponential10,
       exponential10_quadratic,
       double_power_law,
   )

   x = np.linspace(0.0, 3.0, 300)
   halo_mass = np.geomspace(1e10, 1e15, 300)

   colors = get_colors(3)

   apply_style()

   fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))

   axes[0].plot(
       x,
       power_law(x, amplitude=1.0, exponent=0.8, offset=1.0),
       color=colors[0],
       label="Power law",
   )

   axes[0].plot(
       x,
       exponential10(x, amplitude=1.0, exponent=0.2),
       color=colors[1],
       label="Exponential",
   )

   axes[0].plot(
       x,
       exponential10_quadratic(
           x,
           amplitude=1.0,
           exponent=0.2,
           curvature=-0.12,
       ),
       color=colors[2],
       label="Exponential quadratic",
   )

   axes[0].set_xlabel("Redshift")
   axes[0].set_ylabel("Relative parameter amplitude")
   axes[0].legend()

   luminosity = double_power_law(
       halo_mass,
       amplitude=1e10,
       low_slope=3.18,
       high_slope=0.245,
       x_ref=1e12,
   )

   axes[1].loglog(halo_mass, luminosity, color=colors[0])
   axes[1].axvline(1e12, color="gray", linestyle="--", alpha=0.6)
   axes[1].set_xlabel(r"Halo mass [$M_\odot$]")
   axes[1].set_ylabel(r"Luminosity [$L_\odot$]")

   fig.tight_layout()
   plt.show()

The mass-luminosity relation illustrates a double power law with
different low-mass and high-mass slopes.

Its amplitude is an overall normalization, not the luminosity
at the transition mass.

The parameters are illustrative and do not represent a calibrated
galaxy population model.


Specialized luminosity function parameters
------------------------------------------

The normalization, characteristic magnitude, and faint-end slope
of a Schechter luminosity function can remain constant or evolve
with redshift.

.. plot::
   :include-source: True

   import numpy as np
   import matplotlib.pyplot as plt
   from lfkit.style import apply_style, get_colors

   from lfkit.parameters import (
       phi_star_constant,
       phi_star_linear_p,
       m_star_constant,
       m_star_linear_q,
       alpha_constant,
       alpha_linear,
   )

   redshift = np.linspace(0.0, 2.0, 300)
   colors = get_colors(3)

   apply_style()

   fig, axes = plt.subplots(1, 3, figsize=(13, 4))

   axes[0].plot(
       redshift,
       phi_star_constant(redshift, phi_star=1e-3),
       color="gray",
       linestyle="--",
       label="Constant",
   )

   axes[1].plot(
       redshift,
       m_star_constant(redshift, m_star=-20.5),
       color="gray",
       linestyle="--",
   )

   axes[2].plot(
       redshift,
       alpha_constant(redshift, alpha=-1.1),
       color="gray",
       linestyle="--",
   )

   for color, p, q, alpha_1 in zip(
       colors,
       [-0.8, 0.4, 0.8],
       [-0.8, 0.4, 0.8],
       [-0.2, 0.1, 0.2],
   ):
       axes[0].plot(
           redshift,
           phi_star_linear_p(redshift, phi_0_star=1e-3, p=p),
           color=color,
           label=rf"$P={p}$",
       )

       axes[1].plot(
           redshift,
           m_star_linear_q(redshift, m_0_star=-20.5, q=q),
           color=color,
           label=rf"$Q={q}$",
       )

       axes[2].plot(
           redshift,
           alpha_linear(redshift, alpha_0=-1.1, alpha_1=alpha_1),
           color=color,
           label=rf"$\alpha_1={alpha_1}$",
       )

   axes[0].set_ylabel(r"$\phi_\star$ [$\mathrm{Mpc}^{-3}$]")
   axes[0].set_yscale("log")

   axes[1].set_ylabel(r"$M_\star$")
   axes[1].invert_yaxis()

   axes[2].set_ylabel(r"$\alpha$")

   for ax in axes:
       ax.set_xlabel("Redshift")
       ax.legend()

   fig.tight_layout()
   plt.show()

Positive density evolution increases the normalization.

Positive luminosity evolution makes the characteristic magnitude
brighter, corresponding to a smaller absolute magnitude.


Combined parameter evolution
----------------------------

The three Schechter parameters can be evaluated simultaneously
using named evolution models.

Their evaluated values can then be supplied directly to a
luminosity function model.

.. plot::
   :include-source: True

   import numpy as np
   import matplotlib.pyplot as plt
   from lfkit.style import apply_style, get_colors

   from lfkit.parameters import evaluate_lf_parameters
   from lfkit.models import schechter

   magnitude = np.linspace(-24.0, -16.0, 400)
   redshift = np.array([0.1, 0.5, 1.0, 1.5, 2.0])

   phi_star, m_star, alpha = evaluate_lf_parameters(
       redshift,
       phi_model="linear_p",
       phi_kwargs={"phi_0_star": 1e-3, "p": 0.8},
       m_star_model="linear_q",
       m_star_kwargs={"m_0_star": -20.5, "q": 0.8},
       alpha_model="linear",
       alpha_kwargs={"alpha_0": -1.1, "alpha_1": -0.15},
   )

   phi = schechter(
       magnitude[None, :],
       phi_star=phi_star[:, None],
       m_star=m_star[:, None],
       alpha=alpha[:, None],
   )

   colors = get_colors(len(redshift), scheme="both")

   apply_style()

   fig, ax = plt.subplots(figsize=(7, 4.5))

   for z, values, color in zip(redshift, phi, colors):
       ax.semilogy(magnitude, values, color=color, label=f"z = {z}")

   ax.set_xlabel("Absolute magnitude")
   ax.set_ylabel(r"$\phi(M)$ [$\mathrm{Mpc}^{-3}\,\mathrm{mag}^{-1}$]")
   ax.set_ylim(1e-8, 1e-1)
   ax.legend()
   fig.tight_layout()
   plt.show()

Alternatively, ``evolving_schechter`` evaluates the parameter models
and the luminosity function in a single call.

Generic evolution models can also be supplied through declarative
parameter dictionaries when constructing conditional luminosity functions.

See :doc:`conditional_luminosity_function` for examples.


Named parameter models
----------------------

Generic parameter models can be selected by name without constructing
a custom callable.

.. testcode::

   import numpy as np

   from lfkit.parameters import evaluate_parameter_model

   redshift = np.linspace(0.0, 2.0, 100)

   values = evaluate_parameter_model(
       redshift,
       model="exponential10",
       amplitude=1e-3,
       exponent=0.4,
   )

   assert values.shape == redshift.shape
   assert np.all(values > 0.0)


Discovering specialized models
------------------------------

The available specialized luminosity function parameter models can
be inspected through the public discovery function.

.. testcode::

   from lfkit.parameters import available_lf_parameter_models

   models = available_lf_parameter_models()

   assert "linear_p" in models["phi_star"]
   assert "linear_q" in models["m_star"]
   assert "linear" in models["alpha"]


Custom model registration
-------------------------

Advanced applications can register additional specialized models
using ``register_phi_star_model``, ``register_m_star_model``, and
``register_alpha_model``.

Registration is optional for ordinary luminosity function calculations.
The built-in models and declarative parameter configurations cover
the standard workflows without requiring user-defined functions.

Custom registered models must accept redshift as their first argument
and return values broadcastable to the redshift input.
