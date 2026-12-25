.. |lfkitlogo| image:: /_static/logos/lfkit_logo.png
   :alt: LFKit logo
   :width: 50px

|lfkitlogo| Parameter evolution
===============================

Luminosity function parameters can depend on redshift and other physical
quantities. LFKit separates parameter evolution from luminosity function
evaluation so that these components can be developed and used independently.

The public :mod:`lfkit.parameters` namespace provides generic parameter
evolution models and specialized redshift evolution models for Schechter
luminosity function parameters.

Generic models can describe dependencies on redshift, halo mass,
stellar mass, environment, or other physical quantities without
assuming a particular luminosity function model.

See :doc:`../examples/parameter_evolution` for executable examples
and visual comparisons of the available models.


Generic parameter evolution
---------------------------

Let :math:`x` denote an independent variable and :math:`x_0` a
reference coordinate or scale.

The generic parameter evolution models are summarized below.

.. list-table::
   :header-rows: 1
   :widths: 35 45 20

   * - Model
     - Functional form
     - Default reference
   * - ``linear``
     - :math:`a+b(x-x_0)`
     - :math:`x_0=0`
   * - ``quadratic``
     - :math:`a+b(x-x_0)+c(x-x_0)^2`
     - :math:`x_0=0`
   * - ``power_law``
     - :math:`A[(x+c)/x_0]^p`
     - :math:`x_0=1`
   * - ``log_linear``
     - :math:`a+b\log_{10}(x/x_0)`
     - :math:`x_0=1`
   * - ``exponential10``
     - :math:`A10^{b(x-x_0)}`
     - :math:`x_0=0`
   * - ``exponential10_quadratic``
     - :math:`A10^{b(x-x_0)+c(x-x_0)^2}`
     - :math:`x_0=0`
   * - ``double_power_law``
     - :math:`A(x/x_0)^p(1+x/x_0)^{q-p}`
     - :math:`x_0=1`

For the linear, quadratic, and log-linear models, the intercept
:math:`a` is the parameter value at the reference coordinate.

For the exponential models, the amplitude :math:`A` is the parameter
value at the reference coordinate.

For the power-law model, the amplitude is the parameter value where
:math:`x+c=x_0`. The offset :math:`c` defaults to zero.

The double power-law model approaches slopes :math:`p` and :math:`q`
below and above the reference scale, respectively. Its amplitude
is an overall normalization rather than the value at the transition:

.. math::

   f(x_0) = A 2^{q-p}.

The reference scale must be positive for the power-law, log-linear,
and double power-law models.

The log-linear and double power-law models require positive
independent variables.

For the power-law model, the shifted coordinate :math:`x+c`
must be positive for arbitrary real exponents. A zero shifted
coordinate is mathematically admissible for positive exponents.

The independent variable, reference scale, and coordinate offset
must have consistent units. The arguments of logarithms and
exponentials must be dimensionless.


Direct evaluation
^^^^^^^^^^^^^^^^^

Generic models can be imported and evaluated directly.

.. testcode::

   import numpy as np

   from lfkit.parameters import linear, power_law

   z = np.linspace(0.0, 2.0, 100)

   phi_star = power_law(
       z,
       amplitude=1e-3,
       exponent=0.8,
       offset=1.0,
   )

   m_star = linear(
       z,
       intercept=-20.5,
       slope=-0.7,
       x_ref=0.1,
   )

   assert phi_star.shape == z.shape
   assert m_star.shape == z.shape


Named parameter models
^^^^^^^^^^^^^^^^^^^^^^

The same models can be evaluated by name using
``evaluate_parameter_model``.

.. testcode::

   import numpy as np

   from lfkit.parameters import evaluate_parameter_model

   halo_mass = np.geomspace(1e10, 1e15, 100)

   luminosity = evaluate_parameter_model(
       halo_mass,
       model="double_power_law",
       amplitude=1e10,
       low_slope=3.0,
       high_slope=0.3,
       x_ref=1e12,
   )

   assert luminosity.shape == halo_mass.shape
   assert np.all(luminosity > 0.0)


Declarative conditional models
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Parameter evolution models can be supplied directly to conditional
luminosity functions using dictionaries containing the model name
and its keyword arguments.

.. testcode::

   import numpy as np

   from lfkit.models import make_conditional_lf, schechter

   magnitude = np.linspace(-24.0, -16.0, 200)
   redshift = np.linspace(0.0, 2.0, 100)

   clf = make_conditional_lf(schechter)

   clf_kwargs = {
       "phi_star": {
           "model": "power_law",
           "amplitude": 1e-3,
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

   phi = clf(
       magnitude[None, :],
       redshift[:, None],
       **clf_kwargs,
   )

   assert phi.shape == (100, 200)
   assert np.all(phi >= 0.0)

Parameters that do not evolve can be supplied as numerical values.

Declarative parameter dictionaries require exactly one conditioning
variable. For multiple conditioning variables, parameters may be
supplied as broadcast-compatible numerical arrays or custom callables
accepting the supplied conditioning variables.

Composite luminosity functions can specify independent parameter
evolution models for each component.

See :doc:`../examples/conditional_luminosity_function` for conditional
models, population decomposition, and conditional integration.


Specialized redshift evolution
------------------------------

LFKit also provides specialized models for the normalization,
characteristic magnitude, and faint-end slope of Schechter
luminosity functions.

The density and luminosity evolution models follow the
:math:`P` and :math:`Q` parameterization used by
:cite:t:`lin1999`.

These models retain their own parameter conventions and registries.


Density evolution
^^^^^^^^^^^^^^^^^

The normalization of the luminosity function may remain constant,

.. math::

   \phi_\star(z) = \phi_\star,

or evolve according to

.. math::

   \phi_\star(z) = \phi_{0,\star} 10^{0.4 P z}.

The parameter :math:`\phi_{0,\star}` is the normalization
at redshift zero.

The parameter :math:`P` controls the evolution of the normalization.
Positive values increase the normalization with redshift, while negative
values decrease it.

The normalization evolves exponentially with redshift, while
its base-10 logarithm evolves linearly:

.. math::

   \log_{10}
   \left(\frac{\phi_\star(z)}{\phi_{0,\star}}\right)
   =
   0.4 P z,

provided :math:`\phi_{0,\star}>0`.

The available models are ``constant`` and ``linear_p``.


Luminosity evolution
^^^^^^^^^^^^^^^^^^^^

The characteristic absolute magnitude may remain constant,

.. math::

   M_\star(z) = M_\star,

or evolve linearly with redshift,

.. math::

   M_\star(z) = M_{0,\star} - Q(z-z_{\mathrm{ref}}).

The parameter :math:`M_{0,\star}` is the characteristic absolute
magnitude at the reference redshift :math:`z_{\mathrm{ref}}`.

Positive values of :math:`Q` correspond to a brighter characteristic
magnitude at higher redshift.

The default reference redshift is :math:`z_{\mathrm{ref}}=0.1`.

The available models are ``constant`` and ``linear_q``.


Faint-end slope evolution
^^^^^^^^^^^^^^^^^^^^^^^^^

The faint-end slope may remain constant,

.. math::

   \alpha(z) = \alpha,

or evolve linearly,

.. math::

   \alpha(z) = \alpha_0 + \alpha_1(z-z_{\mathrm{ref}}).

The parameter :math:`\alpha_0` is the faint-end slope at the
reference redshift, and :math:`\alpha_1` describes its rate
of change with redshift.

Positive values of :math:`\alpha_1` make the slope less negative
with increasing redshift when the slope is initially negative.

The default reference redshift is :math:`z_{\mathrm{ref}}=0.1`.

The available models are ``constant`` and ``linear``.


Parameter evaluation
^^^^^^^^^^^^^^^^^^^^

All three parameters can be evaluated together using
``evaluate_lf_parameters``.

.. testcode::

   import numpy as np

   from lfkit.parameters import evaluate_lf_parameters

   z = np.linspace(0.0, 2.0, 100)

   phi_star, m_star, alpha = evaluate_lf_parameters(
       z,
       phi_model="linear_p",
       phi_kwargs={"phi_0_star": 1e-3, "p": 0.7},
       m_star_model="linear_q",
       m_star_kwargs={"m_0_star": -20.5, "q": 0.8},
       alpha_model="constant",
       alpha_kwargs={"alpha": -1.2},
   )

   assert phi_star.shape == z.shape
   assert m_star.shape == z.shape
   assert alpha.shape == z.shape


Scalar and array-valued parameters
----------------------------------

Parameter evolution functions accept scalar and array-like inputs.
Numerical coefficients may also be arrays, provided they can be broadcast
to the shape of the independent variable.

All evaluated parameters are returned as float64 NumPy arrays.
Broadcast parameter arrays may be read-only.

.. testcode::

   import numpy as np

   from lfkit.parameters import phi_star_linear_p

   z = np.broadcast_to(
       np.linspace(0.0, 2.0, 100)[:, None],
       (100, 3),
   )

   phi_star = phi_star_linear_p(
       z,
       phi_0_star=1e-3,
       p=[-0.5, 0.0, 0.5],
   )

   assert phi_star.shape == (100, 3)


Validation
----------

Independent variables, numerical coefficients, and evaluated parameter
values must be finite.

Generic parameter models may return signed values. When used as
luminosity function parameters, the values must satisfy the physical
domain of the selected luminosity function model.

Luminosity function normalization must be non-negative.
Zero normalization is permitted.

Characteristic magnitudes, faint-end slopes, and evolution coefficients
may take negative values.

Numerical overflow producing non-finite parameter values raises an error.
Incompatible parameter shapes also raise an error.

These output validation and broadcasting requirements also apply to
custom models evaluated through ``evaluate_lf_parameters``.


Custom parameter models
-----------------------

Users can register their own specialized redshift evolution functions using
``register_phi_star_model``, ``register_m_star_model``, and
``register_alpha_model``.

A custom model accepts redshift as its first argument, followed by any
required model-specific keyword arguments.

Its output must be broadcastable to the shape of the redshift input.

The registered redshift evolution models can be inspected using
``available_lf_parameter_models``.

These registries are separate from the generic models supported by
``evaluate_parameter_model``.
