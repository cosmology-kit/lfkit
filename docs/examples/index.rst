.. |lfkitlogo| image:: /_static/logos/lfkit_logo-icon.png
   :alt: LFKit logo
   :width: 50px

|lfkitlogo| Examples
====================

This page gives a high-level overview of LFKit's functional API, how the
main example pages fit together, and which tools to use for different
scientific calculations.

LFKit is organized around independent, composable functions for luminosity
function modeling, integration, population fractions, completeness,
redshift-density calculations, photometric conversions, and corrections.

Models, model parameters, correction functions, and cosmological quantities
are supplied explicitly to the calculations that require them.

.. toctree::
   :maxdepth: 1
   :hidden:

   lf_models/index
   conditional_luminosity_function
   magnitude_integrals
   magnitudes_and_luminosities
   redshift_density
   fractions
   catalog_completeness
   kcorrect_examples
   poggianti_examples


Start here
----------

Luminosity function models are available as independent callables in
:mod:`lfkit.lf.models`.

For example, a Schechter model can be imported directly:

.. code-block:: python

   from lfkit.lf.models.schechter import schechter

   lf = schechter

   lf_kwargs = {
       "phi_star": 1.0e-3,
       "m_star": -20.5,
       "alpha": -1.1,
   }

Alternatively, the same model can be retrieved from the model registry:

.. testcode::

   from lfkit.lf.registry import get_lf_model
   from lfkit.lf.models.schechter import schechter

   lf = get_lf_model("schechter")

   assert lf is schechter

The model callable and its parameters can then be reused across different
calculations without constructing a luminosity function object.


Basic workflow
--------------

A typical LFKit workflow consists of four steps:

1. Select a luminosity function model.
2. Specify the model parameters.
3. Evaluate the model or pass it to a calculation function.
4. Supply survey limits, correction functions, or cosmological quantities
   when required.

For example, luminosity function integration is performed using functions
from :mod:`lfkit.lf.integrals`.

The same model callable and parameter dictionary can be reused for
population fractions, completeness calculations, and redshift-density
predictions.

This separation makes it possible to change the luminosity function,
photometric corrections, cosmology, or selection model independently.


Main API areas
--------------

.. list-table::
   :header-rows: 1
   :widths: 35 65

   * - Module
     - Purpose
   * - :mod:`lfkit.lf.models`
     - Ordinary luminosity function models.
   * - :mod:`lfkit.lf.registry`
     - Model discovery and callable retrieval.
   * - :mod:`lfkit.lf.conditional`
     - Conditional luminosity function models.
   * - :mod:`lfkit.lf.conditional_integrals`
     - Integrals of conditional luminosity functions.
   * - :mod:`lfkit.lf.integrals`
     - Number densities, luminosity densities, and weighted integrals.
   * - :mod:`lfkit.lf.fractions`
     - Population fractions and ratios between luminosity functions.
   * - :mod:`lfkit.lf.completeness`
     - Magnitude-limited catalog completeness.
   * - :mod:`lfkit.lf.redshift_density`
     - Luminosity-function-weighted redshift distributions.
   * - :mod:`lfkit.photometry.magnitudes`
     - Apparent and absolute magnitude conversions.
   * - :mod:`lfkit.photometry.luminosities`
     - Luminosity conversions and ratios.
   * - :mod:`lfkit.corrections.evaluators`
     - Construction and evaluation of photometric corrections.
   * - :mod:`lfkit.parameters.evolution`
     - Redshift-dependent luminosity function parameters.


Which tool do I need?
---------------------

.. list-table::
   :header-rows: 1
   :widths: 35 35 30

   * - Task
     - Use
     - Example page
   * - Evaluate or compare luminosity function models
     - ``lfkit.lf.models``
     - :doc:`lf_models/index`
   * - Integrate a luminosity function over absolute magnitude
     - ``lfkit.lf.integrals``
     - :doc:`magnitude_integrals`
   * - Compute population fractions and luminosity function ratios
     - ``lfkit.lf.fractions``
     - :doc:`fractions`
   * - Convert between apparent and absolute magnitudes
     - ``lfkit.photometry.magnitudes``
     - :doc:`magnitudes_and_luminosities`
   * - Compute luminosity ratios
     - ``lfkit.photometry.luminosities``
     - :doc:`magnitudes_and_luminosities`
   * - Estimate observed and missing galaxy fractions
     - ``lfkit.lf.completeness``
     - :doc:`catalog_completeness`
   * - Build magnitude-limited or volume-weighted redshift trends
     - ``lfkit.lf.redshift_density``
     - :doc:`redshift_density`
   * - Model conditional galaxy populations
     - ``lfkit.lf.conditional``
     - :doc:`conditional_luminosity_function`
   * - Integrate conditional luminosity functions
     - ``lfkit.lf.conditional_integrals``
     - :doc:`conditional_luminosity_function`
   * - Construct kcorrect-based corrections
     - ``make_kcorrect_correction``
     - :doc:`kcorrect_examples`
   * - Construct Poggianti corrections
     - ``make_poggianti_corrections``
     - :doc:`poggianti_examples`
   * - Discover available model names
     - ``lfkit.lf.registry``
     - :doc:`lf_models/model_registry`


Example pages
-------------

The examples are split by topic so that each page stays focused.

.. grid:: 2
   :gutter: 2

   .. grid-item-card::
      :link: lf_models/index
      :link-type: doc
      :shadow: md

      .. card-header::

         **Luminosity function models**

      Evaluate and compare ordinary luminosity function models,
      including evolving models and model surfaces.

      .. card-footer::

         *API:* ``lfkit.lf.models``

   .. grid-item-card::
      :link: magnitude_integrals
      :link-type: doc
      :shadow: md

      .. card-header::

         **Magnitude integrals**

      Compute number density, luminosity density, mean luminosity,
      and selection-weighted integrals over absolute magnitude.

      .. card-footer::

         *API:* ``lfkit.lf.integrals``

   .. grid-item-card::
      :link: fractions
      :link-type: doc
      :shadow: md

      .. card-header::

         **Population fractions**

      Compute red and blue galaxy fractions, population ratios,
      and fractions derived from multiple luminosity functions.

      .. card-footer::

         *API:* ``lfkit.lf.fractions``

   .. grid-item-card::
      :link: magnitudes_and_luminosities
      :link-type: doc
      :shadow: md

      .. card-header::

         **Magnitudes and luminosities**

      Convert between apparent magnitude, absolute magnitude,
      luminosity distance, luminosity ratios, and Schechter variables.

      .. card-footer::

         *API:* ``lfkit.photometry``

   .. grid-item-card::
      :link: redshift_density
      :link-type: doc
      :shadow: md

      .. card-header::

         **Redshift density**

      Build magnitude-limited and volume-weighted luminosity function
      redshift trends for survey and forecasting workflows.

      .. card-footer::

         *API:* ``lfkit.lf.redshift_density``

   .. grid-item-card::
      :link: catalog_completeness
      :link-type: doc
      :shadow: md

      .. card-header::

         **Catalog completeness**

      Estimate observed, missing, and out-of-catalog fractions
      from apparent magnitude limits.

      .. card-footer::

         *API:* ``lfkit.lf.completeness``

   .. grid-item-card::
      :link: conditional_luminosity_function
      :link-type: doc
      :shadow: md

      .. card-header::

         **Conditional luminosity functions**

      Model and integrate luminosity distributions conditioned
      on another variable, such as halo mass.

      .. card-footer::

         *API:* ``lfkit.lf.conditional`` and
         ``lfkit.lf.conditional_integrals``

   .. grid-item-card::
      :link: lf_models/model_registry
      :link-type: doc
      :shadow: md

      .. card-header::

         **Model registry**

      Discover available model names and retrieve model callables.

      .. card-footer::

         *API:* ``lfkit.lf.registry``

   .. grid-item-card::
      :link: kcorrect_examples
      :link-type: doc
      :shadow: md

      .. card-header::

         **kcorrect examples**

      Construct k-correction callables using rest-frame color
      constraints and photometric response curves.

      .. card-footer::

         *API:* ``make_kcorrect_correction``

   .. grid-item-card::
      :link: poggianti_examples
      :link-type: doc
      :shadow: md

      .. card-header::

         **Poggianti examples**

      Evaluate tabulated k-corrections and evolution corrections
      for different galaxy types and photometric bands.

      .. card-footer::

         *API:* ``make_poggianti_corrections``


Luminosity function models
--------------------------

The model modules provide mathematical descriptions of galaxy populations,
including Schechter, Gaussian, power-law, gamma, Saunders, composite,
and non-parametric luminosity functions.

Models can be evaluated independently of the integration, completeness,
and redshift-density calculations.

See :doc:`lf_models/index` for model definitions and executable examples.


Magnitude integrals
-------------------

Functions in :mod:`lfkit.lf.integrals` integrate luminosity functions
over absolute magnitude.

These calculations include number density, luminosity density, mean
luminosity, and selection-weighted quantities.

See :doc:`magnitude_integrals` for executable examples.


Population fractions
--------------------

Functions in :mod:`lfkit.lf.fractions` compare luminosity functions
describing different galaxy populations.

These calculations are useful for estimating red and blue galaxy
fractions, relative population abundances, and magnitude-dependent
population ratios.

See :doc:`fractions` for executable examples.


Completeness calculations
-------------------------

Functions in :mod:`lfkit.lf.completeness` quantify the effect of
apparent magnitude limits on an underlying galaxy population.

They can be used to compute observed and missing number densities,
catalog fractions, and out-of-catalog fractions.

See :doc:`catalog_completeness` for executable examples.


Redshift-density calculations
-----------------------------

Functions in :mod:`lfkit.lf.redshift_density` connect luminosity
functions to redshift-dependent galaxy abundances.

Magnitude limits, luminosity distances, photometric corrections,
and volume weights can be supplied as separate inputs.

These calculations are useful for survey modeling, tomographic
redshift distributions, and cosmological forecasting.

See :doc:`redshift_density` for executable examples.


Magnitude and luminosity conversions
------------------------------------

The photometry modules provide independent functions for converting
between apparent magnitude, absolute magnitude, luminosity distance,
and luminosity ratios.

These functions do not require a luminosity function model.

See :doc:`magnitudes_and_luminosities` for executable examples.


Conditional luminosity functions
--------------------------------

Conditional luminosity functions describe galaxy populations whose
luminosity distributions depend on another physical variable.

The conditioning variable can represent halo mass, stellar mass,
redshift, environment, richness, or another quantity.

LFKit separates conditional model evaluation from conditional
integration through two modules:

- :mod:`lfkit.lf.conditional`
- :mod:`lfkit.lf.conditional_integrals`

See :doc:`conditional_luminosity_function` for executable examples.


Photometric corrections
-----------------------

Photometric corrections are constructed as independent callables
using functions from :mod:`lfkit.corrections.evaluators`.

For Poggianti corrections:

.. code-block:: python

   from lfkit.corrections.evaluators import make_poggianti_corrections

   k_func, e_func = make_poggianti_corrections(
       band="V",
       gal_type="E",
   )

For kcorrect-based corrections:

.. code-block:: python

   from lfkit.corrections.evaluators import make_kcorrect_correction

   k_func = make_kcorrect_correction(
       response_out="sdss_r0",
       color=("sdss_g0", "sdss_r0"),
       color_value=0.8,
   )

The resulting correction callables can be evaluated directly or
supplied to calculations that require photometric corrections.

The magnitude convention used by LFKit is:

.. math::

   M = m - \mu - K - E,

or equivalently,

.. math::

   m = M + \mu + K + E.

See the correction-specific pages for executable examples:

- :doc:`kcorrect_examples`
- :doc:`poggianti_examples`

For the scientific definitions and backend descriptions, see
:doc:`../about/corrections_overview`.


Model discovery
---------------

The model registries provide functions for discovering available
models and retrieving model callables by name.

.. code-block:: python

   from lfkit.lf.registry import (
       available_lf_models,
       available_lf_from_m_models,
       get_lf_model,
       get_lf_from_m_model,
   )
   from lfkit.parameters.evolution import available_lf_parameter_models

   available_lf_models()
   available_lf_from_m_models()
   available_lf_parameter_models()

   lf = get_lf_model("schechter")
   lf_from_m = get_lf_from_m_model("schechter")

See :doc:`lf_models/model_registry` for more examples.


Next steps
----------

Start with the luminosity function models and then choose the
calculation that matches your scientific use case.

All calculation modules are independent and can be combined
without requiring a shared model object.
