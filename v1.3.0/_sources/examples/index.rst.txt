.. |lfkitlogo| image:: /_static/logos/lfkit_logo-icon.png
   :alt: LFKit logo
   :width: 50px

|lfkitlogo| Examples
====================

LFKit provides independent, composable functions for modelling galaxy
luminosity functions and performing related astrophysical calculations.

Models, parameter dictionaries, photometric corrections, selection
functions, and cosmological quantities can be combined without requiring
a shared model object.

All examples use the public LFKit namespaces.

.. toctree::
   :maxdepth: 1
   :hidden:

   lf_models/index
   parameter_evolution
   conditional_luminosity_function
   magnitude_integrals
   magnitudes_and_luminosities
   cosmology
   redshift_density
   fractions
   catalog_completeness
   kcorrect_examples
   kcorrect_grids
   poggianti_examples
   colors


Basic workflow
--------------

Select a luminosity function model and specify its parameters.

.. testcode::

   import numpy as np

   from lfkit.models import schechter

   magnitude = np.linspace(-24.0, -16.0, 200)

   lf_kwargs = {
       "phi_star": 1e-3,
       "m_star": -20.5,
       "alpha": -1.1,
   }

   phi = schechter(magnitude, **lf_kwargs)

   assert phi.shape == magnitude.shape

The same model and parameter dictionary can be reused for integrations,
population fractions, completeness calculations, and redshift-density
predictions.

.. testcode::

   from lfkit.lf import integrated_number_density

   number_density = integrated_number_density(
       0.5,
       schechter,
       m_bright=-24.0,
       m_faint=-18.0,
       lf_kwargs=lf_kwargs,
   )

   assert number_density > 0.0

For conditional luminosity functions, model parameters may also be
specified using named parameter evolution models.

See :doc:`../about/parameters_overview` for the available evolution
models and their mathematical definitions.


Which tool do I need?
---------------------

.. list-table::
   :header-rows: 1
   :widths: 35 35 30

   * - Scientific task
     - Function
     - Examples
   * - Evaluate luminosity functions
     - ``schechter`` and other models
     - :doc:`lf_models/index`
   * - Model parameter evolution
     - ``evaluate_parameter_model``, ``evaluate_lf_parameters``
     - :doc:`parameter_evolution`
   * - Combine galaxy populations
     - ``composite_lf``
     - :doc:`lf_models/composite_models`
   * - Construct conditional luminosity functions
     - ``make_conditional_lf``
     - :doc:`conditional_luminosity_function`
   * - Model central and satellite galaxies
     - ``cacciato_clf``
     - :doc:`conditional_luminosity_function`
   * - Compute conditional abundances or halo occupation
     - ``conditional_number_density``
     - :doc:`conditional_luminosity_function`
   * - Compute conditional weighted integrals
     - ``conditional_weighted_density``
     - :doc:`conditional_luminosity_function`
   * - Compute galaxy number densities
     - ``integrated_number_density``
     - :doc:`magnitude_integrals`
   * - Compute luminosity densities
     - ``integrated_luminosity_density``
     - :doc:`magnitude_integrals`
   * - Apply magnitude-dependent selection
     - ``selection_weighted_number_density``
     - :doc:`magnitude_integrals`
   * - Compute galaxy population fractions
     - ``fraction``
     - :doc:`fractions`
   * - Estimate catalog completeness
     - ``catalog_fraction``
     - :doc:`catalog_completeness`
   * - Build redshift distributions
     - ``lf_weighted_redshift_density``
     - :doc:`redshift_density`
   * - Convert apparent and absolute magnitudes
     - ``absolute_magnitude``, ``apparent_magnitude``
     - :doc:`magnitudes_and_luminosities`
   * - Convert magnitudes and luminosities
     - ``luminosity_from_magnitude``
     - :doc:`magnitudes_and_luminosities`
   * - Compute cosmological distances, volumes, and times
     - ``luminosity_distance_mpc``, ``differential_comoving_volume``
     - :doc:`cosmology`
   * - Construct kcorrect-based corrections
     - ``make_kcorrect_correction``
     - :doc:`kcorrect_examples`
   * - Construct and reuse k-correction grids
     - ``build_kcorr_grid_package``, ``kcorr_interpolators``
     - :doc:`kcorrect_grids`
   * - Construct Poggianti corrections
     - ``make_poggianti_corrections``
     - :doc:`poggianti_examples`
   * - Discover available luminosity function models
     - ``available_lf_models``
     - :doc:`lf_models/model_registry`
   * - Customize scientific visualizations
     - ``get_colors``, ``palette``, ``cmap``
     - :doc:`colors`


Example pages
-------------

.. grid:: 2
   :gutter: 2

   .. grid-item-card::
      :link: lf_models/index
      :link-type: doc
      :shadow: md

      .. card-header::

         **Luminosity function models**

      Evaluate and compare luminosity function models, including
      generalized Schechter models and composite populations.

      .. card-footer::

         *API:* ``lfkit.models``

   .. grid-item-card::
      :link: parameter_evolution
      :link-type: doc
      :shadow: md

      .. card-header::

         **Parameter evolution**

      Evaluate generic parameter models and specialized redshift
      evolution of luminosity function parameters.

      .. card-footer::

         *API:* ``lfkit.parameters``

   .. grid-item-card::
      :link: magnitude_integrals
      :link-type: doc
      :shadow: md

      .. card-header::

         **Magnitude integrals**

      Compute number densities, luminosity densities, mean luminosities,
      and integrals with magnitude-dependent selection functions.

      .. card-footer::

         *API:* ``lfkit.lf``

   .. grid-item-card::
      :link: fractions
      :link-type: doc
      :shadow: md

      .. card-header::

         **Population fractions**

      Compute red and blue galaxy fractions, population ratios,
      and fractions derived from multiple luminosity functions.

      .. card-footer::

         *API:* ``lfkit.lf``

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
      :link: cosmology
      :link-type: doc
      :shadow: md

      .. card-header::

         **Cosmology**

      Compute expansion histories, cosmological distances,
      survey volumes, and lookback times.

      .. card-footer::

         *API:* ``lfkit.cosmology``

   .. grid-item-card::
      :link: redshift_density
      :link-type: doc
      :shadow: md

      .. card-header::

         **Redshift density**

      Build magnitude-limited and volume-weighted luminosity function
      redshift trends for survey and forecasting workflows.

      .. card-footer::

         *API:* ``lfkit.lf``

   .. grid-item-card::
      :link: catalog_completeness
      :link-type: doc
      :shadow: md

      .. card-header::

         **Catalog completeness**

      Estimate observed, missing, and out-of-catalog fractions
      from apparent magnitude limits.

      .. card-footer::

         *API:* ``lfkit.lf``

   .. grid-item-card::
      :link: conditional_luminosity_function
      :link-type: doc
      :shadow: md

      .. card-header::

         **Conditional luminosity functions**

      Model conditional galaxy populations, declarative parameter
      evolution, Cacciato CLFs, and halo occupation statistics.

      .. card-footer::

         *API:* ``lfkit.lf``

   .. grid-item-card::
      :link: lf_models/model_registry
      :link-type: doc
      :shadow: md

      .. card-header::

         **Model registry**

      Discover available model names and retrieve model callables.

      .. card-footer::

         *API:* ``lfkit.models``

   .. grid-item-card::
      :link: kcorrect_examples
      :link-type: doc
      :shadow: md

      .. card-header::

         **kcorrect examples**

      Construct k-correction callables using rest-frame color
      constraints and photometric response curves.

      .. card-footer::

         *API:* ``lfkit.corrections``

   .. grid-item-card::
      :link: kcorrect_grids
      :link-type: doc
      :shadow: md

      .. card-header::

         **k-correction grids**

      Construct, interpolate, save, and load reusable
      k-correction tables for multiple template anchors.

      .. card-footer::

         *API:* ``lfkit.corrections``

   .. grid-item-card::
      :link: poggianti_examples
      :link-type: doc
      :shadow: md

      .. card-header::

         **Poggianti examples**

      Evaluate tabulated k-corrections and evolution corrections
      for different galaxy types and photometric bands.

      .. card-footer::

         *API:* ``lfkit.corrections``

   .. grid-item-card::
      :link: colors
      :link-type: doc
      :shadow: md

      .. card-header::

         **Color palettes and colormaps**

      Sample colors, customize pastel shades and opacity, and use
      continuous or discrete colormaps in scientific visualizations.

      .. card-footer::

         *API:* ``lfkit.style``
