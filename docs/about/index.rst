.. |lfkitlogo| image:: /_static/logos/lfkit_logo.png
   :alt: LFKit logo black
   :width: 50px

|lfkitlogo| About LFKit
=======================

LFKit is a Python toolkit for modelling galaxy luminosity functions
and connecting galaxy populations to observed photometric quantities.

The package separates luminosity function models, parameter evolution,
population statistics, photometric corrections, and cosmological
calculations into independent, composable components.

Luminosity functions may describe individual galaxy populations,
combinations of populations, or distributions conditioned on physical
quantities such as redshift, halo mass, and stellar mass.

These models can be integrated to obtain galaxy abundances, luminosity
densities, population fractions, and halo occupation statistics.

The following pages describe the mathematical conventions and
supporting calculations used throughout LFKit.

For executable scientific workflows and practical examples,
see :doc:`../examples/index`.

Core components
^^^^^^^^^^^^^^^

.. grid:: 2
   :gutter: 3

   .. grid-item-card::
      :link: luminosity_functions_overview
      :link-type: doc
      :shadow: md

      .. card-header::

         **Luminosity Functions**

      Mathematical definitions, normalization conventions, analytical
      models, composite populations, and nonparametric representations.

   .. grid-item-card::
      :link: conditional_lf_overview
      :link-type: doc
      :shadow: md

      .. card-header::

         **Conditional Luminosity Functions**

      General conditional models, Cacciato central and satellite
      populations, luminosity moments, and halo occupation statistics.

   .. grid-item-card::
      :link: population_statistics_overview
      :link-type: doc
      :shadow: md

      .. card-header::

         **Population Statistics and Selection**

      Number and luminosity densities, weighted integrals, population
      fractions, magnitude-limited catalog completeness, selection
      functions, and redshift distributions.

   .. grid-item-card::
      :link: corrections_overview
      :link-type: doc
      :shadow: md

      .. card-header::

         **Photometric Corrections**


      Tools for evaluating photometric **k-corrections** and
      **luminosity evolution (e) corrections**, and for working with
      filter response curves and spectral energy distributions (SEDs).

   .. grid-item-card::
      :link: photometry_overview
      :link-type: doc
      :shadow: md

      .. card-header::

         **Photometric Tools**


      Conversions between luminosities, absolute and apparent magnitudes,
      photometric fluxes, colors, and flux uncertainties.


   .. grid-item-card::
      :link: cosmology_overview
      :link-type: doc
      :shadow: md

      .. card-header::

         **Cosmology**

      Backend-independent cosmological distances, expansion histories,
      comoving volumes, and lookback times using Astropy or PyCCL.



   .. grid-item-card::
      :link: parameters_overview
      :link-type: doc
      :shadow: md

      .. card-header::

         **Parameter Evolution**

      Generic parameter evolution models and specialized redshift
      evolution models, including declarative parameter dependencies
      for conditional luminosity functions.


.. toctree::
   :maxdepth: 1
   :hidden:

   luminosity_functions_overview
   conditional_lf_overview
   population_statistics_overview
   corrections_overview
   photometry_overview
   cosmology_overview
   parameters_overview
