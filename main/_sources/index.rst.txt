.. |lfkitlogo| image:: /_static/logos/lfkit_logo-icon.png
   :alt: LFKit logo
   :width: 60px

|lfkitlogo| LFKit
=================

**LFKit** is a modular Python toolkit for modelling galaxy luminosity
functions, conditional galaxy populations, photometric corrections,
and survey selection effects.

It provides independent, composable functions for evaluating luminosity
functions, describing parameter evolution, combining galaxy populations,
and computing number densities, luminosity densities, population fractions,
halo occupation statistics, and magnitude-limited catalog completeness.

Photometric conversions, corrections, and cosmological calculations
connect these models to observed galaxy populations.

LFKit can be used in photometric redshift modelling, intrinsic alignment
modelling, galaxy clustering, galaxy-galaxy lensing, cluster science,
galaxy catalog completeness studies, gravitational-wave cosmology,
and cosmological forecasting.

Getting started
---------------

Start with the theory overview for the main conventions and definitions, or use
the examples section for executable workflows with plots.

.. grid:: 2
   :gutter: 2

   .. grid-item-card::
      :link: about/index
      :link-type: doc
      :shadow: md

      .. card-header::

         **Theory and overview**

      Core concepts, parameter evolution, photometric conventions,
      corrections, and cosmological calculations.

   .. grid-item-card::
      :link: examples/index
      :link-type: doc
      :shadow: md

      .. card-header::

         **Examples**

      Runnable examples for luminosity functions, conditional populations,
      integrals, photometry, corrections, and survey selection.

Documentation
-------------

.. toctree::
   :maxdepth: 1

   installation
   about/index
   examples/index
   api/index
   references
   citation
   contributing
   license
