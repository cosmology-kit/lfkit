API reference
=============

LFKit provides independent, composable functions for galaxy luminosity
function modelling and related astrophysical calculations.

Public interface
----------------

The public API is organized into the following namespaces.

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Namespace
     - Purpose
   * - :mod:`lfkit.models`
     - Luminosity function models, composite populations, conditional
       models, Cacciato CLFs, and model discovery.
   * - :mod:`lfkit.lf`
     - Luminosity function integration, conditional integration,
       population fractions, selection, completeness, and redshift densities.
   * - :mod:`lfkit.parameters`
     - Generic parameter evolution, specialized redshift evolution,
       and parameter model evaluation.
   * - :mod:`lfkit.photometry`
     - Magnitude, luminosity, and flux conversions.
   * - :mod:`lfkit.corrections`
     - Photometric corrections, filter responses, and correction backends.
   * - :mod:`lfkit.cosmology`
     - Cosmological distances, expansion history, volumes, and lookback times.
   * - :mod:`lfkit.style`
     - Color palettes, color sampling, and Matplotlib colormaps.

Import functions directly from these public namespaces rather than
their implementation modules.

For executable scientific workflows, see :doc:`../examples/index`.


Module reference
----------------

.. autosummary::
   :toctree: generated
   :recursive:

   lfkit
