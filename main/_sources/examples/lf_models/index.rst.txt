.. |lfkitlogo| image:: /_static/logos/lfkit_logo-icon.png
   :alt: LFKit logo
   :width: 50px

|lfkitlogo| Luminosity function models
======================================

This section introduces the luminosity function models available in
:mod:`lfkit.lf.models`. These models describe the abundance of galaxies
as a function of magnitude, usually written as :math:`\Phi(M)`.

The examples focus on evaluating, visualizing, and comparing luminosity
function models. Magnitude integrals, completeness calculations,
apparent magnitude limits, redshift-density weighting, and conditional
luminosity functions are covered on separate pages.

LFKit provides a functional API in which luminosity function models are
independent callables. Models can be imported directly from their
implementation modules or retrieved by name using
:func:`~lfkit.lf.registry.get_lf_model`.

Model parameters are supplied explicitly when evaluating a luminosity
function. The same model callables can be passed to integration,
completeness, population fraction, and redshift-density functions.

The number-density units follow the normalization and mathematical
definition of the chosen luminosity function. For magnitude-based
luminosity functions, :math:`\Phi(M)` is typically expressed in
:math:`{\rm Mpc}^{-3}\,{\rm mag}^{-1}`.

.. toctree::
   :maxdepth: 1

   model_registry
   schechter_models
   gaussian_models
   power_law_models
   composite_models
