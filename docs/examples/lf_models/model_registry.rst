.. |lfkitlogo| image:: /_static/logos/lfkit_logo-icon.png
   :alt: LFKit logo
   :width: 50px

|lfkitlogo| Available luminosity function models
================================================

LFKit exposes explicit registries for luminosity function models,
apparent-magnitude luminosity function evaluators, and redshift-dependent
parameter models.

These registries allow users to discover available models and retrieve
model callables without importing individual implementation modules.


Available luminosity function models
------------------------------------

.. code-block:: python

   from lfkit.lf.registry import available_lf_models

   available_lf_models()


Available apparent magnitude models
-----------------------------------

.. code-block:: python

   from lfkit.lf.registry import available_lf_from_m_models

   available_lf_from_m_models()


Available parameter models
--------------------------

The parameter model registry provides the available redshift evolution
models for luminosity function parameters.

.. testcode::

   from lfkit.parameters.evolution import available_lf_parameter_models

   models = available_lf_parameter_models()

   assert models["phi_star"] == ["constant", "linear_p"]
   assert models["m_star"] == ["constant", "linear_q"]
   assert models["alpha"] == ["constant", "linear"]

For the mathematical definitions and parameter evaluation conventions,
see :doc:`../../about/parameters_overview`.


Retrieving luminosity function models
-------------------------------------

The :func:`~lfkit.lf.registry.get_lf_model` function returns the callable
associated with a registered luminosity function model name.

.. testcode::

   from lfkit.lf.registry import get_lf_model
   from lfkit.lf.models.schechter import evolving_schechter

   lf = get_lf_model("evolving_schechter")

   assert lf is evolving_schechter

The returned callable can be evaluated directly or passed to luminosity
function integration, population fraction, completeness, and redshift
distribution functions.


Retrieving apparent magnitude models
------------------------------------

The :func:`~lfkit.lf.registry.get_lf_from_m_model` function returns the
apparent-magnitude evaluator associated with a registered model name.

.. testcode::

   from lfkit.lf.registry import get_lf_from_m_model
   from lfkit.lf.models.schechter import schechter_from_m

   lf_from_m = get_lf_from_m_model("schechter")

   assert lf_from_m is schechter_from_m


Direct imports
--------------

The registries provide a convenient way to select models dynamically.
When the desired model is already known, it can also be imported directly
from its implementation module.

.. code-block:: python

   from lfkit.lf.models.schechter import evolving_schechter

Both approaches provide the same model callable.
No luminosity function object needs to be constructed.


Unknown model names
-------------------

Requesting an unregistered model raises a ``ValueError`` containing
the available model names.

.. code-block:: python

   from lfkit.lf.registry import get_lf_model

   get_lf_model("unknown_model")
