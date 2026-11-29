.. |lfkitlogo| image:: /_static/logos/lfkit_logo.png
   :alt: LFKit logo black
   :width: 50px

|lfkitlogo| Photometric Corrections
===================================


Luminosity function measurements, survey forecasts, and cosmological inference
require comparing galaxy magnitudes across redshift in a consistent rest-frame
definition. Observed magnitudes are not directly comparable between redshifts
due to two effects:

1. **Bandpass shifting (k-correction)**
   A fixed observed filter samples different rest-frame wavelengths as redshift changes.

2. **Luminosity evolution (e-correction)**
   The intrinsic luminosity of galaxies evolves with cosmic time.

For a given redshift :math:`z`, photometric band, and galaxy SED (or an SED
representation), one often needs:

- :math:`k(z)` in that band,
- :math:`e(z)` describing luminosity evolution (optional),
- and their combination.

LFKit provides a functional interface for constructing and evaluating these
corrections through independent callables in
:mod:`lfkit.corrections.evaluators`.


Definitions and sign convention
-------------------------------

k-correction
^^^^^^^^^^^^

The **k-correction** :math:`k(z)` accounts for bandpass shifting.
Observing a rest-frame SED :math:`f_\lambda(\lambda)` at redshift :math:`z`
through a filter response :math:`R(\lambda)` probes

.. math::

   f_\lambda\!\left(\frac{\lambda}{1+z}\right).

Because galaxy SEDs are not flat, the mapping between observed-frame and
rest-frame flux depends on:

- redshift,
- the photometric response curve,
- the galaxy SED (or its template representation).

The k-correction is therefore a redshifting / bandpass effect driven by SED
shape and filter throughput.

e-correction
^^^^^^^^^^^^

The **e-correction** :math:`e(z)` models intrinsic luminosity evolution due to
stellar population aging, star formation history, assembly, and metallicity
evolution. It quantifies how much brighter or fainter a galaxy of a given type
would be at redshift :math:`z` compared to the present day (or a pivot redshift
:math:`z_{\rm piv}`).

Unlike the k-correction, this is a physical evolution model and may depend on:

- redshift,
- galaxy type,
- cosmology (via lookback time :math:`t_{\rm lb}(z)`).

Combined magnitude relation
^^^^^^^^^^^^^^^^^^^^^^^^^^^

Throughout ``lfkit`` we adopt the signed evolution-correction convention
used by Poggianti (1997).

The evolution correction is defined as the difference between the evolved
absolute magnitude and the absolute magnitude at a reference redshift:

.. math::

   e(z) = M_{\rm evolved}(z) - M_{\rm ref}.

For a present-day reference, :math:`M_{\rm ref} = M(0)`.

The total photometric correction is

.. math::

   c(z) = k(z) + e(z).

The apparent-to-absolute magnitude conversion is therefore

.. math::

   M_{\rm ref} = m - DM(z) - k(z) - e(z),

and the inverse relation is

.. math::

   m = M_{\rm ref} + DM(z) + k(z) + e(z),

where

- :math:`m` is the observed apparent magnitude,
- :math:`DM(z)` is the distance modulus,
- :math:`M_{\rm ref}` is the rest-frame absolute magnitude at the
  reference epoch,
- :math:`k(z)` is the k-correction,
- :math:`e(z)` is the signed evolution correction.

Negative evolution corrections describe intrinsic brightening, while
positive evolution corrections describe intrinsic fading relative to
the reference epoch.

The original signs of the Poggianti (1997) tabulated corrections are
preserved when constructing the correction callables.

This convention is used consistently throughout LFKit, including
photometric conversions, luminosity function integrals, completeness
calculations, and redshift-density predictions.

When luminosity evolution is already included in the luminosity function
parameters, an additional evolution correction may double-count the
same physical effect.


Color anchors and flux normalization
------------------------------------

The kcorrect backend in ``lfkit`` constructs an SED mixture using a
two-band color constraint at the photometric reference redshift
``z_phot``.

For ``z_phot=0``, this is a rest-frame color constraint:

.. math::

   m_a - m_b = \mathrm{color\_value}.

Since magnitudes are logarithmic fluxes, this is equivalent to

.. math::

   \frac{f_a}{f_b} = 10^{-0.4(m_a-m_b)}.

A single color constrains the relative flux between two bands but does
not uniquely determine the full SED or its absolute normalization.
The backend obtains a non-negative template mixture consistent with
the supplied synthetic photometry.

The ``anchor_mag`` parameter fixes an arbitrary flux amplitude.
When ``anchor_band`` is either member of the color pair, changing
the anchor magnitude or switching between those bands leaves the
resulting k-correction invariant up to numerical precision.

If ``anchor_band`` is a distinct third band, LFKit assigns that band
and the second color band the same synthetic magnitude.
This introduces an additional zero-color constraint,

.. math::

   m_b-m_{\rm anchor}=0,

which can change the inferred template mixture and k-correction.


Zero-redshift normalization
---------------------------

LFKit supports both raw backend corrections and corrections normalized
to zero at the present epoch.

With ``anchor_z0=False``, the raw backend correction is preserved.

With ``anchor_z0=True``, LFKit evaluates the backend explicitly at
zero redshift and subtracts that reference value:

.. math::

   k_{\rm anchored}(z)
   = k_{\rm raw}(z)-k_{\rm raw}(0).

The normalization is independent of the requested evaluation grid,
even when that grid does not contain zero redshift.

For identical, unshifted input and output responses, the raw
zero-redshift correction is normally zero.
For shifted or different passbands, a nonzero reference correction
may be physically meaningful.

Use ``anchor_z0=False`` when the physical passband-dependent
magnitude offset must be retained.
Use normalized corrections only with a consistent absolute-magnitude
and luminosity-function reference convention.

The requested evaluation grid and the internal backend interpolation
range are distinct.
The kcorrect backend reconstructs rest-frame output photometry at
zero redshift, so its internal interpolation domain must support
the required reference evaluation.


Response names in kcorrect
--------------------------

kcorrect internally uses *response curves* (filter throughput files)
identified by **response names** (file stems). Examples include
``sdss_r0``, ``sdss_g0``, ``bessell_V``, etc.

These response names must be supplied directly to
:func:`~lfkit.corrections.evaluators.make_kcorrect_correction`
when constructing kcorrect-based corrections.

For example:

.. code-block:: python

   from lfkit.corrections import make_kcorrect_correction

   k_func = make_kcorrect_correction(
       response_out="sdss_r0",
       color=("sdss_g0", "sdss_r0"),
       color_value=0.8,
   )

Here:

- ``response_out`` is the response curve for which :math:`K(z)` is evaluated.
- ``color`` defines the two-band rest-frame color constraint used to
  determine the SED mixture.

LFKit includes helper utilities for mapping survey-style
``(filterset, band)`` pairs to kcorrect response names, but the
kcorrect correction factory itself expects **response names**
rather than survey/band combinations.


Functional correction interface
-------------------------------

Photometric corrections are represented by independent callables:

- ``k_func(z)`` evaluates the k-correction in magnitudes.
- ``e_func(z)`` evaluates the e-correction in magnitudes.
- ``None`` can represent the absence of an evolution correction.

The correction factories construct these callables using the selected
backend. Once constructed, the callables can be evaluated directly
without creating a correction object.

LFKit also provides explicit evaluation helpers:

- :func:`~lfkit.corrections.evaluators.evaluate_k_correction`
- :func:`~lfkit.corrections.evaluators.evaluate_e_correction`
- :func:`~lfkit.corrections.evaluators.evaluate_ke_correction`

For example:

.. code-block:: python

   import numpy as np

   from lfkit.corrections import (
       make_poggianti_corrections,
       evaluate_k_correction,
       evaluate_e_correction,
       evaluate_ke_correction,
   )

   k_func, e_func = make_poggianti_corrections(
       band="V",
       gal_type="E",
   )

   z = np.linspace(0.0, 1.5, 300)

   k = evaluate_k_correction(z, k_func)
   e = evaluate_e_correction(z, e_func)
   ke = evaluate_ke_correction(z, k_func, e_func)

The individual correction callables can also be evaluated directly:

.. code-block:: python

   k = k_func(z)
   e = e_func(z)
   ke = k + e

The combined evaluator returns the total signed photometric correction

.. math::

   c(z) = k(z) + e(z).

This is the same correction convention used by
:func:`~lfkit.photometry.magnitudes.total_magnitude_correction`
and the apparent-to-absolute and absolute-to-apparent magnitude
conversion functions.

No additional sign conversion is required when passing the individual
correction values to the photometry functions.

This separation allows correction callables to be reused in photometric
conversions, luminosity function calculations, completeness calculations,
and redshift-density predictions.


Construction paths provided by LFKit
------------------------------------

Poggianti (1997) tabulations
^^^^^^^^^^^^^^^^^^^^^^^^^^^^

:func:`~lfkit.corrections.evaluators.make_poggianti_corrections`

Build and return two correction callables from the Poggianti (1997)
literature tables:

- loads tabulated :math:`k(z)` and :math:`e(z)` for a chosen ``band`` and
  ``gal_type``,
- builds smooth interpolators,
- supports turning evolution off via ``e_model="none"``.

This path is fast, reproducible, and commonly used in forecasting.

kcorrect (one color anchor)
^^^^^^^^^^^^^^^^^^^^^^^^^^^

:func:`~lfkit.corrections.evaluators.make_kcorrect_correction`

Construct a k-correction callable using the ``kcorrect`` backend by fitting a template
mixture from a single rest-frame two-band color constraint:

- fit non-negative template coefficients consistent with the requested color,
- evaluate :math:`k(z)` on a redshift grid for a chosen output response,
- optionally subtract the raw zero-redshift correction via ``anchor_z0=True``,
- wrap the result in an interpolator for fast evaluation.

The kcorrect backend provides :math:`k(z)` only (bandpass shifting). Physical
luminosity evolution :math:`e(z)` must be provided by an evolution backend
(e.g. Poggianti) if needed.


Metadata and provenance
-----------------------

Both correction factories support the optional argument
``return_metadata=True``.

When enabled, the factory returns diagnostic metadata alongside the
correction callables.

For Poggianti corrections:

.. code-block:: python

   from lfkit.corrections import make_poggianti_corrections

   k_func, e_func, metadata = make_poggianti_corrections(
       band="V",
       gal_type="E",
       return_metadata=True,
   )

For kcorrect-based corrections:

.. code-block:: python

   from lfkit.corrections import make_kcorrect_correction

   k_func, metadata = make_kcorrect_correction(
       response_out="sdss_r0",
       color=("sdss_g0", "sdss_r0"),
       color_value=0.8,
       return_metadata=True,
   )

Depending on the selected backend, metadata may include:

- backend identifiers,
- band and response information,
- color constraint parameters,
- interpolation settings,
- anchoring status,
- finite redshift validity range.

Metadata is returned separately from the correction callables.
This preserves scientific traceability without coupling evaluation
to an object or requiring diagnostic information during subsequent
calculations.

For executable examples, see:

- :doc:`../examples/poggianti_examples`
- :doc:`../examples/kcorrect_examples`
