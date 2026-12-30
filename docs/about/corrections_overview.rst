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
:mod:`lfkit.corrections`.


Definitions and sign convention
-------------------------------

k-correction
^^^^^^^^^^^^

The **k-correction** :math:`k(z)` accounts for the transformation
between observed-frame and rest-frame photometric measurements
:cite:p:`hogg2002`.

An observed wavelength :math:`\lambda_{\mathrm{obs}}` corresponds
to the rest-frame wavelength

.. math::

   \lambda_{\mathrm{rest}}
   =
   \frac{\lambda_{\mathrm{obs}}}{1+z}.

Observing a galaxy through a fixed photometric response therefore
samples different regions of its rest-frame spectral energy
distribution at different redshifts.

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

Throughout LFKit we adopt the signed e-correction convention
used by :cite:t:`poggianti1997`.

The evolution correction is defined as the difference between the evolved
absolute magnitude and the absolute magnitude at a reference redshift:

.. math::

   e(z) = M_{\rm evolved}(z) - M_{\rm ref}.

For a reference redshift :math:`z_{\mathrm{ref}}`,

.. math::

   M_{\rm ref}=M_{\rm evolved}(z_{\mathrm{ref}}),

and consequently

.. math::

   e(z_{\mathrm{ref}})=0.

For a present-day reference, :math:`z_{\mathrm{ref}}=0`
and :math:`M_{\rm ref}=M(0)`.

The total photometric correction is

.. math::

   c(z) = k(z) + e(z).

The apparent-to-absolute magnitude conversion is therefore

.. math::

   M_{\rm ref} = m - \mu(z) - k(z) - e(z),

and the inverse relation is

.. math::

   m = M_{\rm ref} + \mu(z) + k(z) + e(z),

where

- :math:`m` is the observed apparent magnitude,
- :math:`\mu(z)` is the distance modulus,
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
the anchor magnitude or switching between those bands preserves
the relative synthetic fluxes.

The resulting k-correction is invariant under a common flux
rescaling provided the relative fitted template contributions
remain unchanged.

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
:func:`~lfkit.corrections.make_kcorrect_correction`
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

- ``response_out`` is the response curve for which :math:`k(z)` is evaluated.
- ``color`` defines the two-band color constraint used to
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

Individual corrections can be evaluated directly. The combined signed
photometric correction is evaluated using
:func:`~lfkit.photometry.total_magnitude_correction`.

.. code-block:: python

   import numpy as np

   from lfkit.corrections import make_poggianti_corrections
   from lfkit.photometry import total_magnitude_correction

   k_func, e_func = make_poggianti_corrections(
       band="V",
       gal_type="E",
   )

   z = np.linspace(0.0, 1.5, 300)

   k = k_func(z)
   e = e_func(z)

   ke = total_magnitude_correction(
       k_correction=k,
       e_correction=e,
   )

The combined correction follows the convention

.. math::

   c(z) = k(z) + e(z).

The same function also accepts correction callables directly:

.. code-block:: python

   ke = total_magnitude_correction(
       z=z,
       k_correction=k_func,
       e_correction=e_func,
   )

Parameterized correction functions can be configured without defining
additional functions:

.. code-block:: python

   from lfkit.parameters import linear

   ke = total_magnitude_correction(
       z=z,
       k_correction=linear,
       k_correction_kwargs={"intercept": 0.0, "slope": 0.5},
       e_correction=linear,
       e_correction_kwargs={"intercept": 0.0, "slope": -0.3},
   )

No additional sign conversion is required when passing the individual
correction values to the photometry functions.

This separation allows correction callables to be reused in photometric
conversions, luminosity function calculations, completeness calculations,
and redshift-density predictions.


Construction paths provided by LFKit
------------------------------------

Poggianti (1997) tabulations
^^^^^^^^^^^^^^^^^^^^^^^^^^^^

:func:`~lfkit.corrections.make_poggianti_corrections`

Build and return two correction callables from the Poggianti (1997)
literature tables:

- loads tabulated :math:`k(z)` and :math:`e(z)` for a chosen ``band`` and
  ``gal_type``,
- builds smooth interpolators,
- supports turning evolution off via ``e_model="none"``.

This path is fast, reproducible, and commonly used in forecasting.

kcorrect (one color anchor)
^^^^^^^^^^^^^^^^^^^^^^^^^^^

:func:`~lfkit.corrections.make_kcorrect_correction`

Construct a k-correction callable using the ``kcorrect`` backend by fitting a template
mixture from a single two-band color constraint:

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


Spectral formulation of k-corrections
-------------------------------------

The k-correction follows from the transformation of a
rest-frame spectral energy distribution into the observed
frame. The following spectral formulation follows
:cite:t:`hogg2002`.

Let :math:`L_\nu(\nu)` denote the rest-frame spectral
luminosity per unit frequency.

The observed spectral flux density is

.. math::

    f_\nu(\nu_{\mathrm{obs}})
    =
    \frac{1+z}{4\pi D_L^2(z)}
    L_\nu((1+z)\nu_{\mathrm{obs}}).

The corresponding wavelength-space relation is

.. math::

    f_\lambda(\lambda_{\mathrm{obs}})
    =
    \frac{1}{4\pi D_L^2(z)(1+z)}
    L_\lambda
    \left(\frac{\lambda_{\mathrm{obs}}}{1+z}\right).

The spectral representations satisfy

.. math::

    L_\nu(\nu)
    =
    \frac{\lambda^2}{c}L_\lambda(\lambda),

where :math:`\nu=c/\lambda`.

Integrating either spectral representation over its
corresponding coordinate recovers the bolometric relation

.. math::

    F=\frac{L}{4\pi D_L^2(z)}.


Photon-counting photometric responses
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

For a dimensionless photon-counting response
:math:`R(\nu)`, the band-averaged spectral flux density is

.. math::

    \langle f_\nu\rangle_R
    =
    \frac{
        \displaystyle\int
        f_\nu(\nu)R(\nu)\frac{\mathrm{d}\nu}{\nu}
    }{
        \displaystyle\int
        R(\nu)\frac{\mathrm{d}\nu}{\nu}
    }.

The corresponding AB magnitude is

.. math::

    m_R
    =
    -2.5\log_{10}
    \left(
        \frac{\langle f_\nu\rangle_R}{f_{\nu,0}}
    \right),

where the AB reference flux density is approximately

.. math::

    f_{\nu,0}=3631\,\mathrm{Jy}.

The photon-counting convention introduces the frequency
weight :math:`1/\nu`.

Response curves defined using other detector conventions
require the corresponding consistent integration weights.


Same-band k-correction
^^^^^^^^^^^^^^^^^^^^^^

For identical observed-frame and rest-frame responses,
the AB k-correction can be written as

.. math::

    k_R(z)
    =
    -2.5\log_{10}
    \left[
        (1+z)
        \frac{
            \displaystyle\int
            L_\nu((1+z)\nu)
            R(\nu)\frac{\mathrm{d}\nu}{\nu}
        }{
            \displaystyle\int
            L_\nu(\nu)
            R(\nu)\frac{\mathrm{d}\nu}{\nu}
        }
    \right].

The overall spectral luminosity normalization cancels.

The correction depends on the spectral shape, response
curve, and redshift.

For identical unshifted responses,

.. math::

    k_R(0)=0.

The k-correction can nevertheless be positive or negative
at nonzero redshift, depending on the spectral shape.


Power-law spectral limit
^^^^^^^^^^^^^^^^^^^^^^^^

Consider a power-law spectral luminosity,

.. math::

    L_\nu(\nu)\propto\nu^\beta.

Then

.. math::

    L_\nu((1+z)\nu)
    =
    (1+z)^\beta L_\nu(\nu).

For identical observed and rest-frame responses, the
k-correction reduces to

.. math::

    k(z)
    =
    -2.5(1+\beta)\log_{10}(1+z).

This result is independent of the detailed response
shape when the spectrum is a power law throughout
the relevant wavelength range.

For a flat frequency-space spectrum,

.. math::

    \beta=0,

the correction becomes

.. math::

    k(z)=-2.5\log_{10}(1+z).

For a spectrum with

.. math::

    \beta=-1,

the same-band k-correction vanishes.

These analytical expressions provide useful reference
limits for understanding spectral k-corrections.

Real galaxy spectra contain absorption features,
emission lines, spectral breaks, and continuum curvature,
so their corrections generally require numerical
spectral integration.


Cross-filter k-corrections
^^^^^^^^^^^^^^^^^^^^^^^^^^

The observed and rest-frame photometric responses need
not be identical.

Let :math:`R` denote the observed response and
:math:`Q` denote the desired rest-frame response.

Define the normalized spectral average

.. math::

    \mathcal{A}_R[g]
    =
    \frac{
        \displaystyle\int
        g(\nu)R(\nu)\frac{\mathrm{d}\nu}{\nu}
    }{
        \displaystyle\int
        R(\nu)\frac{\mathrm{d}\nu}{\nu}
    }.

For AB magnitudes, the cross-filter correction is

.. math::

    k_{QR}(z)
    =
    -2.5\log_{10}
    \left[
        (1+z)
        \frac{
            \mathcal{A}_R[L_\nu((1+z)\nu)]
        }{
            \mathcal{A}_Q[L_\nu(\nu)]
        }
    \right].

At zero redshift,

.. math::

    k_{QR}(0)
    =
    -2.5\log_{10}
    \left[
        \frac{
            \mathcal{A}_R[L_\nu]
        }{
            \mathcal{A}_Q[L_\nu]
        }
    \right].

Unlike the identical-response case, this quantity
need not vanish.

It represents the intrinsic AB color between the
two response definitions, with the sign convention

.. math::

   k_{QR}(0)=M_R-M_Q,

where :math:`M_R` and :math:`M_Q` are the rest-frame
absolute AB magnitudes in the two responses.

The expression assumes a common AB magnitude
reference system.

Other magnitude systems require their corresponding
photometric zero-point terms.


Shifted rest-frame responses
^^^^^^^^^^^^^^^^^^^^^^^^^^^^

A rest-frame response can be defined by blueshifting
an observed response by a reference redshift
:math:`z_{\mathrm{s}}`.

In frequency space, the shifted response is

.. math::

    Q_{\mathrm{s}}(\nu)
    =
    R\left(\frac{\nu}{1+z_{\mathrm{s}}}\right).

Equivalently, in wavelength space,

.. math::

    Q_{\mathrm{s}}(\lambda)
    =
    R((1+z_{\mathrm{s}})\lambda).

At the matching redshift,

.. math::

    z=z_{\mathrm{s}},

the observed response samples exactly the wavelength
range defined by the shifted rest-frame response.

For AB magnitudes and the raw correction convention,

.. math::

    k_{Q_{\mathrm{s}}R}(z_{\mathrm{s}})
    =
    -2.5\log_{10}(1+z_{\mathrm{s}}).

This result is independent of the spectral shape.

Shifted responses can reduce the dependence of
rest-frame magnitude estimates on uncertain spectral
extrapolation near the chosen reference redshift.

LFKit exposes the kcorrect band-shifting convention
through the ``band_shift`` argument.

Subtracting the zero-redshift correction changes the
reference convention and does not generally preserve
the raw matching-redshift identity.

The spectral equations in this section describe the
physical basis of the kcorrect calculation.

LFKit delegates the spectral response integration to
the kcorrect backend rather than implementing an
independent spectral synthesis engine.


Spectral template representation
--------------------------------

The kcorrect backend developed by :cite:t:`blanton2007`
represents galaxy spectra through nonnegative combinations
of spectral templates,

.. math::

    L_\nu(\nu)
    =
    \sum_{j=1}^{N_{\mathrm{temp}}}
    a_jT_j(\nu),

where

.. math::

    a_j\geq0.

Here :math:`T_j` denotes a spectral template and
:math:`a_j` is its fitted coefficient.

Because photometric response integration is linear
in spectral luminosity, the predicted flux in band
:math:`b` can be expressed as

.. math::

    f_b^{\mathrm{model}}
    =
    \sum_j A_{bj}(z_{\mathrm{phot}})a_j.

The matrix :math:`A_{bj}` represents the response of
template :math:`j` in photometric band :math:`b`
at the photometric reference redshift.

For independent photometric measurements, the
weighted fitting objective takes the form

.. math::

    \chi^2(\boldsymbol{a})
    =
    \sum_b
    \mathrm{ivar}_b
    \left[
        f_b^{\mathrm{obs}}
        -
        \sum_j A_{bj}a_j
    \right]^2.

The coefficients are constrained to be nonnegative.

LFKit delegates the template fitting procedure to
the kcorrect backend.


Color-constrained spectral mixtures
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

A specified color

.. math::

    C_{ab}=m_a-m_b

constrains the ratio

.. math::

    \frac{f_a}{f_b}=10^{-0.4C_{ab}}.

In terms of template coefficients,

.. math::

    \frac{\sum_j A_{aj}a_j}
         {\sum_j A_{bj}a_j}
    =
    10^{-0.4C_{ab}}.

This is one relative spectral constraint.

The anchor magnitude supplies an overall flux scale,
but a single color generally cannot determine a unique
set of spectral template coefficients.

Consequently, the inferred k-correction depends on
the template basis and the adopted fitting constraints.

Two spectra with identical colors can produce
different k-corrections when redshift moves different
spectral features through the observed response.

Photometric bands without supplied constraints receive
zero inverse variance in the synthetic photometry.

They do not contribute independent information to
the template fit.


Normalization invariance
^^^^^^^^^^^^^^^^^^^^^^^^

For a fixed spectral mixture, multiplying every
template coefficient by a common positive factor,

.. math::

    a_j\rightarrow Aa_j,

rescales the entire spectrum,

.. math::

    L_\nu(\nu)\rightarrow AL_\nu(\nu).

Because the k-correction is a ratio of spectral
response integrals, this common amplitude cancels.

The k-correction therefore depends on relative
template contributions rather than absolute
spectral luminosity.

Changing the anchor magnitude should preserve the
correction when the relative template mixture is
unchanged.

An additional independent color constraint can,
however, change the inferred mixture and therefore
the correction.


Physical interpretation
^^^^^^^^^^^^^^^^^^^^^^^

A color-constrained spectral mixture is a
phenomenological representation of galaxy photometry.

It does not uniquely determine stellar age,
metallicity, dust attenuation, or star formation
history.

The fitted template coefficients should not be
interpreted as unique physical galaxy parameters
without additional modeling and observational
constraints.


Luminosity evolution corrections
--------------------------------

The signed evolution correction can be expressed
directly in terms of a rest-frame luminosity ratio,

.. math::

    e(z)
    =
    -2.5\log_{10}
    \left(
        \frac{L_{\mathrm{band}}(z)}
             {L_{\mathrm{band}}(z_{\mathrm{ref}})}
    \right).

Equivalently,

.. math::

    \frac{L_{\mathrm{band}}(z)}
         {L_{\mathrm{band}}(z_{\mathrm{ref}})}
    =
    10^{-0.4E(z)}.

A negative evolution correction therefore corresponds
to a galaxy that is intrinsically brighter than at
the reference epoch.

For example, an evolution correction of minus one
magnitude corresponds to a luminosity ratio of
approximately 2.512.

The evolution correction describes a change in
rest-frame luminosity rather than a change in the
observed photometric response.


Poggianti stellar population models
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The tables of :cite:t:`poggianti1997` provide k-corrections
and evolution corrections for selected galaxy types
and photometric bands.

These corrections are derived from stellar population
evolution models and their predicted spectra.

The tabulated corrections are conditional on the
assumed galaxy population model.

They are not universal corrections applicable to
all galaxies with the same observed color.

LFKit preserves the original signed evolution
correction convention and provides numerical
interpolators over the tabulated redshift coordinates.


Lookback time and cosmology
^^^^^^^^^^^^^^^^^^^^^^^^^^^

The physical evolution of a stellar population
depends on cosmic time rather than redshift alone.

The lookback time in a cosmological model is

.. math::

    t_{\mathrm{lb}}(z)
    =
    \int_0^z
    \frac{\mathrm{d}z'}
    {(1+z')H(z')}.

Different cosmologies generally predict different
lookback times at the same redshift.

The original Poggianti cosmology adopts

.. math::

    H_0=50\,\mathrm{km\,s^{-1}\,Mpc^{-1}},

.. math::

    \Omega_{\mathrm{m}}=0.45,

and

.. math::

    \Omega_\Lambda=0.

The corresponding curvature density is

.. math::

    \Omega_k=0.55,

when radiation is neglected.

The original expansion history is therefore

.. math::

    H_{\mathrm{orig}}(z)
    =
    H_{0,\mathrm{orig}}
    \sqrt{
        \Omega_{\mathrm{m,orig}}(1+z)^3
        +
        \Omega_{k,\mathrm{orig}}(1+z)^2
    }.


Cosmology-dependent remapping
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Let :math:`z_{\mathrm{orig}}` denote a redshift
coordinate in the original Poggianti cosmology.

For a target cosmology, define the corresponding
redshift through equality of lookback times,

.. math::

    t_{\mathrm{lb}}^{\mathrm{target}}(z)
    =
    t_{\mathrm{lb}}^{\mathrm{orig}}(z_{\mathrm{orig}}).

The remapped evolution correction is then

.. math::

    e_{\mathrm{target}}(z)
    =
    e_{\mathrm{orig}}(z_{\mathrm{orig}}(z)).

Equivalently,

.. math::

    e_{\mathrm{target}}(z)
    =
    e_{\mathrm{orig}}
    \left[
        (t_{\mathrm{lb}}^{\mathrm{orig}})^{-1}
        \left(
            t_{\mathrm{lb}}^{\mathrm{target}}(z)
        \right)
    \right].

This remapping preserves the tabulated evolution
as a function of elapsed lookback time.

It changes the redshift coordinate associated
with that evolution.

The inverse lookback-time mapping is defined only
for lookback times accessible in the original cosmology.
Furthermore, the remapped redshift must lie within the
validity range of the original correction table unless
extrapolation is explicitly permitted.

The original redshift coordinates are retained
when ``original_z_for_e=True``.

Setting ``original_z_for_e=False`` enables
cosmology-dependent remapping of the evolution
correction.

The k-correction table retains its original
redshift coordinate because spectral bandpass
shifting is determined by redshift.

This separation is an approximation.

A fully self-consistent stellar population
calculation in a different cosmology could also
change the evolving spectral shape and therefore
the k-correction.

Lookback-time remapping does not rerun the
underlying stellar population synthesis model.

It also does not independently recalibrate
formation epochs or star formation histories.

For the cosmological time and distance conventions,
see :doc:`cosmology_overview`.


Consistency with luminosity function evolution
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Suppose an evolving characteristic magnitude
is described by

.. math::

    M_\star(z)=M_{\star,0}-Qz.

The same uniform luminosity shift can alternatively
be represented by an evolution correction

.. math::

    e(z)=-Qz,

applied to a fixed reference luminosity function.

For a population undergoing only this uniform
magnitude shift, the evolving luminosity function
can be written as

.. math::

   \Phi(M,z)=\Phi_{\mathrm{ref}}(M-e(z)).

The two descriptions give equivalent magnitude-selection
integrals when the integration boundaries are transformed
consistently.

This transformation preserves the total number density
when integrated over the full magnitude domain, provided
the integral converges.

Applying both shifts simultaneously would
count the same luminosity evolution twice.

More general evolution of luminosity function
normalization, faint-end slope, or population
composition cannot be represented by a single
additive magnitude correction.

For further discussion, see
:doc:`population_statistics_overview`.


Numerical correction representations
------------------------------------

Photometric correction calculations are commonly
performed on discrete redshift grids.

For a set of redshift nodes,

.. math::

    z_0<z_1<\cdots<z_N,

the correction values are

.. math::

    k_i=k(z_i).

An interpolator provides correction estimates
between the tabulated nodes.

LFKit supports linear, PCHIP, and Akima interpolation
for its correction construction interfaces.


Linear interpolation
^^^^^^^^^^^^^^^^^^^^

Between adjacent redshift nodes, linear interpolation
takes the form

.. math::

    k(z)
    =
    k_i+
    \frac{z-z_i}{z_{i+1}-z_i}
    (k_{i+1}-k_i).

The interpolated correction is continuous, but its
first derivative generally changes discontinuously
at the grid nodes.


PCHIP and Akima interpolation
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

PCHIP uses piecewise cubic Hermite interpolation
with shape-preserving derivative estimates.

It is useful for preserving monotonic structure
and limiting interpolation overshoot.

Akima interpolation also uses piecewise cubic
polynomials, with local derivative estimates
constructed from neighboring interval slopes.

These methods generally provide continuous first
derivatives within the interpolation domain.

Neither method guarantees that the interpolated
correction reproduces spectral features that are
unresolved by the original redshift grid.

The default correction interpolation method is
PCHIP.


Extrapolation
^^^^^^^^^^^^^

Extrapolation estimates corrections outside the
range of supplied redshift nodes.

It does not introduce additional observational
or stellar population information.

Where a linear high-redshift tail is enabled,
the correction beyond the last tabulated node
takes the form

.. math::

    k(z)
    =
    k(z_{\max})
    +
    s_{\mathrm{tail}}(z-z_{\max}).

The tail is constructed separately from the
interpolator within the original tabulated domain.

Consequently, extending the high-redshift tail
does not modify the interpolated correction
inside that original domain.

Extrapolated corrections should be treated with
particular caution when spectral features enter
or leave a photometric response.

The behavior outside the supported domain depends
on the interpolation method, tail configuration,
and extrapolation settings.

A finite extrapolated correction is not evidence
that the underlying physical model remains valid.


Precomputed correction grids
----------------------------

Repeated spectral template fitting and response
integration can be expensive in applications
that require many photometric correction evaluations.

LFKit supports precomputed k-correction grids
organized by spectral anchor, photometric response,
and redshift.

The correction grid can be represented as

.. math::

    k_{abi}=k_{ab}(z_i),

where :math:`a` indexes spectral anchors,
:math:`b` indexes photometric responses, and
:math:`i` indexes redshift nodes.

Each anchor-response combination defines a
one-dimensional redshift-dependent correction.

For anchored grids, the stored correction is

.. math::

    k_{ab}^{\mathrm{anchored}}(z_i)
    =
    k_{ab}^{\mathrm{raw}}(z_i)
    -
    k_{ab}^{\mathrm{raw}}(0).

The zero-redshift reference is evaluated
independently of the requested redshift grid.

The grid representation allows correction
interpolators to be constructed without repeating
the original spectral template fitting.


Packaged spectral anchors
^^^^^^^^^^^^^^^^^^^^^^^^^

LFKit includes precomputed grids for selected
Bessell, DECam, SDSS, and Subaru Suprime-Cam
photometric responses.

The packaged grids use three phenomenological
spectral anchors labeled E, Sbc, and Im.

These labels represent color-constrained spectral
mixtures constructed for the corresponding
photometric response set.

They should not be interpreted as unique physical
galaxy spectra or as identical spectral templates
across different response sets.

The grids contain k-corrections only.

They do not automatically include physical
luminosity evolution corrections.


Grid provenance and reuse
^^^^^^^^^^^^^^^^^^^^^^^^^

A precomputed correction grid depends on

* The spectral template basis and fitted coefficients.
* The photometric response curves.
* The photometric reference redshift.
* The spectral anchor constraints.
* The rest-frame band shift.
* The zero-redshift anchoring convention.
* The redshift sampling and backend configuration.

Changing any of these ingredients may require
recomputing the correction grid.

LFKit supports constructing, saving, loading,
and interpolating correction grid packages.

For executable examples, see
:doc:`../examples/kcorrect_grids`.


Scientific limitations
----------------------

Photometric corrections depend on the adopted
spectral and galaxy evolution models.

A deterministic correction curve does not
automatically describe uncertainty in galaxy
spectral properties, photometric calibration,
or stellar population evolution.

Such uncertainties can be propagated by
constructing corrections for different spectral
anchors, response curves, or evolutionary models.

LFKit provides the correction construction and
evaluation interfaces rather than a complete
statistical model of galaxy spectral uncertainty.
