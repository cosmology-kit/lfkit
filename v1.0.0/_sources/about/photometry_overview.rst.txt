.. |lfkitlogo| image:: /_static/logos/lfkit_logo.png
   :alt: LFKit logo black
   :width: 50px

|lfkitlogo| Photometry Overview
===============================

Photometric quantities connect the intrinsic properties of galaxies
to their observed brightness.

LFKit provides conversions between luminosity, absolute magnitude,
apparent magnitude, linear flux, and photometric inverse variance.

These conversions allow luminosity function models to be connected
to observed galaxy populations and survey magnitude limits.

For executable examples, see
:doc:`../examples/magnitudes_and_luminosities`.

For the underlying population models and their applications, see
:doc:`luminosity_functions_overview`,
:doc:`conditional_lf_overview`, and
:doc:`population_statistics_overview`.


Luminosity and magnitude
------------------------

Bolometric luminosity :math:`L` is the total energy emitted by a galaxy
per unit time, integrated over all wavelengths.
Bolometric flux :math:`F` is the corresponding energy received by an
observer per unit area and per unit time. The two are related by the luminosity distance :math:`d_L`:

.. math::

   F = \frac{L}{4\pi d_L^2}.

This is why luminosity is not directly observed. It is inferred from the
measured flux once a distance has been specified.

In photometric applications, luminosities and fluxes are often defined
within specific wavelength bands rather than integrated over the
entire spectrum. The conversion between observed-frame flux and
rest-frame luminosity must then account for the redshifted spectrum
and the photometric bandpass.

Astronomy often uses magnitudes instead of luminosities. Apparent magnitude
:math:`m` describes how bright an object appears to the observer. Absolute
magnitude :math:`M` describes the intrinsic brightness of the object, defined as
the apparent magnitude it would have at a distance of 10 pc,
in the specified rest-frame photometric band.

By convention, more negative magnitudes are brighter. A galaxy with
:math:`M=-22` is brighter than a galaxy with :math:`M=-18`.

Luminosity and absolute magnitude are related logarithmically. Relative to a
reference luminosity :math:`L_0`, the absolute magnitude can be written as

.. math::

   M = M_0 - 2.5 \log_{10}\left(\frac{L}{L_0}\right),

or equivalently,

.. math::

   \frac{L}{L_0}
   =
   10^{-0.4(M - M_0)}.

Here :math:`M_0` is the magnitude corresponding to the reference luminosity
:math:`L_0`. Both luminosities must use the same photometric band,
magnitude system, and luminosity convention.

This relation is why brighter objects have smaller, more negative
magnitudes.

When luminosity is expressed in solar units, the reference luminosity
and magnitude can be chosen as the solar luminosity and absolute
magnitude in the corresponding photometric band:

.. math::

   \frac{L}{L_{\odot,b}}
   =
   10^{-0.4(M_b-M_{\odot,b})},

where :math:`b` denotes the photometric band.

The conversion between apparent and absolute magnitude can be written as

.. math::

   M = m - \mu(z) - k(z) - e(z),

where:

- :math:`M` is the rest-frame absolute magnitude at the reference
  epoch when an evolution correction is applied,
- :math:`m` is apparent magnitude,
- :math:`\mu(z)` is the distance modulus,
- :math:`k(z)` is the k-correction,
- :math:`e(z)` is the signed evolution correction,
- :math:`z` is redshift.

The distance modulus encodes the effect of distance. The k-correction accounts
for observing a redshifted galaxy spectrum through a fixed bandpass. The
evolution correction accounts for intrinsic luminosity evolution of the galaxy
population.

LFKit uses signed evolution corrections:

.. math::

   e(z) = M_{\rm evolved}(z) - M_{\rm ref}.

Negative values describe intrinsic brightening relative to the reference
epoch, while positive values describe intrinsic fading.
When no evolution correction is applied, the conversion returns the
rest-frame absolute magnitude at the observed epoch.

For further details, see :doc:`corrections_overview`.


Distance modulus and cosmological conventions
---------------------------------------------

Following the cosmological distance conventions described by
:cite:t:`hogg1999`, the distance modulus for a luminosity distance
expressed in Mpc is

.. math::

   \mu(z) =
   25 + 5\log_{10}
   \left(\frac{d_L(z)}{\mathrm{Mpc}}\right).

Some luminosity function measurements use a convention in which
the distance is rescaled by the dimensionless Hubble parameter

.. math::

   h =
   \frac{H_0}{100\,\mathrm{km}\,\mathrm{s}^{-1}\,\mathrm{Mpc}^{-1}},

where :math:`H_0` is the present-day Hubble parameter.

In this convention,

.. math::

   \mu_h(z) =
   25 + 5\log_{10}
   \left(\frac{h d_L(z)}{\mathrm{Mpc}}\right)
   =
   \mu(z) + 5\log_{10}(h).

The corresponding absolute magnitude is

.. math::

   M_h = M - 5\log_{10}(h).

LFKit supports both conventions through the optional ``h`` argument
in its magnitude conversion functions, apparent-magnitude luminosity
function models, catalog completeness utilities, magnitude-window
integrals, and redshift-density calculations.

The default ``h=None`` uses physical absolute magnitudes, as does
``h=1.0``. An explicit positive value of ``h`` selects the corresponding
Hubble-scaled magnitude convention.

The luminosity function parameters and absolute magnitude bounds must
be expressed in the same convention. Magnitude rescaling does not
automatically change luminosity units, luminosity function normalizations,
or number density units.

The conversions accept either a cosmology object and redshift or
a directly supplied luminosity distance. Both interfaces use the
same photometric conventions.

At zero luminosity distance, the distance modulus approaches
negative infinity. For finite magnitudes and corrections, the
apparent-to-absolute conversion therefore returns positive infinity,
while the absolute-to-apparent conversion returns negative infinity.

Negative and non-finite luminosity distances are rejected.
Higher-level luminosity function integrations may impose stricter
requirements on their distance and magnitude inputs.


AB magnitudes and fluxes
------------------------

The AB magnitude system described by :cite:t:`oke1983` is defined
using flux density per unit frequency. Its magnitude zero point
corresponds to a flux density of approximately
:math:`3631\,\mathrm{Jy}`.

The flux density can be expressed in maggies, a linear flux unit
normalized such that an AB magnitude of zero corresponds to one
maggie:

.. math::

   f =
   \frac{f_\nu}{f_{\nu,0}},

where :math:`f_{\nu,0}\simeq3631\,\mathrm{Jy}` and
:math:`f` is the numerical flux in maggies.

For broadband photometry, :math:`f_\nu` represents the effective
flux density associated with the photometric bandpass.

The conversion is

.. math::

   f = 10^{-0.4m_{\mathrm{AB}}},

with inverse

.. math::

   m_{\mathrm{AB}} = -2.5\log_{10}(f).

For numerical purposes, the inverse conversion applies a configurable
positive flux floor. Fluxes below this floor, including zero and
negative measurements, map to the corresponding limiting magnitude.
This is a numerical convention rather than a physical magnitude
measurement for a non-positive flux.

Magnitude uncertainties can be propagated into flux uncertainties
using a first-order approximation:

.. math::

   \sigma_f =
   0.4\ln(10)\,f\,\sigma_m.

The corresponding inverse variance is

.. math::

   \mathrm{ivar}_f =
   \frac{1}{\sigma_f^2}.

The inverse variance can equivalently be expressed as

.. math::

   \mathrm{ivar}_f =
   \frac{10^{0.8m_{\mathrm{AB}}}}
   {(0.4\ln 10)^2\sigma_m^2}.

Non-finite magnitudes and non-positive or non-finite magnitude
uncertainties receive zero inverse variance. Inverse variances
outside the representable floating-point range are also masked.

A zero inverse variance indicates that a measurement receives no
statistical weight. It does not imply zero measured flux.

This propagation assumes small magnitude uncertainties and does
not account for covariance between photometric bands.


Photometric colors
------------------

A photometric color is the difference between magnitudes
measured in two photometric bands,

.. math::

    C_{ab}=m_a-m_b.

For AB magnitudes, the corresponding ratio of flux densities
expressed in maggies is

.. math::

    \frac{f_a}{f_b}
    =
    10^{-0.4C_{ab}}.

A positive color therefore indicates a smaller flux density
in band :math:`a` than in band :math:`b`.

Colors constrain the relative spectral energy distribution
rather than its overall normalization.

Adding the same magnitude offset to both bands leaves
the color unchanged.

For correlated magnitude measurements, the color variance is

.. math::

    \sigma_{C_{ab}}^2
    =
    \sigma_{m_a}^2+\sigma_{m_b}^2
    -
    2\operatorname{Cov}(m_a,m_b).

For independent measurements, the covariance term vanishes.

The color variance relation is a general photometric identity
rather than a separate LFKit uncertainty propagation interface.

Colors are particularly useful for constraining spectral
template mixtures and constructing k-corrections.

For further details, see :doc:`corrections_overview`.


Magnitude differences and luminosity ratios
-------------------------------------------

For two luminosities expressed in the same photometric
system and reference convention,

.. math::

    \Delta M
    =
    M_2-M_1
    =
    -2.5\log_{10}\left(\frac{L_2}{L_1}\right).

Equivalently,

.. math::

    \frac{L_2}{L_1}
    =
    10^{-0.4\Delta M}.

An increase in luminosity corresponds to a decrease in
absolute magnitude.

A luminosity ratio of two corresponds to a magnitude
difference of approximately -0.753 magnitudes.

These relations are independent of the overall luminosity
normalization, provided both quantities use the same
photometric convention.

They are useful for defining relative luminosity scales,
luminosity evolution, and characteristic magnitudes of
different galaxy populations.


Photometric selection boundaries
--------------------------------

An apparent magnitude threshold defines a redshift-dependent
absolute magnitude threshold,

.. math::

    M_{\mathrm{lim}}(z)
    =
    m_{\mathrm{lim}}-\mu(z)-k(z)-e(z).

For a faint apparent magnitude limit, galaxies satisfying
:math:`m\leq m_{\mathrm{lim}}` are selected.

At fixed redshift and for fixed photometric corrections, the
corresponding absolute magnitude selection is

.. math::

   M \leq M_{\mathrm{lim}}(z).

The selected population therefore lies on the brighter side of
the absolute magnitude threshold.

A fixed apparent magnitude threshold generally selects
progressively brighter intrinsic galaxy populations as
the luminosity distance increases.

The exact selection boundary also depends on the spectral
and evolutionary properties of the population.

Different galaxy populations can therefore have different
absolute magnitude thresholds even when observed using
the same apparent magnitude limit.

The conversion of these boundaries into galaxy number
densities, selection fractions, catalog completeness,
and redshift distributions is described in
:doc:`population_statistics_overview`.


Consistency of photometric and population models
------------------------------------------------

Photometric conversions and luminosity function models
must use consistent conventions for

* Photometric bands and magnitude systems.
* Reference luminosities and magnitude zero points.
* Rest-frame and observed-frame quantities.
* Physical or Hubble-scaled magnitudes.
* Reference epochs and luminosity evolution.

In particular, an evolution correction should not duplicate
luminosity evolution already included in the luminosity
function parameters.

The evolution correction changes the mapping between
apparent magnitude and the reference absolute magnitude.

The luminosity function describes the abundance of galaxies
in the adopted absolute magnitude convention.

These two ingredients must be defined consistently.

For further discussion, see :doc:`corrections_overview`
and :doc:`population_statistics_overview`.
