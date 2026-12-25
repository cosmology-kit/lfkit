.. |lfkitlogo| image:: /_static/logos/lfkit_logo-icon.png
   :alt: LFKit logo
   :width: 50px

|lfkitlogo| Population statistics and selection
===============================================

Luminosity functions provide a common mathematical framework
for predicting galaxy abundances, luminosity densities,
population fractions, catalog completeness, and redshift
distributions.

These quantities are obtained by integrating luminosity
functions over physically motivated magnitude intervals,
optionally including selection probabilities or other weights.

The underlying luminosity function models are described in
:doc:`luminosity_functions_overview`.


Integrated number density
-------------------------

Let :math:`\Phi_M(M,z)` denote the galaxy luminosity function
per unit absolute magnitude.

The comoving number density within a finite magnitude interval is

.. math::

    n_{\mathrm{gal}}(z)
    =
    \int_{M_{\mathrm{bright}}(z)}^{M_{\mathrm{faint}}(z)}
    \Phi_M(M,z)\,\mathrm{d}M.

For a luminosity function expressed in units of
:math:`\mathrm{Mpc}^{-3}\,\mathrm{mag}^{-1}`,
the integrated number density has units of
:math:`\mathrm{Mpc}^{-3}`.

The volume convention is inherited from the luminosity function.

LFKit does not automatically convert between physical and
Hubble-scaled volume units.

The magnitude boundaries may be constant or redshift dependent.

Because smaller absolute magnitudes correspond to brighter
galaxies, a nonempty magnitude interval satisfies

.. math::

    M_{\mathrm{bright}} < M_{\mathrm{faint}}.

The generic number-density integration interface returns zero
for empty or reversed intervals.

The corresponding interface is
:func:`lfkit.lf.integrated_number_density`.


General weighted integrals
--------------------------

A magnitude-dependent observable or statistical weight can
be incorporated through

.. math::

    I_w(z)
    =
    \int_{M_{\mathrm{bright}}}^{M_{\mathrm{faint}}}
    w(M,z)\Phi_M(M,z)\,\mathrm{d}M.

The weight may depend on absolute magnitude, redshift,
or both.

Examples include relative luminosity, selection probability,
galaxy properties, and statistical weights.

The units of the weighted integral are determined by the
units of the luminosity function and the weight.

For a constant weight,

.. math::

    w(M,z)=w_0,

the weighted integral reduces to

.. math::

    I_w(z)=w_0n_{\mathrm{gal}}(z).

The general weighting interface accepts finite positive,
negative, and zero weights.

Consequently, a general weighted integral need not represent
a physical number density or probability.

The corresponding interface is
:func:`lfkit.lf.lf_weighted_integral`.


LF-weighted averages
~~~~~~~~~~~~~~~~~~~~

Normalizing a weighted integral by the integrated number density gives

.. math::

   \langle w\rangle_\phi(z)
   =
   \frac{I_w(z)}{n_{\mathrm{gal}}(z)}.

The function :func:`lfkit.lf.lf_weighted_average` computes this
quantity for arbitrary finite signed weights, returning zero
where the integrated number density is zero.

Mean luminosity is a special case of this weighted average.


Linearity of population integrals
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

For a composite luminosity function,

.. math::

    \Phi_M(M,z)
    =
    \sum_i\Phi_{M,i}(M,z),

integration is linear,

.. math::

    I_w(z)
    =
    \sum_i
    \int
    w(M,z)\Phi_{M,i}(M,z)\,\mathrm{d}M.

If different populations have different weights, the total
weighted statistic instead becomes

.. math::

    I_{\mathrm{tot}}(z)
    =
    \sum_i
    \int
    w_i(M,z)\Phi_{M,i}(M,z)\,\mathrm{d}M.

This distinction is important when galaxy populations have
different selection probabilities, luminosity-dependent
properties, or photometric corrections.


Luminosity density
------------------

The luminosity associated with an absolute magnitude is
defined relative to a reference luminosity,

.. math::

    \ell(M)
    \equiv
    \frac{L(M)}{L_{\mathrm{ref}}}
    =
    10^{-0.4(M-M_{\mathrm{ref}})}.

The reference magnitude determines the reference luminosity
used to express the dimensionless luminosity ratio.

The reference magnitude and galaxy magnitudes must use
the same photometric band, magnitude system, and Hubble
scaling convention.

The relative luminosity density is

.. math::

    j_{\mathrm{rel}}(z)
    =
    \int_{M_{\mathrm{bright}}}^{M_{\mathrm{faint}}}
    \ell(M)\Phi_M(M,z)\,\mathrm{d}M.

The corresponding physical luminosity density is

.. math::

    j_L(z)=L_{\mathrm{ref}}j_{\mathrm{rel}}(z).

For example, choosing the solar absolute magnitude in the
appropriate photometric band as the reference magnitude
gives luminosities in solar luminosity units, provided the
magnitude and luminosity conventions are consistent.

The default reference magnitude of zero does not automatically
correspond to a solar luminosity unit.

The relevant interfaces are

* :func:`lfkit.lf.luminosity_weight`
* :func:`lfkit.lf.integrated_luminosity_density`


Mean luminosity
~~~~~~~~~~~~~~~

The number-weighted mean relative luminosity is

.. math::

    \langle\ell\rangle(z)
    =
    \frac{
        \displaystyle\int
        \ell(M)\Phi_M(M,z)\,\mathrm{d}M
    }{
        \displaystyle\int
        \Phi_M(M,z)\,\mathrm{d}M
    }.

Equivalently,

.. math::

    \langle\ell\rangle(z)
    =
    \frac{j_{\mathrm{rel}}(z)}{n_{\mathrm{gal}}(z)}.

The physical mean luminosity is obtained by multiplying
the result by the reference luminosity.

LFKit returns zero wherever the integrated number density
is zero.

This is a numerical convention for an undefined population
mean rather than a physical statement about galaxy luminosity.

The corresponding interface is
:func:`lfkit.lf.mean_luminosity`.


General luminosity moments
~~~~~~~~~~~~~~~~~~~~~~~~~~

Higher-order luminosity moments can be expressed as

.. math::

    J_k(z)
    =
    \int
    \ell(M)^k\Phi_M(M,z)\,\mathrm{d}M.

The zeroth moment is the number density,

.. math::

    J_0(z)=n_{\mathrm{gal}}(z),

while the first moment is the relative luminosity density,

.. math::

    J_1(z)=j_{\mathrm{rel}}(z).

For a population with finite and positive number density,
and provided the corresponding luminosity moment exists,
the normalized moments are

.. math::

    \langle\ell^k\rangle(z)
    =
    \frac{J_k(z)}{J_0(z)}.

Provided the first and second luminosity moments are finite,
the luminosity variance is

.. math::

    \operatorname{Var}(\ell)
    =
    \frac{J_2}{J_0}
    -
    \left(\frac{J_1}{J_0}\right)^2.

These are general theoretical weighted-integral identities.

LFKit provides the generic weighting interface rather than
separate specialized functions for every moment.


Sensitivity to faint galaxies
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

For a Schechter luminosity function, the faint-end behavior
in luminosity space is

.. math::

    \Phi_L(L)\propto L^\alpha.

The faint-end contribution to the moment of order
:math:`k` scales as

.. math::

    J_k
    \propto
    \int_0^{L_{\max}}L^{\alpha+k}\,\mathrm{d}L.

This integral converges at zero luminosity only when

.. math::

    \alpha+k+1>0.

The unrestricted number density therefore requires

.. math::

    \alpha>-1,

whereas the unrestricted luminosity density requires

.. math::

    \alpha>-2.

A galaxy population may have a finite total luminosity density
while its extrapolated total number density diverges.

Finite magnitude boundaries are consequently an important
part of the physical population definition.

For the standard Schechter luminosity function
introduced by :cite:t:`schechter1976`, the unrestricted
relative luminosity moment has the analytical expression

.. math::

    J_k(z)
    =
    \phi_\star(z)
    \left(\frac{L_\star(z)}{L_{\mathrm{ref}}}\right)^k
    \Gamma(\alpha(z)+k+1),

provided :math:`\alpha(z)+k+1>0`.

The unrestricted number density is therefore

.. math::

    n_{\mathrm{gal}}(z)
    =
    \phi_\star(z)\Gamma(\alpha(z)+1),

while the physical luminosity density is

.. math::

    j_L(z)
    =
    \phi_\star(z)L_\star(z)\Gamma(\alpha(z)+2).

These analytical results provide reference limits for
numerically integrated luminosity functions.


Population fractions
--------------------

Suppose a luminosity function describes a selected galaxy
population and another describes the total population.

Their integrated number densities over a common magnitude
interval are

.. math::

    n_{\mathrm{pop}}(z)
    =
    \int
    \Phi_{\mathrm{pop},M}(M,z)\,\mathrm{d}M,

and

.. math::

    n_{\mathrm{tot}}(z)
    =
    \int
    \Phi_{\mathrm{tot},M}(M,z)\,\mathrm{d}M.

The population fraction is

.. math::

    f_{\mathrm{pop}}(z)
    =
    \frac{n_{\mathrm{pop}}(z)}{n_{\mathrm{tot}}(z)}.

The complementary population fraction is

.. math::

    f_{\mathrm{comp}}(z)
    =
    \frac{
        n_{\mathrm{tot}}(z)-n_{\mathrm{pop}}(z)
    }{n_{\mathrm{tot}}(z)}.

For positive total number density,

.. math::

    f_{\mathrm{comp}}(z)=1-f_{\mathrm{pop}}(z).

Both fractions return zero wherever the total number
density is zero.

A physically consistent population decomposition requires
the selected population to be a subset of the total population.

For luminosity functions defined using the same photometric
and population conventions, this requires

.. math::

    0\leq\Phi_{\mathrm{pop},M}(M,z)
    \leq\Phi_{\mathrm{tot},M}(M,z).

For a finite and positive total number density, the
corresponding population fraction satisfies

.. math::

    0\leq f_{\mathrm{pop}}(z)\leq1.

Independently calibrated luminosity functions need not
automatically satisfy this condition.

LFKit does not clip population fractions to the interval
between zero and one.

Fractions outside this interval may indicate inconsistent
population models or numerical integration errors.

The relevant interfaces are

* :func:`lfkit.lf.fraction`
* :func:`lfkit.lf.complement_fraction`


Red and blue galaxy populations
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

For a population partitioned into mutually exclusive red
and blue galaxy populations,

.. math::

    \Phi_{\mathrm{tot},M}
    =
    \Phi_{\mathrm{red},M}
    +
    \Phi_{\mathrm{blue},M}.

The corresponding number densities satisfy

.. math::

    n_{\mathrm{tot}}
    =
    n_{\mathrm{red}}+n_{\mathrm{blue}}.

The red and blue fractions are

.. math::

    f_{\mathrm{red}}
    =
    \frac{n_{\mathrm{red}}}
    {n_{\mathrm{red}}+n_{\mathrm{blue}}},

and

.. math::

    f_{\mathrm{blue}}
    =
    \frac{n_{\mathrm{blue}}}
    {n_{\mathrm{red}}+n_{\mathrm{blue}}}.

For a nonempty population,

.. math::

    f_{\mathrm{red}}+f_{\mathrm{blue}}=1.

The paired red and blue interface constructs the total
number density from the sum of the two supplied populations.

Alternatively, the individual red and blue fraction
interfaces accept an independently supplied total luminosity
function.

The individual blue fraction interface requires a blue
luminosity function, rather than inferring the blue population
from a red luminosity function.

The complementary fraction interface can be used when only
the red and total luminosity functions are available.

The relevant interfaces are

* :func:`lfkit.lf.red_fraction`
* :func:`lfkit.lf.blue_fraction`
* :func:`lfkit.lf.red_blue`
* :func:`lfkit.lf.population_densities`


Magnitude-dependent population composition
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Population fractions generally depend on the magnitude
interval used to define the sample.

For a threshold-selected population,

.. math::

    f_{\mathrm{pop}}(z;M_{\mathrm{lim}})
    =
    \frac{
        \displaystyle\int_{M_{\mathrm{bright}}}^{M_{\mathrm{lim}}}
        \Phi_{\mathrm{pop},M}(M,z)\,\mathrm{d}M
    }{
        \displaystyle\int_{M_{\mathrm{bright}}}^{M_{\mathrm{lim}}}
        \Phi_{\mathrm{tot},M}(M,z)\,\mathrm{d}M
    }.

Different luminosity function shapes can produce a
redshift-dependent observed population fraction even when
the underlying luminosity functions do not evolve.

This occurs because an apparent magnitude selection generally
corresponds to a redshift-dependent absolute magnitude interval.

Observed changes in population composition therefore need
not arise exclusively from physical galaxy evolution.


Magnitude-window selection
--------------------------

A magnitude selection fraction describes the fraction of
a single luminosity function contained within a selected
magnitude interval.

Let the reference interval be

.. math::

    [M_{\mathrm{tot,b}},M_{\mathrm{tot,f}}],

and the selected interval be

.. math::

    [M_{\mathrm{sel,b}},M_{\mathrm{sel,f}}].

The selection fraction is

.. math::

    f_{\mathrm{sel}}(z)
    =
    \frac{
        \displaystyle
        \int_{M_{\mathrm{sel,b}}}^{M_{\mathrm{sel,f}}}
        \Phi_M(M,z)\,\mathrm{d}M
    }{
        \displaystyle
        \int_{M_{\mathrm{tot,b}}}^{M_{\mathrm{tot,f}}}
        \Phi_M(M,z)\,\mathrm{d}M
    }.

Every nonempty selected interval must be contained within
its corresponding reference interval.

Empty selected intervals return zero.

A zero reference number density also produces a zero
selection fraction.

Unlike a population fraction, this statistic compares
different magnitude intervals of the same luminosity
function.

The corresponding interface is
:func:`lfkit.lf.selection_fraction`.


Cumulative number densities
~~~~~~~~~~~~~~~~~~~~~~~~~~~

The cumulative number density brighter than a threshold
within a finite reference interval is

.. math::

    n_{\mathrm{bright}}(z)
    =
    \int_{M_{\mathrm{bright}}}
         ^{\min(M_{\mathrm{thr}},M_{\mathrm{faint}})}
    \Phi_M(M,z)\,\mathrm{d}M.

The cumulative number density fainter than the threshold is

.. math::

    n_{\mathrm{faint}}(z)
    =
    \int_{\max(M_{\mathrm{thr}},M_{\mathrm{bright}})}
         ^{M_{\mathrm{faint}}}
    \Phi_M(M,z)\,\mathrm{d}M.

An interval whose upper boundary does not exceed its lower
boundary contributes zero.

These two populations partition the reference magnitude
interval.

Their exact integrals satisfy

.. math::

    n_{\mathrm{bright}}+n_{\mathrm{faint}}
    =
    n_{\mathrm{tot}}.

The corresponding cumulative selection fractions are

.. math::

    S_{\mathrm{bright}}(z)
    =
    \frac{n_{\mathrm{bright}}(z)}{n_{\mathrm{tot}}(z)},

and

.. math::

    S_{\mathrm{faint}}(z)
    =
    \frac{n_{\mathrm{faint}}(z)}{n_{\mathrm{tot}}(z)}.

For a finite and positive reference number density,
the complementary cumulative selection fractions satisfy

.. math::

    S_{\mathrm{bright}}(z)
    +
    S_{\mathrm{faint}}(z)
    =
    1.

The identity applies to the exact integrals. Numerical
integration over independently constructed magnitude grids
may introduce small differences.

The relevant interfaces are

* :func:`lfkit.lf.cumulative_number_density`
* :func:`lfkit.lf.cumulative_selection_function`


Probabilistic selection
-----------------------

A more general galaxy selection is described by a probability

.. math::

    0\leq S(M,z)\leq 1.

The expected selected luminosity function is

.. math::

    \Phi_{\mathrm{sel},M}(M,z)
    =
    S(M,z)\Phi_M(M,z).

The corresponding selected number density is

.. math::

    n_{\mathrm{sel}}(z)
    =
    \int
    S(M,z)\Phi_M(M,z)\,\mathrm{d}M.

For a nonnegative luminosity function,

.. math::

    0\leq n_{\mathrm{sel}}(z)\leq n_{\mathrm{tot}}(z).

The expected rejected number density is

.. math::

    n_{\mathrm{rej}}(z)
    =
    \int
    [1-S(M,z)]\Phi_M(M,z)\,\mathrm{d}M.

The exact selected and rejected integrals sum to the
total number density.

Unlike the generic weighted-integral interface, the
selection-weighted interface requires finite weights
between zero and one.

The corresponding interface is
:func:`lfkit.lf.selection_weighted_number_density`.


Sharp magnitude selection
~~~~~~~~~~~~~~~~~~~~~~~~~

An idealized magnitude-limited sample can be represented
by a step selection function,

.. math::

    S_{\mathrm{sharp}}(M,z)
    =
    \begin{cases}
    1, & M\leq M_{\mathrm{lim}}(z),\\
    0, & M>M_{\mathrm{lim}}(z).
    \end{cases}

Within a finite reference magnitude interval, integrating
this selection is equivalent to restricting the upper
magnitude boundary to

.. math::

    \min(M_{\mathrm{lim}}(z),M_{\mathrm{faint}}).

If the limiting magnitude is brighter than or equal to
the reference bright boundary, the selected number
density is zero.

The finite magnitude-window and cumulative integration
interfaces provide this sharp-selection behavior directly.


Smooth magnitude selection
~~~~~~~~~~~~~~~~~~~~~~~~~~

Realistic detection probabilities may decrease gradually
rather than discontinuously at a limiting magnitude.

LFKit provides a logistic selection model,

.. math::

    S_{\mathrm{smooth}}(M,x)
    =
    \frac{1}{
        1+\exp[(M-M_{\mathrm{lim}}(x))/w]
    },

where :math:`x` is an optional conditioning coordinate
and :math:`w>0` is the transition width in magnitudes.

The limiting magnitude satisfies

.. math::

    S_{\mathrm{smooth}}(M_{\mathrm{lim}},x)
    =
    \frac{1}{2}.

The magnitude derivative is

.. math::

    \frac{\partial S_{\mathrm{smooth}}}{\partial M}
    =
    -\frac{S_{\mathrm{smooth}}
    (1-S_{\mathrm{smooth}})}{w}.

At the midpoint,

.. math::

    \left.
    \frac{\partial S_{\mathrm{smooth}}}{\partial M}
    \right|_{M=M_{\mathrm{lim}}}
    =
    -\frac{1}{4w}.

The magnitude interval between selection probabilities
of 0.9 and 0.1 is

.. math::

    \Delta M_{90\rightarrow10}
    =
    2w\ln(9).

The default transition width of 0.35 magnitudes therefore
corresponds to a 90-to-10 percent transition spanning
approximately 1.54 magnitudes.

The transition width is not a Gaussian magnitude uncertainty.

As the width approaches zero, the logistic model approaches
a sharp magnitude selection away from the limiting magnitude.

The limiting magnitude may be numerical, callable, or
specified using a named parameter evolution model.

A callable or declarative limiting magnitude requires
a conditioning coordinate.

The corresponding interface is
:func:`lfkit.lf.smooth_magnitude_selection`.


Apparent magnitude selection
----------------------------

Galaxy catalogs are commonly selected using observed
apparent magnitudes rather than intrinsic absolute magnitudes.

The relation between apparent and absolute magnitude is

.. math::

    m=M+\mu(z)+k(z)+e(z),

where :math:`\mu` is the distance modulus, :math:`k`
is the k-correction, and :math:`e` is the evolution correction.

For physical absolute magnitudes,

.. math::

    \mu(z)
    =
    5\log_{10}
    \left(\frac{D_L(z)}{\mathrm{Mpc}}\right)+25.

An apparent magnitude limit therefore corresponds to

.. math::

    M_{\mathrm{lim}}(z)
    =
    m_{\mathrm{lim}}-\mu(z)-k(z)-e(z).

Even a constant apparent magnitude limit generally
produces a redshift-dependent absolute magnitude threshold.

The photometric conventions are described in
:doc:`photometry_overview` and :doc:`corrections_overview`.


Hubble-scaled magnitudes
~~~~~~~~~~~~~~~~~~~~~~~~

When the luminosity function is calibrated using

.. math::

    M_h=M-5\log_{10}h,

the corresponding distance modulus is

.. math::

    \mu_h(z)
    =
    5\log_{10}
    \left(\frac{hD_L(z)}{\mathrm{Mpc}}\right)+25.

The magnitude conversion becomes

.. math::

    M_h
    =
    m-\mu_h(z)-k(z)-e(z).

LFKit uses physical absolute magnitudes by default.

The Hubble-scaled convention must be requested explicitly
through the ``h`` parameter.

The luminosity function normalization and volume convention
must be handled consistently with the magnitude convention.

Changing the magnitude convention alone does not rescale
the luminosity function number density.


Mixed apparent and absolute magnitude windows
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A galaxy population may be defined using two absolute
magnitude limits, two apparent magnitude limits, or a
mixture of the two.

For example, an apparent faint limit and an absolute
bright limit define

.. math::

    n_{\mathrm{sel}}(z)
    =
    \int_{M_{\mathrm{bright}}}
         ^{m_{\mathrm{faint}}-\mu(z)-k(z)-e(z)}
    \Phi_M(M,z)\,\mathrm{d}M.

If both boundaries are apparent magnitudes, they are
converted independently into absolute magnitudes.

Exactly one absolute or apparent value must be supplied
for each boundary.

A positive luminosity distance is required whenever an
apparent magnitude boundary is used.

Distance and correction inputs may be numerical values,
arrays, or redshift-dependent callables.

The corresponding interface is
:func:`lfkit.lf.magnitude_window_number_density`.


Catalog completeness
--------------------

Catalog completeness describes the fraction of a reference
galaxy population observable under a specified catalog
selection.

Consider a finite reference magnitude interval,

.. math::

    [M_{\mathrm{bright}},M_{\mathrm{faint}}].

For a catalog with a sharp apparent faint magnitude limit,
the observable absolute magnitude interval is

.. math::

    [M_{\mathrm{bright}},
    \min(M_{\mathrm{lim}}(z),M_{\mathrm{faint}})].

The missing population occupies the complementary interval,

.. math::

    [\max(M_{\mathrm{lim}}(z),M_{\mathrm{bright}}),
    M_{\mathrm{faint}}].

Intervals with nonpositive width contribute zero.


Observed number density
~~~~~~~~~~~~~~~~~~~~~~~

The expected observed galaxy number density is

.. math::

    n_{\mathrm{obs}}(z)
    =
    \int_{M_{\mathrm{bright}}}
         ^{\min(M_{\mathrm{lim}}(z),M_{\mathrm{faint}})}
    \Phi_M(M,z)\,\mathrm{d}M.


Missing number density
~~~~~~~~~~~~~~~~~~~~~~

The expected missing galaxy number density is

.. math::

    n_{\mathrm{miss}}(z)
    =
    \int_{\max(M_{\mathrm{lim}}(z),M_{\mathrm{bright}})}
         ^{M_{\mathrm{faint}}}
    \Phi_M(M,z)\,\mathrm{d}M.

The exact integrals satisfy

.. math::

    n_{\mathrm{obs}}(z)+n_{\mathrm{miss}}(z)
    =
    n_{\mathrm{tot}}(z).

LFKit evaluates the observed and missing integrals
numerically over their respective magnitude intervals.


Completeness and missing fractions
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The catalog completeness fraction is

.. math::

    f_{\mathrm{obs}}(z)
    =
    \frac{n_{\mathrm{obs}}(z)}
    {n_{\mathrm{obs}}(z)+n_{\mathrm{miss}}(z)}.

The out-of-catalog fraction is

.. math::

    f_{\mathrm{miss}}(z)
    =
    \frac{n_{\mathrm{miss}}(z)}
    {n_{\mathrm{obs}}(z)+n_{\mathrm{miss}}(z)}.

For a positive total number density,

.. math::

    f_{\mathrm{obs}}(z)+f_{\mathrm{miss}}(z)=1.

Both fractions return zero wherever the combined number
density is zero.

The denominator used by these interfaces is the sum of
the separately integrated observed and missing populations.

It is not an independently evaluated integral over the
full reference magnitude interval.


Limiting cases
~~~~~~~~~~~~~~

If the catalog limiting magnitude is fainter than the
reference faint boundary,

.. math::

    M_{\mathrm{lim}}(z)\geq M_{\mathrm{faint}},

the entire reference population is observable.

For a nonempty population,

.. math::

    f_{\mathrm{obs}}=1,
    \qquad
    f_{\mathrm{miss}}=0.

If the limiting magnitude is brighter than the reference
bright boundary,

.. math::

    M_{\mathrm{lim}}(z)\leq M_{\mathrm{bright}},

the reference population is entirely missing.

For a nonempty population,

.. math::

    f_{\mathrm{obs}}=0,
    \qquad
    f_{\mathrm{miss}}=1.


Interpretation of catalog completeness
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Catalog completeness is defined relative to the supplied
luminosity function and finite reference magnitude interval.

It is not an absolute fraction of all galaxies in the
Universe.

In particular, changing the reference faint magnitude
boundary can substantially change the inferred completeness
when the luminosity function has a steep faint-end slope.

The completeness model implemented here describes missing
galaxies implied by a sharp apparent magnitude limit.

It does not automatically include angular masks, blending,
surface-brightness selection, spectroscopic failures, or
other observational selection effects.

More general selection probabilities can be incorporated
through the selection-weighted integration interface.

Magnitude-limited catalog completeness calculations are
relevant to galaxy population modeling, survey selection
studies, cosmological forecasting, and galaxy-catalog
priors in gravitational-wave cosmology.

The relevant interfaces are

* :func:`lfkit.lf.absolute_magnitude_limit`
* :func:`lfkit.lf.observed_number_density`
* :func:`lfkit.lf.missing_number_density`
* :func:`lfkit.lf.catalog_fraction`
* :func:`lfkit.lf.out_of_catalog_fraction`

These interfaces accept an Astropy or PyCCL cosmology
object and numerical photometric correction values.


Luminosity-function-derived redshift distributions
--------------------------------------------------

A luminosity function describes the abundance of galaxies
as a function of intrinsic luminosity and redshift.

Combined with a magnitude selection and a cosmological
volume element, it can be used to predict the redshift
distribution of an observed galaxy sample.


LF-integrated number density
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

For a magnitude-limited sample, the LF-integrated number
density is

.. math::

    n_{\mathrm{LF}}(z)
    =
    \int_{M_{\mathrm{bright}}}^{M_{\mathrm{lim}}(z)}
    \Phi_M(M,z)\,\mathrm{d}M,

where

.. math::

    M_{\mathrm{lim}}(z)
    =
    m_{\mathrm{lim}}-\mu(z)-k(z)-e(z).

This quantity is a comoving number density rather than
a galaxy count per unit redshift.

Its redshift dependence arises from the evolution of
the luminosity function and the changing observable
magnitude interval.

Unlike the catalog completeness interfaces, this
calculation does not impose a separate reference faint
absolute magnitude boundary.

The corresponding interface is
:func:`lfkit.lf.lf_integrated_number_density`.


Cosmological volume weighting
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The expected galaxy count in a comoving volume element is

.. math::

    \mathrm{d}N
    =
    n_{\mathrm{LF}}(z)\,\mathrm{d}V_{\mathrm{c}}.

For a survey covering a solid angle :math:`\Omega_{\mathrm{s}}`,

.. math::

    \frac{\mathrm{d}N}{\mathrm{d}z}
    =
    \Omega_{\mathrm{s}}
    \frac{\mathrm{d}V_{\mathrm{c}}}
         {\mathrm{d}z\,\mathrm{d}\Omega}
    n_{\mathrm{LF}}(z).

Following :cite:t:`hogg1999`, the differential comoving
volume per unit solid angle is

.. math::

    \frac{\mathrm{d}V_{\mathrm{c}}}
         {\mathrm{d}z\,\mathrm{d}\Omega}
    =
    \frac{cD_M^2(z)}{H(z)},

where :math:`D_M` is the transverse comoving distance.

Equivalently, for a survey covering a fraction
:math:`f_{\mathrm{sky}}` of the full sky,

.. math::

    \frac{\mathrm{d}N}{\mathrm{d}z}
    =
    4\pi f_{\mathrm{sky}}
    \frac{cD_M^2(z)}{H(z)}
    n_{\mathrm{LF}}(z).

The cosmological distance and volume conventions are
described in :doc:`cosmology_overview`.


General redshift weighting
~~~~~~~~~~~~~~~~~~~~~~~~~~

LFKit generalizes the volume-weighted redshift distribution
to an arbitrary nonnegative redshift weight,

.. math::

    q(z)=W(z)n_{\mathrm{LF}}(z).

The weight may represent a cosmological volume element,
a redshift-dependent survey factor, or a combination
of such quantities.

Its numerical values must be finite and nonnegative.

The physical interpretation and units of the unnormalized
result depend on the supplied weight.

Only when the weight represents the appropriate survey
volume per unit redshift does the result directly
represent expected galaxy counts per unit redshift.

The corresponding interface is
:func:`lfkit.lf.lf_weighted_redshift_density`.


Normalized redshift distributions
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

For a nonnegative weighted redshift distribution with
finite and positive integrated abundance, a normalized
redshift probability density is obtained from

.. math::

    p(z)
    =
    \frac{q(z)}
    {\displaystyle\int_{z_{\min}}^{z_{\max}}
    q(z')\,\mathrm{d}z'}.

By construction,

.. math::

    \int_{z_{\min}}^{z_{\max}}
    p(z)\,\mathrm{d}z=1.

Normalization removes the overall abundance information
and retains the shape of the redshift distribution.

For a constant positive factor :math:`A`,

.. math::

    \frac{Aq(z)}{\int Aq(z')\,\mathrm{d}z'}
    =
    p(z).

Consequently, a constant survey area or a common
multiplicative luminosity function normalization cancels
from the normalized distribution.

A redshift-dependent multiplicative factor generally
changes the distribution shape.

The normalization applies only to the supplied redshift
interval.

It does not account for galaxies outside that interval.

The predicted distribution is expressed in terms of the
redshift coordinate used to evaluate the luminosity function
and cosmological volume element.

A photometric redshift distribution generally requires an
additional observational redshift error model.

LFKit normalizes the weighted distribution by default.

Setting ``normalize=False`` retains the original
weighted abundance information.


Number density, counts and probability density
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The following quantities have distinct physical meanings.

.. list-table::
   :header-rows: 1
   :widths: 25 40 35

   * - Quantity
     - Interpretation
     - Typical units
   * - :math:`\Phi_M(M,z)`
     - Differential luminosity function
     - :math:`\mathrm{Mpc}^{-3}\,\mathrm{mag}^{-1}`
   * - :math:`n_{\mathrm{LF}}(z)`
     - Selected comoving number density
     - :math:`\mathrm{Mpc}^{-3}`
   * - :math:`\mathrm{d}N/\mathrm{d}z`
     - Expected galaxy counts per redshift
     - Galaxies per unit redshift
   * - :math:`p(z)`
     - Normalized redshift probability density
     - Probability per unit redshift

The notation :math:`n(z)` is commonly used for several
of these quantities in cosmology.

Their normalization and physical units must therefore
be stated explicitly.


Population-dependent redshift distributions
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

For several mutually exclusive galaxy populations, the total
unnormalized redshift distribution is

.. math::

    q_{\mathrm{tot}}(z)
    =
    \sum_i q_i(z).

Each population may have a different luminosity function
and different photometric corrections.

For a common survey volume element,

.. math::

    q_i(z)
    =
    \frac{\mathrm{d}V_{\mathrm{c}}}{\mathrm{d}z}
    \int_{M_{\mathrm{bright},i}}^{M_{\mathrm{lim},i}(z)}
    \Phi_{M,i}(M,z)\,\mathrm{d}M.

Population-dependent photometric corrections produce
population-dependent limiting absolute magnitudes.

For example,

.. math::

    M_{\mathrm{lim},i}(z)
    =
    m_{\mathrm{lim}}-\mu(z)-k_i(z)-e_i(z).

If each population is normalized independently,

.. math::

    p_i(z)=\frac{q_i(z)}{N_i},

where

.. math::

    N_i=\int q_i(z)\,\mathrm{d}z,

the normalized total distribution is

.. math::

    p_{\mathrm{tot}}(z)
    =
    \frac{\sum_i N_i p_i(z)}{\sum_i N_i}.

Individually normalized population distributions must
therefore be combined using their relative abundances.

An equally weighted average of independently normalized
population distributions gives equal weight to populations
regardless of their actual galaxy counts.

Such an average represents the combined population only
when the individual populations have equal integrated
abundances.


Sensitivity to the magnitude limit
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Consider the integrated number density

.. math::

    n_{\mathrm{LF}}(z)
    =
    \int_{M_{\mathrm{bright}}}^{M_{\mathrm{lim}}(z)}
    \Phi_M(M,z)\,\mathrm{d}M.

For a nonempty interval and a continuous luminosity
function at the upper boundary, the sensitivity to
the limiting magnitude is

.. math::

    \frac{\partial n_{\mathrm{LF}}}
         {\partial M_{\mathrm{lim}}}
    =
    \Phi_M(M_{\mathrm{lim}},z).

At fixed redshift, cosmology, and photometric corrections,

.. math::

    \frac{\partial M_{\mathrm{lim}}}
         {\partial m_{\mathrm{lim}}}=1,

the apparent magnitude depth sensitivity is

.. math::

    \frac{\partial n_{\mathrm{LF}}}
         {\partial m_{\mathrm{lim}}}
    =
    \Phi_M(M_{\mathrm{lim}},z).

At fixed luminosity function, distance modulus, apparent
magnitude limit, and bright absolute magnitude boundary,

.. math::

    \frac{\partial n_{\mathrm{LF}}}{\partial k}
    =
    \frac{\partial n_{\mathrm{LF}}}{\partial e}
    =
    -\Phi_M(M_{\mathrm{lim}},z).

These relations show how photometric corrections
and survey depth propagate into predicted galaxy
abundances.

They apply locally away from empty intervals,
clipped boundaries, and discontinuities.

They are theoretical sensitivity relations rather
than separate derivative interfaces implemented
by LFKit.


Redshift evolution of the selected population
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

For a redshift-dependent luminosity function and
redshift-dependent magnitude boundaries,

.. math::

    n(z)
    =
    \int_{a(z)}^{b(z)}
    \Phi_M(M,z)\,\mathrm{d}M.

For a nonempty magnitude interval, differentiable integration
boundaries, and a sufficiently regular luminosity function,
Leibniz's integral rule gives

.. math::

    \frac{\mathrm{d}n}{\mathrm{d}z}
    =
    \int_{a(z)}^{b(z)}
    \frac{\partial\Phi_M(M,z)}{\partial z}
    \,\mathrm{d}M
    +
    \Phi_M(b(z),z)\frac{\mathrm{d}b}{\mathrm{d}z}
    -
    \Phi_M(a(z),z)\frac{\mathrm{d}a}{\mathrm{d}z}.

The first contribution describes intrinsic evolution
of the luminosity function.

The remaining contributions describe changes in the
magnitude-selection boundaries.

For a fixed bright boundary and an apparent faint limit,

.. math::

    \frac{\mathrm{d}M_{\mathrm{lim}}}{\mathrm{d}z}
    =
    -\frac{\mathrm{d}\mu}{\mathrm{d}z}
    -\frac{\mathrm{d}k}{\mathrm{d}z}
    -\frac{\mathrm{d}e}{\mathrm{d}z},

assuming the apparent magnitude limit is constant.

For a volume-weighted redshift distribution, define

.. math::

    q(z)=V'(z)n(z),

where

.. math::

    V'(z)=\frac{\mathrm{d}V_{\mathrm{c}}}{\mathrm{d}z}.

Its redshift derivative is

.. math::

    \frac{\mathrm{d}q}{\mathrm{d}z}
    =
    V'(z)\frac{\mathrm{d}n}{\mathrm{d}z}
    +
    n(z)\frac{\mathrm{d}V'}{\mathrm{d}z}.

The redshift dependence therefore includes intrinsic
luminosity function evolution, changing magnitude-selection
boundaries, and the evolving cosmological volume element.


Avoiding double counting of luminosity evolution
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

An evolving luminosity function may already incorporate
the redshift evolution of galaxy luminosities through
its characteristic magnitude or other parameters.

An evolution correction may also describe a change
in galaxy luminosity relative to a reference epoch.

These two contributions must be defined consistently.

For example, a fixed reference-epoch luminosity function
can be combined with an evolution correction that
describes the magnitude change relative to that epoch.

Alternatively, an evolving luminosity function can
directly describe the galaxy population at each redshift.

Applying an additional evolution correction representing
the same physical luminosity evolution would double
count that contribution.

The appropriate choice depends on the calibration
and magnitude convention of the luminosity function.


Numerical integration and accuracy
----------------------------------

LFKit evaluates finite magnitude integrals numerically
on magnitude grids.

The default magnitude resolution is 512 grid points.

The magnitude boundaries and redshift coordinates may
be broadcast together, allowing a different magnitude
interval at each redshift.

Luminosity function values must be finite and
nonnegative.

Redshift values must be finite and nonnegative.

General weights must be finite, while selection
probabilities must additionally lie between zero and one.

Apparent magnitude conversions using supplied luminosity
distances require strictly positive distances.

A redshift grid starting at exactly zero is therefore
not generally suitable when using physical cosmological
luminosity distances.


Magnitude integration accuracy
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The accuracy of a finite-grid integral depends on
the magnitude resolution and integrand structure.

Particular care is required for

* Steep faint-end slopes.
* Narrow luminosity distributions.
* Rapid bright-end suppression.
* Discontinuous binned luminosity functions.
* Narrow or rapidly varying selection functions.
* Strong luminosity-dependent weights.

For smooth integrands, the composite trapezoidal rule
generally exhibits second-order convergence.

Integrals over independently constructed magnitude
grids need not satisfy analytical partition identities
exactly at finite numerical resolution.

For example, the sum of separately integrated bright
and faint populations may differ slightly from an
independently integrated total population.

Increasing the magnitude resolution can reduce these
differences.


Redshift normalization accuracy
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The normalized redshift distribution is evaluated
using trapezoidal integration over the supplied
redshift grid.

A one-dimensional, increasing redshift grid should
be used for normalization.

The integrated weighted distribution must be positive
and finite.

A distribution with zero total abundance cannot
be normalized into a probability density.

The redshift grid must also adequately resolve
the shape of the selected population.

Magnitude integration resolution and redshift
normalization resolution are separate numerical
considerations.


Scope and limitations
---------------------

The population statistics implemented by LFKit are
deterministic expectations derived from supplied
luminosity functions and selection models.

They do not automatically describe statistical
uncertainties in luminosity function parameters,
galaxy count fluctuations, cosmic variance,
or observational selection calibration.

Such uncertainties can be propagated externally
by evaluating the population statistics for different
model parameters or realizations.

For conditional galaxy populations, including
halo-dependent number counts and luminosity moments,
see :doc:`conditional_lf_overview`.
