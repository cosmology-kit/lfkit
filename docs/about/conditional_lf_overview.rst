.. |lfkitlogo| image:: /_static/logos/lfkit_logo-icon.png
   :alt: LFKit logo
   :width: 50px

|lfkitlogo| Conditional luminosity functions
============================================

Conditional luminosity functions describe galaxy populations at fixed
physical coordinates, such as redshift, halo mass, stellar mass,
environment, richness, or star formation rate.


Definitions and normalization
-----------------------------

For conditioning coordinates :math:`\boldsymbol{c}`, the luminosity-space
and magnitude-space representations satisfy

.. math::

    \Phi_M(M\mid\boldsymbol{c})
    =
    0.4\ln(10)L\Phi_L(L\mid\boldsymbol{c}).

A redshift-dependent luminosity function can describe comoving galaxy
number density per unit magnitude, whereas a halo conditional luminosity
function describes expected galaxy counts per halo per unit magnitude.

Neither is necessarily a normalized probability density.

For a finite magnitude interval, define

.. math::

    N(\boldsymbol{c})
    =
    \int_{M_{\mathrm{bright}}}^{M_{\mathrm{faint}}}
    \Phi_M(M\mid\boldsymbol{c})\,\mathrm{d}M.

When the luminosity function is nonnegative and this integral
is finite and positive, a normalized conditional probability
density within the interval is

.. math::

    p(M\mid\boldsymbol{c})
    =
    \frac{\Phi_M(M\mid\boldsymbol{c})}{N(\boldsymbol{c})}.

The probability density is defined within the specified magnitude
interval and is zero outside it.

For a halo conditional luminosity function, this describes the
magnitude distribution of galaxies within the selected population,
rather than the probability distribution of galaxy occupation counts.

LFKit does not automatically perform this normalization.

The general luminosity function conventions are described in
:doc:`luminosity_functions_overview`.


Conditional parameter models
----------------------------

A conditional luminosity function can be constructed by allowing
the parameters of an existing luminosity function to depend on
external physical coordinates,

.. math::

    \Phi_M(M\mid\boldsymbol{c})
    =
    \Phi_M(M;\boldsymbol{\theta}(\boldsymbol{c})).

For a generalized Schechter function,

.. math::

    \Phi_M(M\mid\boldsymbol{c})
    =
    0.4\ln(10)\phi_\star(\boldsymbol{c})
    x^{\alpha(\boldsymbol{c})+1}
    \exp[-x^{p(\boldsymbol{c})}],

where

.. math::

    x=10^{-0.4[M-M_\star(\boldsymbol{c})]}.

Each model parameter may remain constant or depend on the
conditioning coordinates.

LFKit supports numerical parameter values, arrays, named parameter
evolution models, and custom parameter callables.

Named evolution model dictionaries require exactly one conditioning
variable.

Multiple conditioning variables can be handled through compatible
parameter arrays or custom parameter callables.

The general conditional construction is implemented by
:func:`lfkit.models.make_conditional_lf`.

The available parameter evolution models are described in
:doc:`parameters_overview`.


Multidimensional evaluation
~~~~~~~~~~~~~~~~~~~~~~~~~~~

A conditional luminosity function may depend simultaneously on
halo mass and redshift,

.. math::

    \Phi_M(M\mid M_{\mathrm{h}},z).

For example, the normalization may follow

.. math::

    \phi_\star(M_{\mathrm{h}},z)
    =
    \phi_{\star,0}
    \left(\frac{M_{\mathrm{h}}}{M_{\mathrm{ref}}}\right)^a
    (1+z)^b.

A Cartesian evaluation grid contains values

.. math::

    \Phi_{jki}
    =
    \Phi_M(M_i\mid M_{\mathrm{h},j},z_k).

LFKit uses NumPy broadcasting rather than automatically constructing
Cartesian products.

The output shape and axis ordering therefore depend on the shapes
of the supplied coordinate arrays.


Conditional composite populations
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A conditional luminosity function may contain multiple population
components,

.. math::

    \Phi_M(M\mid\boldsymbol{c})
    =
    \sum_{i=1}^{N}
    \Phi_{M,i}(M\mid\boldsymbol{c}).

Each component may have its own functional form and independent
condition-dependent parameters.

Examples include red and blue galaxies, central and satellite
galaxies, and populations with different spectral properties.

The integrated abundance of the composite population is the sum
of the individual component abundances over a common interval.

When the composite model represents a total galaxy population,
the components must describe disjoint populations to avoid
double-counting galaxies.


Cacciato conditional luminosity functions
-----------------------------------------

The conditional luminosity function formalism introduced by
:cite:t:`yang2003` connects galaxy luminosities to the masses
of their host dark matter halos.

LFKit implements the central and satellite parameterization
used by :cite:t:`cacciato2013`.

The total conditional luminosity function is decomposed into
central and satellite contributions,

.. math::

    \Phi_L(L\mid M_{\mathrm{h}})
    =
    \Phi_{\mathrm{c},L}(L\mid M_{\mathrm{h}})
    +
    \Phi_{\mathrm{s},L}(L\mid M_{\mathrm{h}}).

The central population follows a lognormal luminosity distribution,
while the satellite population follows a generalized Schechter
distribution with a quadratic bright-end cutoff.


Central luminosity relation
~~~~~~~~~~~~~~~~~~~~~~~~~~~

The characteristic central galaxy luminosity is

.. math::

    L_{\mathrm{c}}(M_{\mathrm{h}})
    =
    L_0
    \frac{(M_{\mathrm{h}}/M_1)^{\gamma_1}}
    {(1+M_{\mathrm{h}}/M_1)^{\gamma_1-\gamma_2}}.

The low-mass and high-mass asymptotic relations are

.. math::

    L_{\mathrm{c}}
    \propto
    \begin{cases}
    M_{\mathrm{h}}^{\gamma_1},
    & M_{\mathrm{h}}\ll M_1, \\
    M_{\mathrm{h}}^{\gamma_2},
    & M_{\mathrm{h}}\gg M_1.
    \end{cases}

Defining :math:`y=M_{\mathrm{h}}/M_1`, the local logarithmic
slope is

.. math::

    \frac{\mathrm{d}\ln L_{\mathrm{c}}}
    {\mathrm{d}\ln M_{\mathrm{h}}}
    =
    \frac{\gamma_1+\gamma_2y}{1+y}.

At the characteristic halo mass,

.. math::

    L_{\mathrm{c}}(M_1)
    =
    L_0\,2^{\gamma_2-\gamma_1}.

The normalization :math:`L_0` is therefore not equal to the
central luminosity at :math:`M_1`.


Central conditional luminosity function
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The central luminosity distribution is

.. math::

    \Phi_{\mathrm{c},L}(L\mid M_{\mathrm{h}})
    =
    \frac{1}{\sqrt{2\pi}\ln(10)\sigma_{\mathrm{c}}L}
    \exp\left[
        -\frac{\log_{10}^2(L/L_{\mathrm{c}})}
        {2\sigma_{\mathrm{c}}^2}
    \right].

The scatter :math:`\sigma_{\mathrm{c}}` is expressed in dex.

The distribution satisfies

.. math::

    \int_0^\infty
    \Phi_{\mathrm{c},L}(L\mid M_{\mathrm{h}})
    \,\mathrm{d}L=1.

The model therefore assigns one central galaxy per halo when
integrated over the entire luminosity domain.

The characteristic central magnitude is

.. math::

    M_{\mathrm{c}}
    =
    M_{\mathrm{ref}}
    -
    2.5\log_{10}(L_{\mathrm{c}}/L_{\mathrm{ref}}).

In magnitude space, the central distribution becomes

.. math::

    \Phi_{\mathrm{c},M}(M\mid M_{\mathrm{h}})
    =
    \frac{1}{\sqrt{2\pi}\sigma_M}
    \exp\left[
        -\frac{(M-M_{\mathrm{c}})^2}{2\sigma_M^2}
    \right],

where

.. math::

    \sigma_M=2.5\sigma_{\mathrm{c}}.

The characteristic luminosity is the median of the lognormal
distribution, rather than its arithmetic mean.

The central model is implemented by
:func:`lfkit.models.cacciato_central_clf`.


Satellite characteristic luminosity
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The satellite characteristic luminosity is related to the central
characteristic luminosity through

.. math::

    L_{\mathrm{s}}^\star=f_L L_{\mathrm{c}},

where the original parameterization adopts :math:`f_L=0.562`.

The corresponding characteristic magnitude is

.. math::

    M_{\mathrm{s}}^\star
    =
    M_{\mathrm{c}}-2.5\log_{10}f_L.

This relation specifies a characteristic luminosity scale rather
than a hard upper luminosity limit for satellite galaxies.


Satellite normalization
~~~~~~~~~~~~~~~~~~~~~~~

Define the logarithmic halo mass coordinate

.. math::

    u=\log_{10}
    \left(
        \frac{M_{\mathrm{h}}}{10^{12}h^{-1}M_\odot}
    \right).

The satellite normalization is

.. math::

    \phi_{\mathrm{s}}^\star
    =
    10^{b_0+b_1u+b_2u^2}.

Its logarithmic slope and curvature are

.. math::

    \frac{\mathrm{d}\log_{10}\phi_{\mathrm{s}}^\star}
    {\mathrm{d}\log_{10}M_{\mathrm{h}}}
    =
    b_1+2b_2u,

and

.. math::

    \frac{\mathrm{d}^2\log_{10}\phi_{\mathrm{s}}^\star}
    {\mathrm{d}(\log_{10}M_{\mathrm{h}})^2}
    =
    2b_2.

This phenomenological relation should not be assumed to remain
accurate arbitrarily far outside its calibration domain.


Satellite conditional luminosity function
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The satellite luminosity distribution is

.. math::

    \Phi_{\mathrm{s},L}(L\mid M_{\mathrm{h}})
    =
    \frac{\phi_{\mathrm{s}}^\star}{L_{\mathrm{s}}^\star}
    x_{\mathrm{s}}^{\alpha_{\mathrm{s}}}
    \exp(-x_{\mathrm{s}}^2),

where

.. math::

    x_{\mathrm{s}}=L/L_{\mathrm{s}}^\star.

The magnitude-space representation is

.. math::

    \Phi_{\mathrm{s},M}(M\mid M_{\mathrm{h}})
    =
    0.4\ln(10)\phi_{\mathrm{s}}^\star
    x_{\mathrm{s}}^{\alpha_{\mathrm{s}}+1}
    \exp(-x_{\mathrm{s}}^2),

with

.. math::

    x_{\mathrm{s}}=10^{-0.4(M-M_{\mathrm{s}}^\star)}.

This is a generalized Schechter function with cutoff power two.

The quadratic cutoff replaces the standard exponential cutoff
rather than introducing an additional multiplicative cutoff.

The satellite model is implemented by
:func:`lfkit.models.cacciato_satellite_clf`.

The total central and satellite population is implemented by
:func:`lfkit.models.cacciato_clf`.


Default parameters
~~~~~~~~~~~~~~~~~~

LFKit adopts the following reference parameter values from
the fiducial model of :cite:t:`cacciato2013`.

.. list-table::
   :header-rows: 1
   :widths: 25 20 55

   * - Parameter
     - Default
     - Interpretation
   * - ``log_m1``
     - 11.24
     - Base-10 logarithm of characteristic halo mass in
       units of :math:`h^{-1}M_\odot`
   * - ``log_l0``
     - 9.95
     - Base-10 logarithm of luminosity normalization in
       units of :math:`h^{-2}L_\odot`
   * - ``gamma1``
     - 3.18
     - Low-mass luminosity slope
   * - ``gamma2``
     - 0.245
     - High-mass luminosity slope
   * - ``sigma_c``
     - 0.157
     - Central luminosity scatter in dex
   * - ``alpha_s``
     - -1.18
     - Satellite faint-end slope
   * - ``b0``
     - -1.17
     - Satellite log-normalization
   * - ``b1``
     - 1.53
     - Satellite normalization slope
   * - ``b2``
     - -0.217
     - Satellite normalization curvature
   * - ``luminosity_fraction``
     - 0.562
     - Satellite-to-central characteristic luminosity ratio

The first nine quantities constitute the standard independent
physical parameter set.

The luminosity ratio is fixed in the original parameterization
but is configurable in LFKit.

These values provide a reference model rather than a universal
description of galaxy populations.


Mass and luminosity conventions
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The original parameterization uses halo masses in units of
:math:`h^{-1}M_\odot` and luminosities in units of
:math:`h^{-2}L_\odot`.

The corresponding numerical values are

.. math::

    M_{\mathrm{input}}
    =
    hM_{\mathrm{phys}}/M_\odot,

and

.. math::

    L_{\mathrm{input}}
    =
    h^2L_{\mathrm{phys}}/L_\odot.

For a specified photometric band, the physical absolute magnitude is

.. math::

    M
    =
    M_{\odot,\mathrm{band}}
    -
    2.5\log_{10}L_{\mathrm{input}}
    +
    5\log_{10}h.

Equivalently,

.. math::

    M-5\log_{10}h
    =
    M_{\odot,\mathrm{band}}
    -
    2.5\log_{10}L_{\mathrm{input}}.

The LFKit ``m_reference`` parameter specifies the magnitude
corresponding to unit numerical luminosity.

For physical absolute magnitudes, the reference magnitude is

.. math::

    M_{\mathrm{ref}}
    =
    M_{\odot,\mathrm{band}}+5\log_{10}h.

For magnitudes expressed in the reduced convention
:math:`M-5\log_{10}h`, the reference magnitude is

.. math::

    M_{\mathrm{ref}}=M_{\odot,\mathrm{band}}.

The default value of zero is a numerical reference convention,
not a physical solar absolute magnitude.

LFKit does not automatically convert halo mass units or determine
the appropriate photometric zero point.

The halo mass definition must also be consistent with the
definition used to calibrate the model.


Connection to halo occupation
-----------------------------

The conditional luminosity function determines the mean galaxy
occupation within a specified luminosity interval,

.. math::

    \langle N\mid M_{\mathrm{h}}\rangle
    =
    \int_{L_{\min}}^{L_{\max}}
    \Phi_L(L\mid M_{\mathrm{h}})\,\mathrm{d}L.

Equivalently,

.. math::

    \langle N\mid M_{\mathrm{h}}\rangle
    =
    \int_{M_{\mathrm{bright}}}^{M_{\mathrm{faint}}}
    \Phi_M(M\mid M_{\mathrm{h}})\,\mathrm{d}M.

The total occupation is the sum of the central and satellite
occupations.


Central occupation
~~~~~~~~~~~~~~~~~~

For a sample brighter than a luminosity threshold, the central
occupation has the analytical expression

.. math::

    \langle N_{\mathrm{c}}\mid M_{\mathrm{h}}\rangle
    =
    \frac{1}{2}
    \operatorname{erfc}
    \left[
        \frac{\log_{10}(L_{\min}/L_{\mathrm{c}})}
        {\sqrt{2}\sigma_{\mathrm{c}}}
    \right].

The central occupation lies between zero and one.

For a finite magnitude interval,

.. math::

    \langle N_{\mathrm{c}}\mid M_{\mathrm{h}}\rangle
    =
    \frac{1}{2}
    \left[
        \operatorname{erf}
        \left(
            \frac{M_{\mathrm{faint}}-M_{\mathrm{c}}}
            {\sqrt{2}\sigma_M}
        \right)
        -
        \operatorname{erf}
        \left(
            \frac{M_{\mathrm{bright}}-M_{\mathrm{c}}}
            {\sqrt{2}\sigma_M}
        \right)
    \right].

If the central luminosity relation is locally approximated by

.. math::

    L_{\mathrm{c}}(M_{\mathrm{h}})
    \simeq
    L_{\min}
    \left(\frac{M_{\mathrm{h}}}{M_{\mathrm{th}}}\right)
    ^{\gamma_{\mathrm{eff}}},

the central occupation takes the familiar error-function form,

.. math::

    \langle N_{\mathrm{c}}\mid M_{\mathrm{h}}\rangle
    \simeq
    \frac{1}{2}
    \left[
        1+\operatorname{erf}
        \left(
            \frac{\log_{10}(M_{\mathrm{h}}/M_{\mathrm{th}})}
            {\sigma_{\log M}}
        \right)
    \right],

where :math:`M_{\mathrm{th}}` is the halo mass at which
the characteristic central luminosity equals the luminosity
threshold.

For a positive local luminosity slope, the error-function
width parameter is

.. math::

    \sigma_{\log M}
    =
    \frac{\sqrt{2}\sigma_{\mathrm{c}}}{\gamma_{\mathrm{eff}}}.

This width parameter differs from the standard deviation
of the corresponding Gaussian in logarithmic halo mass
by a factor of :math:`\sqrt{2}`.

A constant luminosity scatter therefore need not imply a constant
effective halo mass scatter across different luminosity thresholds.


Satellite occupation
~~~~~~~~~~~~~~~~~~~~

Define the dimensionless luminosity limits

.. math::

    x_{\min}=\frac{L_{\min}}{L_{\mathrm{s}}^\star},
    \qquad
    x_{\max}=\frac{L_{\max}}{L_{\mathrm{s}}^\star}.

For a sample brighter than a luminosity threshold, the
satellite occupation is

.. math::

    \langle N_{\mathrm{s}}\mid M_{\mathrm{h}}\rangle
    =
    \phi_{\mathrm{s}}^\star
    \int_{x_{\min}}^\infty
    x^{\alpha_{\mathrm{s}}}\exp(-x^2)\,\mathrm{d}x.

Using the substitution :math:`t=x^2` gives

.. math::

    \langle N_{\mathrm{s}}\mid M_{\mathrm{h}}\rangle
    =
    \frac{\phi_{\mathrm{s}}^\star}{2}
    \Gamma\left(
        \frac{\alpha_{\mathrm{s}}+1}{2},
        x_{\min}^2
    \right).

For a finite luminosity interval,

.. math::

    \langle N_{\mathrm{s}}\mid M_{\mathrm{h}}\rangle
    =
    \frac{\phi_{\mathrm{s}}^\star}{2}
    \left[
        \Gamma\left(
            \frac{\alpha_{\mathrm{s}}+1}{2},x_{\min}^2
        \right)
        -
        \Gamma\left(
            \frac{\alpha_{\mathrm{s}}+1}{2},x_{\max}^2
        \right)
    \right].

These expressions are finite for any finite faint-end slope
when the lower luminosity threshold is strictly positive.

The unrestricted satellite occupation converges only for
:math:`\alpha_{\mathrm{s}}>-1`.

For the default slope of -1.18, the total satellite occupation
diverges as the lower luminosity threshold approaches zero.

A finite magnitude interval or luminosity threshold is therefore
required for physical number-count predictions.


Conditional luminosity moments
------------------------------

The luminosity moment of order :math:`k` is

.. math::

    J_k(M_{\mathrm{h}})
    =
    \int L^k\Phi_L(L\mid M_{\mathrm{h}})\,\mathrm{d}L.

The zeroth moment gives the mean occupation, while the first
moment gives the expected total luminosity per halo.

For the central lognormal distribution, the unrestricted moment is

.. math::

    J_{k,\mathrm{c}}
    =
    L_{\mathrm{c}}^k
    \exp\left[
        \frac{k^2}{2}(\ln(10)\sigma_{\mathrm{c}})^2
    \right].

For the satellite population,

.. math::

    J_{k,\mathrm{s}}
    =
    \frac{\phi_{\mathrm{s}}^\star
    (L_{\mathrm{s}}^\star)^k}{2}
    \Gamma\left(
        \frac{\alpha_{\mathrm{s}}+k+1}{2}
    \right),

provided :math:`\alpha_{\mathrm{s}}+k+1>0`.

For a finite luminosity interval,

.. math::

    J_{k,\mathrm{s}}
    =
    \frac{\phi_{\mathrm{s}}^\star
    (L_{\mathrm{s}}^\star)^k}{2}
    \left[
        \Gamma\left(
            \frac{\alpha_{\mathrm{s}}+k+1}{2},x_{\min}^2
        \right)
        -
        \Gamma\left(
            \frac{\alpha_{\mathrm{s}}+k+1}{2},x_{\max}^2
        \right)
    \right].

For the default satellite slope, the unrestricted number integral
diverges, but the first luminosity moment remains finite.

Number-weighted and luminosity-weighted statistics therefore have
different sensitivities to the faint galaxy population.


Selection-weighted conditional populations
------------------------------------------

A selection function :math:`S(M,\boldsymbol{c})` defines the
expected selected abundance,

.. math::

    N_{\mathrm{sel}}(\boldsymbol{c})
    =
    \int
    S(M,\boldsymbol{c})
    \Phi_M(M\mid\boldsymbol{c})\,\mathrm{d}M.

A physical selection probability must lie between zero and one.

More general weighted integrals take the form

.. math::

    I_w(\boldsymbol{c})
    =
    \int
    w(M,\boldsymbol{c})
    \Phi_M(M\mid\boldsymbol{c})\,\mathrm{d}M.

The weight may represent luminosity, another observable, or a
signed statistical weight.

LFKit permits finite signed weights in its general conditional
weighted integration interfaces.


Connection to the halo mass function
------------------------------------

Following the halo-model framework described by
:cite:t:`vandenbosch2013`, the galaxy luminosity function
can be obtained by marginalizing the halo conditional
luminosity function over halo mass,

.. math::

    \Phi_{\mathrm{gal},M}(M,z)
    =
    \int
    \frac{\mathrm{d}n_{\mathrm{h}}}{\mathrm{d}M_{\mathrm{h}}}
    \Phi_M(M\mid M_{\mathrm{h}},z)
    \,\mathrm{d}M_{\mathrm{h}}.

The halo mass function supplies the differential comoving
number density of halos at redshift :math:`z`.

The halo mass definition and mass units must be consistent
between the halo mass function and the conditional luminosity
function.

The resulting galaxy luminosity function has units of comoving
number density per unit magnitude.

For logarithmic halo mass integration, the appropriate Jacobian is

.. math::

    \frac{\mathrm{d}n_{\mathrm{h}}}
    {\mathrm{d}\log_{10}M_{\mathrm{h}}}
    =
    \ln(10)M_{\mathrm{h}}
    \frac{\mathrm{d}n_{\mathrm{h}}}{\mathrm{d}M_{\mathrm{h}}}.


Galaxy number density and satellite fraction
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The comoving number density of a selected galaxy population is

.. math::

    n_{\mathrm{gal}}(z)
    =
    \int
    \frac{\mathrm{d}n_{\mathrm{h}}}{\mathrm{d}M_{\mathrm{h}}}
    \langle N_{\mathrm{sel}}\mid M_{\mathrm{h}},z\rangle
    \,\mathrm{d}M_{\mathrm{h}}.

The satellite fraction is

.. math::

    f_{\mathrm{sat}}(z)
    =
    \frac{
        \displaystyle\int
        \frac{\mathrm{d}n_{\mathrm{h}}}{\mathrm{d}M_{\mathrm{h}}}
        \langle N_{\mathrm{s,sel}}\mid M_{\mathrm{h}},z\rangle
        \,\mathrm{d}M_{\mathrm{h}}
    }{n_{\mathrm{gal}}(z)},

provided the total number density is positive.

The central fraction is :math:`1-f_{\mathrm{sat}}`.


Effective galaxy bias
~~~~~~~~~~~~~~~~~~~~~

Under a mass-dependent halo occupation model, the effective
large-scale linear galaxy bias is

.. math::

    b_{\mathrm{gal}}(z)
    =
    \frac{
        \displaystyle\int
        \frac{\mathrm{d}n_{\mathrm{h}}}{\mathrm{d}M_{\mathrm{h}}}
        b_{\mathrm{h}}(M_{\mathrm{h}},z)
        \langle N_{\mathrm{sel}}\mid M_{\mathrm{h}},z\rangle
        \,\mathrm{d}M_{\mathrm{h}}
    }{n_{\mathrm{gal}}(z)}.

Here :math:`b_{\mathrm{h}}(M_{\mathrm{h}},z)` is the
large-scale linear halo bias, and the expression requires
a positive selected galaxy number density.

This illustrates how luminosity selection changes galaxy clustering
by changing the distribution of occupied halo masses.

Additional dependencies, such as halo assembly bias, require
a more general conditioning model.


Observed redshift distributions
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

After marginalizing over halo mass, the expected galaxy counts
per unit redshift are

.. math::

    \frac{\mathrm{d}N}{\mathrm{d}z}
    =
    \frac{\mathrm{d}V_{\mathrm{c}}}{\mathrm{d}z}
    n_{\mathrm{gal}}(z),

where the comoving volume element corresponds to the survey
solid angle.

The normalized redshift probability density over a specified
redshift interval is

.. math::

    p(z)
    =
    \frac{
        \mathrm{d}N/\mathrm{d}z
    }{
        \displaystyle
        \int_{z_{\min}}^{z_{\max}}
        \frac{\mathrm{d}N}{\mathrm{d}z'}
        \,\mathrm{d}z'
    }.

This normalization requires a finite and positive integrated
galaxy count.

The distribution describes true cosmological redshifts.
Modeling photometric redshift distributions additionally
requires a redshift observation or error model.


Numerical evaluation and integration
------------------------------------

LFKit provides the following general conditional interfaces.

* :func:`lfkit.lf.evaluate_conditional_lf`
* :func:`lfkit.lf.integrate_conditional_lf`
* :func:`lfkit.lf.integrate_weighted_conditional_lf`
* :func:`lfkit.lf.conditional_number_density`
* :func:`lfkit.lf.conditional_weighted_density`

Conditional luminosity function values must be finite and
nonnegative.

Explicit-grid integration uses the composite trapezoidal rule,

.. math::

    I
    \simeq
    \sum_{i=0}^{N-2}
    \frac{M_{i+1}-M_i}{2}
    \left[
        \Phi_M(M_i\mid\boldsymbol{c})
        +
        \Phi_M(M_{i+1}\mid\boldsymbol{c})
    \right].

The magnitude integration axis is removed while the conditioning
coordinates are retained.

The magnitude grid should be ordered from brighter to fainter
magnitudes.

The magnitude-limit interfaces construct integration grids
internally and support condition-dependent integration limits.

Empty or reversed magnitude intervals return zero.

For smooth integrands, the composite trapezoidal rule generally
exhibits second-order convergence with magnitude grid spacing.

Narrow distributions, steep faint-end slopes, sharp selection
boundaries, and discontinuous binned models may require finer
integration grids.

The analytical occupation and moment expressions above provide
independent reference results for numerical validation.


Scope and limitations
---------------------

A conditional luminosity function specifies the expected galaxy
abundance as a function of luminosity and conditioning variables.

It does not uniquely determine the probability distribution of
galaxy counts.

Additional assumptions are required to predict occupation
variances, factorial moments, and central-satellite correlations.

LFKit provides conditional luminosity functions and their
numerical magnitude integrals.

It does not implement halo mass functions, halo bias, halo
profiles, stochastic halo occupation distributions, or
halo-model power spectra.

The halo-model expressions presented here describe theoretical
connections to external cosmological calculations rather than
additional LFKit interfaces.
