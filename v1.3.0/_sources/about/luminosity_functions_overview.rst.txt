.. |lfkitlogo| image:: /_static/logos/lfkit_logo-icon.png
   :alt: LFKit logo
   :width: 50px

|lfkitlogo| Luminosity function theory
======================================

A galaxy luminosity function (LF) describes the abundance of galaxies
as a function of their luminosity or absolute magnitude.

Luminosity functions provide a statistical description of galaxy
populations and are used to model galaxy abundances, luminosity
densities, population fractions, survey selection effects, and
redshift distributions.

LFKit provides analytic, composite, evolving, conditional, and
non-parametric luminosity function models.


Definitions and conventions
---------------------------

The differential luminosity function in luminosity space is defined as

.. math::

    \Phi_L(L) = \frac{\mathrm{d}n}{\mathrm{d}L},

where :math:`n` is the galaxy number density and :math:`L` is the
luminosity in a specified photometric band.

The corresponding luminosity function per logarithmic luminosity
interval is

.. math::

    \Phi_{\log L}(L)
    =
    \frac{\mathrm{d}n}{\mathrm{d}\log_{10}L}
    =
    \ln(10)L\Phi_L(L).

In absolute magnitude space, the luminosity function is

.. math::

    \Phi_M(M) = \frac{\mathrm{d}n}{\mathrm{d}M}.

The three representations describe the same physical population but
have different numerical values and units.

For a comoving galaxy number density, their units are respectively

* :math:`\mathrm{Mpc}^{-3}L^{-1}`.
* :math:`\mathrm{Mpc}^{-3}\,\mathrm{dex}^{-1}`.
* :math:`\mathrm{Mpc}^{-3}\,\mathrm{mag}^{-1}`.

LFKit evaluates its luminosity function models in absolute magnitude
space.

The normalization and luminosity units must be consistent with those
of the supplied model parameters.

In particular, luminosity functions expressed in units involving the
dimensionless Hubble parameter :math:`h` must be used consistently
with the adopted magnitude and cosmological volume conventions.


Luminosity and magnitude transformations
----------------------------------------

Absolute magnitude is related to luminosity through

.. math::

    M-M_{\mathrm{ref}}
    =
    -2.5\log_{10}
    \left(\frac{L}{L_{\mathrm{ref}}}\right).

Consequently,

.. math::

    \frac{L}{L_{\mathrm{ref}}}
    =
    10^{-0.4(M-M_{\mathrm{ref}})}.

Differentiating with respect to absolute magnitude gives

.. math::

    \frac{\mathrm{d}L}{\mathrm{d}M}
    =
    -0.4\ln(10)L.

The differential number density is invariant under a change of
coordinates when the appropriate Jacobian is included.

Therefore,

.. math::

    \Phi_M(M)
    =
    \Phi_L(L)
    \left|
    \frac{\mathrm{d}L}{\mathrm{d}M}
    \right|
    =
    0.4\ln(10)L\Phi_L(L).

Similarly,

.. math::

    \Phi_M(M)=0.4\Phi_{\log L}(L).

Because luminosity decreases as magnitude increases, integration
limits are reversed under the transformation.

For a finite magnitude interval,

.. math::

    \int_{M_{\mathrm{bright}}}^{M_{\mathrm{faint}}}
    \Phi_M(M)\,\mathrm{d}M
    =
    \int_{L_{\min}}^{L_{\max}}
    \Phi_L(L)\,\mathrm{d}L,

where

.. math::

    L_{\min}=L(M_{\mathrm{faint}}),

and

.. math::

    L_{\max}=L(M_{\mathrm{bright}}).

Throughout this page, the dimensionless luminosity ratio is denoted by

.. math::

    x=\frac{L}{L_\star}
    =
    10^{-0.4(M-M_\star)}.

The faint-luminosity limit corresponds to :math:`x\rightarrow 0`,
whereas the bright-luminosity limit corresponds to
:math:`x\rightarrow\infty`.


Schechter luminosity functions
------------------------------

Standard Schechter function
~~~~~~~~~~~~~~~~~~~~~~~~~~~

The Schechter luminosity function, introduced by
:cite:t:`schechter1976`, combines a power-law faint end
with an exponential bright-end cutoff.

In luminosity space,

.. math::

    \Phi_L(L)
    =
    \frac{\phi_\star}{L_\star}
    x^\alpha\exp(-x).

Applying the magnitude-space Jacobian gives

.. math::

    \Phi_M(M)
    =
    0.4\ln(10)\phi_\star
    x^{\alpha+1}\exp(-x).

The model parameters are

* :math:`\phi_\star`: normalization.
* :math:`M_\star`: characteristic absolute magnitude.
* :math:`\alpha`: faint-end slope in luminosity space.

The characteristic magnitude identifies the luminosity scale at which
the exponential suppression becomes important.

It does not necessarily correspond to the maximum of the luminosity
function.

For :math:`\alpha>-1`, the maximum of the magnitude-space luminosity
function occurs at

.. math::

    x_{\mathrm{peak}}=\alpha+1.

For :math:`\alpha=-1`, the magnitude-space luminosity function
approaches a constant at the faint end.

For :math:`\alpha<-1`, it increases toward progressively fainter
magnitudes.

The normalization :math:`\phi_\star` is not generally equal to the
total galaxy number density.

When the integral converges, the total number density is

.. math::

    n=\phi_\star\Gamma(\alpha+1),

where :math:`\Gamma` is the gamma function.

This integral converges only for :math:`\alpha>-1`.

The standard model is implemented by :func:`lfkit.models.schechter`.


Generalized Schechter function
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

LFKit generalizes the exponential cutoff by introducing a positive
cutoff power :math:`p`.

The luminosity-space expression is

.. math::

    \Phi_L(L)
    =
    \frac{\phi_\star}{L_\star}
    x^\alpha\exp(-x^p).

In magnitude space,

.. math::

    \Phi_M(M)
    =
    0.4\ln(10)\phi_\star
    x^{\alpha+1}\exp(-x^p).

The standard Schechter function is recovered for :math:`p=1`.

Values of :math:`p>1` produce a sharper bright-end cutoff, whereas
:math:`0<p<1` produces a more gradual suppression.

The faint-end asymptotic behavior is unchanged because

.. math::

    \lim_{x\rightarrow 0}\exp(-x^p)=1.

The cutoff power does not introduce an additional multiplicative
normalization in LFKit.

The total number density is therefore

.. math::

    n
    =
    \frac{\phi_\star}{p}
    \Gamma\left(\frac{\alpha+1}{p}\right),

provided :math:`\alpha>-1`.

For :math:`\alpha>-1`, the maximum in magnitude space occurs at

.. math::

    x_{\mathrm{peak}}
    =
    \left(\frac{\alpha+1}{p}\right)^{1/p}.

The generalized model is available through the ``cutoff_power``
parameter of :func:`lfkit.models.schechter`.


Double Schechter function
~~~~~~~~~~~~~~~~~~~~~~~~~

LFKit implements the faint-end extension of the Schechter
luminosity function used by :cite:t:`loveday2011` in the
Galaxy and Mass Assembly (GAMA) survey.

In luminosity space,

.. math::

    \Phi_L(L)
    =
    \frac{\phi_\star}{L_\star}
    x^\alpha\exp(-x)
    \left[
        1+\left(\frac{x}{x_t}\right)^\beta
    \right],

where

.. math::

    x_t
    =
    \frac{L_t}{L_\star}
    =
    10^{-0.4(M_t-M_\star)}.

The corresponding magnitude-space expression is

.. math::

    \Phi_M(M)
    =
    0.4\ln(10)\phi_\star
    x^{\alpha+1}\exp(-x)
    \left[
        1+\left(\frac{x}{x_t}\right)^\beta
    \right].

The additional parameters are

* :math:`M_t`: transition magnitude.
* :math:`\beta`: additional power-law slope modifier.

For :math:`\beta<0`, the second term enhances the faint population.

At luminosities well below the transition luminosity, the effective
luminosity-space slope becomes :math:`\alpha+\beta`.

Expanding the expression gives

.. math::

    \Phi_M(M)
    =
    0.4\ln(10)\exp(-x)
    \left[
        \phi_\star x^{\alpha+1}
        +
        \phi_\star x_t^{-\beta}
        x^{\alpha+\beta+1}
    \right].

The model is therefore equivalent to a sum of two Schechter
components sharing the same characteristic magnitude, with

.. math::

    \begin{aligned}
    \phi_{\star,1} &= \phi_\star, \\
    \phi_{\star,2} &= \phi_\star x_t^{-\beta}, \\
    \alpha_1 &= \alpha, \\
    \alpha_2 &= \alpha+\beta.
    \end{aligned}

The second component normalization is expressed in terms of
the first normalization, the transition magnitude, and the
additional slope parameter.

This parameterization differs from conventional double Schechter
models in which the two component normalizations are specified
directly.

The model is implemented by :func:`lfkit.models.double_schechter`.


Multi-component Schechter functions
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A more general representation is obtained by summing independently
parametrized Schechter components,

.. math::

    \Phi_M(M)
    =
    0.4\ln(10)
    \sum_{i=1}^{N}
    \phi_{\star,i}
    x_i^{\alpha_i+1}\exp(-x_i),

where

.. math::

    x_i=10^{-0.4(M-M_{\star,i})}.

Each component has its own normalization, characteristic magnitude,
and faint-end slope.

This representation includes the conventional independently
normalized double Schechter model as a special case with two
components sharing the same characteristic magnitude.

It is also useful for describing populations with different
characteristic luminosities.

The model is implemented by :func:`lfkit.models.multi_schechter`.


Truncated Schechter function
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A truncated Schechter function restricts the model to a specified
absolute magnitude interval.

.. math::

    \Phi_{\mathrm{trunc}}(M)
    =
    \begin{cases}
    \Phi_M(M),
    & M_{\mathrm{bright}}\leq M\leq M_{\mathrm{faint}}, \\
    0, & \text{otherwise}.
    \end{cases}

Either magnitude boundary may be omitted.

Truncation does not renormalize the luminosity function.

The integrated abundance therefore changes when the magnitude
interval is restricted.

This model is implemented by
:func:`lfkit.models.truncated_schechter`.


Cumulative Schechter functions
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

For a standard Schechter function, the number density of galaxies
brighter than a magnitude threshold can be expressed analytically.

Defining

.. math::

    x_{\mathrm{lim}}
    =
    10^{-0.4(M_{\mathrm{lim}}-M_\star)},

the brighter-than cumulative number density is

.. math::

    n_{\mathrm{bright}}
    =
    \phi_\star
    \Gamma(\alpha+1,x_{\mathrm{lim}}),

where the upper incomplete gamma function is

.. math::

    \Gamma(s,x)
    =
    \int_x^\infty t^{s-1}\exp(-t)\,\mathrm{d}t.

For any positive luminosity threshold, this integral converges for
every finite faint-end slope.

In particular, a divergent total number density does not imply a
divergent brighter-than cumulative number density.

The fainter-than cumulative number density is

.. math::

    n_{\mathrm{faint}}
    =
    \phi_\star
    \gamma(\alpha+1,x_{\mathrm{lim}}),

where the lower incomplete gamma function is

.. math::

    \gamma(s,x)
    =
    \int_0^x t^{s-1}\exp(-t)\,\mathrm{d}t.

The fainter-than integral requires :math:`\alpha>-1`.

For a finite luminosity interval, the number density is

.. math::

    n(L_{\min},L_{\max})
    =
    \phi_\star
    \left[
        \Gamma(\alpha+1,x_{\min})
        -
        \Gamma(\alpha+1,x_{\max})
    \right].

For the generalized Schechter function, the brighter-than integral
becomes

.. math::

    n_{\mathrm{bright}}
    =
    \frac{\phi_\star}{p}
    \Gamma\left(
        \frac{\alpha+1}{p},
        x_{\mathrm{lim}}^p
    \right).

This generalized expression is a mathematical result.

The dedicated LFKit cumulative Schechter functions implement the
standard exponential cutoff.

For other cutoff powers and model families, the general numerical
integration utilities can be used.

The relevant analytic interfaces are
:func:`lfkit.models.schechter_cumulative` and
:func:`lfkit.models.schechter_cumulative_evolving`.


Gaussian and lognormal luminosity functions
-------------------------------------------

Gaussian luminosity function
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A Gaussian luminosity function describes a population localized
around a preferred absolute magnitude.

.. math::

    \Phi_M(M)
    =
    \frac{A}{\sqrt{2\pi}\sigma_M}
    \exp\left[
        -\frac{(M-\mu_M)^2}{2\sigma_M^2}
    \right].

The model parameters are

* :math:`A`: integrated population abundance.
* :math:`\mu_M`: mean absolute magnitude.
* :math:`\sigma_M`: positive magnitude scatter.

The normalization satisfies

.. math::

    \int_{-\infty}^{\infty}
    \Phi_M(M)\,\mathrm{d}M=A.

Consequently, the amplitude represents the integrated abundance
rather than the peak height.

The peak value is

.. math::

    \Phi_M(\mu_M)
    =
    \frac{A}{\sqrt{2\pi}\sigma_M}.

The integrated abundance over a finite magnitude interval is

.. math::

    n
    =
    \frac{A}{2}
    \left[
        \operatorname{erf}
        \left(
            \frac{M_{\mathrm{faint}}-\mu_M}
            {\sqrt{2}\sigma_M}
        \right)
        -
        \operatorname{erf}
        \left(
            \frac{M_{\mathrm{bright}}-\mu_M}
            {\sqrt{2}\sigma_M}
        \right)
    \right].

Gaussian luminosity functions can describe localized galaxy
populations and are particularly useful as components of more
general luminosity function models.

The model is implemented by :func:`lfkit.models.gaussian_lf`.


Lognormal luminosity function
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A lognormal luminosity function describes a Gaussian distribution
in logarithmic luminosity.

Let :math:`L_0` denote the luminosity corresponding to the center of
the logarithmic distribution.

Then

.. math::

    \Phi_{\log L}(L)
    =
    \frac{A}{\sqrt{2\pi}\sigma_{\log L}}
    \exp\left[
        -\frac{
            \left(\log_{10}(L/L_0)\right)^2
        }{2\sigma_{\log L}^2}
    \right].

Here :math:`\sigma_{\log L}` is the scatter in base-10 logarithmic
luminosity.

The corresponding luminosity-space density is

.. math::

    \Phi_L(L)
    =
    \frac{A}
    {\sqrt{2\pi}\sigma_{\log L}\ln(10)L}
    \exp\left[
        -\frac{
            \left(\log_{10}(L/L_0)\right)^2
        }{2\sigma_{\log L}^2}
    \right].

Using

.. math::

    \log_{10}(L/L_0)
    =
    -0.4(M-M_0),

the magnitude-space expression becomes

.. math::

    \Phi_M(M)
    =
    \frac{0.4A}{\sqrt{2\pi}\sigma_{\log L}}
    \exp\left[
        -\frac{0.4^2(M-M_0)^2}
        {2\sigma_{\log L}^2}
    \right].

This model is implemented by
:func:`lfkit.models.lognormal_lf`.


Gaussian-lognormal equivalence
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Because absolute magnitude is a linear transformation of
logarithmic luminosity, a Gaussian distribution in magnitude
is exactly equivalent to a lognormal distribution in luminosity.

The corresponding parameters satisfy

.. math::

    \mu_M=M_0,

and

.. math::

    \sigma_M=2.5\sigma_{\log L}.

The two LFKit interfaces therefore describe the same mathematical
family in magnitude space.

Their distinction is the physical interpretation and parameterization
of the scatter.

The luminosity :math:`L_0` is the median of the corresponding
lognormal luminosity distribution, not its arithmetic mean.

For a nonzero integrated abundance, the mean luminosity is

.. math::

    \langle L\rangle
    =
    L_0
    \exp\left[
        \frac{1}{2}
        \left(\ln(10)\sigma_{\log L}\right)^2
    \right].

More generally, the luminosity moments are

.. math::

    \int_0^\infty L^k\Phi_L(L)\,\mathrm{d}L
    =
    A L_0^k
    \exp\left[
        \frac{k^2}{2}
        \left(\ln(10)\sigma_{\log L}\right)^2
    \right].

All finite real-order moments exist for a lognormal distribution
with finite scatter.


Power-law luminosity functions
------------------------------

Single power law
~~~~~~~~~~~~~~~~

A single power-law luminosity function is defined by

.. math::

    \Phi_L(L)
    =
    \frac{\phi_\star}{L_\star}x^\alpha.

In magnitude space,

.. math::

    \Phi_M(M)
    =
    0.4\ln(10)\phi_\star x^{\alpha+1}.

Unlike the Schechter function, this model does not include a
bright-end cutoff.

The characteristic magnitude acts as a reference scale rather
than a turnover magnitude.

For a finite luminosity interval, the number density is

.. math::

    n
    =
    \begin{cases}
    \displaystyle
    \frac{\phi_\star}{\alpha+1}
    \left(
        x_{\max}^{\alpha+1}
        -
        x_{\min}^{\alpha+1}
    \right),
    & \alpha\neq-1, \\[6pt]
    \displaystyle
    \phi_\star\ln\left(\frac{x_{\max}}{x_{\min}}\right),
    & \alpha=-1.
    \end{cases}

A nonzero single power law cannot have a finite total number
density over the entire positive luminosity domain.

Convergence at the faint end requires :math:`\alpha>-1`,
whereas convergence at the bright end requires :math:`\alpha<-1`.

Power-law luminosity functions should therefore be interpreted over
a restricted luminosity range or combined with additional
suppression terms.

The model is implemented by :func:`lfkit.models.power_law_lf`.


Double power law
~~~~~~~~~~~~~~~~

A double power law describes two asymptotic power-law regimes
connected through a smooth transition.

LFKit uses the magnitude-space parameterization

.. math::

    \Phi_M(M)
    =
    \frac{0.4\ln(10)\phi_\star}
    {
        x^{-(\alpha+1)}
        +
        x^{-(\beta+1)}
    }.

The equivalent luminosity-space expression is

.. math::

    \Phi_L(L)
    =
    \frac{\phi_\star}{L_\star}
    \frac{1}{x^{-\alpha}+x^{-\beta}}.

For the conventional ordering :math:`\alpha>\beta`, the asymptotic
behavior is

.. math::

    \Phi_L(L)
    \propto
    \begin{cases}
    x^\alpha, & x\rightarrow 0, \\
    x^\beta, & x\rightarrow\infty.
    \end{cases}

Thus :math:`\alpha` controls the faint end and :math:`\beta`
controls the bright end.

The expression is symmetric under exchanging the two slopes.

Their physical interpretation therefore depends on their ordering.

At the characteristic magnitude,

.. math::

    \Phi_M(M_\star)
    =
    \frac{0.4\ln(10)\phi_\star}{2}.

The normalization differs by a factor of two from that of a single
power law evaluated at the same characteristic magnitude.

For the conventional slope ordering, the total number density
converges when

.. math::

    \alpha>-1,
    \qquad
    \beta<-1.

The model is implemented by
:func:`lfkit.models.double_power_law_lf`.


Broken power law
~~~~~~~~~~~~~~~~

A broken power law describes two regimes joined at a sharp
transition.

.. math::

    \Phi_M(M)
    =
    0.4\ln(10)\phi_\star
    \begin{cases}
    x^{\alpha_{\mathrm{faint}}+1}, & x<1, \\
    x^{\alpha_{\mathrm{bright}}+1}, & x\geq 1.
    \end{cases}

The two branches have the same value at the transition.

The luminosity function is therefore continuous, but its derivative
is generally discontinuous.

Unlike the smooth double power law, its normalization at the
transition is

.. math::

    \Phi_M(M_\star)=0.4\ln(10)\phi_\star.

The total number density converges when

.. math::

    \alpha_{\mathrm{faint}}>-1,
    \qquad
    \alpha_{\mathrm{bright}}<-1.

Under these conditions,

.. math::

    n
    =
    \phi_\star
    \left[
        \frac{1}{\alpha_{\mathrm{faint}}+1}
        -
        \frac{1}{\alpha_{\mathrm{bright}}+1}
    \right].

The model is implemented by
:func:`lfkit.models.broken_power_law_lf`.


Logarithmic normalization
~~~~~~~~~~~~~~~~~~~~~~~~~

The logarithmically normalized power law uses

.. math::

    \phi_\star=10^\eta,

where :math:`\eta=\log_{10}\phi_\star`.

The logarithm is taken of the numerical value of the
normalization in the adopted number density units.

The resulting luminosity function is

.. math::

    \Phi_M(M)
    =
    0.4\ln(10)10^\eta x^{\alpha+1}.

This is a reparameterization of the single power law rather than
a distinct functional family.

Logarithmic normalization is useful when the amplitude spans
several orders of magnitude or when a strictly positive
normalization is required.

The model is implemented by
:func:`lfkit.models.log_power_law_lf`.


Saunders luminosity functions
-----------------------------

Standard Saunders function
~~~~~~~~~~~~~~~~~~~~~~~~~~

The Saunders luminosity function, introduced by
:cite:t:`saunders1990`, combines a faint-end power law
with a logarithmic bright-end cutoff.

It was introduced to describe infrared galaxy luminosity functions
whose bright-end behavior differs from the exponential suppression
of the Schechter function.

LFKit uses the magnitude-space expression

.. math::

    \Phi_M(M)
    =
    0.4\ln(10)\phi_\star
    x^\alpha
    \exp\left[
        -\frac{\log_{10}^2(1+x)}{2\sigma^2}
    \right].

The corresponding luminosity-space expression is

.. math::

    \Phi_L(L)
    =
    \frac{\phi_\star}{L_\star}
    x^{\alpha-1}
    \exp\left[
        -\frac{\log_{10}^2(1+x)}{2\sigma^2}
    \right].

The parameter :math:`\sigma>0` controls the width of the
logarithmic cutoff.

At the faint end,

.. math::

    \Phi_M(M)\propto x^\alpha.

The exponent convention therefore differs from the Schechter
parameterization, where the magnitude-space faint-end exponent
is :math:`\alpha+1`.

In the original Saunders convention, the faint-end factor is
:math:`x^{1-\alpha_{\mathrm{S}}}`.

The corresponding LFKit parameter is

.. math::

    \alpha=1-\alpha_{\mathrm{S}}.

When comparing normalizations between publications, the density
convention per magnitude, per logarithmic luminosity, or per unit
luminosity must also be taken into account.

At high luminosities,

.. math::

    \log_{10}(1+x)\simeq\log_{10}x.

The bright-end suppression is therefore approximately Gaussian
in logarithmic luminosity.

It decreases faster than any power law but more slowly than a
standard exponential cutoff in luminosity.

The model is implemented by :func:`lfkit.models.saunders_lf`.


Generalized Saunders function
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

LFKit generalizes the logarithmic cutoff through a positive
exponent :math:`\beta`.

.. math::

    \Phi_M(M)
    =
    0.4\ln(10)\phi_\star
    x^\alpha
    \exp\left[
        -\left(
            \frac{\log_{10}(1+x)}
            {\sqrt{2}\sigma}
        \right)^\beta
    \right].

The standard Saunders function is recovered for :math:`\beta=2`.

The cutoff exponent modifies the asymptotic bright-end behavior.

For :math:`\beta>1`, the logarithmic cutoff eventually dominates
any power-law factor.

For :math:`\beta=1`, the bright-end suppression is asymptotically
a power law in luminosity.

For :math:`0<\beta<1`, the suppression is slower than any
negative power of luminosity.

Consequently, positivity of the cutoff exponent alone does not
guarantee convergence of every luminosity moment.

For a luminosity moment of order :math:`k`,

.. math::

    I_k
    =
    \int_0^\infty L^k\Phi_L(L)\,\mathrm{d}L,

convergence at the faint end requires

.. math::

    \alpha+k>0.

At the bright end, the convergence conditions depend on the
cutoff exponent:

* For :math:`\beta>1`, the bright-end integral converges for
  every finite real :math:`k`.
* For :math:`\beta=1`, convergence requires

  .. math::

      \alpha+k
      <
      \frac{1}{\sqrt{2}\sigma\ln(10)}.

* For :math:`0<\beta<1`, convergence requires
  :math:`\alpha+k\leq 0`.

For :math:`0<\beta<1`, the faint-end and bright-end convergence
conditions cannot be satisfied simultaneously over the entire
positive luminosity domain.

The moments may nevertheless be finite over restricted
luminosity intervals.

The model is implemented by
:func:`lfkit.models.generalized_saunders_lf`.


Double Saunders function
~~~~~~~~~~~~~~~~~~~~~~~~

A double Saunders luminosity function is a sum of two independently
parametrized standard Saunders components,

.. math::

    \Phi_M(M)
    =
    \Phi_{M,1}(M)+\Phi_{M,2}(M).

Each component has its own normalization, characteristic magnitude,
faint-end exponent, and logarithmic cutoff width.

This model is implemented by
:func:`lfkit.models.double_saunders_lf`.


Evolving luminosity functions
-----------------------------

Galaxy populations evolve with cosmic time.

LFKit supports several parameterizations of luminosity
and density evolution, including the prescription
introduced by :cite:t:`lin1999`.

A luminosity function can therefore depend explicitly on redshift,

.. math::

    \Phi_M(M,z)
    =
    \Phi_M\left(M;\boldsymbol{\theta}(z)\right),

where :math:`\boldsymbol{\theta}(z)` denotes the evolving model
parameters.

For a Schechter luminosity function,

.. math::

    \boldsymbol{\theta}(z)
    =
    \left(
        \phi_\star(z),
        M_\star(z),
        \alpha(z)
    \right).

The evolving model is

.. math::

    \Phi_M(M,z)
    =
    0.4\ln(10)\phi_\star(z)
    x(M,z)^{\alpha(z)+1}
    \exp[-x(M,z)],

with

.. math::

    x(M,z)
    =
    10^{-0.4[M-M_\star(z)]}.

The normalization, characteristic magnitude, and faint-end slope
may evolve independently.

Density evolution changes the overall abundance of the population.

Characteristic magnitude evolution changes its luminosity scale.

Slope evolution changes the relative abundance of faint and bright
galaxies.

These effects need not be statistically independent when fitting
luminosity functions to observations.

The evolving Schechter model is implemented by
:func:`lfkit.models.evolving_schechter`.

LFKit also provides an evolving Saunders model with

.. math::

    \phi_\star(z)=\phi_\star(0)(1+z)^p,

and

.. math::

    M_\star(z)=M_\star(0)-qz.

Positive :math:`q` corresponds to a brighter characteristic
magnitude at higher redshift.

This model is implemented by
:func:`lfkit.models.evolving_saunders_lf`.

More general parameter evolution models are described in
:doc:`parameters_overview`.

When using evolving luminosity functions together with photometric
evolution corrections, the adopted luminosity convention must be
specified consistently.

Applying both prescriptions to describe the same luminosity
evolution can double-count the physical effect.


Composite luminosity functions
------------------------------

A composite luminosity function represents a superposition of
multiple population components.

.. math::

    \Phi_{\mathrm{comp}}(M)
    =
    \sum_{i=1}^{N}
    \Phi_i(M).

The components may belong to different mathematical families.

For example, a Gaussian component may describe a localized
population, while a Schechter component describes a broader
population with a power-law faint end.

Composite luminosity functions are useful for modeling

* Red and blue galaxy populations.
* Central and satellite galaxies.
* Multiple morphological or spectral populations.
* Populations with distinct characteristic luminosities.

For physically distinct populations, the components should describe
disjoint galaxy samples if their sum is interpreted as the total
galaxy abundance.

Otherwise, overlapping populations may be counted more than once.

Integration is linear,

.. math::

    \int
    \Phi_{\mathrm{comp}}(M)\,\mathrm{d}M
    =
    \sum_{i=1}^{N}
    \int\Phi_i(M)\,\mathrm{d}M.

The same property holds for weighted integrals with a common
weight function.

Composite luminosity functions are implemented by
:func:`lfkit.models.composite_lf`.


Luminosity cutoff modifiers
---------------------------

An existing luminosity function can be modified by multiplying
it by a luminosity-dependent suppression term.

LFKit provides the modifier

.. math::

    C(L)
    =
    \exp\left[
        -A\left(\frac{L}{L_\star}\right)^p
    \right],

where :math:`A\geq 0` and :math:`p>0`.

The modified luminosity function is

.. math::

    \Phi_{\mathrm{mod}}(M)
    =
    \Phi_{\mathrm{base}}(M)
    \exp(-Ax^p).

The original model is recovered for :math:`A=0`.

For a positive cutoff amplitude, the modifier suppresses the
bright population while approaching unity at the faint end.

Applying this modifier to a single power law with :math:`A=1`
and the same characteristic luminosity produces a generalized
Schechter function.

Applying it to an existing Schechter function introduces an
additional cutoff,

.. math::

    \Phi_{\mathrm{mod}}(M)
    \propto
    x^{\alpha+1}\exp(-x-Ax^p).

This is not equivalent to replacing the original exponential
cutoff with a new cutoff power.

The distinction is important when constructing modified
luminosity function models.

The modifier does not renormalize the resulting luminosity
function.

It is implemented by
:func:`lfkit.models.apply_luminosity_cutoff`.


Non-parametric luminosity functions
-----------------------------------

Non-parametric luminosity functions describe populations through
tabulated or binned measurements rather than an assumed analytic
functional form.


Tabulated luminosity functions
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A tabulated luminosity function is specified by a set of magnitude
coordinates and corresponding differential number densities,

.. math::

    \left\{M_i,\Phi_i\right\}_{i=1}^{N}.

Between adjacent grid points, linear interpolation gives

.. math::

    \Phi_M(M)
    =
    (1-t)\Phi_i+t\Phi_{i+1},

where

.. math::

    t=\frac{M-M_i}{M_{i+1}-M_i}.

Alternatively, interpolation can be performed in logarithmic
density,

.. math::

    \log_{10}\Phi_M(M)
    =
    (1-t)\log_{10}\Phi_i
    +
    t\log_{10}\Phi_{i+1}.

Equivalently,

.. math::

    \Phi_M(M)
    =
    \Phi_i^{1-t}\Phi_{i+1}^{t}.

Logarithmic interpolation requires strictly positive tabulated
values.

It can be particularly useful when the luminosity function varies
over several orders of magnitude.

Neither interpolation convention guarantees preservation of the
integrated abundance of the underlying population.

The accuracy depends on the grid resolution and the shape of the
luminosity function.

The interpolated function is continuous inside the tabulated
domain, but its derivative is generally discontinuous at the
grid points.

Outside the supplied domain, LFKit assigns a configurable fill
value, which defaults to zero.

The model is implemented by :func:`lfkit.models.tabulated_lf`.


Binned luminosity functions
~~~~~~~~~~~~~~~~~~~~~~~~~~~

A binned luminosity function assigns a constant differential
number density to each magnitude interval,

.. math::

    \Phi_M(M)=\Phi_i,
    \qquad
    M_i\leq M<M_{i+1}.

The supplied values represent differential number densities rather
than integrated counts.

For a bin of width

.. math::

    \Delta M_i=M_{i+1}-M_i,

the corresponding integrated number density is

.. math::

    n_i=\Phi_i\Delta M_i.

For a collection of complete bins, the total number density is

.. math::

    n=\sum_i\Phi_i\Delta M_i.

Binned luminosity functions are generally discontinuous at their
bin boundaries.

Numerical integration accuracy therefore depends on the integration
resolution and the alignment of the integration grid with the
bin boundaries.

LFKit uses left-inclusive and right-exclusive intervals, including
the final bin.

The model is implemented by :func:`lfkit.models.binned_lf`.


Conditional non-parametric luminosity functions
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Tabulated and binned representations can also depend on an
additional physical coordinate :math:`c`.

Examples include redshift, halo mass, stellar mass, and comoving
distance.

The physical interpretation and units of a conditional luminosity
function depend on the conditioning variable and the adopted
normalization convention.

For example, a redshift-dependent luminosity function may describe
a comoving number density per magnitude, whereas a halo-mass
conditional luminosity function may describe the expected number
of galaxies per halo per magnitude.

A conditional tabulated luminosity function is specified by

.. math::

    \Phi_{ji}=\Phi_M(M_i\mid c_j).

LFKit performs bilinear interpolation over the magnitude and
conditioning coordinates.

Interpolation can be performed either directly in the luminosity
function values or in their logarithms.

A conditional binned luminosity function instead assigns a
constant density within each two-dimensional bin,

.. math::

    \Phi_M(M\mid c)=\Phi_{ji},

for

.. math::

    M_i\leq M<M_{i+1},

and

.. math::

    c_j\leq c<c_{j+1}.

These representations are implemented by
:func:`lfkit.models.conditional_tabulated_lf` and
:func:`lfkit.models.conditional_binned_lf`.


Apparent magnitude interfaces
-----------------------------

Luminosity functions are intrinsically defined in rest-frame
luminosity or absolute magnitude space.

For an observed apparent magnitude, the corresponding absolute
magnitude is obtained from

.. math::

    M=m-\mu(z)-k(z)-e(z),

where :math:`\mu` is the distance modulus, :math:`k` is the
k-correction, and :math:`e` is the evolution correction.

LFKit provides apparent-magnitude interfaces for the standard,
evolving, and double Schechter luminosity functions.

These interfaces perform the photometric conversion before
evaluating the underlying absolute-magnitude luminosity function.

They do not, by themselves, compute observed galaxy counts per
unit solid angle or redshift.

Such predictions additionally require a cosmological volume
element and an appropriate survey selection model.

The photometric conventions are described in
:doc:`photometry_overview` and :doc:`corrections_overview`.
