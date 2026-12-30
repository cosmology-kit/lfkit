r"""Schechter luminosity function models.

This module provides standalone functions for evaluating Schechter based
luminosity function models in rest frame absolute magnitude space.

Functions with names ending in ``_from_m`` are convenience wrappers that accept
apparent magnitude values, convert them to absolute magnitude values, and then
evaluate the corresponding Schechter model.

Implemented models:
    - Standard Schechter luminosity function
    - Evolving Schechter luminosity function
    - Double Schechter luminosity function
    - Cumulative standard and evolving Schechter number densities
"""

from __future__ import annotations

import warnings
from collections.abc import Mapping

import numpy as np
from scipy.integrate import quad
from scipy.special import exp1, gamma, gammainc, gammaincc

from lfkit.parameters.evolution import evaluate_lf_parameters
from lfkit.photometry.luminosities import luminosity_ratio
from lfkit.photometry.magnitudes import absolute_magnitude
from lfkit.utils.types import Cosmology, FloatArray, FloatInput, ParameterValue
from lfkit.utils.validators import validate_array

__all__ = [
    "double_schechter",
    "double_schechter_from_m",
    "evolving_schechter",
    "evolving_schechter_from_m",
    "multi_schechter",
    "schechter",
    "schechter_cumulative",
    "schechter_cumulative_evolving",
    "schechter_from_m",
    "truncated_schechter",
]


def schechter(
    absolute_mag: FloatInput,
    *,
    phi_star: ParameterValue,
    m_star: ParameterValue,
    alpha: ParameterValue,
    cutoff_power: ParameterValue = 1.0,
) -> FloatArray:
    r"""Return a Schechter luminosity function with a flexible bright-end cutoff.

    This computes

    .. math::

        \phi(M) = 0.4 \ln(10) \, \phi_\star \, x^{\alpha + 1} \exp(-x^p),

    where

    .. math::

        x = 10^{-0.4 (M - M_\star)}.

    Args:
        absolute_mag: Absolute magnitude value(s).
        phi_star: Schechter normalization.
        m_star: Characteristic magnitude.
        alpha: Faint-end slope. Can be a scalar or array-like.
        cutoff_power: Positive bright-end cutoff exponent p. The default
            of one recovers the standard Schechter form.

    Returns:
        NumPy array of luminosity function values evaluated at
        ``absolute_mag``.
    """
    x = luminosity_ratio(absolute_mag, m_star)
    # avoid x=0 issues
    x = np.clip(x, 1e-300, None)

    phi_star_arr = validate_array(phi_star, name="phi_star")
    alpha_arr = validate_array(alpha, name="alpha")
    cutoff_power_arr = validate_array(cutoff_power, name="cutoff_power")

    if np.any(cutoff_power_arr <= 0.0):
        raise ValueError("cutoff_power must be positive.")

    if np.any(phi_star_arr < 0):
        raise ValueError("phi_star must be non-negative.")

    if np.any(phi_star_arr == 0):
        warnings.warn("phi_star is zero; LF will be identically zero.", stacklevel=2)

    prefactor = 0.4 * np.log(10.0) * phi_star_arr

    with np.errstate(over="ignore"):
        cutoff = np.exp(-(x**cutoff_power_arr))

    phi = prefactor * x ** (alpha_arr + 1.0) * cutoff

    return np.asarray(phi, dtype=float)


def evolving_schechter(
    absolute_mag: FloatInput,
    z: FloatInput,
    *,
    phi_model: str = "linear_p",
    phi_kwargs: Mapping[str, ParameterValue] | None = None,
    m_star_model: str = "linear_q",
    m_star_kwargs: Mapping[str, ParameterValue] | None = None,
    alpha_model: str = "constant",
    alpha_kwargs: Mapping[str, ParameterValue] | None = None,
    cutoff_power: ParameterValue = 1.0,
) -> FloatArray:
    r"""Return an evolving Schechter luminosity function in magnitude space.

    This evaluates

    .. math::

        \phi(M, z) = 0.4 \ln(10) \, \phi_\star(z) \, x(M, z)^{\alpha(z) + 1} \exp(-x(M, z)^\gamma),

    where ``cutoff_power`` specifies the exponent :math:`\gamma`, and

    .. math::

        x(M, z) = 10^{-0.4 (M - M_\star(z))}.

    Args:
        absolute_mag: Absolute magnitude value(s).
        z: Redshift value or array-like of redshift values.
        phi_model: Evolution model for ``phi_star``.
        phi_kwargs: Keyword arguments passed to the selected
            ``phi_star`` evolution model.
        m_star_model: Evolution model for ``M_star``.
        m_star_kwargs: Keyword arguments passed to the selected
            ``M_star`` evolution model.
        alpha_model: Evolution model for ``alpha``.
        alpha_kwargs: Keyword arguments passed to the selected
            ``alpha`` evolution model.
        cutoff_power: Positive power of the exponential cutoff.

    Returns:
        NumPy array of luminosity function values evaluated at
        ``absolute_mag`` and ``z``.

    Raises:
        ValueError: If an unsupported evolution model is requested.
    """
    phi_star, m_star, alpha = evaluate_lf_parameters(
        z,
        phi_model=phi_model,
        phi_kwargs=phi_kwargs,
        m_star_model=m_star_model,
        m_star_kwargs=m_star_kwargs,
        alpha_model=alpha_model,
        alpha_kwargs=alpha_kwargs,
    )

    return schechter(
        absolute_mag,
        phi_star=phi_star,
        m_star=m_star,
        alpha=alpha,
        cutoff_power=cutoff_power,
    )


def double_schechter(
    absolute_mag: FloatInput,
    *,
    phi_star: ParameterValue,
    m_star: ParameterValue,
    alpha: float,
    beta: float,
    m_transition: ParameterValue,
) -> FloatArray:
    r"""Return a double-power law Schechter luminosity function in magnitude space.

    This implements the Loveday/GAMA-style faint-end extension

    .. math::

        \phi(L) = \frac{\phi_\star}{L_\star} (L/L_\star)^\alpha \exp(-L/L_\star)
                 \times \left[1 + (L/L_t)^\beta\right]

    converted into a per-magnitude luminosity function.

    Since

    .. math::

        \phi(M) = \phi(L)\left|\frac{dL}{dM}\right|

    and

    .. math::

        \frac{dL}{dM} = -0.4 \ln(10) \, L,

    the magnitude-space form becomes

    .. math::

        \phi(M) = 0.4 \ln(10) \, \phi_\star \, x^{\alpha + 1} \exp(-x)
                 \times \left[1 + (x / x_t)^\beta\right]

    with :math:`x = L/L_\star` and :math:`x_t = L_t/L_\star`.

    Args:
        absolute_mag: Absolute magnitude value(s).
        phi_star: Overall normalization.
        m_star: Characteristic magnitude M_star.
        alpha: Bright/intermediate faint-end slope parameter.
        beta: Additional faint-end slope modifier.
        m_transition: Transition magnitude M_t corresponding to L_t.

    Returns:
        NumPy array of luminosity function values evaluated at
        ``absolute_mag``.
    """
    absolute_mag = validate_array(absolute_mag, name="absolute_mag")
    phi_star_arr = validate_array(phi_star, name="phi_star")
    alpha_arr = validate_array(alpha, name="alpha")
    beta_arr = validate_array(beta, name="beta")

    if np.any(phi_star_arr == 0):
        warnings.warn(
            "phi_star is zero; LF will be identically zero.",
            stacklevel=2,
        )

    if np.any(phi_star_arr < 0):
        raise ValueError("phi_star must be non-negative.")

    if np.any(~np.isfinite(alpha_arr)):
        raise ValueError("alpha must be finite.")

    if np.any(~np.isfinite(beta_arr)):
        raise ValueError("beta must be finite.")

    x = luminosity_ratio(absolute_mag, m_star)
    x_t = luminosity_ratio(m_transition, m_star)

    # prevent division blow-up
    x_t = np.clip(x_t, 1e-300, None)

    prefactor = 0.4 * np.log(10.0) * phi_star_arr
    modifier = 1.0 + (x / x_t) ** beta_arr

    return np.asarray(
        prefactor * x ** (alpha_arr + 1.0) * np.exp(-x) * modifier,
        dtype=float,
    )


def schechter_from_m(
    cosmo_obj: Cosmology,
    z: FloatInput,
    apparent_mag: FloatInput,
    *,
    phi_star: ParameterValue,
    m_star: ParameterValue,
    alpha: ParameterValue,
    cutoff_power: ParameterValue = 1.0,
    h: float | None = None,
    k_correction: ParameterValue | None = None,
    e_correction: ParameterValue | None = None,
) -> FloatArray:
    r"""Return the standard Schechter luminosity function from apparent magnitudes.

    This uses

    .. math::

        M = m - \mu - k - e,

    followed by

    .. math::

        \phi(M) = 0.4 \ln(10) \, \phi_\star \, x^{\alpha + 1} \exp(-x^\gamma),

    where ``cutoff_power`` specifies the exponent :math:`\gamma`, and

    .. math::

        x = 10^{-0.4 (M - M_\star)}.

    This is a convenience wrapper; the luminosity function itself is still
    defined and evaluated in rest-frame absolute magnitude space.

    Args:
        cosmo_obj: An Astropy or PyCCL cosmology object.
        z: Redshift value or array-like of redshift values.
        apparent_mag: Observed apparent magnitude value(s), which are
            converted to rest-frame absolute magnitudes before LF evaluation.
        phi_star: Schechter normalization.
        m_star: Characteristic magnitude.
        alpha: Faint-end slope.
        cutoff_power: Positive power of the exponential cutoff.
        h: Optional dimensionless Hubble parameter used in the
            distance-modulus convention.
        k_correction: Optional k-correction term(s).
        e_correction: Optional e-correction term(s).

    Returns:
        NumPy array of luminosity function values corresponding to the
        supplied apparent magnitudes.
    """
    z = validate_array(z, name="z")

    if np.any(z < 0):
        raise ValueError("Redshift z must be >= 0.")

    abs_mag = absolute_magnitude(
        cosmo_obj,
        z,
        apparent_mag,
        h=h,
        k_correction=k_correction,
        e_correction=e_correction,
    )

    abs_mag = validate_array(abs_mag, name="abs_mag")

    return schechter(
        abs_mag,
        phi_star=phi_star,
        m_star=m_star,
        alpha=alpha,
        cutoff_power=cutoff_power,
    )


def evolving_schechter_from_m(
    cosmo_obj: Cosmology,
    z: FloatInput,
    apparent_mag: FloatInput,
    *,
    phi_model: str = "linear_p",
    phi_kwargs: Mapping[str, ParameterValue] | None = None,
    m_star_model: str = "linear_q",
    m_star_kwargs: Mapping[str, ParameterValue] | None = None,
    alpha_model: str = "constant",
    alpha_kwargs: Mapping[str, ParameterValue] | None = None,
    cutoff_power: ParameterValue = 1.0,
    h: float | None = None,
    k_correction: ParameterValue | None = None,
    e_correction: ParameterValue | None = None,
) -> FloatArray:
    r"""Return an evolving Schechter luminosity function from apparent magnitudes.

    This uses

    .. math::

        M = m - \mu - k - e,

    followed by

    .. math::

        \phi(M, z) = 0.4 \ln(10) \, \phi_\star(z) \, x(M, z)^{\alpha(z) + 1} \exp(-x(M, z)^\gamma),

    where ``cutoff_power`` specifies the exponent :math:`\gamma`, and

    .. math::

        x(M, z) = 10^{-0.4 (M - M_\star(z))}.

    Args:
        cosmo_obj: An Astropy or PyCCL cosmology object.
        z: Redshift value or array-like of redshift values.
        apparent_mag: Apparent magnitude value(s).
        phi_model: Evolution model for ``phi_star``.
        phi_kwargs: Keyword arguments passed to the selected
            ``phi_star`` evolution model.
        m_star_model: Evolution model for ``M_star``.
        m_star_kwargs: Keyword arguments passed to the selected
            ``M_star`` evolution model.
        alpha_model: Evolution model for ``alpha``.
        alpha_kwargs: Keyword arguments passed to the selected
            ``alpha`` evolution model.
        cutoff_power: Positive power of the exponential cutoff.
        h: Optional dimensionless Hubble parameter used in the
            distance-modulus convention.
        k_correction: Optional k-correction term(s).
        e_correction: Optional e-correction term(s).

    Returns:
        NumPy array of luminosity function values corresponding to the
        supplied apparent magnitudes.
    """
    z = validate_array(z, name="z")
    m_star_kwargs_dict: dict[str, ParameterValue] = (
        {} if m_star_kwargs is None else dict(m_star_kwargs)
    )

    if np.any(z < 0):
        raise ValueError("Redshift z must be >= 0.")

    q_value = m_star_kwargs_dict.get("q", 0.0)
    has_nonzero_q = bool(np.any(np.asarray(q_value) != 0.0))

    if (m_star_model == "linear_q") and has_nonzero_q and (e_correction is not None):
        warnings.warn(
            "You are using an evolving LF with m_star_model='linear_q' "
            "and also providing an e_correction. This may double-count "
            "luminosity evolution.",
            UserWarning,
            stacklevel=2,
        )

    abs_mag = absolute_magnitude(
        cosmo_obj,
        z,
        apparent_mag,
        h=h,
        k_correction=k_correction,
        e_correction=e_correction,
    )

    abs_mag = validate_array(abs_mag, name="abs_mag")

    return evolving_schechter(
        abs_mag,
        z,
        phi_model=phi_model,
        phi_kwargs=phi_kwargs,
        m_star_model=m_star_model,
        m_star_kwargs=m_star_kwargs_dict,
        alpha_model=alpha_model,
        alpha_kwargs=alpha_kwargs,
        cutoff_power=cutoff_power,
    )


def double_schechter_from_m(
    cosmo_obj: Cosmology,
    z: FloatInput,
    apparent_mag: FloatInput,
    *,
    phi_star: ParameterValue,
    m_star: ParameterValue,
    alpha: float,
    beta: float,
    m_transition: ParameterValue,
    h: float | None = None,
    k_correction: ParameterValue | None = None,
    e_correction: ParameterValue | None = None,
) -> FloatArray:
    r"""Return a double-power law Schechter luminosity function from apparent magnitudes.

    This uses

    .. math::

        M = m - \mu - k - e,

    followed by

    .. math::

        \phi(M) = 0.4 \ln(10) \, \phi_\star \, x^{\alpha + 1} \exp(-x)
                 \times \left[1 + (x / x_t)^\beta\right],

    where

    .. math::

        x = 10^{-0.4 (M - M_\star)}

    .. math::

        x_t = 10^{-0.4 (M_t - M_\star)}.

    Args:
        cosmo_obj: An Astropy or PyCCL cosmology object.
        z: Redshift value or array-like of redshift values.
        apparent_mag: Apparent magnitude value(s).
        phi_star: Overall normalization.
        m_star: Characteristic magnitude M_star.
        alpha: Bright/intermediate faint-end slope parameter.
        beta: Additional faint-end slope modifier.
        m_transition: Transition magnitude M_t.
        h: Optional dimensionless Hubble parameter used in the
            distance-modulus convention.
        k_correction: Optional k-correction term(s).
        e_correction: Optional e-correction term(s).

    Returns:
        NumPy array of luminosity function values corresponding to the
        supplied apparent magnitudes.
    """
    z = validate_array(z, name="z")

    if np.any(z < 0):
        raise ValueError("Redshift z must be >= 0.")

    abs_mag = absolute_magnitude(
        cosmo_obj,
        z,
        apparent_mag,
        h=h,
        k_correction=k_correction,
        e_correction=e_correction,
    )

    abs_mag = validate_array(abs_mag, name="abs_mag")

    return double_schechter(
        abs_mag,
        phi_star=phi_star,
        m_star=m_star,
        alpha=alpha,
        beta=beta,
        m_transition=m_transition,
    )


def _cumulative_schechter_density(
    x_lim: FloatInput,
    phi_star: FloatInput,
    alpha: FloatInput,
    *,
    brighter_than: bool,
) -> FloatArray:
    """Evaluate cumulative Schechter densities for convergent magnitude ranges.

    Args:
        x_lim: Positive luminosity threshold in units of L_star.
        phi_star: Non-negative Schechter normalization.
        alpha: Finite faint-end slope.
        brighter_than: Whether to integrate above the luminosity threshold.

    Returns:
        Cumulative number densities with broadcast-compatible shapes.

    Raises:
        ValueError: If the normalization or slope is invalid, or the
            requested faint-end integral diverges.
    """
    x, normalization, slope = np.broadcast_arrays(
        validate_array(x_lim, name="x_lim"),
        validate_array(phi_star, name="phi_star"),
        validate_array(alpha, name="alpha"),
    )

    if np.any(x <= 0.0):
        raise ValueError("x_lim must be positive.")

    if np.any(normalization < 0.0):
        raise ValueError("phi_star must be non-negative.")

    shape = slope + 1.0

    if not brighter_than:
        if np.any(shape <= 0.0):
            raise ValueError(
                "Fainter-than cumulative Schechter density diverges for alpha <= -1."
            )

        return np.asarray(
            normalization * gamma(shape) * gammainc(shape, x),
            dtype=np.float64,
        )

    result = np.zeros_like(x, dtype=np.float64)

    positive = (shape > 0.0) & (normalization > 0.0)
    zero = (shape == 0.0) & (normalization > 0.0)
    negative = (shape < 0.0) & (normalization > 0.0)

    result[positive] = (
        normalization[positive]
        * gamma(shape[positive])
        * gammaincc(shape[positive], x[positive])
    )

    result[zero] = normalization[zero] * exp1(x[zero])

    def tail_integrand(u, s, tail_lower):
        return np.exp((s - 1.0) * np.log1p(u / tail_lower) - u)

    def log_integrand(log_t, s):
        return np.exp(s * log_t - np.exp(log_t))

    for index in np.flatnonzero(negative):
        lower = float(x.flat[index])
        s = float(shape.flat[index])

        tail_lower = max(lower, 1.0)
        tail_scale = np.exp((s - 1.0) * np.log(tail_lower) - tail_lower)

        integral = (
            tail_scale
            * quad(
                tail_integrand,
                0.0,
                np.inf,
                args=(s, tail_lower),
                epsabs=0.0,
                epsrel=1e-10,
            )[0]
        )

        if lower < 1.0:
            integral += quad(
                log_integrand,
                np.log(lower),
                0.0,
                args=(s,),
                epsabs=0.0,
                epsrel=1e-10,
            )[0]

        result.flat[index] = normalization.flat[index] * integral

    return result


def schechter_cumulative(
    magnitude_limit: FloatInput,
    *,
    phi_star: float,
    m_star: float,
    alpha: float,
    brighter_than: bool = True,
) -> FloatArray:
    r"""Return the cumulative number density for a standard Schechter LF.

    For a magnitude threshold :math:`M_{\mathrm{lim}}`, define

    .. math::

        x_{\mathrm{lim}} = 10^{-0.4 (M_{\mathrm{lim}} - M_\star)}.

    Then the cumulative number density of galaxies brighter than
    the threshold is

    .. math::

        n(M < M_{\mathrm{lim}}) = \phi_\star \, \Gamma(\alpha + 1, x_{\mathrm{lim}}),

    Then the cumulative number density of galaxies fainter than
    the threshold is

    .. math::

        n(M > M_{\mathrm{lim}}) = \phi_\star \, \gamma(\alpha + 1, x_{\mathrm{lim}}).

    Here :math:`\Gamma(s, x)` and :math:`\gamma(s, x)` are the upper
    and lower incomplete gamma functions, respectively.

    The brighter-than integral converges for any finite faint-end
    slope at a finite magnitude threshold. The fainter-than integral
    converges only for :math:`\alpha > -1`.

    Note:
        This helper applies to the standard Schechter form with
        an exponential bright-end cutoff. For other luminosity
        function forms, use numerical integration.

    Args:
        magnitude_limit: Magnitude threshold(s).
        phi_star: Schechter normalization.
        m_star: Characteristic magnitude.
        alpha: Faint-end slope.
        brighter_than: If True, return number density brighter than
            the threshold. If False, return number density fainter
            than the threshold.

    Returns:
        NumPy array of cumulative number densities for the supplied
        magnitude threshold(s).

    Raises:
        ValueError: If the parameters are invalid or the requested
            fainter-than integral diverges.
    """
    m_lim = validate_array(magnitude_limit, name="m_lim")
    x_lim = luminosity_ratio(m_lim, m_star)
    x_lim = np.clip(x_lim, 1e-300, 1e300)

    return _cumulative_schechter_density(
        x_lim,
        phi_star,
        alpha,
        brighter_than=brighter_than,
    )


def schechter_cumulative_evolving(
    magnitude_limit: FloatInput,
    z: FloatInput,
    *,
    phi_model: str = "linear_p",
    phi_kwargs: Mapping[str, ParameterValue] | None = None,
    m_star_model: str = "linear_q",
    m_star_kwargs: Mapping[str, ParameterValue] | None = None,
    alpha_model: str = "constant",
    alpha_kwargs: Mapping[str, ParameterValue] | None = None,
    brighter_than: bool = True,
) -> FloatArray:
    r"""Return the cumulative number density for an evolving Schechter LF.

    For a magnitude threshold :math:`M_{\mathrm{lim}}`, define

    .. math::

        x_{\mathrm{lim}} = 10^{-0.4 (M_{\mathrm{lim}} - M_\star(z))}.

    Then the cumulative number density of galaxies brighter than the
    threshold is

    .. math::

        n(< M_{\mathrm{lim}}, z) = \phi_\star(z) \, \Gamma(\alpha(z) + 1, x_{\mathrm{lim}}),

    Then the cumulative number density of galaxies fainter than
    the threshold is

    .. math::

        n(M > M_{\mathrm{lim}}, z) = \phi_\star(z) \, \gamma(\alpha(z) + 1, x_{\mathrm{lim}}).

    Here :math:`\Gamma(s, x)` and :math:`\gamma(s, x)` are the upper
    and lower incomplete gamma functions, respectively.

    The brighter-than integral converges for any finite evolved
    faint-end slope at a finite magnitude threshold. The fainter-than
    integral requires :math:`\alpha(z) > -1` at every supplied redshift.

    Args:
        magnitude_limit: Magnitude threshold(s).
        z: Redshift value or array-like of redshift values.
        phi_model: Evolution model for ``phi_star``.
        phi_kwargs: Keyword arguments passed to the selected
            ``phi_star`` evolution model.
        m_star_model: Evolution model for ``M_star``.
        m_star_kwargs: Keyword arguments passed to the selected
            ``M_star`` evolution model.
        alpha_model: Evolution model for ``alpha``.
        alpha_kwargs: Keyword arguments passed to the selected
            ``alpha`` evolution model.
        brighter_than: If True, return number density brighter than
            the threshold. If False, return number density fainter
            than the threshold.

    Returns:
        NumPy array of cumulative number densities evaluated at the
        supplied magnitude threshold(s) and redshift(s).

    Raises:
        ValueError: If an unsupported evolution model is requested,
            the evolved parameters are invalid, or the requested
            fainter-than integral diverges.
    """
    m_lim = validate_array(magnitude_limit, name="m_lim")

    phi_star, m_star, alpha = evaluate_lf_parameters(
        z,
        phi_model=phi_model,
        phi_kwargs=phi_kwargs,
        m_star_model=m_star_model,
        m_star_kwargs=m_star_kwargs,
        alpha_model=alpha_model,
        alpha_kwargs=alpha_kwargs,
    )

    x_lim = luminosity_ratio(m_lim, m_star)
    x_lim = np.clip(x_lim, 1e-300, 1e300)

    return _cumulative_schechter_density(
        x_lim,
        phi_star,
        alpha,
        brighter_than=brighter_than,
    )


def truncated_schechter(
    absolute_mag: FloatInput,
    *,
    phi_star: ParameterValue,
    m_star: ParameterValue,
    alpha: ParameterValue,
    m_bright: float | None = None,
    m_faint: float | None = None,
) -> FloatArray:
    r"""Return a Schechter luminosity function truncated outside magnitude limits."""
    absolute_mag_arr = validate_array(absolute_mag, name="absolute_mag")

    if (m_bright is not None) and (not np.isfinite(m_bright)):
        raise ValueError("m_bright must be finite when provided.")

    if (m_faint is not None) and (not np.isfinite(m_faint)):
        raise ValueError("m_faint must be finite when provided.")

    if (m_bright is not None) and (m_faint is not None) and (m_bright >= m_faint):
        raise ValueError("m_bright must be less than m_faint.")

    phi = schechter(
        absolute_mag_arr,
        phi_star=phi_star,
        m_star=m_star,
        alpha=alpha,
    )

    mask = np.ones_like(absolute_mag_arr, dtype=bool)

    if m_bright is not None:
        mask &= absolute_mag_arr >= m_bright

    if m_faint is not None:
        mask &= absolute_mag_arr <= m_faint

    return np.asarray(np.where(mask, phi, 0.0), dtype=float)


def multi_schechter(
    absolute_mag: FloatInput,
    *,
    phi_stars: FloatInput,
    m_stars: FloatInput,
    alphas: FloatInput,
) -> FloatArray:
    r"""Return a sum of Schechter luminosity function components."""
    absolute_mag_arr = validate_array(absolute_mag, name="absolute_mag")
    phi_stars_arr = validate_array(phi_stars, name="phi_stars")
    m_stars_arr = validate_array(m_stars, name="m_stars")
    alphas_arr = validate_array(alphas, name="alphas")

    if not (phi_stars_arr.shape == m_stars_arr.shape == alphas_arr.shape):
        raise ValueError("phi_stars, m_stars, and alphas must have matching shapes.")

    if phi_stars_arr.ndim != 1:
        raise ValueError("phi_stars, m_stars, and alphas must be 1D arrays.")

    if np.any(phi_stars_arr < 0):
        raise ValueError("phi_stars must be non-negative.")

    if np.any(phi_stars_arr == 0):
        warnings.warn(
            "At least one phi_star is zero; that component is identically zero.",
            stacklevel=2,
        )

    total = np.zeros_like(absolute_mag_arr, dtype=float)

    for phi_star, m_star, alpha in zip(
        phi_stars_arr,
        m_stars_arr,
        alphas_arr,
        strict=True,
    ):
        total += schechter(
            absolute_mag_arr,
            phi_star=phi_star,
            m_star=m_star,
            alpha=alpha,
        )

    return np.asarray(total, dtype=float)
