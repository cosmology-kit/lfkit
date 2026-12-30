"""Luminosity-function integration utilities.

This module provides generic numerical integrals of luminosity function
callables over finite absolute magnitude ranges.

The core API accepts a luminosity function callable with signature

    lf(absolute_mag, z)

where ``absolute_mag`` and ``z`` are NumPy arrays that can be broadcast
together. This keeps the integration machinery independent of any specific
luminosity function parameterization, catalog selection, or cosmology backend.

The helper ``_bind_lf`` converts model functions with fixed parameters into
this common callable form. Static luminosity functions that do not depend on
redshift can be wrapped with ``_bind_static_lf``.

These helpers are intentionally generic. Catalog completeness, LF-dependent
redshift densities, luminosity-density calculations, selection fractions, and
selection-weighted integrals can all call this module instead of duplicating
magnitude-grid logic.
"""

from __future__ import annotations

from collections.abc import Mapping
from functools import wraps
from inspect import Parameter, signature
from typing import Any

import numpy as np
from scipy.special import expit

from lfkit.parameters import evaluate_parameter_model
from lfkit.photometry.magnitudes import absolute_magnitude_from_luminosity_distance
from lfkit.utils.evaluators import evaluate_parameter
from lfkit.utils.integrators import integrate_between_variable_bounds
from lfkit.utils.numerics import safe_divide, safe_power10
from lfkit.utils.types import (
    ConditionalParameter,
    FloatArray,
    FloatInput,
    LuminosityFunction,
)
from lfkit.utils.validators import validate_array

__all__ = [
    "cumulative_number_density",
    "cumulative_selection_function",
    "integrated_luminosity_density",
    "integrated_number_density",
    "lf_weighted_average",
    "lf_weighted_integral",
    "luminosity_weight",
    "mean_luminosity",
    "selection_fraction",
    "selection_weighted_number_density",
    "smooth_magnitude_selection",
]


def _bind_lf(
    model_fn: LuminosityFunction,
    /,
    **params: Any,
) -> LuminosityFunction:
    """Bind model parameters to a redshift-dependent luminosity function.

    Args:
        model_fn: Redshift-dependent luminosity function.
        **params: Luminosity-function model parameters.

    Returns:
        Callable accepting absolute magnitude and redshift.
    """

    parameters = signature(
        model_fn,
        follow_wrapped=False,
    ).parameters

    redshift_param = parameters.get("z")

    if redshift_param is None:
        redshift_param = parameters.get("redshift")

    @wraps(model_fn)
    def lf(absolute_mag: FloatArray, z: FloatArray) -> FloatArray:
        if redshift_param is not None and redshift_param.kind is Parameter.KEYWORD_ONLY:
            return np.asarray(
                model_fn(
                    absolute_mag,
                    **{redshift_param.name: z},
                    **params,
                ),
                dtype=float,
            )

        return np.asarray(
            model_fn(absolute_mag, z, **params),
            dtype=float,
        )

    return lf


def _bind_static_lf(
    model_fn: LuminosityFunction,
    /,
    **params: Any,
) -> LuminosityFunction:
    """Adapt a static luminosity function for redshift-dependent integration.

    Args:
        model_fn: Redshift-independent luminosity function.
        **params: Luminosity-function model parameters.

    Returns:
        Callable accepting absolute magnitude and ignoring redshift.
    """

    @wraps(model_fn)
    def lf(absolute_mag: FloatArray, _z: FloatArray) -> FloatArray:
        return np.asarray(model_fn(absolute_mag, **params), dtype=float)

    return lf


def _resolve_lf(
    lf: LuminosityFunction,
    lf_kwargs: Mapping[str, Any] | None = None,
) -> LuminosityFunction:
    """Adapt a static or evolving LF to the common ``lf(M, z)`` interface.

    Args:
        lf: Any luminosity-function callable.
        lf_kwargs: Optional dictionary of model parameters.

    Returns:
        Callable accepting absolute magnitude and redshift.

    Raises:
        TypeError: If the model signature is unsupported or ambiguous.
    """
    if not callable(lf):
        raise TypeError("lf must be callable.")

    if lf_kwargs is not None and not isinstance(lf_kwargs, Mapping):
        raise TypeError("lf_kwargs must be a mapping or None.")

    params = dict(lf_kwargs or {})

    if getattr(lf, "_lfkit_conditional", False):
        return _bind_lf(lf, **params)

    try:
        model_signature = signature(lf, follow_wrapped=False)
    except (TypeError, ValueError) as exc:
        raise TypeError(
            "Cannot inspect LF signature. Supply a Python callable "
            "with an explicit signature."
        ) from exc

    parameters = model_signature.parameters
    redshift_param = parameters.get("z")

    if redshift_param is None:
        redshift_param = parameters.get("redshift")

    if redshift_param is not None:
        return _bind_lf(lf, **params)

    positional = [
        parameter
        for parameter in parameters.values()
        if parameter.kind
        in (
            Parameter.POSITIONAL_ONLY,
            Parameter.POSITIONAL_OR_KEYWORD,
        )
    ]

    if len(positional) == 1:
        return _bind_static_lf(lf, **params)

    if len(positional) == 2:
        return _bind_lf(lf, **params)

    raise TypeError(
        "Cannot determine whether LF is static or evolving. "
        "Expected lf(M, **params) or lf(M, z, **params)."
    )


def integrated_number_density(
    z: FloatInput,
    lf: LuminosityFunction,
    *,
    m_bright: FloatInput | None = None,
    m_faint: FloatInput | None = None,
    apparent_m_bright: FloatInput | None = None,
    apparent_m_faint: FloatInput | None = None,
    luminosity_distance_mpc: ConditionalParameter | None = None,
    luminosity_distance_kwargs: dict[str, Any] | None = None,
    h: float | None = None,
    k_correction: ConditionalParameter | None = None,
    k_correction_kwargs: dict[str, Any] | None = None,
    e_correction: ConditionalParameter | None = None,
    e_correction_kwargs: dict[str, Any] | None = None,
    n_m: int = 512,
    lf_kwargs: dict[str, Any] | None = None,
) -> FloatArray:
    r"""Return integrated number density from a luminosity function.

    This integrates a luminosity function over a finite absolute magnitude
    range. The bright and faint limits may be supplied directly as absolute
    magnitudes, converted from apparent magnitudes, or supplied as a mixture of
    both.

    Magnitudes are ordered so that more negative values are brighter. Apparent
    magnitude limits are converted to absolute magnitude limits at each
    redshift before integration.

    The integrated number density is

    .. math::

        n(z) =
        \int_{M_{\mathrm{bright}}(z)}^{M_{\mathrm{faint}}(z)}
        \phi(M,z)\,\mathrm{d}M.

    Empty or reversed magnitude intervals return zero.

    This allows apparent and absolute magnitude selections to be
    combined when defining a galaxy population.

    Args:
        z: Redshift value or array-like of redshift values.
        lf: Static or redshift-dependent luminosity function.
        m_bright: Bright absolute magnitude bound.
        m_faint: Faint absolute magnitude bound.
        apparent_m_bright: Bright apparent magnitude bound.
        apparent_m_faint: Faint apparent magnitude bound.
        luminosity_distance_mpc: Luminosity distance in Mpc, supplied as
            a scalar, array, or callable of redshift. Required when either
            apparent magnitude bound is supplied.
        luminosity_distance_kwargs: Optional keyword arguments for the
            luminosity-distance callable.
        h: Optional dimensionless Hubble parameter for h-scaled
            absolute magnitudes. If None, use physical absolute magnitudes.
        k_correction: Optional scalar, array, or callable k-correction.
        k_correction_kwargs: Optional keyword arguments for the
            k-correction callable.
        e_correction: Optional scalar, array, or callable evolution correction.
        e_correction_kwargs: Optional keyword arguments for the
            e-correction callable.
        n_m: Number of magnitude-grid points used for the integral.
        lf_kwargs: Optional dictionary of LF model parameters.

    Returns:
        NumPy array of number densities evaluated at ``z``.

    Raises:
        ValueError: If a bright or faint bound is missing, if both absolute and
            apparent values are supplied for the same bound, or if an apparent
            bound is supplied without a luminosity distance.
    """
    z_arr = validate_array(z, name="z")

    m_bright_resolved = _resolve_magnitude_window_bound(
        z_arr,
        absolute_mag=m_bright,
        apparent_mag=apparent_m_bright,
        luminosity_distance_mpc=luminosity_distance_mpc,
        luminosity_distance_kwargs=luminosity_distance_kwargs,
        h=h,
        k_correction=k_correction,
        k_correction_kwargs=k_correction_kwargs,
        e_correction=e_correction,
        e_correction_kwargs=e_correction_kwargs,
        bound_name="bright",
    )
    m_faint_resolved = _resolve_magnitude_window_bound(
        z_arr,
        absolute_mag=m_faint,
        apparent_mag=apparent_m_faint,
        luminosity_distance_mpc=luminosity_distance_mpc,
        luminosity_distance_kwargs=luminosity_distance_kwargs,
        h=h,
        k_correction=k_correction,
        k_correction_kwargs=k_correction_kwargs,
        e_correction=e_correction,
        e_correction_kwargs=e_correction_kwargs,
        bound_name="faint",
    )

    resolved_lf = _resolve_lf(lf, lf_kwargs)

    return _integrated_lf_between_bounds(
        z_arr,
        resolved_lf,
        m_lower=m_bright_resolved,
        m_upper=m_faint_resolved,
        n_m=n_m,
    )


def lf_weighted_integral(
    z: FloatInput,
    lf: LuminosityFunction,
    *,
    m_bright: FloatInput,
    m_faint: FloatInput,
    weight: ConditionalParameter,
    weight_kwargs: Mapping[str, Any] | None = None,
    n_m: int = 512,
    lf_kwargs: dict[str, Any] | None = None,
) -> FloatArray:
    r"""Return a weighted luminosity function integral.

    This computes

    .. math::

        I(z) = \int_{M_{\mathrm{bright}}(z)}^{M_{\mathrm{faint}}(z)}
               w(M, z)\,\phi(M, z)\,dM.

    Args:
        z: Redshift value or array-like of redshift values.
        lf: Static or redshift-dependent luminosity function.
        m_bright: Bright absolute magnitude bound. May be scalar or array-like.
        m_faint: Faint absolute magnitude bound. May be scalar or array-like.
        weight: Numerical weight or callable accepting absolute magnitude
            and redshift. Values may be positive, negative, or zero and
            must be finite and broadcastable to the magnitude-redshift grid.
        weight_kwargs: Optional keyword arguments for the weight callable.
        n_m: Number of magnitude-grid points used for the integral.
        lf_kwargs: Optional dictionary of luminosity-function model parameters.

    Returns:
        NumPy array of weighted LF integrals evaluated at ``z``.

    Raises:
        ValueError: If redshift values are negative, if the magnitude
            bounds are invalid, or if ``weight`` returns invalid values.
    """
    if weight is None:
        raise TypeError("weight must be a numerical value or callable.")

    resolved_lf = _resolve_lf(lf, lf_kwargs)

    return _integrated_lf_between_bounds(
        z,
        resolved_lf,
        m_lower=m_bright,
        m_upper=m_faint,
        n_m=n_m,
        weight=weight,
        weight_kwargs=weight_kwargs,
    )


def lf_weighted_average(
    z: FloatInput,
    lf: LuminosityFunction,
    *,
    m_bright: FloatInput,
    m_faint: FloatInput,
    weight: ConditionalParameter,
    weight_kwargs: Mapping[str, Any] | None = None,
    n_m: int = 512,
    lf_kwargs: dict[str, Any] | None = None,
) -> FloatArray:
    r"""Return a luminosity-function-weighted average.

    This computes

    .. math::

        \langle w \rangle_\phi(z) =
        \frac{\int w(M, z)\,\phi(M, z)\,dM}
             {\int \phi(M, z)\,dM}.

    Args:
        z: Redshift value or array-like of redshift values.
        lf: Static or redshift-dependent luminosity function.
        m_bright: Bright absolute magnitude bound.
        m_faint: Faint absolute magnitude bound.
        weight: Finite numerical weight or callable accepting magnitude
            and redshift. Signed weights are supported.
        weight_kwargs: Optional keyword arguments for the weight callable.
        n_m: Number of magnitude-grid points used for the integrals.
        lf_kwargs: Optional dictionary of LF model parameters.

    Returns:
        NumPy array of weighted averages, with zero returned where
        the integrated number density is zero.
    """
    weighted_density = lf_weighted_integral(
        z,
        lf,
        m_bright=m_bright,
        m_faint=m_faint,
        weight=weight,
        weight_kwargs=weight_kwargs,
        n_m=n_m,
        lf_kwargs=lf_kwargs,
    )
    number_density = integrated_number_density(
        z,
        lf,
        m_bright=m_bright,
        m_faint=m_faint,
        n_m=n_m,
        lf_kwargs=lf_kwargs,
    )

    return safe_divide(weighted_density, number_density)


def selection_weighted_number_density(
    z: FloatInput,
    lf: LuminosityFunction,
    *,
    m_bright: FloatInput,
    m_faint: FloatInput,
    selection: ConditionalParameter,
    selection_kwargs: Mapping[str, Any] | None = None,
    n_m: int = 512,
    lf_kwargs: dict[str, Any] | None = None,
) -> FloatArray:
    r"""Return number density weighted by a selection function.

    This computes

    .. math::

        n_{\mathrm{sel}}(z) =
        \int_{M_{\mathrm{bright}}(z)}^{M_{\mathrm{faint}}(z)}
        S(M, z)\,\phi(M, z)\,dM.

    Args:
        z: Redshift value or array-like of redshift values.
        lf: Static or redshift-dependent luminosity function.
        m_bright: Bright absolute magnitude bound. May be scalar or array-like.
        m_faint: Faint absolute magnitude bound. May be scalar or array-like.
        selection: Numerical selection probability or callable accepting
            absolute magnitude and redshift. Values must be finite and lie
            between zero and one, inclusive.
        selection_kwargs: Optional keyword arguments for the selection callable.
        n_m: Number of magnitude-grid points used for the integral.
        lf_kwargs: Optional dictionary of luminosity-function model parameters.

    Returns:
        NumPy array of selection-weighted number densities evaluated at ``z``.

    Raises:
        ValueError: If redshift values are negative, if the magnitude
            bounds are invalid, or if ``selection`` returns invalid values.
    """
    if selection is None:
        raise TypeError("selection must be a numerical value or callable.")

    resolved_lf = _resolve_lf(lf, lf_kwargs)

    return _integrated_lf_between_bounds(
        z,
        resolved_lf,
        m_lower=m_bright,
        m_upper=m_faint,
        n_m=n_m,
        weight=selection,
        weight_kwargs=selection_kwargs,
        is_selection=True,
    )


def smooth_magnitude_selection(
    absolute_mag: FloatInput,
    condition: FloatInput | None = None,
    *,
    m_limit: ConditionalParameter | Mapping[str, Any],
    width: ConditionalParameter | Mapping[str, Any] = 0.35,
    m_limit_kwargs: Mapping[str, Any] | None = None,
    width_kwargs: Mapping[str, Any] | None = None,
) -> FloatArray:
    r"""Return the smooth selection probability of a galaxy population.

    The selection probability decreases towards fainter magnitudes
    according to

    .. math::

        S(M \mid x) =
        \frac{1}{1 + \exp[(M - M_{\mathrm{lim}}(x))/w]}.

    Args:
        absolute_mag: Absolute magnitude values.
        condition: Optional conditioning variable, such as redshift.
        m_limit: Limiting magnitude at which the selection probability
            is one half. May be numerical, callable, or a named
            parameter-model configuration.
        width: Positive width of the selection transition in magnitudes.
            May be numerical, callable, or a named parameter-model
            configuration.
        m_limit_kwargs: Optional keyword arguments for a callable m_limit.
        width_kwargs: Optional keyword arguments for a callable width.

    Returns:
        Selection probabilities between zero and one.

    Raises:
        ValueError: If inputs are non-finite, the width is not positive,
            or a conditional limiting magnitude requires a missing
            conditioning variable.
    """
    absolute_mag = validate_array(
        absolute_mag,
        name="absolute_mag",
    )

    coordinates = () if condition is None else (condition,)

    parameters = []

    for name, parameter, kwargs, domain in (
        ("m_limit", m_limit, m_limit_kwargs, "real"),
        ("width", width, width_kwargs, "positive"),
    ):
        if isinstance(parameter, Mapping):
            if condition is None:
                raise ValueError(
                    f"A declarative {name} requires a conditioning variable."
                )
            if kwargs is not None:
                raise TypeError(
                    f"{name}_kwargs cannot be used with a declarative {name}."
                )
            parameter = evaluate_parameter_model(condition, **parameter)
        elif callable(parameter) and condition is None:
            raise ValueError(f"A callable {name} requires a conditioning variable.")

        parameters.append(
            evaluate_parameter(
                parameter,
                *coordinates,
                name=name,
                domain=domain,
                parameter_kwargs=kwargs,
            )
        )

    limit, width = parameters

    with np.errstate(over="ignore"):
        selection = expit((limit - absolute_mag) / width)

    return np.asarray(selection, dtype=np.float64)


def luminosity_weight(
    absolute_mag: FloatInput,
    *_conditions: FloatInput,
    m_reference: float = 0.0,
    beta: float = 1.0,
) -> FloatArray:
    r"""Return power-law luminosity weights for absolute magnitudes.

    This evaluates

    .. math::

        w(M) =
        \left(\frac{L(M)}{L_{\mathrm{ref}}}\right)^\beta
        = 10^{-0.4\beta(M-M_{\mathrm{ref}})}.

    Args:
        absolute_mag: Absolute magnitude value(s).
        *_conditions: Optional conditioning variables. Luminosity weights
            are independent of these variables.
        m_reference: Reference absolute magnitude defining the luminosity unit.
        beta: Luminosity weighting exponent.

    Returns:
        NumPy array of luminosity weights.

    Raises:
        ValueError: If any magnitude, reference magnitude, or exponent
            is not finite.
    """
    if not np.isfinite(m_reference):
        raise ValueError("m_reference must be finite.")

    if not np.isfinite(beta):
        raise ValueError("beta must be finite.")

    absolute_mag_arr = validate_array(absolute_mag, name="absolute_mag")

    return safe_power10(-0.4 * beta * (absolute_mag_arr - m_reference))


def integrated_luminosity_density(
    z: FloatInput,
    lf: LuminosityFunction,
    *,
    m_bright: FloatInput,
    m_faint: FloatInput,
    m_reference: float = 0.0,
    n_m: int = 512,
    lf_kwargs: dict[str, Any] | None = None,
) -> FloatArray:
    r"""Return luminosity density from a luminosity function.

    This computes

    .. math::

        \rho_L(z) =
        \int_{M_{\mathrm{bright}}(z)}^{M_{\mathrm{faint}}(z)}
        L(M)\,\phi(M, z)\,dM,

    using relative luminosities

    .. math::

        L(M) / L_{\mathrm{ref}} =
        10^{-0.4(M - M_{\mathrm{ref}})}.

    Args:
        z: Redshift value or array-like of redshift values.
        lf: Static or redshift-dependent luminosity function.
        m_bright: Bright absolute magnitude bound. May be scalar or array-like.
        m_faint: Faint absolute magnitude bound. May be scalar or array-like.
        m_reference: Reference absolute magnitude defining the luminosity unit.
        n_m: Number of magnitude-grid points used for the integral.
        lf_kwargs: Optional dictionary of LF model parameters.

    Returns:
        NumPy array of luminosity densities in reference luminosity
        units per unit volume, with the volume convention inherited
        from the luminosity function.

    Raises:
        ValueError: If ``m_reference`` is not finite, if redshift values are
            negative, or if the magnitude bounds are invalid.
    """

    return lf_weighted_integral(
        z,
        lf,
        m_bright=m_bright,
        m_faint=m_faint,
        weight=luminosity_weight,
        weight_kwargs={"m_reference": m_reference},
        n_m=n_m,
        lf_kwargs=lf_kwargs,
    )


def mean_luminosity(
    z: FloatInput,
    lf: LuminosityFunction,
    *,
    m_bright: FloatInput,
    m_faint: FloatInput,
    m_reference: float = 0.0,
    n_m: int = 512,
    lf_kwargs: dict[str, Any] | None = None,
) -> FloatArray:
    r"""Return mean luminosity over a finite magnitude range.

    This computes

    .. math::

        \langle L \rangle(z) =
        \frac{\int L(M)\,\phi(M, z)\,dM}
             {\int \phi(M, z)\,dM}.

    The luminosity is returned in units of the reference luminosity defined by
    ``m_reference``.

    Args:
        z: Redshift value or array-like of redshift values.
        lf: Static or redshift-dependent luminosity function.
        m_bright: Bright absolute magnitude bound. May be scalar or array-like.
        m_faint: Faint absolute magnitude bound. May be scalar or array-like.
        m_reference: Reference absolute magnitude defining the luminosity unit.
        n_m: Number of magnitude-grid points used for the integral.
        lf_kwargs: Optional dictionary of LF model parameters.

    Returns:
        NumPy array of mean luminosities. Entries are zero where the integrated
        number density is zero.

    Raises:
        ValueError: If ``m_reference`` is not finite, if redshift values are
            negative, or if the magnitude bounds are invalid.
    """
    return lf_weighted_average(
        z,
        lf,
        m_bright=m_bright,
        m_faint=m_faint,
        weight=luminosity_weight,
        weight_kwargs={"m_reference": m_reference},
        n_m=n_m,
        lf_kwargs=lf_kwargs,
    )


def cumulative_number_density(
    z: FloatInput,
    lf: LuminosityFunction,
    *,
    m_threshold: FloatInput,
    m_bright: FloatInput,
    m_faint: FloatInput,
    brighter_than: bool = True,
    n_m: int = 512,
    lf_kwargs: dict[str, Any] | None = None,
) -> FloatArray:
    r"""Return cumulative LF number density around a magnitude threshold.

    If ``brighter_than`` is True, this computes

    .. math::

        n(< M_{\mathrm{thr}}, z) =
        \int_{M_{\mathrm{bright}}}^{\min(M_{\mathrm{thr}}, M_{\mathrm{faint}})}
        \phi(M, z)\,dM.

    If ``brighter_than`` is False, this computes

    .. math::

        n(> M_{\mathrm{thr}}, z) =
        \int_{\max(M_{\mathrm{thr}}, M_{\mathrm{bright}})}^{M_{\mathrm{faint}}}
        \phi(M, z)\,dM.

    Args:
        z: Redshift value or array-like of redshift values.
        lf: Static or redshift-dependent luminosity function.
        m_threshold: Absolute magnitude threshold. May be scalar or array-like.
        m_bright: Bright absolute magnitude bound. May be scalar or array-like.
        m_faint: Faint absolute magnitude bound. May be scalar or array-like.
        brighter_than: If True, integrate galaxies brighter than the threshold.
            If False, integrate galaxies fainter than the threshold.
        n_m: Number of magnitude-grid points used for the integral.
        lf_kwargs: Optional dictionary of LF model parameters.

    Returns:
        NumPy array of cumulative number densities evaluated at ``z``.

    Raises:
        ValueError: If redshift values are negative or if the magnitude
            bounds are invalid.
    """
    z_arr = validate_array(z, name="z")
    m_threshold_arr = validate_array(m_threshold, name="m_threshold")
    m_bright_arr = validate_array(m_bright, name="m_bright")
    m_faint_arr = validate_array(m_faint, name="m_faint")

    z_b, threshold_b, bright_b, faint_b = np.broadcast_arrays(
        z_arr,
        m_threshold_arr,
        m_bright_arr,
        m_faint_arr,
    )

    if brighter_than:
        m_lower = bright_b
        m_upper = np.minimum(threshold_b, faint_b)
    else:
        m_lower = np.maximum(threshold_b, bright_b)
        m_upper = faint_b

    resolved_lf = _resolve_lf(lf, lf_kwargs)

    return _integrated_lf_between_bounds(
        z_b,
        resolved_lf,
        m_lower=m_lower,
        m_upper=m_upper,
        n_m=n_m,
    )


def selection_fraction(
    z: FloatInput,
    lf: LuminosityFunction,
    *,
    m_selected_bright: FloatInput,
    m_selected_faint: FloatInput,
    m_total_bright: FloatInput,
    m_total_faint: FloatInput,
    n_m: int = 512,
    lf_kwargs: dict[str, Any] | None = None,
) -> FloatArray:
    r"""Return the fraction of LF number density inside a selected window.

    This computes

    .. math::

        f_{\mathrm{sel}}(z) =
        \frac{
            \int_{M_{\mathrm{sel,bright}}}^{M_{\mathrm{sel,faint}}}
            \phi(M,z)\,dM
        }{
            \int_{M_{\mathrm{tot,bright}}}^{M_{\mathrm{tot,faint}}}
            \phi(M,z)\,dM
        }.

    Every nonempty selected magnitude window must be contained within
    its corresponding total magnitude window. Empty selected windows
    return zero.

    Args:
        z: Redshift value or array-like of redshift values.
        lf: Static or redshift-dependent luminosity function.
        m_selected_bright: Bright bound of the selected magnitude window.
        m_selected_faint: Faint bound of the selected magnitude window.
        m_total_bright: Bright bound of the reference total window.
        m_total_faint: Faint bound of the reference total window.
        n_m: Number of magnitude-grid points used for each integral.
        lf_kwargs: Optional luminosity function parameters.

    Returns:
        NumPy array of selected fractions. Entries are zero where the total
        number density is zero.

    Raises:
        ValueError: If inputs are invalid or a nonempty selected
            window extends beyond the total magnitude window.
    """
    selected_bright, selected_faint, total_bright, total_faint = np.broadcast_arrays(
        validate_array(m_selected_bright, name="m_selected_bright"),
        validate_array(m_selected_faint, name="m_selected_faint"),
        validate_array(m_total_bright, name="m_total_bright"),
        validate_array(m_total_faint, name="m_total_faint"),
    )

    nonempty = selected_faint > selected_bright
    outside = (selected_bright < total_bright) | (selected_faint > total_faint)

    if np.any(nonempty & outside):
        raise ValueError(
            "The selected magnitude window must lie within the total magnitude window."
        )

    selected = integrated_number_density(
        z,
        lf,
        m_bright=m_selected_bright,
        m_faint=m_selected_faint,
        n_m=n_m,
        lf_kwargs=lf_kwargs,
    )
    total = integrated_number_density(
        z,
        lf,
        m_bright=m_total_bright,
        m_faint=m_total_faint,
        n_m=n_m,
        lf_kwargs=lf_kwargs,
    )

    return safe_divide(selected, total)


def cumulative_selection_function(
    z: FloatInput,
    lf: LuminosityFunction,
    *,
    m_threshold: FloatInput,
    m_bright: FloatInput,
    m_faint: FloatInput,
    brighter_than: bool = True,
    n_m: int = 512,
    lf_kwargs: dict[str, Any] | None = None,
) -> FloatArray:
    r"""Return the cumulative LF selection fraction around a threshold.

    This computes the cumulative number density brighter or fainter than a
    threshold divided by the total number density in the supplied reference
    magnitude range.

    If ``brighter_than`` is True,

    .. math::

        S(z) =
        \frac{
            \int_{M_{\mathrm{bright}}}^{\min(M_{\mathrm{thr}},M_{\mathrm{faint}})}
            \phi(M,z)\,dM
        }{
            \int_{M_{\mathrm{bright}}}^{M_{\mathrm{faint}}}
            \phi(M,z)\,dM
        }.

    If ``brighter_than`` is False,

    .. math::

        S(z) =
        \frac{
            \int_{\max(M_{\mathrm{thr}},M_{\mathrm{bright}})}^{M_{\mathrm{faint}}}
            \phi(M,z)\,dM
        }{
            \int_{M_{\mathrm{bright}}}^{M_{\mathrm{faint}}}
            \phi(M,z)\,dM
        }.

    Args:
        z: Redshift value or array-like of redshift values.
        lf: Static or redshift-dependent luminosity function.
        m_threshold: Absolute magnitude threshold.
        m_bright: Bright absolute magnitude bound of the reference window.
        m_faint: Faint absolute magnitude bound of the reference window.
        brighter_than: If True, return the brighter-than-threshold fraction.
            If False, return the fainter-than-threshold fraction.
        n_m: Number of magnitude-grid points used for each integral.
        lf_kwargs: Optional dictionary of luminosity-function model parameters.

    Returns:
        NumPy array of cumulative selection fractions. Entries are zero where
        the total number density is zero.

    Raises:
        ValueError: If redshift values are negative or if the supplied
            magnitude limits are invalid.
    """
    selected = cumulative_number_density(
        z,
        lf,
        m_threshold=m_threshold,
        m_bright=m_bright,
        m_faint=m_faint,
        brighter_than=brighter_than,
        n_m=n_m,
        lf_kwargs=lf_kwargs,
    )
    total = integrated_number_density(
        z,
        lf,
        m_bright=m_bright,
        m_faint=m_faint,
        n_m=n_m,
        lf_kwargs=lf_kwargs,
    )

    return safe_divide(selected, total)


def _resolve_magnitude_window_bound(
    z: FloatArray,
    *,
    absolute_mag: FloatInput | None,
    apparent_mag: FloatInput | None,
    luminosity_distance_mpc: ConditionalParameter | None,
    luminosity_distance_kwargs: dict[str, Any] | None = None,
    h: float | None,
    k_correction: ConditionalParameter | None,
    k_correction_kwargs: dict[str, Any] | None = None,
    e_correction: ConditionalParameter | None,
    e_correction_kwargs: dict[str, Any] | None = None,
    bound_name: str,
) -> FloatArray:
    r"""Return an absolute magnitude bound for a magnitude window.

    Args:
        z: Redshift values.
        absolute_mag: Absolute magnitude bound.
        apparent_mag: Apparent magnitude bound.
        luminosity_distance_mpc: Scalar, array, or callable luminosity distance in Mpc.
        luminosity_distance_kwargs: Optional keyword arguments for the
            luminosity-distance callable.
        h: Optional dimensionless Hubble parameter for h-scaled
            absolute magnitudes. If None, use physical absolute magnitudes.
        k_correction: Optional scalar, array, or callable k-correction.
        k_correction_kwargs: Optional keyword arguments for the
            k-correction callable.
        e_correction: Optional scalar, array, or callable evolution correction.
        e_correction_kwargs: Optional keyword arguments for the
            e-correction callable.
        bound_name: Human-readable bound name used in error messages.

    Returns:
        Absolute magnitude bound evaluated at ``z``.

    Raises:
        ValueError: If neither or both of ``absolute_mag`` and
            ``apparent_mag`` are supplied, or if an apparent magnitude bound is
            supplied without ``luminosity_distance_mpc``.
    """
    if absolute_mag is None and apparent_mag is None:
        raise ValueError(
            f"Must provide either m_{bound_name} or apparent_m_{bound_name}."
        )

    if absolute_mag is not None and apparent_mag is not None:
        raise ValueError(
            f"Provide only one of m_{bound_name} or apparent_m_{bound_name}."
        )

    if absolute_mag is not None:
        return validate_array(absolute_mag, name=f"m_{bound_name}")

    if luminosity_distance_mpc is None:
        raise ValueError(
            "luminosity_distance_mpc is required when apparent magnitude "
            f"bounds are supplied. Missing conversion for apparent_m_{bound_name}."
        )

    apparent_mag_arr = validate_array(
        apparent_mag,
        name=f"apparent_m_{bound_name}",
    )
    distance_arr = evaluate_parameter(
        luminosity_distance_mpc,
        z,
        name="luminosity_distance_mpc",
        parameter_kwargs=luminosity_distance_kwargs,
        domain="positive",
    )

    k_correction_arr = evaluate_parameter(
        k_correction if k_correction is not None else 0.0,
        z,
        name="k_correction",
        parameter_kwargs=k_correction_kwargs,
    )
    e_correction_arr = evaluate_parameter(
        e_correction if e_correction is not None else 0.0,
        z,
        name="e_correction",
        parameter_kwargs=e_correction_kwargs,
    )

    return absolute_magnitude_from_luminosity_distance(
        apparent_mag_arr,
        distance_arr,
        h=h,
        k_correction=k_correction_arr,
        e_correction=e_correction_arr,
    )


def _integrated_lf_between_bounds(
    z: FloatInput,
    lf: LuminosityFunction,
    *,
    m_lower: FloatInput,
    m_upper: FloatInput,
    n_m: int,
    weight: ConditionalParameter | None = None,
    weight_kwargs: Mapping[str, Any] | None = None,
    is_selection: bool = False,
) -> FloatArray:
    r"""Return a finite-range luminosity function integral.

    Args:
        z: Redshift value or array.
        lf: Luminosity function callable with signature ``lf(M, z)``.
        m_lower: Lower magnitude bound.
        m_upper: Upper magnitude bound.
        n_m: Number of magnitude-grid points.
        weight: Optional numerical weight or weighting callable.
        weight_kwargs: Optional keyword arguments for the weight callable.
        is_selection: Whether weights represent selection probabilities.

    Returns:
        Luminosity function integral evaluated at ``z``.

    Raises:
        ValueError: If redshift values are negative or if the integration
            bounds are invalid.
    """
    z_arr = validate_array(z, name="z")

    if np.any(z_arr < 0.0):
        raise ValueError("Redshift z must be >= 0.")

    def integrand(
        absolute_mag: FloatArray,
        redshift: FloatArray,
    ) -> FloatArray:
        phi = evaluate_parameter(
            lf,
            absolute_mag,
            redshift,
            name="lf",
            domain="non_negative",
        )

        if weight is None:
            return phi

        weight_arr = evaluate_parameter(
            weight,
            absolute_mag,
            redshift,
            name="selection" if is_selection else "weight",
            domain="probability" if is_selection else "real",
            parameter_kwargs=weight_kwargs,
        )

        return phi * weight_arr

    return integrate_between_variable_bounds(
        z_arr,
        lower=m_lower,
        upper=m_upper,
        integrand_fn=integrand,
        n_grid=n_m,
        y_name="z",
        lower_name="m_lower",
        upper_name="m_upper",
        n_grid_name="n_m",
    )
