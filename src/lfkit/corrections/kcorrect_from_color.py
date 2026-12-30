"""kcorrect k(z) evaluation from a single color anchor.

This module provides a minimal path from a **two-band color constraint**
to a k(z) curve. The idea is straightforward: a rest-frame color fixes a
flux ratio between two bands, which constrains the mixture of kcorrect
SED templates. Once the corresponding template coefficients are obtained,
kcorrect can be evaluated across redshift to produce the resulting k(z).

Only a single color constraint is used. No galaxy types or population
labels are introduced, and no attempt is made to infer a physical galaxy
classification. The color simply defines a template mixture that is
consistent with the specified flux ratio, which is then used to evaluate
k(z) for the requested output response band.
"""

from __future__ import annotations

from collections.abc import Callable
from pathlib import Path
from typing import Any, Literal, overload

import numpy as np
from numpy.typing import ArrayLike

from lfkit.utils.interpolation import (
    as_1d_finite_grid,
    build_1d_interpolator,
)

from .color_anchors import fit_coeffs_from_bandcolor
from .kcorrect_backend import _validate_kcorrect_range, build_kcorrect

__all__ = [
    "kcorrect_from_bandcolor",
    "make_kcorrect_correction",
]

# Internal normalization used to construct a concrete photometry vector
# for the fitter. This is a gauge choice in one-color mode.
_ANCHOR_MAG_DEFAULT = 22.0


def kcorrect_from_bandcolor(
    *,
    z: np.ndarray,
    response_out: str,
    color: tuple[str, str],
    color_value: float,
    z_phot: float = 0.0,
    anchor_band: str | None = None,
    anchor_mag: float = _ANCHOR_MAG_DEFAULT,
    band_shift: float | None = None,
    response_dir: str | Path | None = None,
    redshift_range: tuple[float, float] = (0.0, 2.0),
    nredshift: int = 4000,
    ivar_level: float = 1e10,
    anchor_z0: bool = True,
) -> tuple[np.ndarray, np.ndarray]:
    """Compute k(z) for a single output response from a two-band color.

    This routine converts a color constraint into kcorrect template
    coefficients and evaluates the resulting k(z) curve on the supplied
    redshift grid. The color defines the relative flux between two bands,
    which constrains the template mixture used by kcorrect.

    Because a color only fixes a flux ratio, the overall normalization of
    the spectrum is arbitrary. An internal anchor magnitude is therefore
    used to define a concrete photometry vector for the fit. The resulting
    coefficients should be interpreted as a convenient representation of
    an SED consistent with the specified color rather than a unique
    physical galaxy model.
    """
    z = np.asarray(z, float)
    if z.ndim != 1 or z.size < 2 or np.any(~np.isfinite(z)):
        raise ValueError("z must be a finite 1D array with >=2 points.")

    _validate_kcorrect_range(
        redshift_range,
        z,
        band_shift=band_shift,
        anchor_z0=anchor_z0,
        z_phot=z_phot,
    )

    coeffs, _fit_responses = fit_coeffs_from_bandcolor(
        color=color,
        color_value=float(color_value),
        z_phot=float(z_phot),
        anchor_band=anchor_band,
        anchor_mag=float(anchor_mag),
        responses=None,
        ivar_level=float(ivar_level),
        response_dir=response_dir,
        redshift_range=redshift_range,
        nredshift=int(nredshift),
        rescale_maggies=True,
    )

    kc = build_kcorrect(
        responses_in=[str(response_out)],
        responses_out=[str(response_out)],
        responses_map=[str(response_out)],
        response_dir=response_dir,
        redshift_range=redshift_range,
        nredshift=nredshift,
    )

    K = np.full_like(z, np.nan, dtype=float)
    for i, zi in enumerate(z):
        if band_shift is None:
            kval = kc.kcorrect(redshift=float(zi), coeffs=coeffs)
        else:
            kval = kc.kcorrect(
                redshift=float(zi), coeffs=coeffs, band_shift=float(band_shift)
            )
        K[i] = float(np.asarray(kval, float)[0])

    ok = np.isfinite(K)
    if np.count_nonzero(ok) < 2:
        raise ValueError(
            f"Too few finite k(z) points for response_out={response_out!r}."
        )

    if anchor_z0:
        if band_shift is None:
            k_zero = kc.kcorrect(redshift=0.0, coeffs=coeffs)
        else:
            k_zero = kc.kcorrect(
                redshift=0.0,
                coeffs=coeffs,
                band_shift=float(band_shift),
            )

        k_zero = float(np.asarray(k_zero, float)[0])

        if not np.isfinite(k_zero):
            raise ValueError("Cannot anchor k(z) to a non-finite k(0).")

        K[ok] = K[ok] - k_zero

    return z[ok], K[ok]


@overload
def make_kcorrect_correction(
    *,
    z_grid: ArrayLike | None = None,
    response_out: str,
    color: tuple[str, str],
    color_value: float,
    z_phot: float = 0.0,
    anchor_band: str | None = None,
    anchor_mag: float = 22.0,
    band_shift: float | None = None,
    response_dir: str | Path | None = None,
    redshift_range: tuple[float, float] = (0.0, 2.0),
    nredshift: int = 4000,
    ivar_level: float = 1e10,
    anchor_z0: bool = True,
    method: str = "pchip",
    extrapolate: bool = True,
    return_metadata: Literal[False] = False,
) -> Callable[[ArrayLike], ArrayLike]: ...


@overload
def make_kcorrect_correction(
    *,
    z_grid: ArrayLike | None = None,
    response_out: str,
    color: tuple[str, str],
    color_value: float,
    z_phot: float = 0.0,
    anchor_band: str | None = None,
    anchor_mag: float = 22.0,
    band_shift: float | None = None,
    response_dir: str | Path | None = None,
    redshift_range: tuple[float, float] = (0.0, 2.0),
    nredshift: int = 4000,
    ivar_level: float = 1e10,
    anchor_z0: bool = True,
    method: str = "pchip",
    extrapolate: bool = True,
    return_metadata: Literal[True],
) -> tuple[Callable[[ArrayLike], ArrayLike], dict[str, Any]]: ...


def make_kcorrect_correction(
    *,
    z_grid: ArrayLike | None = None,
    response_out: str,
    color: tuple[str, str],
    color_value: float,
    z_phot: float = 0.0,
    anchor_band: str | None = None,
    anchor_mag: float = 22.0,
    band_shift: float | None = None,
    response_dir: str | Path | None = None,
    redshift_range: tuple[float, float] = (0.0, 2.0),
    nredshift: int = 4000,
    ivar_level: float = 1e10,
    anchor_z0: bool = True,
    method: str = "pchip",
    extrapolate: bool = True,
    return_metadata: bool = False,
) -> (
    Callable[[ArrayLike], ArrayLike]
    | tuple[Callable[[ArrayLike], ArrayLike], dict[str, Any]]
):
    """Construct a k-correction function from a two-band color.

    Args:
        z_grid: Optional redshift grid for evaluating the correction.
        response_out: Output photometric response identifier.
        color: Pair of bands defining the color constraint.
        color_value: Color value in magnitudes.
        z_phot: Redshift at which the color constraint is imposed.
        anchor_band: Optional band used for flux normalization.
        anchor_mag: Magnitude used for flux normalization.
        band_shift: Optional kcorrect band-shift parameter.
        response_dir: Optional directory containing response curves.
        redshift_range: Internal redshift range for the backend.
        nredshift: Number of internal backend redshift samples.
        ivar_level: Inverse-variance weight for constrained bands.
        anchor_z0: Whether to normalize the correction at zero redshift.
        method: Interpolation method.
        extrapolate: Whether to allow extrapolation.
        return_metadata: Whether to return backend metadata.

    Returns:
        Callable evaluating the k-correction. If return_metadata is
        True, returns the callable and a metadata dictionary.

    Raises:
        ValueError: If the supplied redshift grid is invalid.
    """
    if z_grid is None:
        z_arr = np.linspace(
            redshift_range[0],
            redshift_range[1],
            4001,
        )
    else:
        z_arr = as_1d_finite_grid(z_grid, name="z_grid")

        if np.any(np.diff(z_arr) <= 0):
            raise ValueError("z_grid must be strictly increasing.")

    z_ok, k_ok = kcorrect_from_bandcolor(
        z=np.asarray(z_arr, dtype=float),
        response_out=str(response_out),
        color=(str(color[0]), str(color[1])),
        color_value=float(color_value),
        z_phot=float(z_phot),
        anchor_band=None if anchor_band is None else str(anchor_band),
        anchor_mag=float(anchor_mag),
        band_shift=band_shift,
        response_dir=response_dir,
        redshift_range=(
            float(redshift_range[0]),
            float(redshift_range[1]),
        ),
        nredshift=int(nredshift),
        ivar_level=float(ivar_level),
        anchor_z0=bool(anchor_z0),
    )

    k_func = build_1d_interpolator(
        np.asarray(z_ok, dtype=float),
        np.asarray(k_ok, dtype=float),
        method=str(method),
        extrapolate=bool(extrapolate),
        extrap_mode="linear_tail",
    )

    metadata: dict[str, Any] = {
        "k_backend": "kcorrect_bandcolor",
        "response_out": str(response_out),
        "color": (str(color[0]), str(color[1])),
        "color_value": float(color_value),
        "z_phot": float(z_phot),
        "anchor_band": (None if anchor_band is None else str(anchor_band)),
        "anchor_mag": float(anchor_mag),
        "band_shift": band_shift,
        "response_dir": (str(response_dir) if response_dir is not None else None),
        "redshift_range": (
            float(redshift_range[0]),
            float(redshift_range[1]),
        ),
        "nredshift": int(nredshift),
        "ivar_level": float(ivar_level),
        "anchor_z0": bool(anchor_z0),
        "method": str(method),
        "extrapolate": bool(extrapolate),
        "z_valid_min": float(np.asarray(z_ok, dtype=float)[0]),
        "z_valid_max": float(np.asarray(z_ok, dtype=float)[-1]),
        "n_finite": int(np.asarray(z_ok).size),
    }

    if return_metadata:
        return k_func, metadata

    return k_func
