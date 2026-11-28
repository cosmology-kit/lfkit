"""Functional evaluators for photometric k- and evolution corrections."""

from __future__ import annotations

from collections.abc import Callable
from pathlib import Path
from typing import Any, Literal, overload

import numpy as np
from numpy.typing import ArrayLike, NDArray

import lfkit.corrections.poggianti1997 as pogg
from lfkit.utils.interpolation import as_1d_finite_grid, build_1d_interpolator

FloatArray = NDArray[np.float64]
CorrectionFunction = Callable[[ArrayLike], ArrayLike]
Metadata = dict[str, Any]


__all__ = [
    "evaluate_e_correction",
    "evaluate_k_correction",
    "evaluate_ke_correction",
    "make_kcorrect_correction",
    "make_poggianti_corrections",
]


def evaluate_k_correction(
    z: ArrayLike,
    k_func: CorrectionFunction,
) -> FloatArray:
    """Evaluate a photometric k-correction.

    Args:
        z: Scalar or array-like redshift values.
        k_func: Callable evaluating the k-correction.

    Returns:
        Array containing the evaluated k-correction.
    """
    return np.asarray(k_func(z), dtype=float)


def evaluate_e_correction(
    z: ArrayLike,
    e_func: CorrectionFunction | None = None,
) -> FloatArray:
    """Evaluate a luminosity evolution correction.

    Args:
        z: Scalar or array-like redshift values.
        e_func: Optional evolution-correction callable.
            If None, the correction is zero.

    Returns:
        Array containing the evolution correction.
    """
    if e_func is None:
        return np.zeros_like(np.asarray(z, dtype=float))

    return np.asarray(e_func(z), dtype=float)


def evaluate_ke_correction(
    z: ArrayLike,
    k_func: CorrectionFunction,
    e_func: CorrectionFunction | None = None,
) -> FloatArray:
    """Evaluate the sum of k- and evolution corrections.

    Args:
        z: Scalar or array-like redshift values.
        k_func: Callable evaluating the k-correction.
        e_func: Optional evolution-correction callable.

    Returns:
        Array containing k(z) + e(z).
    """
    z_arr = np.asarray(z, dtype=float)

    return evaluate_k_correction(z_arr, k_func) + evaluate_e_correction(z_arr, e_func)


@overload
def make_poggianti_corrections(
    *,
    band: str,
    gal_type: str,
    cosmo: Any = None,
    original_z_for_e: bool = True,
    method: str = "pchip",
    extrapolate: bool = True,
    e_model: str = "poggianti",
    return_metadata: Literal[False] = False,
) -> tuple[CorrectionFunction, CorrectionFunction]: ...


@overload
def make_poggianti_corrections(
    *,
    band: str,
    gal_type: str,
    cosmo: Any = None,
    original_z_for_e: bool = True,
    method: str = "pchip",
    extrapolate: bool = True,
    e_model: str = "poggianti",
    return_metadata: Literal[True],
) -> tuple[CorrectionFunction, CorrectionFunction, Metadata]: ...


def make_poggianti_corrections(
    *,
    band: str,
    gal_type: str,
    cosmo: Any = None,
    original_z_for_e: bool = True,
    method: str = "pchip",
    extrapolate: bool = True,
    e_model: str = "poggianti",
    return_metadata: bool = False,
) -> (
    tuple[CorrectionFunction, CorrectionFunction]
    | tuple[CorrectionFunction, CorrectionFunction, Metadata]
):
    """Construct correction functions from Poggianti (1997) tables.

    Args:
        band: Photometric band identifier.
        gal_type: Galaxy spectral type in the Poggianti tables.
        cosmo: Optional cosmology for lookback-time calculations.
        original_z_for_e: Whether to use the original Poggianti
            redshift grid for evolution corrections.
        method: Interpolation method.
        extrapolate: Whether to allow extrapolation.
        e_model: Evolution backend, either "poggianti" or "none".
        return_metadata: Whether to return backend metadata.

    Returns:
        Tuple containing the k- and e-correction callables.
        If return_metadata is True, a metadata dictionary is appended.

    Raises:
        ValueError: If the evolution backend is unsupported.
    """
    z_k, kcorr, z_e, ecorr = pogg.load_poggianti1997_tables(
        band=band,
        sed=gal_type,
    )

    k_func = pogg.make_kcorr_interpolator(
        z_k,
        kcorr,
        method=method,
        extrapolate=extrapolate,
    )

    backend = str(e_model).lower()

    if backend == "none":

        def e_func(z: ArrayLike) -> FloatArray:
            return np.zeros_like(np.asarray(z, dtype=float))

    elif backend == "poggianti":
        e_func = pogg.make_ecorr_interpolator(
            z_e,
            ecorr,
            original_z=original_z_for_e,
            cosmo=cosmo,
            method=method,
            extrapolate=extrapolate,
        )
    else:
        raise ValueError("e_model must be 'none' or 'poggianti'.")

    metadata: Metadata = {
        "k_backend": "poggianti1997",
        "e_backend": backend,
        "band": str(band),
        "gal_type": str(gal_type),
    }

    if return_metadata:
        return k_func, e_func, metadata

    return k_func, e_func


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
) -> CorrectionFunction: ...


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
) -> tuple[CorrectionFunction, Metadata]: ...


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
) -> CorrectionFunction | tuple[CorrectionFunction, Metadata]:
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
    from lfkit.corrections.kcorrect_from_color import (
        kcorrect_from_bandcolor,
    )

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

    metadata: Metadata = {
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
