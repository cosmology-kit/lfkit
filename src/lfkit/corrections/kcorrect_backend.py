"""``kcorrect`` backend construction utilities.

This module provides a small wrapper around ``kcorrect.Kcorrect`` that
standardizes how LFKit creates and reuses backend instances.

A kcorrect backend depends on the set of input responses, output responses,
and the redshift grid used internally by the solver. Constructing this object
can be relatively expensive, so LFKit builds and caches instances associated
with a specific response configuration.

The wrapper also ensures that requested filter response names exist before
initializing the backend and allows optional use of custom response
directories through native support or response registration.
"""

from __future__ import annotations

import inspect
from functools import lru_cache
from pathlib import Path
from typing import Any

import kcorrect.kcorrect as kk
import numpy as np

from .responses import (
    _register_custom_responses,
    require_responses,
)


def _validate_kcorrect_range(
    redshift_range: tuple[float, float],
    z: np.ndarray,
    *,
    band_shift: float | None,
    anchor_z0: bool,
    z_phot: float | None = None,
) -> None:
    """Validate the interpolation domain required for K-corrections.

    Args:
        redshift_range: Internal backend interpolation bounds.
        z: Requested correction redshifts.
        band_shift: Output passband shift.
        anchor_z0: Whether to subtract the zero-redshift correction.
        z_phot: Photometric redshift used for coefficient fitting.

    Raises:
        ValueError: If the backend domain cannot support the requested
            correction or reference evaluations.
    """
    lower, upper = map(float, redshift_range)

    if not np.isfinite([lower, upper]).all() or lower >= upper:
        raise ValueError("redshift_range must contain finite, increasing bounds.")

    shift = 0.0 if band_shift is None else float(band_shift)

    if not np.isfinite(shift) or shift <= -1.0:
        raise ValueError("band_shift must be finite and greater than -1.")

    required = {
        "evaluation redshift minimum": float(np.min(z)),
        "evaluation redshift maximum": float(np.max(z)),
        "output passband reference": shift,
    }

    if anchor_z0:
        required["zero-redshift normalization"] = 0.0

    if z_phot is not None:
        required["photometric fitting redshift"] = float(z_phot)

    for label, value in required.items():
        if not np.isfinite(value) or not lower <= value <= upper:
            raise ValueError(
                f"redshift_range={redshift_range} does not cover {label} ({value})."
            )


def _kc_cache_key(
    *,
    responses_in: tuple[str, ...],
    responses_out: tuple[str, ...],
    responses_map: tuple[str, ...],
    response_dir: str | Path | None,
    redshift_range: tuple[float, float],
    nredshift: int,
    abcorrect: bool,
) -> tuple:
    """Build a normalized cache key for a kcorrect backend configuration.

    The key uniquely identifies a backend setup based on the requested
    filter responses, redshift grid configuration, and optional response
    directory. This normalized representation allows identical backend
    configurations to reuse the same cached ``kcorrect.Kcorrect`` instance.
    """
    if response_dir is None:
        rdir_key = "__AUTO__"
    else:
        rdir_key = str(Path(response_dir).resolve())

    return (
        responses_in,
        responses_out,
        responses_map,
        rdir_key,
        (float(redshift_range[0]), float(redshift_range[1])),
        int(nredshift),
        bool(abcorrect),
    )


@lru_cache(maxsize=8)
def _build_kcorrect_cached(key: tuple) -> kk.Kcorrect:
    """Construct and cache a ``kcorrect.Kcorrect`` backend instance.

    The input key encodes the response configuration and solver settings.
    For each unique configuration the corresponding backend is created
    once and stored in the cache, allowing repeated k(z) evaluations to
    reuse the same initialized solver.
    """
    (
        responses_in,
        responses_out,
        responses_map,
        rdir_key,
        redshift_range,
        nredshift,
        abcorrect,
    ) = key

    response_dir: Path | None
    if rdir_key == "__AUTO__":
        response_dir = None
    else:
        response_dir = Path(rdir_key)

    if response_dir is not None:
        require_responses(list(responses_in), response_dir)
        require_responses(list(responses_out), response_dir)
        require_responses(list(responses_map), response_dir)
    else:
        from kcorrect.response import ResponseDict

        registry = ResponseDict()

        for responses in (
            responses_in,
            responses_out,
            responses_map,
        ):
            native = [
                name
                for name in responses
                if not (name.startswith("lfkit_") and name in registry)
            ]
            if native:
                require_responses(native, None)

    kwargs: dict[str, Any] = {
        "responses": list(responses_in),
        "responses_out": list(responses_out),
        "responses_map": list(responses_map),
        "redshift_range": [float(redshift_range[0]), float(redshift_range[1])],
        "nredshift": int(nredshift),
        "abcorrect": bool(abcorrect),
    }

    if response_dir is not None:
        sig = inspect.signature(kk.Kcorrect)
        if "response_dir" in sig.parameters:
            kwargs["response_dir"] = str(response_dir)
        else:
            raise TypeError(
                "This kcorrect version does not support response_dir=... in kk.Kcorrect(...). "
                "To use custom filters, install a kcorrect build that supports response_dir, "
                "or place your *.dat filter files into kcorrect’s packaged response directory."
            )

    return kk.Kcorrect(**kwargs)


def build_kcorrect(
    *,
    responses_in: list[str],
    responses_out: list[str] | None = None,
    responses_map: list[str] | None = None,
    response_dir: str | Path | None = None,
    redshift_range: tuple[float, float] = (0.0, 2.0),
    nredshift: int = 4000,
    abcorrect: bool = False,
) -> kk.Kcorrect:
    """Create a kcorrect backend configured for a specific response setup.

    This function returns a ``kcorrect.Kcorrect`` instance configured with the
    requested input and output filter responses. The backend defines the template
    set and internal redshift grid used to evaluate k-corrections.

    Backend objects are cached so that repeated calls with the same configuration
    reuse the existing instance rather than rebuilding the solver each time. This
    keeps repeated k(z) evaluations fast while ensuring that the requested filter
    responses are validated before use.
    """
    if responses_out is None:
        responses_out = responses_in
    if responses_map is None:
        responses_map = responses_in

    if response_dir is not None:
        sig = inspect.signature(kk.Kcorrect)

        if "response_dir" not in sig.parameters:
            resolved = _register_custom_responses(
                [
                    *responses_in,
                    *responses_out,
                    *responses_map,
                ],
                Path(response_dir).resolve(),
            )

            responses_in = [resolved[name] for name in responses_in]
            responses_out = [resolved[name] for name in responses_out]
            responses_map = [resolved[name] for name in responses_map]
            response_dir = None

    key = _kc_cache_key(
        responses_in=tuple(map(str, responses_in)),
        responses_out=tuple(map(str, responses_out)),
        responses_map=tuple(map(str, responses_map)),
        response_dir=response_dir,
        redshift_range=(float(redshift_range[0]), float(redshift_range[1])),
        nredshift=int(nredshift),
        abcorrect=bool(abcorrect),
    )
    return _build_kcorrect_cached(key)


__all__ = [
    "build_kcorrect",
]
