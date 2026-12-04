"""Response / filter-curve utilities for kcorrect.

This module handles:
- discovering where kcorrect response .dat files live
- listing and validating available responses
- writing new response .dat files in kcorrect format (for custom surveys)
"""

from __future__ import annotations

import inspect
import logging
from collections.abc import Iterable
from functools import lru_cache
from hashlib import sha256
from importlib import resources

try:
    from importlib.resources.abc import Traversable
except ImportError:
    from importlib.abc import Traversable
from pathlib import Path

import numpy as np
from astropy.table import Table

logger = logging.getLogger(__name__)


@lru_cache(maxsize=8)
def discover_response_dir_auto() -> Path:
    """Locate the kcorrect response directory (AUTO discovery), cached.

    Strategy:
    1) Probe a Kcorrect instance for common directory attributes.
    2) Fallback: search inside installed kcorrect package for ``*.dat`` files.

    Returns:
        Path to a directory containing ``*.dat`` response files.

    Raises:
        FileNotFoundError: If no response directory can be found.
    """
    try:
        import kcorrect.kcorrect as kk  # local import to avoid heavy import at module load

        kc = kk.Kcorrect(responses=["sdss_r0"])
        for attr in (
            "response_dir",
            "responses_dir",
            "response_dirname",
            "filters_dir",
            "filter_dir",
            "response_path",
        ):
            if hasattr(kc, attr):
                p = Path(getattr(kc, attr))
                if p.exists():
                    return p
    except (ImportError, OSError, AttributeError, TypeError, ValueError) as exc:
        logger.debug("Response directory probe failed: %s", exc)

    try:
        import kcorrect as _kcorrect_pkg  # type: ignore
    except ImportError as e:
        raise FileNotFoundError(
            "Could not import kcorrect to discover response directory automatically."
        ) from e

    base = Path(_kcorrect_pkg.__file__).resolve().parent
    candidates = [
        base,
        base / "data",
        base / "responses",
        base / "response",
        base / "filters",
    ]

    for c in candidates:
        if c.exists() and any(c.glob("*.dat")):
            return c

    dats = list(base.rglob("*.dat"))
    if not dats:
        raise FileNotFoundError(
            "Could not locate kcorrect response .dat files automatically. "
            "Pass response_dir=... explicitly."
        )

    # choose the most common parent directory among *.dat files
    from collections import Counter

    parent = Counter([p.parent for p in dats]).most_common(1)[0][0]
    return Path(parent)


def _normalize_response_dir_key(response_dir: str | Path | None) -> str:
    if response_dir is None:
        return "__AUTO__"
    return str(Path(response_dir).resolve())


@lru_cache(maxsize=32)
def _cached_available_responses(response_dir_key: str) -> tuple[str, ...]:
    """Cached list of available responses for a directory key."""
    if response_dir_key == "__AUTO__":
        rdir = discover_response_dir_auto()
    else:
        rdir = Path(response_dir_key)

    if not rdir.exists():
        raise FileNotFoundError(f"response_dir does not exist: {rdir}")

    return tuple(sorted(p.stem for p in rdir.glob("*.dat")))


def _packaged_response_dir() -> Traversable:
    """Return the directory containing LFKit packaged response curves."""
    return (
        resources.files("lfkit")
        .joinpath("data")
        .joinpath("kcorrect")
        .joinpath("responses")
    )


def list_available_responses(response_dir: str | Path | None = None) -> list[str]:
    """List native and packaged responses, or responses in a custom directory."""
    key = _normalize_response_dir_key(response_dir)
    available = set(_cached_available_responses(key))

    if response_dir is None:
        directory = _packaged_response_dir()

        if directory.is_dir():
            available.update(
                item.name.removesuffix(".dat")
                for item in directory.iterdir()
                if item.is_file() and item.name.endswith(".dat")
            )

    return sorted(available)


def require_responses(
    responses: Iterable[str],
    response_dir: str | Path | None = None,
) -> None:
    """Validate that requested response names exist in response_dir (or AUTO)."""
    avail = set(list_available_responses(response_dir))
    missing = [str(r) for r in responses if str(r) not in avail]
    if missing:
        example = sorted(avail)[:25]
        raise ValueError(
            f"Missing kcorrect responses: {missing}. Example available: {example} ..."
        )


def _register_custom_responses(
    responses: Iterable[str],
    response_dir: Path | None,
) -> dict[str, str]:
    """Resolve custom and packaged responses without overwriting native filters.

    Args:
        responses: Requested response names.
        response_dir: Optional directory containing custom response files.

    Returns:
        Mapping from requested names to backend response identifiers.

    Raises:
        FileNotFoundError: If the custom response directory does not exist.
    """
    from kcorrect.response import Response, ResponseDict

    if response_dir is not None and not response_dir.is_dir():
        raise FileNotFoundError(f"response_dir does not exist: {response_dir}")

    registry = ResponseDict()
    packaged_dir = _packaged_response_dir()
    resolved = {}

    for name in dict.fromkeys(responses):
        filename = f"{name}.dat"
        path = (
            response_dir / filename
            if response_dir is not None
            else packaged_dir.joinpath(filename)
        )

        if not path.is_file():
            path = packaged_dir.joinpath(filename)

        if not path.is_file():
            resolved[name] = name
            continue

        digest = sha256(path.read_bytes()).hexdigest()
        identifier = f"lfkit_{name}_{digest}"

        if identifier not in registry:
            with resources.as_file(path) as local_path:
                registry[identifier] = Response(filename=str(local_path.resolve()))

        resolved[name] = identifier

    return resolved


def kcorrect_supports_response_dir() -> bool:
    """Return True if installed kcorrect.Kcorrect supports response_dir=..."""
    try:
        import kcorrect.kcorrect as kk

        sig = inspect.signature(kk.Kcorrect)
        return "response_dir" in sig.parameters
    except (ImportError, AttributeError, TypeError, ValueError):
        return False


def write_kcorrect_response(
    *,
    name: str,
    wave_angst: np.ndarray,
    throughput: np.ndarray,
    out_dir: str | Path,
    normalize: bool = True,
) -> str:
    """Write a kcorrect-compatible response file.

    Args:
        name: Response name (file will be {name}.dat).
        wave_angst: Wavelength array in Å.
        throughput: Dimensionless relative throughput. Negative values are clipped to zero.
        out_dir: Output directory to write the .dat file into.
        normalize: If True, normalize throughput to max=1.

    Returns:
        The response name (same as input name).
    """
    wave_A = np.asarray(wave_angst, float)
    thr = np.asarray(throughput, float)

    if wave_A.ndim != 1 or thr.ndim != 1:
        raise ValueError("wave_angst and throughput must be 1D arrays.")
    if wave_A.size != thr.size:
        raise ValueError("wave_angst and throughput must have same length.")
    if wave_A.size < 10:
        raise ValueError("Response curve must contain >=10 points.")

    if not np.all(np.isfinite(wave_A)):
        raise ValueError("Wavelengths must be finite.")
    if not np.all(np.isfinite(thr)):
        raise ValueError("Throughput must be finite.")
    if np.any(wave_A <= 0):
        raise ValueError("Wavelengths must be positive.")

    order = np.argsort(wave_A)
    wave_A = wave_A[order]
    thr = thr[order]

    if np.any(np.diff(wave_A) <= 0):
        raise ValueError("Wavelengths must be unique.")

    thr = np.clip(thr, 0.0, None)
    peak = float(np.max(thr))

    if peak <= 0:
        raise ValueError("Response must have positive throughput.")

    if normalize:
        thr = thr / peak

    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / f"{name}.dat"

    table = Table({"lambda": wave_A, "pass": thr})
    table.write(
        out_path,
        format="ascii.fixed_width",
        overwrite=True,
    )

    _cached_available_responses.cache_clear()
    return str(name)


__all__ = [
    "discover_response_dir_auto",
    "kcorrect_supports_response_dir",
    "list_available_responses",
    "require_responses",
    "write_kcorrect_response",
]
