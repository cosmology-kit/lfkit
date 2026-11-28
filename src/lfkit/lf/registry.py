"""Explicit registry of luminosity function models."""

from __future__ import annotations

from collections.abc import Callable

from lfkit.lf.models.composite import two_component_lf
from lfkit.lf.models.gamma import gamma_lf, generalized_gamma_lf
from lfkit.lf.models.gaussian import gaussian_lf, lognormal_lf
from lfkit.lf.models.non_parametric import (
    binned_lf,
    distance_binned_lf,
    distance_tabulated_lf,
    redshift_binned_lf,
    redshift_tabulated_lf,
    tabulated_lf,
)
from lfkit.lf.models.power_law import (
    broken_power_law_lf,
    double_power_law_lf,
    log_power_law_lf,
    power_law_lf,
)
from lfkit.lf.models.saunders import (
    double_saunders_lf,
    evolving_saunders_lf,
    generalized_saunders_lf,
    saunders_lf,
)
from lfkit.lf.models.schechter import (
    double_schechter,
    double_schechter_from_m,
    evolving_schechter,
    evolving_schechter_from_m,
    modified_schechter,
    multi_schechter,
    schechter,
    schechter_cumulative,
    schechter_cumulative_evolving,
    schechter_from_m,
    truncated_schechter,
)

LF_MODELS: dict[str, Callable] = {
    "two_component": two_component_lf,
    "gamma": gamma_lf,
    "generalized_gamma": generalized_gamma_lf,
    "gaussian": gaussian_lf,
    "lognormal": lognormal_lf,
    "binned": binned_lf,
    "distance_binned": distance_binned_lf,
    "distance_tabulated": distance_tabulated_lf,
    "redshift_binned": redshift_binned_lf,
    "redshift_tabulated": redshift_tabulated_lf,
    "tabulated": tabulated_lf,
    "broken_power_law": broken_power_law_lf,
    "double_power_law": double_power_law_lf,
    "log_power_law": log_power_law_lf,
    "power_law": power_law_lf,
    "double_saunders": double_saunders_lf,
    "evolving_saunders": evolving_saunders_lf,
    "generalized_saunders": generalized_saunders_lf,
    "saunders": saunders_lf,
    "double_schechter": double_schechter,
    "evolving_schechter": evolving_schechter,
    "modified_schechter": modified_schechter,
    "multi_schechter": multi_schechter,
    "schechter": schechter,
    "schechter_cumulative": schechter_cumulative,
    "schechter_cumulative_evolving": schechter_cumulative_evolving,
    "truncated_schechter": truncated_schechter,
}

LF_FROM_M_MODELS: dict[str, Callable] = {
    "double_schechter": double_schechter_from_m,
    "evolving_schechter": evolving_schechter_from_m,
    "schechter": schechter_from_m,
}


def available_lf_models() -> tuple[str, ...]:
    """Return sorted names of registered luminosity function models."""
    return tuple(sorted(LF_MODELS))


def available_lf_from_m_models() -> tuple[str, ...]:
    """Return sorted names of apparent-magnitude LF evaluators."""
    return tuple(sorted(LF_FROM_M_MODELS))


def get_lf_model(name: str) -> Callable:
    """Return a registered luminosity function callable."""
    try:
        return LF_MODELS[name]
    except KeyError as exc:
        available = ", ".join(available_lf_models())
        raise ValueError(
            f"Unknown luminosity function model {name!r}. "
            f"Available models: {available}."
        ) from exc


def get_lf_from_m_model(name: str) -> Callable:
    """Return a registered apparent-magnitude LF evaluator."""
    try:
        return LF_FROM_M_MODELS[name]
    except KeyError as exc:
        available = ", ".join(available_lf_from_m_models())
        raise ValueError(
            f"No apparent-magnitude evaluator for {name!r}. "
            f"Available models: {available}."
        ) from exc


__all__ = [
    "LF_FROM_M_MODELS",
    "LF_MODELS",
    "available_lf_from_m_models",
    "available_lf_models",
    "get_lf_from_m_model",
    "get_lf_model",
]
