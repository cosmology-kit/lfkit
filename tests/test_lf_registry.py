"""Unit tests for the functional luminosity function registry."""

from __future__ import annotations

from collections.abc import Callable

import pytest

from lfkit.lf import registry
from lfkit.lf.models.modifiers import apply_luminosity_cutoff
from lfkit.lf.models.schechter import (
    double_schechter_from_m,
    evolving_schechter_from_m,
    schechter,
    schechter_from_m,
)

EXPECTED_LF_MODELS = {
    "two_component",
    "gamma",
    "generalized_gamma",
    "gaussian",
    "lognormal",
    "binned",
    "distance_binned",
    "distance_tabulated",
    "redshift_binned",
    "redshift_tabulated",
    "tabulated",
    "broken_power_law",
    "double_power_law",
    "log_power_law",
    "power_law",
    "double_saunders",
    "evolving_saunders",
    "generalized_saunders",
    "saunders",
    "double_schechter",
    "evolving_schechter",
    "modified_schechter",
    "multi_schechter",
    "schechter",
    "schechter_cumulative",
    "schechter_cumulative_evolving",
    "truncated_schechter",
}

EXPECTED_FROM_M_MODELS = {
    "double_schechter",
    "evolving_schechter",
    "schechter",
}


def test_lf_registry_contains_expected_models() -> None:
    """Tests that the registry contains all explicitly supported LF models."""
    assert set(registry.LF_MODELS) == EXPECTED_LF_MODELS
    assert len(registry.LF_MODELS) == 27


def test_from_m_registry_contains_expected_models() -> None:
    """Tests that all apparent-magnitude evaluators are registered."""
    assert set(registry.LF_FROM_M_MODELS) == EXPECTED_FROM_M_MODELS
    assert len(registry.LF_FROM_M_MODELS) == 3


@pytest.mark.parametrize("name", sorted(EXPECTED_LF_MODELS))
def test_get_lf_model_returns_registered_callable(name: str) -> None:
    """Tests that LF model lookup returns the original callable."""
    result = registry.get_lf_model(name)

    assert isinstance(result, Callable)
    assert result is registry.LF_MODELS[name]


@pytest.mark.parametrize("name", sorted(EXPECTED_FROM_M_MODELS))
def test_get_lf_from_m_model_returns_registered_callable(name: str) -> None:
    """Tests that apparent-magnitude lookup returns the original callable."""
    result = registry.get_lf_from_m_model(name)

    assert isinstance(result, Callable)
    assert result is registry.LF_FROM_M_MODELS[name]


def test_available_lf_models_returns_sorted_names() -> None:
    """Tests that LF model names are returned in sorted order."""
    assert registry.available_lf_models() == tuple(sorted(EXPECTED_LF_MODELS))


def test_available_from_m_models_returns_sorted_names() -> None:
    """Tests that apparent-magnitude model names are returned sorted."""
    assert registry.available_lf_from_m_models() == tuple(
        sorted(EXPECTED_FROM_M_MODELS)
    )


def test_get_lf_model_preserves_function_identity() -> None:
    """Tests that lookup returns the original imported model function."""
    assert registry.get_lf_model("schechter") is schechter


@pytest.mark.parametrize(
    ("name", "expected"),
    [
        ("schechter", schechter_from_m),
        ("double_schechter", double_schechter_from_m),
        ("evolving_schechter", evolving_schechter_from_m),
    ],
)
def test_from_m_model_preserves_function_identity(
    name: str,
    expected: Callable,
) -> None:
    """Tests that apparent-magnitude lookup preserves function identity."""
    assert registry.get_lf_from_m_model(name) is expected


def test_get_lf_model_rejects_unknown_name() -> None:
    """Tests that an unknown LF model raises a descriptive error."""
    with pytest.raises(ValueError, match="Unknown luminosity function model"):
        registry.get_lf_model("not_a_model")


def test_get_from_m_model_rejects_unknown_name() -> None:
    """Tests that an unknown apparent-magnitude evaluator raises an error."""
    with pytest.raises(ValueError, match="No apparent-magnitude evaluator"):
        registry.get_lf_from_m_model("not_a_model")


def test_get_from_m_model_rejects_model_without_evaluator() -> None:
    """Tests that models without apparent-magnitude evaluators are rejected."""
    with pytest.raises(ValueError, match="No apparent-magnitude evaluator"):
        registry.get_lf_from_m_model("gaussian")


def test_modifiers_are_not_registered_as_lf_models() -> None:
    """Tests that LF modifiers are excluded from the model registry."""
    assert "apply_luminosity_cutoff" not in registry.LF_MODELS
    assert apply_luminosity_cutoff not in registry.LF_MODELS.values()


def test_registry_contains_only_functions() -> None:
    """Tests that registry entries are functions rather than model objects."""
    for model in registry.LF_MODELS.values():
        assert callable(model)
        assert not hasattr(model, "function")

    for model in registry.LF_FROM_M_MODELS.values():
        assert callable(model)
        assert not hasattr(model, "function")
