"""Regression tests for LFKit's public functional namespaces."""

from __future__ import annotations

import importlib
import inspect
import pkgutil
import subprocess
import sys

import pytest

PILLARS = (
    "models",
    "lf",
    "parameters",
    "photometry",
    "corrections",
    "cosmology",
    "utils",
    "style",
)


def _implementation_modules(package_name):
    """Discovers public implementation modules in a package."""
    package = importlib.import_module(package_name)

    return [
        importlib.import_module(f"{package_name}.{info.name}")
        for info in pkgutil.iter_modules(package.__path__)
        if not info.ispkg and not info.name.startswith("_")
    ]


def _pillar_modules(pillar_name):
    """Returns the implementation modules belonging to a pillar."""
    if pillar_name == "models":
        return [
            *_implementation_modules("lfkit.lf.models"),
            importlib.import_module("lfkit.lf.conditional"),
            importlib.import_module("lfkit.lf.registry"),
        ]

    modules = _implementation_modules(f"lfkit.{pillar_name}")

    if pillar_name == "lf":
        modules = [
            module
            for module in modules
            if module.__name__ not in {
                "lfkit.lf.conditional",
                "lfkit.lf.registry",
            }
        ]

    return modules


@pytest.mark.parametrize("pillar_name", PILLARS)
def test_public_exports_are_complete(pillar_name):
    """Tests that every declared implementation export is publicly accessible."""
    pillar = importlib.import_module(f"lfkit.{pillar_name}")
    expected = {}

    for module in _pillar_modules(pillar_name):
        assert hasattr(module, "__all__"), f"{module.__name__} has no __all__"

        assert len(module.__all__) == len(set(module.__all__)), (
            f"Duplicate exports in {module.__name__}"
        )

        for name in module.__all__:
            assert name not in expected, f"Duplicate implementation export: {name}"
            expected[name] = getattr(module, name)

    actual = set(pillar.__all__)

    assert actual == set(expected), (
        f"Missing: {set(expected) - actual}; Unexpected: {actual - set(expected)}"
    )

    for name, original in expected.items():
        assert getattr(pillar, name) is original, name


@pytest.mark.parametrize("pillar_name", PILLARS)
def test_public_exports_are_unique(pillar_name):
    """Tests that public namespaces contain no duplicate export names."""
    pillar = importlib.import_module(f"lfkit.{pillar_name}")

    assert len(pillar.__all__) == len(set(pillar.__all__))


@pytest.mark.parametrize("pillar_name", PILLARS)
def test_implementation_functions_are_declared(pillar_name):
    """Tests that public implementation functions are explicitly exported."""
    for module in _pillar_modules(pillar_name):
        public_functions = {
            name
            for name, obj in inspect.getmembers(module, inspect.isfunction)
            if not name.startswith("_") and obj.__module__ == module.__name__
        }

        undeclared = public_functions - set(module.__all__)

        assert not undeclared, f"{module.__name__}: undeclared functions {undeclared}"


@pytest.mark.parametrize("pillar_name", PILLARS)
def test_pillar_imports_independently(pillar_name):
    """Tests that each pillar imports successfully in a fresh Python process."""
    result = subprocess.run(
        [
            sys.executable,
            "-c",
            f"import lfkit.{pillar_name}",
        ],
        capture_output=True,
        text=True,
        check=False,
        timeout=60,
    )

    assert result.returncode == 0, result.stderr


def test_conditional_model_public_namespace():
    """Tests that the conditional constructor is exposed only through models."""
    from lfkit import lf, models

    assert callable(models.make_conditional_lf)
    assert not hasattr(lf, "make_conditional_lf")


def test_model_registry_preserves_identity():
    """Tests that registry lookups return the original public model functions."""
    from lfkit import models

    assert models.get_lf_model("schechter") is models.schechter

    assert models.get_lf_from_m_model("schechter") is models.schechter_from_m


def test_all_registered_models_are_public():
    """Tests that every registered model is exposed through the models pillar."""
    from lfkit import models

    public_objects = [getattr(models, name) for name in models.__all__]

    for name in models.available_lf_models():
        model = models.get_lf_model(name)

        assert any(model is obj for obj in public_objects), (
            f"Registered model is not public: {name}"
        )

    for name in models.available_lf_from_m_models():
        model = models.get_lf_from_m_model(name)

        assert any(model is obj for obj in public_objects), (
            f"Registered magnitude model is not public: {name}"
        )
