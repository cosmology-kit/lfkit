"""Unit tests for ``lfkit.corrections.kcorrect_backend``."""

from __future__ import annotations

from types import SimpleNamespace

import lfkit.corrections.kcorrect_backend as backend


def test_kc_cache_key_normalizes_values():
    """Tests that _kc_cache_key normalizes response_dir and numeric values."""
    key = backend._kc_cache_key(
        responses_in=("a",),
        responses_out=("b",),
        responses_map=("c",),
        response_dir=".",
        redshift_range=(0, 2),
        nredshift=4000,
        abcorrect=False,
    )

    assert isinstance(key, tuple)
    assert key[0] == ("a",)
    assert key[1] == ("b",)
    assert key[2] == ("c",)
    assert key[4] == (0.0, 2.0)
    assert key[5] == 4000
    assert key[6] is False


def test_build_kcorrect_passes_defaults(monkeypatch):
    """Tests that build_kcorrect forwards defaults correctly to kk.Kcorrect."""
    calls = {}

    class DummyKC:
        def __init__(self, **kwargs):
            calls.update(kwargs)

    monkeypatch.setattr(backend.kk, "Kcorrect", DummyKC)
    monkeypatch.setattr(backend, "require_responses", lambda *a, **k: None)
    monkeypatch.setattr(
        backend.inspect,
        "signature",
        lambda x: SimpleNamespace(parameters={}),
    )

    backend._build_kcorrect_cached.cache_clear()

    backend.build_kcorrect(responses_in=["r"])

    assert calls["responses"] == ["r"]
    assert calls["responses_out"] == ["r"]
    assert calls["responses_map"] == ["r"]
    assert calls["redshift_range"] == [0.0, 2.0]
    assert calls["nredshift"] == 4000
    assert calls["abcorrect"] is False


def test_build_kcorrect_calls_require_responses(monkeypatch):
    """Tests that require_responses is called for all response groups."""
    calls = []

    def fake_require(resps, response_dir):
        calls.append((tuple(resps), response_dir))

    monkeypatch.setattr(backend, "require_responses", fake_require)

    class DummyKC:
        def __init__(self, **kwargs):
            pass

    monkeypatch.setattr(backend.kk, "Kcorrect", DummyKC)
    monkeypatch.setattr(
        backend.inspect,
        "signature",
        lambda x: SimpleNamespace(parameters={}),
    )

    backend._build_kcorrect_cached.cache_clear()

    backend.build_kcorrect(responses_in=["a"], responses_out=["b"], responses_map=["c"])

    assert (("a",), None) in calls
    assert (("b",), None) in calls
    assert (("c",), None) in calls


def test_build_kcorrect_with_response_dir(monkeypatch, tmp_path):
    """Tests that response_dir is passed to kk.Kcorrect when supported."""
    calls = {}

    class DummyKC:
        def __init__(self, **kwargs):
            calls.update(kwargs)

    monkeypatch.setattr(backend.kk, "Kcorrect", DummyKC)
    monkeypatch.setattr(backend, "require_responses", lambda *a, **k: None)

    monkeypatch.setattr(
        backend.inspect,
        "signature",
        lambda x: SimpleNamespace(parameters={"response_dir": None}),
    )

    backend._build_kcorrect_cached.cache_clear()

    backend.build_kcorrect(
        responses_in=["r"],
        response_dir=tmp_path,
    )

    assert calls["response_dir"] == str(tmp_path)


def test_build_kcorrect_registers_custom_responses(monkeypatch, tmp_path):
    """Tests that custom responses are registered without native directory support."""
    calls = {}

    class DummyKC:
        def __init__(self, **kwargs):
            calls.update(kwargs)

    def fake_register(responses, response_dir):
        assert response_dir == tmp_path
        return {"r": "lfkit_custom_r"}

    monkeypatch.setattr(backend.kk, "Kcorrect", DummyKC)
    monkeypatch.setattr(
        backend,
        "_register_custom_responses",
        fake_register,
    )
    monkeypatch.setattr(
        backend,
        "require_responses",
        lambda *a, **k: None,
    )
    monkeypatch.setattr(
        backend.inspect,
        "signature",
        lambda x: SimpleNamespace(parameters={}),
    )

    backend._build_kcorrect_cached.cache_clear()

    backend.build_kcorrect(
        responses_in=["r"],
        response_dir=tmp_path,
    )

    assert calls["responses"] == ["lfkit_custom_r"]
    assert calls["responses_out"] == ["lfkit_custom_r"]
    assert calls["responses_map"] == ["lfkit_custom_r"]
    assert "response_dir" not in calls


def test_build_kcorrect_is_cached(monkeypatch):
    """Tests that identical build_kcorrect calls return cached instance."""
    instances = []

    class DummyKC:
        def __init__(self, **kwargs):
            instances.append(self)

    monkeypatch.setattr(backend.kk, "Kcorrect", DummyKC)
    monkeypatch.setattr(backend, "require_responses", lambda *a, **k: None)
    monkeypatch.setattr(
        backend.inspect,
        "signature",
        lambda x: SimpleNamespace(parameters={}),
    )

    backend._build_kcorrect_cached.cache_clear()

    a = backend.build_kcorrect(responses_in=["r"])
    b = backend.build_kcorrect(responses_in=["r"])

    assert a is b
    assert len(instances) == 1


def test_custom_response_backend_cache(tmp_path):
    """Tests that identical custom responses reuse cached backend instances."""
    import numpy as np

    from lfkit.corrections import (
        build_kcorrect,
        write_kcorrect_response,
    )

    wave = np.linspace(3500.0, 10000.0, 501)
    throughput = np.exp(-0.5 * ((wave - 6000.0) / 400.0) ** 2)

    write_kcorrect_response(
        name="custom_r",
        wave_angst=wave,
        throughput=throughput,
        out_dir=tmp_path,
    )

    first = build_kcorrect(
        responses_in=["custom_r"],
        response_dir=tmp_path,
        nredshift=100,
    )

    second = build_kcorrect(
        responses_in=["custom_r"],
        response_dir=tmp_path,
        nredshift=100,
    )

    assert first is second


def test_custom_response_overwrite_invalidates_backend(tmp_path):
    """Tests that changing a response file produces a new backend."""
    import numpy as np

    from lfkit.corrections import (
        build_kcorrect,
        write_kcorrect_response,
    )

    wave = np.linspace(3500.0, 10000.0, 501)
    instances = []
    values = []

    for center in (4800.0, 7600.0):
        throughput = np.exp(-0.5 * ((wave - center) / 400.0) ** 2)

        write_kcorrect_response(
            name="custom_r",
            wave_angst=wave,
            throughput=throughput,
            out_dir=tmp_path,
        )

        kc = build_kcorrect(
            responses_in=["custom_r"],
            response_dir=tmp_path,
            nredshift=200,
        )

        nt = kc.templates.restframe_flux.shape[0]
        coeffs = np.full(nt, 1.0 / nt)

        instances.append(kc)
        values.append(kc.kcorrect(redshift=0.5, coeffs=coeffs))

    assert instances[0] is not instances[1]
    assert np.max(np.abs(values[0] - values[1])) > 1e-3


def test_custom_response_mixed_with_native(tmp_path):
    """Tests that native and custom responses can be used together."""
    import numpy as np

    from lfkit.corrections import (
        build_kcorrect,
        write_kcorrect_response,
    )

    wave = np.linspace(3500.0, 10000.0, 501)
    throughput = np.exp(-0.5 * ((wave - 6000.0) / 400.0) ** 2)

    write_kcorrect_response(
        name="custom_r",
        wave_angst=wave,
        throughput=throughput,
        out_dir=tmp_path,
    )

    kc = build_kcorrect(
        responses_in=["sdss_g0", "custom_r"],
        responses_out=["custom_r"],
        responses_map=["custom_r"],
        response_dir=tmp_path,
        nredshift=200,
    )

    nt = kc.templates.restframe_flux.shape[0]
    coeffs = np.full(nt, 1.0 / nt)

    result = kc.kcorrect(redshift=0.5, coeffs=coeffs)

    assert result.shape == (1,)
    assert np.all(np.isfinite(result))


def test_custom_response_directory_isolation(tmp_path):
    """Tests that same-name responses in different directories remain independent."""
    import numpy as np

    from lfkit.corrections import (
        build_kcorrect,
        write_kcorrect_response,
    )

    wave = np.linspace(3500.0, 10000.0, 501)
    instances = []

    for directory, center in (
        ("a", 4800.0),
        ("b", 7600.0),
        ("c", 4800.0),
    ):
        response_dir = tmp_path / directory
        throughput = np.exp(-0.5 * ((wave - center) / 400.0) ** 2)

        write_kcorrect_response(
            name="custom_r",
            wave_angst=wave,
            throughput=throughput,
            out_dir=response_dir,
        )

        instances.append(
            build_kcorrect(
                responses_in=["custom_r"],
                response_dir=response_dir,
                nredshift=200,
            )
        )

    assert instances[0] is not instances[1]
    assert instances[0] is instances[2]

    nt = instances[0].templates.restframe_flux.shape[0]
    coeffs = np.full(nt, 1.0 / nt)

    first = instances[0].kcorrect(
        redshift=0.5,
        coeffs=coeffs,
    )
    second = instances[1].kcorrect(
        redshift=0.5,
        coeffs=coeffs,
    )

    assert np.max(np.abs(first - second)) > 1e-3


def test_custom_response_preserves_native_filter(tmp_path):
    """Tests that custom responses cannot overwrite native backend filters."""
    import numpy as np

    from lfkit.corrections import (
        build_kcorrect,
        write_kcorrect_response,
    )

    native = build_kcorrect(
        responses_in=["sdss_r0"],
        nredshift=200,
    )

    nt = native.templates.restframe_flux.shape[0]
    coeffs = np.full(nt, 1.0 / nt)

    expected = native.kcorrect(
        redshift=0.5,
        coeffs=coeffs,
    ).copy()

    wave = np.linspace(3500.0, 10000.0, 501)
    throughput = np.exp(-0.5 * ((wave - 7600.0) / 400.0) ** 2)

    write_kcorrect_response(
        name="sdss_r0",
        wave_angst=wave,
        throughput=throughput,
        out_dir=tmp_path,
    )

    custom = build_kcorrect(
        responses_in=["sdss_r0"],
        response_dir=tmp_path,
        nredshift=200,
    )

    assert custom is not native

    actual = custom.kcorrect(
        redshift=0.5,
        coeffs=coeffs,
    )

    assert np.max(np.abs(actual - expected)) > 1e-3

    restored = build_kcorrect(
        responses_in=["sdss_r0"],
        nredshift=200,
    )

    assert restored is native

    np.testing.assert_array_equal(
        restored.kcorrect(
            redshift=0.5,
            coeffs=coeffs,
        ),
        expected,
    )


def test_custom_response_missing_filter(tmp_path):
    """Tests that missing custom and native responses raise an informative error."""
    import pytest

    from lfkit.corrections import build_kcorrect

    with pytest.raises(ValueError, match="Missing kcorrect responses"):
        build_kcorrect(
            responses_in=["nonexistent_lfkit_filter"],
            response_dir=tmp_path,
        )


def test_custom_response_missing_directory(tmp_path):
    """Tests that nonexistent custom response directories are rejected."""
    import pytest

    from lfkit.corrections import build_kcorrect

    with pytest.raises(FileNotFoundError, match="response_dir"):
        build_kcorrect(
            responses_in=["sdss_r0"],
            response_dir=tmp_path / "missing",
        )


def test_packaged_response_automatic_registration(tmp_path, monkeypatch):
    """Tests that packaged responses load without an explicit response directory."""
    import numpy as np

    from lfkit.corrections import build_kcorrect, responses, write_kcorrect_response

    wave = np.linspace(3500.0, 10000.0, 501)
    throughput = np.exp(-0.5 * ((wave - 6000.0) / 400.0) ** 2)

    write_kcorrect_response(
        name="packaged_test_r",
        wave_angst=wave,
        throughput=throughput,
        out_dir=tmp_path,
    )

    monkeypatch.setattr(
        responses,
        "_packaged_response_dir",
        lambda: tmp_path,
    )

    kc = build_kcorrect(
        responses_in=["packaged_test_r"],
        nredshift=200,
    )

    nt = kc.templates.restframe_flux.shape[0]
    coeffs = np.full(nt, 1.0 / nt)

    result = kc.kcorrect(redshift=0.5, coeffs=coeffs)

    assert result.shape == (1,)
    assert np.all(np.isfinite(result))

    repeated = build_kcorrect(
        responses_in=["packaged_test_r"],
        nredshift=200,
    )

    assert repeated is kc


def test_custom_response_overrides_packaged(tmp_path, monkeypatch):
    """Tests that explicit custom responses take precedence over packaged responses."""
    import numpy as np

    from lfkit.corrections import build_kcorrect, responses, write_kcorrect_response

    packaged = tmp_path / "packaged"
    custom = tmp_path / "custom"

    wave = np.linspace(3500.0, 10000.0, 501)

    for directory, center in (
        (packaged, 4800.0),
        (custom, 7600.0),
    ):
        write_kcorrect_response(
            name="precedence_test_r",
            wave_angst=wave,
            throughput=np.exp(-0.5 * ((wave - center) / 400.0) ** 2),
            out_dir=directory,
        )

    monkeypatch.setattr(
        responses,
        "_packaged_response_dir",
        lambda: packaged,
    )

    first = build_kcorrect(
        responses_in=["precedence_test_r"],
        nredshift=200,
    )

    second = build_kcorrect(
        responses_in=["precedence_test_r"],
        response_dir=custom,
        nredshift=200,
    )

    assert first is not second

    nt = first.templates.restframe_flux.shape[0]
    coeffs = np.full(nt, 1.0 / nt)

    expected = first.kcorrect(redshift=0.5, coeffs=coeffs)
    actual = second.kcorrect(redshift=0.5, coeffs=coeffs)

    assert np.max(np.abs(expected - actual)) > 1e-3

    restored = build_kcorrect(
        responses_in=["precedence_test_r"],
        nredshift=200,
    )

    assert restored is first


def test_mixed_custom_packaged_native_responses(tmp_path, monkeypatch):
    """Tests that custom, packaged and native responses work in one backend."""
    import numpy as np

    from lfkit.corrections import build_kcorrect, responses, write_kcorrect_response

    packaged = tmp_path / "packaged"
    custom = tmp_path / "custom"

    wave = np.linspace(3500.0, 10000.0, 501)

    for directory, name, center in (
        (packaged, "mixed_packaged_r", 6000.0),
        (custom, "mixed_custom_i", 7600.0),
    ):
        write_kcorrect_response(
            name=name,
            wave_angst=wave,
            throughput=np.exp(-0.5 * ((wave - center) / 400.0) ** 2),
            out_dir=directory,
        )

    monkeypatch.setattr(
        responses,
        "_packaged_response_dir",
        lambda: packaged,
    )

    kc = build_kcorrect(
        responses_in=[
            "sdss_g0",
            "mixed_packaged_r",
            "mixed_custom_i",
        ],
        response_dir=custom,
        nredshift=200,
    )

    nt = kc.templates.restframe_flux.shape[0]
    coeffs = np.full(nt, 1.0 / nt)

    result = kc.kcorrect(redshift=0.5, coeffs=coeffs)

    assert result.shape == (3,)
    assert np.all(np.isfinite(result))


def test_packaged_response_preserves_native_filter(tmp_path, monkeypatch):
    """Tests that packaged responses override native filters without modifying them."""
    import numpy as np
    from kcorrect.response import ResponseDict

    from lfkit.corrections import build_kcorrect, responses, write_kcorrect_response

    with monkeypatch.context() as patch:
        patch.setattr(
            responses,
            "_packaged_response_dir",
            lambda: tmp_path / "missing",
        )

        native = build_kcorrect(
            responses_in=["sdss_r0"],
            nredshift=200,
        )

    registry = ResponseDict()
    original_response = registry["sdss_r0"]

    nt = native.templates.restframe_flux.shape[0]
    coeffs = np.full(nt, 1.0 / nt)
    expected = native.kcorrect(redshift=0.5, coeffs=coeffs).copy()

    wave = np.linspace(3500.0, 10000.0, 501)

    write_kcorrect_response(
        name="sdss_r0",
        wave_angst=wave,
        throughput=np.exp(-0.5 * ((wave - 7600.0) / 400.0) ** 2),
        out_dir=tmp_path,
    )

    with monkeypatch.context() as patch:
        patch.setattr(
            responses,
            "_packaged_response_dir",
            lambda: tmp_path,
        )

        packaged = build_kcorrect(
            responses_in=["sdss_r0"],
            nredshift=200,
        )

        actual = packaged.kcorrect(redshift=0.5, coeffs=coeffs)

        assert packaged is not native
        assert np.max(np.abs(actual - expected)) > 1e-3
        assert registry["sdss_r0"] is original_response

    with monkeypatch.context() as patch:
        patch.setattr(
            responses,
            "_packaged_response_dir",
            lambda: tmp_path / "missing",
        )

        restored = build_kcorrect(
            responses_in=["sdss_r0"],
            nredshift=200,
        )

    assert restored is native
    assert registry["sdss_r0"] is original_response

    np.testing.assert_array_equal(
        restored.kcorrect(redshift=0.5, coeffs=coeffs),
        expected,
    )


def test_packaged_response_overwrite_invalidates_backend(tmp_path, monkeypatch):
    """Tests that changing a packaged response invalidates the backend cache."""
    import numpy as np

    from lfkit.corrections import build_kcorrect, responses, write_kcorrect_response

    monkeypatch.setattr(
        responses,
        "_packaged_response_dir",
        lambda: tmp_path,
    )

    wave = np.linspace(3500.0, 10000.0, 501)
    instances = []
    values = []

    for center in (4800.0, 7600.0, 4800.0):
        write_kcorrect_response(
            name="packaged_cache_test_r",
            wave_angst=wave,
            throughput=np.exp(-0.5 * ((wave - center) / 400.0) ** 2),
            out_dir=tmp_path,
        )

        kc = build_kcorrect(
            responses_in=["packaged_cache_test_r"],
            nredshift=200,
        )

        nt = kc.templates.restframe_flux.shape[0]
        coeffs = np.full(nt, 1.0 / nt)

        instances.append(kc)
        values.append(kc.kcorrect(redshift=0.5, coeffs=coeffs))

    assert instances[0] is not instances[1]
    assert instances[0] is instances[2]

    assert np.max(np.abs(values[0] - values[1])) > 1e-3

    np.testing.assert_array_equal(values[0], values[2])
