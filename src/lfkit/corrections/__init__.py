"""Public interface for photometric corrections."""

from lfkit.corrections.color_anchors import fit_coeffs_from_bandcolor
from lfkit.corrections.evaluators import (
    evaluate_e_correction,
    evaluate_k_correction,
    evaluate_ke_correction,
    make_kcorrect_correction,
    make_poggianti_corrections,
)
from lfkit.corrections.filters import (
    DEFAULT_RESPONSE_MAP,
    KNOWN_FILTERSETS,
    list_supported,
    make_response_map,
    normalize_band,
    normalize_filterset,
    resolve_response_name,
    validate_coverage,
)
from lfkit.corrections.kcorrect_backend import build_kcorrect
from lfkit.corrections.kcorrect_from_color import kcorrect_from_bandcolor
from lfkit.corrections.kcorrect_grids import (
    build_kcorr_grid_package,
    compute_k_table,
    kcorr_interpolators,
    load_kcorr_package,
    save_kcorr_package,
)
from lfkit.corrections.poggianti1997 import (
    POGGIANTI1997_PKG,
    available_from_table,
    available_pairs,
    describe_poggianti1997_available,
    extract_sed_spectrum,
    extract_series,
    load_poggianti1997_tables,
    make_ecorr_interpolator,
    make_kcorr_interpolator,
    poggianti1997_lookback_time_gyr,
    poggianti1997_time_since_bb_gyr,
    poggianti1997_to_accelerating_redshift,
)
from lfkit.corrections.responses import (
    discover_response_dir_auto,
    kcorrect_supports_response_dir,
    list_available_responses,
    require_responses,
    write_kcorrect_response,
)

__all__ = [
    "DEFAULT_RESPONSE_MAP",
    "KNOWN_FILTERSETS",
    "POGGIANTI1997_PKG",
    "available_from_table",
    "available_pairs",
    "build_kcorr_grid_package",
    "build_kcorrect",
    "compute_k_table",
    "describe_poggianti1997_available",
    "discover_response_dir_auto",
    "evaluate_e_correction",
    "evaluate_k_correction",
    "evaluate_ke_correction",
    "extract_sed_spectrum",
    "extract_series",
    "fit_coeffs_from_bandcolor",
    "kcorr_interpolators",
    "kcorrect_from_bandcolor",
    "kcorrect_supports_response_dir",
    "list_available_responses",
    "list_supported",
    "load_kcorr_package",
    "load_poggianti1997_tables",
    "make_ecorr_interpolator",
    "make_kcorr_interpolator",
    "make_kcorrect_correction",
    "make_poggianti_corrections",
    "make_response_map",
    "normalize_band",
    "normalize_filterset",
    "poggianti1997_lookback_time_gyr",
    "poggianti1997_time_since_bb_gyr",
    "poggianti1997_to_accelerating_redshift",
    "require_responses",
    "resolve_response_name",
    "save_kcorr_package",
    "validate_coverage",
    "write_kcorrect_response",
]
