"""Public interface for photometric conversions."""

from lfkit.photometry.fluxes import (
    mag_to_maggies,
    magerr_to_ivar_maggies,
    maggies_to_mag,
)
from lfkit.photometry.luminosities import (
    luminosity_from_magnitude,
    luminosity_ratio,
    luminosity_ratio_from_magnitudes,
    luminosity_weight_from_magnitude,
    magnitude_difference_from_luminosity_ratio,
    magnitude_from_luminosity,
)
from lfkit.photometry.magnitudes import (
    absolute_magnitude,
    absolute_magnitude_from_luminosity_distance,
    apparent_magnitude,
    apparent_magnitude_from_luminosity_distance,
    total_magnitude_correction,
)

__all__ = [
    "absolute_magnitude",
    "absolute_magnitude_from_luminosity_distance",
    "apparent_magnitude",
    "apparent_magnitude_from_luminosity_distance",
    "luminosity_from_magnitude",
    "luminosity_ratio",
    "luminosity_ratio_from_magnitudes",
    "luminosity_weight_from_magnitude",
    "mag_to_maggies",
    "magerr_to_ivar_maggies",
    "maggies_to_mag",
    "magnitude_difference_from_luminosity_ratio",
    "magnitude_from_luminosity",
    "total_magnitude_correction",
]
