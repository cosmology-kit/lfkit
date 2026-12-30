# Changelog

All notable changes to LFKit will be documented in this file.

## [1.3.0] - 2026-12-30

Simplifies the public API, extends configurable luminosity function
weighting and selection, and eliminates redundant numerical evaluations.

### Added

- Arbitrary power-law luminosity weighting through the `beta`
  parameter of `luminosity_weight`.
- Configurable magnitude selection thresholds and widths through
  numerical, callable, and declarative parameter models.
- Keyword argument forwarding for luminosity distance, photometric
  correction, and volume weighting functions.
- Generalized exponential cutoff support across evolving and
  apparent-magnitude Schechter models.
- Regression tests for configurable weighting, model composition,
  parameter broadcasting, and computational reuse.

### Changed

- Consolidated absolute, apparent, and mixed magnitude integration
  into `integrated_number_density`.
- Extended `total_magnitude_correction` to support numerical and
  callable photometric corrections with configurable parameters.
- Moved photometric correction factories into their respective
  scientific backend modules while preserving public imports.
- Eliminated repeated distance and correction evaluations during
  magnitude-window integration.
- Reused absolute magnitude limits in catalog completeness calculations.
- Updated scientific examples and public API documentation.

### Fixed

- Preserved base luminosity functions when evaluating conditional
  luminosity modifiers and composite models.

### Removed

The following public API removals require migration of existing code:

- `lf_integrated_number_density`: use `integrated_number_density`
  with `apparent_m_faint` instead of `m_lim`.
- `magnitude_window_number_density`: use `integrated_number_density`
  with the same magnitude bounds.
- `evaluate_k_correction`: evaluate the correction callable directly.
- `evaluate_e_correction`: evaluate the correction callable directly.
- `evaluate_ke_correction`: use `total_magnitude_correction`
  from `lfkit.photometry`.
- Removed the redundant `lfkit.corrections.evaluators` module.
  Correction factories remain available from `lfkit.corrections`.

## [1.2.0] - 2026-12-25

### Added

- Generic normalized luminosity-function-weighted averages through
  `lf_weighted_average`, supporting arbitrary finite signed weights.

### Changed

- Simplified `mean_luminosity` to reuse `lf_weighted_average`.
- Dropped Python 3.10 support; Python 3.11 or later is now required.
- Added Python 3.14 support and CI coverage.
- Updated Python compatibility requirements in the documentation
  and linting configuration.

## [1.1.0] - 2026-12-04

Introduces a public visualization API with LFKit color palettes,
colormaps, and a unified Matplotlib plotting style.

### Added

- Public `lfkit.style` namespace for visualization utilities.
- Red, blue, and combined color palettes with configurable sampling,
  pastel blending, and opacity.
- Continuous and discrete colormaps and discrete color normalization.
- Configurable Matplotlib plotting style through `apply_style()`.
- Visualization examples and public API documentation.
- Comprehensive unit tests for color palettes and plotting styles.

### Changed

- Standardized plotting styles across all documentation examples.
- Simplified plotting examples by removing redundant color sampling
  and Matplotlib configuration.
- Migrated standalone plotting scripts and logo generation to the
  public visualization API.
- Centralized CMasher usage within the visualization package.
- Updated CI and tox configurations to include visualization
  dependencies.
- Improved documentation plot configuration and autosummary templates.

## [1.0.0] - 2026-12-03

First stable major release of LFKit, introducing a redesigned functional
public API, declarative luminosity function modelling, extended scientific
functionality, and improved numerical robustness.

### Added

- Declarative conditional luminosity function construction.
- Cacciato-style conditional luminosity functions for central and satellite
  galaxy populations.
- Extended composite, tabulated, and binned luminosity function models,
  including conditional models.
- Conditional luminosity function evaluation and integration over multiple
  conditioning coordinates.
- Conditional number density and weighted density calculations.
- Extended luminosity weighting, population fractions, and magnitude
  selection utilities, including smooth selection functions.
- Dedicated parameter evolution package with generic and named evolution
  models.
- Inverse luminosity-to-magnitude conversion and optional little-h scaling
  in distance-based magnitude conversions.
- Backend-independent cosmology utilities supporting Astropy and PyCCL,
  including distances, expansion history, comoving volumes, lookback
  times, and numerical redshift inversion.
- Public photometric correction constructors and evaluators.
- Extended filter response and photometric correction grid utilities.
- Scientific regression benchmarks and public API consistency tests.
- CI configurations with and without PyCCL.
- Comprehensive scientific theory documentation, executable examples,
  and a centralized scientific bibliography.

### Changed

- Reorganized the package into functional public namespaces.
- Replaced the class-based API with direct scientific functions and
  declarative model constructors.
- Simplified model discovery, parameter evolution, and conditional
  and composite model evaluation.
- Consolidated luminosity function integration, weighting, selection,
  population fractions, completeness, and redshift density calculations.
- Standardized parameter broadcasting and photometric conversion
  return types.
- Consolidated magnitude and luminosity conversions through shared
  photometric and cosmological utilities.
- Made Astropy a required dependency and PyCCL an optional dependency
  through the `ccl` installation extra.
- Changed the default Poggianti cosmology backend from PyCCL to Astropy.
- Improved photometric correction interpolation, filter response handling,
  and correction grid validation.
- Standardized scientific notation, mathematical conventions, and
  normalization definitions.
- Refactored documentation examples to use the public API directly,
  without user-defined numerical helpers or lambda expressions.

### Fixed

- Evolution correction sign convention in magnitude conversions.
- Parameter broadcasting, normalization constraints, and validation
  of non-finite coefficients and model outputs.
- Numerical robustness of luminosity function evaluation and integration.
- Reference magnitude, luminosity, distance, and flux floor validation.
- Numerical overflow and underflow in photometric inverse variance
  calculations.
- Cosmological distance and comoving volume calculations, including
  nonzero curvature and evolving dark energy.
- Scalar and multidimensional cosmology input handling.
- Photometric correction interpolation and zero-redshift anchoring.
- Inconsistent scientific notation, documentation equations, and examples.

### Removed

- Legacy class-based API and namespace infrastructure.
- Legacy `lfkit.api`, `lfkit.luminosity_functions`, and `lfkit.cosmo`
  packages.
- Legacy gamma luminosity function module.
- Redundant public aliases, model discovery infrastructure, cosmology
  constructors, and numerical helpers.
- Unused slow test marker.

### Breaking changes

- The `LuminosityFunction`, `ConditionalLuminosityFunction`, and
  `Corrections` classes have been removed.
- Model construction, discovery, evaluation, and integration interfaces
  have changed. Use the new functional public namespaces described below.
- Parameter evolution models now enforce finite coefficients and outputs,
  non-negative normalization, and compatible broadcasting shapes.
  Broadcast parameter arrays may be read-only.
- Removed `lfkit.utils.validators.validate_luminosity_distance`.
- Zero luminosity distances now produce the corresponding infinite
  magnitude limit.
- Non-finite photometric inverse variances are masked to zero.
- Invalid flux floors and non-finite reference luminosities raise
  `ValueError`.
- The evolution correction convention now follows
  `M = m - mu - k - e`. Users supplying custom evolution corrections
  should verify their sign convention.
- Cosmological calculations now accept Astropy or PyCCL cosmology objects
  through the backend-independent interface.
- PyCCL users must explicitly install `py-lfkit[ccl]`.
- Poggianti evolution correction remapping may exhibit small numerical
  differences due to the change in default cosmology backend.

### Migration guide

The new public API is organized into the following namespaces:

| Namespace | Functionality |
| --- | --- |
| `lfkit.models` | Luminosity function models, construction, and discovery |
| `lfkit.lf` | Integration, population statistics, selection, completeness, and redshift densities |
| `lfkit.parameters` | Parameter evolution models and evaluation |
| `lfkit.corrections` | Photometric corrections, filter responses, and correction grids |
| `lfkit.photometry` | Magnitude, luminosity, and flux conversions |
| `lfkit.cosmology` | Backend-independent cosmological calculations |
| `lfkit.utils` | Shared numerical and validation utilities |

Import functions directly from these public namespaces:

```python
from lfkit.models import schechter, make_conditional_lf
from lfkit.lf import integrated_number_density, conditional_number_density
from lfkit.parameters import m_star_linear_q, phi_star_linear_p
from lfkit.corrections import make_poggianti_corrections
from lfkit.photometry import absolute_magnitude
from lfkit.cosmology import luminosity_distance_mpc
```

Users upgrading from v0.7.0 should consult the updated API reference
and scientific examples when migrating existing workflows.

## [0.7.0] - 2026-11-19

### Added

- Shared numerical utilities for safe division and exponentiation.
- Dedicated photometric flux conversion module.
- Generic CSV loading utilities for local files and packaged resources.
- Regression tests for parameter broadcasting, interpolation, photometric
  conversions, and packaged correction grids.
- Downloader tests using native Astroquery and Astropy table objects.

### Changed

- Consolidated shared typing aliases and array validation.
- Unified parameter evaluation through a single broadcasting-aware evaluator.
- Simplified numerical integration and interpolation utilities.
- Separated numerical operations from scientific calculations.
- Separated photometric flux conversions from physical unit conversions.
- Moved Poggianti-specific table processing into the corrections module.
- Moved the Poggianti data downloader into its corresponding data package.
- Moved K-correction grid serialization into the K-correction grid module.
- Migrated bundled K-correction grids to JSON metadata without changing
  their numerical arrays.
- Updated internal imports and regenerated the API documentation.
- Migrated documentation cards to the current Sphinx Design syntax.

### Removed

- Redundant parameter evaluation and numerical integration helpers.
- Scientific data-specific functionality from the generic utilities package.
- Pickle-based serialization of K-correction grid metadata.

### Fixed

- Scalar and multidimensional interpolation behavior.
- Deterministic handling of duplicate interpolation coordinates.
- Inconsistent K-correction grid metadata keys.
- Astroquery table iteration in the Poggianti downloader.
- Overly broad exception handling in response directory discovery.
- Repository-wide lint violations.

### Breaking changes

- Several internal utility functions have been consolidated or relocated.
- Existing external K-correction grid files using pickle-based metadata
  must be migrated to the new serialization format.
