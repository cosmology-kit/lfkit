<p align="center">
  <img src="logo/lfkit_logo.svg" width="150">
</p>

# LFKit

[![CI](https://img.shields.io/github/actions/workflow/status/cosmology-kit/lfkit/ci.yml?branch=main&label=CI&color=28A8C8&style=flat-square)](https://github.com/cosmology-kit/lfkit/actions/workflows/ci.yml)
[![Docs](https://img.shields.io/github/actions/workflow/status/cosmology-kit/lfkit/docs.yml?branch=main&label=docs&color=28A8C8&style=flat-square)](https://github.com/cosmology-kit/lfkit/actions/workflows/docs.yml)
[![License](https://img.shields.io/github/license/cosmology-kit/lfkit?color=28A8C8&style=flat-square)](LICENSE)
[![PyPI](https://img.shields.io/pypi/v/py-lfkit?color=28A8C8&style=flat-square)](https://pypi.org/project/py-lfkit/)

**LFKit** is a modular Python toolkit for galaxy luminosity function modeling,
photometric corrections, and related calculations in astrophysics and cosmology.

It provides a functional interface for combining luminosity function models,
galaxy population statistics, photometric transformations, survey selection
effects, and cosmological calculations.

## Features

- **Luminosity functions:** Schechter, Gaussian, power-law, Saunders, gamma,
  composite, and non-parametric models.
- **Conditional luminosity functions:** halo-mass-dependent galaxy populations
  and occupation statistics.
- **Parameter evolution:** redshift-dependent luminosity function parameters
  with built-in and custom evolution models.
- **Luminosity function integrals:** number densities, luminosity densities,
  mean luminosities, and selection-weighted integrals.
- **Galaxy population fractions:** red, blue, and general population fractions.
- **Survey selection:** magnitude windows, catalog completeness, and
  luminosity-function-based redshift distributions.
- **Photometric corrections:** k-corrections and signed evolution corrections
  using Poggianti (1997) tables and the kcorrect backend.
- **Photometry:** magnitude, luminosity, and flux conversions, including
  little-h conventions.
- **Cosmology:** distances, expansion history, comoving volumes, and lookback
  times with Astropy and optional PyCCL support.

All components can be used independently or combined into larger analysis
and forecasting pipelines.

## Quick start

Evaluate a Schechter luminosity function:

```python
import numpy as np

from lfkit.lf.models.schechter import schechter

magnitude = np.linspace(-24.0, -16.0, 200)

phi = schechter(
    magnitude,
    phi_star=1e-3,
    m_star=-21.0,
    alpha=-1.1,
)
```

Discover available luminosity function models:

```python
from lfkit.lf.registry import available_lf_models, get_lf_model

print(available_lf_models())

lf = get_lf_model("schechter")
```

Construct photometric corrections:

```python
import numpy as np

from lfkit.corrections.evaluators import make_poggianti_corrections

k_func, e_func = make_poggianti_corrections(
    band="V",
    gal_type="E",
)

z = np.linspace(0.0, 1.5, 100)

k = k_func(z)
e = e_func(z)
ke = k + e
```

## Documentation

[View the documentation](https://cosmology-kit.github.io/lfkit/main/)

## Installation

Install LFKit from PyPI:

```bash
python -m pip install py-lfkit
````

Clone the repository and install it locally:

```bash
git clone https://github.com/cosmology-kit/lfkit.git
cd lfkit
python -m pip install -e .
```


## Citation

If you use **LFKit** in your research, please cite it.

```bibtex
@software{sarcevic2026lfkit,
  title   = {LFKit: Luminosity functions and photometric corrections toolkit},
  author  = {Šarčević, Nikolina},
  year    = {2026},
  version = {0.7.0},
  url     = {https://github.com/cosmology-kit/lfkit}
}
```


## License
MIT License © 2025 Niko Šarčević, Matthijs van der Wild, and contributors.
