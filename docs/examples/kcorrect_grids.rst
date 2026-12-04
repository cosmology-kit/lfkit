.. |lfkitlogo| image:: /_static/logos/lfkit_logo-icon.png
   :alt: LFKit logo
   :width: 50px

|lfkitlogo| k-correction grids
==============================

Precomputed k-correction grids are useful when the same photometric
corrections are evaluated repeatedly during luminosity function modelling,
catalog selection, or cosmological forecasts.

LFKit provides functions for constructing, interpolating, saving, and
loading these grids.

Each anchor represents a particular mixture of spectral templates.
Anchor labels are identifiers rather than physical galaxy classifications.


Loading packaged grids
----------------------

LFKit includes precomputed k-correction grids for several photometric
filter systems.

The following example loads the packaged SDSS grid and compares the
r-band corrections associated with its three template anchors.

The historical E, Sbc, and Im labels identify phenomenological
color-constrained template mixtures rather than uniquely determined
galaxy spectral types.

.. plot::
   :include-source: True

   from importlib.resources import as_file, files

   import matplotlib.pyplot as plt

   from lfkit.style import apply_style
   import numpy as np

   from lfkit.corrections import (
       kcorr_interpolators,
       load_kcorr_package,
   )

   resource = files("lfkit").joinpath(
       "data/kcorrect/grids/"
       "kcorrect__sdss__z0.0000_4.0__Nz801__bsnone.npz"
   )

   with as_file(resource) as path:
       package = load_kcorr_package(path)

   interpolators = kcorr_interpolators(package)
   redshift = np.linspace(0.0, 4.0, 500)

   apply_style()

   fig, ax = plt.subplots(figsize=(8, 5))

   for anchor in package["anchors"]:
       correction = interpolators[anchor]["sdss_r0"]

       ax.plot(
           redshift,
           correction(redshift),
           lw=2.5,
           label=anchor,
       )

   ax.set_xlabel(r"Redshift $z$")
   ax.set_ylabel(r"$k_r(z)$ [mag]")
   ax.legend()
   fig.tight_layout()
   plt.show()


Constructing color-constrained grids
------------------------------------

Template coefficients can be obtained from a specified two-band color.

A single color does not uniquely determine a spectral energy distribution.
The fitted coefficients provide one template mixture consistent with
the imposed photometric constraint.

Here, three different SDSS g-r colors define three anchors.
The corresponding template mixtures are evaluated in the g, r, and i
bands on a common redshift grid.

.. plot::
   :include-source: True

   import matplotlib.pyplot as plt

   from lfkit.style import apply_style
   import numpy as np

   from lfkit.corrections import (
       build_kcorr_grid_package,
       fit_coeffs_from_bandcolor,
       kcorr_interpolators,
   )

   responses = ["sdss_g0", "sdss_r0", "sdss_i0"]

   colors = {
       "g-r = 0.1": 0.1,
       "g-r = 0.4": 0.4,
       "g-r = 0.8": 0.8,
   }

   coeffs_by_anchor = {}

   for label, color_value in colors.items():
       coeffs, _ = fit_coeffs_from_bandcolor(
           color=("sdss_g0", "sdss_r0"),
           color_value=color_value,
           z_phot=0.0,
       )

       coeffs_by_anchor[label] = coeffs

   redshift = np.linspace(0.0, 2.0, 401)

   package = build_kcorr_grid_package(
       responses_in=responses,
       responses_out=None,
       responses_map=None,
       coeffs_by_anchor=coeffs_by_anchor,
       z_grid=redshift,
       band_shift=None,
       anchor_z0=True,
       redshift_range=(0.0, 2.0),
   )

   interpolators = kcorr_interpolators(package)

   apply_style()

   fig, axes = plt.subplots(
       1, 3,
       figsize=(13, 4),
       sharex=True,
       sharey=True,
   )

   for ax, response in zip(axes, responses, strict=True):
       for anchor in package["anchors"]:
           correction = interpolators[anchor][response]

           ax.plot(
               redshift,
               correction(redshift),
               lw=2.5,
               label=anchor,
           )

       ax.set_title(response)
       ax.set_xlabel(r"Redshift $z$")

   axes[0].set_ylabel(r"$k(z)$ [mag]")
   axes[-1].legend()

   fig.tight_layout()
   plt.show()


Raw and normalized grids
------------------------

The ``anchor_z0`` argument controls whether the backend correction
is retained or normalized by subtracting its value at zero redshift.

This distinction is particularly important for band-shifted corrections,
for which the raw correction need not vanish at zero redshift.

The normalization convention should be chosen consistently with the
definition of absolute magnitude used in the analysis.

.. plot::
   :include-source: True

   import matplotlib.pyplot as plt

   from lfkit.style import apply_style
   import numpy as np

   from lfkit.corrections import (
       build_kcorr_grid_package,
       fit_coeffs_from_bandcolor,
       kcorr_interpolators,
   )

   responses = ["sdss_r0"]

   coeffs, _ = fit_coeffs_from_bandcolor(
       color=("sdss_g0", "sdss_r0"),
       color_value=0.4,
   )

   redshift = np.linspace(0.0, 2.0, 401)

   apply_style()

   fig, ax = plt.subplots(figsize=(8, 5))

   for anchor_z0, label in [
       (False, "Raw correction"),
       (True, "Normalized correction"),
   ]:
       package = build_kcorr_grid_package(
           responses_in=responses,
           responses_out=None,
           responses_map=None,
           coeffs_by_anchor={"example": coeffs},
           z_grid=redshift,
           band_shift=0.1,
           anchor_z0=anchor_z0,
           redshift_range=(0.0, 2.0),
       )

       correction = kcorr_interpolators(package)["example"]["sdss_r0"]

       ax.plot(
           redshift,
           correction(redshift),
           lw=2.5,
           label=label,
       )

   ax.axhline(0.0, color="black", ls=":", alpha=0.5)
   ax.set_xlabel(r"Redshift $z$")
   ax.set_ylabel(r"$k_r(z)$ [mag]")
   ax.legend()

   fig.tight_layout()
   plt.show()


Saving and loading grids
------------------------

A grid package can be saved as a compressed NPZ file and loaded again
without repeating the template fitting or k-correction calculations.

The saved package contains the redshift samples, correction tables,
response names, anchor labels, and metadata.

.. testcode::

   from pathlib import Path
   from tempfile import TemporaryDirectory

   import numpy as np

   from lfkit.corrections import (
       build_kcorr_grid_package,
       fit_coeffs_from_bandcolor,
       kcorr_interpolators,
       load_kcorr_package,
       save_kcorr_package,
   )

   coeffs, _ = fit_coeffs_from_bandcolor(
       color=("sdss_g0", "sdss_r0"),
       color_value=0.4,
   )

   redshift = np.linspace(0.0, 2.0, 101)

   package = build_kcorr_grid_package(
       responses_in=["sdss_r0"],
       responses_out=None,
       responses_map=None,
       coeffs_by_anchor={"example": coeffs},
       z_grid=redshift,
       band_shift=None,
       redshift_range=(0.0, 2.0),
   )

   with TemporaryDirectory() as directory:
       path = Path(directory) / "corrections.npz"

       save_kcorr_package(package, path)
       restored = load_kcorr_package(path)

   correction = kcorr_interpolators(restored)["example"]["sdss_r0"]

   np.testing.assert_allclose(
       correction(redshift),
       package["K"]["example"][:, 0],
       atol=1e-12,
   )
