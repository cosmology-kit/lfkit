.. |lfkitlogo| image:: /_static/logos/lfkit_logo-icon.png
   :alt: LFKit logo
   :width: 50px

|lfkitlogo| Magnitudes and luminosities
=======================================

This page demonstrates the functional magnitude and luminosity utilities
provided by ``lfkit.photometry``, together with the apparent-magnitude
Schechter evaluator in ``lfkit.lf.models.schechter``.

These helpers are useful when a workflow needs to connect apparent magnitude,
absolute magnitude, luminosity distance, and luminosity ratios before applying
luminosity function calculations.

Completeness calculations and survey magnitude limits are covered on a separate
page.


LF from apparent magnitude
--------------------------

For models with apparent magnitude support,
The ``schechter_from_m`` function converts apparent magnitude to absolute
magnitude and evaluates the Schechter luminosity function.

This is useful when the natural input is an observed apparent magnitude rather
than an intrinsic absolute magnitude.

.. plot::
   :include-source: True
   :width: 520

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr
   import pyccl as ccl

   from lfkit.models import schechter_from_m

   LABEL_SIZE = 15
   TICK_SIZE = 13
   TITLE_SIZE = 17
   LEGEND_SIZE = 15

   cosmo = ccl.Cosmology(
       Omega_c=0.25,
       Omega_b=0.05,
       h=0.7,
       sigma8=0.8,
       n_s=0.96,
       transfer_function="bbks",
       matter_power_spectrum="linear",
   )



   apparent_mag = np.linspace(18.0, 26.0, 500)
   redshifts = [0.3, 0.6, 1.0]
   colors = cmr.take_cmap_colors(
           "cmr.guppy",
           len(redshifts),
           cmap_range=(0.0, 0.2),
       )

   fig, ax = plt.subplots(figsize=(7.0, 5.0))

   for z_value, color in zip(redshifts, colors):
       phi = schechter_from_m(
           cosmo,
           z_value,
           apparent_mag,
           phi_star=1.0e-3,
           m_star=-20.5,
           alpha=-1.1,
           h=0.7,
       )
       ax.plot(apparent_mag, phi, lw=3, color=color, label=rf"$z={z_value}$")

   ax.set_yscale("log")
   ax.set_xlabel("Apparent magnitude $m$", fontsize=LABEL_SIZE)
   ax.set_ylabel(
       r"$\Phi[m \rightarrow M(m,z)]$ [$\mathrm{Mpc}^{-3}\,\mathrm{mag}^{-1}$]",
       fontsize=LABEL_SIZE,
   )
   ax.set_title("LF evaluated from apparent magnitude", fontsize=TITLE_SIZE)
   ax.tick_params(axis="both", labelsize=TICK_SIZE)
   ax.legend(frameon=True, fontsize=LEGEND_SIZE, loc="best")
   plt.tight_layout()


Magnitude conversions
---------------------

The ``lfkit.photometry.magnitudes`` module provides functions for converting
between apparent and absolute magnitude.

The luminosity-distance versions are useful when a workflow already has a
distance array from another cosmology backend.

Both the cosmology-based and distance-based conversions accept an optional
``h`` argument. If supplied, the luminosity distance is multiplied by ``h``
before computing the distance modulus.

Zero luminosity distance returns the corresponding infinite magnitude limit
for finite input magnitudes and corrections.

.. plot::
   :include-source: True
   :width: 520

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from lfkit.photometry import (
       absolute_magnitude_from_luminosity_distance,
       apparent_magnitude_from_luminosity_distance,
   )

   LABEL_SIZE = 15
   TICK_SIZE = 13
   TITLE_SIZE = 17
   LEGEND_SIZE = 15

   luminosity_distance_mpc = np.linspace(100.0, 5000.0, 300)

   absolute_mag = absolute_magnitude_from_luminosity_distance(
       24.0,
       luminosity_distance_mpc,
   )

   apparent_mag = apparent_magnitude_from_luminosity_distance(
       -20.5,
       luminosity_distance_mpc,
   )

   red = cmr.take_cmap_colors("cmr.guppy", 3, cmap_range=(0.0, 0.2))[1]
   blue = cmr.take_cmap_colors("cmr.guppy", 3, cmap_range=(0.8, 1.0))[1]

   fig, ax = plt.subplots(figsize=(7.0, 5.0))
   ax.plot(
       luminosity_distance_mpc,
       absolute_mag,
       lw=3,
       color=red,
       label=r"$M(m=24, d_L)$",
   )
   ax.plot(
       luminosity_distance_mpc,
       apparent_mag,
       lw=3,
       color=blue,
       label=r"$m(M=-20.5, d_L)$",
   )

   ax.invert_yaxis()
   ax.set_xlabel(r"Luminosity distance $d_L$ [Mpc]", fontsize=LABEL_SIZE)
   ax.set_ylabel("Magnitude", fontsize=LABEL_SIZE)
   ax.set_title("Magnitude conversions", fontsize=TITLE_SIZE)
   ax.tick_params(axis="both", labelsize=TICK_SIZE)
   ax.legend(frameon=True, fontsize=LEGEND_SIZE, loc="best")
   plt.tight_layout()


Luminosity ratio from magnitudes
--------------------------------

The ``lfkit.photometry.luminosities`` module exposes helper functions for
magnitude and luminosity-ratio calculations.

This example converts absolute magnitude into the luminosity ratio
:math:`L/L_*`. Brighter galaxies have larger luminosity ratios, so the curve
increases toward more negative absolute magnitudes.

.. plot::
   :include-source: True
   :width: 520

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from lfkit.photometry import luminosity_ratio

   LABEL_SIZE = 15
   TICK_SIZE = 13
   TITLE_SIZE = 17

   absolute_mag = np.linspace(-24.0, -16.0, 300)
   ratio = luminosity_ratio(
       absolute_mag,
       -20.5,
   )

   fig, ax = plt.subplots(figsize=(7.0, 5.0))
   ax.plot(
       absolute_mag,
       ratio,
       lw=3,
       color=cmr.take_cmap_colors("cmr.guppy", 3, cmap_range=(0.0, 0.2))[1],
   )

   ax.set_yscale("log")
   ax.invert_xaxis()
   ax.set_xlabel("Absolute magnitude $M$", fontsize=LABEL_SIZE)
   ax.set_ylabel(r"Luminosity ratio $L/L_*$", fontsize=LABEL_SIZE)
   ax.set_title("Luminosity ratio from magnitudes", fontsize=TITLE_SIZE)
   ax.tick_params(axis="both", labelsize=TICK_SIZE)
   plt.tight_layout()


Luminosity and magnitude round-trip
-----------------------------------

The luminosity conversion functions accept an explicit reference magnitude
and reference luminosity.

For example, setting the reference magnitude to :math:`M_\star` and
the reference luminosity to unity expresses luminosities in units
of :math:`L_\star`.

.. testcode::

   import numpy as np

   from lfkit.photometry import (
       luminosity_from_magnitude,
       magnitude_from_luminosity,
   )

   absolute_mag = np.array([-23.0, -20.5, -18.0])

   luminosity = luminosity_from_magnitude(
       absolute_mag,
       reference_magnitude=-20.5,
       reference_luminosity=1.0,
   )

   recovered = magnitude_from_luminosity(
       luminosity,
       reference_magnitude=-20.5,
       reference_luminosity=1.0,
   )

   np.testing.assert_allclose(recovered, absolute_mag)

The inverse transformation is defined for finite, strictly positive
luminosities. Both transformations support NumPy broadcasting of
magnitudes and reference magnitudes.

The round-trip relation holds within the unclipped numerical range
of the forward luminosity conversion.

These transformations can also be imported directly from
``lfkit.photometry.luminosities``.


Magnitude conventions with little h
-----------------------------------

The distance-based conversions can be used directly, without constructing
a cosmology object.

.. testcode::

   import numpy as np

   from lfkit.photometry import (
       absolute_magnitude_from_luminosity_distance,
       apparent_magnitude_from_luminosity_distance,
   )

   apparent_mag = 24.0
   distance_mpc = 1000.0

   absolute_mag = absolute_magnitude_from_luminosity_distance(
       apparent_mag,
       distance_mpc,
       h=0.7,
       k_correction=0.3,
       e_correction=-0.1,
   )

   recovered = apparent_magnitude_from_luminosity_distance(
       absolute_mag,
       distance_mpc,
       h=0.7,
       k_correction=0.3,
       e_correction=-0.1,
   )

   expected = apparent_mag - (25.0 + 5.0 * np.log10(700.0)) - 0.3 + 0.1

   np.testing.assert_allclose(absolute_mag, expected)
   np.testing.assert_allclose(recovered, apparent_mag)

The same distance and correction conventions must be used in both
directions. Here, the negative evolution correction represents intrinsic
brightening relative to the reference epoch.


Cosmology-based magnitude conversions
-------------------------------------

When a cosmology and redshift are available, the luminosity distance
can be computed internally by the magnitude conversion functions.

The total magnitude correction combines the signed k-correction and
evolution correction. Both corrections must use the same convention
in the forward and inverse transformations.

.. testcode::

   import numpy as np
   from astropy.cosmology import Planck18

   from lfkit.cosmology import luminosity_distance_mpc
   from lfkit.photometry import (
       absolute_magnitude,
       absolute_magnitude_from_luminosity_distance,
       apparent_magnitude,
       total_magnitude_correction,
   )

   z = np.array([0.1, 0.5, 1.0])
   apparent_mag = np.array([20.0, 22.0, 24.0])

   k_correction = np.array([0.1, 0.3, 0.5])
   e_correction = np.array([-0.05, -0.1, -0.2])

   correction = total_magnitude_correction(
       k_correction=k_correction,
       e_correction=e_correction,
   )

   absolute_mag = absolute_magnitude(
       Planck18,
       z,
       apparent_mag,
       k_correction=k_correction,
       e_correction=e_correction,
   )

   recovered = apparent_magnitude(
       Planck18,
       z,
       absolute_mag,
       k_correction=k_correction,
       e_correction=e_correction,
   )

   distance = luminosity_distance_mpc(Planck18, z)

   absolute_mag_from_distance = (
       absolute_magnitude_from_luminosity_distance(
           apparent_mag,
           distance,
           k_correction=k_correction,
           e_correction=e_correction,
       )
   )

   np.testing.assert_allclose(
       correction,
       k_correction + e_correction,
   )

   np.testing.assert_allclose(recovered, apparent_mag)
   np.testing.assert_allclose(
       absolute_mag,
       absolute_mag_from_distance,
   )

The default convention uses physical absolute magnitudes.
Supply an explicit ``h`` value when working with Hubble-scaled
luminosity function measurements.


Photometric flux conversions
-----------------------------

The flux utilities convert AB magnitudes to maggies and propagate
magnitude uncertainties into flux inverse variances.

.. testcode::

   import numpy as np

   from lfkit.photometry import (
       mag_to_maggies,
       maggies_to_mag,
       magerr_to_ivar_maggies,
   )

   magnitude = np.array([20.0, 21.0, 22.0])
   sigma_m = np.array([0.1, 0.2, np.nan])

   flux = mag_to_maggies(magnitude)
   recovered = maggies_to_mag(flux)

   inverse_variance = magerr_to_ivar_maggies(
       magnitude,
       sigma_m,
   )

   np.testing.assert_allclose(recovered, magnitude)

   assert inverse_variance[0] > 0.0
   assert inverse_variance[1] > 0.0
   assert inverse_variance[2] == 0.0

Missing magnitude uncertainties are masked through zero inverse
variance, making these utilities suitable for preparing photometric
inputs for correction workflows.

The flux-to-magnitude conversion applies a configurable positive
flux floor. Zero and negative fluxes therefore map to a finite
limiting magnitude rather than a physical magnitude measurement.

.. testcode::

   measured_flux = np.array([1e-8, 0.0, -1e-9, np.nan])

   magnitude = maggies_to_mag(
       measured_flux,
       floor=1e-12,
   )

   np.testing.assert_allclose(
       magnitude[:3],
       [20.0, 30.0, 30.0],
   )

   assert np.isnan(magnitude[3])

The flux floor does not assign statistical weights or convert
non-detections into valid magnitude measurements.
