.. |lfkitlogo| image:: /_static/logos/lfkit_logo-icon.png
   :alt: LFKit logo
   :width: 50px

|lfkitlogo| Cosmology
=====================

LFKit provides a common functional interface for background cosmology
calculations using Astropy and PyCCL cosmology objects.

These utilities connect galaxy luminosity functions to observed
magnitudes, survey volumes, redshift distributions, and galaxy
evolution models.

All distances are returned in physical Mpc, volumes in physical
cubic Mpc, and lookback times in Gyr.

See :doc:`../about/cosmology_overview` for the mathematical definitions
and supported cosmological conventions.


Expansion history
-----------------

The dimensionless expansion rate describes the evolution of the
Hubble parameter relative to its present-day value.

Different matter densities and dark energy models produce different
expansion histories.

.. plot::
   :include-source: True
   :width: 700

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from astropy.cosmology import FlatLambdaCDM, Flatw0waCDM

   from lfkit.cosmology import (
       dimensionless_hubble_parameter,
       expansion_rate,
       hubble_parameter,
   )

   LABEL_SIZE = 15
   TICK_SIZE = 13
   TITLE_SIZE = 17
   LEGEND_SIZE = 12

   cosmologies = {
       r"$\Lambda$CDM, $\Omega_m=0.3$": FlatLambdaCDM(
           H0=70.0, Om0=0.3
       ),
       r"$\Lambda$CDM, $\Omega_m=0.4$": FlatLambdaCDM(
           H0=70.0, Om0=0.4
       ),
       r"$w_0w_a$CDM": Flatw0waCDM(
           H0=70.0,
           Om0=0.3,
           w0=-0.8,
           wa=0.3,
       ),
   }

   z = np.linspace(0.0, 3.0, 500)

   colors = cmr.take_cmap_colors(
       "cmr.guppy",
       len(cosmologies),
       cmap_range=(0.1, 0.8),
   )

   fig, axes = plt.subplots(1, 2, figsize=(12.0, 5.0))

   for (label, cosmo), color in zip(cosmologies.items(), colors):
       h = dimensionless_hubble_parameter(cosmo)
       expansion = expansion_rate(cosmo, z)
       hubble = hubble_parameter(cosmo, z)

       np.testing.assert_allclose(
           hubble,
           100.0 * h * expansion,
       )

       axes[0].plot(z, expansion, color=color, lw=3, label=label)
       axes[1].plot(z, hubble, color=color, lw=3, label=label)

   axes[0].set_ylabel(r"$E(z)$", fontsize=LABEL_SIZE)
   axes[1].set_ylabel(
       r"$H(z)$ [$\mathrm{km\,s^{-1}\,Mpc^{-1}}$]",
       fontsize=LABEL_SIZE,
   )

   axes[0].set_title("Normalized expansion", fontsize=TITLE_SIZE)
   axes[1].set_title("Hubble parameter", fontsize=TITLE_SIZE)

   for ax in axes:
       ax.set_xlabel("Redshift $z$", fontsize=LABEL_SIZE)
       ax.tick_params(axis="both", labelsize=TICK_SIZE)
       ax.legend(fontsize=LEGEND_SIZE)

   plt.tight_layout()


Cosmological distances and curvature
------------------------------------

The radial comoving distance measures distance along the line of
sight, while the transverse comoving distance accounts for spatial
curvature.

The luminosity distance connects intrinsic luminosity to observed
flux.

In a spatially flat universe, the radial and transverse comoving
distances are equal. This equality does not generally hold in
curved cosmologies.

.. plot::
   :include-source: True
   :width: 700

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from astropy.cosmology import LambdaCDM

   from lfkit.cosmology import (
       comoving_distance_mpc,
       transverse_comoving_distance_mpc,
       luminosity_distance_mpc,
   )

   LABEL_SIZE = 15
   TICK_SIZE = 13
   TITLE_SIZE = 17
   LEGEND_SIZE = 12

   cosmologies = {
       r"Open, $\Omega_k=0.1$": LambdaCDM(
           H0=70.0, Om0=0.3, Ode0=0.6
       ),
       r"Flat, $\Omega_k=0$": LambdaCDM(
           H0=70.0, Om0=0.3, Ode0=0.7
       ),
       r"Closed, $\Omega_k=-0.1$": LambdaCDM(
           H0=70.0, Om0=0.3, Ode0=0.8
       ),
   }

   z = np.linspace(0.01, 5.0, 500)

   colors = cmr.take_cmap_colors(
       "cmr.guppy",
       len(cosmologies),
       cmap_range=(0.1, 0.8),
   )

   fig, axes = plt.subplots(1, 2, figsize=(12.0, 5.0))

   for (label, cosmo), color in zip(cosmologies.items(), colors):
       radial = comoving_distance_mpc(cosmo, z)
       transverse = transverse_comoving_distance_mpc(cosmo, z)
       luminosity = luminosity_distance_mpc(cosmo, z)

       np.testing.assert_allclose(
           luminosity,
           (1.0 + z) * transverse,
       )

       axes[0].plot(
           z, luminosity, color=color, lw=3, label=label
       )

       axes[1].plot(
           z, transverse / radial, color=color, lw=3, label=label
       )

   axes[0].set_ylabel(
       r"$D_{\mathrm{L}}(z)$ [Mpc]",
       fontsize=LABEL_SIZE,
   )

   axes[1].set_ylabel(
       r"$D_{\mathrm{M}}(z)/\chi(z)$",
       fontsize=LABEL_SIZE,
   )

   axes[0].set_title("Luminosity distance", fontsize=TITLE_SIZE)
   axes[1].set_title("Effect of spatial curvature", fontsize=TITLE_SIZE)

   axes[1].axhline(1.0, color="gray", ls="--", lw=1)

   for ax in axes:
       ax.set_xlabel("Redshift $z$", fontsize=LABEL_SIZE)
       ax.tick_params(axis="both", labelsize=TICK_SIZE)
       ax.legend(fontsize=LEGEND_SIZE)

   plt.tight_layout()


Distance modulus and survey volume
----------------------------------

The distance modulus connects apparent and absolute magnitudes.

By default, LFKit uses physical luminosity distances without
Hubble rescaling. An explicit ``h`` value can be supplied for
luminosity functions defined using Hubble-scaled magnitudes.

The differential comoving volume converts a comoving galaxy
number density into a redshift distribution of number counts.
It scales linearly with the observed fraction of the sky.

.. plot::
   :include-source: True
   :width: 700

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from astropy.cosmology import Planck18

   from lfkit.cosmology import (
       dimensionless_hubble_parameter,
       luminosity_distance_mpc,
       distance_modulus,
       distance_modulus_from_luminosity_distance,
       differential_comoving_volume,
   )

   LABEL_SIZE = 15
   TICK_SIZE = 13
   TITLE_SIZE = 17
   LEGEND_SIZE = 12

   z = np.linspace(0.01, 3.0, 500)

   h = dimensionless_hubble_parameter(Planck18)
   distance = luminosity_distance_mpc(Planck18, z)

   mu = distance_modulus(Planck18, z)
   mu_scaled = distance_modulus(Planck18, z, h=h)

   np.testing.assert_allclose(
       mu,
       distance_modulus_from_luminosity_distance(distance),
   )

   np.testing.assert_allclose(
       mu_scaled,
       mu + 5.0 * np.log10(h),
   )

   colors = cmr.take_cmap_colors(
       "cmr.guppy",
       3,
       cmap_range=(0.1, 0.8),
   )

   fig, axes = plt.subplots(1, 2, figsize=(12.0, 5.0))

   axes[0].plot(
       z, mu, color=colors[0], lw=3, label="Physical"
   )

   axes[0].plot(
       z, mu_scaled, color=colors[1], lw=3, label="Hubble-scaled"
   )

   for frac_sky, color in zip([0.1, 0.4, 1.0], colors):
       volume = differential_comoving_volume(
           Planck18,
           z,
           frac_sky=frac_sky,
       )

       axes[1].plot(
           z,
           volume / 1e9,
           color=color,
           lw=3,
           label=rf"$f_{{\mathrm{{sky}}}}={frac_sky}$",
       )

   axes[0].set_ylabel(
       r"Distance modulus $\mu$ [mag]",
       fontsize=LABEL_SIZE,
   )

   axes[1].set_ylabel(
       r"$\mathrm{d}V_{\mathrm{c}}/\mathrm{d}z$ [$\mathrm{Gpc}^3$]",
       fontsize=LABEL_SIZE,
   )

   axes[0].set_title("Magnitude conventions", fontsize=TITLE_SIZE)
   axes[1].set_title("Survey volume", fontsize=TITLE_SIZE)

   for ax in axes:
       ax.set_xlabel("Redshift $z$", fontsize=LABEL_SIZE)
       ax.tick_params(axis="both", labelsize=TICK_SIZE)
       ax.legend(fontsize=LEGEND_SIZE)

   plt.tight_layout()


Lookback time and redshift inversion
-------------------------------------

The lookback time measures the elapsed cosmic time between
the emission of light at redshift :math:`z` and its observation today.

LFKit can also invert this relation numerically to recover redshift
from lookback time.

The inversion uses linear interpolation on a redshift grid.
Increasing ``nz`` improves the interpolation accuracy, while
``zmax`` determines the maximum supported redshift.

.. plot::
   :include-source: True
   :width: 700

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from astropy.cosmology import Planck18

   from lfkit.cosmology import (
       lookback_time_gyr,
       z_from_lookback_time,
   )

   LABEL_SIZE = 15
   TICK_SIZE = 13
   TITLE_SIZE = 17
   LEGEND_SIZE = 12

   z = np.linspace(0.01, 5.0, 500)
   time = lookback_time_gyr(Planck18, z)

   grid_sizes = [512, 2048, 8192]

   colors = cmr.take_cmap_colors(
       "cmr.guppy",
       len(grid_sizes),
       cmap_range=(0.1, 0.8),
   )

   fig, axes = plt.subplots(1, 2, figsize=(12.0, 5.0))

   axes[0].plot(z, time, color=colors[0], lw=3)

   for nz, color in zip(grid_sizes, colors):
       recovered_z = z_from_lookback_time(
           Planck18,
           time,
           zmax=10.0,
           nz=nz,
       )

       error = np.abs(recovered_z - z)

       axes[1].plot(
           z,
           error,
           color=color,
           lw=2,
           label=rf"$n_z={nz}$",
       )

   axes[0].set_ylabel("Lookback time [Gyr]", fontsize=LABEL_SIZE)
   axes[1].set_ylabel(
       r"$|z_{\mathrm{recovered}}-z|$",
       fontsize=LABEL_SIZE,
   )

   axes[0].set_title("Cosmological time", fontsize=TITLE_SIZE)
   axes[1].set_title("Redshift inversion accuracy", fontsize=TITLE_SIZE)

   axes[1].set_yscale("log")
   axes[1].legend(fontsize=LEGEND_SIZE)

   for ax in axes:
       ax.set_xlabel("Redshift $z$", fontsize=LABEL_SIZE)
       ax.tick_params(axis="both", labelsize=TICK_SIZE)

   plt.tight_layout()

The same functions accept PyCCL cosmology objects when the optional
dependency is installed. See :doc:`../about/cosmology_overview`
for examples using both backends.
