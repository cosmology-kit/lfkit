.. |lfkitlogo| image:: /_static/logos/lfkit_logo-icon.png
   :alt: LFKit logo
   :width: 50px

|lfkitlogo| Gaussian-like models
================================

Gaussian-like models describe localized luminosity populations with a peak and
a width. They are useful for toy models, narrow galaxy populations, or as
components in composite luminosity functions.

Gaussian luminosity function
----------------------------

The Gaussian model is defined directly in magnitude space. The parameter
``mean_absolute_mag`` controls the peak location, ``sigma_absolute_mag``
controls the width, and ``amplitude`` controls the total normalization.

.. plot::
   :include-source: True
   :width: 520

   import numpy as np
   import matplotlib.pyplot as plt
   from lfkit.style import apply_style

   from lfkit.models import gaussian_lf, lognormal_lf

   absolute_mag = np.linspace(-24.0, -14.0, 500)
   sigmas = [0.4, 0.8, 1.2]

   apply_style(n_colors=len(sigmas))

   fig, ax = plt.subplots()

   for sigma in sigmas:
       ax.plot(
           absolute_mag,
           gaussian_lf(
               absolute_mag,
               mean_absolute_mag=-20.5,
               sigma_absolute_mag=sigma,
               amplitude=1.0e-3,
           ),
           label=rf"$\sigma_M={sigma}$",
       )

   ax.set_yscale("log")
   ax.invert_xaxis()
   ax.set_xlabel("Absolute magnitude $M$")
   ax.set_ylabel(
       r"$\Phi(M)$ [$\mathrm{Mpc}^{-3}\,\mathrm{mag}^{-1}$]",
   )
   ax.set_title("Gaussian luminosity functions")
   ax.legend()
   plt.tight_layout()

Lognormal luminosity function
-----------------------------

The lognormal model is Gaussian in logarithmic luminosity rather than directly
Gaussian in magnitude. It is useful when the width of the population is more
naturally described in :math:`\log L`.

.. plot::
   :include-source: True
   :width: 520

   import numpy as np
   import matplotlib.pyplot as plt
   from lfkit.style import apply_style, get_colors

   from lfkit.models import gaussian_lf, lognormal_lf


   absolute_mag = np.linspace(-24.0, -14.0, 500)
   colors = get_colors(2)

   apply_style()

   fig, ax = plt.subplots()
   ax.plot(
       absolute_mag,
       gaussian_lf(
           absolute_mag,
           mean_absolute_mag=-20.5,
           sigma_absolute_mag=0.8,
           amplitude=1.0e-3,
       ),
       color=colors[0],
       label="Gaussian in magnitude",
   )
   ax.plot(
       absolute_mag,
       lognormal_lf(
           absolute_mag,
           mean_absolute_mag=-20.5,
           sigma_log_luminosity=0.35,
           amplitude=1.0e-3,
       ),
       color=colors[1],
       label="Lognormal in luminosity",
   )

   ax.set_yscale("log")
   ax.invert_xaxis()
   ax.set_xlabel("Absolute magnitude $M$")
   ax.set_ylabel(
       r"$\Phi(M)$ [$\mathrm{Mpc}^{-3}\,\mathrm{mag}^{-1}$]",
   )
   ax.set_title("Gaussian-like luminosity functions")
   ax.legend()
   plt.tight_layout()
