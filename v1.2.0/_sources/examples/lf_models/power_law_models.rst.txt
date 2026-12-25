.. |lfkitlogo| image:: /_static/logos/lfkit_logo-icon.png
   :alt: LFKit logo
   :width: 50px

|lfkitlogo| Power-law models
============================

Power-law models describe luminosity functions whose abundance changes as a
power of luminosity ratio :math:`L/L_*`. They are useful for simple scaling
tests, bright-end or faint-end approximations, and populations that do not need
a Schechter-like exponential cutoff.

Single power law
----------------

The single power law model has one slope. In magnitude space, this gives a
straight-line trend when shown on a logarithmic :math:`\Phi(M)` axis.

.. plot::
   :include-source: True
   :width: 520

   import numpy as np
   import matplotlib.pyplot as plt
   from lfkit.style import apply_style

   from lfkit.models import (
       broken_power_law_lf,
       double_power_law_lf,
       log_power_law_lf,
       power_law_lf,
   )

   absolute_mag = np.linspace(-24.0, -14.0, 500)
   alphas = [-0.5, -1.0, -1.5]

   apply_style(n_colors=len(alphas))

   fig, ax = plt.subplots()

   for alpha in alphas:
       ax.plot(
           absolute_mag,
           power_law_lf(
               absolute_mag,
               phi_star=1.0e-3,
               m_star=-20.5,
               alpha=alpha,
           ),
           label=rf"$\alpha={alpha}$",
       )

   ax.set_yscale("log")
   ax.invert_xaxis()
   ax.set_xlabel("Absolute magnitude $M$")
   ax.set_ylabel(
       r"$\Phi(M)$ [$\mathrm{Mpc}^{-3}\,\mathrm{mag}^{-1}$]",
   )
   ax.set_title("Single power law luminosity functions")
   ax.legend()
   plt.tight_layout()

Double and broken power laws
----------------------------

The double power law smoothly combines two slopes, while the broken power law
uses a sharp transition at :math:`M_*`. These forms are useful when the bright
and faint sides need different behaviour without using a Schechter cutoff.

.. plot::
   :include-source: True
   :width: 520

   import numpy as np
   import matplotlib.pyplot as plt
   from lfkit.style import apply_style, get_colors

   from lfkit.models import (
       broken_power_law_lf,
       double_power_law_lf,
       log_power_law_lf,
       power_law_lf,
   )


   absolute_mag = np.linspace(-24.0, -14.0, 500)
   colors = get_colors(3)

   apply_style()

   fig, ax = plt.subplots()
   ax.plot(
       absolute_mag,
       power_law_lf(
           absolute_mag,
           phi_star=1.0e-3,
           m_star=-20.5,
           alpha=-1.4,
       ),
       color=colors[0],
       label="Single power law",
   )
   ax.plot(
       absolute_mag,
       double_power_law_lf(
           absolute_mag,
           phi_star=1.0e-3,
           m_star=-20.5,
           alpha=-1.4,
           beta=-1.8,
       ),
       color=colors[1],
       label="Double power law",
   )
   ax.plot(
       absolute_mag,
       broken_power_law_lf(
           absolute_mag,
           phi_star=1.0e-3,
           m_star=-20.5,
           alpha_faint=-1.4,
           alpha_bright=-1.8,
       ),
       color=colors[2],
       label="Broken power law",
   )

   ax.set_yscale("log")
   ax.invert_xaxis()
   ax.set_xlabel("Absolute magnitude $M$")
   ax.set_ylabel(
       r"$\Phi(M)$ [$\mathrm{Mpc}^{-3}\,\mathrm{mag}^{-1}$]",
   )
   ax.set_title("Power-law luminosity functions")
   ax.legend()
   plt.tight_layout()


Log-normalized power law
------------------------

The log-normalized power law model is the same power law shape, but the
normalization is supplied as ``log_phi_star``. This is convenient for fitting
or sampling applications where the normalization is naturally varied in
logarithmic space.

.. plot::
   :include-source: True
   :width: 520

   import numpy as np
   import matplotlib.pyplot as plt
   from lfkit.style import apply_style

   from lfkit.models import (
       broken_power_law_lf,
       double_power_law_lf,
       log_power_law_lf,
       power_law_lf,
   )

   absolute_mag = np.linspace(-24.0, -14.0, 500)
   log_phi_stars = [-4.0, -3.5, -3.0]

   apply_style(n_colors=len(log_phi_stars))

   fig, ax = plt.subplots()

   for log_phi_star in log_phi_stars:
       ax.plot(
           absolute_mag,
           log_power_law_lf(
               absolute_mag,
               log_phi_star=log_phi_star,
               m_star=-20.5,
               alpha=-1.1,
           ),
           label=rf"$\log_{{10}}\phi_*={log_phi_star}$",
       )

   ax.set_yscale("log")
   ax.invert_xaxis()
   ax.set_xlabel("Absolute magnitude $M$")
   ax.set_ylabel(
       r"$\Phi(M)$ [$\mathrm{Mpc}^{-3}\,\mathrm{mag}^{-1}$]",
   )
   ax.set_title("Log-normalized power law models")
   ax.legend()
   plt.tight_layout()
