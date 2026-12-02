.. |lfkitlogo| image:: /_static/logos/lfkit_logo-icon.png
   :alt: LFKit logo
   :width: 50px

|lfkitlogo| kcorrect examples
=============================

This page provides basic, executable examples showing how to use
:func:`~lfkit.corrections.evaluators.make_kcorrect_correction` to compute **k-corrections** :math:`k(z)` using the
**kcorrect backend**.

LFKit’s kcorrect wrapper constructs an SED mixture from a **single rest-frame
two-band color constraint** (e.g. :math:`g-r` or :math:`r-i`) and then evaluates
:math:`k(z)` in a chosen **output response band**.

Plotting examples below are executable via ``.. plot::``.


Basic kcorrect k(z) from a rest-frame color
-------------------------------------------

In this example we construct a k-correction callable from one
rest-frame color constraint and evaluate :math:`k(z)` in a single output band.

.. plot::
   :include-source: True
   :width: 520

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from lfkit.corrections import make_kcorrect_correction

   # Colors
   cmap = "cmr.guppy"
   c_red = cmr.take_cmap_colors(cmap, 3, cmap_range=(0.0, 0.2))[1]
   c_blue = cmr.take_cmap_colors(cmap, 3, cmap_range=(0.8, 1.0))[1]

   # Output response curve for which we want k(z)
   response_out = "sdss_r0"

   # One rest-frame color constraint: (band_a - band_b) at z_phot (default 0)
   color = ("sdss_g0", "sdss_r0")
   color_value = 0.8

   k_func = make_kcorrect_correction(
       response_out=response_out,
       color=color,
       color_value=color_value,
       anchor_z0=True,
   )

   z = np.linspace(0.0, 2.0, 500)
   k = k_func(z)

   plt.figure(figsize=(7.0, 5.0))
   plt.plot(z, k, lw=3, color=c_blue)
   plt.xlabel("Redshift $z$", fontsize=15)
   plt.ylabel("$k$-correction [mag]", fontsize=15)
   plt.title("kcorrect $k(z)$ from one rest-frame color", fontsize=15)
   plt.tight_layout()


Red vs blue: vary the anchor color constraint
---------------------------------------------

Here we demonstrate “blue” vs “red” behavior by changing only the rest-frame
color constraint (which changes the implied SED mixture).

.. plot::
   :include-source: True
   :width: 520

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from lfkit.corrections import make_kcorrect_correction

   # Colors
   cmap = "cmr.guppy"
   c_red = cmr.take_cmap_colors(cmap, 3, cmap_range=(0.0, 0.2))[1]
   c_blue = cmr.take_cmap_colors(cmap, 3, cmap_range=(0.8, 1.0))[1]

   response_out = "sdss_r0"
   color = ("sdss_g0", "sdss_r0")

   # Two different rest-frame colors
   color_blue = 0.45
   color_red = 1.10

   k_blue = make_kcorrect_correction(
       response_out=response_out,
       color=color,
       color_value=color_blue,
       anchor_z0=True,
   )

   k_red = make_kcorrect_correction(
       response_out=response_out,
       color=color,
       color_value=color_red,
       anchor_z0=True,
   )

   z = np.linspace(0.0, 2.0, 600)

   plt.figure(figsize=(7.0, 5.0))
   plt.plot(
       z, k_blue(z), lw=3, color=c_blue,
       label=f"blue anchor: $g-r$={color_blue:.2f}"
   )
   plt.plot(
       z, k_red(z), lw=3, color=c_red,
       label=f"red anchor: $g-r$={color_red:.2f}"
   )
   plt.xlabel("Redshift $z$", fontsize=15)
   plt.ylabel("$k$-correction [mag]", fontsize=15)
   plt.title("kcorrect $k(z)$: changing the anchor color", fontsize=15)
   plt.legend(frameon=True, fontsize=12, loc="upper left")
   plt.tight_layout()


Output band choice: compute k(z) in different bands
---------------------------------------------------

In this example we keep the same rest-frame color constraint, but evaluate
:math:`k(z)` in multiple output response bands.

.. plot::
   :include-source: True
   :width: 520

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from lfkit.corrections import make_kcorrect_correction

   # Colors
   cmap = "cmr.guppy"
   c_red = cmr.take_cmap_colors(cmap, 3, cmap_range=(0.0, 0.2))[1]
   c_blue = cmr.take_cmap_colors(cmap, 3, cmap_range=(0.8, 1.0))[1]

   # One fixed rest-frame color constraint
   color = ("sdss_g0", "sdss_r0")
   color_value = 0.8

   # Different output bands / responses
   responses_out = [
       ("SDSS $r$", "sdss_r0"),
       ("SDSS $i$", "sdss_i0"),
       ("SDSS $g$", "sdss_g0"),
   ]

   z = np.linspace(0.0, 2.0, 600)

   plt.figure(figsize=(7.0, 5.0))

   # Use a simple progression between the two anchor colors
   colors = [c_blue, 0.5 * (np.array(c_blue) + np.array(c_red)), c_red]

   for (label, response_out), c in zip(responses_out, colors):
       k_func = make_kcorrect_correction(
           response_out=response_out,
           color=color,
           color_value=color_value,
           anchor_z0=True,
       )
       plt.plot(
           z, k_func(z),
           lw=3,
           label=label, color=c)

   plt.xlabel("Redshift $z$", fontsize=15)
   plt.ylabel("$k$-correction [mag]", fontsize=15)
   plt.title("kcorrect $k(z)$: different output bands", fontsize=15)
   plt.legend(frameon=True, fontsize=12, loc="upper left")
   plt.tight_layout()


Different color definitions: (g-r) vs (r-i)
-------------------------------------------

Here we compare two commonly used rest-frame color definitions, :math:`g-r`
and :math:`r-i`, and show how each choice changes the inferred SED mixture and
therefore :math:`k(z)`.

.. plot::
   :include-source: True
   :width: 520

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from lfkit.corrections import make_kcorrect_correction

   # Colors
   cmap = "cmr.guppy"
   c_red = cmr.take_cmap_colors(cmap, 3, cmap_range=(0.0, 0.2))[1]
   c_blue = cmr.take_cmap_colors(cmap, 3, cmap_range=(0.8, 1.0))[1]

   response_out = "sdss_r0"

   # Two commonly used rest-frame colors
   color_gr = ("sdss_g0", "sdss_r0")
   color_ri = ("sdss_r0", "sdss_i0")

   color_gr_value = 0.80
   color_ri_value = 0.40

   k_gr = make_kcorrect_correction(
       response_out=response_out,
       color=color_gr,
       color_value=color_gr_value,
       anchor_band="sdss_r0",
       anchor_z0=True,
   )

   k_ri = make_kcorrect_correction(
       response_out=response_out,
       color=color_ri,
       color_value=color_ri_value,
       anchor_band="sdss_r0",
       anchor_z0=True,
   )

   z = np.linspace(0.0, 2.0, 600)

   plt.figure(figsize=(7.0, 5.0))

   plt.plot(
       z, k_gr(z), lw=3, color=c_blue,
       label=f"$g-r$ = {color_gr_value:.2f}"
   )

   plt.plot(
       z, k_ri(z), lw=3, color=c_red,
       label=f"$r-i$ = {color_ri_value:.2f}"
   )

   plt.xlabel("Redshift $z$", fontsize=15)
   plt.ylabel("$k$-correction [mag]", fontsize=15)
   plt.title("kcorrect $k(z)$: different color constraints", fontsize=15)
   plt.legend(frameon=True, fontsize=15, loc="upper left")
   plt.tight_layout()



Cross-survey example: SDSS vs DECam vs Suprime-Cam
--------------------------------------------------

In this example we evaluate :math:`k(z)` for multiple surveys (different output
response curves) while keeping the same SDSS rest-frame color anchor.


.. plot::
   :include-source: True
   :width: 620

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from lfkit.corrections import make_kcorrect_correction

   # Colors
   cmap = "cmr.guppy"
   c_red = cmr.take_cmap_colors(cmap, 3, cmap_range=(0.0, 0.2))[1]
   c_blue = cmr.take_cmap_colors(cmap, 3, cmap_range=(0.8, 1.0))[1]

   # Keep the same rest-frame color anchor in SDSS responses
   color = ("sdss_g0", "sdss_r0")
   color_value_blue = 0.55
   color_value_red = 1.05

   surveys = [
       ("SDSS", "sdss_r0"),
       ("DECam", "decam_r"),
       ("Suprime-Cam", "subaru_suprimecam_r"),
   ]

   markers = {"SDSS": "o", "DECam": "s", "Suprime-Cam": "^"}

   z = np.linspace(0.0, 2.0, 700)

   plt.figure(figsize=(8.0, 5.6))

   for survey, response_out in surveys:
       k_blue = make_kcorrect_correction(
           response_out=response_out,
           color=color,
           color_value=color_value_blue,
           anchor_z0=True,
       )
       k_red = make_kcorrect_correction(
           response_out=response_out,
           color=color,
           color_value=color_value_red,
           anchor_z0=True,
       )

       plt.plot(
           z, k_blue(z),
           lw=2, marker=markers.get(survey, "o"), ms=7, markevery=40,
           color=c_blue,
           label=f"{survey} (blue anchor)"
       )
       plt.plot(
           z, k_red(z),
           lw=2, marker=markers.get(survey, "s"), ms=7, markevery=40,
           color=c_red,
           label=f"{survey} (red anchor)"
       )

   plt.xlabel("Redshift $z$", fontsize=15)
   plt.ylabel("$k$-correction [mag]", fontsize=15)
   plt.title("Cross-survey $k(z)$", fontsize=15)
   plt.legend(frameon=True, fontsize=11, loc="upper left")
   plt.tight_layout()


Listing available kcorrect responses
------------------------------------

This snippet lists response curve names available in your local kcorrect
installation. LFKit can auto-discover the installed response directory.

.. code-block:: python

   from lfkit.corrections import (
       discover_response_dir_auto,
       list_available_responses,
   )

   response_dir = discover_response_dir_auto()
   print("kcorrect response_dir:", response_dir)

   names = list_available_responses(response_dir)
   print(f"Found {len(names)} responses. First 30:")
   print(names[:30])





Inspecting metadata
-------------------


In this example we compute :math:`k(z)` and also print a few entries from the
metadata dictionary returned by the correction factory.

.. plot::
   :include-source: True
   :width: 520

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from lfkit.corrections import make_kcorrect_correction

   # Colors
   cmap = "cmr.guppy"
   c_red = cmr.take_cmap_colors(cmap, 3, cmap_range=(0.0, 0.2))[1]
   c_blue = cmr.take_cmap_colors(cmap, 3, cmap_range=(0.8, 1.0))[1]

   k_func, metadata = make_kcorrect_correction(
       response_out="sdss_r0",
       color=("sdss_g0", "sdss_r0"),
       color_value=0.8,
       anchor_z0=True,
       return_metadata=True,
   )

   # Plot k(z)
   z = np.linspace(0.0, 2.0, 400)
   plt.figure(figsize=(7.0, 5.0))
   plt.plot(z, k_func(z), lw=3, color=c_blue)
   plt.xlabel("Redshift $z$", fontsize=15)
   plt.ylabel("$k$-correction [mag]", fontsize=15)
   plt.title("kcorrect $k(z)$", fontsize=15)
   plt.tight_layout()

   # Also print a few construction details to the build log
   keys = [
       "k_backend",
       "response_out",
       "color",
       "color_value",
       "anchor_z0",
       "z_valid_min",
       "z_valid_max",
   ]
   for k in keys:
       if k in metadata:
           print(f"{k}: {metadata[k]}")



Registering a custom response curve
-----------------------------------

You can write a kcorrect-format ``.dat`` response curve file to a directory of
your choice, then point LFKit/kcorrect at that directory via ``response_dir=...``.

.. plot::
   :include-source: True
   :width: 620

   from tempfile import TemporaryDirectory

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from lfkit.corrections import (
       make_kcorrect_correction,
       require_responses,
       write_kcorrect_response,
   )

   wavelength = np.linspace(3500.0, 9500.0, 400)
   throughput = np.exp(
       -0.5 * ((wavelength - 6200.0) / 600.0) ** 2
   )

   redshift = np.linspace(0.0, 2.0, 400)

   with TemporaryDirectory() as directory:
       write_kcorrect_response(
           name="my_survey_r",
           wave_angst=wavelength,
           throughput=throughput,
           out_dir=directory,
           normalize=True,
       )

       require_responses(
           ["my_survey_r"],
           response_dir=directory,
       )

       custom_correction = make_kcorrect_correction(
           z_grid=redshift,
           response_out="my_survey_r",
           color=("sdss_g0", "sdss_r0"),
           color_value=0.8,
           response_dir=directory,
           anchor_z0=True,
       )

       custom_k = custom_correction(redshift)

   sdss_correction = make_kcorrect_correction(
       z_grid=redshift,
       response_out="sdss_r0",
       color=("sdss_g0", "sdss_r0"),
       color_value=0.8,
       anchor_z0=True,
   )

   red = cmr.take_cmap_colors(
       "cmr.guppy", 3, cmap_range=(0.0, 0.2)
   )[1]

   blue = cmr.take_cmap_colors(
       "cmr.guppy", 3, cmap_range=(0.8, 1.0)
   )[1]

   fig, axes = plt.subplots(1, 2, figsize=(12.0, 5.0))

   axes[0].plot(wavelength, throughput, lw=3, color=red)
   axes[0].set_xlabel(r"Wavelength [$\mathrm{\AA}$]", fontsize=15)
   axes[0].set_ylabel("Throughput", fontsize=15)
   axes[0].set_title("Custom response", fontsize=17)

   axes[1].plot(
       redshift, custom_k,
       lw=3, color=red, label="Custom response",
   )
   axes[1].plot(
       redshift, sdss_correction(redshift),
       lw=3, color=blue, label="SDSS r",
   )

   axes[1].set_xlabel("Redshift $z$", fontsize=15)
   axes[1].set_ylabel("K-correction [mag]", fontsize=15)
   axes[1].set_title("Photometric corrections", fontsize=17)
   axes[1].legend(frameon=True, fontsize=13)

   for ax in axes:
       ax.tick_params(axis="both", labelsize=13)

   fig.tight_layout()


Band-shifted K-corrections
--------------------------

The reference band used to define an absolute magnitude may be shifted
relative to the observed photometric band.

The ``band_shift`` argument controls this shift, while ``anchor_z0``
controls whether the correction is normalized to zero at zero redshift.

For shifted bands, the raw correction does not generally vanish at
zero redshift.

.. plot::
   :include-source: True
   :width: 720

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from lfkit.corrections import make_kcorrect_correction

   LABEL_SIZE = 15
   TICK_SIZE = 13
   TITLE_SIZE = 17
   LEGEND_SIZE = 13

   redshift = np.linspace(0.0, 2.0, 400)
   shifts = [0.0, 0.1, 0.3]

   colors = cmr.take_cmap_colors(
       "cmr.guppy", len(shifts), cmap_range=(0.0, 1.0)
   )

   fig, axes = plt.subplots(
       1, 2,
       figsize=(12.0, 5.0),
       sharex=True,
       sharey=True,
   )

   for ax, anchor_z0, title in zip(
       axes,
       [False, True],
       ["Raw corrections", "Zero-redshift normalized"],
   ):
       for shift, color in zip(shifts, colors):
           correction = make_kcorrect_correction(
               z_grid=redshift,
               response_out="sdss_r0",
               color=("sdss_g0", "sdss_r0"),
               color_value=0.4,
               band_shift=shift,
               anchor_z0=anchor_z0,
           )

           ax.plot(
               redshift,
               correction(redshift),
               lw=3,
               color=color,
               label=rf"$z_{{\rm shift}}={shift}$",
           )

       ax.axhline(0.0, color="black", ls=":", alpha=0.5)
       ax.set_xlabel("Redshift $z$", fontsize=LABEL_SIZE)
       ax.set_title(title, fontsize=TITLE_SIZE)
       ax.tick_params(axis="both", labelsize=TICK_SIZE)
       ax.legend(frameon=True, fontsize=LEGEND_SIZE)

   axes[0].set_ylabel(
       r"$K_r(z)$ [mag]", fontsize=LABEL_SIZE
   )

   fig.tight_layout()


Hyper Suprime-Cam photometric corrections
-----------------------------------------

LFKit recognizes the seven Hyper Suprime-Cam (HSC) broadband
responses: g, r, r2, i, i2, z, and y.

The HSC responses are distinct from the Subaru Suprime-Cam responses.
In particular, the r2 and i2 filters must not be treated as aliases
for the original r and i filters.

The official response curves are available from the
`HSC data release website <https://hsc-release.mtk.nao.ac.jp/>`_.

The response curves must be supplied locally in the kcorrect response
format. The ``write_kcorrect_response`` function can be used to convert
wavelength and throughput arrays to this format.

The example below assumes that the converted response files are stored
in ``~/.local/share/lfkit/responses`` with names such as
``subaru_hsc_g.dat`` and ``subaru_hsc_i2.dat``.

This example is not executed during the documentation build because
it requires externally supplied response files.

.. code-block:: python

   from pathlib import Path

   import numpy as np
   import matplotlib.pyplot as plt
   import cmasher as cmr

   from lfkit.corrections import (
       make_kcorrect_correction,
       resolve_response_name,
   )

   response_dir = Path.home() / ".local/share/lfkit/responses"

   redshift = np.linspace(0.0, 2.0, 400)
   bands = ["g", "r", "r2", "i", "i2", "z", "y"]

   colors = cmr.take_cmap_colors(
       "cmr.guppy", len(bands), cmap_range=(0.0, 1.0)
   )

   fig, ax = plt.subplots(figsize=(8.0, 5.5))

   for band, color in zip(bands, colors):
       response = resolve_response_name(
           filterset="hsc",
           band=band,
       )

       correction = make_kcorrect_correction(
           z_grid=redshift,
           response_out=response,
           color=("subaru_hsc_g", "subaru_hsc_r2"),
           color_value=0.4,
           response_dir=response_dir,
           anchor_z0=True,
       )

       ax.plot(
           redshift,
           correction(redshift),
           lw=2.5,
           color=color,
           label=band,
       )

   ax.set_xlabel("Redshift $z$", fontsize=15)
   ax.set_ylabel("K-correction [mag]", fontsize=15)
   ax.set_title("HSC photometric corrections", fontsize=17)
   ax.tick_params(axis="both", labelsize=13)
   ax.legend(frameon=True, fontsize=13, ncol=2)

   fig.tight_layout()
   plt.show()
