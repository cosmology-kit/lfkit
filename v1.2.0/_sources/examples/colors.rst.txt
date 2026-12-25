Plotting style and colors
=========================

LFKit provides a consistent Matplotlib plotting style, color palettes,
and colormaps for scientific visualizations.

The styling utilities are available through the public
:mod:`lfkit.style` namespace and require the optional visualization
dependencies::

   python -m pip install "py-lfkit[viz]"

The LFKit colors are based on the Guppy colormap from CMasher.


Default plotting style
----------------------

Use :func:`lfkit.style.apply_style` before creating a Matplotlib figure
to configure fonts, ticks, line widths, legends, figure dimensions,
and the default color cycle.

The default style uses five warm colors.

.. plot::
   :include-source: True

   import numpy as np
   import matplotlib.pyplot as plt

   from lfkit.style import apply_style

   apply_style()

   x = np.linspace(0, 2, 200)

   fig, ax = plt.subplots()

   for power in [1, 2, 3, 4, 5]:
       ax.plot(x, x**power, label=rf"$p={power}$")

   ax.set_xlabel("$x$")
   ax.set_ylabel("$x^p$")
   ax.set_title("Default LFKit plotting style")
   ax.legend()

   fig.tight_layout()


Color schemes
-------------

LFKit provides three named color schemes:

* ``red``: warm colors (default).
* ``blue``: cool colors.
* ``both``: a combination of warm and cool colors.

Use ``n_colors`` to specify the number of colors in the automatic
Matplotlib color cycle.

.. plot::
   :include-source: True

   import numpy as np
   import matplotlib.pyplot as plt

   from lfkit.style import apply_style

   x = np.linspace(0, 2, 200)

   apply_style()

   fig = plt.figure(figsize=(13, 4.5))

   for i, scheme in enumerate(["red", "blue", "both"], start=1):
       apply_style(scheme=scheme, n_colors=4)

       ax = fig.add_subplot(1, 3, i)

       for power in [1, 2, 3, 4]:
           ax.plot(x, x**power, label=rf"$p={power}$")

       ax.set_xlabel("$x$")
       ax.set_ylabel("$x^p$")
       ax.set_title(scheme.capitalize())
       ax.legend()

   fig.tight_layout()


Color palettes
--------------

The default ``palette`` contains five warm colors.

Use :func:`lfkit.style.get_colors` to sample a specified number
of colors for explicit color assignments.

.. plot::
   :include-source: True
   :width: 520

   import numpy as np
   import matplotlib.pyplot as plt

   from lfkit.style import apply_style, get_colors, palette

   apply_style()

   palettes = [
       palette,
       get_colors(8, scheme="red"),
       get_colors(8, scheme="blue"),
       get_colors(8, scheme="both"),
   ]

   labels = [
       "Default palette",
       "Red",
       "Blue",
       "Both",
   ]

   fig, axes = plt.subplots(4, 1, figsize=(7, 4.5))

   for ax, colors, label in zip(axes, palettes, labels):
       ax.barh(
           np.zeros(len(colors)),
           np.ones(len(colors)),
           left=np.arange(len(colors)),
           color=colors,
       )
       ax.set_xlim(0, len(colors))
       ax.set_title(label)
       ax.set_axis_off()

   fig.tight_layout()


Pastel colors and opacity
-------------------------

The ``pastel_amount`` argument blends colors with white.
The ``alpha`` argument controls their opacity.

Both arguments accept values between zero and one.

.. plot::
   :include-source: True
   :width: 520

   import numpy as np
   import matplotlib.pyplot as plt

   from lfkit.style import apply_style, get_colors

   apply_style()

   palettes = [
       get_colors(6, scheme="both"),
       get_colors(6, scheme="both", pastel_amount=0.25),
       get_colors(6, scheme="both", pastel_amount=0.50),
       get_colors(6, scheme="both", alpha=0.50),
   ]

   labels = [
       "Original colors",
       "25% pastel",
       "50% pastel",
       "50% opacity",
   ]

   fig, axes = plt.subplots(4, 1, figsize=(7, 4.5))

   for ax, colors, label in zip(axes, palettes, labels):
       ax.barh(
           np.zeros(len(colors)),
           np.ones(len(colors)),
           left=np.arange(len(colors)),
           color=colors,
       )
       ax.set_xlim(0, len(colors))
       ax.set_title(label)
       ax.set_axis_off()

   fig.tight_layout()

Pastel colors can also be used in the automatic color cycle.

.. code-block:: python

   from lfkit.style import apply_style

   apply_style(
       scheme="both",
       n_colors=6,
       pastel_amount=0.25,
   )

Individual colors can be blended with white using
:func:`lfkit.style.pastelize`.

.. testcode::

   from lfkit.style import palette, pastelize

   color = pastelize(palette[0], amount=0.25)

   assert color.startswith("#")


Custom color sampling
---------------------

The ``cmap_range`` argument overrides the named color scheme and
samples colors from a specified interval of the underlying colormap.

.. plot::
   :include-source: True
   :width: 520

   import numpy as np
   import matplotlib.pyplot as plt

   from lfkit.style import apply_style, get_colors

   apply_style()

   palettes = [
       get_colors(8, cmap_range=(0.0, 1.0)),
       get_colors(8, cmap_range=(0.3, 0.7)),
   ]

   labels = [
       "Full colormap",
       "Central colormap interval",
   ]

   fig, axes = plt.subplots(2, 1, figsize=(7, 2.5))

   for ax, colors, label in zip(axes, palettes, labels):
       ax.barh(
           np.zeros(len(colors)),
           np.ones(len(colors)),
           left=np.arange(len(colors)),
           color=colors,
       )
       ax.set_xlim(0, len(colors))
       ax.set_title(label)
       ax.set_axis_off()

   fig.tight_layout()


Continuous and discrete colormaps
---------------------------------

LFKit provides a continuous colormap with 256 colors spanning the
full Guppy colormap and a discrete colormap corresponding to the
default five-color palette.

The discrete normalization ``norm`` maps integer category indices
to the corresponding palette colors.

.. plot::
   :include-source: True
   :width: 520

   import numpy as np
   import matplotlib.pyplot as plt

   from lfkit.style import apply_style, cmap, cmap_discrete, norm

   apply_style()

   gradient = np.linspace(0, 1, 256)[None, :]
   categories = np.arange(cmap_discrete.N)[None, :]

   fig, axes = plt.subplots(3, 1, figsize=(7, 3.5))

   axes[0].imshow(gradient, aspect="auto", cmap=cmap)
   axes[0].set_title("Continuous colormap")

   axes[1].imshow(gradient, aspect="auto", cmap=cmap.reversed())
   axes[1].set_title("Reversed colormap")

   axes[2].imshow(
       categories,
       aspect="auto",
       cmap=cmap_discrete,
       norm=norm,
   )
   axes[2].set_title("Discrete colormap")

   for ax in axes:
       ax.set_axis_off()

   fig.tight_layout()


Local plotting style
--------------------

By default, ``apply_style`` modifies the global Matplotlib settings.
Use ``matplotlib.rc_context`` to restrict these changes to a local
context.

.. plot::
   :include-source: True

   import numpy as np
   import matplotlib as mpl
   import matplotlib.pyplot as plt

   from lfkit.style import apply_style

   x = np.linspace(0, 2 * np.pi, 200)

   with mpl.rc_context():
       apply_style(scheme="blue", n_colors=3)

       fig, ax = plt.subplots()

       ax.plot(x, np.sin(x), label="Sine")
       ax.plot(x, np.cos(x), label="Cosine")
       ax.plot(x, np.sin(2 * x), label="Second harmonic")

       ax.set_xlabel("$x$")
       ax.set_ylabel("$f(x)$")
       ax.legend()

       fig.tight_layout()
