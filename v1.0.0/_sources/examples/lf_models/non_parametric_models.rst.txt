.. |lfkitlogo| image:: /_static/logos/lfkit_logo-icon.png
   :alt: LFKit logo
   :width: 50px

|lfkitlogo| Non-parametric luminosity functions
===============================================

Non-parametric luminosity functions describe galaxy populations using
tabulated or binned measurements rather than an assumed analytic form.

LFKit supports four non-parametric representations:

* Tabulated luminosity functions in absolute magnitude.
* Binned luminosity functions in absolute magnitude.
* Tabulated conditional luminosity functions.
* Binned conditional luminosity functions.

The conditioning coordinate can represent redshift, halo mass, stellar
mass, comoving distance, or another physical quantity.


Tabulated luminosity functions
------------------------------

A tabulated luminosity function is specified by magnitude coordinates
and corresponding luminosity function values.

Interpolation can be performed directly in :math:`\phi` or in
:math:`\log_{10}\phi`.

Logarithmic interpolation requires strictly positive tabulated values
and can be useful when the luminosity function spans several orders
of magnitude.

.. plot::
    :include-source: True
    :width: 520

    import matplotlib.pyplot as plt
    import numpy as np
    import cmasher as cmr

    from lfkit.models import schechter, tabulated_lf

    magnitude = np.linspace(-24.0, -16.0, 500)
    magnitude_grid = np.linspace(-24.0, -16.0, 12)

    parameters = {
        "phi_star": 1e-3,
        "m_star": -20.5,
        "alpha": -1.1,
    }

    phi_grid = schechter(magnitude_grid, **parameters)

    phi_linear = tabulated_lf(
        magnitude,
        magnitude_grid=magnitude_grid,
        phi_grid=phi_grid,
    )

    phi_log = tabulated_lf(
        magnitude,
        magnitude_grid=magnitude_grid,
        phi_grid=phi_grid,
        log_phi=True,
    )

    colors = cmr.take_cmap_colors(
        "cmr.guppy", 4, cmap_range=(0.0, 1.0)
    )

    fig, ax = plt.subplots(figsize=(7.0, 5.0))

    ax.plot(
        magnitude,
        schechter(magnitude, **parameters),
        color="black",
        linestyle="--",
        label="Analytic reference",
    )
    ax.plot(magnitude, phi_linear, lw=3, color=colors[0],
            label="Linear interpolation")
    ax.plot(magnitude, phi_log, lw=3, color=colors[-1],
            label="Logarithmic interpolation")
    ax.scatter(
        magnitude_grid,
        phi_grid,
        color="black",
        s=20,
        label="Tabulated values",
        zorder=3,
    )

    ax.set_yscale("log")
    ax.set_xlabel("Absolute magnitude", fontsize=15)
    ax.set_ylabel(r"$\phi(M)$", fontsize=15)
    ax.legend(frameon=True, fontsize=13)

    ax.tick_params(axis="both", labelsize=13)
    fig.tight_layout()

Interpolation is continuous within the supplied grid, but its
derivatives need not be continuous at the grid points.

Values outside the grid are assigned ``fill_value``, which defaults
to zero.


Binned luminosity functions
---------------------------

A binned luminosity function assigns a constant density to each
magnitude interval,

.. math::

    \phi(M) = \phi_i,
    \qquad M_i \leq M < M_{i+1}.

The supplied values represent differential number densities per unit
magnitude, not integrated galaxy counts.

All bins are left-inclusive and right-exclusive, including the final
bin.

.. plot::
    :include-source: True
    :width: 520

    import matplotlib.pyplot as plt
    import numpy as np
    import cmasher as cmr

    from lfkit.models import binned_lf, schechter

    magnitude = np.linspace(-24.5, -15.5, 1000)
    magnitude_edges = np.linspace(-24.0, -16.0, 17)

    magnitude_centers = 0.5 * (
        magnitude_edges[:-1] + magnitude_edges[1:]
    )

    phi_bins = schechter(
        magnitude_centers,
        phi_star=1e-3,
        m_star=-20.5,
        alpha=-1.1,
    )

    phi = binned_lf(
        magnitude,
        magnitude_bin_edges=magnitude_edges,
        phi_bin_values=phi_bins,
    )

    colors = cmr.take_cmap_colors(
        "cmr.guppy", 4, cmap_range=(0.0, 1.0)
    )

    fig, ax = plt.subplots(figsize=(7.0, 5.0))

    ax.plot(magnitude, phi, lw=3, color=colors[0], label="Binned LF")
    ax.scatter(
        magnitude_centers,
        phi_bins,
        color="black",
        s=20,
        label="Bin values",
    )

    ax.set_xlabel("Absolute magnitude", fontsize=15)
    ax.set_ylabel(r"$\phi(M)$", fontsize=15)
    ax.legend(frameon=True, fontsize=13)

    ax.tick_params(axis="both", labelsize=13)
    fig.tight_layout()

The bin values in this example are synthetic estimates evaluated at
the bin centers. Observational bin averages can be supplied directly.


Conditional tabulated luminosity functions
------------------------------------------

A conditional tabulated luminosity function describes the dependence
of the luminosity function on magnitude and a second coordinate,

.. math::

    \phi(M_i \mid c_j) = \phi_{ji}.

The supplied table has shape
``(condition_grid.size, magnitude_grid.size)``.

LFKit performs bilinear interpolation between adjacent grid points.
When logarithmic interpolation is enabled, the interpolation is
performed in the logarithm of the luminosity function.

The following example constructs a synthetic redshift-dependent
luminosity function and evaluates it at intermediate redshifts.

.. plot::
    :include-source: True
    :width: 520

    import matplotlib.pyplot as plt
    import numpy as np
    import cmasher as cmr

    from lfkit.models import conditional_tabulated_lf, schechter
    from lfkit.parameters import linear, power_law

    magnitude = np.linspace(-24.0, -16.0, 500)
    magnitude_grid = np.linspace(-24.0, -16.0, 32)
    redshift_grid = np.linspace(0.0, 2.0, 9)

    phi_grid = schechter(
        magnitude_grid[None, :],
        phi_star=power_law(
            redshift_grid[:, None],
            amplitude=1e-3,
            exponent=0.8,
            offset=1.0,
        ),
        m_star=linear(
            redshift_grid[:, None],
            intercept=-20.5,
            slope=-0.7,
        ),
        alpha=-1.1,
    )

    redshift = np.array([0.15, 0.65, 1.15, 1.65])

    phi = conditional_tabulated_lf(
        magnitude[None, :],
        redshift[:, None],
        magnitude_grid=magnitude_grid,
        condition_grid=redshift_grid,
        phi_grid=phi_grid,
        log_phi=True,
    )

    colors = cmr.take_cmap_colors(
        "cmr.guppy", 4, cmap_range=(0.0, 1.0)
    )

    fig, ax = plt.subplots(figsize=(7.0, 5.0))

    for z, values, color in zip(redshift, phi, colors):
        ax.plot(
            magnitude, values,
            lw=3, color=color, label=f"z = {z:.2f}",
        )

    ax.set_yscale("log")
    ax.set_xlabel("Absolute magnitude", fontsize=15)
    ax.set_ylabel(r"$\phi(M \mid z)$", fontsize=15)
    ax.legend(frameon=True, fontsize=13)

    ax.tick_params(axis="both", labelsize=13)
    fig.tight_layout()

The same interface can be used for other conditioning coordinates.
No redshift-specific or distance-specific interpolation model is
required.

Logarithmic interpolation can improve relative accuracy for rapidly
varying positive luminosity functions, although its suitability
depends on the underlying measurements.


Conditional binned luminosity functions
---------------------------------------

A conditional binned luminosity function assigns a constant density
to each magnitude and condition interval,

.. math::

    \phi(M \mid c) = \phi_{ji},

where

.. math::

    M_i \leq M < M_{i+1},
    \qquad
    c_j \leq c < c_{j+1}.

The supplied values have shape
``(condition_bin_edges.size - 1, magnitude_bin_edges.size - 1)``.

This representation is useful when luminosity functions are measured
independently in different redshift or population bins.

.. plot::
    :include-source: True
    :width: 520

    import matplotlib.pyplot as plt
    import numpy as np
    import cmasher as cmr

    from lfkit.models import conditional_binned_lf, schechter
    from lfkit.parameters import linear, power_law

    magnitude_edges = np.linspace(-24.0, -16.0, 17)
    redshift_edges = np.linspace(0.0, 2.0, 9)

    magnitude_centers = 0.5 * (
        magnitude_edges[:-1] + magnitude_edges[1:]
    )
    redshift_centers = 0.5 * (
        redshift_edges[:-1] + redshift_edges[1:]
    )

    phi_bins = schechter(
        magnitude_centers[None, :],
        phi_star=power_law(
            redshift_centers[:, None],
            amplitude=1e-3,
            exponent=0.8,
            offset=1.0,
        ),
        m_star=linear(
            redshift_centers[:, None],
            intercept=-20.5,
            slope=-0.7,
        ),
        alpha=-1.1,
    )

    magnitude = np.linspace(-24.0, -16.0, 400, endpoint=False)
    redshift = np.linspace(0.0, 2.0, 200, endpoint=False)

    phi = conditional_binned_lf(
        magnitude[None, :],
        redshift[:, None],
        magnitude_bin_edges=magnitude_edges,
        condition_bin_edges=redshift_edges,
        phi_bin_values=phi_bins,
    )

    fig, ax = plt.subplots(figsize=(7.0, 5.0))

    image = ax.pcolormesh(
        magnitude,
        redshift,
        np.log10(phi),
        shading="auto",
        cmap="cmr.guppy",
    )

    fig.colorbar(image, ax=ax, label=r"$\log_{10}\phi(M \mid z)$")

    ax.set_xlabel("Absolute magnitude", fontsize=15)
    ax.set_ylabel("Redshift", fontsize=15)

    ax.tick_params(axis="both", labelsize=13)
    fig.tight_layout()


Integration and population statistics
-------------------------------------

Non-parametric luminosity functions can be passed directly to the
standard LFKit integration utilities.

For a conditional table, the number density at a fixed conditioning
coordinate is

.. math::

    n(c) =
    \int_{M_{\mathrm{bright}}}^{M_{\mathrm{faint}}}
    \phi(M \mid c)\,\mathrm{d}M.

The following example constructs a synthetic conditional LF table
from an analytic evolving Schechter model.

The integrated number density obtained from the interpolated table
is compared with the direct integration of the analytic model.

.. plot::
    :include-source: True
    :width: 620

    import numpy as np
    import matplotlib.pyplot as plt
    import cmasher as cmr

    from lfkit.lf import (
        conditional_number_density,
        integrated_number_density,
    )
    from lfkit.models import (
        conditional_tabulated_lf,
        evolving_schechter,
    )

    magnitude_grid = np.linspace(-24.0, -16.0, 40)
    redshift_grid = np.linspace(0.0, 2.0, 9)
    redshift = np.linspace(0.0, 2.0, 200)

    lf_kwargs = {
        "phi_model": "linear_p",
        "phi_kwargs": {"phi_0_star": 1e-3, "p": 0.7},
        "m_star_model": "linear_q",
        "m_star_kwargs": {
            "m_0_star": -20.5,
            "q": 0.8,
            "z_ref": 0.0,
        },
        "alpha_model": "constant",
        "alpha_kwargs": {"alpha": -1.1},
    }

    phi_grid = evolving_schechter(
        magnitude_grid[None, :],
        redshift_grid[:, None],
        **lf_kwargs,
    )

    reference = integrated_number_density(
        redshift,
        evolving_schechter,
        m_bright=-23.0,
        m_faint=-18.0,
        n_m=1000,
        lf_kwargs=lf_kwargs,
    )

    colors = cmr.take_cmap_colors(
        "cmr.guppy", 3, cmap_range=(0.0, 1.0)
    )

    fig, axes = plt.subplots(
        2, 1,
        figsize=(8.0, 7.0),
        sharex=True,
        gridspec_kw={"height_ratios": [2, 1]},
    )

    axes[0].plot(
        redshift,
        reference,
        color="black",
        ls="--",
        lw=3,
        label="Analytic reference",
    )

    for log_phi, color, label in [
        (False, colors[0], "Linear interpolation"),
        (True, colors[-1], "Logarithmic interpolation"),
    ]:
        density = conditional_number_density(
            redshift,
            conditional_lf=conditional_tabulated_lf,
            conditional_lf_kwargs={
                "magnitude_grid": magnitude_grid,
                "condition_grid": redshift_grid,
                "phi_grid": phi_grid,
                "log_phi": log_phi,
            },
            m_bright=-23.0,
            m_faint=-18.0,
            n_m=1000,
        )

        axes[0].plot(
            redshift, density,
            lw=3, color=color, label=label,
        )

        axes[1].plot(
            redshift,
            100.0 * (density / reference - 1.0),
            lw=3,
            color=color,
        )

    axes[0].set_ylabel(
        r"Number density [$\mathrm{Mpc}^{-3}$]",
        fontsize=15,
    )
    axes[0].set_title(
        "Integrated non-parametric luminosity functions",
        fontsize=17,
    )
    axes[0].legend(frameon=True, fontsize=13)

    axes[1].axhline(0.0, color="black", ls=":", alpha=0.5)
    axes[1].set_xlabel("Redshift $z$", fontsize=15)
    axes[1].set_ylabel("Relative difference [%]", fontsize=15)

    for ax in axes:
        ax.tick_params(axis="both", labelsize=13)

    fig.tight_layout()

The residual panel illustrates how the interpolation convention
affects integrated population statistics for a finite tabulation
resolution.


When the conditioning coordinate is redshift, the ordinary
redshift-dependent LF integration utilities can also be used.

Binned luminosity functions contain discontinuities at bin boundaries.
Numerical integration accuracy therefore depends on the magnitude
integration resolution and the locations of these boundaries.

The physical interpretation and units of the integrated density depend
on the normalization of the supplied luminosity function.


API reference
-------------

* :func:`lfkit.models.tabulated_lf`
* :func:`lfkit.models.binned_lf`
* :func:`lfkit.models.conditional_tabulated_lf`
* :func:`lfkit.models.conditional_binned_lf`
