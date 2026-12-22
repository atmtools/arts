import matplotlib.pyplot as plt
import numpy as np


__all__ = ["default_fig_ax", "select_flat_ax", "nonzero_line", "stream_radiance", "antenna_offsets", "antenna_lines_of_sight", "std_circle"]


def default_fig_ax(fig=None, ax=None, nrows=1, ncols=1, N=-1, fig_kwargs={}, ax_kwargs={}):
    """Utility to create default matplotlib figure and axes if not provided.

    Parameters
    ----------
    fig : Figure, optional
        The matplotlib figure to draw on. Defaults to None for new figure.
    ax : Axes, optional
        The matplotlib axes to draw on. Defaults to None for new axes.
    fig_kwargs : dict, optional
        Keyword arguments for creating new figure if fig is None. Defaults to {}.
    ax_kwargs : dict, optional
        Keyword arguments for creating new axes if ax is None. Defaults to {}.

    Returns
    -------
    fig : Figure
        The matplotlib figure.
    ax : Axes
        The matplotlib axes.
    """
    fig = plt.figure(**fig_kwargs) if fig is None else fig
    if ax is None:
        ax = fig.subplots(nrows, ncols, **ax_kwargs)
        n = nrows * ncols
        if n > 1 and N < n and N >= 0:
            for a in ax.flatten()[N:]:
                fig.delaxes(a)

    return fig, ax


def select_flat_ax(ax, index):
    """Utility to select a single Axes from possibly multi-dimensional axes array.

    Parameters
    ----------
    ax : Axes or array of Axes
        The matplotlib axes or array of axes.
    index : int
        The index of the desired Axes in flattened order.

    Returns
    -------
    selected_ax : Axes
        The selected matplotlib axes.
    """
    if isinstance(ax, plt.Axes):
        return ax
    elif isinstance(ax, np.ndarray):
        return ax.flat[index]
    elif isinstance(ax, (list, tuple)):
        return ax[index]
    else:
        return ax.flatten()[index]


def nonzero_line(x, y):
    """Utility to keep only the non-zero parts of a line, each with a zero point on either side.

    The parts are separated by NaN, so that they are drawn as one line
    without connecting them.

    Parameters
    ----------
    x : array_like
        The x-values of the line.
    y : array_like
        The y-values of the line.

    Returns
    -------
    x : ndarray
        The x-values of the non-zero parts.
    y : ndarray
        The y-values of the non-zero parts.
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)

    nonzero = np.flatnonzero(y)
    keep = np.unique(np.clip(np.concatenate((nonzero - 1, nonzero, nonzero + 1)), 0, y.size - 1))
    parts = np.split(keep, np.flatnonzero(np.diff(keep) > 1) + 1)

    nan = np.array([np.nan])
    return (np.concatenate([np.concatenate((x[p], nan)) for p in parts])[:-1],
            np.concatenate([np.concatenate((y[p], nan)) for p in parts])[:-1])


_STOKES = ["I", "Q", "U", "V"]


def stream_radiance(mu, up, down, *, fig=None, ax=None, stokes=None, **kwargs):
    """Draw radiance on the streams of a plane-parallel solver against the line-of-sight zenith angle.

    One panel per Stokes component.  Below 90 degrees the line of sight
    looks up and sees the downward radiance, above 90 degrees it looks down
    and sees the upward radiance.  Plotting several solvers on the same
    ``fig`` and ``ax`` compares them.

    Parameters
    ----------
    mu : array_like
        ``[stream]`` cosines of the streams in (0, 1], the same in both
        hemispheres, in any order.
    up : array_like
        ``[stream, stokes]`` radiance propagating upward.
    down : array_like
        ``[stream, stokes]`` radiance propagating downward.
    fig : Figure, optional
        The matplotlib figure to draw on.  Defaults to None for new figure.
    ax : array of Axes, optional
        One Axes per Stokes component to draw on.  Defaults to None for new
        axes.
    stokes : list of int, optional
        The Stokes components to show.  Defaults to all.
    **kwargs
        Passed to :func:`matplotlib.axes.Axes.plot`.

    Returns
    -------
    fig : Figure
        The matplotlib figure.
    ax : array of Axes
        The matplotlib axes, one per Stokes component.
    """
    mu = np.asarray(mu, dtype=float)
    up = np.asarray(up)
    down = np.asarray(down)
    stokes = list(range(up.shape[1])) if stokes is None else list(stokes)

    if fig is None:
        fig = plt.figure(figsize=(3.6 * len(stokes), 3.6), constrained_layout=True)
    if ax is None:
        ax = np.asarray(fig.subplots(1, len(stokes), sharex=True, squeeze=False))[0]
    ax = np.atleast_1d(ax)

    order = np.argsort(mu)
    mu = mu[order]
    # A NaN at 90 degrees separates the hemispheres, which are not continuous there
    za = np.concatenate((np.degrees(np.arccos(mu[::-1])), [90.0], 180.0 - np.degrees(np.arccos(mu))))
    for a, s in zip(ax, stokes):
        a.plot(za, np.concatenate((down[order, s][::-1], [np.nan], up[order, s])), **kwargs)
        a.set_title(f"Stokes {_STOKES[s]}")
        a.set_xlabel("Line-of-sight zenith angle [deg]")
        a.axvline(90.0, color="0.7", lw=0.5)
        a.grid(True, alpha=0.3)
    ax[0].set_ylabel("Radiance [W m$^{-2}$ Hz$^{-1}$ sr$^{-1}$]")
    if "label" in kwargs:
        ax[0].legend()
    return fig, ax


def std_circle(ax, std):
    """Draw a dashed circle at the angular distance ``std`` [deg] from the boresight."""
    ax.add_patch(plt.Circle((0.0, 0.0), std, fill=False, linestyle="--", color="k", linewidth=0.8))


def antenna_offsets(antenna, frequency):
    """The offsets [deg] and the weights of the lines of sight of an antenna pattern.

    The pattern is placed on the horizon, where the zenith angle and the
    azimuth of each line of sight, less those of the boresight, are its
    latitude and longitude on the sphere around the boresight, the offsets of
    an :class:`~pyarts3.arts.sensors.IrregularAntennaPattern`.

    Parameters
    ----------
    antenna : antenna pattern
        Any antenna pattern of :mod:`pyarts3.arts.sensors` with one beam.
    frequency : float
        The frequency [Hz] of the weights.  It matters only for a pattern that
        changes with the frequency.

    Returns
    -------
    zen : ndarray
        The zenith offsets [deg].
    azi : ndarray
        The azimuth offsets [deg].
    weight : ndarray
        The weights, which sum to one.
    """
    import pyarts3 as pyarts

    sensor = antenna(pyarts.arts.sensors.DiracChannel(frequency),
                     [0.0, 0.0, 0.0],
                     [90.0, 0.0],
                     pyarts.arts.planets.Earth.ellipsoid)
    los = np.asarray(sensor.geometry, dtype=float)[:, 3:5]
    weight = np.asarray(sensor.elements[0], dtype=float)[:, 0, 0]
    return los[:, 0] - 90.0, (los[:, 1] + 180.0) % 360.0 - 180.0, weight


def antenna_lines_of_sight(zen, azi, weight, *, fig=None, ax=None, area_per_weight=5000.0, std=None, **kwargs):
    """Draw the lines of sight of an antenna pattern at their offsets, each a marker with an area by its weight.

    The azimuth offset is along x and the zenith offset along y, with the
    boresight at the origin.  The areas are absolute, so that patterns drawn
    with the same ``area_per_weight`` compare.

    Parameters
    ----------
    zen : array_like
        The zenith offsets [deg].
    azi : array_like
        The azimuth offsets [deg].
    weight : array_like
        The weights, which sum to one.
    fig : Figure, optional
        The matplotlib figure to draw on.  Defaults to None for new figure.
    ax : Axes, optional
        The matplotlib axes to draw on.  Defaults to None for new axes.
    area_per_weight : float, optional
        The area [pt²] of the marker of a line of sight of weight one.
        Defaults to 5000.
    std : float, optional
        If given, draw a dashed circle at this angular distance [deg] from the
        boresight, the standard deviation of a Gaussian beam.  Defaults to None.
    **kwargs
        Passed to :meth:`matplotlib.axes.Axes.scatter`.

    Returns
    -------
    fig : Figure
        As input if input.  Otherwise the created Figure.
    ax : Axes
        As input if input.  Otherwise the created Axes.
    """
    fig, ax = default_fig_ax(fig, ax, fig_kwargs={"figsize": (6, 6)})
    a = select_flat_ax(ax, 0)

    a.scatter(azi, zen, s=area_per_weight * np.asarray(weight, dtype=float), **kwargs)
    if std is not None:
        std_circle(a, std)
    a.set_xlabel("Azimuth offset [deg]")
    a.set_ylabel("Zenith offset [deg]")
    a.set_aspect("equal")

    return fig, ax
