""" Plotting routine for IrregularAntennaPattern """

import numpy
import matplotlib
import numpy as np
import pyarts3 as pyarts

from .common import default_fig_ax, select_flat_ax, antenna_lines_of_sight, std_circle
from .IrregularSphericalGrid import triangulation

__all__ = [
    'plot',
]


def _values(data: pyarts.arts.sensors.IrregularAntennaPattern, values: str, has_triangles: bool) -> tuple[np.ndarray, str]:
    weights = np.array(data.weights, dtype=float)
    if weights.size != data.grid.size():
        raise ValueError(f"The pattern has {data.grid.size()} directions but {weights.size} weights")

    if values == "weights" or not has_triangles:
        return weights / weights.sum(), "Weight (sum normalized)"

    if values != "gain":
        raise ValueError("values must be 'gain', 'weights' or 'samples'")

    # The solid angle each direction stands for: its share of the triangles, a third of each of its own
    area = np.zeros(weights.size)
    np.add.at(area, np.array(data.grid.triangles).ravel(), np.repeat(data.grid.triangle_solid_angles(), 3) / 3)
    gain = np.divide(weights, area, out=np.full_like(weights, np.nan), where=area > 0)
    return gain / np.nanmax(np.abs(gain)), "Gain (max normalized)"


def plot(data: pyarts.arts.sensors.IrregularAntennaPattern,
         *,
         fig: matplotlib.figure.Figure | None = None,
         ax: matplotlib.axes.Axes | list[matplotlib.axes.Axes] | numpy.ndarray[matplotlib.axes.Axes] | None = None,
         values: str = "gain",
         mesh: bool = True,
         colorbar: bool = True,
         area_per_weight: float = 5000.0,
         std: float | None = None,
         **kwargs) -> tuple[matplotlib.figure.Figure, matplotlib.axes.Axes | list[matplotlib.axes.Axes] | numpy.ndarray[matplotlib.axes.Axes]]:
    """Plot the beam of an IrregularAntennaPattern on its directions around the boresight.

    The directions are drawn at their offsets [lat, lon] in the frame of the
    pattern: the azimuth offset (longitude) along x and the zenith offset
    (latitude) along y, with the boresight at the origin.  The beam is shaded
    linearly in the triangles of the grid, as the pattern interpolates it.

    ``values="gain"`` colors each direction by its weight over the solid angle
    it stands for, a third of each of its triangles, normalized to a maximum of
    one.  This is the gain the weights stand for, whatever the density of the
    directions.  ``values="weights"`` colors by the weights themselves,
    normalized to sum to one, which is how much each line of sight counts.  A
    grid without triangles has no solid angles, so its weights are shown.
    ``values="samples"`` draws each direction as a marker with an area by its
    weight, normalized to sum to one, as the plots of the other antenna
    patterns do, such as :func:`~pyarts3.plots.GaussianAntenna.plot`.

    .. rubric:: Example

    .. plot::
        :include-source:

        import matplotlib.pyplot as plt
        import numpy as np
        import pyarts3 as pyarts

        sensors = pyarts.arts.sensors

        # A Gaussian beam of 0.3 deg on fine rings of 72 azimuths ...
        std = 0.3
        zen = np.linspace(0.0, 1.5, 151)
        azi = np.linspace(0.0, 360.0, 73)[:-1]
        fine = sensors.AntennaPatternField(
            data=np.repeat(np.exp(-0.5 * (zen / std) ** 2)[:, None], azi.size, axis=1),
            grids=(pyarts.arts.ZenGrid(zen), pyarts.arts.AziGrid(azi)),
            grid_names=["zen", "azi"],
        )

        # ... shared among fewer directions, dense in the main lobe
        r, a = np.meshgrid([0.15, 0.35, 0.6, 1.0, 1.6], np.radians(np.arange(0.0, 360.0, 30.0)), indexing="ij")
        latlon = np.concatenate([[[0.0, 0.0]], np.stack([r * np.cos(a), r * np.sin(a)], axis=-1).reshape(-1, 2)])
        pattern = sensors.IrregularAntennaPattern.from_polar(pyarts.arts.IrregularSphericalGrid(latlon.tolist()), fine)

        fig, ax = plt.subplots(1, 2, figsize=(12, 5))
        pyarts.plots.IrregularAntennaPattern.plot(pattern, fig=fig, ax=ax[0])
        pyarts.plots.IrregularAntennaPattern.plot(pattern, fig=fig, ax=ax[1], values="weights")

    Parameters
    ----------
    data : ~pyarts3.arts.sensors.IrregularAntennaPattern
        The antenna pattern to plot
    fig : ~matplotlib.figure.Figure, optional
        The matplotlib figure to draw on. Defaults to None for new figure.
    ax : ~matplotlib.axes.Axes | list[~matplotlib.axes.Axes] | ~numpy.ndarray[~matplotlib.axes.Axes] | None, optional
        The matplotlib axes to draw on. Defaults to None for new axes.
    values : str, optional
        ``"gain"``, ``"weights"`` or ``"samples"``, see above. Defaults to ``"gain"``.
    mesh : bool, optional
        If True, draw the triangles and the directions. Defaults to True.
    colorbar : bool, optional
        If True, add a colorbar. Defaults to True.
    area_per_weight : float, optional
        The area [pt²] of the marker of a direction of weight one, for ``values="samples"``.  Defaults to 5000.
    std : float | None, optional
        If given, draw a dashed circle at this angular distance [deg] from the boresight, such as the standard
        deviation of the beam the pattern samples.  Defaults to None.
    **kwargs : keyword arguments
        Additional keyword arguments to pass to :meth:`~matplotlib.axes.Axes.tripcolor`, or to
        :meth:`~matplotlib.axes.Axes.scatter` for ``values="samples"`` and a grid without triangles.

    Returns
    -------
    fig : matplotlib.figure.Figure
        As input if input.  Otherwise the created Figure.
    ax : matplotlib.axes.Axes
        As input if input.  Otherwise the created Axes.
    """
    latlon = np.array(data.grid.positions, dtype=float).reshape(-1, 2)

    if values == "samples":
        weights = np.array(data.weights, dtype=float)
        return antenna_lines_of_sight(latlon[:, 0], latlon[:, 1], weights / weights.sum(),
                                      fig=fig, ax=ax, area_per_weight=area_per_weight, std=std, **kwargs)

    fig, ax = default_fig_ax(fig, ax, fig_kwargs={'figsize': (8, 6)})
    a = select_flat_ax(ax, 0)

    tri = triangulation(data.grid)
    v, label = _values(data, values, tri is not None)

    kwargs.setdefault('cmap', 'viridis')
    if tri is not None:
        artist = a.tripcolor(tri, np.nan_to_num(v), **({'shading': 'gouraud'} | kwargs))
        if mesh:
            a.triplot(tri, color="w", linewidth=0.4, alpha=0.6)
            a.scatter(latlon[:, 1], latlon[:, 0], color="k", s=6, zorder=3)
    else:
        artist = a.scatter(latlon[:, 1], latlon[:, 0], c=v, **kwargs)

    if colorbar:
        fig.colorbar(artist, ax=a, label=label)

    if std is not None:
        std_circle(a, std)

    a.set_xlabel("Azimuth offset [deg]")
    a.set_ylabel("Zenith offset [deg]")
    a.set_aspect("equal")

    return fig, ax
