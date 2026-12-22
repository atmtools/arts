""" Plotting routine for IrregularSphericalGrid """

import numpy
import matplotlib
import matplotlib.tri as mtri
import numpy as np
import pyarts3 as pyarts

from .common import default_fig_ax, select_flat_ax

__all__ = [
    'plot',
    'triangulation',
]


def triangulation(data: pyarts.arts.IrregularSphericalGrid) -> mtri.Triangulation | None:
    """The triangles of the grid on its longitudes and latitudes [deg], or None if it has none

    Triangles across the antimeridian would be drawn the wrong way around the sphere, so they are masked.

    Parameters
    ----------
    data : ~pyarts3.arts.IrregularSphericalGrid
        The grid

    Returns
    -------
    triangulation : ~matplotlib.tri.Triangulation | None
        The triangles of the grid, x the longitude and y the latitude
    """
    latlon = np.array(data.positions, dtype=float).reshape(-1, 2)
    triangles = np.array(data.triangles, dtype=int).reshape(-1, 3)
    if triangles.size == 0:
        return None

    out = mtri.Triangulation(latlon[:, 1], latlon[:, 0], triangles)
    lon = latlon[triangles, 1]
    out.set_mask(lon.max(axis=1) - lon.min(axis=1) > 180.0)
    return out


def plot(data: pyarts.arts.IrregularSphericalGrid,
         *,
         fig: matplotlib.figure.Figure | None = None,
         ax: matplotlib.axes.Axes | list[matplotlib.axes.Axes] | numpy.ndarray[matplotlib.axes.Axes] | None = None,
         **kwargs) -> tuple[matplotlib.figure.Figure, matplotlib.axes.Axes | list[matplotlib.axes.Axes] | numpy.ndarray[matplotlib.axes.Axes]]:
    """Plot the positions of an IrregularSphericalGrid, their triangles and the boundary of the triangles.

    The positions are drawn at their longitude and latitude, the edges of the
    triangles as thin lines and the boundary as thick ones.

    .. rubric:: Example

    .. plot::
        :include-source:

        import numpy as np
        import pyarts3 as pyarts

        rng = np.random.default_rng(1)
        latlon = np.stack([rng.uniform(-30, 30, 60), rng.uniform(-40, 40, 60)], axis=-1)

        pyarts.plots.IrregularSphericalGrid.plot(pyarts.arts.IrregularSphericalGrid(latlon.tolist()))

    Parameters
    ----------
    data : ~pyarts3.arts.IrregularSphericalGrid
        The grid to plot
    fig : ~matplotlib.figure.Figure, optional
        The matplotlib figure to draw on. Defaults to None for new figure.
    ax : ~matplotlib.axes.Axes | list[~matplotlib.axes.Axes] | ~numpy.ndarray[~matplotlib.axes.Axes] | None, optional
        The matplotlib axes to draw on. Defaults to None for new axes.
    **kwargs : keyword arguments
        Additional keyword arguments to pass to :meth:`~matplotlib.axes.Axes.scatter` of the positions.

    Returns
    -------
    fig : matplotlib.figure.Figure
        As input if input.  Otherwise the created Figure.
    ax : matplotlib.axes.Axes
        As input if input.  Otherwise the created Axes.
    """
    fig, ax = default_fig_ax(fig, ax, fig_kwargs={'figsize': (8, 6)})
    a = select_flat_ax(ax, 0)

    latlon = np.array(data.positions, dtype=float).reshape(-1, 2)

    tri = triangulation(data)
    if tri is not None:
        a.triplot(tri, color="0.6", linewidth=0.5)

    for i, j in np.array(data.boundary, dtype=int).reshape(-1, 2):
        a.plot(latlon[[i, j], 1], latlon[[i, j], 0], color="0.2", linewidth=1.5)

    a.scatter(latlon[:, 1], latlon[:, 0], **({"color": "k", "s": 10, "zorder": 3} | kwargs))
    a.set_xlabel("Longitude [deg]")
    a.set_ylabel("Latitude [deg]")
    a.set_aspect("equal")

    return fig, ax
