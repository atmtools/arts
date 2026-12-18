""" Plotting routine for GriddedAntennaPattern """

import numpy
import matplotlib
import pyarts3 as pyarts

from .common import antenna_offsets, antenna_lines_of_sight

__all__ = [
    'plot',
]


def plot(data: pyarts.arts.sensors.GriddedAntennaPattern,
         *,
         fig: matplotlib.figure.Figure | None = None,
         ax: matplotlib.axes.Axes | list[matplotlib.axes.Axes] | numpy.ndarray[matplotlib.axes.Axes] | None = None,
         area_per_weight: float = 5000.0,
         **kwargs) -> tuple[matplotlib.figure.Figure, matplotlib.axes.Axes | list[matplotlib.axes.Axes] | numpy.ndarray[matplotlib.axes.Axes]]:
    """Plot the lines of sight of a GriddedAntennaPattern around its boresight.

    The lines of sight are on the rings of angular distance from the
    boresight and the position angles about it of the response, and each has
    the gain integrated over its cell.

    Each line of sight is drawn at its offsets in the frame of the antenna:
    the azimuth offset along x and the zenith offset along y, with the
    boresight at the origin.  These are its zenith angle and azimuth less
    those of the boresight on the horizon.  The area of its marker is its
    weight.

    .. rubric:: Example

    .. plot::
        :include-source:

        import numpy as np
        import pyarts3 as pyarts

        # An elliptical beam, wider along the zenith than along the azimuth
        zen = np.linspace(0.0, 1.5, 7)
        azi = np.linspace(0.0, 360.0, 9)[:-1]
        z, a = np.meshgrid(zen, np.radians(azi), indexing="ij")
        response = pyarts.arts.sensors.AntennaPatternField(
            data=np.exp(-0.5 * ((z * np.cos(a) / 0.4) ** 2 + (z * np.sin(a) / 0.2) ** 2)),
            grids=(pyarts.arts.ZenGrid(zen), pyarts.arts.AziGrid(azi)),
            grid_names=["zen", "azi"],
        )
        antenna = pyarts.arts.sensors.GriddedAntennaPattern(response)

        pyarts.plots.GriddedAntennaPattern.plot(antenna)

    Parameters
    ----------
    data : ~pyarts3.arts.sensors.GriddedAntennaPattern
        The antenna pattern to plot
    fig : ~matplotlib.figure.Figure, optional
        The matplotlib figure to draw on. Defaults to None for new figure.
    ax : ~matplotlib.axes.Axes | list[~matplotlib.axes.Axes] | ~numpy.ndarray[~matplotlib.axes.Axes] | None, optional
        The matplotlib axes to draw on. Defaults to None for new axes.
    area_per_weight : float, optional
        The area [pt²] of the marker of a line of sight of weight one.  Defaults to 5000.
    **kwargs : keyword arguments
        Additional keyword arguments to pass to :meth:`~matplotlib.axes.Axes.scatter`.

    Returns
    -------
    fig : matplotlib.figure.Figure
        As input if input.  Otherwise the created Figure.
    ax : matplotlib.axes.Axes
        As input if input.  Otherwise the created Axes.
    """
    # The pattern is the same at all frequencies
    zen, azi, weight = antenna_offsets(data, frequency=1e9)
    return antenna_lines_of_sight(zen, azi, weight, fig=fig, ax=ax, area_per_weight=area_per_weight, **kwargs)
