""" Plotting routine for GaussianRectangularAntenna """

import numpy
import matplotlib
import pyarts3 as pyarts

from .common import antenna_offsets, antenna_lines_of_sight

__all__ = [
    'plot',
]


def plot(data: pyarts.arts.sensors.GaussianRectangularAntenna,
         *,
         fig: matplotlib.figure.Figure | None = None,
         ax: matplotlib.axes.Axes | list[matplotlib.axes.Axes] | numpy.ndarray[matplotlib.axes.Axes] | None = None,
         area_per_weight: float = 5000.0,
         std_circle: bool = True,
         **kwargs) -> tuple[matplotlib.figure.Figure, matplotlib.axes.Axes | list[matplotlib.axes.Axes] | numpy.ndarray[matplotlib.axes.Axes]]:
    """Plot the lines of sight of a GaussianRectangularAntenna around its boresight.

    The lines of sight are on a rectangle of offsets along the zenith and the
    azimuth, and each has the gain integrated over its cell.

    Each line of sight is drawn at its offsets in the frame of the antenna:
    the azimuth offset along x and the zenith offset along y, with the
    boresight at the origin.  These are its zenith angle and azimuth less
    those of the boresight on the horizon.  The area of its marker is its
    weight, and a dashed circle is at the standard deviation of the beam.

    .. rubric:: Example

    .. plot::
        :include-source:

        import numpy as np
        import pyarts3 as pyarts

        std = 0.3
        offsets = np.linspace(-4.0 * std, 4.0 * std, 9)
        antenna = pyarts.arts.sensors.GaussianRectangularAntenna(offsets, offsets, std)

        pyarts.plots.GaussianRectangularAntenna.plot(antenna)

    Parameters
    ----------
    data : ~pyarts3.arts.sensors.GaussianRectangularAntenna
        The antenna pattern to plot
    fig : ~matplotlib.figure.Figure, optional
        The matplotlib figure to draw on. Defaults to None for new figure.
    ax : ~matplotlib.axes.Axes | list[~matplotlib.axes.Axes] | ~numpy.ndarray[~matplotlib.axes.Axes] | None, optional
        The matplotlib axes to draw on. Defaults to None for new axes.
    area_per_weight : float, optional
        The area [pt²] of the marker of a line of sight of weight one.  Defaults to 5000.
    std_circle : bool, optional
        If True, draw the circle at the standard deviation of the beam.  Defaults to True.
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
    return antenna_lines_of_sight(zen, azi, weight, fig=fig, ax=ax, area_per_weight=area_per_weight,
                                  std=data.std if std_circle else None, **kwargs)
