""" Plotting routine for GaussianAiryAntenna """

import numpy
import matplotlib
import pyarts3 as pyarts

from .common import antenna_offsets, antenna_lines_of_sight

__all__ = [
    'plot',
]


def plot(data: pyarts.arts.sensors.GaussianAiryAntenna,
         *,
         frequency: float = 100e9,
         fig: matplotlib.figure.Figure | None = None,
         ax: matplotlib.axes.Axes | list[matplotlib.axes.Axes] | numpy.ndarray[matplotlib.axes.Axes] | None = None,
         area_per_weight: float = 5000.0,
         std_circle: bool = True,
         **kwargs) -> tuple[matplotlib.figure.Figure, matplotlib.axes.Axes | list[matplotlib.axes.Axes] | numpy.ndarray[matplotlib.axes.Axes]]:
    """Plot the lines of sight of a GaussianAiryAntenna around its boresight.

    The lines of sight are on rings of angular distance from the boresight,
    each at evenly spaced position angles about it, and each has the gain
    integrated over its cell.  The beam narrows as the frequency grows, which
    changes the weights but not the lines of sight.

    Each line of sight is drawn at its offsets in the frame of the antenna:
    the azimuth offset along x and the zenith offset along y, with the
    boresight at the origin.  These are its zenith angle and azimuth less
    those of the boresight on the horizon.  The area of its marker is its
    weight, and a dashed circle is at the standard deviation of the beam.

    .. rubric:: Example

    .. plot::
        :include-source:

        import matplotlib.pyplot as plt
        import numpy as np
        import pyarts3 as pyarts

        antenna = pyarts.arts.sensors.GaussianAiryAntenna(np.linspace(0.0, 1.0, 11), 0.3, 6)

        fig, ax = plt.subplots(1, 2, figsize=(12, 6), sharey=True)
        pyarts.plots.GaussianAiryAntenna.plot(antenna, frequency=100e9, fig=fig, ax=ax[0])
        pyarts.plots.GaussianAiryAntenna.plot(antenna, frequency=200e9, fig=fig, ax=ax[1])
        ax[0].set_title("100 GHz")
        ax[1].set_title("200 GHz")

    Parameters
    ----------
    data : ~pyarts3.arts.sensors.GaussianAiryAntenna
        The antenna pattern to plot
    frequency : float, optional
        The frequency [Hz] of the weights.  Defaults to 100 GHz.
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
    zen, azi, weight = antenna_offsets(data, frequency=frequency)
    return antenna_lines_of_sight(zen, azi, weight, fig=fig, ax=ax, area_per_weight=area_per_weight,
                                  std=data.std(frequency) if std_circle else None, **kwargs)
