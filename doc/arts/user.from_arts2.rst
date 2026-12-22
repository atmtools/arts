.. _Sec From ARTS 2:

From ARTS 2
###########

This page explains how ARTS 3 does what ARTS 2 did where it does it
differently, and how to get the ARTS 2 behaviour where that is wanted.  What
ARTS 3 cannot do is listed in :doc:`dev.arts2missing`, and what it leaves out
on purpose in :doc:`dev.arts2notintended`.

Antennas
********

In ARTS 2, an antenna is two separate things.  Its lines of sight are offsets
from the boresight in ``mblock_dlos``, chosen by hand or by ``dlosGauss`` or
``dlosUniform``, and its gain is ``antenna_response``, set by the
``antenna_response*`` methods.  ``sensor_responseAntenna`` combines the two,
by interpolating the gain to the offsets and multiplying by their solid
angles, or by integrating over a grid of offsets, as ``option_2d`` selects.

In ARTS 3, an antenna pattern is both.  Each kind places its own samples
around the boresight, from grids of offsets, and weights each sample by the
gain integrated over the part of the sphere that it stands for:
:class:`~pyarts3.arts.sensors.GaussianAntenna` on rings of angular distance
from the boresight, :class:`~pyarts3.arts.sensors.GaussianRectangularAntenna`
on a rectangle of offsets, :class:`~pyarts3.arts.sensors.GaussianAiryAntenna`
on rings, with a width that follows the wavelength, and
:class:`~pyarts3.arts.sensors.GriddedAntennaPattern` with any gain on rings.
A :class:`~pyarts3.arts.SensorBuilder` places the pattern at positions, bore
lines of sight and rolls, see :ref:`Sec Sensor builder`, and
:ref:`Sec Antenna` derives how the kinds place and weight their
samples.

A Gaussian beam of 1° full width at half maximum, sampled on rings and on a
rectangle, with each line of sight drawn at its offsets, the area of its
marker by its weight, and a dashed circle at the standard deviation:

.. plot::
    :include-source:
    :context: reset

    import numpy as np
    import matplotlib.pyplot as plt
    import pyarts3 as pa

    fwhm = 1.0  # [deg]
    std = fwhm / (2.0 * np.sqrt(2.0 * np.log(2.0)))

    rings = pa.arts.sensors.GaussianAntenna(np.linspace(0.0, 4.0 * std, 9), std, 3)

    offsets = np.linspace(-4.0 * std, 4.0 * std, 9)
    rectangle = pa.arts.sensors.GaussianRectangularAntenna(offsets, offsets, std)

    fig, ax = plt.subplots(1, 2, figsize=(10, 5), sharex=True, sharey=True)
    pa.plot(rings, fig=fig, ax=ax[0])
    pa.plot(rectangle, fig=fig, ax=ax[1])

The differences that matter when coming from ARTS 2:

- The width of a Gaussian is its standard deviation, not its full width at
  half maximum.
- The samples do not have equal weights.  The rings and the rectangle have
  quadrature weights, so where they look does not depend on the width of the
  beam, and there is nothing to choose as ``dlosGauss`` chose its offsets.
- A beam that narrows as the frequency grows keeps its lines of sight and
  changes its weights.  The full width of ARTS 2's
  ``antenna_responseGaussianEffectiveSize`` is :math:`\lambda/l_\mathrm{eff}`,
  and that of the Airy-Gaussian of an aperture of diameter :math:`D` is
  :math:`1.029\,\lambda/D`.
- The rings place their samples at evenly spaced position angles about the
  boresight.  Give at least three: with the default of two, all samples lie
  in the plane of the boresight and the zenith, and the beam has no width
  across that plane and is :math:`\sqrt2` times too wide within it.
- The patterns are two-dimensional.  The one-dimensional antenna of ARTS 2, a
  gain in zenith angle only, is
  :func:`~pyarts3.workspace.Workspace.measurement_sensorsAddGaussianZenith`.
- The offsets are angular offsets in the frame of the instrument, at any
  boresight, and turn with its roll.

The antennas of ARTS 3 sample a beam as well as those of ARTS 2 did.  Their
offsets are those that ``add_za_aa`` adds, in the parametrizations of
:ref:`Sec Antenna`, which agree to the cube of the offsets.  The
weights of the rings and the rectangle are the gain at each sample times the
exact solid angle of its cell, the rule of ``option_2d="interp_response"``.
The weights that :class:`~pyarts3.arts.sensors.IrregularAntennaPattern` makes
from a gain integrate it with the radiance linear between the samples, as
``option_2d="gridded_dlos"`` does with the radiance bilinear.  For a Gaussian
beam, rings every :math:`\sigma/2` out to :math:`4\sigma` at three position
angles, 25 lines of sight, give the width of the beam as closely as 25
samples of equal weight, see :ref:`Sec Antenna`.  The 25 samples of
``dlosGauss`` give the beam a second moment 4.3 % too small, since its
cumulative sum of the density places each sample half a step of its radial
grid closer to the boresight.

Working as before
*****************

:class:`~pyarts3.arts.sensors.IrregularAntennaPattern` gives the same lines
of sight and weights as an ARTS 2 setup.  ARTS 2 adds a row
:math:`(\Delta\theta,\Delta\alpha)` of ``mblock_dlos`` to the boresight with
``add_za_aa``, which places it at the position
:math:`(\varphi,\lambda)=(\Delta\theta,\Delta\alpha)` of the rotated sphere of
:ref:`Sec Antenna`, where the irregular pattern places its
positions.  A row with one column, a zenith offset, is the position
:math:`(\Delta\theta, 0)`.  So the offsets are the positions of the pattern,
and its weights are those that ``sensor_responseAntenna`` gave the offsets,
with ``option_2d="interp_response"`` the gain at each offset times its solid
angle:

.. code-block:: python

    dlos = np.array([[0.0, 0.0], [0.5, 0.0], [-0.5, 0.0], [0.0, 0.5], [0.0, -0.5]])
    weights = np.array([0.4, 0.15, 0.15, 0.15, 0.15])

    antenna = pa.arts.sensors.IrregularAntennaPattern(pa.arts.IrregularSphericalGrid(dlos), weights)

The offsets must be distinct.  The weights are normalized to sum to one when
the antenna is placed, so they can be given as they were in ARTS 2.

The offsets of ``dlosGauss``, whose weights are all equal with
``include_response_in_weight``, are given by this port of it:

.. plot::
    :include-source:
    :context: close-figs

    def dlos_gauss(fwhm, npoints):
        """The offsets [deg] of ARTS 2 dlosGauss"""
        sigma = fwhm / (2.0 * np.sqrt(2.0 * np.log(2.0)))
        radius = np.linspace(0.0, 2.0 * fwhm, 101)
        cdf = np.cumsum(radius * np.exp(-0.5 * (radius / sigma) ** 2))
        r = np.interp((np.arange(npoints) + 0.5) / npoints, cdf / cdf[-1], radius)
        angle = 0.58 * 2.0 * np.pi * np.arange(npoints)
        dlos = np.column_stack([r * np.cos(angle), r * np.sin(angle)])
        dlos[0] = 0.0
        return dlos


    dlos = dlos_gauss(fwhm=1.0, npoints=25)

    antenna = pa.arts.sensors.IrregularAntennaPattern(
        pa.arts.IrregularSphericalGrid(dlos), np.full(len(dlos), 1.0 / len(dlos))
    )

    pa.plot(antenna, values="samples", std=std)

The offsets of ``dlosUniform``, without its cropping to a circle, and their
solid angles are given by this port of it, with the gain to be multiplied in:

.. plot::
    :include-source:
    :context: close-figs

    def dlos_uniform(width, npoints):
        """The offsets [deg] and solid angles [sr] of ARTS 2 dlosUniform"""
        edges = np.linspace(-0.5 * width, 0.5 * width, npoints + 1)
        centres = 0.5 * (edges[:-1] + edges[1:])
        solid_angle = np.radians(edges[1] - edges[0]) * np.diff(np.sin(np.radians(edges)))
        dlos = np.column_stack([np.tile(centres, npoints), np.repeat(centres, npoints)])
        return dlos, np.tile(solid_angle, npoints)


    dlos, solid_angle = dlos_uniform(width=2.0, npoints=5)
    gain = np.exp(-0.5 * (dlos**2).sum(axis=1) / std**2)

    antenna = pa.arts.sensors.IrregularAntennaPattern(pa.arts.IrregularSphericalGrid(dlos), gain * solid_angle)

    pa.plot(antenna, values="samples", std=std)

Surface types averaged over an area
***********************************

``surface_rtpropFromTypesAverage`` averages the reflection and emission of
the surface types within an area, sampled by ``dlos`` and
``dlos_weight_vector``, into one pencil-beam calculation.  In ARTS 3, the
antenna pattern samples the footprint instead, and each of its rays sees the
surface where it meets it, see :ref:`Sec Antenna`.  The surface types
are then properties of :attr:`~pyarts3.workspace.Workspace.surf_field`, such
as a reflectance that is a :class:`~pyarts3.arts.SurfaceModelField` of the
fractions and the reflectances of the types.
