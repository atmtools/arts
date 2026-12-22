.. _Sec Antenna:

Antennas
########

This page adds to :ref:`Sec Sensor response`: how antennas offset and weight
their lines of sight, how finely a Gaussian beam must be sampled, where the
samples meet the ground, and what the derivatives over a footprint are.

Adding offsets to a boresight
*****************************

Adding :math:`\Delta\alpha` to the azimuth at the zenith angle :math:`\theta`
moves the line of sight by the angle :math:`\beta`,

.. math::

   \cos\beta = \cos^2\theta + \sin^2\theta\cos\Delta\alpha,
   \qquad
   \beta \approx |\sin\theta|\,\Delta\alpha,

so 2° of azimuth is 2° on the horizon, 1.41° at :math:`\theta=135^\circ` and
0.07° at :math:`\theta=178^\circ`.  Adding :math:`\Delta\theta` to the zenith
angle moves it by :math:`\Delta\theta`, unless it passes the zenith or the
nadir.

The antennas instead offset the boresight :math:`\hat g` in the frame of the
instrument :math:`(\hat g,\hat e_\mathrm{zen},\hat e_\mathrm{azi})`
(:ref:`Sec Sensor response frame`), with the directions of the table in
:ref:`Sec Sensor response beam`.  The latitude :math:`\varphi` and longitude
:math:`\lambda` of the irregular pattern are a sphere with its origin at the
boresight and its pole at :math:`\hat e_\mathrm{zen}`, the rotated pole of map
projections :cite:p:`Snyder:87`:

.. math::

   \hat d = \cos\varphi\cos\lambda\,\hat g + \cos\varphi\sin\lambda\,\hat e_\mathrm{azi} + \sin\varphi\,\hat e_\mathrm{zen},
   \qquad
   \sin\varphi = \hat d\cdot\hat e_\mathrm{zen},
   \quad
   \tan\lambda = \frac{\hat d\cdot\hat e_\mathrm{azi}}{\hat d\cdot\hat g}.

Without a roll, this is the local sphere of zenith angle and azimuth turned
about :math:`\hat e_\mathrm{azi}` by :math:`\theta-90^\circ`, which takes the
horizon at the azimuth :math:`\alpha` to the boresight
:math:`(\theta,\alpha)`:

.. math::

   \hat d(\varphi,\lambda) = R_{\hat e_\mathrm{azi}}(\theta-90^\circ)\;\hat d_\mathrm{local}(90^\circ+\varphi,\ \alpha+\lambda).

On the horizon the offsets so add as zenith angle and azimuth, and
:math:`(\Delta\theta,0)` is :math:`(\theta+\Delta\theta,\alpha)` at any
:math:`\theta`.  This is how ARTS 2 adds offsets (``add_za_aa``, see
:doc:`user.from_arts2`).

For the same offsets, the rectangle and the rotated sphere agree to the cube of
the offset: they differ by :math:`1.5\cdot10^{-4}` degrees at
:math:`(1^\circ,1^\circ)`, 0.004° at :math:`(3^\circ,3^\circ)` and 0.15° at
:math:`(10^\circ,10^\circ)`.

Lines of sight and weights
**************************

The measurement is :math:`\sum_g b_g\,\vec r_g\cdot\vec I_g` with
:math:`b_g = W_g/\sum_{g'}W_{g'}` (:ref:`Sec Sensor response beam`):

.. list-table::
   :header-rows: 1

   * - Antenna
     - Lines of sight
     - :math:`W_g`
   * - :class:`~pyarts3.arts.sensors.PencilBeamAntenna`
     - :math:`\hat g`
     - 1
   * - :class:`~pyarts3.arts.sensors.GaussianAntenna`,
       :class:`~pyarts3.arts.sensors.GaussianAiryAntenna`,
       :class:`~pyarts3.arts.sensors.GriddedAntennaPattern`
     - rings :math:`(z_i,a_j)`
     - :math:`G(z_i,a_j)\,\Delta\Omega_{ij}`, ring cells
   * - :class:`~pyarts3.arts.sensors.GaussianRectangularAntenna`
     - rectangle :math:`(z_i,a_j)`
     - :math:`G(z_i,a_j)\,\Delta\Omega_{ij}`, exact rectangle cells
   * - :class:`~pyarts3.arts.sensors.IrregularAntennaPattern`
     - :math:`(\varphi_g,\lambda_g)`
     - given, or :math:`\int G\,\eta_g\,\mathrm d\Omega` over the triangles
   * - :class:`~pyarts3.arts.sensors.CameraAntenna`
     - pixels :math:`(p,q)`, each with one of the beams above
     - those of the beam
   * - :func:`~pyarts3.workspace.Workspace.measurement_sensorsAddGaussianZenith`
     - :math:`(\theta+\Delta\theta_g,\ \alpha)`
     - :math:`\exp\left(-\Delta\theta_g^2/2\sigma^2\right)`
   * - :func:`~pyarts3.workspace.Workspace.measurement_sensorsAddRawSensor`
     - :math:`(\theta+\Delta\theta_g,\ \alpha+\Delta\alpha_g)`
     - given

Here :math:`\eta_g` is the linear interpolation weight of sample :math:`g`.
The Airy-Gaussian's :math:`\sigma(\nu)` narrows with frequency on fixed lines
of sight.  The roll, motion during integration and cross-track scans turn
these directions, see :ref:`Sec Sensor response`.

Sampling a Gaussian beam
************************

Equal weights, :math:`b_g=1/n`, put the samples on the radii that hold the
parts :math:`p=(k-\tfrac12)/n` of the power of a circular Gaussian,

.. math::

   \beta_p = \sigma\sqrt{-2\ln(1-p)}.

The antennas of ARTS instead fix the lines of sight and weight them by their
cells.  This keeps the lines of sight when :math:`\sigma(\nu)` changes, lets
the samples be dense only where the scene changes, such as across a limb with
the rectangle or along a coast with the irregular pattern, and is exact for a
scene that is uniform within each cell, or linear across a symmetric beam.

For a scene that curves across the beam, the leading error is the second
moment of the samples, :math:`M=\sum_g b_g\beta_g^2`, against the
:math:`2\sigma^2` of the beam.  A Gaussian cut at the angular distance
:math:`R` has

.. math::

   \frac{M_R}{2\sigma^2} = 1 - \frac{x\,e^{-x}}{1-e^{-x}},
   \qquad x = \frac{R^2}{2\sigma^2},

1.3 % short at :math:`R=3.5\sigma` and 0.1 % at :math:`4.25\sigma`.  Rings
reach half a spacing beyond their outermost offset.  Equal weights sit at the
middle of their parts of the power, which falls short by
:math:`\propto 1/n`.

.. list-table::
   :header-rows: 1

   * - Samples
     - Lines of sight
     - :math:`1-M/2\sigma^2`
   * - Rings every :math:`\sigma/2` to :math:`4\sigma`, 3 position angles
     - 25
     - 1.1 %
   * - Rings every :math:`\sigma/4` to :math:`4\sigma`, 3 position angles
     - 49
     - 0.4 %
   * - Equal weights
     - 25
     - 1.4 %
   * - Equal weights
     - 99
     - 0.4 %

With :math:`n\ge3` evenly spaced position angles,
:math:`\sum_g b_g(\beta_g\cos a_g)^2=\sum_g b_g(\beta_g\sin a_g)^2=M/2`, the
same width in every direction.  With :math:`n=2`, all of :math:`M` lies along
:math:`\hat e_\mathrm{zen}`: no width across, and :math:`\sqrt2` too wide
along.  The same holds for equal weights with :math:`q\ge3` samples on each
radius, at the price of fewer radii: 24 samples on 8 radii fall 4.3 % short.
One sample per radius, stepped by a fixed angle, cannot share :math:`M`
evenly; the step :math:`0.58\cdot360^\circ` of ARTS 2's ``dlosGauss`` puts
58 % along :math:`\hat e_\mathrm{zen}` at :math:`n=9` and 48 % at
:math:`n=25`.

An elliptical beam, with the widths :math:`\sigma_\mathrm{zen}` and
:math:`\sigma_\mathrm{azi}`, has the gain

.. math::

   G = \exp\left(-\frac{\beta^2}{2}\left(\frac{\cos^2 a}{\sigma_\mathrm{zen}^2}+\frac{\sin^2 a}{\sigma_\mathrm{azi}^2}\right)\right)

at the angular distance :math:`\beta` and position angle :math:`a`, as a
:class:`~pyarts3.arts.sensors.GriddedAntennaPattern` or by
:meth:`~pyarts3.arts.sensors.IrregularAntennaPattern.from_rectangular`.
Samples of equal weight of a circular beam become those of an elliptical one
by scaling their offsets along :math:`\hat e_\mathrm{zen}` and
:math:`\hat e_\mathrm{azi}` by :math:`\sigma_\mathrm{zen}/\sigma` and
:math:`\sigma_\mathrm{azi}/\sigma`.  A circular beam already has an
elliptical footprint on the ground, see below.

Footprints
**********

A footprint is the lines of sight of an antenna traced to the surface: the
first crossing :math:`\vec x_g` of each ray, with the weight :math:`b_g` of its
direction.  Every surface property is read at :math:`\vec x_g`, so

.. math::

   y = \sum_g b_g\,\vec r_g\cdot\vec I_g\bigl(\text{atmosphere along ray } g,\ \text{surface at } \vec x_g\bigr),

with nothing assumed about the surface within the footprint.  As an integral
over the ground, straight rays from the sensor at :math:`\vec x_s` give the
weight per area

.. math::

   f(\vec x) = \frac{G\bigl(\hat d(\vec x)\bigr)}{\int G\,\mathrm d\Omega}\,\frac{\cos\iota}{r^2},
   \qquad
   \hat d(\vec x) = \frac{\vec x-\vec x_s}{r},
   \quad r = |\vec x-\vec x_s|,

with the angle of incidence :math:`\iota` on the local surface normal: the
footprint stretches by :math:`1/\cos\iota`, shrinks on slopes that face the
sensor, and has no weight on ground hidden behind terrain.  The tracing gets
all of this without :math:`f`.  A point :math:`\vec x` on the ground is the
direction :math:`\hat d(\vec x)`, a position :math:`(\varphi,\lambda)` by the
inverse above, so a pattern laid out on the ground is an irregular pattern
(:ref:`Sec Sensor builder ground`).

Over topography,
:func:`~pyarts3.workspace.Workspace.measurement_ray_pathsGeometric` prepares
the elevation once: a Cartesian box around each grid cell, from its lowest to
its highest corner including the bulge of the ellipsoid, and a pyramid of boxes
above, each holding 2 × 2 of the level below.  A ray enters only the boxes it
passes, nearest first, so its cost grows with the cells along it, not with the
size of the grid.

Fewer calculations
******************

ARTS computes the full sum.  These shortcuts are composed from its
calculations:

- *Pencil beam*: :math:`y\approx\vec r\cdot\vec I(\hat g)` for a scene uniform
  or linear across a symmetric beam.
- *Mean emissivity*: with a flat surface, one atmosphere, surface temperature
  and angle of incidence, :math:`y` is linear in the emissivity, so
  :math:`y = y\bigl(\bar e\bigr)` with :math:`\bar e=\sum_g b_g e(\vec x_g)`.
- *Surface types* :math:`k`, each with one radiance :math:`y_k` within the
  footprint:

  .. math::

     y = \sum_k w_k\,y_k,
     \qquad
     w_k = \sum_g b_g\,\mathbf 1_k(\vec x_g),

  which needs the crossings :math:`\vec x_g` but no radiative transfer per
  sample, so the number of calculations follows the number of types.
- *Cloud fraction* :math:`c`: :math:`y\approx(1-c)\,y_\mathrm{clear}+c\,y_\mathrm{cloudy}`,
  not exact since it ignores where the clouds are.
- *One atmosphere*: fields that depend only on altitude are the same over
  the footprint, clear or cloudy, with each ray computing its own absorption.
  To compute the absorption once, take that of one profile, interpolated to
  the altitude of each point of each ray and shifted by its own wind and
  rotation (:func:`~pyarts3.workspace.Workspace.ProfileFromAltitude`,
  :func:`~pyarts3.workspace.Workspace.Profile2Path`).  This adds
  interpolation errors and cannot be polarized.

A line of sight is one radiative transfer calculation over its sensor's
frequency grid, shared by its channels and polarizations
(:ref:`Sec Sensor description`).  Geometric paths depend only on the geometry
and the elevation, so they can be computed once and reused while the
atmosphere and the surface change.

Derivatives over a footprint
****************************

A field stores values :math:`x_k` and is interpolated from them where a ray
uses it, with the weight :math:`\eta_k(p)` at the point :math:`p`:

.. math::

   \frac{\partial y}{\partial x_k} =
   \sum_g b_g\,\vec r_g\cdot\sum_{p\in g} \eta_k(p)\,\frac{\partial\vec I_g}{\partial x(p)},

over the points of the path of ray :math:`g` and its crossing with the
surface.  A retrieval so retrieves the stored values, never a footprint mean,
and they hold for any other footprint.

A field can also be a model of stored inputs.  The emissivity of surface types,

.. math::

   e(\vec x) = \sum_k f_k(\vec x)\,e_k,
   \qquad
   \frac{\partial e}{\partial e_k} = f_k(\vec x),

with the fractions :math:`f_k` held by the model and the emissivities
:math:`e_k` as inputs, constrains each :math:`e_k` through the part of the
footprint that type :math:`k` covers.  A type whose emissivity the model
computes, such as water from its permittivity, is not an input, so with land
and water only the emissivity of the land is retrieved.
