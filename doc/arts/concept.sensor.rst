.. _Sec Sensor response:

Sensor response
###############

A measurement is a weighted sum of the Stokes vectors that the radiative
transfer gives along a set of lines of sight, at a set of frequencies.  This
page derives the weights: how a channel samples its frequencies, how each kind
of antenna pattern samples the directions around its boresight, and how the
polarization response of the channel is carried to each of those directions.
:ref:`Sec Sensor description` and :ref:`Sec Sensor builder` describe the
interface, and :doc:`concept.polarization` the polarization basis that the
weights are given in.

The measurement
***************

A channel with the frequency response :math:`\phi(\nu)`, behind an antenna
with the gain :math:`G(\hat d,\nu)` in the direction :math:`\hat d`, measures

.. math::

   y = \frac{1}{\int\phi\,\mathrm d\nu}\int\phi(\nu)\,
       \frac{\int G(\hat d,\nu)\,\vec r(\hat d)\cdot\vec I(\hat d,\nu)\,\mathrm d\Omega}
            {\int G(\hat d,\nu)\,\mathrm d\Omega}\,\mathrm d\nu,

where :math:`\vec I(\hat d,\nu)` is the Stokes vector received along the line
of sight :math:`\hat d` and :math:`\vec r(\hat d)` is the polarization
response there, a Stokes vector of weights.  Both are in the polarization
basis of the received radiation, which propagates along :math:`-\hat d`
(:ref:`Sec Polarization basis`).  The two integrals are taken by quadrature,

.. math::

   y = \sum_g\sum_f \vec w_{g,f}\cdot\vec I_{g,f},
   \qquad
   \vec w_{g,f} = \gamma_f\,b_g(\nu_f)\,\vec r_g,
   \qquad
   \sum_f \gamma_f = 1,\quad \sum_g b_g(\nu) = 1,

with the channel weights :math:`\gamma_f` at the frequencies :math:`\nu_f`,
the beam weights :math:`b_g` of the lines of sight :math:`\hat d_g`, and the
response :math:`\vec r_g` at each line of sight.  This is a sensor
observation element (:ref:`Sec Sensor description`).  Only the beam of
:class:`~pyarts3.arts.sensors.GaussianAiryAntenna` depends on frequency.  The
lines of sight do not depend on the channel, so all channels of an instrument
share them.

Because both sets of weights sum to one, an unpolarized scene of intensity
:math:`I` that is the same in all directions and at all frequencies gives
:math:`y = r_I I`, the :math:`I` component of the response times :math:`I`.
The response :math:`(1, \pm1, 0, 0)` gives :math:`I\pm Q`, twice the power in
:math:`\hat v` or in :math:`\hat h`, which for an unpolarized scene is its
intensity.  :math:`(1, 0, \pm1, 0)` receives the linear polarizations at
:math:`\pm45^\circ` from :math:`\hat v` towards :math:`\hat h`, and
:math:`(1, 0, 0, \pm1)` the circular ones.

Channel frequencies
*******************

The frequency response is a sum of pieces, each linear between its
frequencies and zero outside them.  The radiance is sampled at those
frequencies, and the integral of a piece times the radiance is taken by the
trapezoid rule, as if their product were linear between them.  A frequency
:math:`\nu_f` of a piece, with the response :math:`\phi_f` there, so has the
weight

.. math::

   q_f = \frac{\phi_f}{2}\left(\nu_{f+1}-\nu_{f-1}\right),

where :math:`\nu_{f\pm1}` are its neighbours in the piece, and the frequency
itself stands in for a neighbour that the end of a piece lacks.  A piece with
one frequency is a delta function, and its weight is as given.  The weights of
the pieces add where they share a frequency, and the channel weights are
:math:`\gamma_f = q_f / \sum_{f'} q_{f'}`.  The frequencies of all channels
make the frequency grid of the sensor, and each channel weights only its own.

A heterodyne receiver turns each piece on its intermediate frequencies into
one piece per sideband that passes it, so the sidebands add, each with the
weights of its own piece.

.. _Sec Sensor response frame:

The frame of the instrument
***************************

In the local east-north-up frame of the sensor position, a bore line of sight
with the zenith angle :math:`\theta` and the azimuth :math:`\alpha` looks along

.. math::

   \hat g = (\sin\theta\sin\alpha,\ \sin\theta\cos\alpha,\ \cos\theta),

and the directions of increasing zenith angle and azimuth there are

.. math::

   \hat e_\mathrm{zen} = (\cos\theta\sin\alpha,\ \cos\theta\cos\alpha,\ -\sin\theta),
   \qquad
   \hat e_\mathrm{azi} = (\cos\alpha,\ -\sin\alpha,\ 0).

:math:`(\hat g,\hat e_\mathrm{azi},\hat e_\mathrm{zen})` is right-handed.  At
a boresight along the zenith or the nadir, :math:`\hat e_\mathrm{azi}` is
fixed by the azimuth of the line of sight.  The radiation received along the
boresight propagates along :math:`\hat k=-\hat g`, and its meridional basis is

.. math::

   \hat v = -\hat e_\mathrm{zen}, \qquad \hat h = -\hat e_\mathrm{azi},

so vertical polarization at the boresight is a field along the direction in
which the zenith angle changes.

The roll :math:`\chi` turns the instrument about its boresight, right-handed
about :math:`\hat k`, from :math:`\hat v` towards :math:`\hat h`.  The frame
of the rolled instrument is

.. math::

   \hat e_\mathrm{zen}' = \hat e_\mathrm{zen}\cos\chi + \hat e_\mathrm{azi}\sin\chi,
   \qquad
   \hat e_\mathrm{azi}' = \hat e_\mathrm{azi}\cos\chi - \hat e_\mathrm{zen}\sin\chi,

so a positive roll turns the instrument's zenith direction towards increasing
azimuth.  Without a roll, the frame of the instrument is that of the local
zenith angle and azimuth.  The offsets of the antenna patterns below are in
the frame of the instrument, :math:`(\hat g,\hat e_\mathrm{zen}',\hat
e_\mathrm{azi}')`, and the primes are dropped there.

.. _Sec Sensor response polarization:

The polarization response
*************************

A vector of weights changes basis as a Stokes vector does.  The rotation
:math:`\mathbf L(\psi)` of :doc:`concept.polarization` is orthogonal, so
:math:`\vec w\cdot\vec I = (\mathbf L\vec w)\cdot(\mathbf L\vec I)`: the
measurement does not depend on the basis, as long as the weights and the
Stokes vector share it.

The response of a channel is given in the frame of the instrument, in the
basis :math:`(-\hat e_\mathrm{zen}', -\hat e_\mathrm{azi}')` of the rolled
instrument.  That basis is turned by :math:`\chi` from the meridional basis of
the boresight, so in the meridional basis the response is

.. math::

   \vec r = \mathbf L(-\chi)\,\vec r_\mathrm{instrument}.

The vertical response :math:`(1,1,0,0)` so becomes
:math:`(1,\cos2\chi,\sin2\chi,0)`, which is horizontal at
:math:`\chi=90^\circ`.  A cross-track scanner with a rotating reflector turns
its linear polarization with the scan in the same way: at the scan angle
:math:`s`, its response is :math:`\mathbf L(-\rho s)` times its response at
nadir.  The scan rotation :math:`\rho` is :math:`\pm1` for such a scanner,
with the sign of its optics, and 0 for a response that does not depend on the
scan.

An antenna has the response of its boresight at every line of sight that it
samples, carried there along the great circle from the boresight.  A line of
sight :math:`\hat d` at the angle :math:`\beta=\arccos(\hat g\cdot\hat d)`
from the boresight is reached by the rotation :math:`\mathbf R` by
:math:`\beta` about :math:`\hat g\times\hat d/|\hat g\times\hat d|`.  It takes
the propagation direction :math:`-\hat g` to :math:`-\hat d`, and the
meridional basis of the boresight to the carried basis :math:`(\mathbf R\hat
v,\mathbf R\hat h)` of the radiation received along :math:`\hat d`.  This is
the parallel transport of the field along the great circle, and the
co-polarization that it defines is Ludwig's third definition
:cite:p:`Ludwig:73`, the one of the usual measurements of antenna patterns.
In the meridional basis :math:`(\hat v_d,\hat h_d)` of the line of sight, the
response is

.. math::

   \vec r_d = \mathbf L(\psi_d)\,\vec r,
   \qquad
   \cos\psi_d = \hat v_d\cdot\mathbf R\hat v,
   \quad
   \sin\psi_d = \hat v_d\cdot\mathbf R\hat h .

:math:`\psi_d` vanishes in the vertical plane of the boresight, where the
great circle is a meridian.  A small offset :math:`\beta` across that plane,
:math:`\hat d\approx\hat g+\beta\,\hat e_\mathrm{azi}` without a roll, gives
:math:`\psi_d\approx\beta\cot\theta`.  So the bases of nearby lines of sight
differ much near the zenith and the nadir, where the meridians converge: half
a degree across a boresight 5° from nadir turns the basis by about 5.7°.  This
is a change of basis, not a loss, since the Stokes vectors of those lines of
sight are in the same bases.

The gain is the same for both polarizations, and the antenna has no
cross-polar pattern: each line of sight receives the whole carried response.
:math:`\mathbf L` leaves :math:`I` and :math:`V` alone, so a response with
only those, unpolarized or circular, is the same at all lines of sight.

.. _Sec Sensor response beam:

Sampling the beam
*****************

The angular integral of the measurement is a quadrature over the sphere
around the boresight,

.. math::

   \frac{\int G\,\vec r\cdot\vec I\,\mathrm d\Omega}{\int G\,\mathrm d\Omega}
   \approx\sum_g b_g\,\vec r_g\cdot\vec I_g,
   \qquad b_g = \frac{W_g}{\sum_{g'} W_{g'}}.

The kinds of antenna pattern differ in the lines of sight :math:`\hat d_g`
that they sample and in the weight :math:`W_g` that each stands for.  Most
take :math:`W_g = G(\hat d_g)\,\Delta\Omega_g`, the gain times the solid angle
of a cell of the sphere around the sample.  This is the midpoint rule, which
is exact for a scene that is uniform within each cell.  The irregular pattern
instead takes :math:`W_g` as the integral of the gain times the interpolation
weight of the sample, which is exact for a scene that is linear between its
samples.

The offsets of the samples are angles in the frame of the instrument, and
look along these directions:

.. list-table::
   :header-rows: 1

   * - Samples
     - Offsets
     - Direction
   * - Rings
     - zenith :math:`z`, azimuth :math:`a`
     - :math:`\cos z\,\hat g + \sin z\,(\cos a\,\hat e_\mathrm{zen} - \sin a\,\hat e_\mathrm{azi})`
   * - Rectangle
     - zenith :math:`z`, azimuth :math:`a`
     - :math:`\propto\hat g + \tan z\,\hat e_\mathrm{zen} + \tan a\,\hat e_\mathrm{azi}`
   * - Irregular
     - latitude :math:`\varphi`, longitude :math:`\lambda`
     - :math:`\cos\varphi\cos\lambda\,\hat g + \cos\varphi\sin\lambda\,\hat e_\mathrm{azi} + \sin\varphi\,\hat e_\mathrm{zen}`
   * - Camera pixels
     - row :math:`p`, column :math:`q`
     - :math:`\propto\hat g + \tan p\,\hat e_\mathrm{zen} - \tan q\,\hat e_\mathrm{azi}`

For small offsets, each is a step along :math:`\hat e_\mathrm{zen}` and one
along :math:`\pm\hat e_\mathrm{azi}`, but the signs of the second differ.  The
azimuth of the rings turns right-handed about :math:`\hat g`, so
:math:`a=90^\circ` is towards decreasing azimuth, and the lens of a camera
inverts its columns.

Pencil beam
===========

:class:`~pyarts3.arts.sensors.PencilBeamAntenna` samples only the boresight,
with :math:`b=1` and the response of the boresight.  Its gain is a delta
function.

Rings of zenith offset
======================

:class:`~pyarts3.arts.sensors.GriddedAntennaPattern` has the gain
:math:`G_{ij}` at the zenith offsets :math:`z_i`, the angular distances from
the boresight, and the azimuth offsets :math:`a_j` about it.  The azimuth
offset is zero towards :math:`\hat e_\mathrm{zen}` and grows right-handed
about :math:`\hat g`.  The roll turns the other way, right-handed about
:math:`\hat k=-\hat g`, so at the roll :math:`\chi` the sample at :math:`a`
looks where the sample at :math:`a-\chi` looks without a roll.

Each sample stands for the cell between the midpoints to its neighbours.  In
zenith offset, the ring of :math:`z_i` reaches from
:math:`z_i^-=(z_{i-1}+z_i)/2` to :math:`z_i^+=(z_i+z_{i+1})/2`.  The outermost
ring reaches as far beyond its offset as half the distance to its inner
neighbour, and the innermost, unless at 0, as far inside, but not past 0.  In
azimuth, which is periodic, the sample has the share
:math:`f_j=(a_{j+1}-a_{j-1})/720^\circ` of the full circle.  The cell has the
solid angle

.. math::

   \Delta\Omega_{ij} = 2\pi\left(\cos z_i^- - \cos z_i^+\right) f_j .

A zenith offset of 0 is a single sample at the boresight.  It stands for the
cap :math:`2\pi(1-\cos z_0^+)`, with the azimuthal mean
:math:`\sum_j f_jG_{0j}` of its gains.  A single zenith offset has no ring
width, and its weights are its gains times their shares of the circle.

:class:`~pyarts3.arts.sensors.GaussianAntenna` has the gain
:math:`G=\exp\left(-z^2/2\sigma^2\right)` on its zenith offsets and :math:`n`
evenly spaced azimuths from 0.  The gain does not depend on the azimuth, so
the azimuths are there to resolve the scene across the beam.

:class:`~pyarts3.arts.sensors.GaussianAiryAntenna` has a Gaussian gain whose
width follows the Airy pattern :math:`\left(2J_1(x)/x\right)^2`,
:math:`x=\pi D\nu\sin z/c`, of a uniformly illuminated circular aperture of
diameter :math:`D`.  The Gaussian has the half-power half width of the Airy
pattern at each frequency,

.. math::

   z_{1/2}(\nu) = \frac{x_{1/2}}{\pi}\,\frac{c}{\nu D}\approx 0.5145\,\frac{c}{\nu D},
   \qquad
   \sigma(\nu) = \frac{z_{1/2}(\nu)}{\sqrt{2\ln2}},

with :math:`x_{1/2}\approx1.6163` the argument at which the Airy pattern is
one half.  The beam weights are those of the rings with this gain, normalized
at each frequency, so the beam narrows as the frequency grows.  The sidelobes
of the Airy pattern, the first 17.6 dB below the peak, are not included.

Rectangle of offsets
====================

:class:`~pyarts3.arts.sensors.GaussianRectangularAntenna` samples all pairs
of the zenith offsets :math:`z_i` towards :math:`\hat e_\mathrm{zen}` and the
azimuth offsets :math:`a_j` towards :math:`\hat e_\mathrm{azi}`, as a
rectangle on the plane that touches the sphere at the boresight:

.. math::

   \hat d_{ij} \propto \hat g + u_i\,\hat e_\mathrm{zen} + v_j\,\hat e_\mathrm{azi},
   \qquad u_i=\tan z_i,\quad v_j=\tan a_j .

Along either axis, an offset is the angular distance from the boresight.  The
cell of a sample is bounded by the midpoints to its neighbouring offsets, the
outermost reaching half a spacing beyond, as for the rings, and must be within
90° of the boresight.  On the tangent plane it is the rectangle
:math:`[u^-,u^+]\times[v^-,v^+]`, whose solid angle is exact,

.. math::

   \Delta\Omega = F(u^+,v^+) - F(u^-,v^+) - F(u^+,v^-) + F(u^-,v^-),
   \qquad
   F(u,v) = \arctan\frac{uv}{\sqrt{1+u^2+v^2}},

where :math:`F(u,v)` is the signed solid angle of the rectangle from the
boresight to :math:`(u,v)`.  The gain is the Gaussian of the angular distance
:math:`\beta_{ij}=\arccos(\hat g\cdot\hat d_{ij})` from the boresight.  Unlike
the rings, the rectangle can be fine in one direction and coarse in the other,
such as fine in zenith across a limb.

Irregular directions
====================

:class:`~pyarts3.arts.sensors.IrregularAntennaPattern` samples any
directions.  They are the positions :math:`(\varphi_g,\lambda_g)` of an
:class:`~pyarts3.arts.IrregularSphericalGrid` on a sphere whose
:math:`(0, 0)` is the boresight, whose latitude grows towards
:math:`\hat e_\mathrm{zen}` and whose longitude grows towards
:math:`\hat e_\mathrm{azi}`.  Small offsets are those of the rectangle.
Exactly, the rectangle's sample :math:`(z,a)` is at :math:`\lambda=a`,
:math:`\tan\varphi=\tan z\cos a`, and the sample :math:`(z,a)` of the rings at
:math:`\sin\varphi=\sin z\cos a`, :math:`\tan\lambda=-\tan z\sin a`.

The positions are triangulated by their spherical Delaunay triangulation, the
convex hull of their unit vectors.  In a triangle, the interpolation weight
:math:`\eta_g(\hat d)` of each corner :math:`g` is its barycentric coordinate
at the point where the ray from the centre of the sphere through
:math:`\hat d` crosses the plane of the triangle.  The other positions have no
weight there.  Outside the triangles, the weights are those of the nearest
point of their boundary.  The weights are continuous, exact at the positions,
and sum to one.

If the radiance between the positions is their interpolation,
:math:`\vec I(\hat d)\approx\sum_g\eta_g(\hat d)\,\vec I_g`, then

.. math::

   \int G\,\vec r\cdot\vec I\,\mathrm d\Omega
   \approx\sum_g W_g\,\vec r_g\cdot\vec I_g,
   \qquad
   W_g = \int G(\hat d)\,\eta_g(\hat d)\,\mathrm d\Omega,

with the response of each position taken at the position.  Each part of the
gain is so shared among the corners of its triangle by their interpolation
weights: the weights are the transpose of the interpolation.  The weights can
be given directly, or be made from a gain in one of two ways.

*From a gain at the positions.*  With the gain also linear in the triangles,
:math:`G=\sum_jG_j\eta_j`, the weight of position :math:`i` is

.. math::

   W_i = \sum_{t\ni i}\sum_{j\in t}M^t_{ij}\,G_j,
   \qquad
   M^t_{ij} = \int_t\eta_i\,\eta_j\,\mathrm d\Omega,

over the triangles :math:`t` that have :math:`i` as a corner.  The integral is
taken over the plane of the triangle of the corners :math:`\hat a`,
:math:`\hat b` and :math:`\hat c`.  There, the interpolation weights are the
barycentric coordinates of the point
:math:`\vec p=\eta_a\hat a+\eta_b\hat b+\eta_c\hat c`, and an area
:math:`\mathrm dA` at :math:`\vec p` covers the solid angle
:math:`h\,\mathrm dA/|\vec p|^3`, where :math:`h` is the distance of the plane
from the centre of the sphere.  The plane triangle is the image of the unit
square, :math:`(\eta_a,\eta_b,\eta_c)=(s,\,t(1-s),\,(1-s)(1-t))`, and
:math:`h` times twice its area is :math:`\hat a\cdot(\hat b\times\hat c)`, so

.. math::

   M^t_{ij} = \hat a\cdot(\hat b\times\hat c)\int_0^1\!\!\int_0^1
   \frac{\eta_i\,\eta_j\,(1-s)}{|\vec p|^3}\,\mathrm ds\,\mathrm dt.

The integrand is smooth, and it is integrated by :math:`n` Gauss–Legendre
points along each side of the square, :math:`n^2` in the triangle, which
converge fast in :math:`n`.  Across a triangle whose sides are :math:`\delta`
[rad], :math:`|\vec p|^{-3}` changes relatively by the order of
:math:`\delta^2`, so small triangles need few points and large ones more.  The
user chooses :math:`n`, and the change of the integrals from :math:`n` to
:math:`n+1` estimates the error of :math:`n`.  The products sum to one, so
:math:`\sum_{ij}M^t_{ij}` tends to the solid angle of the spherical triangle
:cite:p:`VanOosterom:83`,

.. math::

   \tan\frac{\Omega_t}{2} =
   \frac{\hat a\cdot(\hat b\times\hat c)}{1+\hat a\cdot\hat b+\hat b\cdot\hat c+\hat c\cdot\hat a}.

A gain of one so gives the solid angle of the triangles, :math:`4\pi` for
positions all around the sphere.  The gain is zero outside the triangles, so
the triangles should cover the beam.

*From the cells of another pattern.*  A pattern on a grid of its own, such as
a finer measured one, is a set of cells :math:`k` at the directions
:math:`\hat d_k`, with the weights :math:`\mu_k=G_k\,\Delta\Omega_k`.  Each
cell is shared among the positions by their interpolation weights at its
direction,

.. math::

   W_g = \sum_k \mu_k\,\eta_g(\hat d_k).

This keeps the total, :math:`\sum_gW_g=\sum_k\mu_k`, and tends to the
integral above for cells small against the triangles.  A cell outside the
triangles goes to the nearest point of their boundary, so the triangles should
cover the pattern.  The cells of the rings and of the rectangle are shared
this way, with their directions as above.  On the directions of its own
samples, a pattern gives each cell to a single position, so the weights are
those of :class:`~pyarts3.arts.sensors.GriddedAntennaPattern` and
:class:`~pyarts3.arts.sensors.GaussianRectangularAntenna`.

Camera
======

:class:`~pyarts3.arts.sensors.CameraAntenna` has a grid of pixels at the row
offsets :math:`p_m` and the column offsets :math:`q_n` from its optical axis,
the boresight, in the coordinates of its CCD.  The lens inverts the image, so
a column to the right on the CCD looks to the left:

.. math::

   \hat d_{mn} \propto \hat g + \tan p_m\,\hat e_\mathrm{zen} - \tan q_n\,\hat e_\mathrm{azi}.

A thin lens of focal length :math:`f`, focused at the distance :math:`d_o`,
has its CCD at the image distance :math:`d_i=f\,d_o/(d_o-f)`.  A side of the
CCD of length :math:`L` with :math:`N` pixels has its pixel centres at
:math:`x_k=\left(k-(N-1)/2\right)L/N`, :math:`k=0,\dots,N-1`, and their
offsets are :math:`\arctan(x_k/d_i)`.

Each pixel is a beam of its own, of one of the single-beam kinds above, with
the line of sight of the pixel as its boresight.  Its response is that of the
optical axis, carried to the pixel.  Its beam is laid out in the local frame of
the pixel's line of sight, at roll 0 whatever the roll of the camera, and
carries the pixel's response on to its samples.  Two carries along great
circles, from the axis to the pixel and on to a sample, differ from a single
carry to the sample by a turn of the basis by the solid angle of the
spherical triangle of the three directions.  For a sample 0.5° from a pixel
10° off the axis, this is at most about 0.04°.

Placements
**********

A placement of the instrument is a position, a bore line of sight and a roll,
and gives one element per pixel and channel.

A placement that moves during its integration is sampled at :math:`K`
sub-placements, :math:`t_k=k/(K-1)` of the way from its start to its end for
:math:`k=0,\dots,K-1`.  The position moves along the straight line between the
two, in Cartesian coordinates.  The attitude of the instrument, the frame
:math:`(\hat g,\hat e_\mathrm{zen}',\hat g\times\hat e_\mathrm{zen}')` of its
boresight and its rolled zenith direction, turns at a constant rate about one
axis.  If the rotation from the start's frame to the end's is the angle
:math:`\Theta` about the axis :math:`\hat n`, the sub-placement at :math:`t`
has the start's frame turned by :math:`t\Theta` about :math:`\hat n`.  This is
the shortest rotation, which a half turn does not have.  Neither the position
nor the attitude depends on geodetic coordinates, so a motion across a pole is
as any other.  The element of the placement is the mean of those of its
sub-placements,

.. math::

   \vec w_{g,f} = \frac1K\sum_{k=0}^{K-1}\vec w^{(k)}_{g,f},

each on its own lines of sight, so a motion of the order of a beam width
smears the beam along it.  The mean tends to the time average of a uniform
motion as :math:`K` grows.

A cross-track scan from a flight direction at the azimuth
:math:`\alpha_\mathrm{flight}` places the boresight of the scan angle
:math:`s` at the zenith angle :math:`180^\circ-|s|` and the azimuth
:math:`\alpha_\mathrm{flight}+90^\circ` for :math:`s\geq0`, to the right, or
:math:`\alpha_\mathrm{flight}-90^\circ` for :math:`s<0`, without a roll.  Its
response is that at :math:`s`, see :ref:`Sec Sensor response polarization`.

Choosing the samples
********************

Every line of sight is a radiative transfer calculation over the frequencies
of all channels, so the samples trade cost against accuracy.

The beam weights are normalized over the samples, so the gain beyond the
outermost samples is left out and the rest scaled up: the measurement is the
beam-weighted mean over the sampled part of the sphere.  For a narrow Gaussian
beam, the fraction of the power beyond the angular distance :math:`\beta`
from the boresight is :math:`\exp(-\beta^2/2\sigma^2)`, 1.1 % at
:math:`3\sigma` and 0.03 % at :math:`4\sigma`.

The cells of the rings and the rectangle are exact for a scene that is uniform
within each cell, and the triangles of the irregular directions for a scene
that is linear within each triangle.  Samples are needed where the gain is
large and the scene changes.  A limb view needs fine zenith offsets but can
keep few azimuth offsets on a rectangle, while a nadir view of a smooth scene
needs few of either.

Sharing a gain among the corners of triangles widens the beam that a curved
scene sees.  The squared angular distance from the boresight, interpolated
linearly in a triangle with the edges :math:`\ell_1`, :math:`\ell_2` and
:math:`\ell_3`, exceeds the true one by :math:`(\ell_1^2+\ell_2^2+\ell_3^2)/12`
on average over the triangle.  So the second moment of the beam,
:math:`2\sigma^2` for a Gaussian, grows by about the gain-weighted mean of
that over the triangles.  Equilateral triangles of side :math:`\ell` add
:math:`\ell^2/4`, so :math:`\ell<0.28\,\sigma` keeps the growth below 1 %.
