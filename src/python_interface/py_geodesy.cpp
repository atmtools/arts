#include <geodetic.h>
#include <nanobind/stl/array.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/tuple.h>
#include <nanobind/stl/vector.h>

#include <vector>

#include "hpy_arts.h"
#include "python_interface.h"

namespace Python {
void py_geodesy(py::module_& m) {
  auto geo  = m.def_submodule("geodetic");
  geo.doc() = "Contains various helper functions to deal with geodesy";

  geo.def("ecef2geocentric",
          &ecef2geocentric,
          "ecef"_a,
          R"(Conversion from ECEF to geocentric coordinates

Parameters
----------
ecef : ~pyarts3.arts.Vector3
  Position (x,y,z)

Returns
-------
pos : ~pyarts3.arts.Vector3
  Geocentric position (r,lat,lon)
)");

  geo.def("ecef2geocentric_los",
          &ecef2geocentric_los,
          "ecef"_a,
          "decef"_a,
          R"(Conversion from ECEF to geocentric coordinates including a LOS

Parameters
----------
ecef : ~pyarts3.arts.Vector3
  Position (x,y,z)
decef : ~pyarts3.arts.Vector3
  Normalised direction vector (dx,dy,dz)

Returns
-------
pos : ~pyarts3.arts.Vector3
  Geocentric position (r,lat,lon)
los : ~pyarts3.arts.Vector2
  Geocentric line-of-sight (za,aa)
)");

  geo.def("ecef2geodetic",
          &ecef2geodetic,
          "ecef"_a,
          "ell"_a,
          R"(Conversion from ECEF to geodetic coordinates

Parameters
----------
ecef : ~pyarts3.arts.Vector3
  Position (x,y,z)
ell : ~pyarts3.arts.Vector2
  Ellipsoid (a,b)

Returns
-------
pos : ~pyarts3.arts.Vector3
  Geodetic position (h,lat,lon)
)");

  geo.def("ecef2geodetic_los",
          &ecef2geodetic_los,
          "ecef"_a,
          "decef"_a,
          "ell"_a,
          R"(Conversion from ECEF to geodetic coordinates

Parameters
----------
ecef : ~pyarts3.arts.Vector3
  Position (x,y,z)
decef : ~pyarts3.arts.Vector3
  Normalised direction vector (dx,dy,dz)
ell : ~pyarts3.arts.Vector2
  Ellipsoid (a,b)

Returns
-------
pos : ~pyarts3.arts.Vector3
  Geodetic position (h,lat,lon)
los : ~pyarts3.arts.Vector2
  Geodetic line-of-sight (za,aa)
)");

  geo.def("enu2los",
          &enu2los,
          "enu"_a,
          R"(Converts ENU unit vector vector to local zenith and azimuth

This function and the sister function los2enu handles transformation of
line-of-sights, from and to ENU (east-north-up). The ENU vector is
normalised to have length 1.

Parameters
----------
enu : ~pyarts3.arts.Vector3
  Pointing (de,dn,du)

Returns
-------
los : ~pyarts3.arts.Vector2
  Geodetic line-of-sight (za,aa)
)");

  geo.def("geocentric2ecef",
          &geocentric2ecef,
          "pos"_a,
          R"(Conversion from geocentric to ECEF coordinates

Parameters
----------
pos : ~pyarts3.arts.Vector3
  Geodetic position (h,lat,lon)

Returns
-------
ecef : ~pyarts3.arts.Vector3
  Position (x,y,z)
)");

  geo.def("geocentric_los2ecef",
          &geocentric_los2ecef,
          "pos"_a,
          "los"_a,
          R"(Conversion from geocentric to ECEF coordinates including a LOS

Parameters
----------
pos : ~pyarts3.arts.Vector3
  Geodetic position (h,lat,lon)
los : ~pyarts3.arts.Vector2
  Geodetic line-of-sight (za,aa)

Returns
-------
ecef : ~pyarts3.arts.Vector3
  Position (x,y,z)
decef : ~pyarts3.arts.Vector3
  Normalised direction vector (dx,dy,dz)
)");

  geo.def("geodetic2ecef",
          &geodetic2ecef,
          "pos"_a,
          "ell"_a,
          R"(Conversion from geodetic to ECEF coordinates.

Parameters
----------
pos : ~pyarts3.arts.Vector3
  Geodetic position (h,lat,lon)
ell : ~pyarts3.arts.Vector2
  Ellipsoid (a,b)

Returns
-------
ecef : ~pyarts3.arts.Vector3
  Position (x,y,z)
)");

  geo.def("geodetic_los2ecef",
          &geodetic_los2ecef,
          "pos"_a,
          "los"_a,
          "ell"_a,
          R"(Conversion from geodetic to ECEF coordinates including a LOS.

Parameters
----------
pos : ~pyarts3.arts.Vector3
  Geodetic position (h,lat,lon)
los : ~pyarts3.arts.Vector2
  Geodetic line-of-sight (za,aa)
ell : ~pyarts3.arts.Vector2
  Ellipsoid (a,b)

Returns
-------
ecef : ~pyarts3.arts.Vector3
  Position (x,y,z)
decef : ~pyarts3.arts.Vector3
  Normalised direction vector (dx,dy,dz)
)");

  geo.def("geometric_tangent_zenith",
          &path::geometric_tangent_zenith,
          "pos"_a,
          "ell"_a,
          "alt"_a,
          "azimuth"_a = 0.0,
          R"(Calculates the geometrical tangent point, iteratively

The algorithm uses a binary-reduction approach to hone into the closest
solution that can be represented by a Numeric.

.. note::

           An observer at the position ``pos`` looking at the horizon
           will have a line of sight that is the mirror of [za, aa].
           That is, [180-za, aa + 180] (though you might want to
           wrap the azimuth to -180..180).

Parameters
----------
pos : ~pyarts3.arts.Vector3
  Geodetic position (h,lat,lon)
ell : ~pyarts3.arts.Vector2
  Ellipsoid (a,b)
alt : ~pyarts3.arts.Numeric
  Altitude (h)
azimuth : ~pyarts3.arts.Numeric
  Azimuth angle (aa)

Returns
-------
zenith : ~pyarts3.arts.Numeric
  Tangent zenith angle (za)
)");

  geo.def("approx_geometrical_tangent_point",
          &approx_geometrical_tangent_point,
          "ecef"_a,
          "decef"_a,
          "ell"_a,
          R"(Calculates the geometrical tangent point, approximately

The tangent point is defined as the lowest altitude above the reference
ellipsiod (not the lowest radius) of the propagation path.

The tangent point can be below the surface. If the zenith angle is abobe 90
deg, the tangent point is behind the sensor.

After testing it was found that the algorithm is not fully numerically
stable and the method is "flagged" as approximative. It was found that the
calculated tangent point could match zenith angles of 90.3 deg (it should be
90 deg exactly).

Parameters
----------
ecef : ~pyarts3.arts.Vector3
  Start position (x,y,z)
decef : ~pyarts3.arts.Vector3
  Normalised direction vector (dx,dy,dz)
ell : ~pyarts3.arts.Vector2
  Ellipsoid (a,b)

Returns
-------
ecef : ~pyarts3.arts.Vector3
  Tangent position (x,y,z)
)");

  geo.def("intersection_altitude",
          &intersection_altitude,
          "ecef"_a,
          "decef"_a,
          "ell"_a,
          "alt"_a,
          "min_l"_a = 0.0,
          R"(Finds the distance to the intersection between an ECEF line and an ellipsoid

A negative distance is returned if there is no intersection. 

If multiple postive solutions, the smallest distance >= l_min is returned. 

Note that there is no check if *pos* is below *alt*, and the solution 
can match a position on the other side of the planet.

Parameters
----------
ecef : ~pyarts3.arts.Vector3
  Start position (x,y,z)
decef : ~pyarts3.arts.Vector3
  Normalised direction vector (dx,dy,dz)
ell : ~pyarts3.arts.Vector2
  Ellipsoid (a,b)
alt : ~pyarts3.arts.Numeric
  Altitude of the interserciont
min_l : ~pyarts3.arts.Numeric
  Minimum distance (in case you are in an intersection point, this allows you to move)

Returns
-------
l : ~pyarts3.arts.Numeric
  The intersection distance
)");

  geo.def("intersection_latitude",
          &intersection_latitude,
          "ecef"_a,
          "decef"_a,
          "pos"_a,
          "los"_a,
          "ell"_a,
          "lat"_a,
          R"(Finds the distance to the intersection between an ECEF line and a latitude

A negative distance is returned if there is no intersection.

Parameters
----------
ecef : ~pyarts3.arts.Vector3
  Start position (x,y,z)
decef : ~pyarts3.arts.Vector3
  Normalised direction vector (dx,dy,dz)
pos : ~pyarts3.arts.Vector3
  Geodetic position (h,lat,lon)
los : ~pyarts3.arts.Vector2
  Geodetic line-of-sight (za,aa)
ell : ~pyarts3.arts.Vector2
  Ellipsoid (a,b)
lat : ~pyarts3.arts.Numeric
  Latitude of inteserction

Returns
-------
l : ~pyarts3.arts.Numeric
  The intersection distance
)");

  geo.def("intersection_longitude",
          &intersection_longitude,
          "ecef"_a,
          "decef"_a,
          "pos"_a,
          "los"_a,
          "lon"_a,
          R"(Finds the distance to the intersection between an ECEF line and a longitude

Looks only for local solutions. The azimuth angle in *los* must be in the
direction of the target longitude. Otherwise it is considered that there is
no intersection.

A negative distance is returned if there is no intersection.

Parameters
----------
ecef : ~pyarts3.arts.Vector3
  Start position (x,y,z)
decef : ~pyarts3.arts.Vector3
  Normalised direction vector (dx,dy,dz)
pos : ~pyarts3.arts.Vector3
  Geodetic position (h,lat,lon)
los : ~pyarts3.arts.Vector2
  Geodetic line-of-sight (za,aa)
lon : ~pyarts3.arts.Numeric
  Longitude of inteserction

Returns
-------
l : ~pyarts3.arts.Numeric
  The intersection distance
)");

  geo.def("los2enu",
          &los2enu,
          "los"_a,
          R"(Converts ENU unit vector vector to local zenith and azimuth

This function and the sister function los2enu handles transformation of
line-of-sights, from and to ENU (east-north-up). The ENU vector is
normalised to have length 1.

Parameters
----------
los : ~pyarts3.arts.Vector2
  Geodetic line-of-sight (za,aa)

Returns
-------
ebu : ~pyarts3.arts.Vector3
  Pointing (de,dn,du)
)");

  geo.def("ecef2enu",
          &ecef2enu,
          "decef"_a,
          "lat"_a,
          "lon"_a,
          R"(Rotates an ECEF direction to the local east-north-up frame

The frame is that of the geodetic latitude and longitude, with up along the
ellipsoid normal.

Parameters
----------
decef : ~pyarts3.arts.Vector3
  A direction in ECEF (dx,dy,dz)
lat : float
  Geodetic latitude [deg]
lon : float
  Longitude [deg]

Returns
-------
enu : ~pyarts3.arts.Vector3
  The direction in ENU (de,dn,du)
)");

  geo.def("enu2ecef",
          &enu2ecef,
          "enu"_a,
          "lat"_a,
          "lon"_a,
          R"(Rotates a direction in the local east-north-up frame to ECEF

The inverse of :func:`ecef2enu`.

Parameters
----------
enu : ~pyarts3.arts.Vector3
  A direction in ENU (de,dn,du)
lat : float
  Geodetic latitude [deg]
lon : float
  Longitude [deg]

Returns
-------
decef : ~pyarts3.arts.Vector3
  The direction in ECEF (dx,dy,dz)
)");

  geo.def("poslos_at_distance",
          &poslos_at_distance,
          "ecef"_a,
          "decef"_a,
          "lon"_a,
          "l"_a,
          R"(Geodetic position and line-of-sight at a given distance

Parameters
----------
ecef : ~pyarts3.arts.Vector3
  Start position (x,y,z)
decef : ~pyarts3.arts.Vector3
  Normalised direction vector (dx,dy,dz)
ell : ~pyarts3.arts.Vector2
  Ellipsoid (a,b)
l : ~pyarts3.arts.Numeric
  The distance

Returns
-------
pos : ~pyarts3.arts.Vector3
  Geodetic position (h,lat,lon)
los : ~pyarts3.arts.Vector2
  Geodetic line-of-sight (za,aa)
)");

  geo.def("pos_at_distance",
          &pos_at_distance,
          "ecef"_a,
          "decef"_a,
          "lon"_a,
          "l"_a,
          R"(Geodetic position a given distance

Parameters
----------
ecef : ~pyarts3.arts.Vector3
  Start position (x,y,z)
decef : ~pyarts3.arts.Vector3
  Normalised direction vector (dx,dy,dz)
ell : ~pyarts3.arts.Vector2
  Ellipsoid (a,b)
l : ~pyarts3.arts.Numeric
  The distance

Returns
-------
pos : ~pyarts3.arts.Vector3
  Geodetic position (h,lat,lon)
)");

  geo.def("prime_vertical_radius",
          &prime_vertical_radius,
          "ell"_a,
          "lay"_a,
          R"(The prime vertical radius

This radius is the distance to the polar axis from the reference
ellipsoid surface in the local nadir direction.

See further https://en.wikipedia.org/wiki/Earth_radius#Prime_vertical

Parameters
----------
ell : ~pyarts3.arts.Vector2
  Ellipsoid (a,b)
lat : ~pyarts3.arts.Numeric
  The latitude

Returns
-------
RADIUS : ~pyarts3.arts.Numeric
  The radius
)");

  geo.def("visible_coordinates",
          &visible_coordinates,
          "pos"_a,
          "ellipsoid"_a,
          "hfield"_a,
          R"(Returns visible grid-point coordinates from an observer position.

For each grid point in *hfield* that is not in the 3×3 neighbourhood of
the observer, checks:

1. The candidate lies in the observer's upper hemisphere (ellipsoid normal).
2. The observer lies in the candidate's upper hemisphere.
3. No intermediate terrain cell rises above the chord (DDA ray march).

Parameters
----------
pos : ~pyarts3.arts.Vector2
  Observer latitude and longitude (degrees)
ellipsoid : ~pyarts3.arts.Vector2
  Ellipsoid semi-axes (a, b) in metres
hfield : ~pyarts3.arts.GeodeticField2
  Surface height field (metres)

Returns
-------
coords : list of ~pyarts3.arts.Vector2
  Visible grid-point (lat, lon) coordinates
)");

  geo.def("geodetic2geocentric",
          &geodetic2geocentric,
          "pos"_a,
          "ell"_a,
          R"(Converts geodetic coordinates to geocentric coordinates

This radius is the distance to the polar axis from the reference
ellipsoid surface in the local nadir direction.

See further https://en.wikipedia.org/wiki/Earth_radius#Prime_vertical

Parameters
----------
pos : ~pyarts3.arts.Vector3
  Geodetic position (h,lat,lon)
ell : ~pyarts3.arts.Vector2
  Ellipsoid (a,b)

Returns
-------
pos : ~pyarts3.arts.Vector3
  Geocentric position (r,lat,lon)
)");

  py::class_<geodesy::distance_lag_t> irrlag(m, "DistanceLag");
  irrlag.def(py::init<>())
      .def_rw("indx", &geodesy::distance_lag_t::indx, "The indices of the weighted positions\n\n.. :class:`list[int]`")
      .def_rw("data", &geodesy::distance_lag_t::data, "Their weights\n\n.. :class:`list[float]`")
      .def(
          "size",
          [](const geodesy::distance_lag_t&) { return geodesy::distance_lag_t::size(); },
          "The number of weights, 3")
      .doc() = "The interpolation weights of the corners of a triangle of an irregular grid";
  generic_interface(irrlag);

  py::class_<IrregularSphericalGrid> irr(m, "IrregularSphericalGrid");
  irr.def(py::init<>())
      .def(py::init<std::vector<Vector2>>())
      .def("size", &IrregularSphericalGrid::size, "The number of positions")
      .def_prop_ro(
          "positions",
          // A copy, as changing the positions would leave the triangulation of the grid as it was
          [](const IrregularSphericalGrid& grid) { return grid.grid(); },
          "The positions [lat, lon] [deg], a copy\n\n.. :class:`list[~pyarts3.arts.Vector2]`")
      .def_prop_ro("triangles",
                   &IrregularSphericalGrid::triangle_corners,
                   "The triangles, as indices of their corners, counterclockwise seen from outside the sphere\n\n"
                   ".. :class:`list[list[int]]`")
      .def_prop_ro(
          "boundary",
          &IrregularSphericalGrid::boundary_edges,
          "The edges of the boundary of the triangles, as indices of their ends\n\n.. :class:`list[list[int]]`")
      .def("triangle_solid_angles",
           &IrregularSphericalGrid::triangle_solid_angles,
           "The solid angle [sr] of each triangle, that of the spherical triangle of its corners")
      .def("triangle_weight_integrals_error",
           &IrregularSphericalGrid::triangle_weight_integrals_error,
           "points"_a,
           R"(The relative error of integrating over the triangles with ``points`` Gauss-Legendre points along each side.

It is the largest relative change of the integral of the product of the interpolation weights of
any two corners of any triangle when a point is added along each side.  The integrals converge fast,
so this is close to the error with ``points``.  It is an upper bound on the relative error of the
weights of :meth:`~pyarts3.arts.sensors.IrregularAntennaPattern.from_gain` of a gain that is nowhere
negative.  Larger triangles need more points.)")
      .def(
          "weights",
          [](const IrregularSphericalGrid& self, const Vector2& a) { return self.weights(a); },
          "latlon"_a,
          "The interpolation weights of the corners of the triangle at a latitude and longitude [deg], or of the "
          "nearest point on the boundary outside the triangles")
      .doc() = "An irregular spherical grid";
  generic_interface(irr);

  py::class_<IrregularSphericalData2> irgd2(m, "IrregularSphericalData2");
  irgd2.def(py::init<>())
      .def(py::init<Vector, std::tuple<IrregularSphericalGrid>, String>(), "data"_a, "grids"_a, "data_name"_a = ""s)
      .def(
          "interp",
          [](const IrregularSphericalData2& self, const Vector2& a) { return self.interp(a); },
          "latlon"_a,
          "Interpolate to a latitude and longitude [deg]")
      .doc() = "An irregular spherical data structure with one grid";
  generic_interface(irgd2);

  py::class_<IrregularSphericalData3> irgd3(m, "IrregularSphericalData3");
  irgd3.def(py::init<>())
      .def(py::init<Matrix, std::tuple<AscendingGrid, IrregularSphericalGrid>, String>(),
           "data"_a,
           "grids"_a,
           "data_name"_a = ""s)
      .doc() = "An irregular spherical data structure with altitude and one grid";
  generic_interface(irgd3);

  py::class_<IrregularSpectralSphericalData2> irsgd2(m, "IrregularSpectralSphericalData2");
  irsgd2.def(py::init<>())
      .def(py::init<Matrix, std::tuple<FreqGrid, IrregularSphericalGrid>, String>(),
           "data"_a,
           "grids"_a,
           "data_name"_a = ""s)
      .doc() = "An irregular spherical data structure with frequency and one grid";
  generic_interface(irsgd2);

  py::class_<IrregularSpectralSphericalData3> irsgd3(m, "IrregularSpectralSphericalData3");
  irsgd3.def(py::init<>())
      .def(py::init<Tensor3, std::tuple<FreqGrid, AscendingGrid, IrregularSphericalGrid>, String>(),
           "data"_a,
           "grids"_a,
           "data_name"_a = ""s)
      .doc() = "An irregular spherical data structure with frequency, altitude, and one grid";
  generic_interface(irsgd3);
}

}  // namespace Python
