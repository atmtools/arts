#include "irregular_spherical_grid.h"

#include <arts_constants.h>
#include <arts_conversions.h>
#include <lagrange_interp.h>
#include <legendre.h>

#include <algorithm>
#include <limits>
#include <numeric>

namespace geodesy {
namespace {
//! The unit vector of a position [lat, lon] [deg]
Vector3 unit_vector(const Vector2& p) {
  using Conversion::cosd, Conversion::sind;
  return {cosd(p[0]) * cosd(p[1]), cosd(p[0]) * sind(p[1]), sind(p[0])};
}

//! The relative tolerance of the geometric tests, of the size of the vectors they compare
constexpr Numeric tolerance = 1e-14;

//! A face of the convex hull, its corners counterclockwise seen from outside, and its outward normal
struct hull_face {
  std::array<Index, 3> corners;
  Vector3              normal;
};

hull_face make_face(const std::vector<Vector3>& u, Index a, Index b, Index c) {
  return {.corners = {a, b, c}, .normal = cross(u[b] - u[a], u[c] - u[a])};
}

//! Whether p is beyond the plane of the face, or in it, so that the face is replaced as the hull grows to p
bool sees(const hull_face& f, const std::vector<Vector3>& u, const Vector3& p) {
  const Vector3 d = p - u[f.corners[0]];
  return dot(f.normal, d) > -tolerance * hypot(f.normal) * hypot(d);
}

//! The positions u, all in the plane of normal n, ordered by their angle about it from centre, and the angles [rad]
std::pair<std::vector<Index>, std::vector<Numeric>> by_angle(const std::vector<Vector3>& u,
                                                             const Vector3&              n,
                                                             const Vector3&              centre) {
  Vector3 e1       = u[0] - centre;
  e1               = e1 / hypot(e1);
  const Vector3 e2 = cross(n / hypot(n), e1);

  std::vector<Numeric> angle(u.size());
  for (Size i = 0; i < u.size(); i++) angle[i] = std::atan2(dot(u[i] - centre, e2), dot(u[i] - centre, e1));

  std::vector<Index> order(u.size());
  std::iota(order.begin(), order.end(), Index{0});
  stdr::sort(order, [&angle](Index a, Index b) { return angle[a] < angle[b]; });
  return {order, angle};
}
}  // namespace

irregular_spherical_grid_t::irregular_spherical_grid_t(std::vector<value_type> positions_)
    : positions(std::move(positions_)) {
  const Size n = positions.size();
  units.resize(n);
  for (Size i = 0; i < n; i++) units[i] = unit_vector(positions[i]);

  for (Size i = 0; i < n; i++) {
    for (Size j = i + 1; j < n; j++) {
      if (hypot(units[i] - units[j]) == 0.0)
        arts::user_error("The irregular positions {} and {} are the same: {} and {}", i, j, positions[i], positions[j]);
    }
  }

  if (n < 2) return;
  if (n == 2) {
    boundary = {{0, 1}};
    return;
  }

  // Positions in a plane through the centre are on one great circle: no triangles, a boundary along them from the
  // position after the widest gap
  Size    ib     = 1;
  Numeric widest = 0.0;
  for (Size i = 1; i < n; i++) {
    const Numeric w = hypot(cross(units[0], units[i]));
    if (w > widest) {
      widest = w;
      ib     = i;
    }
  }
  const Vector3 circle = cross(units[0], units[ib]);
  if (stdr::all_of(units, [&](const Vector3& u) { return std::abs(dot(circle, u)) <= tolerance * hypot(circle); })) {
    const auto [order, angle] = by_angle(units, circle, Vector3{0.0, 0.0, 0.0});
    Size    start             = 0;
    Numeric gap               = -1.0;
    for (Size i = 0; i < n; i++) {
      const Numeric g = angle[order[(i + 1) % n]] - angle[order[i]] + (i + 1 == n ? Constant::two_pi : 0.0);
      if (g > gap) {
        gap   = g;
        start = (i + 1) % n;
      }
    }
    for (Size i = 0; i + 1 < n; i++) boundary.push_back({order[(start + i) % n], order[(start + i + 1) % n]});
    return;
  }

  // The first tetrahedron of the hull: far apart positions, and the farthest from their plane
  const auto farthest = [&](const auto& distance) {
    Size    k    = 0;
    Numeric dmax = -1.0;
    for (Size i = 0; i < n; i++) {
      const Numeric d = distance(units[i]);
      if (d > dmax) {
        dmax = d;
        k    = i;
      }
    }
    return std::pair{k, dmax};
  };
  const Size i0 = 0;
  const Size i1 = farthest([&](const Vector3& u) { return hypot(u - units[i0]); }).first;
  const Size i2 = farthest([&](const Vector3& u) { return hypot(cross(u - units[i0], units[i1] - units[i0])); }).first;
  const Vector3 plane = cross(units[i1] - units[i0], units[i2] - units[i0]);
  const auto [i3, height] =
      farthest([&](const Vector3& u) { return std::abs(dot(plane, u - units[i0])) / hypot(plane); });

  // Positions in a plane that misses the centre are on one small circle: their polygon, triangulated as a fan
  if (height <= tolerance * hypot(units[i1] - units[i0])) {
    const Vector3 outward = dot(plane, units[i0]) > 0.0 ? plane : -1.0 * plane;
    Vector3       centre{0.0, 0.0, 0.0};
    for (const Vector3& u : units) centre = centre + u;
    centre           = centre / static_cast<Numeric>(n);
    const auto order = by_angle(units, outward, centre).first;
    for (Size i = 1; i + 1 < n; i++) {
      std::array<Index, 3> t{order[0], order[i], order[i + 1]};
      if (dot(cross(units[t[1]] - units[t[0]], units[t[2]] - units[t[0]]), outward) < 0.0) std::swap(t[1], t[2]);
      triangles.push_back(t);
    }
    for (Size i = 0; i < n; i++) {
      std::array<Index, 2> e{order[i], order[(i + 1) % n]};
      if (dot(cross(units[e[0]], units[e[1]]), centre) < 0.0) std::swap(e[0], e[1]);
      boundary.push_back(e);
    }
  } else {
    // The convex hull, grown a position at a time from the tetrahedron
    const Vector3          inside = (units[i0] + units[i1] + units[i2] + units[i3]) / 4.0;
    std::vector<hull_face> faces;
    for (const auto& [a, b, c] :
         std::array<std::array<Size, 3>, 4>{{{i0, i1, i2}, {i0, i1, i3}, {i0, i2, i3}, {i1, i2, i3}}}) {
      hull_face f = make_face(units, a, b, c);
      if (dot(f.normal, inside - units[a]) > 0.0) f = make_face(units, a, c, b);
      faces.push_back(f);
    }

    for (Size p = 0; p < n; p++) {
      if (p == i0 or p == i1 or p == i2 or p == i3) continue;

      std::vector<std::pair<Index, Index>> edges;
      std::vector<hull_face>               kept;
      for (const hull_face& f : faces) {
        if (sees(f, units, units[p])) {
          for (Size k = 0; k < 3; k++) edges.emplace_back(f.corners[k], f.corners[(k + 1) % 3]);
        } else {
          kept.push_back(f);
        }
      }
      if (edges.empty())
        arts::user_error("The irregular position {} at {} is inside the convex hull of the others", p, positions[p]);

      // The horizon: the edges of the replaced faces whose other face stays, each the base of a new face to p
      stdr::sort(edges);
      for (const auto& [a, b] : edges) {
        if (not stdr::binary_search(edges, std::pair{b, a}))
          kept.push_back(make_face(units, a, b, static_cast<Index>(p)));
      }
      faces = std::move(kept);
    }

    // The faces whose plane has the centre behind it are triangles of the positions; the others face the centre, or
    // have their corners on one great circle, as along the side of positions in rows along meridians.  The product
    // det [a, b, c] = normal . a is the distance of c from the plane of a, b and the centre times |a x b|, so the
    // corners are on one great circle when it is within the tolerance times the largest |a x b|.  The normal alone
    // does not tell: a face along a great circle is a sliver, its normal mostly rounding.
    std::vector<std::pair<Index, Index>> edges;
    for (const hull_face& f : faces) {
      const auto& [a, b, c] = f.corners;
      const Numeric span    = std::max(
          {hypot(cross(units[a], units[b])), hypot(cross(units[b], units[c])), hypot(cross(units[c], units[a]))});
      if (dot(f.normal, units[a]) > tolerance * span) {
        triangles.push_back(f.corners);
        for (Size k = 0; k < 3; k++) edges.emplace_back(f.corners[k], f.corners[(k + 1) % 3]);
      }
    }
    stdr::sort(edges);
    for (const auto& [a, b] : edges) {
      if (not stdr::binary_search(edges, std::pair{b, a})) boundary.push_back({a, b});
    }
  }

  edge_normals.reserve(triangles.size());
  for (const auto& [a, b, c] : triangles) {
    edge_normals.push_back({cross(units[a], units[b]), cross(units[b], units[c]), cross(units[c], units[a])});
  }
}

[[nodiscard]] Size irregular_spherical_grid_t::size() const { return positions.size(); }

const std::vector<Vector2>& irregular_spherical_grid_t::grid() const { return positions; }

const std::vector<std::array<Index, 3>>& irregular_spherical_grid_t::triangle_corners() const { return triangles; }

const std::vector<std::array<Index, 2>>& irregular_spherical_grid_t::boundary_edges() const { return boundary; }

std::vector<Numeric> irregular_spherical_grid_t::triangle_solid_angles() const {
  // tan(omega / 2) = det [a, b, c] / (1 + a . b + b . c + c . a) of the unit vectors of the corners, counterclockwise
  // seen from outside so the determinant is positive (Van Oosterom and Strackee, 1983)
  std::vector<Numeric> out;
  out.reserve(triangles.size());
  for (const auto& [a, b, c] : triangles) {
    const Vector3& A = units[a];
    const Vector3& B = units[b];
    const Vector3& C = units[c];
    out.push_back(2.0 * std::atan2(dot(A, cross(B, C)), 1.0 + dot(A, B) + dot(B, C) + dot(C, A)));
  }
  return out;
}

std::vector<Matrix33> irregular_spherical_grid_t::triangle_weight_integrals(Size points) const {
  if (points == 0) arts::user_error("The integrals over the triangles need at least one point along each side");

  // Gauss-Legendre points on [0, 1] along the sides s and t of the square, which goes to the barycentric coordinates
  // (s, t (1 - s), (1 - s) (1 - t)) of the plane triangle.  The area of the triangle there is 1 - s times that of the
  // square, and twice the area of the triangle times the distance of its plane from the centre is det [a, b, c]
  Vector x(points), w(points);
  Legendre::GaussLegendre(x, w);

  struct node {
    std::array<Numeric, 3> eta;
    Numeric                weight;
  };
  std::vector<node> nodes;
  nodes.reserve(points * points);
  for (Size i = 0; i < points; i++) {
    const Numeric s = 0.5 * (1.0 + x[i]);
    for (Size j = 0; j < points; j++) {
      const Numeric t = 0.5 * (1.0 + x[j]);
      nodes.push_back({.eta = {s, t * (1.0 - s), (1.0 - s) * (1.0 - t)}, .weight = 0.25 * w[i] * w[j] * (1.0 - s)});
    }
  }

  std::vector<Matrix33> out(triangles.size());
  for (Size k = 0; k < triangles.size(); k++) {
    const auto& [a, b, c] = triangles[k];
    const Vector3& A      = units[a];
    const Vector3& B      = units[b];
    const Vector3& C      = units[c];
    const Numeric  det    = dot(A, cross(B, C));
    for (const auto& [eta, weight] : nodes) {
      const Numeric r     = hypot(eta[0] * A + eta[1] * B + eta[2] * C);
      const Numeric omega = weight * det / (r * r * r);
      for (Size i = 0; i < 3; i++) {
        for (Size j = 0; j < 3; j++) out[k][i, j] += omega * eta[i] * eta[j];
      }
    }
  }
  return out;
}

Numeric irregular_spherical_grid_t::triangle_weight_integrals_error(Size points) const {
  const std::vector<Matrix33> coarse = triangle_weight_integrals(points);
  const std::vector<Matrix33> fine   = triangle_weight_integrals(points + 1);

  const auto largest = [](Numeric x, Numeric y) { return std::max(x, y); };
  return std::transform_reduce(
      coarse.begin(), coarse.end(), fine.begin(), 0.0, largest, [&largest](const Matrix33& c, const Matrix33& f) {
        return std::transform_reduce(
            c.data.begin(), c.data.end(), f.data.begin(), 0.0, largest, [](Numeric x, Numeric y) {
              return std::abs(x - y) / y;
            });
      });
}

void irregular_spherical_grid_t::weights(const value_type& a, distance_lag_t& ret) const {
  if (positions.empty()) arts::user_error("irregular_spherical_grid_t: empty state");

  // A position has all the weight at itself
  const auto only = [&ret](Size i) {
    ret.data = {1.0, 0.0, 0.0};
    ret.indx = {static_cast<Index>(i), static_cast<Index>(i), static_cast<Index>(i)};
  };
  if (positions.size() == 1) return only(0);
  for (Size i = 0; i < positions.size(); i++) {
    if (positions[i][0] == a[0] and positions[i][1] == a[1]) return only(i);
  }

  const Vector3 q = unit_vector(a);

  // In a triangle: the barycentric weights of q in the plane of its corners
  for (Size t = 0; t < triangles.size(); t++) {
    const auto& m = edge_normals[t];
    if (dot(m[0], q) < -tolerance * hypot(m[0]) or dot(m[1], q) < -tolerance * hypot(m[1]) or
        dot(m[2], q) < -tolerance * hypot(m[2]))
      continue;

    // q = wa A + wb B + wc C by Cramer's rule, with the determinant of the corners, which the normalization cancels
    const auto& [ia, ib, ic] = triangles[t];
    const Numeric wa         = dot(q, m[1]);
    const Numeric wb         = dot(q, m[2]);
    const Numeric wc         = dot(q, m[0]);
    const Numeric total      = wa + wb + wc;
    ret.data                 = {wa / total, wb / total, wc / total};
    ret.indx                 = {ia, ib, ic};
    return;
  }

  // Outside the triangles: the weights of the nearest point on the boundary, linear along its edge
  Numeric nearest = std::numeric_limits<Numeric>::infinity();
  for (const auto& [ia, ib] : boundary) {
    const Vector3& A = units[ia];
    const Vector3& B = units[ib];
    const Vector3  c = cross(A, B);
    const Numeric  m = hypot(c);

    // The point of the great circle of the edge nearest q, as a combination of the ends of the edge
    const Vector3 n  = c / m;
    const Vector3 qp = q - dot(q, n) * n;
    const Numeric ab = dot(A, B);
    const Numeric qa = dot(qp, A);
    const Numeric qb = dot(qp, B);
    const Numeric wa = (qa - ab * qb) / (1.0 - ab * ab);
    const Numeric wb = (qb - ab * qa) / (1.0 - ab * ab);

    if (wa >= 0.0 and wb >= 0.0 and wa + wb > 0.0) {
      const Numeric d = std::asin(std::min(1.0, std::abs(dot(q, n))));
      if (d < nearest) {
        nearest  = d;
        ret.data = {wa / (wa + wb), wb / (wa + wb), 0.0};
        ret.indx = {ia, ib, ia};
      }
    } else {
      for (const Index i : {ia, ib}) {
        const Numeric d = std::acos(std::clamp(dot(q, units[i]), -1.0, 1.0));
        if (d < nearest) {
          nearest = d;
          only(static_cast<Size>(i));
        }
      }
    }
  }
}

[[nodiscard]] distance_lag_t irregular_spherical_grid_t::weights(const value_type& a) const {
  distance_lag_t ret;
  weights(a, ret);
  return ret;
}

static_assert(lagrange_interp::lagrange_type<distance_lag_t>);

Numeric irregular_spherical_data_t::interp(const Vector2& a) const {
  return lagrange_interp::interp(data, std::get<0>(grids).weights(a));
}

void IrregularSphericalData2::check() const {
  if (data.shape() != std::array{static_cast<Index>(std::get<0>(grids).size())})
    arts::user_error("IrregularSphericalData2: bad shape");
}

void IrregularSphericalData3::check() const {
  if (data.shape() !=
      std::array{static_cast<Index>(std::get<0>(grids).size()), static_cast<Index>(std::get<1>(grids).size())})
    arts::user_error("IrregularSphericalData3: bad shape");
}

void IrregularSpectralSphericalData2::check() const {
  if (data.shape() !=
      std::array{static_cast<Index>(std::get<0>(grids).size()), static_cast<Index>(std::get<1>(grids).size())})
    arts::user_error("IrregularSpectralSphericalData2: bad shape");
}

void IrregularSpectralSphericalData3::check() const {
  if (data.shape() != std::array{static_cast<Index>(std::get<0>(grids).size()),
                                 static_cast<Index>(std::get<1>(grids).size()),
                                 static_cast<Index>(std::get<2>(grids).size())})
    arts::user_error("IrregularSpectralSphericalData3: bad shape");
}
}  // namespace geodesy

void xml_io_stream<IrregularSphericalGrid>::write(std::ostream&                 os,
                                                  const IrregularSphericalGrid& x,
                                                  bofstream*                    pbofs,
                                                  std::string_view              name) {
  xml_write_to_stream(os, x.grid(), pbofs, name);
}

void xml_io_stream<IrregularSphericalGrid>::read(std::istream& is, IrregularSphericalGrid& x, bifstream* pbifs) {
  std::vector<Vector2> positions;
  xml_read_from_stream(is, positions, pbifs);
  x = IrregularSphericalGrid{std::move(positions)};
}

void xml_io_stream<IrregularSphericalData2>::write(std::ostream&                  os,
                                                   const IrregularSphericalData2& x,
                                                   bofstream*                     pbofs,
                                                   std::string_view               name) {
  XMLTag tag(type_name, "name", name);
  tag.write_to_stream(os);

  xml_write_to_stream(os, x.data, pbofs, "data");
  xml_write_to_stream(os, x.grids, pbofs, "grids");
  xml_write_to_stream(os, x.data_name, pbofs, "data_name");

  tag.write_to_end_stream(os);
}

void xml_io_stream<IrregularSphericalData2>::read(std::istream& is, IrregularSphericalData2& x, bifstream* pbifs) {
  XMLTag tag;
  tag.read_from_stream(is);
  tag.check_name(type_name);

  xml_read_from_stream(is, x.data, pbifs);
  xml_read_from_stream(is, x.grids, pbifs);
  xml_read_from_stream(is, x.data_name, pbifs);

  tag.read_from_stream(is);
  tag.check_end_name(type_name);

  x.check();
}

void xml_io_stream<IrregularSphericalData3>::write(std::ostream&                  os,
                                                   const IrregularSphericalData3& x,
                                                   bofstream*                     pbofs,
                                                   std::string_view               name) {
  XMLTag tag(type_name, "name", name);
  tag.write_to_stream(os);

  xml_write_to_stream(os, x.data, pbofs, "data");
  xml_write_to_stream(os, x.grids, pbofs, "grids");
  xml_write_to_stream(os, x.data_name, pbofs, "data_name");

  tag.write_to_end_stream(os);
}

void xml_io_stream<IrregularSphericalData3>::read(std::istream& is, IrregularSphericalData3& x, bifstream* pbifs) {
  XMLTag tag;
  tag.read_from_stream(is);
  tag.check_name(type_name);

  xml_read_from_stream(is, x.data, pbifs);
  xml_read_from_stream(is, x.grids, pbifs);
  xml_read_from_stream(is, x.data_name, pbifs);

  tag.read_from_stream(is);
  tag.check_end_name(type_name);

  x.check();
}

void xml_io_stream<IrregularSpectralSphericalData2>::write(std::ostream&                          os,
                                                           const IrregularSpectralSphericalData2& x,
                                                           bofstream*                             pbofs,
                                                           std::string_view                       name) {
  XMLTag tag(type_name, "name", name);
  tag.write_to_stream(os);

  xml_write_to_stream(os, x.data, pbofs, "data");
  xml_write_to_stream(os, x.grids, pbofs, "grids");
  xml_write_to_stream(os, x.data_name, pbofs, "data_name");

  tag.write_to_end_stream(os);
}

void xml_io_stream<IrregularSpectralSphericalData2>::read(std::istream&                    is,
                                                          IrregularSpectralSphericalData2& x,
                                                          bifstream*                       pbifs) {
  XMLTag tag;
  tag.read_from_stream(is);
  tag.check_name(type_name);

  xml_read_from_stream(is, x.data, pbifs);
  xml_read_from_stream(is, x.grids, pbifs);
  xml_read_from_stream(is, x.data_name, pbifs);

  tag.read_from_stream(is);
  tag.check_end_name(type_name);

  x.check();
}

void xml_io_stream<IrregularSpectralSphericalData3>::write(std::ostream&                          os,
                                                           const IrregularSpectralSphericalData3& x,
                                                           bofstream*                             pbofs,
                                                           std::string_view                       name) {
  XMLTag tag(type_name, "name", name);
  tag.write_to_stream(os);

  xml_write_to_stream(os, x.data, pbofs, "data");
  xml_write_to_stream(os, x.grids, pbofs, "grids");
  xml_write_to_stream(os, x.data_name, pbofs, "data_name");

  tag.write_to_end_stream(os);
}

void xml_io_stream<IrregularSpectralSphericalData3>::read(std::istream&                    is,
                                                          IrregularSpectralSphericalData3& x,
                                                          bifstream*                       pbifs) {
  XMLTag tag;
  tag.read_from_stream(is);
  tag.check_name(type_name);

  xml_read_from_stream(is, x.data, pbifs);
  xml_read_from_stream(is, x.grids, pbifs);
  xml_read_from_stream(is, x.data_name, pbifs);

  tag.read_from_stream(is);
  tag.check_end_name(type_name);

  x.check();
}
