#pragma once

#include <matpack.h>

namespace geodesy {
//! The interpolation weights of the corners of the triangle of an irregular grid at a position, a Lagrange lag of fixed size
struct distance_lag_t {
  static constexpr bool runtime = false;

  std::array<Numeric, 3> data{};
  std::array<Index, 3>   indx{};

  [[nodiscard]] static constexpr Index size() { return 3; }
};

/** Positions [lat, lon] [deg] on the sphere, interpolated linearly in the triangles of their Delaunay triangulation
 *
 * The triangulation is the convex hull of the positions as unit vectors, made
 * once when the positions are given.  Positions that cover less than a
 * hemisphere leave a boundary: the edges of the hull's faces that face the
 * centre of the sphere, which are not triangles of the positions.  Positions
 * on one great circle have no triangles, only the boundary along them.
 */
class irregular_spherical_grid_t {
  std::vector<Vector2>              positions{};
  std::vector<std::array<Index, 3>> triangles{};
  std::vector<std::array<Index, 2>> boundary{};

  //! The positions as unit vectors, and the normals of the great circles of the edges of each triangle
  std::vector<Vector3>                units{};
  std::vector<std::array<Vector3, 3>> edge_normals{};

 public:
  using value_type = Vector2;

  irregular_spherical_grid_t() = default;

  //! The positions [lat, lon] [deg], all distinct, and their triangulation
  irregular_spherical_grid_t(std::vector<value_type> positions);

  [[nodiscard]] Size                        size() const;
  [[nodiscard]] const std::vector<Vector2>& grid() const;

  //! The triangles, as indices of their corners, counterclockwise seen from outside the sphere
  [[nodiscard]] const std::vector<std::array<Index, 3>>& triangle_corners() const;

  //! The edges of the boundary of the triangles, as indices of their ends
  [[nodiscard]] const std::vector<std::array<Index, 2>>& boundary_edges() const;

  //! The solid angle [sr] of each triangle, that of the spherical triangle of its corners
  [[nodiscard]] std::vector<Numeric> triangle_solid_angles() const;

  /** The integrals [sr] over each triangle of the products of the interpolation weights of its corners
   *
   * Element [i, j] of a triangle is the integral of the product of the interpolation weights of its corners i and j,
   * see weights, over the part of the sphere that the triangle covers.  The integral is taken over the plane of the
   * triangle, where the weights are barycentric and an area dA at p covers the solid angle h dA / |p|^3, h the distance
   * of the plane from the centre of the sphere.  The plane triangle is the image of a square that is collapsed at one
   * corner, integrated by points Gauss-Legendre points along each of its sides, so at points * points points.  The
   * sum of the elements of a triangle tends to its solid angle, see triangle_solid_angles, with more points.  See
   * triangle_weight_integrals_error for the error of a number of points.
   */
  [[nodiscard]] std::vector<Matrix33> triangle_weight_integrals(Size points) const;

  /** The relative error of triangle_weight_integrals with points, estimated by one more point along each side
   *
   * It is the largest relative change of any integral of any triangle from points to points + 1.  The integrals
   * converge fast, so those with points + 1 are much closer to the true ones, and this is close to the error with
   * points.  Larger triangles need more points.
   */
  [[nodiscard]] Numeric triangle_weight_integrals_error(Size points) const;

  /** The interpolation weights of the positions at a [lat, lon] [deg]
   *
   * In a triangle, its barycentric weights at a, of the point where the
   * line from the centre of the sphere through a crosses the triangle's
   * plane, so the interpolation is linear in it and exact at its corners.
   * Outside the triangles, those of the nearest point on the boundary, linear
   * along its edge, so the interpolation is continuous.  One position has all
   * the weight.  All other positions have zero weight, so each position
   * reaches only its neighbouring triangles.
   */
  void                         weights(const value_type& a, distance_lag_t& ret) const;
  [[nodiscard]] distance_lag_t weights(const value_type& a) const;
};

struct irregular_spherical_data_t {
  Vector                                           data;
  std::tuple<irregular_spherical_grid_t>           grids;
  String                                           data_name;
  static constexpr std::array<std::string_view, 1> grid_names{"latlon"};

  void                  check() const;
  [[nodiscard]] Numeric interp(const Vector2& a) const;
};

struct irregular_spherical_altitude_data_t {
  Matrix                                                data;
  std::tuple<AscendingGrid, irregular_spherical_grid_t> grids;
  String                                                data_name;
  static constexpr std::array<std::string_view, 2>      grid_names{"altitude", "latlon"};

  void check() const;
};

struct irregular_spherical_spectral_data_t {
  Matrix                                           data;
  std::tuple<FreqGrid, irregular_spherical_grid_t> grids;
  String                                           data_name;
  static constexpr std::array<std::string_view, 2> grid_names{"frequency", "latlon"};

  void check() const;
};

struct irregular_spherical_spectral_altitude_data_t {
  Tensor3                                                         data;
  std::tuple<FreqGrid, AscendingGrid, irregular_spherical_grid_t> grids;
  String                                                          data_name;
  static constexpr std::array<std::string_view, 3>                grid_names{"frequency", "altitude", "latlon"};

  void check() const;
};
}  // namespace geodesy

using IrregularSphericalGrid = geodesy::irregular_spherical_grid_t;

using IrregularSphericalData2 = geodesy::irregular_spherical_data_t;
using IrregularSphericalData3 = geodesy::irregular_spherical_altitude_data_t;

using IrregularSpectralSphericalData2 = geodesy::irregular_spherical_spectral_data_t;
using IrregularSpectralSphericalData3 = geodesy::irregular_spherical_spectral_altitude_data_t;

template <> struct std::formatter<geodesy::distance_lag_t> {
  format_tags tags;

  [[nodiscard]] constexpr auto& inner_fmt() { return *this; }
  [[nodiscard]] constexpr auto& inner_fmt() const { return *this; }

  constexpr std::format_parse_context::iterator parse(std::format_parse_context& ctx) {
    return parse_format_tags(tags, ctx);
  }

  template <class FmtContext> FmtContext::iterator format(const geodesy::distance_lag_t& v, FmtContext& ctx) const {
    return tags.format(ctx, v.data, tags.sep(), v.indx);
  }
};

template <> struct std::formatter<IrregularSphericalGrid> {
  std::formatter<std::vector<Vector2>> tags;

  [[nodiscard]] constexpr auto& inner_fmt() { return tags; }
  [[nodiscard]] constexpr auto& inner_fmt() const { return tags; }

  constexpr std::format_parse_context::iterator parse(std::format_parse_context& ctx) { return tags.parse(ctx); }

  template <class FmtContext> FmtContext::iterator format(const IrregularSphericalGrid& v, FmtContext& ctx) const {
    return tags.format(v.grid(), ctx);
  }
};

template <> struct std::formatter<IrregularSphericalData2> {
  format_tags tags;

  [[nodiscard]] constexpr auto& inner_fmt() { return *this; }
  [[nodiscard]] constexpr auto& inner_fmt() const { return *this; }

  constexpr std::format_parse_context::iterator parse(std::format_parse_context& ctx) {
    return parse_format_tags(tags, ctx);
  }

  template <class FmtContext> FmtContext::iterator format(const IrregularSphericalData2& v, FmtContext& ctx) const {
    return tags.format(ctx, v.data, tags.sep(), v.grids, tags.sep(), v.data_name);
  }
};

template <> struct std::formatter<IrregularSphericalData3> {
  format_tags tags;

  [[nodiscard]] constexpr auto& inner_fmt() { return *this; }
  [[nodiscard]] constexpr auto& inner_fmt() const { return *this; }

  constexpr std::format_parse_context::iterator parse(std::format_parse_context& ctx) {
    return parse_format_tags(tags, ctx);
  }

  template <class FmtContext> FmtContext::iterator format(const IrregularSphericalData3& v, FmtContext& ctx) const {
    return tags.format(ctx, v.data, tags.sep(), v.grids, tags.sep(), v.data_name);
  }
};

template <> struct std::formatter<IrregularSpectralSphericalData2> {
  format_tags tags;

  [[nodiscard]] constexpr auto& inner_fmt() { return *this; }
  [[nodiscard]] constexpr auto& inner_fmt() const { return *this; }

  constexpr std::format_parse_context::iterator parse(std::format_parse_context& ctx) {
    return parse_format_tags(tags, ctx);
  }

  template <class FmtContext>
  FmtContext::iterator format(const IrregularSpectralSphericalData2& v, FmtContext& ctx) const {
    return tags.format(ctx, v.data, tags.sep(), v.grids, tags.sep(), v.data_name);
  }
};

template <> struct std::formatter<IrregularSpectralSphericalData3> {
  format_tags tags;

  [[nodiscard]] constexpr auto& inner_fmt() { return *this; }
  [[nodiscard]] constexpr auto& inner_fmt() const { return *this; }

  constexpr std::format_parse_context::iterator parse(std::format_parse_context& ctx) {
    return parse_format_tags(tags, ctx);
  }

  template <class FmtContext>
  FmtContext::iterator format(const IrregularSpectralSphericalData3& v, FmtContext& ctx) const {
    return tags.format(ctx, v.data, tags.sep(), v.grids, tags.sep(), v.data_name);
  }
};

template <> struct xml_io_stream<IrregularSphericalGrid> {
  constexpr static std::string_view type_name = "IrregularSphericalGrid"sv;

  static void write(std::ostream&                 os,
                    const IrregularSphericalGrid& x,
                    bofstream*                    pbofs = nullptr,
                    std::string_view              name  = ""sv);

  static void read(std::istream& is, IrregularSphericalGrid& x, bifstream* pbifs = nullptr);
};

template <> struct xml_io_stream<IrregularSphericalData2> {
  constexpr static std::string_view type_name = "IrregularSphericalData2"sv;

  static void write(std::ostream&                  os,
                    const IrregularSphericalData2& x,
                    bofstream*                     pbofs = nullptr,
                    std::string_view               name  = ""sv);

  static void read(std::istream& is, IrregularSphericalData2& x, bifstream* pbifs = nullptr);
};

template <> struct xml_io_stream<IrregularSphericalData3> {
  constexpr static std::string_view type_name = "IrregularSphericalData3"sv;

  static void write(std::ostream&                  os,
                    const IrregularSphericalData3& x,
                    bofstream*                     pbofs = nullptr,
                    std::string_view               name  = ""sv);

  static void read(std::istream& is, IrregularSphericalData3& x, bifstream* pbifs = nullptr);
};

template <> struct xml_io_stream<IrregularSpectralSphericalData2> {
  constexpr static std::string_view type_name = "IrregularSpectralSphericalData2"sv;

  static void write(std::ostream&                          os,
                    const IrregularSpectralSphericalData2& x,
                    bofstream*                             pbofs = nullptr,
                    std::string_view                       name  = ""sv);

  static void read(std::istream& is, IrregularSpectralSphericalData2& x, bifstream* pbifs = nullptr);
};

template <> struct xml_io_stream<IrregularSpectralSphericalData3> {
  constexpr static std::string_view type_name = "IrregularSpectralSphericalData3"sv;

  static void write(std::ostream&                          os,
                    const IrregularSpectralSphericalData3& x,
                    bofstream*                             pbofs = nullptr,
                    std::string_view                       name  = ""sv);

  static void read(std::istream& is, IrregularSpectralSphericalData3& x, bifstream* pbifs = nullptr);
};
