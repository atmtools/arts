#include "surf_field.h"

#include <arts_constexpr_math.h>
#include <arts_conversions.h>
#include <debug.h>
#include <enumsSurfaceKey.h>
#include <field_concepts.h>
#include <lagrange_interp.h>
#include <mystring.h>

#include <cmath>
#include <exception>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string_view>
#include <utility>
#include <variant>

Surf::Point::Point()                                   = default;
Surf::Point::Point(const Point &)                      = default;
Surf::Point::Point(Point &&) noexcept                  = default;
Surf::Point &Surf::Point::operator=(const Point &)     = default;
Surf::Point &Surf::Point::operator=(Point &&) noexcept = default;
Surf::Data::Data()                                     = default;
Surf::Data::Data(const Data &)                         = default;
Surf::Data::Data(Data &&) noexcept                     = default;
Surf::Data &Surf::Data::operator=(const Data &)        = default;
Surf::Data &Surf::Data::operator=(Data &&) noexcept    = default;
Surf::Field::Field()                                   = default;
Surf::Field::Field(const Field &)                      = default;
Surf::Field::Field(Field &&) noexcept                  = default;
Surf::Field &Surf::Field::operator=(const Field &)     = default;
Surf::Field &Surf::Field::operator=(Field &&) noexcept = default;

Numeric &Surf::Point::operator[](SurfaceKey x) {
  switch (x) {
    case SurfaceKey::h: return elevation;
    case SurfaceKey::t: return temperature;
  }
  std::unreachable();
}

Numeric &Surf::Point::operator[](const SurfacePropertyTag &x) { return prop[x]; }

Numeric Surf::Point::operator[](SurfaceKey x) const {
  switch (x) {
    case SurfaceKey::h: return elevation;
    case SurfaceKey::t: return temperature;
  }
  std::unreachable();
}

Numeric Surf::Point::operator[](const SurfacePropertyTag &x) const { return prop.at(x); }

namespace {
Vector3 to_xyz(Vector2 ell, Vector3 pos) {
  using Conversion::cosd;
  using Conversion::sind;
  using Math::pow2;

  const auto [a, b]          = ell;
  const auto [alt, lat, lon] = pos;

  const Numeric e = std::sqrt(1 - pow2(b / a));
  const Numeric N = a / std::sqrt(1 - pow2(e * sind(lat)));

  return {(N + alt) * cosd(lon) * cosd(lat),
          pos[1] = (N + alt) * sind(lon) * cosd(lat),
          pos[2] = (N * (1 - pow2(e)) + alt) * sind(lat)};
}

Vector2 from_xyz_dxyz(Vector3 xyz, Vector3 dxyz) {
  using Conversion::acosd;
  using Conversion::asind;
  using Conversion::atan2d;
  using Conversion::cosd;
  using Conversion::sind;
  using std::hypot;

  const auto [x, y, z]    = xyz;
  const auto [dx, dy, dz] = dxyz;

  const Numeric r          = hypot(z, y, x);
  const Vector3 rll        = {r, asind(z / r), atan2d(y, x)};
  const auto [_, lat, lon] = rll;

  const auto norm = hypot(dz, dy, dx);

  const Numeric slat = sind(lat);
  const Numeric clat = cosd(lat);
  const Numeric slon = sind(lon);
  const Numeric clon = cosd(lon);

  const Numeric dr   = (clat * clon * dx + slat * dz + clat * slon * dy) / norm;
  const Numeric dlat = (-slat * clon * dx + clat * dz - slat * slon * dy) / (norm * r);
  const Numeric dlon = (-slon / clat * dx + clon / clat * dy) / norm / r;

  Vector2 los;
  los[0] = acosd(dr);
  los[1] = acosd(r * dlat / sind(los[0]));
  if (std::isnan(los[1])) {
    if (dlat >= 0) {
      los[1] = 0;
    } else {
      los[1] = 180;
    }
  } else if (dlon < 0) {
    los[1] = -los[1];
  }

  return los;
}

std::ostream &operator<<(std::ostream &os, const SurfaceKeyVal &key) {
  std::visit([&](auto &k) { os << k; }, key);
  return os;
}
}  // namespace

namespace Surf {
namespace {
String data_type_(const GeodeticField2 &) { return "GeodeticField2"; }
String data_type_(const IrregularSphericalData2 &) { return "IrregularSphericalData2"; }
String data_type_(const Numeric &) { return "Numeric"; }
String data_type_(const FunctionalData &) { return "FunctionalData"; }
}  // namespace

String Data::data_type() const {
  return std::visit([](const auto &x) { return data_type_(x); }, data);
}

[[nodiscard]] std::vector<SurfaceKeyVal> Point::keys() const {
  std::vector<SurfaceKeyVal> out;
  out.reserve(enumtyps::SurfaceKeyTypes.size());
  for (auto key : enumtyps::SurfaceKeyTypes) out.emplace_back(key);
  return out;
}

[[nodiscard]] Index Point::size() const { return nother(); }

Numeric &Point::operator[](const SurfaceKeyVal &x) {
  return std::visit([this](auto &key) -> Numeric & { return const_cast<Point *>(this)->operator[](key); }, x);
}

Numeric Point::operator[](const SurfaceKeyVal &x) const {
  return std::visit([this](auto &key) -> Numeric { return this->operator[](key); }, x);
}

namespace {
using latlags = std::variant<lagrange_interp::lag_t<0>, lagrange_interp::lag_t<1>>;
using lonlags = std::variant<lagrange_interp::lag_t<0, lagrange_interp::loncross>,
                             lagrange_interp::lag_t<1, lagrange_interp::loncross>>;

//! Linear interpolation, or constant on a grid of one point
latlags latlag(const LatGrid &xs, const Numeric x) {
  return xs.size() == 1 ? latlags{xs.lag<0, lagrange_interp::grid_identity>(x)}
                        : latlags{xs.lag<1, lagrange_interp::grid_identity>(x)};
}

lonlags lonlag(const LonGrid &xs, const Numeric x) {
  return xs.size() == 1 ? lonlags{xs.lag<0, lagrange_interp::loncross>(x)}
                        : lonlags{xs.lag<1, lagrange_interp::loncross>(x)};
}

//! The coordinate to interpolate at after extrapolating outside the grid, or nothing where the data is zero
std::optional<Numeric> extrapolate(const auto                &grid,
                                   const Numeric              x,
                                   InterpolationExtrapolation low,
                                   InterpolationExtrapolation upp,
                                   std::string_view           coordinate) {
  using enum InterpolationExtrapolation;

  if (grid.empty()) arts::user_error("Cannot interpolate on an empty {} grid of the surface field", coordinate);

  const bool below = x < grid.front();
  if (not below and x <= grid.back()) return x;

  switch (below ? low : upp) {
    case None:
      arts::user_error("The {} {} is outside the grid [{}, {}] of the surface field, which does not extrapolate there",
                       coordinate,
                       x,
                       grid.front(),
                       grid.back());
    case Zero:    return std::nullopt;
    case Nearest: return below ? grid.front() : grid.back();
    case Linear:  return x;
  }

  std::unreachable();
}

struct spatial_lags {
  latlags lat;
  lonlags lon;
};

/** The interpolation weights after extrapolating outside the grid, or nothing where the data is zero
 *
 * Both the value and the flat weights use these weights.  All coordinates are
 * extrapolated first, so that None throws even where another coordinate gives zero.
 */
std::optional<spatial_lags> spatial(const Data &d, const GeodeticField2 &field, const Numeric lat, const Numeric lon) {
  if (not field.ok())
    arts::user_error(
        "The surface field data shape {:B,} does not match its grid sizes {:B,}", field.data.shape(), field.shape());

  const auto a = extrapolate(field.grid<0>(), lat, d.lat_low, d.lat_upp, "latitude"sv);
  const auto b = extrapolate(field.grid<1>(), lon, d.lon_low, d.lon_upp, "longitude"sv);
  if (not a or not b) return std::nullopt;
  return spatial_lags{.lat = latlag(field.grid<0>(), *a), .lon = lonlag(field.grid<1>(), *b)};
}

Numeric numeric_interpolation(const Data &d, const GeodeticField2 &field, const Numeric lat, const Numeric lon) {
  const auto s = spatial(d, field, lat, lon);
  if (not s) return 0.0;
  return std::visit([&data = field.data](const auto &a, const auto &b) { return lagrange_interp::interp(data, a, b); },
                    s->lat,
                    s->lon);
}

//! The irregular grid has no edges, so the latitude and longitude extrapolations do not apply
Numeric numeric_interpolation(const Data &, const IrregularSphericalData2 &x, const Numeric lat, const Numeric lon) {
  x.check();
  return x.interp({lat, lon});
}

Numeric numeric_interpolation(const Data &, const FunctionalData &f, const Numeric lat, const Numeric lon) {
  return f(lat, lon);
}

constexpr Numeric numeric_interpolation(const Data &, const Numeric x, Numeric, Numeric) { return x; }

auto interpolation_function(Numeric lat, Numeric lon) {
  return [lat, lon](const Data &data) {
    return std::visit([&](const auto &x) { return numeric_interpolation(data, x, lat, lon); }, data.data);
  };
}
}  // namespace

Data &Field::operator[](const SurfaceKey &key) { return other[key]; }

Data &Field::operator[](const SurfacePropertyTag &key) { return props[key]; }

Data &Field::operator[](const KeyVal &key) {
  return std::visit([this](auto &k) -> Data & { return this->operator[](k); }, key);
}

const Data &Field::operator[](const SurfaceKey &key) const { return other.at(key); }

const Data &Field::operator[](const SurfacePropertyTag &key) const { return props.at(key); }

const Data &Field::operator[](const KeyVal &key) const {
  return std::visit([this](auto &k) -> const Data & { return this->operator[](k); }, key);
}

bool Field::contains(const SurfaceKey &key) const { return other.contains(key); }

bool Field::contains(const SurfacePropertyTag &key) const { return props.contains(key); }

bool Field::contains(const KeyVal &key) const {
  return std::visit([this](auto &k) -> bool { return this->contains(k); }, key);
}

Vector2 Field::normal(Numeric lat, Numeric lon, Numeric alt) const try {
  if (bad_ellipsoid()) arts::user_error("Ellipsoid must have positive axes: {:B,}", ellipsoid);

  constexpr Vector2 up{180, 0};

  if (not contains(SurfaceKey::h)) { return up; }

  const auto &z = other.at(SurfaceKey::h);

  if (std::holds_alternative<Numeric>(z.data)) { return up; }

  alt = std::isnan(alt) ? interpolation_function(lat, lon)(z) : alt;

  constexpr Numeric offset = 1e-3;
  const Numeric     lat1 = (lat + offset > 90) ? (lat - offset) : (lat + offset), lon1 = lon,
                    alt1 = interpolation_function(lat1, lon1)(z);
  const Numeric     lat2 = lat, lon2 = lon + offset, alt2 = interpolation_function(lat2, lon2)(z);

  const Vector3 xyz  = to_xyz(ellipsoid, {alt, lat, lon});
  const Vector3 xyz1 = to_xyz(ellipsoid, {alt1, lat1, lon1});
  const Vector3 xyz2 = to_xyz(ellipsoid, {alt2, lat2, lon2});
  const Vector3 r1{xyz1[0] - xyz[0], xyz1[1] - xyz[1], xyz1[2] - xyz[2]};
  const Vector3 r2{xyz2[0] - xyz[0], xyz2[1] - xyz[1], xyz2[2] - xyz[2]};

  const Vector3 dxyz{r1[1] * r2[2] - r1[2] * r2[1], r1[2] * r2[0] - r1[0] * r2[2], r1[0] * r2[1] - r1[1] * r2[0]};

  return from_xyz_dxyz(xyz, dxyz);
} catch (std::exception &e) {
  throw std::runtime_error(
      arts::format("Cannot find a normal to the surface at position {} {}\n{}", lat, lon, indent(e.what())));
}

Numeric Data::at(const Numeric lat, const Numeric lon) const { return interpolation_function(lat, lon)(*this); }

Size Field::nprops() const { return props.size(); }
Size Field::nother() const { return other.size(); }
Size Field::size() const { return nprops() + nother(); }

std::vector<Field::KeyVal> Field::keys() const {
  std::vector<KeyVal> out;
  out.reserve(size());
  for (const auto &kv : other) out.emplace_back(kv.first);
  for (const auto &kv : props) out.emplace_back(kv.first);
  return out;
}

Point Field::at(Numeric lat, Numeric lon) const {
  Point out;

  static_assert(
      sizeof(SurfaceField) == sizeof(std::unordered_map<SurfaceKey, Data>) * 2 + 2 * sizeof(Numeric),
      "The loops below must be over all keys, a size change of SurfaceField indicates that the number of keys have changed");
  out.prop.reserve(props.size());

  for (auto &[key, data] : other) out[key] = data.at(lat, lon);
  for (auto &[key, data] : props) out[key] = data.at(lat, lon);

  out.normal = normal(lat, lon);

  return out;
}

Numeric Field::single_value(const KeyVal &key, Numeric lat, Numeric lon) const {
  if (not contains(key)) arts::user_error("Surface field does not possess the key: {}", key);

  const auto interp = interpolation_function(lat, lon);

  return interp(this->operator[](key));
}

namespace {
constexpr std::pair<Numeric, Numeric> minmax(Numeric x) { return {x, x}; }

std::pair<Numeric, Numeric> minmax(const IrregularSphericalData2 &x) { return matpack::minmax(x.data); }

std::pair<Numeric, Numeric> minmax(const FunctionalData &) {
  arts::user_error("Cannot extract minmax from functional data");
  return {std::numeric_limits<Numeric>::lowest(), std::numeric_limits<Numeric>::max()};
}

std::pair<Numeric, Numeric> minmax(const GeodeticField2 &x) { return matpack::minmax(x.data); }
}  // namespace

std::pair<Numeric, Numeric> Field::minmax_single_value(const KeyVal &key) const {
  if (not contains(key)) arts::user_error("Surface field does not possess the key: {}", key);
  return std::visit([](auto &a) { return minmax(a); }, this->operator[](key).data);
}

bool Field::constant_value(const KeyVal &key) const {
  if (not contains(key)) arts::user_error("Surface field does not possess the key: {}", key);

  return std::holds_alternative<Numeric>(this->operator[](key).data);
}

namespace {
ConstVectorView flat_view_(const GeodeticField2 &x) { return x.data.view_as(x.data.size()); }
ConstVectorView flat_view_(const IrregularSphericalData2 &x) { return x.data; }
ConstVectorView flat_view_(const Numeric &x) { return ConstVectorView{x}; }
ConstVectorView flat_view_(const FunctionalData &) { return ConstVectorView{}; }

VectorView flat_view_(GeodeticField2 &x) { return x.data.view_as(x.data.size()); }
VectorView flat_view_(IrregularSphericalData2 &x) { return x.data; }
VectorView flat_view_(Numeric &x) { return VectorView{x}; }
VectorView flat_view_(FunctionalData &) { return VectorView{}; }
}  // namespace

[[nodiscard]] ConstVectorView Data::flat_view() const {
  return std::visit([](const auto &x) -> ConstVectorView { return flat_view_(x); }, data);
}

[[nodiscard]] VectorView Data::flat_view() {
  return std::visit([](auto &x) -> VectorView { return flat_view_(x); }, data);
}

namespace {
void flat_weight_(std::vector<std::pair<Index, Numeric>> &weights, const Data &, const Numeric &, Numeric, Numeric) {
  weights.emplace_back(0, 1.0);
}

void flat_weight_(std::vector<std::pair<Index, Numeric>> &weights,
                  const Data &,
                  const IrregularSphericalData2 &x,
                  const Numeric                  lat,
                  const Numeric                  lon) {
  x.check();
  const auto w = std::get<0>(x.grids).weights({lat, lon});
  weights.reserve(w.size());
  for (Index i = 0; i < w.size(); ++i) weights.emplace_back(w.indx[i], w.data[i]);
}

//! Functional data has no stored values
void flat_weight_(std::vector<std::pair<Index, Numeric>> &, const Data &, const FunctionalData &, Numeric, Numeric) {}

//! The weights of the value, see spatial()
void flat_weight_(std::vector<std::pair<Index, Numeric>> &weights,
                  const Data                             &d,
                  const GeodeticField2                   &field,
                  const Numeric                           lat,
                  const Numeric                           lon) {
  const auto s = spatial(d, field, lat, lon);
  if (not s) return;

  const Index nlon = field.grid<1>().size();
  std::visit(
      [&](const auto &a, const auto &b) {
        const auto w = lagrange_interp::interpweights(a, b);
        for (Index i = 0; i < a.size(); i++) {
          for (Index j = 0; j < b.size(); j++) weights.emplace_back(a.indx[i] * nlon + b.indx[j], w[i, j]);
        }
      },
      s->lat,
      s->lon);
}
}  // namespace

void Data::flat_weight(std::vector<std::pair<Index, Numeric>> &weights, const Numeric &lat, const Numeric &lon) const {
  weights.clear();
  std::visit([&](const auto &v) { flat_weight_(weights, *this, v, lat, lon); }, data);
}

namespace {
bool ok_(const GeodeticField2 &v) {
  return v.ok() and lagrange_interp::loncross::cycle(v.grid<1>().front()) == v.grid<1>().front() and
         lagrange_interp::loncross::cycle(v.grid<1>().back()) == v.grid<1>().back() and v.grid<0>().front() >= -90 and
         v.grid<0>().back() <= 90;
}

bool ok_(const IrregularSphericalData2 &v) {
  const auto &pos = std::get<0>(v.grids).grid();
  return v.data.size() == pos.size() and stdr::all_of(pos, [](const Vector2 &p) { return p[0] >= -90 and p[0] <= 90; });
}

constexpr bool ok_(const Numeric &) { return true; }

constexpr bool ok_(const FunctionalData &) { return true; }

//! Dimensions of one grid point, or without a grid, are always taken at their nearest value
void adjust_(Data &d, const GeodeticField2 &field) {
  if (field.grid<0>().size() == 1) d.lat_upp = d.lat_low = InterpolationExtrapolation::Nearest;
  if (field.grid<1>().size() == 1) d.lon_upp = d.lon_low = InterpolationExtrapolation::Nearest;
}

void adjust_(Data &d, const IrregularSphericalData2 &) {
  d.lat_upp = d.lat_low = d.lon_upp = d.lon_low = InterpolationExtrapolation::Nearest;
}

void adjust_(Data &d, const Numeric &) {
  d.lat_upp = d.lat_low = d.lon_upp = d.lon_low = InterpolationExtrapolation::Nearest;
}

void adjust_(Data &d, const FunctionalData &) {
  d.lat_upp = d.lat_low = d.lon_upp = d.lon_low = InterpolationExtrapolation::Nearest;
}
}  // namespace

bool Data::ok() const {
  return std::visit([](const auto &x) { return ok_(x); }, data);
}

void Data::adjust_interpolation_extrapolation() {
  std::visit([this](const auto &x) { adjust_(*this, x); }, data);
}

Data::Data(Numeric x) : data(x) { adjust_interpolation_extrapolation(); }

Data::Data(GeodeticField2 x) : data(std::move(x)) { adjust_interpolation_extrapolation(); }

Data::Data(IrregularSphericalData2 x) : data(std::move(x)) { adjust_interpolation_extrapolation(); }

Data::Data(FunctionalData x) : data(std::move(x)) { adjust_interpolation_extrapolation(); }

Data &Data::operator=(Numeric x) {
  data = x;
  adjust_interpolation_extrapolation();
  return *this;
}

Data &Data::operator=(GeodeticField2 x) {
  data = std::move(x);
  adjust_interpolation_extrapolation();
  return *this;
}

Data &Data::operator=(IrregularSphericalData2 x) {
  data = std::move(x);
  adjust_interpolation_extrapolation();
  return *this;
}

Data &Data::operator=(FunctionalData x) {
  data = std::move(x);
  adjust_interpolation_extrapolation();
  return *this;
}

[[nodiscard]] bool Field::bad_ellipsoid() const { return not(ellipsoid[1] > 0 and ellipsoid[0] >= ellipsoid[1]); }

bool Point::contains(const SurfaceKeyVal &k) const {
  return std::visit([this](auto &key) -> bool { return this->contains(key); }, k);
}
}  // namespace Surf

bool operator==(const SurfaceKeyVal &lhs, SurfaceKey rhs) {
  auto *val = std::get_if<SurfaceKey>(&lhs);

  return val ? (*val == rhs) : false;
}

bool operator==(SurfaceKey lhs, const SurfaceKeyVal &rhs) { return rhs == lhs; }

bool operator==(const SurfaceKeyVal &lhs, const SurfacePropertyTag &rhs) {
  auto *val = std::get_if<SurfacePropertyTag>(&lhs);

  return val ? (*val == rhs) : false;
}

bool operator==(const SurfacePropertyTag &lhs, const SurfaceKeyVal &rhs) { return rhs == lhs; }

static_assert(std::same_as<typename SurfaceField::KeyVal, SurfaceKeyVal>,
              "The order of arguments in the template of which Field inherits from is "
              "wrong.  KeyVal must be defined in the same way for this to work.");

static_assert(field<SurfaceField, SurfaceKeyVal, Numeric, Numeric>,
              "The surface field must satisfy the field concepts");
