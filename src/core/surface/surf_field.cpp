#include "surf_field.h"

#include <arts_constexpr_math.h>
#include <arts_conversions.h>
#include <debug.h>
#include <enumsSurfaceKey.h>
#include <field_concepts.h>
#include <field_interp.h>
#include <functional_list.h>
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

const GeodeticField2 &checked(const GeodeticField2 &field) {
  if (not field.ok())
    arts::user_error(
        "The surface field data shape {:B,} does not match its grid sizes {:B,}", field.data.shape(), field.shape());
  return field;
}

//! The points at which the data has values, with their coordinates extrapolated as the data wants them
const field_interp::points<2> &valid_points(const Data            &d,
                                            const GeodeticField2  &field,
                                            const ConstVectorView &lat,
                                            const ConstVectorView &lon) {
  return field_interp::valid_points<2>(lat.size(), [&](Size i) -> std::optional<Vector2> {
    // All coordinates are extrapolated first, so that None throws even where another coordinate gives zero
    const auto a = extrapolate(field.grid<0>(), lat[i], d.lat_low, d.lat_upp, "latitude"sv);
    const auto b = extrapolate(field.grid<1>(), lon[i], d.lon_low, d.lon_upp, "longitude"sv);
    if (not a or not b) return std::nullopt;
    return Vector2{*a, *b};
  });
}

//! The lags of the points on the grids of the data
auto lags(const GeodeticField2 &field, const field_interp::points<2> &p) {
  using namespace lagrange_interp;
  return std::tuple{field_interp::lags<grid_identity, 1>(field.grid<0>(), p.coordinate(0)),
                    field_interp::lags<loncross, 2>(field.grid<1>(), p.coordinate(1))};
}

/** The values of the data at the points, value(i) that of point i
 *
 * The irregular grid has no edges, so the latitude and longitude extrapolations do not apply to it.
 */
void values_(auto &&value, const Data &d, const GeodeticField2 &x, ConstVectorView lat, ConstVectorView lon) {
  const GeodeticField2 &field = checked(x);
  const auto           &p     = valid_points(d, field, lat, lon);

  VectorView v = field_interp::value_buffer(p.index.size());
  std::apply([&](const auto &...l) { field_interp::values(v, field.data, false, l...); }, lags(field, p));

  for (Size i = 0; i < lat.size(); i++) value(i) = 0.0;
  for (Size k = 0; k < p.index.size(); k++) value(p.index[k]) = v[k];
}

void values_(auto &&value, const Data &, const IrregularSphericalData2 &x, ConstVectorView lat, ConstVectorView lon) {
  x.check();
  for (Size i = 0; i < lat.size(); i++) value(i) = x.interp({lat[i], lon[i]});
}

//! Functional data is called once with all points
void values_(auto &&value, const Data &, const FunctionalData &f, ConstVectorView lat, ConstVectorView lon) {
  const Vector v = list_values(f(lat, lon), lat.size());
  for (Size i = 0; i < lat.size(); i++) value(i) = v[i];
}

void values_(auto &&value, const Data &, const Numeric x, ConstVectorView lat, ConstVectorView) {
  for (Size i = 0; i < lat.size(); i++) value(i) = x;
}

//! The value of the data at a point
Numeric value_at(const Data &data, const Numeric lat, const Numeric lon) {
  Numeric out{};
  std::visit(
      [&](const auto &x) {
        values_([&](Size) -> Numeric & { return out; }, data, x, ConstVectorView{lat}, ConstVectorView{lon});
      },
      data.data);
  return out;
}
}  // namespace

const ModelField *model_of(const Data &data) {
  const auto *f = std::get_if<FunctionalData>(&data.data);
  return f == nullptr ? nullptr : f->f.target<ModelField>();
}

namespace {
//! The values of the data of the key of the field at the points, into values, with the key in the error
void values_at(VectorView      values,
               const Field    &field,
               const Data     &data,
               ConstVectorView lat,
               ConstVectorView lon,
               const auto     &key) try {
  if (const ModelField *model = model_of(data)) {
    values = list_values(model->model(lat, lon, field, false).values, lat.size());
  } else {
    data.at(values, lat, lon);
  }
} catch (std::exception &e) {
  throw std::runtime_error(arts::format("Error while getting value for key {}: {}", key, e.what()));
}

//! The value of the data of the key of the field at a point, with the key in the error
Numeric value_at(const Field &field, const Data &data, const Numeric lat, const Numeric lon, const auto &key) try {
  if (const ModelField *model = model_of(data))
    return list_values(model->model(ConstVectorView{lat}, ConstVectorView{lon}, field, false).values, 1)[0];
  return value_at(data, lat, lon);
} catch (std::exception &e) {
  throw std::runtime_error(arts::format("Error while getting value for key {}: {}", key, e.what()));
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

namespace {
constexpr Vector2 up{180, 0};

//! The latitude and longitude of the two neighbours of a point that its normal is found from, north (south at the
//! north pole) and east of it
std::pair<Vector2, Vector2> normal_neighbours(const Numeric lat, const Numeric lon) {
  constexpr Numeric offset = 1e-3;
  return {Vector2{(lat + offset > 90) ? (lat - offset) : (lat + offset), lon}, Vector2{lat, lon + offset}};
}

//! The normal of the surface at a point at the altitude alt, with its two neighbours at the altitudes alt1 and alt2
Vector2 normal_from(const Vector2 &ellipsoid, Numeric lat, Numeric lon, Numeric alt, Numeric alt1, Numeric alt2) {
  const auto [n1, n2] = normal_neighbours(lat, lon);

  const Vector3 xyz  = to_xyz(ellipsoid, {alt, lat, lon});
  const Vector3 xyz1 = to_xyz(ellipsoid, {alt1, n1[0], n1[1]});
  const Vector3 xyz2 = to_xyz(ellipsoid, {alt2, n2[0], n2[1]});
  const Vector3 r1{xyz1[0] - xyz[0], xyz1[1] - xyz[1], xyz1[2] - xyz[2]};
  const Vector3 r2{xyz2[0] - xyz[0], xyz2[1] - xyz[1], xyz2[2] - xyz[2]};

  const Vector3 dxyz{r1[1] * r2[2] - r1[2] * r2[1], r1[2] * r2[0] - r1[0] * r2[2], r1[0] * r2[1] - r1[1] * r2[0]};

  return from_xyz_dxyz(xyz, dxyz);
}
}  // namespace

Vector2 Field::normal(Numeric lat, Numeric lon, Numeric alt) const try {
  if (bad_ellipsoid()) arts::user_error("Ellipsoid must have positive axes: {:B,}", ellipsoid);

  if (not contains(SurfaceKey::h)) { return up; }

  const auto &z = other.at(SurfaceKey::h);

  if (std::holds_alternative<Numeric>(z.data)) { return up; }

  alt = std::isnan(alt) ? value_at(*this, z, lat, lon, SurfaceKey::h) : alt;

  const auto [n1, n2] = normal_neighbours(lat, lon);
  return normal_from(ellipsoid,
                     lat,
                     lon,
                     alt,
                     value_at(*this, z, n1[0], n1[1], SurfaceKey::h),
                     value_at(*this, z, n2[0], n2[1], SurfaceKey::h));
} catch (std::exception &e) {
  throw std::runtime_error(
      arts::format("Cannot find a normal to the surface at position {} {}\n{}", lat, lon, indent(e.what())));
}

void Data::at(VectorView values, ConstVectorView lat, ConstVectorView lon) const {
  if (values.size() != lat.size() or lat.size() != lon.size())
    arts::user_error("Cannot compute {} values of the surface data at {} latitudes and {} longitudes",
                     values.size(),
                     lat.size(),
                     lon.size());

  std::visit([&](const auto &x) { values_([&](Size i) -> Numeric & { return values[i]; }, *this, x, lat, lon); }, data);
}

Numeric Data::at(const Numeric lat, const Numeric lon) const { return value_at(*this, lat, lon); }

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

Array<Point> Field::at(ConstVectorView lat, ConstVectorView lon) const {
  static_assert(
      sizeof(SurfaceField) == sizeof(std::unordered_map<SurfaceKey, Data>) * 2 + 2 * sizeof(Numeric),
      "The loops below must be over all keys, a size change of SurfaceField indicates that the number of keys have changed");

  Array<Point> out(lat.size());
  for (auto &point : out) point.prop.reserve(props.size());

  Vector values(lat.size());
  for (auto &[key, data] : other) {
    values_at(values, *this, data, lat, lon, key);
    for (Size i = 0; i < lat.size(); i++) out[i][key] = values[i];
  }
  for (auto &[key, data] : props) {
    values_at(values, *this, data, lat, lon, key);
    for (Size i = 0; i < lat.size(); i++) out[i][key] = values[i];
  }

  if (bad_ellipsoid()) arts::user_error("Ellipsoid must have positive axes: {:B,}", ellipsoid);

  // The normals, from the elevation at the points and at their two neighbours, as normal() finds them
  const auto h = other.find(SurfaceKey::h);
  if (h == other.end() or std::holds_alternative<Numeric>(h->second.data)) {
    for (auto &point : out) point.normal = up;
    return out;
  }

  const Size n = lat.size();
  Vector     lat1(n), lon1(n), lat2(n), lon2(n), alt1(n), alt2(n);
  for (Size i = 0; i < n; i++) {
    const auto [n1, n2] = normal_neighbours(lat[i], lon[i]);
    lat1[i]             = n1[0];
    lon1[i]             = n1[1];
    lat2[i]             = n2[0];
    lon2[i]             = n2[1];
  }
  values_at(alt1, *this, h->second, lat1, lon1, SurfaceKey::h);
  values_at(alt2, *this, h->second, lat2, lon2, SurfaceKey::h);

  for (Size i = 0; i < n; i++) {
    try {
      out[i].normal = normal_from(ellipsoid, lat[i], lon[i], out[i].elevation, alt1[i], alt2[i]);
    } catch (std::exception &e) {
      throw std::runtime_error(
          arts::format("Cannot find a normal to the surface at position {} {}\n{}", lat[i], lon[i], indent(e.what())));
    }
  }

  return out;
}

Point Field::at(Numeric lat, Numeric lon) const {
  return std::move(at(ConstVectorView{lat}, ConstVectorView{lon}).front());
}

Numeric Field::single_value(const KeyVal &key, Numeric lat, Numeric lon) const {
  if (not contains(key)) arts::user_error("Surface field does not possess the key: {}", key);

  return value_at(*this, this->operator[](key), lat, lon, key);
}

Numeric Field::single_value(KeyedFlatWeights &derivatives, const KeyVal &key, Numeric lat, Numeric lon) const try {
  if (not contains(key)) arts::user_error("Surface field does not possess the key: {}", key);

  const Data &data = this->operator[](key);

  if (const ModelField *model = model_of(data)) {
    ModelValues x = model->model(ConstVectorView{lat}, ConstVectorView{lon}, *this, true);
    if (x.derivatives.size() != 1)
      arts::user_error("The model gave the derivatives at {} points, but there is 1 point", x.derivatives.size());
    derivatives = std::move(x.derivatives.front());
    return list_values(std::move(x.values), 1)[0];
  }

  FlatWeights weights;
  data.flat_weight(weights, lat, lon);
  derivatives.clear();
  for (const auto &[j, w] : weights) derivatives.emplace_back(key, j, w);
  return value_at(data, lat, lon);
} catch (std::exception &e) {
  throw std::runtime_error(arts::format("Error while getting the derivatives of key {}: {}", key, e.what()));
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
//! The flat weights of the data at the points, weights(i) those of point i, see flat_weight
void weights_(auto &&weights, const Data &, const Numeric &, ConstVectorView lat, ConstVectorView) {
  for (Size i = 0; i < lat.size(); i++) weights(i).emplace_back(0, 1.0);
}

void weights_(
    auto &&weights, const Data &, const IrregularSphericalData2 &x, ConstVectorView lat, ConstVectorView lon) {
  x.check();
  for (Size i = 0; i < lat.size(); i++) {
    const auto   w   = std::get<0>(x.grids).weights({lat[i], lon[i]});
    FlatWeights &out = weights(i);
    for (Index j = 0; j < w.size(); ++j) {
      if (w.data[j] != 0.0) out.emplace_back(w.indx[j], w.data[j]);
    }
  }
}

//! Functional data has no stored values
void weights_(auto &&, const Data &, const FunctionalData &, ConstVectorView, ConstVectorView) {}

void weights_(auto &&weights, const Data &d, const GeodeticField2 &x, ConstVectorView lat, ConstVectorView lon) {
  const GeodeticField2 &field = checked(x);
  const auto           &p     = valid_points(d, field, lat, lon);

  const auto point = [&](Size k) -> FlatWeights & { return weights(p.index[k]); };
  std::apply([&](const auto &...l) { field_interp::weights<2>(point, field.data.shape(), l...); }, lags(field, p));
}
}  // namespace

void Data::flat_weight(std::vector<FlatWeights> &weights, ConstVectorView lat, ConstVectorView lon) const {
  weights.resize(lat.size());
  for (auto &w : weights) w.clear();
  std::visit([&](const auto &v) { weights_([&](Size i) -> FlatWeights & { return weights[i]; }, *this, v, lat, lon); },
             data);
}

void Data::flat_weight(FlatWeights &weights, const Numeric &lat, const Numeric &lon) const {
  weights.clear();
  std::visit(
      [&](const auto &v) {
        weights_([&](Size) -> FlatWeights & { return weights; }, *this, v, ConstVectorView{lat}, ConstVectorView{lon});
      },
      data);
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
