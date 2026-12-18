#include "subsurf_field.h"

#include <debug.h>
#include <enumsSubsurfaceKey.h>
#include <field_concepts.h>
#include <field_interp.h>
#include <functional_list.h>
#include <lagrange_interp.h>

#include <utility>

namespace Subsurface {
Point::Point()                             = default;
Point::Point(const Point &)                = default;
Point::Point(Point &&) noexcept            = default;
Point &Point::operator=(const Point &)     = default;
Point &Point::operator=(Point &&) noexcept = default;

Numeric Point::operator[](SubsurfaceKey x) const {
  switch (x) {
    case SubsurfaceKey::t:   return temperature;
    case SubsurfaceKey::rho: return density;
  }
  std::unreachable();
}

Numeric &Point::operator[](SubsurfaceKey x) {
  switch (x) {
    case SubsurfaceKey::t:   return temperature;
    case SubsurfaceKey::rho: return density;
  }
  std::unreachable();
}

Numeric Point::operator[](const SubsurfacePropertyTag &x) const { return props.at(x); }

Numeric &Point::operator[](const SubsurfacePropertyTag &x) { return props[x]; }

Numeric Point::operator[](const KeyVal &x) const {
  return std::visit([this](auto &key) { return this->operator[](key); }, x);
}

Numeric &Point::operator[](const KeyVal &x) {
  return std::visit([this](auto &key) -> Numeric & { return const_cast<Point *>(this)->operator[](key); }, x);
}

bool Point::contains(const KeyVal &x) const {
  return std::visit([this](auto &key) { return this->has(key); }, x);
}

Index Point::size() const {
  return nbasic();  // +...
}

Index Point::nbasic() const { return enumsize::SubsurfaceKeySize; }

std::vector<KeyVal> Point::keys() const {
  std::vector<KeyVal> out;
  out.reserve(size());
  for (auto &a : enumtyps::SubsurfaceKeyTypes) out.emplace_back(a);
  for (auto &a : props | stdv::keys) out.emplace_back(a);
  return out;
}

Data::Data()                            = default;
Data::Data(const Data &)                = default;
Data::Data(Data &&) noexcept            = default;
Data &Data::operator=(const Data &)     = default;
Data &Data::operator=(Data &&) noexcept = default;

namespace {
//! Dimensions of one grid point, or without a grid, are always taken at their nearest value
void adjust_(Data &d, const GeodeticField3 &field) {
  using enum InterpolationExtrapolation;
  if (field.grid<0>().size() == 1) d.alt_upp = d.alt_low = Nearest;
  if (field.grid<1>().size() == 1) d.lat_upp = d.lat_low = Nearest;
  if (field.grid<2>().size() == 1) d.lon_upp = d.lon_low = Nearest;
}

void adjust_(Data &d, const IrregularSphericalData3 &field) {
  using enum InterpolationExtrapolation;
  if (std::get<0>(field.grids).size() == 1) d.alt_upp = d.alt_low = Nearest;
  d.lat_upp = d.lat_low = d.lon_upp = d.lon_low = Nearest;
}

void adjust_(Data &d, const Numeric &) {
  using enum InterpolationExtrapolation;
  d.alt_upp = d.alt_low = d.lat_upp = d.lat_low = d.lon_upp = d.lon_low = Nearest;
}

void adjust_(Data &d, const FunctionalData &) {
  using enum InterpolationExtrapolation;
  d.alt_upp = d.alt_low = d.lat_upp = d.lat_low = d.lon_upp = d.lon_low = Nearest;
}
}  // namespace

void Data::adjust_interpolation_extrapolation() {
  std::visit([this](const auto &x) { adjust_(*this, x); }, data);
}

Data::Data(Numeric x) : data(x) { adjust_interpolation_extrapolation(); }

Data &Data::operator=(Numeric x) {
  data = x;
  adjust_interpolation_extrapolation();
  return *this;
}

Data::Data(GeodeticField3 x) : data(std::move(x)) { adjust_interpolation_extrapolation(); }

Data &Data::operator=(GeodeticField3 x) {
  data = std::move(x);
  adjust_interpolation_extrapolation();
  return *this;
}

Data::Data(IrregularSphericalData3 x) : data(std::move(x)) { adjust_interpolation_extrapolation(); }

Data &Data::operator=(IrregularSphericalData3 x) {
  data = std::move(x);
  adjust_interpolation_extrapolation();
  return *this;
}

Data::Data(FunctionalData x) : data(std::move(x)) { adjust_interpolation_extrapolation(); }

Data &Data::operator=(FunctionalData x) {
  data = std::move(x);
  adjust_interpolation_extrapolation();
  return *this;
}

namespace {
String data_type_(const GeodeticField3 &) { return "GeodeticField3"; }
String data_type_(const IrregularSphericalData3 &) { return "IrregularSphericalData3"; }
String data_type_(const Numeric &) { return "Numeric"; }
String data_type_(const FunctionalData &) { return "FunctionalData"; }
}  // namespace

String Data::data_type() const {
  return std::visit([](const auto &x) { return data_type_(x); }, data);
}

namespace interp {
namespace {
using altlag1 = lagrange_interp::lag_t<1>;
using altlag0 = lagrange_interp::lag_t<0>;

using altlags = std::variant<altlag0, altlag1>;

//! Linear interpolation, or constant on a grid of one point
altlags altlag(const AscendingGrid &xs, const Numeric x) {
  return xs.size() == 1 ? altlags{xs.lag<0, lagrange_interp::grid_identity>(x)}
                        : altlags{xs.lag<1, lagrange_interp::grid_identity>(x)};
}

struct Limits {
  Numeric alt_low{std::numeric_limits<Numeric>::lowest()};
  Numeric alt_upp{std::numeric_limits<Numeric>::max()};
  Numeric lat_low{std::numeric_limits<Numeric>::lowest()};
  Numeric lat_upp{std::numeric_limits<Numeric>::max()};
  Numeric lon_low{std::numeric_limits<Numeric>::lowest()};
  Numeric lon_upp{std::numeric_limits<Numeric>::max()};
};

Limits find_limits(const Numeric &) { return {}; }

Limits find_limits(const FunctionalData &) { return {}; }

Limits find_limits(const GeodeticField3 &gf3) {
  if (gf3.grid<0>().empty() or gf3.grid<1>().empty() or gf3.grid<2>().empty())
    arts::user_error("Cannot interpolate the subsurface field data with an empty grid, its grid sizes are {:B,}",
                     gf3.shape());

  return {.alt_low = gf3.grid<0>().front(),
          .alt_upp = gf3.grid<0>().back(),
          .lat_low = gf3.grid<1>().front(),
          .lat_upp = gf3.grid<1>().back(),
          .lon_low = gf3.grid<2>().front(),
          .lon_upp = gf3.grid<2>().back()};
}

//! The irregular grid has no edges in latitude and longitude
Limits find_limits(const IrregularSphericalData3 &x) {
  const auto &alt = std::get<0>(x.grids);
  if (alt.empty()) arts::user_error("Cannot interpolate the subsurface field data with an empty altitude grid");
  return {.alt_low = alt.front(), .alt_upp = alt.back()};
}

struct ComputeLimit {
  InterpolationExtrapolation type{InterpolationExtrapolation::Linear};
  Numeric                    alt, lat, lon;
};

constexpr InterpolationExtrapolation combine(InterpolationExtrapolation a, InterpolationExtrapolation b) {
  using enum InterpolationExtrapolation;
  switch (a) {
    case None: return None;
    case Zero: {
      switch (b) {
        case None:    return None;
        case Zero:    return Zero;
        case Nearest: return Zero;
        case Linear:  return Zero;
      }
      std::unreachable();
    }
    case Nearest: {
      switch (b) {
        case None:    return None;
        case Zero:    return Zero;
        case Nearest: return Nearest;
        case Linear:  return Nearest;
      }
      std::unreachable();
    }
    case Linear: return b;
  }

  std::unreachable();
}

constexpr InterpolationExtrapolation combine(InterpolationExtrapolation a,
                                             InterpolationExtrapolation b,
                                             InterpolationExtrapolation c) {
  return combine(combine(a, b), c);
}

void select(InterpolationExtrapolation  lowt,
            InterpolationExtrapolation  uppt,
            Numeric                     lowv,
            Numeric                     uppv,
            Numeric                     v,
            Numeric                    &outv,
            InterpolationExtrapolation &outt) {
  if (v < lowv) {
    outt = lowt;
    if (outt == InterpolationExtrapolation::Nearest) v = lowv;
  } else if (uppv < v) {
    outt = uppt;
    if (outt == InterpolationExtrapolation::Nearest) v = uppv;
  }

  outv = v;
}

ComputeLimit find_limit(const Data &data, const Limits &lim, Numeric alt, Numeric lat, Numeric lon) {
  ComputeLimit               out;
  InterpolationExtrapolation a{InterpolationExtrapolation::Linear}, b{InterpolationExtrapolation::Linear},
      c{InterpolationExtrapolation::Linear};

  select(data.alt_low, data.alt_upp, lim.alt_low, lim.alt_upp, alt, out.alt, a);
  select(data.lat_low, data.lat_upp, lim.lat_low, lim.lat_upp, lat, out.lat, b);
  select(data.lon_low, data.lon_upp, lim.lon_low, lim.lon_upp, lon, out.lon, c);
  out.type = combine(a, b, c);

  return out;
}

/** The position to interpolate at after extrapolating outside the grid, or nothing where the data is zero
 *
 * Both the value and the flat weights are taken at this position, so that the weights are those of the value.
 */
std::optional<Vector3> extrapolated(const Data &data, const Numeric alt, const Numeric lat, const Numeric lon) {
  const auto lim = find_limit(data, std::visit([](auto &d) { return find_limits(d); }, data.data), alt, lat, lon);

  if (lim.type == InterpolationExtrapolation::None)
    arts::user_error("Limit breached.  Position ({}, {}, {}) is out-of-bounds when no extrapolation is wanted",
                     lim.alt,
                     lim.lat,
                     lim.lon);

  if (lim.type == InterpolationExtrapolation::Zero) return std::nullopt;

  return Vector3{lim.alt, lim.lat, lim.lon};
}

const GeodeticField3 &checked(const GeodeticField3 &gf3) {
  if (not gf3.ok())
    arts::user_error(
        "The subsurface field data shape {:B,} does not match its grid sizes {:B,}", gf3.data.shape(), gf3.shape());
  return gf3;
}

const IrregularSphericalData3 &checked(const IrregularSphericalData3 &f) {
  f.check();
  return f;
}

//! The points at which the data has values, with their coordinates extrapolated as the data wants them
const field_interp::points<3> &valid_points(const Data            &d,
                                            const ConstVectorView &alt,
                                            const ConstVectorView &lat,
                                            const ConstVectorView &lon) {
  if (alt.size() != lat.size() or alt.size() != lon.size())
    arts::user_error("The coordinates of the points have different sizes: {} altitudes, {} latitudes, {} longitudes",
                     alt.size(),
                     lat.size(),
                     lon.size());
  return field_interp::valid_points<3>(alt.size(), [&](Size i) { return extrapolated(d, alt[i], lat[i], lon[i]); });
}

//! The lags of the points on the grids of the data
auto lags(const GeodeticField3 &gf3, const field_interp::points<3> &p) {
  using namespace lagrange_interp;
  return std::tuple{field_interp::lags<grid_identity, 0>(gf3.grid<0>(), p.coordinate(0)),
                    field_interp::lags<grid_identity, 1>(gf3.grid<1>(), p.coordinate(1)),
                    field_interp::lags<loncross, 2>(gf3.grid<2>(), p.coordinate(2))};
}

/** The values, value(i) = the value at point i, or the flat weights, weights(i) = those of point i, of the data at
 * the points
 */
void values_(auto                &&value,
             const Data           &d,
             const GeodeticField3 &x,
             ConstVectorView       alt,
             ConstVectorView       lat,
             ConstVectorView       lon) {
  const GeodeticField3 &gf3 = checked(x);
  const auto           &p   = valid_points(d, alt, lat, lon);

  VectorView v = field_interp::value_buffer(p.index.size());
  std::apply([&](const auto &...l) { field_interp::values(v, gf3.data, false, l...); }, lags(gf3, p));

  for (Size i = 0; i < alt.size(); i++) value(i) = 0.0;
  for (Size k = 0; k < p.index.size(); k++) value(p.index[k]) = v[k];
}

void values_(auto                         &&value,
             const Data                    &d,
             const IrregularSphericalData3 &x,
             ConstVectorView                alt,
             ConstVectorView                lat,
             ConstVectorView                lon) {
  const IrregularSphericalData3 &f = checked(x);
  const auto                    &p = valid_points(d, alt, lat, lon);

  for (Size i = 0; i < alt.size(); i++) value(i) = 0.0;
  for (Size k = 0; k < p.index.size(); k++) {
    const auto w      = std::get<1>(f.grids).weights({p.x[1][k], p.x[2][k]});
    value(p.index[k]) = std::visit([&](const auto &a) { return lagrange_interp::interp(f.data, a, w); },
                                   altlag(std::get<0>(f.grids), p.x[0][k]));
  }
}

//! A constant has no limits, so it is the same everywhere
void values_(auto &&value, const Data &, const Numeric num, ConstVectorView alt, ConstVectorView, ConstVectorView) {
  for (Size i = 0; i < alt.size(); i++) value(i) = num;
}

//! Functional data has no limits, so its coordinates are never extrapolated; it is called once with all points
void values_(auto &&value,
             const Data &,
             const FunctionalData &fd,
             ConstVectorView       alt,
             ConstVectorView       lat,
             ConstVectorView       lon) {
  const Vector v = list_values(fd(alt, lat, lon), alt.size());
  for (Size i = 0; i < alt.size(); i++) value(i) = v[i];
}

void weights_(auto                &&weights,
              const Data           &d,
              const GeodeticField3 &x,
              ConstVectorView       alt,
              ConstVectorView       lat,
              ConstVectorView       lon) {
  const GeodeticField3 &gf3 = checked(x);
  const auto           &p   = valid_points(d, alt, lat, lon);

  const auto point = [&](Size k) -> FlatWeights & { return weights(p.index[k]); };
  std::apply([&](const auto &...l) { field_interp::weights<3>(point, gf3.data.shape(), l...); }, lags(gf3, p));
}

void weights_(auto                         &&weights,
              const Data                    &d,
              const IrregularSphericalData3 &x,
              ConstVectorView                alt,
              ConstVectorView                lat,
              ConstVectorView                lon) {
  const IrregularSphericalData3 &f = checked(x);
  const auto                    &p = valid_points(d, alt, lat, lon);
  const Index                    n = static_cast<Index>(std::get<1>(f.grids).size());

  for (Size k = 0; k < p.index.size(); k++) {
    FlatWeights &w = weights(p.index[k]);
    const auto   h = std::get<1>(f.grids).weights({p.x[1][k], p.x[2][k]});
    std::visit(
        [&](const auto &a) {
          for (Index i = 0; i < a.size(); i++) {
            for (Index j = 0; j < h.size(); j++) {
              if (a.data[i] * h.data[j] != 0.0) w.emplace_back(a.indx[i] * n + h.indx[j], a.data[i] * h.data[j]);
            }
          }
        },
        altlag(std::get<0>(f.grids), p.x[0][k]));
  }
}

//! A constant has no limits, so it is the same everywhere; it is the same with and without log interpolation
void weights_(auto &&weights, const Data &, const Numeric, ConstVectorView alt, ConstVectorView, ConstVectorView) {
  for (Size i = 0; i < alt.size(); i++) weights(i).emplace_back(0, 1.0);
}

//! Functional data has no stored values
void weights_(auto &&, const Data &, const FunctionalData &, ConstVectorView, ConstVectorView, ConstVectorView) {}
}  // namespace
}  // namespace interp

void Data::at(VectorView values, ConstVectorView alt, ConstVectorView lat, ConstVectorView lon) const {
  if (values.size() != alt.size())
    arts::user_error("Cannot compute {} values of the subsurface data at {} points", values.size(), alt.size());

  std::visit(
      [&](const auto &d) { interp::values_([&](Size i) -> Numeric & { return values[i]; }, *this, d, alt, lat, lon); },
      data);
}

Numeric Data::at(const Numeric alt, const Numeric lat, const Numeric lon) const {
  Numeric value{};
  std::visit(
      [&](const auto &d) {
        interp::values_([&](Size) -> Numeric & { return value; },
                        *this,
                        d,
                        ConstVectorView{alt},
                        ConstVectorView{lat},
                        ConstVectorView{lon});
      },
      data);
  return value;
}

Numeric Data::at(const Vector3 pos) const { return at(pos[0], pos[1], pos[2]); }

namespace {
ConstVectorView flat_view_(const GeodeticField3 &x) { return x.data.view_as(x.data.size()); }
ConstVectorView flat_view_(const IrregularSphericalData3 &x) { return x.data.view_as(x.data.size()); }
ConstVectorView flat_view_(const Numeric &x) { return ConstVectorView{x}; }
ConstVectorView flat_view_(const FunctionalData &) { return ConstVectorView{}; }

VectorView flat_view_(GeodeticField3 &x) { return x.data.view_as(x.data.size()); }
VectorView flat_view_(IrregularSphericalData3 &x) { return x.data.view_as(x.data.size()); }
VectorView flat_view_(Numeric &x) { return VectorView{x}; }
VectorView flat_view_(FunctionalData &) { return VectorView{}; }
}  // namespace

ConstVectorView Data::flat_view() const {
  return std::visit([](const auto &x) -> ConstVectorView { return flat_view_(x); }, data);
}

VectorView Data::flat_view() {
  return std::visit([](auto &x) -> VectorView { return flat_view_(x); }, data);
}

void Data::flat_weight(std::vector<FlatWeights> &weights,
                       ConstVectorView           alt,
                       ConstVectorView           lat,
                       ConstVectorView           lon) const {
  weights.resize(alt.size());
  for (auto &w : weights) w.clear();
  std::visit(
      [&](const auto &d) {
        interp::weights_([&](Size i) -> FlatWeights & { return weights[i]; }, *this, d, alt, lat, lon);
      },
      data);
}

void Data::flat_weight(FlatWeights &weights, const Numeric alt, const Numeric lat, const Numeric lon) const {
  weights.clear();
  std::visit(
      [&](const auto &d) {
        interp::weights_([&](Size) -> FlatWeights & { return weights; },
                         *this,
                         d,
                         ConstVectorView{alt},
                         ConstVectorView{lat},
                         ConstVectorView{lon});
      },
      data);
}

void Data::flat_weight(FlatWeights &weights, const Vector3 pos) const { flat_weight(weights, pos[0], pos[1], pos[2]); }

namespace {
bool ok_(const GeodeticField3 &v) {
  return v.ok() and lagrange_interp::loncross::cycle(v.grid<2>().front()) == v.grid<2>().front() and
         lagrange_interp::loncross::cycle(v.grid<2>().back()) == v.grid<2>().back() and v.grid<1>().front() >= -90 and
         v.grid<1>().back() <= 90;
}

bool ok_(const IrregularSphericalData3 &v) {
  const auto &pos = std::get<1>(v.grids).grid();
  return v.data.shape() ==
             std::array{static_cast<Index>(std::get<0>(v.grids).size()), static_cast<Index>(pos.size())} and
         stdr::all_of(pos, [](const Vector2 &p) { return p[0] >= -90 and p[0] <= 90; });
}

constexpr bool ok_(const Numeric &) { return true; }

constexpr bool ok_(const FunctionalData &) { return true; }
}  // namespace

bool Data::ok() const {
  return std::visit([](const auto &x) { return ok_(x); }, data);
}

Field::Field()                             = default;
Field::Field(const Field &)                = default;
Field::Field(Field &&) noexcept            = default;
Field &Field::operator=(const Field &)     = default;
Field &Field::operator=(Field &&) noexcept = default;

Index Field::nbasic() const { return other.size(); }
Index Field::size() const { return nbasic(); }

[[nodiscard]] std::vector<KeyVal> Field::keys() const {
  std::vector<KeyVal> out;
  out.reserve(size());
  for (const auto &[key, _] : other) out.emplace_back(key);
  for (const auto &[key, _] : props) out.emplace_back(key);
  return out;
}

Data &Field::operator[](const SubsurfaceKey &key) { return other[key]; }

Data &Field::operator[](const SubsurfacePropertyTag &key) { return props[key]; }

Data &Field::operator[](const KeyVal &key) {
  return std::visit([this](auto &k) -> Data & { return this->operator[](k); }, key);
}

const Data &Field::operator[](const SubsurfaceKey &key) const { return other.at(key); }

const Data &Field::operator[](const SubsurfacePropertyTag &key) const { return props.at(key); }

const Data &Field::operator[](const KeyVal &key) const {
  return std::visit([this](auto &k) -> const Data & { return this->operator[](k); }, key);
}

bool Field::contains(const SubsurfaceKey &key) const { return other.contains(key); }

bool Field::contains(const SubsurfacePropertyTag &key) const { return props.contains(key); }

bool Field::contains(const KeyVal &key) const {
  return std::visit([this](auto &k) { return this->contains(k); }, key);
}

const ModelField *model_of(const Data &data) {
  const auto *f = std::get_if<FunctionalData>(&data.data);
  return f == nullptr ? nullptr : ternary::target<ModelField>(f->f);
}

namespace {
//! The values of the data of the key of the field at the points, into values, with the key in the error
void values_at(VectorView      values,
               const Field    &field,
               const Data     &data,
               ConstVectorView alt,
               ConstVectorView lat,
               ConstVectorView lon,
               const auto     &key) try {
  if (const ModelField *model = model_of(data)) {
    values = list_values(model->model(alt, lat, lon, field, false).values, alt.size());
  } else {
    data.at(values, alt, lat, lon);
  }
} catch (std::exception &e) {
  throw std::runtime_error(arts::format("Error while getting value for key {}: {}", key, e.what()));
}
}  // namespace

Array<Point> Field::at(ConstVectorView alt, ConstVectorView lat, ConstVectorView lon) const try {
  for (const Numeric a : alt) {
    if (a < bottom_depth)
      arts::user_error(
          "Cannot get values below the deepest point of the subsurface, "
          "which is at: {} m.\nYour depth is: {} m.",
          bottom_depth,
          a);
  }

  static_assert(
      sizeof(SubsurfaceField) == sizeof(std::unordered_map<SubsurfaceKey, Data>) * 2 + sizeof(Numeric),
      "The loops below must be over all keys, a size change of SubsurfaceField indicates that the number of keys have changed");

  Array<Point> out(alt.size());
  for (auto &point : out) point.props.reserve(props.size());

  Vector values(alt.size());
  for (auto &[key, data] : other) {
    values_at(values, *this, data, alt, lat, lon, key);
    for (Size i = 0; i < alt.size(); i++) out[i][key] = values[i];
  }
  for (auto &[key, data] : props) {
    values_at(values, *this, data, alt, lat, lon, key);
    for (Size i = 0; i < alt.size(); i++) out[i][key] = values[i];
  }

  return out;
}
ARTS_METHOD_ERROR_CATCH

Point Field::at(const Numeric alt, const Numeric lat, const Numeric lon) const {
  return std::move(at(ConstVectorView{alt}, ConstVectorView{lat}, ConstVectorView{lon}).front());
}

Point Field::at(const Vector3 pos) const { return at(pos[0], pos[1], pos[2]); }
}  // namespace Subsurface

std::string std::formatter<SubsurfacePoint>::to_string(const SubsurfacePoint &v) const {
  const std::string_view sep = tags.sep();

  std::string out = tags.vformat(
      R"("temperature": )"sv, v.temperature, sep, R"("density": )"sv, v.density, "\nproperties:\n"sv, v.props);

  return tags.bracket ? ("{" + out + "}") : out;
}

std::string std::formatter<SubsurfaceField>::to_string(const SubsurfaceField &v) const {
  std::string out;

  if (tags.short_str) {
    const std::string_view sep = " "sv;

    out = tags.vformat(R"("bottom_depth": )"sv,
                       v.bottom_depth,
                       sep,
                       R"("Other": )"sv,
                       v.other.size(),
                       sep,
                       R"("Prop": )"sv,
                       v.props.size());
  } else {
    const std::string_view sep = tags.sep();

    out = tags.vformat(R"("bottom_depth": )"sv, v.bottom_depth);

    if (not v.other.empty()) { out += tags.vformat(sep, R"("Other": )"sv, v.other); }

    if (not v.props.empty()) { out += tags.vformat(sep, R"("Prop": )"sv, v.props); }
  }

  return tags.bracket ? ("{" + out + "}") : out;
}

static_assert(field<SubsurfaceField, SubsurfaceKeyVal, Numeric, Numeric, Numeric>,
              "The subsurface field must satisfy the field concepts");
