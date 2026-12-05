#include "surf_spectral_field.h"

#include <debug.h>
#include <field_concepts.h>
#include <lagrange_interp.h>

#include <cmath>
#include <optional>
#include <string_view>
#include <utility>

namespace Surf {
SpectralData::SpectralData()                                    = default;
SpectralData::SpectralData(const SpectralData &)                = default;
SpectralData::SpectralData(SpectralData &&) noexcept            = default;
SpectralData &SpectralData::operator=(const SpectralData &)     = default;
SpectralData &SpectralData::operator=(SpectralData &&) noexcept = default;

namespace {
//! Dimensions of one grid point, or without a grid, are always taken at their nearest value
void adjust_(SpectralData &d, const SpectralGeodeticField3 &field) {
  using enum InterpolationExtrapolation;
  if (field.grid<0>().size() == 1) d.frq_upp = d.frq_low = Nearest;
  if (field.grid<1>().size() == 1) d.lat_upp = d.lat_low = Nearest;
  if (field.grid<2>().size() == 1) d.lon_upp = d.lon_low = Nearest;
}

void adjust_(SpectralData &d, const IrregularSpectralSphericalData2 &field) {
  using enum InterpolationExtrapolation;
  if (std::get<0>(field.grids).size() == 1) d.frq_upp = d.frq_low = Nearest;
  d.lat_upp = d.lat_low = d.lon_upp = d.lon_low = Nearest;
}

void adjust_(SpectralData &d, const Numeric &) {
  using enum InterpolationExtrapolation;
  d.frq_upp = d.frq_low = d.lat_upp = d.lat_low = d.lon_upp = d.lon_low = Nearest;
}

void adjust_(SpectralData &d, const SpectralFunctionalData &) {
  using enum InterpolationExtrapolation;
  d.frq_upp = d.frq_low = d.lat_upp = d.lat_low = d.lon_upp = d.lon_low = Nearest;
}
}  // namespace

void SpectralData::adjust_interpolation_extrapolation() {
  std::visit([this](const auto &x) { adjust_(*this, x); }, data);
}

SpectralData::SpectralData(Numeric x) : data(x) { adjust_interpolation_extrapolation(); }

SpectralData &SpectralData::operator=(Numeric x) {
  data = x;
  adjust_interpolation_extrapolation();
  return *this;
}

SpectralData::SpectralData(SpectralGeodeticField3 x) : data(std::move(x)) { adjust_interpolation_extrapolation(); }

SpectralData &SpectralData::operator=(SpectralGeodeticField3 x) {
  data = std::move(x);
  adjust_interpolation_extrapolation();
  return *this;
}

SpectralData::SpectralData(IrregularSpectralSphericalData2 x) : data(std::move(x)) {
  adjust_interpolation_extrapolation();
}

SpectralData &SpectralData::operator=(IrregularSpectralSphericalData2 x) {
  data = std::move(x);
  adjust_interpolation_extrapolation();
  return *this;
}

SpectralData::SpectralData(SpectralFunctionalData x) : data(std::move(x)) { adjust_interpolation_extrapolation(); }

SpectralData &SpectralData::operator=(SpectralFunctionalData x) {
  data = std::move(x);
  adjust_interpolation_extrapolation();
  return *this;
}

namespace {
String data_type_(const SpectralGeodeticField3 &) { return "SpectralGeodeticField3"; }
String data_type_(const IrregularSpectralSphericalData2 &) { return "IrregularSpectralSphericalData2"; }
String data_type_(const Numeric &) { return "Numeric"; }
String data_type_(const SpectralFunctionalData &) { return "SpectralFunctionalData"; }
}  // namespace

String SpectralData::data_type() const {
  return std::visit([](const auto &x) { return data_type_(x); }, data);
}

namespace {
using lagrange_interp::grid_identity;
using lagrange_interp::loncross;

//! Linear interpolation, or constant on a grid of one point
template <typename transform> using lags =
    std::variant<lagrange_interp::lag_t<0, transform>, lagrange_interp::lag_t<1, transform>>;

template <typename transform> lags<transform> lag(const auto &grid, Numeric x) {
  if (grid.size() == 1) return grid.template lag<0, transform>(x);
  return grid.template lag<1, transform>(x);
}

const SpectralGeodeticField3 &checked(const SpectralGeodeticField3 &field) {
  if (not field.ok())
    arts::user_error(
        "The surface spectral data shape {:B,} does not match its grid sizes {:B,}", field.data.shape(), field.shape());
  return field;
}

const IrregularSpectralSphericalData2 &checked(const IrregularSpectralSphericalData2 &field) {
  field.check();
  return field;
}

//! The coordinate to interpolate at after extrapolating outside the grid, or nothing where the data is zero
std::optional<Numeric> extrapolate(const auto                &grid,
                                   const Numeric              x,
                                   InterpolationExtrapolation low,
                                   InterpolationExtrapolation upp,
                                   std::string_view           coordinate) {
  using enum InterpolationExtrapolation;

  if (grid.empty()) arts::user_error("Cannot interpolate on an empty {} grid of the surface spectral data", coordinate);

  const bool below = x < grid.front();
  if (not below and x <= grid.back()) return x;

  switch (below ? low : upp) {
    case None:
      arts::user_error(
          "The {} {} is outside the grid [{}, {}] of the surface spectral data, which does not extrapolate there",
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

std::optional<lags<grid_identity>> frequency(const SpectralData &d, const FreqGrid &grid, const Numeric frq) {
  const auto f = extrapolate(grid, frq, d.frq_low, d.frq_upp, "frequency"sv);
  if (not f) return std::nullopt;
  return lag<grid_identity>(grid, *f);
}

struct spatial_lags {
  lags<grid_identity> lat;
  lags<loncross>      lon;
};

//! All coordinates are extrapolated first, so that None throws even where another coordinate gives zero
std::optional<spatial_lags> spatial(const SpectralData           &d,
                                    const SpectralGeodeticField3 &field,
                                    const Numeric                 lat,
                                    const Numeric                 lon) {
  const auto a = extrapolate(field.grid<1>(), lat, d.lat_low, d.lat_upp, "latitude"sv);
  const auto b = extrapolate(field.grid<2>(), lon, d.lon_low, d.lon_upp, "longitude"sv);
  if (not a or not b) return std::nullopt;
  return spatial_lags{.lat = lag<grid_identity>(field.grid<1>(), *a), .lon = lag<loncross>(field.grid<2>(), *b)};
}

//! The spatially interpolated data at the frequency index k
Numeric spatial_value(const SpectralGeodeticField3 &field, const Index k, const spatial_lags &s, const bool log) {
  return std::visit(
      [data = field.data[k], log](const auto &a, const auto &b) {
        return log ? lagrange_interp::interp<lagrange_interp::log_transform>(data, a, b)
                   : lagrange_interp::interp(data, a, b);
      },
      s.lat,
      s.lon);
}

//! The irregularly interpolated data at the frequency index k
Numeric spatial_value(const IrregularSpectralSphericalData2 &field,
                      const Index                            k,
                      const geodesy::distance_lag_t         &w,
                      const bool                             log) {
  const auto data = field.data[k];
  return log ? lagrange_interp::interp<lagrange_interp::log_transform>(data, w) : lagrange_interp::interp(data, w);
}

//! The frequency interpolation of the spatially interpolated data, value(k) at frequency index k
Numeric frequency_value(const lags<grid_identity> &f, const auto &value, const bool log) {
  return std::visit(
      [&value, log](const auto &l) {
        Numeric out = 0.0;
        for (Size j = 0; j < l.size(); j++) {
          // The term is its own expression, so that it is not contracted with the sum
          const Numeric term  = l.data[j] * (log ? std::log(value(l.indx[j])) : value(l.indx[j]));
          out                += term;
        }
        return log ? std::exp(out) : out;
      },
      f);
}

//! The derivative of the log-interpolated value v = exp(sum w ln x) by a stored x is w v / x
void log_scale(std::vector<std::pair<Index, Numeric>> &weights, const ConstVectorView x) {
  Numeric ln_v = 0.0;
  for (const auto &[j, w] : weights) ln_v += w * std::log(x[j]);
  const Numeric v = std::exp(ln_v);
  for (auto &[j, w] : weights) w *= v / x[j];
}

//! The number of stored values per frequency
Index spatial_size(const SpectralGeodeticField3 &field) {
  return static_cast<Index>(field.grid<1>().size() * field.grid<2>().size());
}
}  // namespace

Numeric SpectralData::at(const Numeric frq, const Numeric lat, const Numeric lon) const {
  return std::visit(
      [&]<typename T>(const T &x) -> Numeric {
        if constexpr (std::same_as<T, SpectralGeodeticField3>) {
          const SpectralGeodeticField3 &field = checked(x);
          const auto                    f     = frequency(*this, field.grid<0>(), frq);
          const auto                    s     = spatial(*this, field, lat, lon);
          if (not f or not s) return 0.0;
          return frequency_value(
              *f, [&](Index k) { return spatial_value(field, k, *s, log_interpolation); }, log_interpolation);
        } else if constexpr (std::same_as<T, IrregularSpectralSphericalData2>) {
          const IrregularSpectralSphericalData2 &field = checked(x);
          const auto                             f     = frequency(*this, std::get<0>(field.grids), frq);
          if (not f) return 0.0;
          const auto w = std::get<1>(field.grids).weights({lat, lon});
          return frequency_value(
              *f, [&](Index k) { return spatial_value(field, k, w, log_interpolation); }, log_interpolation);
        } else if constexpr (std::same_as<T, Numeric>) {
          return x;
        } else {
          static_assert(std::same_as<T, SpectralFunctionalData>, "Implement the new SpectralFieldData type");
          return x(frq, lat, lon);
        }
      },
      data);
}

Vector SpectralData::at(const AscendingGrid &freq_grid, const Numeric lat, const Numeric lon) const {
  Vector out(freq_grid.size());

  std::visit(
      [&]<typename T>(const T &x) {
        if constexpr (std::same_as<T, SpectralGeodeticField3>) {
          const SpectralGeodeticField3 &field = checked(x);
          const auto                    s     = spatial(*this, field, lat, lon);

          // The data at each of its frequencies, interpolated to the position once
          Vector values;
          if (s) {
            values.resize(field.grid<0>().size());
            for (Size k = 0; k < values.size(); k++) values[k] = spatial_value(field, k, *s, log_interpolation);
          }

          for (Size i = 0; i < freq_grid.size(); i++) {
            const auto f = frequency(*this, field.grid<0>(), freq_grid[i]);
            out[i] = (f and s) ? frequency_value(*f, [&values](Index k) { return values[k]; }, log_interpolation) : 0.0;
          }
        } else if constexpr (std::same_as<T, IrregularSpectralSphericalData2>) {
          const IrregularSpectralSphericalData2 &field = checked(x);
          const auto                             w     = std::get<1>(field.grids).weights({lat, lon});

          // The data at each of its frequencies, interpolated to the position once
          Vector values(std::get<0>(field.grids).size());
          for (Size k = 0; k < values.size(); k++) values[k] = spatial_value(field, k, w, log_interpolation);

          for (Size i = 0; i < freq_grid.size(); i++) {
            const auto f = frequency(*this, std::get<0>(field.grids), freq_grid[i]);
            out[i]       = f ? frequency_value(*f, [&values](Index k) { return values[k]; }, log_interpolation) : 0.0;
          }
        } else if constexpr (std::same_as<T, Numeric>) {
          out = x;
        } else {
          static_assert(std::same_as<T, SpectralFunctionalData>, "Implement the new SpectralFieldData type");
          for (Size i = 0; i < freq_grid.size(); i++) out[i] = x(freq_grid[i], lat, lon);
        }
      },
      data);

  return out;
}

void SpectralData::flat_weight(std::vector<std::pair<Index, Numeric>> &weights,
                               const Numeric                           frq,
                               const Numeric                           lat,
                               const Numeric                           lon) const {
  weights.clear();

  std::visit(
      [&]<typename T>(const T &x) {
        if constexpr (std::same_as<T, SpectralGeodeticField3>) {
          const SpectralGeodeticField3 &field = checked(x);
          const auto                    f     = frequency(*this, field.grid<0>(), frq);
          const auto                    s     = spatial(*this, field, lat, lon);
          if (not f or not s) return;

          const Index n    = spatial_size(field);
          const Index nlon = field.grid<2>().size();

          std::visit(
              [&](const auto &l, const auto &a, const auto &b) {
                const auto w = lagrange_interp::interpweights(a, b);
                for (Size m = 0; m < l.size(); m++) {
                  if (l.data[m] == 0.0) continue;
                  for (Size i = 0; i < a.size(); i++) {
                    for (Size j = 0; j < b.size(); j++) {
                      if (w[i, j] == 0.0) continue;
                      weights.emplace_back(l.indx[m] * n + a.indx[i] * nlon + b.indx[j], l.data[m] * w[i, j]);
                    }
                  }
                }
              },
              *f,
              s->lat,
              s->lon);

          if (log_interpolation) log_scale(weights, field.data.view_as(field.data.size()));
        } else if constexpr (std::same_as<T, IrregularSpectralSphericalData2>) {
          const IrregularSpectralSphericalData2 &field = checked(x);
          const auto                             f     = frequency(*this, std::get<0>(field.grids), frq);
          if (not f) return;

          const auto  w = std::get<1>(field.grids).weights({lat, lon});
          const Index n = static_cast<Index>(std::get<1>(field.grids).size());

          std::visit(
              [&](const auto &l) {
                for (Size m = 0; m < l.size(); m++) {
                  if (l.data[m] == 0.0) continue;
                  for (Index i = 0; i < w.size(); i++) {
                    if (w.data[i] == 0.0) continue;
                    weights.emplace_back(l.indx[m] * n + w.indx[i], l.data[m] * w.data[i]);
                  }
                }
              },
              *f);

          if (log_interpolation) log_scale(weights, field.data.view_as(field.data.size()));
        } else if constexpr (std::same_as<T, Numeric>) {
          weights.emplace_back(0, 1.0);
        } else {
          //! Functional data has no stored values
          static_assert(std::same_as<T, SpectralFunctionalData>, "Implement the new SpectralFieldData type");
        }
      },
      data);
}

namespace {
ConstVectorView flat_view_(const SpectralGeodeticField3 &x) { return x.data.view_as(x.data.size()); }
ConstVectorView flat_view_(const IrregularSpectralSphericalData2 &x) { return x.data.view_as(x.data.size()); }
ConstVectorView flat_view_(const Numeric &x) { return ConstVectorView{x}; }
ConstVectorView flat_view_(const SpectralFunctionalData &) { return ConstVectorView{}; }

VectorView flat_view_(SpectralGeodeticField3 &x) { return x.data.view_as(x.data.size()); }
VectorView flat_view_(IrregularSpectralSphericalData2 &x) { return x.data.view_as(x.data.size()); }
VectorView flat_view_(Numeric &x) { return VectorView{x}; }
VectorView flat_view_(SpectralFunctionalData &) { return VectorView{}; }

bool ok_(const SpectralGeodeticField3 &v) {
  return v.ok() and loncross::cycle(v.grid<2>().front()) == v.grid<2>().front() and
         loncross::cycle(v.grid<2>().back()) == v.grid<2>().back();
}

bool ok_(const IrregularSpectralSphericalData2 &v) {
  const auto &pos = std::get<1>(v.grids).grid();
  return v.data.shape() ==
             std::array{static_cast<Index>(std::get<0>(v.grids).size()), static_cast<Index>(pos.size())} and
         stdr::all_of(pos, [](const Vector2 &p) { return p[0] >= -90 and p[0] <= 90; });
}

constexpr bool ok_(const Numeric &) { return true; }

constexpr bool ok_(const SpectralFunctionalData &) { return true; }
}  // namespace

ConstVectorView SpectralData::flat_view() const {
  return std::visit([](const auto &x) -> ConstVectorView { return flat_view_(x); }, data);
}

VectorView SpectralData::flat_view() {
  return std::visit([](auto &x) -> VectorView { return flat_view_(x); }, data);
}

bool SpectralData::ok() const {
  return std::visit([](const auto &x) { return ok_(x); }, data);
}

Vector &SpectralPoint::operator[](const SurfaceSpectralPropertyTag &key) { return props[key]; }

const Vector &SpectralPoint::operator[](const SurfaceSpectralPropertyTag &key) const {
  const auto ptr = props.find(key);
  if (ptr == props.end()) arts::user_error("The spectral surface point has no {}", key);
  return ptr->second;
}

bool SpectralPoint::contains(const SurfaceSpectralPropertyTag &key) const { return props.contains(key); }

std::vector<SurfaceSpectralPropertyTag> SpectralPoint::keys() const {
  std::vector<SurfaceSpectralPropertyTag> out;
  out.reserve(props.size());
  for (const auto &key : props | stdv::keys) out.push_back(key);
  return out;
}

Size SpectralPoint::size() const { return props.size(); }

SpectralData &SpectralField::operator[](const SurfaceSpectralPropertyTag &key) { return props[key]; }

const SpectralData &SpectralField::operator[](const SurfaceSpectralPropertyTag &key) const {
  const auto ptr = props.find(key);
  if (ptr == props.end()) arts::user_error("The surface spectral field has no {}", key);
  return ptr->second;
}

bool SpectralField::contains(const SurfaceSpectralPropertyTag &key) const { return props.contains(key); }

std::vector<SurfaceSpectralPropertyTag> SpectralField::keys() const {
  std::vector<SurfaceSpectralPropertyTag> out;
  out.reserve(props.size());
  for (const auto &key : props | stdv::keys) out.push_back(key);
  return out;
}

Size SpectralField::size() const { return props.size(); }

SpectralPoint SpectralField::at(const AscendingGrid &freq_grid, const Numeric lat, const Numeric lon) const {
  SpectralPoint out;
  out.props.reserve(props.size());
  for (const auto &[key, data] : props) out.props[key] = data.at(freq_grid, lat, lon);
  return out;
}
}  // namespace Surf

static_assert(spectral_field<SurfaceSpectralField, SurfaceSpectralPropertyTag, Numeric, Numeric>,
              "The surface spectral field must satisfy the spectral field concepts");
