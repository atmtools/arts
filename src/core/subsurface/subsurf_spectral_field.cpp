#include "subsurf_spectral_field.h"

#include <debug.h>
#include <field_concepts.h>
#include <field_interp.h>
#include <functional_list.h>
#include <lagrange_interp.h>

#include <cmath>
#include <optional>
#include <string_view>
#include <utility>

namespace Subsurface {
SpectralData::SpectralData()                                    = default;
SpectralData::SpectralData(const SpectralData &)                = default;
SpectralData::SpectralData(SpectralData &&) noexcept            = default;
SpectralData &SpectralData::operator=(const SpectralData &)     = default;
SpectralData &SpectralData::operator=(SpectralData &&) noexcept = default;

namespace {
//! Dimensions of one grid point, or without a grid, are always taken at their nearest value
void adjust_(SpectralData &d, const SpectralGeodeticField4 &field) {
  using enum InterpolationExtrapolation;
  if (field.grid<0>().size() == 1) d.frq_upp = d.frq_low = Nearest;
  if (field.grid<1>().size() == 1) d.alt_upp = d.alt_low = Nearest;
  if (field.grid<2>().size() == 1) d.lat_upp = d.lat_low = Nearest;
  if (field.grid<3>().size() == 1) d.lon_upp = d.lon_low = Nearest;
}

void adjust_(SpectralData &d, const IrregularSpectralSphericalData3 &field) {
  using enum InterpolationExtrapolation;
  if (std::get<0>(field.grids).size() == 1) d.frq_upp = d.frq_low = Nearest;
  if (std::get<1>(field.grids).size() == 1) d.alt_upp = d.alt_low = Nearest;
  d.lat_upp = d.lat_low = d.lon_upp = d.lon_low = Nearest;
}

void adjust_(SpectralData &d, const Numeric &) {
  using enum InterpolationExtrapolation;
  d.frq_upp = d.frq_low = d.alt_upp = d.alt_low = d.lat_upp = d.lat_low = d.lon_upp = d.lon_low = Nearest;
}

void adjust_(SpectralData &d, const SpectralFunctionalData &) {
  using enum InterpolationExtrapolation;
  d.frq_upp = d.frq_low = d.alt_upp = d.alt_low = d.lat_upp = d.lat_low = d.lon_upp = d.lon_low = Nearest;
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

SpectralData::SpectralData(SpectralGeodeticField4 x) : data(std::move(x)) { adjust_interpolation_extrapolation(); }

SpectralData &SpectralData::operator=(SpectralGeodeticField4 x) {
  data = std::move(x);
  adjust_interpolation_extrapolation();
  return *this;
}

SpectralData::SpectralData(IrregularSpectralSphericalData3 x) : data(std::move(x)) {
  adjust_interpolation_extrapolation();
}

SpectralData &SpectralData::operator=(IrregularSpectralSphericalData3 x) {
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
String data_type_(const SpectralGeodeticField4 &) { return "SpectralGeodeticField4"; }
String data_type_(const IrregularSpectralSphericalData3 &) { return "IrregularSpectralSphericalData3"; }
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

const SpectralGeodeticField4 &checked(const SpectralGeodeticField4 &field) {
  if (not field.ok())
    arts::user_error("The subsurface spectral data shape {:B,} does not match its grid sizes {:B,}",
                     field.data.shape(),
                     field.shape());
  return field;
}

const IrregularSpectralSphericalData3 &checked(const IrregularSpectralSphericalData3 &field) {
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

  if (grid.empty())
    arts::user_error("Cannot interpolate on an empty {} grid of the subsurface spectral data", coordinate);

  const bool below = x < grid.front();
  if (not below and x <= grid.back()) return x;

  switch (below ? low : upp) {
    case None:
      arts::user_error(
          "The {} {} is outside the grid [{}, {}] of the subsurface spectral data, which does not extrapolate there",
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

//! The value of the irregular data at the frequency index k, the altitude lag and the horizontal weights
Numeric spatial_value(const IrregularSpectralSphericalData3 &field,
                      const Index                            k,
                      const lags<grid_identity>             &alt,
                      const geodesy::distance_lag_t         &w,
                      const bool                             log) {
  return std::visit(
      [data = field.data[k], &w, log](const auto &a) {
        return log ? lagrange_interp::interp<lagrange_interp::log_transform>(data, a, w)
                   : lagrange_interp::interp(data, a, w);
      },
      alt);
}

//! The frequency interpolation of the spatially interpolated data, value(k) at frequency index k
Numeric frequency_value(const lags<grid_identity> &f, const auto &value, const bool log) {
  return std::visit(
      [&value, log](const auto &l) {
        Numeric out = 0.0;
        for (Index j = 0; j < l.size(); j++) {
          // The term is its own expression, so that it is not contracted with the sum
          const Numeric term  = l.data[j] * (log ? std::log(value(l.indx[j])) : value(l.indx[j]));
          out                += term;
        }
        return log ? std::exp(out) : out;
      },
      f);
}

//! The derivative of the log-interpolated value v = exp(sum w ln x) by a stored x is w v / x
void log_scale(FlatWeights &weights, const ConstVectorView x) {
  Numeric ln_v = 0.0;
  for (const auto &[j, w] : weights) ln_v += w * std::log(x[j]);
  const Numeric v = std::exp(ln_v);
  for (auto &[j, w] : weights) w *= v / x[j];
}

void check_sizes(const Size n, ConstVectorView alt, ConstVectorView lat, ConstVectorView lon) {
  if (alt.size() != n or lat.size() != n or lon.size() != n)
    arts::user_error("The coordinates of the {} points have different sizes: {} altitudes, {} latitudes, {} longitudes",
                     n,
                     alt.size(),
                     lat.size(),
                     lon.size());
}

/** The points (i, j) of the frequency freq(i, j) of point i at which the gridded data has values, j of nf, with
 * their coordinates extrapolated as the data wants them; the pair is point i * nf + j
 *
 * All coordinates are extrapolated first, so that None throws even where another coordinate gives zero.
 */
const field_interp::points<4> &valid_points(const SpectralData           &d,
                                            const SpectralGeodeticField4 &field,
                                            const Size                    nf,
                                            const auto                   &freq,
                                            const ConstVectorView        &alt,
                                            const ConstVectorView        &lat,
                                            const ConstVectorView        &lon) {
  return field_interp::valid_points<4>(alt.size() * nf, [&](Size ij) -> std::optional<std::array<Numeric, 4>> {
    const Size i = ij / nf, j = ij % nf;
    const auto f = extrapolate(field.grid<0>(), freq(i, j), d.frq_low, d.frq_upp, "frequency"sv);
    const auto a = extrapolate(field.grid<1>(), alt[i], d.alt_low, d.alt_upp, "altitude"sv);
    const auto b = extrapolate(field.grid<2>(), lat[i], d.lat_low, d.lat_upp, "latitude"sv);
    const auto c = extrapolate(field.grid<3>(), lon[i], d.lon_low, d.lon_upp, "longitude"sv);
    if (not f or not a or not b or not c) return std::nullopt;
    return std::array{*f, *a, *b, *c};
  });
}

//! The lags of the points on the grids of the data
auto flat_lags(const SpectralGeodeticField4 &field, const field_interp::points<4> &p) {
  return std::tuple{field_interp::lags<grid_identity, 3>(field.grid<0>(), p.coordinate(0)),
                    field_interp::lags<grid_identity, 0>(field.grid<1>(), p.coordinate(1)),
                    field_interp::lags<grid_identity, 1>(field.grid<2>(), p.coordinate(2)),
                    field_interp::lags<loncross, 2>(field.grid<3>(), p.coordinate(3))};
}

/** The values of the data, value(i, j) at the frequency freq(i, j), j of nf, and point i
 *
 * Gridded data is interpolated to the points at each of its own frequencies, by flat interpolation over the points,
 * and then to the frequencies of each point, by flat interpolation over the pairs of point and frequency.  Irregular
 * data finds the horizontal weights of a point once for all its frequencies.
 */
void values_(auto              &&value,
             const SpectralData &d,
             const Size          nf,
             const auto         &freq,
             ConstVectorView     alt,
             ConstVectorView     lat,
             ConstVectorView     lon) {
  const Size n = alt.size();
  check_sizes(n, alt, lat, lon);

  std::visit(
      [&]<typename T>(const T &x) {
        if constexpr (std::same_as<T, SpectralGeodeticField4>) {
          const SpectralGeodeticField4 &field = checked(x);

          // All coordinates are extrapolated first, so that None throws even where another coordinate gives zero
          const auto &f = field_interp::valid_points<1>(n * nf, [&](Size ij) -> std::optional<std::array<Numeric, 1>> {
            const auto c = extrapolate(field.grid<0>(), freq(ij / nf, ij % nf), d.frq_low, d.frq_upp, "frequency"sv);
            if (not c) return std::nullopt;
            return std::array{*c};
          });
          const auto &p = field_interp::valid_points<3>(n, [&](Size i) -> std::optional<Vector3> {
            const auto a = extrapolate(field.grid<1>(), alt[i], d.alt_low, d.alt_upp, "altitude"sv);
            const auto b = extrapolate(field.grid<2>(), lat[i], d.lat_low, d.lat_upp, "latitude"sv);
            const auto c = extrapolate(field.grid<3>(), lon[i], d.lon_low, d.lon_upp, "longitude"sv);
            if (not a or not b or not c) return std::nullopt;
            return Vector3{*a, *b, *c};
          });

          for (Size i = 0; i < n; i++)
            for (Size j = 0; j < nf; j++) value(i, j) = 0.0;

          // The data at each of its frequencies and each point, spatial[k, ip]
          const Size nk = field.grid<0>().size();
          auto      &sb = field_interp::buffer<Numeric, 1>();
          sb.resize(nk * p.index.size());
          MatrixView spatial = VectorView{sb}.view_as(nk, p.index.size());
          const auto al      = field_interp::lags<grid_identity, 0>(field.grid<1>(), p.coordinate(0));
          const auto la      = field_interp::lags<grid_identity, 1>(field.grid<2>(), p.coordinate(1));
          const auto lo      = field_interp::lags<loncross, 2>(field.grid<3>(), p.coordinate(2));
          for (Size k = 0; k < nk; k++)
            field_interp::values(spatial[k], field.data[k], d.log_interpolation, al, la, lo);

          // The spatial index of each point with values
          auto &where = field_interp::buffer<Index, 0>();
          where.assign(n, -1);
          for (Size ip = 0; ip < p.index.size(); ip++) where[p.index[ip]] = static_cast<Index>(ip);

          std::visit(
              [&](const auto *l) {
                for (Size k = 0; k < f.index.size(); k++) {
                  const Size  i  = f.index[k] / nf;
                  const Index ip = where[i];
                  if (ip < 0) continue;
                  value(i, f.index[k] % nf) = frequency_value(
                      lags<grid_identity>{(*l)[k]}, [&](Index m) { return spatial[m, ip]; }, d.log_interpolation);
                }
              },
              field_interp::lags<grid_identity, 3>(field.grid<0>(), f.coordinate(0)));
        } else if constexpr (std::same_as<T, IrregularSpectralSphericalData3>) {
          const IrregularSpectralSphericalData3 &field = checked(x);
          const auto                            &alts  = std::get<1>(field.grids);

          for (Size i = 0; i < n; i++) {
            // The frequencies are extrapolated first, so that None throws even where the altitude gives zero
            std::vector<std::optional<lags<grid_identity>>> f(nf);
            for (Size j = 0; j < nf; j++) f[j] = frequency(d, std::get<0>(field.grids), freq(i, j));

            const auto a = extrapolate(alts, alt[i], d.alt_low, d.alt_upp, "altitude"sv);
            if (not a) {
              for (Size j = 0; j < nf; j++) value(i, j) = 0.0;
              continue;
            }

            const auto al = lag<grid_identity>(alts, *a);
            const auto w  = std::get<2>(field.grids).weights({lat[i], lon[i]});
            for (Size j = 0; j < nf; j++) {
              value(i, j) = f[j] ? frequency_value(
                                       *f[j],
                                       [&](Index k) { return spatial_value(field, k, al, w, d.log_interpolation); },
                                       d.log_interpolation)
                                 : 0.0;
            }
          }
        } else if constexpr (std::same_as<T, Numeric>) {
          for (Size i = 0; i < n; i++)
            for (Size j = 0; j < nf; j++) value(i, j) = x;
        } else {
          static_assert(std::same_as<T, SpectralFunctionalData>, "Implement the new SpectralFieldData type");

          // Called once with all pairs of point and frequency, pair i * nf + j
          Vector f(n * nf), a(n * nf), b(n * nf), c(n * nf);
          for (Size i = 0; i < n; i++) {
            for (Size j = 0; j < nf; j++) {
              f[i * nf + j] = freq(i, j);
              a[i * nf + j] = alt[i];
              b[i * nf + j] = lat[i];
              c[i * nf + j] = lon[i];
            }
          }
          const Vector v = list_values(x(f, a, b, c), n * nf);
          for (Size i = 0; i < n; i++)
            for (Size j = 0; j < nf; j++) value(i, j) = v[i * nf + j];
        }
      },
      d.data);
}

//! The flat weights of the data at the frequency frq[i] and point i, weights(i), see flat_weight
void weights_(auto              &&weights,
              const SpectralData &d,
              ConstVectorView     frq,
              ConstVectorView     alt,
              ConstVectorView     lat,
              ConstVectorView     lon) {
  const Size n = alt.size();
  check_sizes(n, alt, lat, lon);
  if (frq.size() != n) arts::user_error("{} frequencies for {} points", frq.size(), n);

  std::visit(
      [&]<typename T>(const T &x) {
        if constexpr (std::same_as<T, SpectralGeodeticField4>) {
          const SpectralGeodeticField4 &field = checked(x);
          const auto                    freq  = [&](Size i, Size) { return frq[i]; };
          const auto                   &p     = valid_points(d, field, 1, freq, alt, lat, lon);

          const auto point = [&](Size k) -> FlatWeights & { return weights(p.index[k]); };
          std::apply([&](const auto &...l) { field_interp::weights<4>(point, field.data.shape(), l...); },
                     flat_lags(field, p));

          if (d.log_interpolation) {
            for (Size k = 0; k < p.index.size(); k++) log_scale(point(k), field.data.view_as(field.data.size()));
          }
        } else if constexpr (std::same_as<T, IrregularSpectralSphericalData3>) {
          const IrregularSpectralSphericalData3 &field = checked(x);
          const auto                            &alts  = std::get<1>(field.grids);
          const Index                            npos  = static_cast<Index>(std::get<2>(field.grids).size());
          const Index                            nsp   = static_cast<Index>(alts.size()) * npos;

          for (Size ip = 0; ip < n; ip++) {
            const auto f = frequency(d, std::get<0>(field.grids), frq[ip]);
            const auto a = extrapolate(alts, alt[ip], d.alt_low, d.alt_upp, "altitude"sv);
            if (not f or not a) continue;

            FlatWeights &w  = weights(ip);
            const auto   hw = std::get<2>(field.grids).weights({lat[ip], lon[ip]});
            std::visit(
                [&](const auto &l, const auto &al) {
                  for (Size m = 0; m < l.size(); m++) {
                    for (Size i = 0; i < al.size(); i++) {
                      for (Index j = 0; j < hw.size(); j++) {
                        const Numeric x = l.data[m] * al.data[i] * hw.data[j];
                        if (x != 0.0) w.emplace_back(l.indx[m] * nsp + al.indx[i] * npos + hw.indx[j], x);
                      }
                    }
                  }
                },
                *f,
                lag<grid_identity>(alts, *a));

            if (d.log_interpolation) log_scale(w, field.data.view_as(field.data.size()));
          }
        } else if constexpr (std::same_as<T, Numeric>) {
          for (Size i = 0; i < n; i++) weights(i).emplace_back(0, 1.0);
        } else {
          //! Functional data has no stored values
          static_assert(std::same_as<T, SpectralFunctionalData>, "Implement the new SpectralFieldData type");
        }
      },
      d.data);
}
}  // namespace

void SpectralData::at(
    MatrixView values, ConstMatrixView freqs, ConstVectorView alt, ConstVectorView lat, ConstVectorView lon) const {
  if (values.shape() != freqs.shape() or static_cast<Size>(values.nrows()) != alt.size())
    arts::user_error("Cannot compute {:B,} values of the spectral data at {:B,} frequencies of {} points",
                     values.shape(),
                     freqs.shape(),
                     alt.size());

  values_([&](Size i, Size j) -> Numeric & { return values[i, j]; },
          *this,
          freqs.ncols(),
          [&](Size i, Size j) { return freqs[i, j]; },
          alt,
          lat,
          lon);
}

Vector SpectralData::at(const AscendingGrid &freq_grid, const Numeric alt, const Numeric lat, const Numeric lon) const {
  Vector out(freq_grid.size());
  values_([&](Size, Size j) -> Numeric & { return out[j]; },
          *this,
          freq_grid.size(),
          [&](Size, Size j) { return freq_grid[j]; },
          ConstVectorView{alt},
          ConstVectorView{lat},
          ConstVectorView{lon});
  return out;
}

Numeric SpectralData::at(const Numeric frq, const Numeric alt, const Numeric lat, const Numeric lon) const {
  Numeric out{};
  values_([&](Size, Size) -> Numeric & { return out; },
          *this,
          1,
          [frq](Size, Size) { return frq; },
          ConstVectorView{alt},
          ConstVectorView{lat},
          ConstVectorView{lon});
  return out;
}

void SpectralData::flat_weight(std::vector<FlatWeights> &weights,
                               ConstVectorView           frq,
                               ConstVectorView           alt,
                               ConstVectorView           lat,
                               ConstVectorView           lon) const {
  weights.resize(alt.size());
  for (auto &w : weights) w.clear();
  weights_([&](Size i) -> FlatWeights & { return weights[i]; }, *this, frq, alt, lat, lon);
}

void SpectralData::flat_weight(
    FlatWeights &weights, const Numeric frq, const Numeric alt, const Numeric lat, const Numeric lon) const {
  weights.clear();
  weights_([&](Size) -> FlatWeights & { return weights; },
           *this,
           ConstVectorView{frq},
           ConstVectorView{alt},
           ConstVectorView{lat},
           ConstVectorView{lon});
}

namespace {
ConstVectorView flat_view_(const SpectralGeodeticField4 &x) { return x.data.view_as(x.data.size()); }
ConstVectorView flat_view_(const IrregularSpectralSphericalData3 &x) { return x.data.view_as(x.data.size()); }
ConstVectorView flat_view_(const Numeric &x) { return ConstVectorView{x}; }
ConstVectorView flat_view_(const SpectralFunctionalData &) { return ConstVectorView{}; }

VectorView flat_view_(SpectralGeodeticField4 &x) { return x.data.view_as(x.data.size()); }
VectorView flat_view_(IrregularSpectralSphericalData3 &x) { return x.data.view_as(x.data.size()); }
VectorView flat_view_(Numeric &x) { return VectorView{x}; }
VectorView flat_view_(SpectralFunctionalData &) { return VectorView{}; }

bool ok_(const SpectralGeodeticField4 &v) {
  return v.ok() and loncross::cycle(v.grid<3>().front()) == v.grid<3>().front() and
         loncross::cycle(v.grid<3>().back()) == v.grid<3>().back();
}

bool ok_(const IrregularSpectralSphericalData3 &v) {
  const auto &pos = std::get<2>(v.grids).grid();
  return v.data.shape() == std::array{static_cast<Index>(std::get<0>(v.grids).size()),
                                      static_cast<Index>(std::get<1>(v.grids).size()),
                                      static_cast<Index>(pos.size())} and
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

Vector &SpectralPoint::operator[](const SubsurfaceSpectralPropertyTag &key) { return props[key]; }

const Vector &SpectralPoint::operator[](const SubsurfaceSpectralPropertyTag &key) const {
  const auto ptr = props.find(key);
  if (ptr == props.end()) arts::user_error("The spectral subsurface point has no {}", key);
  return ptr->second;
}

bool SpectralPoint::contains(const SubsurfaceSpectralPropertyTag &key) const { return props.contains(key); }

std::vector<SubsurfaceSpectralPropertyTag> SpectralPoint::keys() const {
  std::vector<SubsurfaceSpectralPropertyTag> out;
  out.reserve(props.size());
  for (const auto &key : props | stdv::keys) out.push_back(key);
  return out;
}

Size SpectralPoint::size() const { return props.size(); }

SpectralData &SpectralField::operator[](const SubsurfaceSpectralPropertyTag &key) { return props[key]; }

const SpectralData &SpectralField::operator[](const SubsurfaceSpectralPropertyTag &key) const {
  const auto ptr = props.find(key);
  if (ptr == props.end()) arts::user_error("The subsurface spectral field has no {}", key);
  return ptr->second;
}

bool SpectralField::contains(const SubsurfaceSpectralPropertyTag &key) const { return props.contains(key); }

std::vector<SubsurfaceSpectralPropertyTag> SpectralField::keys() const {
  std::vector<SubsurfaceSpectralPropertyTag> out;
  out.reserve(props.size());
  for (const auto &key : props | stdv::keys) out.push_back(key);
  return out;
}

Size SpectralField::size() const { return props.size(); }

Array<SpectralPoint> SpectralField::at(ConstMatrixView freqs,
                                       ConstVectorView alt,
                                       ConstVectorView lat,
                                       ConstVectorView lon) const {
  Array<SpectralPoint> out(alt.size());
  for (auto &point : out) point.props.reserve(props.size());

  Matrix values(freqs.shape());
  for (const auto &[key, data] : props) {
    data.at(values, freqs, alt, lat, lon);
    for (Size i = 0; i < alt.size(); i++) out[i].props[key] = values[i];
  }

  return out;
}

SpectralPoint SpectralField::at(const AscendingGrid &freq_grid,
                                const Numeric        alt,
                                const Numeric        lat,
                                const Numeric        lon) const {
  return std::move(
      at(freq_grid.vec().view_as(1, freq_grid.size()), ConstVectorView{alt}, ConstVectorView{lat}, ConstVectorView{lon})
          .front());
}
}  // namespace Subsurface

static_assert(spectral_field<SubsurfaceSpectralField, SubsurfaceSpectralPropertyTag, Numeric, Numeric, Numeric>,
              "The subsurface spectral field must satisfy the spectral field concepts");
