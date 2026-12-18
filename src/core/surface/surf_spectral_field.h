#pragma once

#include <enumsInterpolationExtrapolation.h>
#include <field_concepts.h>
#include <irregular_spherical_grid.h>
#include <matpack.h>
#include <operators.h>

#include <unordered_map>
#include <utility>
#include <variant>
#include <vector>

//! A property of the spectral surface field, a type distinct from SurfacePropertyTag
struct SurfaceSpectralPropertyTag {
  String name;

  auto operator<=>(const SurfaceSpectralPropertyTag &x) const = default;
};

namespace std {
template <> struct hash<SurfaceSpectralPropertyTag> {
  static std::size_t operator()(const SurfaceSpectralPropertyTag &pp) noexcept { return std::hash<String>{}(pp.name); }
};
}  // namespace std

namespace Surf {
//! A function of frequency [Hz], latitude [deg], and longitude [deg]
//! A function of the frequency, latitude and longitude, f(frq, lat, lon), of lists of them
using SpectralFunctionalDataNumeric = ternary::Geodetic3FunctionalNumeric;
using SpectralFunctionalData        = Geodetic3Operator;
using SpectralFieldData =
    std::variant<SpectralGeodeticField3, IrregularSpectralSphericalData2, Numeric, SpectralFunctionalData>;

/** One parameter of the surface as a function of frequency and position
 *
 * Gridded data is interpolated linearly in frequency, latitude and longitude,
 * and frequency is the slowest dimension of its flat view.  Outside a grid,
 * the extrapolation of that side of that dimension applies: None throws, Zero
 * gives zero, Nearest uses the edge of the grid, and Linear extrapolates
 * linearly.  Irregular data is weighted by the inverse squared angular
 * distance to its positions, so the latitude and longitude extrapolations do
 * not apply to it.  With log_interpolation, the logarithm of the data is
 * interpolated instead, in all dimensions.
 *
 * See field_concepts.h for the flat weights.
 */
struct SpectralData {
  SpectralFieldData          data{SpectralFunctionalData{}};
  InterpolationExtrapolation frq_upp{InterpolationExtrapolation::None};
  InterpolationExtrapolation frq_low{InterpolationExtrapolation::None};
  InterpolationExtrapolation lat_upp{InterpolationExtrapolation::None};
  InterpolationExtrapolation lat_low{InterpolationExtrapolation::None};
  InterpolationExtrapolation lon_upp{InterpolationExtrapolation::None};
  InterpolationExtrapolation lon_low{InterpolationExtrapolation::None};
  //! Interpolate the logarithm of the data, which must then be positive
  bool log_interpolation{false};

  SpectralData();
  SpectralData(const SpectralData &);
  SpectralData(SpectralData &&) noexcept;
  SpectralData &operator=(const SpectralData &);
  SpectralData &operator=(SpectralData &&) noexcept;

  void adjust_interpolation_extrapolation();

  explicit SpectralData(Numeric x);
  SpectralData &operator=(Numeric x);

  explicit SpectralData(SpectralGeodeticField3 x);
  SpectralData &operator=(SpectralGeodeticField3 x);

  explicit SpectralData(IrregularSpectralSphericalData2 x);
  SpectralData &operator=(IrregularSpectralSphericalData2 x);

  explicit SpectralData(SpectralFunctionalData x);
  SpectralData &operator=(SpectralFunctionalData x);

  [[nodiscard]] String data_type() const;

  //! The parameter at a frequency and position
  [[nodiscard]] Numeric at(const Numeric frq, const Numeric lat, const Numeric lon) const;

  //! The parameter at each frequency of freq_grid at a position
  [[nodiscard]] Vector at(const AscendingGrid &freq_grid, const Numeric lat, const Numeric lon) const;

  /** The parameter at the frequencies freqs[i, j] of each point i at (lat[i], lon[i]), into values[i, j]
   *
   * Every point has its own frequencies, see field_concepts.h.
   */
  void at(MatrixView values, ConstMatrixView freqs, ConstVectorView lat, ConstVectorView lon) const;

  //! Flat weights at a frequency and position, into weights, which is cleared first to reuse its allocation; zero weights are left out
  void flat_weight(FlatWeights &weights, const Numeric frq, const Numeric lat, const Numeric lon) const;

  //! Flat weights at the frequency frq[i] of each point i at (lat[i], lon[i]), into weights[i]
  void flat_weight(std::vector<FlatWeights> &weights,
                   ConstVectorView           frq,
                   ConstVectorView           lat,
                   ConstVectorView           lon) const;

  [[nodiscard]] ConstVectorView flat_view() const;

  [[nodiscard]] VectorView flat_view();

  [[nodiscard]] bool ok() const;
};

//! The parameters of a spectral surface field at one position, each as values on a frequency grid
struct SpectralPoint {
  std::unordered_map<SurfaceSpectralPropertyTag, Vector> props;

  Vector       &operator[](const SurfaceSpectralPropertyTag &key);
  const Vector &operator[](const SurfaceSpectralPropertyTag &key) const;

  [[nodiscard]] bool contains(const SurfaceSpectralPropertyTag &key) const;

  [[nodiscard]] std::vector<SurfaceSpectralPropertyTag> keys() const;

  [[nodiscard]] Size size() const;
};

//! Parameters of the surface as functions of frequency and position, for the methods that use them
struct SpectralField {
  std::unordered_map<SurfaceSpectralPropertyTag, SpectralData> props;

  SpectralData       &operator[](const SurfaceSpectralPropertyTag &key);
  const SpectralData &operator[](const SurfaceSpectralPropertyTag &key) const;

  [[nodiscard]] bool contains(const SurfaceSpectralPropertyTag &key) const;

  [[nodiscard]] std::vector<SurfaceSpectralPropertyTag> keys() const;

  [[nodiscard]] Size size() const;

  //! The parameters at each frequency of freq_grid at a position
  [[nodiscard]] SpectralPoint at(const AscendingGrid &freq_grid, const Numeric lat, const Numeric lon) const;

  //! The parameters at the frequencies freqs[i] of each point i at (lat[i], lon[i])
  [[nodiscard]] Array<SpectralPoint> at(ConstMatrixView freqs, ConstVectorView lat, ConstVectorView lon) const;
};
}  // namespace Surf

using SurfaceSpectralPoint = Surf::SpectralPoint;
using SurfaceSpectralData  = Surf::SpectralData;
using SurfaceSpectralField = Surf::SpectralField;

template <> struct std::formatter<SurfaceSpectralPropertyTag> {
  format_tags tags;

  [[nodiscard]] constexpr auto &inner_fmt() { return *this; }
  [[nodiscard]] constexpr auto &inner_fmt() const { return *this; }

  constexpr std::format_parse_context::iterator parse(std::format_parse_context &ctx) {
    return parse_format_tags(tags, ctx);
  }

  template <class FmtContext> FmtContext::iterator format(const SurfaceSpectralPropertyTag &v, FmtContext &ctx) const {
    const std::string_view quote = tags.quote();
    return tags.format(ctx, quote, v.name, quote);
  }
};

template <> struct std::formatter<SurfaceSpectralData> {
  format_tags tags;

  [[nodiscard]] constexpr auto &inner_fmt() { return *this; }
  [[nodiscard]] constexpr auto &inner_fmt() const { return *this; }

  constexpr std::format_parse_context::iterator parse(std::format_parse_context &ctx) {
    return parse_format_tags(tags, ctx);
  }

  template <class FmtContext> FmtContext::iterator format(const SurfaceSpectralData &v, FmtContext &ctx) const {
    const std::string_view sep = tags.sep();
    tags.add_if_bracket(ctx, "["sv);
    tags.format(ctx, v.data, sep);
    tags.add_if_bracket(ctx, "["sv);
    tags.format(ctx, v.frq_upp, sep, v.frq_low, sep, v.lat_upp, sep, v.lat_low, sep, v.lon_upp, sep, v.lon_low);
    tags.add_if_bracket(ctx, "]]"sv);
    return ctx.out();
  }
};

template <> struct std::formatter<SurfaceSpectralField> {
  format_tags tags;

  [[nodiscard]] constexpr auto &inner_fmt() { return *this; }
  [[nodiscard]] constexpr auto &inner_fmt() const { return *this; }

  constexpr std::format_parse_context::iterator parse(std::format_parse_context &ctx) {
    return parse_format_tags(tags, ctx);
  }

  template <class FmtContext> FmtContext::iterator format(const SurfaceSpectralField &v, FmtContext &ctx) const {
    if (tags.short_str) return tags.format(ctx, R"("Prop": )"sv, v.props.size());
    return tags.format(ctx, R"("Prop": )"sv, v.props);
  }
};

template <> struct std::formatter<SurfaceSpectralPoint> {
  format_tags tags;

  [[nodiscard]] constexpr auto &inner_fmt() { return *this; }
  [[nodiscard]] constexpr auto &inner_fmt() const { return *this; }

  constexpr std::format_parse_context::iterator parse(std::format_parse_context &ctx) {
    return parse_format_tags(tags, ctx);
  }

  template <class FmtContext> FmtContext::iterator format(const SurfaceSpectralPoint &v, FmtContext &ctx) const {
    if (tags.short_str) return tags.format(ctx, R"("Prop": )"sv, v.props.size());
    return tags.format(ctx, R"("Prop": )"sv, v.props);
  }
};
