#pragma once

#include <enumsInterpolationExtrapolation.h>
#include <enumsSurfaceKey.h>
#include <field_concepts.h>
#include <field_model.h>
#include <irregular_spherical_grid.h>
#include <matpack.h>
#include <mystring.h>
#include <operators.h>

#include <limits>
#include <type_traits>
#include <unordered_map>
#include <utility>
#include <variant>
#include <vector>

struct SurfacePropertyTag {
  String name;

  auto operator<=>(const SurfacePropertyTag &x) const = default;
};

namespace std {
template <> struct hash<SurfacePropertyTag> {
  static std::size_t operator()(const SurfacePropertyTag &pp) noexcept { return std::hash<String>{}(pp.name); }
};
}  // namespace std

using SurfaceKeyVal = std::variant<SurfaceKey, SurfacePropertyTag>;

template <> struct xml_io_stream_name<SurfaceKeyVal> {
  static constexpr std::string_view name = "SurfaceKeyVal"sv;
};

namespace Surf {
template <typename T>
concept isSurfaceKey = std::same_as<std::remove_cvref_t<T>, SurfaceKey>;

template <typename T>
concept isSurfacePropertyTag = std::same_as<std::remove_cvref_t<T>, SurfacePropertyTag>;

template <typename T>
concept KeyType = isSurfaceKey<T> or isSurfacePropertyTag<T>;

struct Point {
  Numeric elevation{std::numeric_limits<Numeric>::quiet_NaN()};
  Numeric temperature{std::numeric_limits<Numeric>::quiet_NaN()};
  Vector2 normal{std::numeric_limits<Numeric>::quiet_NaN(), std::numeric_limits<Numeric>::quiet_NaN()};
  std::unordered_map<SurfacePropertyTag, Numeric> prop;

  Point();
  Point(const Point &);
  Point(Point &&) noexcept;
  Point &operator=(const Point &);
  Point &operator=(Point &&) noexcept;

  Numeric &operator[](SurfaceKey x);
  Numeric &operator[](const SurfacePropertyTag &x);
  Numeric &operator[](const SurfaceKeyVal &x);

  Numeric operator[](SurfaceKey x) const;
  Numeric operator[](const SurfacePropertyTag &x) const;
  Numeric operator[](const SurfaceKeyVal &x) const;

  [[nodiscard]] std::vector<SurfaceKeyVal> keys() const;

  [[nodiscard]] Index                  size() const;
  [[nodiscard]] static constexpr Index nother() { return static_cast<Index>(enumtyps::SurfaceKeyTypes.size()); }

  template <KeyType T> constexpr bool contains(T &&k) const {
    if constexpr (isSurfacePropertyTag<T>)
      return prop.contains(std::forward<T>(k));
    else if constexpr (isSurfaceKey<T>)
      return true;
    else
      return false;
  }

  [[nodiscard]] bool contains(const SurfaceKeyVal &k) const;

  template <KeyType... Ts> constexpr bool has(Ts &&...keys) const {
    return (contains<Ts>(std::forward<Ts>(keys)) and ...);
  }
};

//! The derivative of a value at a point with respect to stored values: their key, flat index into its flat_view(), and weight
using KeyedFlatWeights = field_model::KeyedFlatWeights<SurfaceKeyVal>;

//! The values of a model at points, and their Jacobians by its inputs if asked for, see ModelField
struct ModelValues {
  //! The value at each point
  Vector values;

  //! The Jacobian of the values by the stored values of each input, a row per point and a column per stored value of
  //! its data, see Data::flat_view(); empty if not asked for
  std::unordered_map<SurfaceKeyVal, Matrix> derivatives;
};

//! Data that a model gives from the data of other keys of the field, model(lat, lon, field, derivatives)
using ModelField = field_model::ModelField<SurfaceKeyVal, SurfaceModelOperator, ConstVectorView, ConstVectorView>;

using FunctionalDataNumeric = binary::Geodetic2FunctionalNumeric;
using FunctionalData        = Geodetic2Operator;
using FieldData             = std::variant<GeodeticField2, IrregularSphericalData2, Numeric, FunctionalData>;

//! Hold all atmospheric data
struct Data {
  FieldData                  data{FunctionalData{}};
  InterpolationExtrapolation lat_upp{InterpolationExtrapolation::None};
  InterpolationExtrapolation lat_low{InterpolationExtrapolation::None};
  InterpolationExtrapolation lon_upp{InterpolationExtrapolation::None};
  InterpolationExtrapolation lon_low{InterpolationExtrapolation::None};

  // Standard
  Data();
  Data(const Data &);
  Data(Data &&) noexcept;
  Data &operator=(const Data &);
  Data &operator=(Data &&) noexcept;

  void adjust_interpolation_extrapolation();

  // Allow copy implicitly from all types
  explicit Data(Numeric x);
  Data &operator=(Numeric x);

  explicit Data(GeodeticField2 x);
  Data &operator=(GeodeticField2 x);

  explicit Data(IrregularSphericalData2 x);
  Data &operator=(IrregularSphericalData2 x);

  explicit Data(FunctionalData x);
  Data &operator=(FunctionalData x);

  [[nodiscard]] String data_type() const;

  template <typename T> [[nodiscard]] T get() const {
    auto *out = std::get_if<std::remove_cvref_t<T>>(&data);
    if (out == nullptr) arts::user_error("Does not contain correct type");
    return *out;
  }

  template <typename T> [[nodiscard]] T get() {
    auto *out = std::get_if<std::remove_cvref_t<T>>(&data);
    if (out == nullptr) arts::user_error("Does not contain correct type");
    return *out;
  }

  [[nodiscard]] ConstVectorView flat_view() const;

  [[nodiscard]] VectorView flat_view();

  //! Flat weights for the positions on the surface, into weights, which is cleared first to reuse its allocation
  void flat_weight(FlatWeights &weights, const Numeric &lat, const Numeric &lon) const;

  /** The flat weights at the points, point i at (lat[i], lon[i]), into weights[i], see field_concepts.h
   *
   * weights is resized to the points, and each list cleared first, so a caller reuses its allocations.
   */
  void flat_weight(std::vector<FlatWeights> &weights, ConstVectorView lat, ConstVectorView lon) const;

  [[nodiscard]] Numeric at(const Numeric lat, const Numeric lon) const;

  //! The values at the points, point i at (lat[i], lon[i]), into values[i], see field_concepts.h
  void at(VectorView values, ConstVectorView lat, ConstVectorView lon) const;

  [[nodiscard]] bool ok() const;
};

//! The model of the data, if it is the data of a model, else nullptr
[[nodiscard]] const ModelField *model_of(const Data &data);

struct Field final {
  using KeyVal = std::variant<SurfaceKey, SurfacePropertyTag>;

  std::unordered_map<SurfaceKey, Data>         other;
  std::unordered_map<SurfacePropertyTag, Data> props;

  //! The ellipsoid used for the surface, in [a, b] in meters
  Vector2 ellipsoid;

  Field();
  Field(const Field &);
  Field(Field &&) noexcept;
  Field &operator=(const Field &);
  Field &operator=(Field &&) noexcept;

  Data &operator[](const SurfaceKey &key);
  Data &operator[](const SurfacePropertyTag &key);
  Data &operator[](const KeyVal &key);

  const Data &operator[](const SurfaceKey &key) const;
  const Data &operator[](const SurfacePropertyTag &key) const;
  const Data &operator[](const KeyVal &key) const;

  [[nodiscard]] bool contains(const SurfaceKey &key) const;
  [[nodiscard]] bool contains(const SurfacePropertyTag &key) const;
  [[nodiscard]] bool contains(const KeyVal &key) const;

  /** Compute the values at a single point
   *
   * Note that this method uses the pos's alt to compute the normal only,
   * for field values, only the lat and lon of the pos is used.  It is
   * thus allowed that the pos is above or below the surface, though it
   * is adviced that this is checked at calling site
   *
   * @param lat The latitude
   * @param lon The longitude
   * @return Point values at the surface
   */
  [[nodiscard]] Point at(Numeric lat, Numeric lon) const;

  //! The points, point i at (lat[i], lon[i]), the values of each key at all points at once
  [[nodiscard]] Array<Point> at(ConstVectorView lat, ConstVectorView lon) const;

  /** Get the normal of the surface at a given position
   *
   * @param lat The latitude
   * @param lon The longitude
   * @param alt The altitude of the point.  If NaN, it is computed first
   * @return Vector2 [za, aa]
   */
  [[nodiscard]] Vector2 normal(Numeric lat, Numeric lon, Numeric alt = std::numeric_limits<Numeric>::quiet_NaN()) const;

  [[nodiscard]] Numeric single_value(const KeyVal &key, Numeric lat, Numeric lon) const;

  /** As single_value, and the derivatives of the value with respect to the stored values of the field, into derivatives
   *
   * They are the flat weights of the data of the key, or, for the data of a model, the derivatives with respect to the
   * stored values of the inputs of the model, which the model gives with its value in the same call, see ModelField.
   */
  [[nodiscard]] Numeric single_value(KeyedFlatWeights &derivatives, const KeyVal &key, Numeric lat, Numeric lon) const;

  [[nodiscard]] std::pair<Numeric, Numeric> minmax_single_value(const KeyVal &key) const;

  [[nodiscard]] bool constant_value(const KeyVal &key) const;

  [[nodiscard]] Size size() const;
  [[nodiscard]] Size nprops() const;
  [[nodiscard]] Size nother() const;

  [[nodiscard]] std::vector<KeyVal> keys() const;

  [[nodiscard]] bool bad_ellipsoid() const;
};
}  // namespace Surf

using SurfaceData         = Surf::Data;
using SurfacePoint        = Surf::Point;
using SurfaceField        = Surf::Field;
using ArrayOfSurfacePoint = Array<SurfacePoint>;
using SurfaceModelField   = Surf::ModelField;

using SurfaceKeyedFlatWeights        = Surf::KeyedFlatWeights;
using ArrayOfSurfaceKeyedFlatWeights = Array<SurfaceKeyedFlatWeights>;

bool operator==(const SurfaceKeyVal &, SurfaceKey);
bool operator==(SurfaceKey, const SurfaceKeyVal &);
bool operator==(const SurfaceKeyVal &, const SurfacePropertyTag &);
bool operator==(const SurfacePropertyTag &, const SurfaceKeyVal &);
template <> struct std::formatter<SurfacePropertyTag> {
  format_tags tags;

  [[nodiscard]] constexpr auto &inner_fmt() { return *this; }
  [[nodiscard]] constexpr auto &inner_fmt() const { return *this; }

  constexpr std::format_parse_context::iterator parse(std::format_parse_context &ctx) {
    return parse_format_tags(tags, ctx);
  }

  template <class FmtContext> FmtContext::iterator format(const SurfacePropertyTag &v, FmtContext &ctx) const {
    const std::string_view quote = tags.quote();
    return tags.format(ctx, quote, v.name, quote);
  }
};

template <> struct std::formatter<Surf::Data> {
  format_tags tags;

  [[nodiscard]] constexpr auto &inner_fmt() { return *this; }
  [[nodiscard]] constexpr auto &inner_fmt() const { return *this; }

  constexpr std::format_parse_context::iterator parse(std::format_parse_context &ctx) {
    return parse_format_tags(tags, ctx);
  }

  template <class FmtContext> FmtContext::iterator format(const Surf::Data &v, FmtContext &ctx) const {
    const std::string_view sep = tags.sep();

    tags.add_if_bracket(ctx, "["sv);
    tags.format(ctx, v.data, sep);
    tags.add_if_bracket(ctx, "["sv);
    tags.format(ctx, v.lat_upp, sep, v.lat_low, sep, v.lon_upp, sep, v.lon_low);
    tags.add_if_bracket(ctx, "]]"sv);
    return ctx.out();
  }
};

template <> struct std::formatter<SurfaceField> {
  format_tags tags;

  [[nodiscard]] constexpr auto &inner_fmt() { return *this; }
  [[nodiscard]] constexpr auto &inner_fmt() const { return *this; }

  constexpr std::format_parse_context::iterator parse(std::format_parse_context &ctx) {
    std::format_parse_context::iterator v = parse_format_tags(tags, ctx);
    tags.newline                          = not tags.newline;
    return v;
  }

  template <class FmtContext> FmtContext::iterator format(const SurfaceField &v, FmtContext &ctx) const {
    tags.add_if_bracket(ctx, "{"sv);
    tags.format(ctx, R"("Ellipsoid": )"sv, v.ellipsoid);

    if (tags.short_str) {
      tags.format(ctx, R"(, "SurfaceKey": )"sv, v.other.size(), R"(, "SurfacePropertyTag": )"sv, v.props.size());
    } else {
      const std::string_view sep = tags.sep();
      tags.format(ctx, sep, R"("SurfaceKey": )"sv, v.other, sep, R"("SurfacePropertyTag": )"sv, v.props);
    }

    tags.add_if_bracket(ctx, "}"sv);
    return ctx.out();
  }
};

template <> struct std::formatter<SurfacePoint> {
  format_tags tags;

  [[nodiscard]] constexpr auto &inner_fmt() { return *this; }
  [[nodiscard]] constexpr auto &inner_fmt() const { return *this; }

  constexpr std::format_parse_context::iterator parse(std::format_parse_context &ctx) {
    std::format_parse_context::iterator v = parse_format_tags(tags, ctx);
    tags.newline                          = not tags.newline;
    return v;
  }

  template <class FmtContext> FmtContext::iterator format(const SurfacePoint &v, FmtContext &ctx) const {
    tags.add_if_bracket(ctx, "{"sv);
    tags.format(
        ctx, R"("elevation": )"sv, v.elevation, R"(, "temperature": )"sv, v.temperature, R"(, "normal": )"sv, v.normal);

    if (tags.short_str) {
      tags.format(ctx, R"(, "SurfacePropertyTag": )"sv, v.prop.size());
    } else {
      const std::string_view sep = tags.sep();
      tags.format(ctx, sep, R"("SurfacePropertyTag": )"sv, v.prop);
    }

    tags.add_if_bracket(ctx, "}"sv);
    return ctx.out();
  }
};
