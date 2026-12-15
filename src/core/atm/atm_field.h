#pragma once

#include <debug.h>
#include <enumsAtmKey.h>
#include <enumsInterpolationExtrapolation.h>
#include <enumsIsoRatioOption.h>
#include <field_concepts.h>
#include <functional_numeric_ternary.h>
#include <irregular_spherical_grid.h>
#include <isotopologues.h>
#include <matpack.h>
#include <operators.h>
#include <properties.h>
#include <quantum.h>
#include <species.h>

#include <span>
#include <stdexcept>
#include <tuple>
#include <vector>

AtmKey to_wind(const String &);
AtmKey to_mag(const String &);

namespace Atm {
template <typename T>
concept isScatteringSpeciesProperty = std::is_same_v<std::remove_cvref_t<T>, ScatteringSpeciesProperty>;

template <typename T>
concept isSpecies = std::is_same_v<std::remove_cvref_t<T>, SpeciesEnum>;

template <typename T>
concept isSpeciesIsotope = std::is_same_v<std::remove_cvref_t<T>, SpeciesIsotope>;

template <typename T>
concept isQuantumLevelIdentifier = std::is_same_v<std::remove_cvref_t<T>, QuantumLevelIdentifier>;

template <typename T>
concept isAtmKey = std::is_same_v<std::remove_cvref_t<T>, AtmKey>;

template <typename T>
concept KeyType =
    isAtmKey<T> or isSpecies<T> or isSpeciesIsotope<T> or isQuantumLevelIdentifier<T> or isScatteringSpeciesProperty<T>;

using KeyVal = std::variant<AtmKey, SpeciesEnum, SpeciesIsotope, QuantumLevelIdentifier, ScatteringSpeciesProperty>;

//! returns whether the key is a wind key
bool is_wind(const KeyVal &);

//! returns whether the key is a temperature key
bool is_temperature(const KeyVal &);

//! The derivative of a value at a point with respect to stored values: their key, flat index into its flat_view(), and weight
using KeyedFlatWeights = std::vector<std::tuple<KeyVal, Index, Numeric>>;

//! The values of a model at points, and the derivatives of each value if asked for, see ModelField
struct ModelValues {
  //! The value at each point
  Vector values;

  //! The derivatives of the value at each point, with respect to the stored values of the data the model reads
  std::vector<KeyedFlatWeights> derivatives;
};

/** Data that a model gives from the data of other keys of the field
 *
 * Such as a temperature from the densities and conductivities that a thermal model takes.  It is functional data,
 * but only the field evaluates it, as the model reads the data of the inputs from the field: model(alt, lat, lon,
 * field, derivatives) gives the values at the points and, if derivatives, the derivatives of each value with respect
 * to the stored values of the inputs, so that a retrieval of the inputs includes their effect through this data.
 */
struct ModelField {
  //! The keys of the field whose data the model reads
  std::vector<KeyVal> inputs;

  //! The model
  AtmModelOperator model;

  //! Throws, as only the field evaluates the model, see ModelField
  Vector operator()(ConstVectorView, ConstVectorView, ConstVectorView) const;
};

template <typename T>
concept ListKeyType = requires(T a) {
  { a.size() } -> matpack::integral;
  { a[0] } -> KeyType;
};

template <typename T>
concept ListOfNumeric = requires(T a) {
  { matpack::mdshape(a) } -> std::same_as<std::array<Index, 1>>;
  { matpack::mdvalue(a, {Index{0}}) } -> std::same_as<Numeric>;
};

struct Point {
  using SpeciesMap           = std::unordered_map<SpeciesEnum, Numeric>;
  using SpeciesIsotopeMap    = std::unordered_map<SpeciesIsotope, Numeric>;
  using NlteMap              = std::unordered_map<QuantumLevelIdentifier, Numeric>;
  using ScatteringSpeciesMap = std::unordered_map<ScatteringSpeciesProperty, Numeric>;

  SpeciesMap           specs{};
  SpeciesIsotopeMap    isots{};
  NlteMap              nlte{};
  ScatteringSpeciesMap ssprops{};

  Numeric pressure{0};
  Numeric temperature{0};
  Vector3 wind{0, 0, 0};
  Vector3 mag{0, 0, 0};

  //! The eastward speed of the rotation of the planet, kept apart from wind, see effective_wind
  Numeric rot_u{0};

  Point(const IsoRatioOption);
  Point(Numeric pressure, Numeric temperature);
  Point();
  Point(const Point &);
  Point(Point &&) noexcept;
  Point &operator=(const Point &);
  Point &operator=(Point &&) noexcept;

  Numeric operator[](SpeciesEnum x) const;
  Numeric operator[](const SpeciesIsotope &x) const;
  Numeric operator[](const QuantumLevelIdentifier &x) const;
  Numeric operator[](const ScatteringSpeciesProperty &x) const;
  Numeric operator[](AtmKey x) const;

  Numeric &operator[](SpeciesEnum x);
  Numeric &operator[](const SpeciesIsotope &x);
  Numeric &operator[](const QuantumLevelIdentifier &x);
  Numeric &operator[](const ScatteringSpeciesProperty &x);
  Numeric &operator[](AtmKey x);

  Numeric  operator[](const KeyVal &) const;
  Numeric &operator[](const KeyVal &);

  [[nodiscard]] Numeric number_density() const;
  [[nodiscard]] Numeric number_density(const SpeciesEnum &spec) const;
  [[nodiscard]] Numeric number_density(const SpeciesIsotope &spec) const;

  template <KeyType T, KeyType... Ts, std::size_t N = sizeof...(Ts)> constexpr bool has(T &&key, Ts &&...keys) const {
    const auto has_ = [](auto &x [[maybe_unused]], auto &&k [[maybe_unused]]) {
      if constexpr (isSpecies<T>)
        return x.specs.end() not_eq x.specs.find(std::forward<T>(k));
      else if constexpr (isSpeciesIsotope<T>)
        return x.isots.end() not_eq x.isots.find(std::forward<T>(k));
      else if constexpr (isAtmKey<T>)
        return true;
      else if constexpr (isQuantumLevelIdentifier<T>)
        return x.nlte.end() not_eq x.nlte.find(std::forward<T>(k));
      else if constexpr (isScatteringSpeciesProperty<T>)
        return x.ssprops.end() not_eq x.ssprops.find(std::forward<T>(k));
    };

    if constexpr (N > 0)
      return has_(*this, std::forward<T>(key)) and has(std::forward<Ts>(keys)...);
    else
      return has_(*this, std::forward<T>(key));
  }

  [[nodiscard]] bool contains(const KeyVal &) const;

  [[nodiscard]] Numeric mean_mass() const;
  [[nodiscard]] Numeric mean_mass(SpeciesEnum) const;

  [[nodiscard]] std::vector<KeyVal> keys(bool keep_basic   = true,
                                         bool keep_specs   = true,
                                         bool keep_isots   = true,
                                         bool keep_nlte    = true,
                                         bool keep_ssprops = true) const;

  [[nodiscard]] Index                  size() const;
  [[nodiscard]] Index                  nspec() const;
  [[nodiscard]] Index                  nisot() const;
  [[nodiscard]] Index                  npart() const;
  [[nodiscard]] Index                  nnlte() const;
  [[nodiscard]] static constexpr Index nother() { return static_cast<Index>(enumsize::AtmKeySize); }

  [[nodiscard]] bool zero_wind() const noexcept;

  //! The wind with the rotation added, the motion that shifts the frequencies
  [[nodiscard]] Vector3 effective_wind() const noexcept;

  [[nodiscard]] bool zero_mag() const noexcept;

  [[nodiscard]] bool is_lte() const noexcept;

  [[nodiscard]] std::pair<Numeric, Numeric> levels(const QuantumIdentifier &band) const;

  void check();
};

//! All the field data; if these types grow too much we might want to
//! reconsider...
using FunctionalDataNumeric = ternary::Geodetic3FunctionalNumeric;
using FunctionalData        = Geodetic3Operator;
using FieldData             = std::variant<GeodeticField3, IrregularSphericalData3, Numeric, FunctionalData>;

template <typename T>
concept isGeodeticField3 = std::is_same_v<std::remove_cvref_t<T>, GeodeticField3>;

template <typename T>
concept isIrregularSphericalData3 = std::is_same_v<std::remove_cvref_t<T>, IrregularSphericalData3>;

template <typename T>
concept isNumeric = std::is_same_v<std::remove_cvref_t<T>, Numeric>;

template <typename T>
concept isFunctionalDataType = std::is_same_v<std::remove_cvref_t<T>, FunctionalData>;

template <typename T>
concept RawDataType = isGeodeticField3<T> or isIrregularSphericalData3<T> or isNumeric<T> or isFunctionalDataType<T>;

//! Hold all atmospheric data
struct Data {
  FieldData data{FunctionalData{}};

  InterpolationExtrapolation alt_upp{InterpolationExtrapolation::None};
  InterpolationExtrapolation alt_low{InterpolationExtrapolation::None};
  InterpolationExtrapolation lat_upp{InterpolationExtrapolation::None};
  InterpolationExtrapolation lat_low{InterpolationExtrapolation::None};
  InterpolationExtrapolation lon_upp{InterpolationExtrapolation::None};
  InterpolationExtrapolation lon_low{InterpolationExtrapolation::None};
  bool                       log_interpolation{false};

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

  explicit Data(GeodeticField3 x);
  Data &operator=(GeodeticField3 x);

  explicit Data(IrregularSphericalData3 x);
  Data &operator=(IrregularSphericalData3 x);

  explicit Data(FunctionalData x);
  Data &operator=(FunctionalData x);

  [[nodiscard]] String data_type() const;

  template <RawDataType T> [[nodiscard]] decltype(auto) get_if(this auto &&self) {
    return std::get_if<std::remove_cvref_t<T>>(&self.data);
  }

  template <RawDataType T> [[nodiscard]] const T &get(this auto &&self) {
    auto *out = self.template get_if<T>();

    if (out == nullptr) {
      throw std::invalid_argument(arts::format(
          "Expected type {} not in data.  Instead type {} found.", Data{T{}}.data_type(), self.data_type()));
    }
    return *out;
  }

  [[nodiscard]] Numeric at(const Numeric alt, const Numeric lat, const Numeric lon) const;

  [[nodiscard]] Numeric at(const Vector3 pos) const;

  //! The values at the points, point i at (alt[i], lat[i], lon[i]), into values[i], see field_concepts.h
  void at(VectorView values, ConstVectorView alt, ConstVectorView lat, ConstVectorView lon) const;

  [[nodiscard]] ConstVectorView flat_view() const;

  [[nodiscard]] VectorView flat_view();

  //! Flat weights for the positions in an atmosphere, into weights, which is cleared first to reuse its allocation
  void flat_weight(FlatWeights &weights, const Numeric alt, const Numeric lat, const Numeric lon) const;

  void flat_weight(FlatWeights &weights, const Vector3 pos) const;

  /** The flat weights at the points, point i at (alt[i], lat[i], lon[i]), into weights[i], see field_concepts.h
   *
   * weights is resized to the points, and each list cleared first, so a caller reuses its allocations.
   */
  void flat_weight(std::vector<FlatWeights> &weights,
                   ConstVectorView           alt,
                   ConstVectorView           lat,
                   ConstVectorView           lon) const;

  [[nodiscard]] bool ok() const;

  void regrid(const AscendingGrid &alt, const LatGrid &lat, const LonGrid &lon);
};

template <typename T>
concept isData = std::is_same_v<std::remove_cvref_t<T>, Data>;

template <typename T>
concept DataType = RawDataType<T> or isData<T>;

struct Field final {
  //! NOTE: Order matters for this variant
  using KeyVal = std::variant<AtmKey, SpeciesEnum, SpeciesIsotope, QuantumLevelIdentifier, ScatteringSpeciesProperty>;

  std::unordered_map<AtmKey, Data>                    other;
  std::unordered_map<SpeciesEnum, Data>               specs;
  std::unordered_map<SpeciesIsotope, Data>            isots;
  std::unordered_map<QuantumLevelIdentifier, Data>    nlte;
  std::unordered_map<ScatteringSpeciesProperty, Data> ssprops;

  //! The upper altitude limit of the atmosphere (the atmosphere INCLUDES this
  //! altitude)
  Numeric top_of_atmosphere{std::numeric_limits<Numeric>::lowest()};

  Field(const IsoRatioOption);
  Field();
  Field(const Field &);
  Field(Field &&) noexcept;
  Field &operator=(const Field &);
  Field &operator=(Field &&) noexcept;

  Data &operator[](const AtmKey &key);
  Data &operator[](const SpeciesEnum &key);
  Data &operator[](const SpeciesIsotope &key);
  Data &operator[](const QuantumLevelIdentifier &key);
  Data &operator[](const ScatteringSpeciesProperty &key);
  Data &operator[](const KeyVal &key);

  const Data &operator[](const AtmKey &key) const;
  const Data &operator[](const SpeciesEnum &key) const;
  const Data &operator[](const SpeciesIsotope &key) const;
  const Data &operator[](const QuantumLevelIdentifier &key) const;
  const Data &operator[](const ScatteringSpeciesProperty &key) const;
  const Data &operator[](const KeyVal &key) const;

  [[nodiscard]] bool contains(const AtmKey &key) const;
  [[nodiscard]] bool contains(const SpeciesEnum &key) const;
  [[nodiscard]] bool contains(const SpeciesIsotope &key) const;
  [[nodiscard]] bool contains(const QuantumLevelIdentifier &key) const;
  [[nodiscard]] bool contains(const ScatteringSpeciesProperty &key) const;
  [[nodiscard]] bool contains(const KeyVal &key) const;

  //! Compute the values at a single point
  //! The points, point i at (alt[i], lat[i], lon[i]), the values of each key at all points at once
  [[nodiscard]] Array<Point> at(ConstVectorView alt, ConstVectorView lat, ConstVectorView lon) const;

  /** As at(alt, lat, lon), and the derivatives of the values of the keys at the points, into derivatives
   *
   * derivatives[k][i] is the derivative of the value of keys[k] at point i with respect to the stored values of the
   * field: its own flat weights, or, for the data of a model, the derivatives with respect to the stored values of
   * the inputs of the model, which the model gives with its values in the same call, see ModelField.
   */
  [[nodiscard]] Array<Point> at(ConstVectorView                             alt,
                                ConstVectorView                             lat,
                                ConstVectorView                             lon,
                                std::vector<std::vector<KeyedFlatWeights>> &derivatives,
                                std::span<const KeyVal>                     keys) const;

  [[nodiscard]] Point at(const Numeric alt, const Numeric lat, const Numeric lon) const;

  //! Compute the values at a single point
  [[nodiscard]] Point at(const Vector3 pos) const;

  [[nodiscard]] Size size() const;
  [[nodiscard]] Size nspec() const;
  [[nodiscard]] Size nisot() const;
  [[nodiscard]] Size npart() const;
  [[nodiscard]] Size nnlte() const;
  [[nodiscard]] Size nother() const;

  [[nodiscard]] std::vector<KeyVal> keys() const;

  [[nodiscard]] Field gridded(const AscendingGrid &alt, const LatGrid &lat, const LonGrid &lon) const;
};

struct Xarr {
  Numeric                    toa{};
  std::vector<Field::KeyVal> keys{};
  AscendingGrid              altitudes{};
  LatGrid                    latitudes{};
  LonGrid                    longitudes{};
  Tensor4                    data{};

  Xarr(const Field &, std::vector<Field::KeyVal> keys = {});
};

/** Returns true if the pressure is increasing
 * 
 * The pressure must be consistently increasing or decreasing.
 * Otherwise, the function will throw an error.
 * 
 * @param a 
 * @return true 
 * @return false 
 */
bool pressure_is_increasing(const std::span<const Point> &atm);

/** Create a 1D atmosphheric field from a profile
 * 
 * The pressure must be consistently increasing or decreasing.
 * 
 * The atmospheric profile is defined between two iterators.  These
 * must be contiguous in memory with begin < end.
 *
 * The pressure is interpolated in logarithm, so it must be positive.
 *
 * @param atm A span of atmospheric points
 * @param altitudes The altitude grid
 * @param altitude_extrapolation The way that extrapolation should be done
 * @param top_of_atmosphere The top of the atmosphere altitude
 * @return Field 
 */
Field atm_from_profile(const std::span<const Point>     &atm,
                       const AscendingGrid              &altitudes,
                       const InterpolationExtrapolation &altitude_extrapolation,
                       const Numeric                    &top_of_atmosphere = NAN);

/** Extends the atmosphere by adding a new point at the given pressure
 * 
 * The new point is created by interpolating the neighbouring points. The altitude
 * grid for this extenstion is from the pressure profile of the atmosphere.
 * 
 * @param atm The profile to extend
 * @param extrapolation_type The type of extrapolation to use
 * @param new_pressure The new pressure to add
 * @param logarithmic If true, the pressure is treated as a logarithmic coordinate, otherwise it is treated as a linear coordinate
 */
void extend_in_pressure(std::vector<Point>              &atm,
                        const Numeric                   &new_pressure,
                        const InterpolationExtrapolation extrapolation_type = InterpolationExtrapolation::Nearest,
                        const bool                       logarithmic        = true);
}  // namespace Atm

using AtmKeyVal         = Atm::KeyVal;
using AtmField          = Atm::Field;
using AtmPoint          = Atm::Point;
using ArrayOfAtmPoint   = Array<AtmPoint>;
using AtmFunctionalData = Atm::FunctionalData;
using AtmData           = Atm::Data;
using AtmModelField     = Atm::ModelField;
using AtmModelValues    = Atm::ModelValues;

using AtmKeyedFlatWeights               = Atm::KeyedFlatWeights;
using ArrayOfAtmKeyedFlatWeights        = Array<AtmKeyedFlatWeights>;
using ArrayOfArrayOfAtmKeyedFlatWeights = Array<ArrayOfAtmKeyedFlatWeights>;

template <> struct xml_io_stream_name<AtmKeyVal> {
  static constexpr std::string_view name = "AtmKeyVal"sv;
};

bool operator==(const AtmKeyVal &, AtmKey);
bool operator==(AtmKey, const AtmKeyVal &);
bool operator==(const AtmKeyVal &, const SpeciesEnum &);
bool operator==(const SpeciesEnum &, const AtmKeyVal &);
bool operator==(const AtmKeyVal &, const QuantumLevelIdentifier &);
bool operator==(const QuantumLevelIdentifier &, const AtmKeyVal &);
bool operator==(const ScatteringSpeciesProperty &, const AtmKeyVal &);

template <> struct std::formatter<AtmKeyVal> {
  format_tags tags;

  [[nodiscard]] constexpr auto &inner_fmt() { return *this; }

  [[nodiscard]] constexpr const auto &inner_fmt() const { return *this; }

  constexpr std::format_parse_context::iterator parse(std::format_parse_context &ctx) {
    return parse_format_tags(tags, ctx);
  }

  [[nodiscard]] std::string to_string(const AtmKeyVal &v) const;

  template <class FmtContext> FmtContext::iterator format(const AtmKeyVal &v, FmtContext &ctx) const {
    return tags.format(ctx, to_string(v));
  }
};

template <> struct std::formatter<AtmPoint> {
  format_tags tags;

  [[nodiscard]] constexpr auto &inner_fmt() { return *this; }
  [[nodiscard]] constexpr auto &inner_fmt() const { return *this; }

  constexpr std::format_parse_context::iterator parse(std::format_parse_context &ctx) {
    std::format_parse_context::iterator v = parse_format_tags(tags, ctx);
    tags.newline                          = not tags.newline;
    return v;
  }

  [[nodiscard]] std::string to_string(const AtmPoint &v) const;

  template <class FmtContext> FmtContext::iterator format(const AtmPoint &v, FmtContext &ctx) const {
    return tags.format(ctx, to_string(v));
  }
};

template <> struct std::formatter<Atm::Data> {
  format_tags tags;

  [[nodiscard]] constexpr auto &inner_fmt() { return *this; }
  [[nodiscard]] constexpr auto &inner_fmt() const { return *this; }

  constexpr std::format_parse_context::iterator parse(std::format_parse_context &ctx) {
    return parse_format_tags(tags, ctx);
  }

  template <class FmtContext> FmtContext::iterator format(const Atm::Data &v, FmtContext &ctx) const {
    if (tags.short_str) return tags.format(ctx, v.data);

    const std::string_view sep = tags.sep();
    if (tags.help) tags.add_if_bracket(ctx, "["sv);
    tags.format(ctx, v.data);

    if (tags.help) {
      tags.format(ctx, sep);
      tags.add_if_bracket(ctx, "["sv);
      tags.format(ctx, v.alt_upp, sep, v.alt_low, sep, v.lat_upp, sep, v.lat_low, sep, v.lon_upp, sep, v.lon_low);
      tags.add_if_bracket(ctx, "]]"sv);
    }

    return ctx.out();
  }
};

template <> struct std::formatter<AtmField> {
  format_tags tags;

  [[nodiscard]] constexpr auto &inner_fmt() { return *this; }
  [[nodiscard]] constexpr auto &inner_fmt() const { return *this; }

  constexpr std::format_parse_context::iterator parse(std::format_parse_context &ctx) {
    std::format_parse_context::iterator v = parse_format_tags(tags, ctx);
    tags.newline                          = not tags.newline;
    return v;
  }

  [[nodiscard]] std::string to_string(const AtmField &v) const;

  template <class FmtContext> FmtContext::iterator format(const AtmField &v, FmtContext &ctx) const {
    return tags.format(ctx, to_string(v));
  }
};

using SpeciesEnumVectors = std::unordered_map<SpeciesEnum, Vector>;
