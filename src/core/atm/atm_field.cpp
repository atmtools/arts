#include "atm_field.h"

#include <arts_omp.h>
#include <compare.h>
#include <configtypes.h>
#include <debug.h>
#include <enumsFieldComponent.h>
#include <field_concepts.h>
#include <functional_atm_field_interp.h>
#include <hitran_species.h>
#include <isotopologues.h>
#include <matpack.h>
#include <physics_funcs.h>

#include <algorithm>
#include <exception>
#include <limits>
#include <optional>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <variant>
#include <vector>

#include "lagrange_interp.h"

bool AtmPoint::zero_wind() const noexcept { return stdr::all_of(wind, Cmp::eq<0>()); }

Vector3 AtmPoint::effective_wind() const noexcept { return {wind[0] + rot_u, wind[1], wind[2]}; }

bool AtmPoint::zero_mag() const noexcept { return stdr::all_of(mag, Cmp::eq<0>()); }

bool Atm::is_wind(const Atm::KeyVal &key) {
  return std::visit(
      []<typename T>(const T &v) {
        if constexpr (std::same_as<T, AtmKey>) {
          return v == AtmKey::wind_u or v == AtmKey::wind_v or v == AtmKey::wind_w;
        } else {
          return false;
        }
      },
      key);
}

bool Atm::is_temperature(const Atm::KeyVal &key) {
  return std::visit(
      []<typename T>(const T &v) {
        if constexpr (std::same_as<T, AtmKey>) {
          return v == AtmKey::t;
        } else {
          return false;
        }
      },
      key);
}

namespace {
//! Dimensions of one grid point, or without a grid, are always taken at their nearest value
void adjust_(Atm::Data &d, const GeodeticField3 &field) {
  using enum InterpolationExtrapolation;
  if (field.grid<0>().size() == 1) d.alt_upp = d.alt_low = Nearest;
  if (field.grid<1>().size() == 1) d.lat_upp = d.lat_low = Nearest;
  if (field.grid<2>().size() == 1) d.lon_upp = d.lon_low = Nearest;
}

void adjust_(Atm::Data &d, const IrregularSphericalData3 &field) {
  using enum InterpolationExtrapolation;
  if (std::get<0>(field.grids).size() == 1) d.alt_upp = d.alt_low = Nearest;
  d.lat_upp = d.lat_low = d.lon_upp = d.lon_low = Nearest;
}

void adjust_(Atm::Data &d, const Numeric &) {
  using enum InterpolationExtrapolation;
  d.alt_upp = d.alt_low = d.lat_upp = d.lat_low = d.lon_upp = d.lon_low = Nearest;
}

void adjust_(Atm::Data &d, const Atm::FunctionalData &) {
  using enum InterpolationExtrapolation;
  d.alt_upp = d.alt_low = d.lat_upp = d.lat_low = d.lon_upp = d.lon_low = Nearest;
}
}  // namespace

void Atm::Data::adjust_interpolation_extrapolation() {
  std::visit([this](const auto &x) { adjust_(*this, x); }, data);
}

AtmKey to_wind(const String &x) {
  switch (to<FieldComponent>(x)) {
    case FieldComponent::u: return AtmKey::wind_u;
    case FieldComponent::v: return AtmKey::wind_v;
    case FieldComponent::w: return AtmKey::wind_w;
  }
  std::unreachable();
}

AtmKey to_mag(const String &x) {
  switch (to<FieldComponent>(x)) {
    case FieldComponent::u: return AtmKey::mag_u;
    case FieldComponent::v: return AtmKey::mag_v;
    case FieldComponent::w: return AtmKey::mag_w;
  }
  std::unreachable();
}

Numeric AtmPoint::number_density() const { return ::number_density(pressure, temperature); }

Numeric AtmPoint::number_density(const SpeciesEnum &spec) const {
  if (spec == "AIR"_spec) return number_density();

  return specs.at(spec) * number_density();
}

Numeric AtmPoint::number_density(const SpeciesIsotope &spec) const {
  return isots.at(spec) * number_density(spec.spec);
}

Numeric AtmPoint::operator[](SpeciesEnum x) const try { return specs.at(x); } catch (std::out_of_range &) {
  arts::user_error("Species VMR not found: \"{}\"", toString<1>(x));
}

Numeric AtmPoint::operator[](const SpeciesIsotope &x) const try { return isots.at(x); } catch (std::out_of_range &) {
  arts::user_error("Isotopologue ratio not found: \"{}\"", x);
}

Numeric AtmPoint::operator[](const QuantumLevelIdentifier &x) const try {
  return nlte.at(x);
} catch (std::out_of_range &) { arts::user_error("QuantumLevelIdentifier not found: \"{}\"", x); }

Numeric AtmPoint::operator[](const ScatteringSpeciesProperty &x) const try {
  return ssprops.at(x);
} catch (std::out_of_range &) { arts::user_error("ScatteringSpeciesProperty not found: \"{}\"", x); }

Numeric AtmPoint::operator[](AtmKey x) const {
  switch (x) {
    case AtmKey::t:      return temperature;
    case AtmKey::p:      return pressure;
    case AtmKey::wind_u: return wind[0];
    case AtmKey::wind_v: return wind[1];
    case AtmKey::wind_w: return wind[2];
    case AtmKey::mag_u:  return mag[0];
    case AtmKey::mag_v:  return mag[1];
    case AtmKey::mag_w:  return mag[2];
    case AtmKey::rot_u:  return rot_u;
  }
  std::unreachable();
}

Numeric &AtmPoint::operator[](SpeciesEnum x) { return specs[x]; }

Numeric &AtmPoint::operator[](const SpeciesIsotope &x) { return isots[x]; }

Numeric &AtmPoint::operator[](const QuantumLevelIdentifier &x) { return nlte[x]; }

Numeric &AtmPoint::operator[](const ScatteringSpeciesProperty &x) { return ssprops[x]; }

Numeric &AtmPoint::operator[](AtmKey x) {
  switch (x) {
    case AtmKey::t:      return temperature;
    case AtmKey::p:      return pressure;
    case AtmKey::wind_u: return wind[0];
    case AtmKey::wind_v: return wind[1];
    case AtmKey::wind_w: return wind[2];
    case AtmKey::mag_u:  return mag[0];
    case AtmKey::mag_v:  return mag[1];
    case AtmKey::mag_w:  return mag[2];
    case AtmKey::rot_u:  return rot_u;
  }
  std::unreachable();
}

std::pair<Numeric, Numeric> AtmPoint::levels(const QuantumIdentifier &band) const {
  return {operator[](band.lower()), operator[](band.upper())};
}

namespace Atm {
Point::Point(const IsoRatioOption isots_key) {
  switch (isots_key) {
    case IsoRatioOption::Builtin: {
      const SpeciesIsotopologueRatios x = Species::isotopologue_ratiosInitFromBuiltin();
      for (Index i = 0; i < x.maxsize; i++) {
        if (Species::Isotopologues[i].is_joker()) continue;
        if (Species::Isotopologues[i].is_predefined()) continue;
        isots[Species::Isotopologues[i]] = x.data[i];
      }
    } break;
    case IsoRatioOption::Hitran: {
      const SpeciesIsotopologueRatios x = Hitran::isotopologue_ratios();
      for (Index i = 0; i < x.maxsize; i++) {
        if (Species::Isotopologues[i].is_joker()) continue;
        if (Species::Isotopologues[i].is_predefined()) continue;
        isots[Species::Isotopologues[i]] = x.data[i];
      }
    } break;
    case IsoRatioOption::None:
    default:                   break;
  }
}

Field::Field(const IsoRatioOption isots_key) {
  switch (isots_key) {
    case IsoRatioOption::Builtin: {
      const SpeciesIsotopologueRatios x = Species::isotopologue_ratiosInitFromBuiltin();
      for (Index i = 0; i < x.maxsize; i++) {
        if (Species::Isotopologues[i].is_joker()) continue;
        if (Species::Isotopologues[i].is_predefined()) continue;
        isots[Species::Isotopologues[i]] = x.data[i];
      }
    } break;
    case IsoRatioOption::Hitran: {
      const SpeciesIsotopologueRatios x = Hitran::isotopologue_ratios();
      for (Index i = 0; i < x.maxsize; i++) {
        if (Species::Isotopologues[i].is_joker()) continue;
        if (Species::Isotopologues[i].is_predefined()) continue;
        isots[Species::Isotopologues[i]] = x.data[i];
      }
    } break;
    case IsoRatioOption::None: break;
  }
}

Field::Field() : Field(IsoRatioOption::Builtin) {}
Point::Point() : Point(IsoRatioOption::Builtin) {}

Field::Field(const Field &)                = default;
Field::Field(Field &&) noexcept            = default;
Field &Field::operator=(const Field &)     = default;
Field &Field::operator=(Field &&) noexcept = default;
Point::Point(Numeric p, Numeric t) : pressure(p), temperature(t) {}
Point::Point(const Point &)                = default;
Point::Point(Point &&) noexcept            = default;
Point &Point::operator=(const Point &)     = default;
Point &Point::operator=(Point &&) noexcept = default;
Data::Data()                               = default;
Data::Data(const Data &)                   = default;
Data::Data(Data &&) noexcept               = default;
Data &Data::operator=(const Data &)        = default;
Data &Data::operator=(Data &&) noexcept    = default;

bool Field::contains(const AtmKey &key) const { return other.contains(key); }

bool Field::contains(const SpeciesEnum &key) const { return specs.contains(key); }

bool Field::contains(const SpeciesIsotope &key) const { return isots.contains(key); }

bool Field::contains(const QuantumLevelIdentifier &key) const { return nlte.contains(key); }

bool Field::contains(const ScatteringSpeciesProperty &key) const { return ssprops.contains(key); }

bool Field::contains(const KeyVal &key) const {
  return std::visit([this](auto &x) { return contains(x); }, key);
}

bool Point::contains(const KeyVal &key) const {
  return std::visit([this](auto &x) { return has(x); }, key);
}

Numeric Point::mean_mass(SpeciesEnum s) const {
  Numeric ratio = 0.0;
  Numeric mass  = 0.0;
  for (auto &[isot, this_ratio] : isots) {
    if (isot.spec == s and not(isot.is_predefined() or isot.is_joker())) {
      ratio += this_ratio;
      mass  += this_ratio * isot.mass;
    }
  }

  if (ratio == 0) arts::user_error("Cannot find a ratio for the mean mass of species \"{}\"", toString<1>(s));

  return mass / ratio;
}

Numeric Point::mean_mass() const {
  Numeric vmr  = 0.0;
  Numeric mass = 0.0;
  for (auto &[spec, this_vmr] : specs) {
    vmr += this_vmr;
    if (this_vmr != 0.0) { mass += this_vmr * mean_mass(spec); }
  }

  if (vmr == 0) arts::user_error("Cannot find a ratio for the mean mass of the atmosphere");

  return mass / vmr;
}

std::vector<KeyVal> Point::keys(
    bool keep_basic, bool keep_specs, bool keep_isots, bool keep_nlte, bool keep_ssprops) const {
  std::vector<KeyVal> out;
  out.reserve(size());

  if (keep_basic) {
    for (auto &a : enumtyps::AtmKeyTypes) out.emplace_back(a);
  }

  if (keep_specs) {
    for (auto &a : specs) out.emplace_back(a.first);
  }

  if (keep_nlte) {
    for (auto &a : nlte) out.emplace_back(a.first);
  }

  if (keep_ssprops) {
    for (auto &a : ssprops) out.emplace_back(a.first);
  }

  if (keep_isots) {
    for (auto &a : isots) out.emplace_back(a.first);
  }
  return out;
}

Index Point::nspec() const { return static_cast<Index>(specs.size()); }

Index Point::npart() const { return static_cast<Index>(ssprops.size()); }

Index Point::nisot() const { return static_cast<Index>(isots.size()); }

Index Point::nnlte() const { return static_cast<Index>(nlte.size()); }

Index Point::size() const { return nspec() + nnlte() + nother() + npart() + nisot(); }

Size Field::nspec() const { return specs.size(); }

Size Field::nisot() const { return isots.size(); }

Size Field::npart() const { return ssprops.size(); }

Size Field::nnlte() const { return nlte.size(); }

Size Field::nother() const { return other.size(); }

Size Field::size() const { return nspec() + nnlte() + nother() + npart() + nisot(); }

namespace {
String data_type_(const GeodeticField3 &) { return "GeodeticField3"; }
String data_type_(const IrregularSphericalData3 &) { return "IrregularSphericalData3"; }
String data_type_(const Numeric &) { return "Numeric"; }
String data_type_(const FunctionalData &) { return "FunctionalData"; }
}  // namespace

String Data::data_type() const {
  return std::visit([](const auto &x) { return data_type_(x); }, data);
}

namespace {
struct Limits {
  Numeric alt_low{std::numeric_limits<Numeric>::lowest()};
  Numeric alt_upp{std::numeric_limits<Numeric>::max()};
  Numeric lat_low{std::numeric_limits<Numeric>::lowest()};
  Numeric lat_upp{std::numeric_limits<Numeric>::max()};
  Numeric lon_low{std::numeric_limits<Numeric>::lowest()};
  Numeric lon_upp{std::numeric_limits<Numeric>::max()};
};

struct ComputeLimit {
  InterpolationExtrapolation type{InterpolationExtrapolation::Linear};
  Numeric                    alt, lat, lon;
};

Limits find_limits(const Numeric &) { return {}; }

Limits find_limits(const FunctionalData &) { return {}; }

Limits find_limits(const GeodeticField3 &gf3) {
  if (gf3.grid<0>().empty() or gf3.grid<1>().empty() or gf3.grid<2>().empty())
    arts::user_error("Cannot interpolate the atmospheric field data with an empty grid, its grid sizes are {:B,}",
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
  if (alt.empty()) arts::user_error("Cannot interpolate the atmospheric field data with an empty altitude grid");
  return {.alt_low = alt.front(), .alt_upp = alt.back()};
}

template <Index poly_alt, Index poly_lat, Index poly_lon> struct interp_helper {
  using AltLag = lagrange_interp::lag_t<poly_alt>;
  using LatLag = lagrange_interp::lag_t<poly_lat>;
  using LonLag = lagrange_interp::lag_t<poly_lon, lagrange_interp::loncross>;

  Array<AltLag> lags_alt;
  Array<LatLag> lags_lat;
  Array<LonLag> lags_lon;

  constexpr interp_helper(const Vector &alt_grid,
                          const Vector &lat_grid,
                          const Vector &lon_grid,
                          const Vector &alt,
                          const Vector &lat,
                          const Vector &lon)
      : lags_alt(lagrange_interp::make_lags<poly_alt>(alt_grid, alt, -1, "Altitude")),
        lags_lat(lagrange_interp::make_lags<poly_lat>(lat_grid, lat, -1, "Latitude")),
        lags_lon(lagrange_interp::make_lags<poly_lon, lagrange_interp::loncross>(lon_grid, lon, -1, "Longitude")) {}

  Vector operator()(const Tensor3 &data) const { return flat_interp(data, lags_alt, lags_lat, lags_lon); }
};

template <Index poly_alt, Index poly_lat, Index poly_lon>
interp_helper<poly_alt, poly_lat, poly_lon> tvec_interpgrid(const Vector &alt_grid,
                                                            const Vector &lat_grid,
                                                            const Vector &lon_grid,
                                                            const Vector &alt,
                                                            const Vector &lat,
                                                            const Vector &lon) {
  using Interpolater = interp_helper<poly_alt, poly_lat, poly_lon>;
  return Interpolater(alt_grid, lat_grid, lon_grid, alt, lat, lon);
}

template <Index poly_alt, Index poly_lat, Index poly_lon>
Array<std::array<std::pair<Index, Numeric>, 8>> tvec_interpgrid_weights(const Vector &alt_grid,
                                                                        const Vector &lat_grid,
                                                                        const Vector &lon_grid,
                                                                        const Vector &alt,
                                                                        const Vector &lat,
                                                                        const Vector &lon) {
  const auto interpolater = tvec_interpgrid<poly_alt, poly_lat, poly_lon>(alt_grid, lat_grid, lon_grid, alt, lat, lon);

  constexpr auto                                  v0 = std::pair<Index, Numeric>{0, 0.};
  constexpr std::array                            v{v0, v0, v0, v0, v0, v0, v0, v0};
  Array<std::array<std::pair<Index, Numeric>, 8>> out(alt.size(), v);

  const Size n = lat_grid.size();
  const Size m = lon_grid.size();

  for (Size i = 0; i < alt.size(); i++) {
    const Size alt0 = interpolater.lags_alt[i].pos * m * n;
    const Size lat0 = interpolater.lags_lat[i].pos * m;
    const Size lon0 = interpolater.lags_lon[i].pos;

    Size j = 0;
    for (Size idx0 = 0; idx0 < 1 + poly_alt; idx0++) {
      for (Size idx1 = 0; idx1 < 1 + poly_lat; idx1++) {
        for (Size idx2 = 0; idx2 < 1 + poly_lon; idx2++) {
          out[i][j].first = alt0 + lat0 + lon0 + idx0 * n * m + idx1 * m + idx2;
          out[i][j].second =
              interpolater.lags_alt[i].lx[idx0] * interpolater.lags_lat[i].lx[idx1] * interpolater.lags_lon[i].lx[idx2];
          ++j;
        }
      }
    }
  }

  return out;
}

template <Index poly_alt, Index poly_lat, Index poly_lon> Vector tvec_interp(const Tensor3 &v,
                                                                             const Vector  &alt_grid,
                                                                             const Vector  &lat_grid,
                                                                             const Vector  &lon_grid,
                                                                             const Vector  &alt,
                                                                             const Vector  &lat,
                                                                             const Vector  &lon) {
  const auto interpolater = tvec_interpgrid<poly_alt, poly_lat, poly_lon>(alt_grid, lat_grid, lon_grid, alt, lat, lon);
  return interpolater(v);
}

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
}  // namespace

bool Point::is_lte() const noexcept { return nlte.empty(); }

namespace {
template <class Key, class T, class Hash, class KeyEqual, class Allocator>
std::vector<AtmKey> get_keys(const std::unordered_map<Key, T, Hash, KeyEqual, Allocator> &map) {
  std::vector<Key> out(map.size());
  std::transform(map.begin(), map.end(), out.begin(), [](auto &v) { return v.first; });
  return out;
}
}  // namespace

std::vector<KeyVal> Field::keys() const {
  std::vector<KeyVal> out;
  out.reserve(size());

  for (const auto &a : other) out.emplace_back(a.first);
  for (const auto &a : specs) out.emplace_back(a.first);
  for (const auto &a : isots) out.emplace_back(a.first);
  for (const auto &a : nlte) out.emplace_back(a.first);
  for (const auto &a : ssprops) out.emplace_back(a.first);

  return out;
}

void Point::check() {
  const auto isnan = [](Numeric v) { return std::isnan(v); };

  std::vector<std::string> errors;

  if (not(pressure >= 0.0)) { errors.emplace_back(arts::format(" - Bad pressure: {}", pressure)); }

  if (not(temperature >= 0.0)) { errors.emplace_back(arts::format(" - Bad temperature: {}", temperature)); }

  if (stdr::any_of(wind, isnan)) {
    errors.emplace_back(arts::format(" - Bad wind field [wind_u, wind_v, wind_w]: {:B,}", wind));
  }

  if (stdr::any_of(mag, isnan)) {
    errors.emplace_back(arts::format(" - Bad magnetic field [mag_u, mag_v, mag_w]: {:B,}", mag));
  }

  if (std::isnan(rot_u)) { errors.emplace_back(arts::format(" - Bad rotation rot_u: {}", rot_u)); }

  if (stdr::any_of(specs | stdv::values, isnan) or stdr::any_of(specs | stdv::values, Cmp::lt(0.0))) {
    errors.emplace_back(arts::format(" - Bad species VMR: {:NB,}", specs));
  }

  if (stdr::any_of(isots | stdv::values, isnan) or stdr::any_of(isots | stdv::values, Cmp::lt(0.0))) {
    errors.emplace_back(arts::format(" - Bad isotopologue ratio: {:NB,}", isots));
  }

  if (stdr::any_of(nlte | stdv::values, isnan) or stdr::any_of(nlte | stdv::values, Cmp::lt(0.0))) {
    errors.emplace_back(arts::format(" - Bad non-LTE ratio: {:NB,}", nlte));
  }

  if (stdr::any_of(ssprops | stdv::values, isnan)) {
    errors.emplace_back(arts::format(" - Bad scattering species property: {:NB,}", ssprops));
  }

  if (not errors.empty()) {
    throw std::runtime_error(arts::format("Invalid AtmPoint:\n {}", errors | stdv::transform([](const std::string &s) {
                                                                      return s + '\n';
                                                                    }) | stdr::to<std::vector<String>>()));
  }
}

Data &Field::operator[](const AtmKey &key) { return other[key]; }

Data &Field::operator[](const SpeciesEnum &key) { return specs[key]; }

Data &Field::operator[](const SpeciesIsotope &key) { return isots[key]; }

Data &Field::operator[](const QuantumLevelIdentifier &key) { return nlte[key]; }

Data &Field::operator[](const ScatteringSpeciesProperty &key) { return ssprops[key]; }

Data &Field::operator[](const KeyVal &key) {
  return std::visit([this](auto &key) -> Data & { return this->operator[](key); }, key);
}

const Data &Field::operator[](const AtmKey &key) const { return other.at(key); }

const Data &Field::operator[](const SpeciesEnum &key) const { return specs.at(key); }

const Data &Field::operator[](const SpeciesIsotope &key) const { return isots.at(key); }

const Data &Field::operator[](const QuantumLevelIdentifier &key) const { return nlte.at(key); }

const Data &Field::operator[](const ScatteringSpeciesProperty &key) const { return ssprops.at(key); }

const Data &Field::operator[](const KeyVal &key) const {
  return std::visit([this](auto &key) -> const Data & { return this->operator[](key); }, key);
}

Numeric Point::operator[](const KeyVal &k) const {
  return std::visit([this](auto &key) { return this->operator[](key); }, k);
}

Numeric &Point::operator[](const KeyVal &k) {
  return std::visit([this](auto &key) -> Numeric & { return const_cast<Point *>(this)->operator[](key); }, k);
}

namespace {
ConstVectorView flat_view_(const GeodeticField3 &x) { return x.data.view_as(x.data.size()); }
ConstVectorView flat_view_(const IrregularSphericalData3 &x) { return x.data.view_as(x.data.size()); }
ConstVectorView flat_view_(const Numeric &x) { return ConstVectorView{x}; }
ConstVectorView flat_view_(const FunctionalData &x) { return ternary::get_xc(x.f); }

VectorView flat_view_(GeodeticField3 &x) { return x.data.view_as(x.data.size()); }
VectorView flat_view_(IrregularSphericalData3 &x) { return x.data.view_as(x.data.size()); }
VectorView flat_view_(Numeric &x) { return VectorView{x}; }
VectorView flat_view_(FunctionalData &x) { return ternary::get_xm(x.f); }
}  // namespace

ConstVectorView Data::flat_view() const {
  return std::visit([](const auto &x) -> ConstVectorView { return flat_view_(x); }, data);
}

VectorView Data::flat_view() {
  return std::visit([](auto &x) -> VectorView { return flat_view_(x); }, data);
}

namespace {
//! The derivative of the log-interpolated value v = exp(sum w ln x) by a stored x is w v / x
void log_scale(std::vector<std::pair<Index, Numeric>> &weights, const ConstVectorView x) {
  Numeric ln_v = 0.0;
  for (const auto &[j, w] : weights) ln_v += w * std::log(x[j]);
  const Numeric v = std::exp(ln_v);
  for (auto &[j, w] : weights) w *= v / x[j];
}

void flat_weight_(std::vector<std::pair<Index, Numeric>> &weights,
                  const GeodeticField3                   &data,
                  Numeric                                 alt,
                  Numeric                                 lat,
                  Numeric                                 lon,
                  bool                                    log) {
  interp::flat_weight(weights, data, alt, lat, lon);
  if (log) log_scale(weights, data.data.view_as(data.data.size()));
}

void flat_weight_(std::vector<std::pair<Index, Numeric>> &weights,
                  const IrregularSphericalData3          &data,
                  Numeric                                 alt,
                  Numeric                                 lat,
                  Numeric                                 lon,
                  bool                                    log) {
  data.check();
  const auto  w = std::get<1>(data.grids).weights({lat, lon});
  const Index n = static_cast<Index>(std::get<1>(data.grids).size());

  std::visit(
      [&](const auto &al) {
        for (Index i = 0; i < al.size(); i++) {
          for (Index j = 0; j < w.size(); j++) weights.emplace_back(al.indx[i] * n + w.indx[j], al.data[i] * w.data[j]);
        }
      },
      interp::altlag(std::get<0>(data.grids), alt));

  if (log) log_scale(weights, data.data.view_as(data.data.size()));
}

//! The value is the same with and without log interpolation
void flat_weight_(std::vector<std::pair<Index, Numeric>> &weights, Numeric, Numeric, Numeric, Numeric, bool) {
  weights.emplace_back(0, 1.0);
}

//! Functional data is not log interpolated
void flat_weight_(std::vector<std::pair<Index, Numeric>> &weights,
                  const FunctionalData                   &f,
                  Numeric                                 alt,
                  Numeric                                 lat,
                  Numeric                                 lon,
                  bool) {
  weights.append_range(ternary::get_w(f.f, alt, lat, lon));
}
}  // namespace

void Data::flat_weight(std::vector<std::pair<Index, Numeric>> &weights,
                       const Numeric                           alt,
                       const Numeric                           lat,
                       const Numeric                           lon) const {
  weights.clear();

  const auto pos = extrapolated(*this, alt, lat, lon);
  if (not pos) return;

  std::visit([&](auto &v) { flat_weight_(weights, v, (*pos)[0], (*pos)[1], (*pos)[2], log_interpolation); }, data);
}

void Data::flat_weight(std::vector<std::pair<Index, Numeric>> &weights, const Vector3 pos) const {
  flat_weight(weights, pos[0], pos[1], pos[2]);
}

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

void Data::regrid(const AscendingGrid &alt, const LatGrid &lat, const LonGrid &lon) {
  GeodeticField3 new_data{.data_name  = "regridded_data",
                          .data       = Tensor3(alt.size(), lat.size(), lon.size()),
                          .grid_names = {"alt", "lat", "lon"},
                          .grids      = {alt, lat, lon}};

  std::string error{};

#pragma omp parallel for if (not arts_omp_in_parallel()) collapse(3)
  for (Size i = 0; i < alt.size(); ++i) {
    for (Size j = 0; j < lat.size(); ++j) {
      for (Size k = 0; k < lon.size(); ++k) {
        try {
          new_data[i, j, k] = at(alt[i], lat[j], lon[k]);
        } catch (std::exception &e) {
#pragma omp critical
          if (error.empty()) error = e.what();
        }
      }
    }
  }

  if (not error.empty()) arts::user_error("Error during regridding: {}", error);

  data = std::move(new_data);
}

Data::Data(Numeric x) : data(x) { adjust_interpolation_extrapolation(); }

Data::Data(GeodeticField3 x) : data(std::move(x)) { adjust_interpolation_extrapolation(); }

Data::Data(IrregularSphericalData3 x) : data(std::move(x)) { adjust_interpolation_extrapolation(); }

Data::Data(FunctionalData x) : data(std::move(x)) { adjust_interpolation_extrapolation(); }

Data &Data::operator=(Numeric x) {
  data = x;
  adjust_interpolation_extrapolation();
  return *this;
}

Data &Data::operator=(GeodeticField3 x) {
  data = std::move(x);
  adjust_interpolation_extrapolation();
  return *this;
}

Data &Data::operator=(IrregularSphericalData3 x) {
  data = std::move(x);
  adjust_interpolation_extrapolation();
  return *this;
}

Data &Data::operator=(FunctionalData x) {
  data = std::move(x);
  adjust_interpolation_extrapolation();
  return *this;
}
}  // namespace Atm

namespace {
template <Atm::KeyType T> constexpr bool cmp(const AtmKeyVal &keyval, const T &key) {
  const auto *ptr = std::get_if<T>(&keyval);
  return ptr and *ptr == key;
}
}  // namespace

bool operator==(const AtmKeyVal &keyval, AtmKey key) { return cmp(keyval, key); }

bool operator==(AtmKey key, const AtmKeyVal &keyval) { return cmp(keyval, key); }

bool operator==(const AtmKeyVal &keyval, const SpeciesEnum &key) { return cmp(keyval, key); }

bool operator==(const SpeciesEnum &key, const AtmKeyVal &keyval) { return cmp(keyval, key); }

bool operator==(const AtmKeyVal &keyval, const QuantumLevelIdentifier &key) { return cmp(keyval, key); }

bool operator==(const QuantumLevelIdentifier &key, const AtmKeyVal &keyval) { return cmp(keyval, key); }

bool operator==(const ScatteringSpeciesProperty &key, const AtmKeyVal &keyval) { return cmp(keyval, key); }

namespace Atm {
namespace interp {
template <lagrange_interp::value_transformer transform>
Numeric get(const IrregularSphericalData3 &f, const Numeric alt, const Numeric lat, const Numeric lon) {
  f.check();
  const auto w = std::get<1>(f.grids).weights({lat, lon});
  return std::visit([&data = f.data, &w](const auto &al) { return lagrange_interp::interp<transform>(data, al, w); },
                    altlag(std::get<0>(f.grids), alt));
}

namespace {
struct PositionalNumeric {
  const FieldData &data;
  const Numeric    alt;
  const Numeric    lat;
  const Numeric    lon;
  const bool       log;

  operator Numeric() const {
    if (log) {
      return std::visit([&](auto &d) { return get<lagrange_interp::log_transform>(d, alt, lat, lon); }, data);
    }

    return std::visit([&](auto &d) { return get<lagrange_interp::value_identity>(d, alt, lat, lon); }, data);
  }
};
}  // namespace
}  // namespace interp

Numeric Data::at(const Numeric alt, const Numeric lat, const Numeric lon) const {
  const auto pos = extrapolated(*this, alt, lat, lon);
  if (not pos) return 0.0;

  return interp::PositionalNumeric{
      .data = data, .alt = (*pos)[0], .lat = (*pos)[1], .lon = (*pos)[2], .log = log_interpolation};
}

Numeric Data::at(const Vector3 pos) const { return at(pos[0], pos[1], pos[2]); }

namespace {
Numeric point_at_error(const Data &data, const Numeric alt, const Numeric lat, const Numeric lon, const auto &key) try {
  return data.at(alt, lat, lon);
} catch (std::exception &e) {
  throw std::runtime_error(arts::format("Error while getting value for key {}: {}", key, e.what()));
}
}  // namespace

Point Field::at(const Numeric alt, const Numeric lat, const Numeric lon) const try {
  if (alt > top_of_atmosphere)
    arts::user_error(
        "Cannot get values above the top of the atmosphere, which is at: {}"
        " m.\nYour max input altitude is: {} m.",
        top_of_atmosphere,
        alt);

  Point out;

  static_assert(
      sizeof(AtmField) == sizeof(std::unordered_map<AtmKey, Data>) * 5 + sizeof(Numeric),
      "The loops below must be over all keys, a size change of AtmField indicates that the number of keys have changed");
  out.specs.reserve(specs.size());
  out.isots.reserve(isots.size());
  out.nlte.reserve(nlte.size());
  out.ssprops.reserve(ssprops.size());

  for (auto &[key, data] : other) { out[key] = point_at_error(data, alt, lat, lon, key); }

  for (auto &[key, data] : specs) { out[key] = point_at_error(data, alt, lat, lon, key); }

  for (auto &[key, data] : isots) { out[key] = point_at_error(data, alt, lat, lon, key); }

  for (auto &[key, data] : nlte) { out[key] = point_at_error(data, alt, lat, lon, key); }

  for (auto &[key, data] : ssprops) { out[key] = point_at_error(data, alt, lat, lon, key); }

  return out;
}
ARTS_METHOD_ERROR_CATCH

Point Field::at(const Vector3 pos) const try { return at(pos[0], pos[1], pos[2]); }

ARTS_METHOD_ERROR_CATCH
}  // namespace Atm

std::string std::formatter<AtmKeyVal>::to_string(const AtmKeyVal &v) const {
  std::string out;
  return std::visit([fmt = tags.get_format_args()](
                        const auto &val) { return arts::vformat(fmt.c_str(), std::make_format_args(val)); },
                    v);
}

bool Atm::pressure_is_increasing(const std::span<const Point> &atm) {
  if (atm.size() < 2) arts::user_error("Must have at least two atmospheric points");

  const auto begin = atm.begin();
  const auto end   = atm.end();

  const bool pressure_increasing = begin->pressure < next(begin)->pressure;

  if (pressure_increasing) {
    for (auto it = begin; it != end - 1; it = next(it)) {
      if (it->pressure >= next(it)->pressure) arts::user_error("Pressure is not consistently increasing");
    }
  } else {
    for (auto it = begin; it != end - 1; it = next(it)) {
      if (not(it->pressure >= next(it)->pressure)) arts::user_error("Pressure is not consistently decreasing");
    }
  }

  return pressure_increasing;
}

AtmField Atm::atm_from_profile(const std::span<const Point>     &atm,
                               const AscendingGrid              &altitudes,
                               const InterpolationExtrapolation &alt_extrap,
                               const Numeric                    &top_of_atmosphere) {
  using std::distance;
  using std::next;

  const Size N = altitudes.size();

  if (N != atm.size()) arts::user_error("Inconsistent altitude grid size: {} != {}", N, atm.size());

  for (Size i = 0; i < N; i++) {
    if (not(atm[i].pressure > 0))
      arts::user_error(
          "The pressure must be positive, as it is interpolated in logarithm, but it is {} Pa at point {} of the profile",
          atm[i].pressure,
          i);
  }

  GeodeticField3 gf3{};
  gf3.grid<0>()     = altitudes;
  gf3.grid<1>()     = Vector{0.0};
  gf3.grid<2>()     = Vector{0.0};
  gf3.gridname<0>() = "Altitude";
  gf3.gridname<1>() = "Latitude";
  gf3.gridname<2>() = "Longitude";
  gf3.data.resize(N, 1, 1);

  Atm::Data data;
  data.alt_low = alt_extrap;
  data.alt_upp = alt_extrap;
  data.lat_low = InterpolationExtrapolation::Nearest;
  data.lat_upp = InterpolationExtrapolation::Nearest;
  data.lon_low = InterpolationExtrapolation::Nearest;
  data.lon_upp = InterpolationExtrapolation::Nearest;

  AtmField out;

  if (pressure_is_increasing(atm)) {
    for (auto &key : atm.front().keys()) {
      for (Size i = 0; i < atm.size(); i++) {
        // Add from ending
        gf3.data[N - 1 - i, 0, 0] = atm[i][key];
      }

      gf3.data_name = arts::format("{}", key);
      data.data     = gf3;
      out[key]      = data;
    }
  } else {
    for (auto &key : atm.front().keys()) {
      for (Size i = 0; i < atm.size(); i++) {
        // Add from beginning
        gf3.data[i, 0, 0] = atm[i][key];
      }

      gf3.data_name = arts::format("{}", key);
      data.data     = gf3;
      out[key]      = data;
    }
  }

  // Pressure falls exponentially with altitude, so it is interpolated in logarithm, as when it is read from file
  out[AtmKey::p].log_interpolation = true;

  if (std::isnan(top_of_atmosphere)) {
    out.top_of_atmosphere = altitudes.back();
  } else {
    out.top_of_atmosphere = top_of_atmosphere;
  }

  return out;
}

void Atm::extend_in_pressure(ArrayOfAtmPoint                 &atm,
                             const Numeric                   &new_pressure,
                             const InterpolationExtrapolation extrapolation_type,
                             const bool                       logarithmic) {
  const bool pressure_increasing = pressure_is_increasing(atm);

  std::span<const AtmPoint>       prof;
  std::array<Numeric, 2>          bounds;
  ArrayOfAtmPoint::const_iterator pos;

  if (pressure_increasing) {
    auto up = stdr::lower_bound(atm, new_pressure, {}, &AtmPoint::pressure);
    auto lo = up - 1;

    if (lo <= atm.begin()) {
      lo = atm.begin();
      up = atm.begin() + 1;
    } else if (up >= atm.end()) {
      lo = atm.end() - 2;
      up = atm.end() - 1;
    }

    prof   = {lo, up + 1};
    bounds = {lo->pressure, up->pressure};

    if (new_pressure < bounds[0]) {
      pos = lo;
    } else if (new_pressure > bounds[1]) {
      pos = up + 1;
    } else {
      pos = up;
    }
  } else {
    auto lo = (stdr::lower_bound(atm | stdv::reverse, new_pressure, {}, &AtmPoint::pressure) + 1).base();
    auto up = lo - 1;

    if (lo >= atm.end()) {
      lo = atm.end() - 1;
      up = atm.end() - 2;
    } else if (up <= atm.begin()) {
      lo = atm.begin() + 1;
      up = atm.begin();
    }

    prof   = {up, lo + 1};
    bounds = {lo->pressure, up->pressure};

    if (new_pressure < bounds[0]) {
      pos = lo + 1;
    } else if (new_pressure > bounds[1]) {
      pos = up;
    } else {
      pos = lo;
    }
  }

  if (stdr::any_of(prof, Cmp::eq(new_pressure), &AtmPoint::pressure)) return;

  const AscendingGrid altitudes =
      logarithmic ? AscendingGrid{std::log(bounds[0]), std::log(bounds[1])} : AscendingGrid{bounds[0], bounds[1]};
  const Numeric palt              = logarithmic ? std::log(new_pressure) : new_pressure;
  const Numeric top_of_atmosphere = std::max(palt, altitudes.back());

  //! Use a fake 1D atmosphere to extend all the data
  auto p = atm.insert(pos, atm_from_profile(prof, altitudes, extrapolation_type, top_of_atmosphere).at(palt, 0, 0));
  p->pressure = new_pressure;
}

AtmField AtmField::gridded(const AscendingGrid &alt, const LatGrid &lat, const LonGrid &lon) const {
  AtmField out{IsoRatioOption::None};
  out.top_of_atmosphere = top_of_atmosphere;

  const Index nalt = alt.size();
  const Index nlat = lat.size();
  const Index nlon = lon.size();

  if (nalt * nlat * nlon == 0) arts::user_error("Must have a grid");

  if (alt.back() > top_of_atmosphere or lat.front() < -90 or lat.back() > 90 or lon.front() < -180 or lon.back() > 180)
    arts::user_error(R"(Error gridding the atmospheric field.

Top of atmosphere: {}
Altitude grid:     {:B,}
Latitude grid:     {:B,}
Longitude grid:    {:B,}

Altitude grid must be within the top of the atmosphere.
Latitude must be within -90 to 90 degrees.
Longitude must be within -180 to 180 degrees.
)",
                     top_of_atmosphere,
                     alt,
                     lat,
                     lon);

  GeodeticField3 gf3{
      .data_name  = "",
      .data       = Tensor3(nalt, nlat, nlon),
      .grid_names = {"Altitude", "Latitude", "Longitude"},
      .grids      = {alt, lat, lon},
  };

  for (auto key : keys()) {
    const auto &atm_data = operator[](key);

    gf3.data_name = arts::format("{}", key);

    std::string error;

#pragma omp parallel for collapse(3)
    for (Index i = 0; i < nalt; i++) {
      for (Index j = 0; j < nlat; j++) {
        for (Index k = 0; k < nlon; k++) {
          try {
            gf3[i, j, k] = atm_data.at(alt[i], lat[j], lon[k]);
          } catch (std::exception &e) {
#pragma omp critical
            if (error.empty()) error = e.what();
          }
        }
      }
    }

    if (not error.empty()) arts::user_error("Error for key {}:\n\n{}", key, error);

    auto &val = out[key];
    val.data  = gf3;
    val.adjust_interpolation_extrapolation();
  }

  return out;
}

Atm::Xarr::Xarr(const AtmField &atm, std::vector<Atm::Field::KeyVal> keys_)
    : toa(atm.top_of_atmosphere), keys(std::move(keys_)) {
  if (keys.empty()) keys = atm.keys();

  if (keys.empty()) {
    altitudes  = AscendingGrid{};
    latitudes  = LatGrid{};
    longitudes = LonGrid{};
    data       = Tensor4{};
    return;
  }

  {
    const auto &key      = keys.front();
    const auto &atm_data = atm[key].data;
    if (not std::holds_alternative<GeodeticField3>(atm_data))
      arts::user_error("Data for key {} is not a GeodeticField3", key);
    const auto &gf3 = std::get<GeodeticField3>(atm_data);

    altitudes  = gf3.grid<0>();
    latitudes  = gf3.grid<1>();
    longitudes = gf3.grid<2>();
    data.resize(keys.size(), altitudes.size(), latitudes.size(), longitudes.size());

    data[0] = gf3.data;
  }

  for (Size i = 1; i < keys.size(); i++) {
    const auto &key      = keys[i];
    const auto &atm_data = atm[key].data;
    if (not std::holds_alternative<GeodeticField3>(atm_data))
      arts::user_error("Data for key {} is not a GeodeticField3", key);
    const auto &gf3 = std::get<GeodeticField3>(atm_data);
    if (gf3.grid<0>() != altitudes.vec() or gf3.grid<1>() != latitudes.vec() or gf3.grid<2>() != longitudes.vec())
      arts::user_error(R"(Grids for key {0} is not the same as the first key (first key: {1})

Grids for {0}:
  Altitude:  {2:B,}
  Latitude:  {3:B,}
  Longitude: {4:B,}

Grids for {1}:
  Altitude:  {5:B,}
  Latitude:  {6:B,}
  Longitude: {7:B,}
)",
                       key,
                       keys.front(),
                       altitudes,
                       latitudes,
                       longitudes,
                       gf3.grid<0>(),
                       gf3.grid<1>(),
                       gf3.grid<2>());

    data[i] = gf3.data;
  }
}

std::string std::formatter<AtmPoint>::to_string(const AtmPoint &v) const {
  const std::string_view sep = tags.sep();

  std::string out = tags.vformat(R"("pressure": )"sv,
                                 v.pressure,
                                 sep,
                                 R"("temperature": )"sv,
                                 v.temperature,
                                 sep,
                                 R"("mag" :)"sv,
                                 v.mag,
                                 sep,
                                 R"("wind": )"sv,
                                 v.wind,
                                 sep,
                                 R"("rot_u": )"sv,
                                 v.rot_u,
                                 sep);

  if (tags.short_str) {
    out += tags.vformat(R"("SpeciesEnum": )"sv,
                        v.specs.size(),
                        sep,
                        R"("SpeciesIsotope": )"sv,
                        v.isots.size(),
                        sep,
                        R"("QuantumLevelIdentifier": )"sv,
                        v.nlte.size(),
                        sep,
                        R"("ScatteringSpeciesProperty": )"sv,
                        v.ssprops.size());

  } else {
    out += tags.vformat(R"("SpeciesEnum": )"sv,
                        v.specs,
                        sep,
                        R"("SpeciesIsotope": )"sv,
                        v.isots,
                        sep,
                        R"("QuantumLevelIdentifier": )"sv,
                        v.nlte,
                        sep,
                        R"("ScatteringSpeciesProperty": )"sv,
                        v.ssprops);
  }

  return tags.bracket ? ("{" + out + "}") : out;
}

std::string std::formatter<AtmField>::to_string(const AtmField &v) const {
  std::string out;

  if (tags.short_str) {
    const std::string_view sep = " "sv;

    out = tags.vformat(R"("top_of_atmosphere": )"sv,
                       v.top_of_atmosphere,
                       sep,
                       R"("Base": )"sv,
                       v.other.size(),
                       sep,
                       R"("SpeciesEnum": )"sv,
                       v.specs.size(),
                       sep,
                       R"("SpeciesIsotope": )"sv,
                       v.isots.size(),
                       sep,
                       R"("QuantumLevelIdentifier": )"sv,
                       v.nlte.size(),
                       sep,
                       R"("ScatteringSpeciesProperty": )"sv,
                       v.ssprops.size());
  } else {
    const std::string_view sep = tags.sep();

    out = tags.vformat(R"("top_of_atmosphere": )"sv,
                       v.top_of_atmosphere,
                       sep,
                       R"("Base": )"sv,
                       v.other,
                       sep,
                       R"("SpeciesEnum": )"sv,
                       v.specs,
                       sep,
                       R"("SpeciesIsotope": )"sv,
                       v.isots,
                       sep,
                       R"("QuantumLevelIdentifier": )"sv,
                       v.nlte,
                       sep,
                       R"("ScatteringSpeciesProperty": )"sv,
                       v.ssprops);
  }

  return tags.bracket ? ("{" + out + "}") : out;
}

static_assert(std::same_as<typename AtmField::KeyVal, AtmKeyVal>,
              "The order of arguments in the template of which Field inherits from is "
              "wrong.  KeyVal must be defined in the same way for this to work.");

static_assert(field<AtmField, AtmKeyVal, Numeric, Numeric, Numeric>,
              "The atmospheric field must satisfy the field concepts");
