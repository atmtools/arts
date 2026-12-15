#include "atm_field.h"

#include <arts_omp.h>
#include <compare.h>
#include <configtypes.h>
#include <debug.h>
#include <enumsFieldComponent.h>
#include <field_concepts.h>
#include <field_interp.h>
#include <functional_atm_field_interp.h>
#include <functional_list.h>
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
//! The state of functional data is that of the struct it is, if it is one with a state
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
void log_scale(FlatWeights &weights, const ConstVectorView x) {
  Numeric ln_v = 0.0;
  for (const auto &[j, w] : weights) ln_v += w * std::log(x[j]);
  const Numeric v = std::exp(ln_v);
  for (auto &[j, w] : weights) w *= v / x[j];
}

const GeodeticField3 &checked(const GeodeticField3 &f) {
  if (not f.ok())
    arts::user_error(
        "The atmospheric field data shape {:B,} does not match its grid sizes {:B,}", f.data.shape(), f.shape());
  return f;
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

//! The value of the irregular data at a point, log interpolated if the data is
Numeric irregular_value(const Data &d, const IrregularSphericalData3 &f, Numeric alt, Numeric lat, Numeric lon) {
  const auto w = std::get<1>(f.grids).weights({lat, lon});
  return std::visit(
      [&](const auto &a) {
        return d.log_interpolation ? lagrange_interp::interp<lagrange_interp::log_transform>(f.data, a, w)
                                   : lagrange_interp::interp(f.data, a, w);
      },
      interp::altlag(std::get<0>(f.grids), alt));
}

/** The values, value(i) = the value at point i, or the flat weights, weights(i) = those of point i, of the data at
 * the points
 */
void values_(VectorView            value,
             const Data           &d,
             const GeodeticField3 &x,
             ConstVectorView       alt,
             ConstVectorView       lat,
             ConstVectorView       lon) {
  const GeodeticField3 &gf3 = checked(x);
  const auto           &p   = valid_points(d, alt, lat, lon);

  VectorView v = field_interp::value_buffer(p.index.size());
  std::apply([&](const auto &...l) { field_interp::values(v, gf3.data, d.log_interpolation, l...); }, lags(gf3, p));

  for (Size i = 0; i < alt.size(); i++) value[i] = 0.0;
  for (Size k = 0; k < p.index.size(); k++) value[p.index[k]] = v[k];
}

void values_(VectorView                     value,
             const Data                    &d,
             const IrregularSphericalData3 &x,
             ConstVectorView                alt,
             ConstVectorView                lat,
             ConstVectorView                lon) {
  const IrregularSphericalData3 &f = checked(x);
  const auto                    &p = valid_points(d, alt, lat, lon);

  for (Size i = 0; i < alt.size(); i++) value[i] = 0.0;
  for (Size k = 0; k < p.index.size(); k++) value[p.index[k]] = irregular_value(d, f, p.x[0][k], p.x[1][k], p.x[2][k]);
}

//! A constant has no limits, so it is the same everywhere
void values_(VectorView value, const Data &, const Numeric num, ConstVectorView, ConstVectorView, ConstVectorView) {
  value = num;
}

//! Functional data has no limits, so its coordinates are never extrapolated
void values_(VectorView value,
             const Data &,
             const FunctionalData &fd,
             ConstVectorView       alt,
             ConstVectorView       lat,
             ConstVectorView       lon) {
  const Index N = alt.size();
  if (N == 0) return;
  value = list_values(fd(alt, lat, lon), N);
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

  if (d.log_interpolation) {
    for (Size k = 0; k < p.index.size(); k++) log_scale(point(k), gf3.data.view_as(gf3.data.size()));
  }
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
        interp::altlag(std::get<0>(f.grids), p.x[0][k]));
    if (d.log_interpolation) log_scale(w, f.data.view_as(f.data.size()));
  }
}

//! A constant has no limits, so it is the same everywhere; it is the same with and without log interpolation
void weights_(auto &&weights, const Data &, const Numeric, ConstVectorView alt, ConstVectorView, ConstVectorView) {
  for (Size i = 0; i < alt.size(); i++) weights(i).emplace_back(0, 1.0);
}

//! Functional data is not log interpolated and has no limits; its weights are those of its own state, if it has one
void weights_(auto &&weights,
              const Data &,
              const FunctionalData &f,
              ConstVectorView       alt,
              ConstVectorView       lat,
              ConstVectorView       lon) {
  for (Size i = 0; i < alt.size(); i++) weights(i).append_range(ternary::get_w(f.f, alt[i], lat[i], lon[i]));
}
}  // namespace

void Data::at(VectorView values, ConstVectorView alt, ConstVectorView lat, ConstVectorView lon) const {
  if (values.size() != alt.size())
    arts::user_error("Cannot compute {} values of the atmospheric data at {} points", values.size(), alt.size());

  std::visit([&](const auto &d) { values_(values, *this, d, alt, lat, lon); }, data);
}

Numeric Data::at(const Numeric alt, const Numeric lat, const Numeric lon) const {
  Numeric value{};
  std::visit(
      [&](const auto &d) {
        values_(VectorView{value}, *this, d, ConstVectorView{alt}, ConstVectorView{lat}, ConstVectorView{lon});
      },
      data);
  return value;
}

Numeric Data::at(const Vector3 pos) const { return at(pos[0], pos[1], pos[2]); }

void Data::flat_weight(std::vector<FlatWeights> &weights,
                       ConstVectorView           alt,
                       ConstVectorView           lat,
                       ConstVectorView           lon) const {
  weights.resize(alt.size());
  for (auto &w : weights) w.clear();
  std::visit(
      [&](const auto &d) { weights_([&](Size i) -> FlatWeights & { return weights[i]; }, *this, d, alt, lat, lon); },
      data);
}

void Data::flat_weight(FlatWeights &weights, const Numeric alt, const Numeric lat, const Numeric lon) const {
  weights.clear();
  std::visit(
      [&](const auto &d) {
        weights_([&](Size) -> FlatWeights & { return weights; },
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

Vector ModelField::operator()(ConstVectorView, ConstVectorView, ConstVectorView) const {
  arts::user_error("The data of a model is evaluated by its atmospheric field only, as the model reads its data");
}

namespace {
//! The model of the data, if it is the data of a model
const ModelField *model_of(const Data &data) {
  const auto *f = data.get_if<FunctionalData>();
  return f == nullptr ? nullptr : ternary::target<ModelField>(f->f);
}

//! The values of the data of the key of the field at the positions, into values, with the key in the error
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

/** As values_at, and the derivatives of the values with respect to the stored values of the field, into derivatives
 *
 * The derivatives of the data of a model are those that the model gives with its values, in the same call; those of
 * other data are its flat weights, with weights as their buffer.
 */
void derivatives_at(VectorView                     values,
                    std::vector<KeyedFlatWeights> &derivatives,
                    std::vector<FlatWeights>      &weights,
                    const Field                   &field,
                    const Data                    &data,
                    ConstVectorView                alt,
                    ConstVectorView                lat,
                    ConstVectorView                lon,
                    const auto                    &key) try {
  const Size n = alt.size();

  if (const ModelField *model = model_of(data)) {
    ModelValues x = model->model(alt, lat, lon, field, true);
    values        = list_values(std::move(x.values), n);
    if (x.derivatives.size() != n)
      arts::user_error("The model gave the derivatives at {} points, but there are {} points", x.derivatives.size(), n);
    derivatives = std::move(x.derivatives);
    return;
  }

  data.at(values, alt, lat, lon);
  data.flat_weight(weights, alt, lat, lon);
  derivatives.resize(n);
  for (Size i = 0; i < n; i++) {
    derivatives[i].clear();
    for (const auto &[j, w] : weights[i]) derivatives[i].emplace_back(KeyVal{key}, j, w);
  }
} catch (std::exception &e) {
  throw std::runtime_error(arts::format("Error while getting the derivatives of key {}: {}", key, e.what()));
}

//! The points of Field::at, and, unless derivatives is nullptr, the derivatives of the values of the keys
Array<Point> points_at(const Field                                &field,
                       ConstVectorView                             alt,
                       ConstVectorView                             lat,
                       ConstVectorView                             lon,
                       std::vector<std::vector<KeyedFlatWeights>> *derivatives,
                       std::span<const KeyVal>                     keys) {
  for (const Numeric a : alt) {
    if (a > field.top_of_atmosphere)
      arts::user_error(
          "Cannot get values above the top of the atmosphere, which is at: {}"
          " m.\nYour max input altitude is: {} m.",
          field.top_of_atmosphere,
          a);
  }

  static_assert(
      sizeof(AtmField) == sizeof(std::unordered_map<AtmKey, Data>) * 5 + sizeof(Numeric),
      "The loops below must be over all keys, a size change of AtmField indicates that the number of keys have changed");

  if (derivatives != nullptr) {
    for (const KeyVal &key : keys) {
      if (not field.contains(key))
        arts::user_error("The derivatives of {} are asked for, but it is not in the atmospheric field", key);
    }
    derivatives->resize(keys.size());
  }

  // The isotopologue ratios of the points are those of the field only, see atm_fieldInit
  Array<Point> out(alt.size(), Point{IsoRatioOption::None});
  for (auto &point : out) {
    point.specs.reserve(field.specs.size());
    point.isots.reserve(field.isots.size());
    point.nlte.reserve(field.nlte.size());
    point.ssprops.reserve(field.ssprops.size());
  }

  Vector                   values(alt.size());
  std::vector<FlatWeights> weights;
  const auto               fill = [&](const auto &map) {
    for (auto &[key, data] : map) {
      const auto k = derivatives == nullptr ? keys.end() : stdr::find(keys, KeyVal{key});
      if (k == keys.end()) {
        values_at(values, field, data, alt, lat, lon, key);
      } else {
        derivatives_at(values, (*derivatives)[k - keys.begin()], weights, field, data, alt, lat, lon, key);
      }
      for (Size i = 0; i < alt.size(); i++) out[i][key] = values[i];
    }
  };

  fill(field.other);
  fill(field.specs);
  fill(field.isots);
  fill(field.nlte);
  fill(field.ssprops);

  return out;
}
}  // namespace

Array<Point> Field::at(ConstVectorView alt, ConstVectorView lat, ConstVectorView lon) const try {
  return points_at(*this, alt, lat, lon, nullptr, {});
}
ARTS_METHOD_ERROR_CATCH

Array<Point> Field::at(ConstVectorView                             alt,
                       ConstVectorView                             lat,
                       ConstVectorView                             lon,
                       std::vector<std::vector<KeyedFlatWeights>> &derivatives,
                       std::span<const KeyVal>                     keys) const try {
  return points_at(*this, alt, lat, lon, &derivatives, keys);
}
ARTS_METHOD_ERROR_CATCH

Point Field::at(const Numeric alt, const Numeric lat, const Numeric lon) const try {
  return std::move(at(ConstVectorView{alt}, ConstVectorView{lat}, ConstVectorView{lon}).front());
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
