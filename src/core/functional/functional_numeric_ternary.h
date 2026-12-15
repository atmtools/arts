#pragma once

#include <xml.h>
#include <xml_io_stream_functional.h>

#include "functional_altitude_profile.h"
#include "functional_atm_field.h"
#include "functional_atm_mag_field.h"
#include "functional_atm_pressure_field.h"
#include "functional_gravity.h"

using NumericTernary = std::function<Numeric(Numeric, Numeric, Numeric)>;

using Geodetic3Functional = std::function<Vector(ConstVectorView, ConstVectorView, ConstVectorView)>;

namespace ternary {
struct Geodetic3FunctionalNumeric {
  NumericTernary f{};

  Vector operator()(ConstVectorView, ConstVectorView, ConstVectorView) const;
};

//! Method that returns the x-value for retrieval from a NumericTernary
ConstVectorView get_xc(const NumericTernary& f);

//! Method that returns the x-value for retrieval from a NumericTernary
VectorView get_xm(NumericTernary& f);

//! Method that returns the scaling-value for retrieval from a NumericTernary
std::vector<std::pair<Index, Numeric>> get_w(const NumericTernary& f, Numeric alt, Numeric lat, Numeric lon);

//! As for a NumericTernary, of the struct the list function is, or of the function its Geodetic3FunctionalNumeric holds
ConstVectorView get_xc(const Geodetic3Functional& f);

//! As for a NumericTernary, of the struct the list function is, or of the function its Geodetic3FunctionalNumeric holds
VectorView get_xm(Geodetic3Functional& f);

//! As for a NumericTernary, of the struct the list function is, or of the function its Geodetic3FunctionalNumeric holds
std::vector<std::pair<Index, Numeric>> get_w(const Geodetic3Functional& f, Numeric alt, Numeric lat, Numeric lon);

//! The struct T that the list function is, or that the function of its Geodetic3FunctionalNumeric is, or nullptr
template <typename T> const T* target(const Geodetic3Functional& f) {
  if (const T* ptr = f.template target<T>(); ptr != nullptr) return ptr;
  if (const auto* numeric = f.template target<Geodetic3FunctionalNumeric>(); numeric != nullptr)
    return numeric->f.template target<T>();
  return nullptr;
}

}  // namespace ternary

template <> struct xml_io_stream_name<NumericTernary> {
  constexpr static std::string_view name = "NumericTernary"sv;
};

template <> struct xml_io_stream_functional<NumericTernary> {
  using func_t    = Numeric (*)(Numeric, Numeric, Numeric);
  using structs_t = std::variant<Atm::IGRF,
                                 Atm::SchmidthLegendre,
                                 Atm::HydrostaticPressure,
                                 Atm::MagnitudeField,
                                 Atm::RigidPlanetRotation,
                                 EllipsoidGravity,
                                 AltitudeProfile>;
  static constexpr std::array<func_t*, 0> funcs{};
};

//! The XML IO is defined in functional_numeric_ternary.cpp, the only place it is instantiated
template <> struct xml_io_stream<NumericTernary> : xml_io_stream_function_declaration<NumericTernary> {};
extern template struct xml_io_stream_function_declaration<NumericTernary>;

template <> struct xml_io_stream_name<ternary::Geodetic3FunctionalNumeric> {
  static constexpr std::string_view name = "Geodetic3FunctionalNumeric";
};

template <> struct xml_io_stream_aggregate<ternary::Geodetic3FunctionalNumeric> {
  static constexpr bool value = true;
};

template <> struct xml_io_stream_name<Geodetic3Functional> {
  constexpr static std::string_view name = "Geodetic3Functional"sv;
};

template <> struct xml_io_stream_functional<Geodetic3Functional> {
  using func_t    = Vector (*)(std::span<const Numeric>, std::span<const Numeric>, std::span<const Numeric>);
  using structs_t = std::variant<ternary::Geodetic3FunctionalNumeric,
                                 Atm::IGRF,
                                 Atm::SchmidthLegendre,
                                 Atm::HydrostaticPressure,
                                 Atm::MagnitudeField,
                                 Atm::RigidPlanetRotation,
                                 EllipsoidGravity,
                                 AltitudeProfile>;
  static constexpr std::array<func_t*, 0> funcs{};
};

//! The XML IO is defined in functional_numeric_ternary.cpp, the only place it is instantiated
template <> struct xml_io_stream<Geodetic3Functional> : xml_io_stream_function_declaration<Geodetic3Functional> {};
extern template struct xml_io_stream_function_declaration<Geodetic3Functional>;

template <> struct std::formatter<NumericTernary> {
  format_tags tags;

  [[nodiscard]] constexpr auto& inner_fmt() { return *this; }

  [[nodiscard]] constexpr const auto& inner_fmt() const { return *this; }

  constexpr std::format_parse_context::iterator parse(std::format_parse_context& ctx) {
    return parse_format_tags(tags, ctx);
  }

  template <class FmtContext> FmtContext::iterator format(const NumericTernary&, FmtContext& ctx) const {
    return tags.format(ctx, "<numeric-ternary>"sv);
  }
};

template <> struct std::formatter<Geodetic3Functional> {
  format_tags tags;

  [[nodiscard]] constexpr auto& inner_fmt() { return *this; }

  [[nodiscard]] constexpr const auto& inner_fmt() const { return *this; }

  constexpr std::format_parse_context::iterator parse(std::format_parse_context& ctx) {
    return parse_format_tags(tags, ctx);
  }

  template <class FmtContext> FmtContext::iterator format(const Geodetic3Functional&, FmtContext& ctx) const {
    return tags.format(ctx, "<geodetic-functional>"sv);
  }
};
