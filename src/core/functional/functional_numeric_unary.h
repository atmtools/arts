#pragma once

#include <matpack.h>
#include <xml.h>
#include <xml_io_stream_functional.h>

#include <functional>
#include <span>
#include <variant>

using NumericUnary = std::function<Numeric(Numeric)>;

using UnaryFunctional = std::function<Vector(ConstVectorView)>;

//! Water equivalent saturation pressure [Pa] from temperature [K], by Murphy and Koop (2005)
struct WaterEquivalentPressureMK05 {
  //! Use the pressure over liquid water also below 0 C, otherwise over ice
  bool only_liquid{false};

  Numeric operator()(Numeric t) const;

  //! The pressures at all temperatures of the list
  Vector operator()(ConstVectorView) const;
};

namespace unary {
//! A function of one number as a function of a list of them: the function at each element of the list
struct UnaryFunctionalNumeric {
  NumericUnary f{};

  Vector operator()(ConstVectorView) const;
};
}  // namespace unary

template <> struct xml_io_stream_name<WaterEquivalentPressureMK05> {
  static constexpr std::string_view name = "WaterEquivalentPressureMK05"sv;
};

template <> struct xml_io_stream_aggregate<WaterEquivalentPressureMK05> {
  static constexpr bool value = true;
};

template <> struct xml_io_stream_functional<std::function<Numeric(Numeric)>> {
  using func_t    = Numeric (*)(Numeric);
  using structs_t = std::variant<WaterEquivalentPressureMK05>;
  static constexpr std::array<func_t*, 0> funcs{};
};

//! The XML IO is defined in functional_numeric_unary.cpp, the only place it is instantiated
template <> struct xml_io_stream<std::function<Numeric(Numeric)>>
    : xml_io_stream_function_declaration<std::function<Numeric(Numeric)>> {};
extern template struct xml_io_stream_function_declaration<std::function<Numeric(Numeric)>>;

template <> struct xml_io_stream_name<unary::UnaryFunctionalNumeric> {
  static constexpr std::string_view name = "UnaryFunctionalNumeric";
};

template <> struct xml_io_stream_aggregate<unary::UnaryFunctionalNumeric> {
  static constexpr bool value = true;
};

template <> struct xml_io_stream_name<UnaryFunctional> {
  constexpr static std::string_view name = "UnaryFunctional"sv;
};

template <> struct xml_io_stream_functional<UnaryFunctional> {
  using func_t    = Vector (*)(std::span<const Numeric>);
  using structs_t = std::variant<unary::UnaryFunctionalNumeric, WaterEquivalentPressureMK05>;
  static constexpr std::array<func_t*, 0> funcs{};
};

//! The XML IO is defined in functional_numeric_unary.cpp, the only place it is instantiated
template <> struct xml_io_stream<UnaryFunctional> : xml_io_stream_function_declaration<UnaryFunctional> {};
extern template struct xml_io_stream_function_declaration<UnaryFunctional>;

template <> struct std::formatter<NumericUnary> {
  format_tags tags;

  [[nodiscard]] constexpr auto& inner_fmt() { return *this; }

  [[nodiscard]] constexpr const auto& inner_fmt() const { return *this; }

  constexpr std::format_parse_context::iterator parse(std::format_parse_context& ctx) {
    return parse_format_tags(tags, ctx);
  }

  template <class FmtContext> FmtContext::iterator format(const NumericUnary&, FmtContext& ctx) const {
    return tags.format(ctx, "<numeric-unary>"sv);
  }
};

template <> struct std::formatter<UnaryFunctional> {
  format_tags tags;

  [[nodiscard]] constexpr auto& inner_fmt() { return *this; }

  [[nodiscard]] constexpr const auto& inner_fmt() const { return *this; }

  constexpr std::format_parse_context::iterator parse(std::format_parse_context& ctx) {
    return parse_format_tags(tags, ctx);
  }

  template <class FmtContext> FmtContext::iterator format(const UnaryFunctional&, FmtContext& ctx) const {
    return tags.format(ctx, "<unary-functional>"sv);
  }
};
