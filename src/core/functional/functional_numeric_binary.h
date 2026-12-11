#pragma once

#include <matpack.h>
#include <xml.h>
#include <xml_io_stream_functional.h>

#include <functional>
#include <span>
#include <variant>

#include "functional_polyfit.h"

using NumericBinary = std::function<Numeric(Numeric, Numeric)>;

using Geodetic2Functional = std::function<Vector(ConstVectorView, ConstVectorView)>;

namespace binary {
//! A function of 2 numbers as a function of lists of them: the function at each pair of the lists
struct Geodetic2FunctionalNumeric {
  NumericBinary f{};

  Vector operator()(ConstVectorView, ConstVectorView) const;
};
}  // namespace binary

template <> struct xml_io_stream_name<binary::Geodetic2FunctionalNumeric> {
  static constexpr std::string_view name = "Geodetic2FunctionalNumeric";
};

template <> struct xml_io_stream_aggregate<binary::Geodetic2FunctionalNumeric> {
  static constexpr bool value = true;
};

template <> struct xml_io_stream_name<Geodetic2Functional> {
  constexpr static std::string_view name = "Geodetic2Functional"sv;
};

//! Also the function of the transformations of x given y, such as of the error targets, which share its type
template <> struct xml_io_stream_functional<Geodetic2Functional> {
  using func_t    = Vector (*)(std::span<const Numeric>, std::span<const Numeric>);
  using structs_t = std::variant<binary::Geodetic2FunctionalNumeric, polyfit_t, polyinv_t>;
  static constexpr std::array<func_t*, 0> funcs{};
};

//! The XML IO is defined in functional_numeric_binary.cpp, the only place it is instantiated
template <> struct xml_io_stream<Geodetic2Functional> : xml_io_stream_function_declaration<Geodetic2Functional> {};
extern template struct xml_io_stream_function_declaration<Geodetic2Functional>;

template <> struct std::formatter<NumericBinary> {
  format_tags tags;

  [[nodiscard]] constexpr auto& inner_fmt() { return *this; }

  [[nodiscard]] constexpr const auto& inner_fmt() const { return *this; }

  constexpr std::format_parse_context::iterator parse(std::format_parse_context& ctx) {
    return parse_format_tags(tags, ctx);
  }

  template <class FmtContext> FmtContext::iterator format(const NumericBinary&, FmtContext& ctx) const {
    return tags.format(ctx, "<numeric-binary>"sv);
  }
};

template <> struct std::formatter<Geodetic2Functional> {
  format_tags tags;

  [[nodiscard]] constexpr auto& inner_fmt() { return *this; }

  [[nodiscard]] constexpr const auto& inner_fmt() const { return *this; }

  constexpr std::format_parse_context::iterator parse(std::format_parse_context& ctx) {
    return parse_format_tags(tags, ctx);
  }

  template <class FmtContext> FmtContext::iterator format(const Geodetic2Functional&, FmtContext& ctx) const {
    return tags.format(ctx, "<geodetic2-functional>"sv);
  }
};
