#pragma once

#include <matpack.h>
#include <xml.h>
#include <xml_io_stream_functional.h>

#include <functional>
#include <span>
#include <variant>

using NumericQuaternary = std::function<Numeric(Numeric, Numeric, Numeric, Numeric)>;

using SpectralGeodetic3Functional =
    std::function<Vector(ConstVectorView, ConstVectorView, ConstVectorView, ConstVectorView)>;

namespace quaternary {
//! A function of 4 numbers as a function of lists of them: the function at each quadruple of the lists
struct SpectralGeodetic3FunctionalNumeric {
  NumericQuaternary f{};

  Vector operator()(ConstVectorView, ConstVectorView, ConstVectorView, ConstVectorView) const;
};
}  // namespace quaternary

template <> struct xml_io_stream_name<quaternary::SpectralGeodetic3FunctionalNumeric> {
  static constexpr std::string_view name = "SpectralGeodetic3FunctionalNumeric";
};

template <> struct xml_io_stream_aggregate<quaternary::SpectralGeodetic3FunctionalNumeric> {
  static constexpr bool value = true;
};

template <> struct xml_io_stream_name<SpectralGeodetic3Functional> {
  constexpr static std::string_view name = "SpectralGeodetic3Functional"sv;
};

template <> struct xml_io_stream_functional<SpectralGeodetic3Functional> {
  using func_t    = Vector (*)(std::span<const Numeric>,
                               std::span<const Numeric>,
                               std::span<const Numeric>,
                               std::span<const Numeric>);
  using structs_t = std::variant<quaternary::SpectralGeodetic3FunctionalNumeric>;
  static constexpr std::array<func_t*, 0> funcs{};
};

//! The XML IO is defined in functional_numeric_quaternary.cpp, the only place it is instantiated
template <> struct xml_io_stream<SpectralGeodetic3Functional>
    : xml_io_stream_function_declaration<SpectralGeodetic3Functional> {};
extern template struct xml_io_stream_function_declaration<SpectralGeodetic3Functional>;

template <> struct std::formatter<NumericQuaternary> {
  format_tags tags;

  [[nodiscard]] constexpr auto& inner_fmt() { return *this; }

  [[nodiscard]] constexpr const auto& inner_fmt() const { return *this; }

  constexpr std::format_parse_context::iterator parse(std::format_parse_context& ctx) {
    return parse_format_tags(tags, ctx);
  }

  template <class FmtContext> FmtContext::iterator format(const NumericQuaternary&, FmtContext& ctx) const {
    return tags.format(ctx, "<numeric-quaternary>"sv);
  }
};

template <> struct std::formatter<SpectralGeodetic3Functional> {
  format_tags tags;

  [[nodiscard]] constexpr auto& inner_fmt() { return *this; }

  [[nodiscard]] constexpr const auto& inner_fmt() const { return *this; }

  constexpr std::format_parse_context::iterator parse(std::format_parse_context& ctx) {
    return parse_format_tags(tags, ctx);
  }

  template <class FmtContext> FmtContext::iterator format(const SpectralGeodetic3Functional&, FmtContext& ctx) const {
    return tags.format(ctx, "<spectral-geodetic3-functional>"sv);
  }
};
