#pragma once

#include <matpack.h>

namespace geodesy {
struct distance_lag_t {
  static constexpr bool runtime = true;

  Vector             data;
  std::vector<Index> indx;

  [[nodiscard]] Index size() const;
  void                resize(Size N);
};

struct irregular_spherical_grid_t {
  using value_type = Vector2;

  std::vector<value_type> grid;

  [[nodiscard]] Size           size() const;
  void                         weights(const value_type& a, distance_lag_t& ret) const;
  [[nodiscard]] distance_lag_t weights(const value_type& a) const;
};

struct irregular_spherical_data_t {
  Vector                                           data;
  std::tuple<irregular_spherical_grid_t>           grids;
  String                                           data_name;
  static constexpr std::array<std::string_view, 1> grid_names{"latlon"};

  void                  check() const;
  [[nodiscard]] Numeric interp(const Vector2& a) const;
};

struct irregular_spherical_altitude_data_t {
  Matrix                                                data;
  std::tuple<AscendingGrid, irregular_spherical_grid_t> grids;
  String                                                data_name;
  static constexpr std::array<std::string_view, 2>      grid_names{"altitude", "latlon"};

  void                  check() const;
  [[nodiscard]] Numeric interp(const Numeric alt, const Vector2& a) const;
};

struct irregular_spherical_spectral_data_t {
  Matrix                                           data;
  std::tuple<FreqGrid, irregular_spherical_grid_t> grids;
  String                                           data_name;
  static constexpr std::array<std::string_view, 2> grid_names{"frequency", "latlon"};

  void                  check() const;
  [[nodiscard]] Numeric interp(const Numeric freq, const Vector2& a) const;
  void                  interp(VectorView out, const ConstVectorView freq, const Vector2& a) const;
};

struct irregular_spherical_spectral_altitude_data_t {
  Tensor3                                                         data;
  std::tuple<FreqGrid, AscendingGrid, irregular_spherical_grid_t> grids;
  String                                                          data_name;
  static constexpr std::array<std::string_view, 3>                grid_names{"frequency", "altitude", "latlon"};

  void                  check() const;
  [[nodiscard]] Numeric interp(const Numeric freq, const Numeric alt, const Vector2& a) const;
  void                  interp(VectorView out, const ConstVectorView freq, const Numeric alt, const Vector2& a) const;
};
}  // namespace geodesy

using IrregularSphericalGrid = geodesy::irregular_spherical_grid_t;

using IrregularGeodeticData2 = geodesy::irregular_spherical_data_t;
using IrregularGeodeticData3 = geodesy::irregular_spherical_altitude_data_t;

using IrregularSpectralGeodeticData2 = geodesy::irregular_spherical_spectral_data_t;
using IrregularSpectralGeodeticData3 = geodesy::irregular_spherical_spectral_altitude_data_t;

template <> struct std::formatter<geodesy::distance_lag_t> {
  format_tags tags;

  [[nodiscard]] constexpr auto& inner_fmt() { return *this; }
  [[nodiscard]] constexpr auto& inner_fmt() const { return *this; }

  constexpr std::format_parse_context::iterator parse(std::format_parse_context& ctx) {
    return parse_format_tags(tags, ctx);
  }

  template <class FmtContext> FmtContext::iterator format(const geodesy::distance_lag_t& v, FmtContext& ctx) const {
    return tags.format(ctx, v.data, tags.sep(), v.indx);
  }
};

template <> struct std::formatter<IrregularSphericalGrid> {
  std::formatter<std::vector<Vector2>> tags;

  [[nodiscard]] constexpr auto& inner_fmt() { return tags; }
  [[nodiscard]] constexpr auto& inner_fmt() const { return tags; }

  constexpr std::format_parse_context::iterator parse(std::format_parse_context& ctx) { return tags.parse(ctx); }

  template <class FmtContext> FmtContext::iterator format(const IrregularSphericalGrid& v, FmtContext& ctx) const {
    return tags.format(v.grid, ctx);
  }
};

template <> struct std::formatter<IrregularGeodeticData2> {
  format_tags tags;

  [[nodiscard]] constexpr auto& inner_fmt() { return *this; }
  [[nodiscard]] constexpr auto& inner_fmt() const { return *this; }

  constexpr std::format_parse_context::iterator parse(std::format_parse_context& ctx) {
    return parse_format_tags(tags, ctx);
  }

  template <class FmtContext> FmtContext::iterator format(const IrregularGeodeticData2& v, FmtContext& ctx) const {
    return tags.format(ctx, v.data, tags.sep(), v.grids, tags.sep(), v.data_name);
  }
};

template <> struct std::formatter<IrregularGeodeticData3> {
  format_tags tags;

  [[nodiscard]] constexpr auto& inner_fmt() { return *this; }
  [[nodiscard]] constexpr auto& inner_fmt() const { return *this; }

  constexpr std::format_parse_context::iterator parse(std::format_parse_context& ctx) {
    return parse_format_tags(tags, ctx);
  }

  template <class FmtContext> FmtContext::iterator format(const IrregularGeodeticData3& v, FmtContext& ctx) const {
    return tags.format(ctx, v.data, tags.sep(), v.grids, tags.sep(), v.data_name);
  }
};

template <> struct std::formatter<IrregularSpectralGeodeticData2> {
  format_tags tags;

  [[nodiscard]] constexpr auto& inner_fmt() { return *this; }
  [[nodiscard]] constexpr auto& inner_fmt() const { return *this; }

  constexpr std::format_parse_context::iterator parse(std::format_parse_context& ctx) {
    return parse_format_tags(tags, ctx);
  }

  template <class FmtContext>
  FmtContext::iterator format(const IrregularSpectralGeodeticData2& v, FmtContext& ctx) const {
    return tags.format(ctx, v.data, tags.sep(), v.grids, tags.sep(), v.data_name);
  }
};

template <> struct std::formatter<IrregularSpectralGeodeticData3> {
  format_tags tags;

  [[nodiscard]] constexpr auto& inner_fmt() { return *this; }
  [[nodiscard]] constexpr auto& inner_fmt() const { return *this; }

  constexpr std::format_parse_context::iterator parse(std::format_parse_context& ctx) {
    return parse_format_tags(tags, ctx);
  }

  template <class FmtContext>
  FmtContext::iterator format(const IrregularSpectralGeodeticData3& v, FmtContext& ctx) const {
    return tags.format(ctx, v.data, tags.sep(), v.grids, tags.sep(), v.data_name);
  }
};

template <> struct xml_io_stream<IrregularSphericalGrid> {
  constexpr static std::string_view type_name = "IrregularSphericalGrid"sv;

  static void write(std::ostream&                 os,
                    const IrregularSphericalGrid& x,
                    bofstream*                    pbofs = nullptr,
                    std::string_view              name  = ""sv);

  static void read(std::istream& is, IrregularSphericalGrid& x, bifstream* pbifs = nullptr);
};

template <> struct xml_io_stream<IrregularGeodeticData2> {
  constexpr static std::string_view type_name = "IrregularGeodeticData2"sv;

  static void write(std::ostream&                 os,
                    const IrregularGeodeticData2& x,
                    bofstream*                    pbofs = nullptr,
                    std::string_view              name  = ""sv);

  static void read(std::istream& is, IrregularGeodeticData2& x, bifstream* pbifs = nullptr);
};

template <> struct xml_io_stream<IrregularGeodeticData3> {
  constexpr static std::string_view type_name = "IrregularGeodeticData3"sv;

  static void write(std::ostream&                 os,
                    const IrregularGeodeticData3& x,
                    bofstream*                    pbofs = nullptr,
                    std::string_view              name  = ""sv);

  static void read(std::istream& is, IrregularGeodeticData3& x, bifstream* pbifs = nullptr);
};

template <> struct xml_io_stream<IrregularSpectralGeodeticData2> {
  constexpr static std::string_view type_name = "IrregularSpectralGeodeticData2"sv;

  static void write(std::ostream&                         os,
                    const IrregularSpectralGeodeticData2& x,
                    bofstream*                            pbofs = nullptr,
                    std::string_view                      name  = ""sv);

  static void read(std::istream& is, IrregularSpectralGeodeticData2& x, bifstream* pbifs = nullptr);
};

template <> struct xml_io_stream<IrregularSpectralGeodeticData3> {
  constexpr static std::string_view type_name = "IrregularSpectralGeodeticData3"sv;

  static void write(std::ostream&                         os,
                    const IrregularSpectralGeodeticData3& x,
                    bofstream*                            pbofs = nullptr,
                    std::string_view                      name  = ""sv);

  static void read(std::istream& is, IrregularSpectralGeodeticData3& x, bifstream* pbifs = nullptr);
};
