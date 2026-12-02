#include "irregular_spherical_grid.h"

#include <arts_constants.h>
#include <arts_conversions.h>
#include <functional_atm_field_interp.h>

#include <algorithm>

namespace geodesy {
[[nodiscard]] Index distance_lag_t::size() const { return data.size(); }

void distance_lag_t::resize(Size N) {
  data.resize(N);
  indx.resize(N);
  std::iota(indx.begin(), indx.end(), 0);
}

[[nodiscard]] Size irregular_spherical_grid_t::size() const { return grid.size(); }

void irregular_spherical_grid_t::weights(const value_type& a, distance_lag_t& ret) const {
  ret.resize(grid.size());

  if (grid.empty()) arts::user_error("irregular_spherical_grid_t: empty state");

  if (grid.size() == 1) {
    ret.data[0] = 1.0;
    return;
  }

  const auto to_weights = [a](const value_type& b) {
    using Conversion::sind, Conversion::cosd, Conversion::acosd, Math::pow2;
    return pow2(1.0 / acosd(std::clamp<Numeric>(
                          sind(b[0]) * sind(a[0]) + cosd(b[0]) * cosd(a[0]) * cosd(a[1] - b[1]), -1.0, 1.0)));
  };

  for (Size i = 0; i < size(); ++i) {
    ret.data[i] = to_weights(grid[i]);

    // inf -> data point is exactly at the query point, 1 / 0
    if (std::isinf(ret.data[i])) {
      ret.data    = 0;
      ret.data[i] = 1;
      return;
    }
  }

  ret.data /= sum(ret.data);
}

[[nodiscard]] distance_lag_t irregular_spherical_grid_t::weights(const value_type& a) const {
  distance_lag_t ret;
  weights(a, ret);
  return ret;
}

static_assert(lagrange_interp::lagrange_type<distance_lag_t>);

Numeric irregular_spherical_data_t::interp(const Vector2& a) const {
  return lagrange_interp::interp(data, std::get<0>(grids).weights(a));
}

Numeric irregular_spherical_altitude_data_t::interp(const Numeric alt, const Vector2& a) const {
  return std::visit([&](const auto& x) { return lagrange_interp::interp(data, x, std::get<1>(grids).weights(a)); },
                    Atm::interp::altlag(std::get<0>(grids), alt));
}

Numeric irregular_spherical_spectral_data_t::interp(const Numeric freq, const Vector2& a) const {
  return std::visit([&](const auto& x) { return lagrange_interp::interp(data, x, std::get<1>(grids).weights(a)); },
                    Atm::interp::altlag(std::get<0>(grids), freq));
}

Numeric irregular_spherical_spectral_altitude_data_t::interp(const Numeric  freq,
                                                             const Numeric  alt,
                                                             const Vector2& a) const {
  return std::visit(
      [&](const auto& x, const auto& y) { return lagrange_interp::interp(data, x, y, std::get<2>(grids).weights(a)); },
      Atm::interp::altlag(std::get<0>(grids), freq),
      Atm::interp::altlag(std::get<1>(grids), alt));
}

void irregular_spherical_spectral_data_t::interp(VectorView out, const ConstVectorView freq, const Vector2& a) const {
  const auto latw = std::get<1>(grids).weights(a);

  for (Size i = 0; i < freq.size(); i++) {
    out[i] = std::visit([&](const auto& x) { return lagrange_interp::interp(data, x, latw); },
                        Atm::interp::altlag(std::get<0>(grids), freq[i]));
  }
}

void irregular_spherical_spectral_altitude_data_t::interp(VectorView            out,
                                                          const ConstVectorView freq,
                                                          const Numeric         alt,
                                                          const Vector2&        a) const {
  const auto latw = std::get<2>(grids).weights(a);
  const auto altw = Atm::interp::altlag(std::get<1>(grids), alt);

  for (Size i = 0; i < freq.size(); i++) {
    out[i] = std::visit([&](const auto& x, const auto& y) { return lagrange_interp::interp(data, x, y, latw); },
                        Atm::interp::altlag(std::get<0>(grids), freq[i]),
                        altw);
  }
}

void IrregularGeodeticData2::check() const {
  if (data.shape() != std::array{static_cast<Index>(std::get<0>(grids).size())})
    arts::user_error("IrregularGeodeticData2: bad shape");
}

void IrregularGeodeticData3::check() const {
  if (data.shape() !=
      std::array{static_cast<Index>(std::get<0>(grids).size()), static_cast<Index>(std::get<1>(grids).size())})
    arts::user_error("IrregularGeodeticData3: bad shape");
}

void IrregularSpectralGeodeticData2::check() const {
  if (data.shape() !=
      std::array{static_cast<Index>(std::get<0>(grids).size()), static_cast<Index>(std::get<1>(grids).size())})
    arts::user_error("IrregularSpectralGeodeticData2: bad shape");
}

void IrregularSpectralGeodeticData3::check() const {
  if (data.shape() != std::array{static_cast<Index>(std::get<0>(grids).size()),
                                 static_cast<Index>(std::get<1>(grids).size()),
                                 static_cast<Index>(std::get<2>(grids).size())})
    arts::user_error("IrregularSpectralGeodeticData3: bad shape");
}
}  // namespace geodesy

void xml_io_stream<IrregularSphericalGrid>::write(std::ostream&                 os,
                                                  const IrregularSphericalGrid& x,
                                                  bofstream*                    pbofs,
                                                  std::string_view              name) {
  xml_write_to_stream(os, x.grid, pbofs, name);
}

void xml_io_stream<IrregularSphericalGrid>::read(std::istream& is, IrregularSphericalGrid& x, bifstream* pbifs) {
  xml_read_from_stream(is, x.grid, pbifs);
}

void xml_io_stream<IrregularGeodeticData2>::write(std::ostream&                 os,
                                                  const IrregularGeodeticData2& x,
                                                  bofstream*                    pbofs,
                                                  std::string_view              name) {
  XMLTag tag(type_name, "name", name);
  tag.write_to_stream(os);

  xml_write_to_stream(os, x.data, pbofs, "data");
  xml_write_to_stream(os, x.grids, pbofs, "grids");
  xml_write_to_stream(os, x.data_name, pbofs, "data_name");

  tag.write_to_end_stream(os);
}

void xml_io_stream<IrregularGeodeticData2>::read(std::istream& is, IrregularGeodeticData2& x, bifstream* pbifs) {
  XMLTag tag;
  tag.read_from_stream(is);
  tag.check_name(type_name);

  xml_read_from_stream(is, x.data, pbifs);
  xml_read_from_stream(is, x.grids, pbifs);
  xml_read_from_stream(is, x.data_name, pbifs);

  tag.read_from_stream(is);
  tag.check_end_name(type_name);

  x.check();
}

void xml_io_stream<IrregularGeodeticData3>::write(std::ostream&                 os,
                                                  const IrregularGeodeticData3& x,
                                                  bofstream*                    pbofs,
                                                  std::string_view              name) {
  XMLTag tag(type_name, "name", name);
  tag.write_to_stream(os);

  xml_write_to_stream(os, x.data, pbofs, "data");
  xml_write_to_stream(os, x.grids, pbofs, "grids");
  xml_write_to_stream(os, x.data_name, pbofs, "data_name");

  tag.write_to_end_stream(os);
}

void xml_io_stream<IrregularGeodeticData3>::read(std::istream& is, IrregularGeodeticData3& x, bifstream* pbifs) {
  XMLTag tag;
  tag.read_from_stream(is);
  tag.check_name(type_name);

  xml_read_from_stream(is, x.data, pbifs);
  xml_read_from_stream(is, x.grids, pbifs);
  xml_read_from_stream(is, x.data_name, pbifs);

  tag.read_from_stream(is);
  tag.check_end_name(type_name);

  x.check();
}

void xml_io_stream<IrregularSpectralGeodeticData2>::write(std::ostream&                         os,
                                                          const IrregularSpectralGeodeticData2& x,
                                                          bofstream*                            pbofs,
                                                          std::string_view                      name) {
  XMLTag tag(type_name, "name", name);
  tag.write_to_stream(os);

  xml_write_to_stream(os, x.data, pbofs, "data");
  xml_write_to_stream(os, x.grids, pbofs, "grids");
  xml_write_to_stream(os, x.data_name, pbofs, "data_name");

  tag.write_to_end_stream(os);
}

void xml_io_stream<IrregularSpectralGeodeticData2>::read(std::istream&                   is,
                                                         IrregularSpectralGeodeticData2& x,
                                                         bifstream*                      pbifs) {
  XMLTag tag;
  tag.read_from_stream(is);
  tag.check_name(type_name);

  xml_read_from_stream(is, x.data, pbifs);
  xml_read_from_stream(is, x.grids, pbifs);
  xml_read_from_stream(is, x.data_name, pbifs);

  tag.read_from_stream(is);
  tag.check_end_name(type_name);

  x.check();
}

void xml_io_stream<IrregularSpectralGeodeticData3>::write(std::ostream&                         os,
                                                          const IrregularSpectralGeodeticData3& x,
                                                          bofstream*                            pbofs,
                                                          std::string_view                      name) {
  XMLTag tag(type_name, "name", name);
  tag.write_to_stream(os);

  xml_write_to_stream(os, x.data, pbofs, "data");
  xml_write_to_stream(os, x.grids, pbofs, "grids");
  xml_write_to_stream(os, x.data_name, pbofs, "data_name");

  tag.write_to_end_stream(os);
}

void xml_io_stream<IrregularSpectralGeodeticData3>::read(std::istream&                   is,
                                                         IrregularSpectralGeodeticData3& x,
                                                         bifstream*                      pbifs) {
  XMLTag tag;
  tag.read_from_stream(is);
  tag.check_name(type_name);

  xml_read_from_stream(is, x.data, pbifs);
  xml_read_from_stream(is, x.grids, pbifs);
  xml_read_from_stream(is, x.data_name, pbifs);

  tag.read_from_stream(is);
  tag.check_end_name(type_name);

  x.check();
}
