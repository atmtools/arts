#include "antenna_pattern.h"

#include <arts_constants.h>
#include <arts_conversions.h>
#include <geodetic.h>

#include <algorithm>
#include <cmath>
#include <numeric>
#include <ranges>
#include <vector>

#include "sensor_polarization.h"

namespace sensor {

namespace {
//! The half-power half width of the Airy pattern of a circular aperture is this times wavelength over diameter [rad]
constexpr Numeric gaussian_airy_hwhm_factor = Constant::airy_half_power_argument / Constant::pi;

//! The unit vector of a line of sight in the local east-north-up frame
Vector3 enu_direction(const Vector2& los) {
  using Conversion::cosd, Conversion::sind;
  return {sind(los[0]) * sind(los[1]), sind(los[0]) * cosd(los[1]), cosd(los[0])};
}

//! The polarization basis of the radiation received along a line of sight: that of its propagation direction
rtepack::polarization_basis received_basis(const Vector2& los) {
  using Conversion::cosd, Conversion::sind;
  const Numeric propagation_azimuth = los[1] + 180.0;
  return rtepack::meridional_basis(enu_direction(los) * -1.0,
                                   Vector3{cosd(propagation_azimuth), -sind(propagation_azimuth), 0.0});
}

//! v turned by angle [deg] about the unit axis k, right-handed
Vector3 turn(const Vector3& v, const Vector3& k, Numeric angle) {
  const Numeric c = Conversion::cosd(angle);
  const Numeric s = Conversion::sind(angle);
  return v * c + cross(k, v) * s + k * dot(k, v) * (1.0 - c);
}

/** A direction of the instrument's frame at the boresight after a roll [deg]
 *
 *  The roll turns from v towards h, right-handed about the propagation direction of the received radiation, which
 *  is opposite to the boresight bore.
 */
Vector3 rolled(const Vector3& v, const Vector3& bore, Numeric roll) { return turn(v, bore, -roll); }

//! The responses, given in the frame of an instrument rolled by roll [deg], in the basis of its boresight
std::vector<Stokvec> rolled(std::span<const Stokvec> responses, Numeric roll) {
  // Turning the receiver by roll from v towards h is the change of basis by -roll, as in Polarization::at
  const Muelmat basis = rtepack::stokes_rotation(Conversion::cosd(2.0 * roll), -Conversion::sind(2.0 * roll));
  return std::vector<Stokvec>(std::from_range,
                              responses | stdv::transform([&basis](const Stokvec& r) { return basis * r; }));
}

/** The Stokes change of basis from a basis carried along with the antenna to that of the line of sight it sampled
 *
 *  The two propagation directions agree to the rounding of the geodetic conversions, except within the pole
 *  threshold of those conversions, where the stored azimuth of the line of sight is set to 0 and moves its direction
 *  by up to that threshold.  The radiative transfer of the stored line of sight uses its basis, so the carried basis
 *  is projected on it.
 */
Muelmat basis_change(const rtepack::polarization_basis& carried, const rtepack::polarization_basis& sampled) {
  const auto [c2, s2] = rtepack::detail::rotation_angle(carried, sampled);
  const Numeric norm  = std::hypot(c2, s2);
  return rtepack::stokes_rotation(c2 / norm, s2 / norm);
}

/** The change from the boresight's polarization basis to that of a line of sight
 *
 *  The basis is carried along the great circle from the boresight to the direction of the line of sight, the
 *  shortest rotation between them, so it does not spin about the boresight.  Directions are unit vectors in the
 *  local east-north-up frame.
 */
Muelmat carried_basis_change(const Vector3&                     bore,
                             const rtepack::polarization_basis& bore_basis,
                             const Vector3&                     direction,
                             const Vector2&                     los) {
  const Vector3 normal = cross(bore, direction);
  const Numeric sine   = hypot(normal);
  const Numeric angle  = Conversion::atan2d(sine, dot(bore, direction));
  const auto    carry  = [&](const Vector3& v) { return sine > 0.0 ? turn(v, normal / sine, angle) : v; };
  return basis_change({carry(bore_basis.first), carry(bore_basis.second)}, received_basis(los));
}

struct AntennaGeometrySample {
  PosLos poslos;
  //! The pattern's gain at the sample, its azimuthal mean at zero zenith offset
  Numeric gain;
  //! The solid angle [sr] of the cell of the sphere that the sample stands for
  Numeric solid_angle;
  //! [zenith, azimuth] offset [deg] of the sample from the boresight
  Vector2 local_los;
  //! The change from the boresight's polarization basis, carried with the antenna, to the sample's
  Muelmat basis_from_boresight;
};

//! The zenith offsets [deg] bounding the ring of each zenith sample: midpoints, clamped to [0, 180]
std::vector<Vector2> ring_bounds(const ZenGrid& zen) {
  const Size           n = zen.size();
  std::vector<Vector2> out(n, Vector2{zen[0], zen[0]});
  if (n < 2) return out;

  for (Size i = 0; i < n; i++) {
    out[i][0] = i == 0 ? std::max(0.0, zen[0] - 0.5 * (zen[1] - zen[0])) : 0.5 * (zen[i - 1] + zen[i]);
    out[i][1] = i + 1 == n ? std::min(180.0, zen[i] + 0.5 * (zen[i] - zen[i - 1])) : 0.5 * (zen[i] + zen[i + 1]);
  }

  return out;
}

//! The fraction of the full circle that each azimuth sample stands for: midpoints, periodic over 360 degrees
std::vector<Numeric> azimuth_fractions(const AziGrid& azi) {
  const Size           n = azi.size();
  std::vector<Numeric> out(n, 1.0);
  if (n < 2) return out;

  for (Size j = 0; j < n; j++) {
    const Numeric prev = j == 0 ? azi[n - 1] - 360.0 : azi[j - 1];
    const Numeric next = j + 1 == n ? azi[0] + 360.0 : azi[j + 1];
    out[j]             = 0.5 * (next - prev) / 360.0;
  }

  return out;
}

/** The samples of a pattern on rings of zenith offset, for an instrument rolled by roll [deg]
 *
 *  The azimuth offsets turn right-handed about the boresight, so the roll, which turns the other way, subtracts from
 *  them.
 */
[[nodiscard]] std::vector<AntennaGeometrySample> make_antenna_geometry_layout(const Matrix&  gain,
                                                                              const ZenGrid& zen_grid,
                                                                              const AziGrid& azi_grid,
                                                                              const Vector3& pos,
                                                                              const Vector2& bore_los,
                                                                              const Vector2& ell,
                                                                              Numeric        roll) {
  using Conversion::cosd, Conversion::sind;

  if (zen_grid.empty() or azi_grid.empty()) arts::user_error("An antenna pattern needs zenith and azimuth offsets");

  const auto [pos_ecef, los_ecef] = geodetic_los2ecef(pos, bore_los, ell);
  const auto bounds               = ring_bounds(zen_grid);
  const auto azi_fraction         = azimuth_fractions(azi_grid);

  // In the local east-north-up frame: the boresight, the axis that turns it towards larger zenith angles, and the
  // polarization basis of the radiation it receives
  const Vector3 bore       = enu_direction(bore_los);
  const Vector3 tilt_axis  = {-cosd(bore_los[1]), sind(bore_los[1]), 0.0};
  const auto    bore_basis = received_basis(bore_los);

  std::vector<AntennaGeometrySample> out{};
  out.reserve(zen_grid.size() * azi_grid.size());
  for (Size izen = 0; izen < zen_grid.size(); ++izen) {
    const Numeric low  = bounds[izen][0];
    const Numeric high = bounds[izen][1];

    // A single zenith offset has no width; its samples then share one ring of arbitrary solid angle
    const Numeric ring = high > low ? Constant::two_pi * (cosd(low) - cosd(high)) : 1.0;

    if (zen_grid[izen] == 0.0) {
      Numeric mean_gain = 0.0;
      for (Size iazi = 0; iazi < azi_grid.size(); ++iazi) mean_gain += gain[izen, iazi] * azi_fraction[iazi];

      out.push_back({.poslos               = {.pos = pos, .los = bore_los},
                     .gain                 = mean_gain,
                     .solid_angle          = ring,
                     .local_los            = {0.0, 0.0},
                     .basis_from_boresight = rtepack::stokes_rotation(1.0, 0.0)});
      continue;
    }

    Vector2 tilted_los         = bore_los;
    tilted_los[0]             += zen_grid[izen];
    const Vector3 tilted_ecef  = geodetic_los2ecef(pos, tilted_los, ell).second;

    for (Size iazi = 0; iazi < azi_grid.size(); ++iazi) {
      const Numeric azimuth     = azi_grid[iazi] - roll;
      const Vector3 sample_ecef = turn(tilted_ecef, los_ecef, azimuth);
      const Vector2 los         = ecef2geodetic_los(pos_ecef, sample_ecef, ell).second;

      // The antenna's field is carried along the great circle from the boresight to the sample; the tilt and turn
      // that place the sample would also spin it about the boresight
      const Vector3 sample = turn(turn(bore, tilt_axis, zen_grid[izen]), bore, azimuth);

      out.push_back({.poslos               = {.pos = pos, .los = los},
                     .gain                 = gain[izen, iazi],
                     .solid_angle          = ring * azi_fraction[iazi],
                     .local_los            = {zen_grid[izen], azi_grid[iazi]},
                     .basis_from_boresight = carried_basis_change(bore, bore_basis, sample, los)});
    }
  }

  return out;
}

//! The channel's integration weights, normalized to sum to one, and their frequencies
struct ChannelQuadrature {
  AscendingGrid freq_grid;
  Vector        weights;
};

[[nodiscard]] ChannelQuadrature normalized_quadrature(const Channel& channel) {
  auto          q     = channel.quadrature();
  const Numeric total = sum(q.data);
  if (total == 0.0)
    arts::user_error("The channel's response integrates to zero, so the channel receives nothing:\n{:B,}", q.data);
  q.data /= total;
  return {.freq_grid = std::move(q.grid<0>()), .weights = std::move(q.data)};
}

[[nodiscard]] AntennaPatternField make_gaussian_field(ZenGrid zen_grid, AziGrid azi_grid, Numeric std) {
  if (std <= 0.0) arts::user_error("Gaussian antenna std must be positive");

  AntennaPatternField out{
      .data_name  = "gaussian"s,
      .data       = Matrix(zen_grid.size(), azi_grid.size()),
      .grid_names = {"zenith"s, "azimuth"s},
      .grids      = {std::move(zen_grid), std::move(azi_grid)},
  };

  for (Size izen = 0; izen < out.grid<0>().size(); ++izen) {
    out[izen] = std::exp(-0.5 * Math::pow2(out.grid<0>()[izen] / std));
  }

  return out;
}

[[nodiscard]] Numeric gaussian_airy_std(Numeric frequency, Numeric aperture_diameter) {
  using Conversion::rad2deg, Conversion::hwhm2std, Conversion::freq2wavelen;
  const Numeric hwhm_rad = gaussian_airy_hwhm_factor * freq2wavelen(frequency) / aperture_diameter;

  return rad2deg(hwhm2std(hwhm_rad));
}

[[nodiscard]] Numeric gaussian_airy_response(Numeric offset_zenith, Numeric airy_std) {
  return std::exp(-0.5 * Math::pow2(offset_zenith / airy_std));
}

PosLosVector make_poslos_grid(const std::vector<AntennaGeometrySample>& samples) {
  return PosLosVector(std::from_range, samples | stdv::transform([](const auto& s) { return s.poslos; }));
}

//! The channels on the frequencies of them all
struct ChannelQuadratures {
  //! The frequencies of all channels
  AscendingGrid freq_grid;

  //! The quadrature of each channel, see normalized_quadrature
  std::vector<ChannelQuadrature> channels;

  //! The column of each frequency of each channel in freq_grid
  std::vector<std::vector<Size>> columns;
};

ChannelQuadratures channel_quadratures(std::span<const Channel> channels, std::span<const Stokvec> responses) {
  if (channels.empty()) arts::user_error("An antenna needs at least one channel");
  if (channels.size() != responses.size())
    arts::user_error(
        "An antenna needs a response per channel, got {} channels and {} responses", channels.size(), responses.size());

  ChannelQuadratures out;
  out.channels.reserve(channels.size());
  for (Size ichan = 0; ichan < channels.size(); ++ichan) {
    try {
      out.channels.push_back(normalized_quadrature(channels[ichan]));
    } catch (const std::exception& e) { throw std::runtime_error(arts::format("Channel {}:\n{}", ichan, e.what())); }
  }

  std::vector<Numeric> all_freqs;
  for (const auto& channel : out.channels) all_freqs.append_range(channel.freq_grid);
  stdr::sort(all_freqs);
  all_freqs.erase(std::unique(all_freqs.begin(), all_freqs.end()), all_freqs.end());
  out.freq_grid = AscendingGrid{std::move(all_freqs)};

  out.columns.resize(out.channels.size());
  for (Size ichan = 0; ichan < out.channels.size(); ++ichan) {
    for (const Numeric f : out.channels[ichan].freq_grid) {
      out.columns[ichan].push_back(
          static_cast<Size>(stdr::distance(out.freq_grid.begin(), stdr::lower_bound(out.freq_grid, f))));
    }
  }

  return out;
}

//! The channel axis of an antenna's sensor: the indices of its channels
AscendingGrid channel_axis(Size nchannels) {
  Vector out(nchannels);
  for (Size i = 0; i < nchannels; ++i) out[i] = static_cast<Numeric>(i);
  return AscendingGrid{std::move(out)};
}

//! The sensor of an antenna that is a single beam: its one pixel, as one element per channel
Sensor one_pixel(AscendingGrid freq_grid, PosLosVector geometry, std::vector<SparseStokvecMatrix> elements) {
  SortedGriddedField1 meta;
  meta.data_name     = "antenna";
  meta.gridname<0>() = "channel";
  meta.grid<0>()     = channel_axis(elements.size());
  meta.data.resize(elements.size());
  meta.data = 0.0;

  return {.freq_grid = std::move(freq_grid),
          .geometry  = std::move(geometry),
          .elements  = std::move(elements),
          .meta      = std::move(meta)};
}

BeamSamples make_beam_samples(PosLosVector         geometry,
                              Vector               pure_weights,
                              Vector               area_weights,
                              std::vector<Muelmat> polarization_basis,
                              std::string_view     empty_error) {
  const Size n = geometry.size();
  Vector     beam_weights(n);
  for (Size i = 0; i < n; ++i) beam_weights[i] = pure_weights[i] * area_weights[i];

  const Numeric beam_total = sum(beam_weights);
  if (beam_total == 0.0) arts::user_error("{}", empty_error);
  beam_weights /= beam_total;

  return {.geometry           = std::move(geometry),
          .pure_weights       = std::move(pure_weights),
          .area_weights       = std::move(area_weights),
          .beam_weights       = std::move(beam_weights),
          .polarization_basis = std::move(polarization_basis)};
}

Sensor build_one_pixel_sensor(std::span<const Channel> channels,
                              std::span<const Stokvec> instrument_responses,
                              Numeric                  roll,
                              BeamSamples              samples) {
  const auto responses = rolled(instrument_responses, roll);
  auto       q         = channel_quadratures(channels, responses);

  const Size nlos  = samples.geometry.size();
  const auto nbeam = static_cast<Size>(stdr::count_if(samples.beam_weights, [](Numeric b) { return b != 0.0; }));

  std::vector<SparseStokvecMatrix> elements;
  elements.reserve(channels.size());
  for (Size ichan = 0; ichan < channels.size(); ++ichan) {
    const auto& channel_weights = q.channels[ichan].weights;
    const auto& columns         = q.columns[ichan];
    const auto  nfreq           = static_cast<Size>(stdr::count_if(channel_weights, [](Numeric w) { return w != 0.0; }));

    // In order of line of sight and then frequency, which keeps the weights sorted
    auto& weight_matrix = elements.emplace_back();
    weight_matrix.resize(nlos, q.freq_grid.size(), nbeam * nfreq);
    auto weight = weight_matrix.begin();
    for (Size i = 0; i < nlos; ++i) {
      if (samples.beam_weights[i] == 0.0) continue;

      const Stokvec sample_response = samples.polarization_basis[i] * responses[ichan];
      for (Size j = 0; j < channel_weights.size(); j++) {
        if (channel_weights[j] == 0.0) continue;
        *weight++ = {.irow = i, .icol = columns[j], .data = channel_weights[j] * samples.beam_weights[i] * sample_response};
      }
    }
  }

  return one_pixel(std::move(q.freq_grid), std::move(samples.geometry), std::move(elements));
}
}  // namespace

std::vector<Stokvec> BeamSamples::polarized_weights(const Stokvec& response, Numeric roll) const {
  const Muelmat        roll_basis = rtepack::stokes_rotation(Conversion::cosd(2.0 * roll), -Conversion::sind(2.0 * roll));
  const Stokvec        bore_resp  = roll_basis * response;
  std::vector<Stokvec> out(polarization_basis.size());
  for (Size i = 0; i < polarization_basis.size(); ++i) out[i] = polarization_basis[i] * bore_resp;
  return out;
}

Size PixelGrid::size() const { return rows.size() * cols.size(); }

PixelGrid PencilBeamAntenna::pixels() const { return {}; }

PixelGrid GriddedAntennaPattern::pixels() const { return {}; }

PixelGrid GaussianAntenna::pixels() const { return {}; }

PixelGrid GaussianAiryAntenna::pixels() const { return {}; }

Sensor PencilBeamAntenna::operator()(std::span<const Channel> channels,
                                     std::span<const Stokvec> instrument_responses,
                                     const Vector3&           pos,
                                     const Vector2&           bore_los,
                                     const Vector2&,
                                     Numeric roll) const {
  const auto responses = rolled(instrument_responses, roll);
  auto       q         = channel_quadratures(channels, responses);

  std::vector<SparseStokvecMatrix> elements;
  elements.reserve(channels.size());
  for (Size ichan = 0; ichan < channels.size(); ++ichan) {
    const auto& channel_weights = q.channels[ichan].weights;
    const auto& columns         = q.columns[ichan];

    auto& weight_matrix = elements.emplace_back(1, q.freq_grid.size());
    for (Size ifreq = 0; ifreq < channel_weights.size(); ++ifreq) {
      if (channel_weights[ifreq] == 0.0) continue;
      weight_matrix[0, columns[ifreq]] = channel_weights[ifreq] * responses[ichan];
    }
  }

  return one_pixel(std::move(q.freq_grid), PosLosVector(1, PosLos{.pos = pos, .los = bore_los}), std::move(elements));
}

BeamSamples GriddedAntennaPattern::sample(const Vector3& pos,
                                          const Vector2& bore_los,
                                          const Vector2& ell,
                                          Numeric        roll) const {
  if (not data.ok()) arts::user_error("GriddedAntennaPattern data shape does not match its grids");

  const auto antenna_geom =
      make_antenna_geometry_layout(data.data, data.grid<0>(), data.grid<1>(), pos, bore_los, ell, roll);

  const Size           n = antenna_geom.size();
  PosLosVector         geometry(n);
  Vector               pure_weights(n);
  Vector               area_weights(n);
  std::vector<Muelmat> basis(n);

  for (Size i = 0; i < n; ++i) {
    geometry[i]     = antenna_geom[i].poslos;
    pure_weights[i] = antenna_geom[i].gain;
    area_weights[i] = antenna_geom[i].solid_angle;
    basis[i]        = antenna_geom[i].basis_from_boresight;
  }

  return make_beam_samples(std::move(geometry),
                           std::move(pure_weights),
                           std::move(area_weights),
                           std::move(basis),
                           "The antenna pattern has no gain on its grid");
}

Sensor GriddedAntennaPattern::operator()(std::span<const Channel> channels,
                                         std::span<const Stokvec> instrument_responses,
                                         const Vector3&           pos,
                                         const Vector2&           bore_los,
                                         const Vector2&           ell,
                                         Numeric                  roll) const {
  return build_one_pixel_sensor(channels, instrument_responses, roll, sample(pos, bore_los, ell, roll));
}

namespace {
AziGrid make_azi_grid(Size size) {
  if (size < 1) arts::user_error("Gaussian antenna azimuth size must be at least 1");

  return Vector{nlinspace(0.0, 360.0, size + 1)[Range(0, size)]};
}
}  // namespace

GaussianAntenna::GaussianAntenna(ZenGrid zen_grid, Numeric std, Size azi_grid_size)
    : zen_grid(std::move(zen_grid)), azi_grid(make_azi_grid(azi_grid_size)), std(std) {}

BeamSamples GaussianAntenna::sample(const Vector3& pos,
                                    const Vector2& bore_los,
                                    const Vector2& ell,
                                    Numeric        roll) const {
  const GriddedAntennaPattern pattern{.data = make_gaussian_field(zen_grid, azi_grid, this->std)};
  return pattern.sample(pos, bore_los, ell, roll);
}

Sensor GaussianAntenna::operator()(std::span<const Channel> channels,
                                   std::span<const Stokvec> responses,
                                   const Vector3&           pos,
                                   const Vector2&           bore_los,
                                   const Vector2&           ell,
                                   Numeric                  roll) const {
  const GriddedAntennaPattern pattern{.data = make_gaussian_field(zen_grid, azi_grid, this->std)};
  return pattern(channels, responses, pos, bore_los, ell, roll);
}

PixelGrid GaussianRectangularAntenna::pixels() const { return {}; }

namespace {
//! The offsets [deg] bounding the cell of each offset: midpoints, the outermost as far beyond as half their spacing
std::vector<Vector2> cell_bounds(const AscendingGrid& x) {
  const Size           n = x.size();
  std::vector<Vector2> out(n);
  for (Size i = 0; i < n; i++) {
    out[i][0] = i == 0 ? x[0] - 0.5 * (x[1] - x[0]) : 0.5 * (x[i - 1] + x[i]);
    out[i][1] = i + 1 == n ? x[i] + 0.5 * (x[i] - x[i - 1]) : 0.5 * (x[i] + x[i + 1]);
  }
  return out;
}

//! The signed solid angle [sr] of the rectangle from the origin to (u, v) on the tangent plane at unit distance
Numeric gnomonic_solid_angle(Numeric u, Numeric v) { return std::atan(u * v / std::sqrt(1.0 + u * u + v * v)); }
}  // namespace

BeamSamples GaussianRectangularAntenna::sample(const Vector3& pos,
                                               const Vector2& bore_los,
                                               const Vector2&,
                                               Numeric roll) const {
  using Conversion::cosd, Conversion::sind, Conversion::tand;

  if (this->std <= 0.0) arts::user_error("Gaussian rectangular antenna std must be positive, got {} deg", this->std);
  for (const AscendingGrid* offsets : {&zen_offsets, &azi_offsets}) {
    if (offsets->size() < 2)
      arts::user_error("A Gaussian rectangular antenna needs at least two offsets in each direction, got {:B,}",
                       *offsets);
  }

  const auto zen_cells = cell_bounds(zen_offsets);
  const auto azi_cells = cell_bounds(azi_offsets);
  for (const auto* cells : {&zen_cells, &azi_cells}) {
    if (cells->front()[0] <= -90.0 or cells->back()[1] >= 90.0)
      arts::user_error(
          "The cells of a Gaussian rectangular antenna must be within 90 degrees of the boresight, got {:B,} deg",
          *cells);
  }

  // In the local east-north-up frame: the boresight, the instrument's directions of increasing zenith and azimuth,
  // those at the boresight rolled with it, and the polarization basis of the radiation it receives
  const Numeric za         = bore_los[0];
  const Numeric aa         = bore_los[1];
  const Vector3 bore       = enu_direction(bore_los);
  const Vector3 e_zen      = rolled(Vector3{cosd(za) * sind(aa), cosd(za) * cosd(aa), -sind(za)}, bore, roll);
  const Vector3 e_azi      = rolled(Vector3{cosd(aa), -sind(aa), 0.0}, bore, roll);
  const auto    bore_basis = received_basis(bore_los);

  // The line of sight, beam weight and polarization basis of each sample, by zenith offset and then azimuth offset
  const Size           nlos = zen_offsets.size() * azi_offsets.size();
  PosLosVector         geometry(nlos);
  Vector               pure_weights(nlos);
  Vector               area_weights(nlos);
  std::vector<Muelmat> basis(nlos);
  for (Size iz = 0; iz < zen_offsets.size(); ++iz) {
    const Numeric u0 = tand(zen_cells[iz][0]);
    const Numeric u1 = tand(zen_cells[iz][1]);
    for (Size ia = 0; ia < azi_offsets.size(); ++ia) {
      const Size    i  = iz * azi_offsets.size() + ia;
      const Numeric v0 = tand(azi_cells[ia][0]);
      const Numeric v1 = tand(azi_cells[ia][1]);

      Vector3 direction = bore + e_zen * tand(zen_offsets[iz]) + e_azi * tand(azi_offsets[ia]);
      direction         = direction / hypot(direction);

      const Vector2 los{Conversion::acosd(std::clamp(direction[2], -1.0, 1.0)),
                        Conversion::atan2d(direction[0], direction[1])};
      const Numeric offset      = Conversion::acosd(std::clamp(dot(bore, direction), -1.0, 1.0));
      const Numeric solid_angle = gnomonic_solid_angle(u1, v1) - gnomonic_solid_angle(u0, v1) -
                                  gnomonic_solid_angle(u1, v0) + gnomonic_solid_angle(u0, v0);

      geometry[i]     = {.pos = pos, .los = los};
      pure_weights[i] = std::exp(-0.5 * Math::pow2(offset / this->std));
      area_weights[i] = solid_angle;
      basis[i]        = carried_basis_change(bore, bore_basis, direction, los);
    }
  }

  return make_beam_samples(std::move(geometry),
                           std::move(pure_weights),
                           std::move(area_weights),
                           std::move(basis),
                           "The Gaussian rectangular antenna has no gain on its grid");
}

Sensor GaussianRectangularAntenna::operator()(std::span<const Channel> channels,
                                              std::span<const Stokvec> instrument_responses,
                                              const Vector3&           pos,
                                              const Vector2&           bore_los,
                                              const Vector2&           ell,
                                              Numeric                  roll) const {
  return build_one_pixel_sensor(channels, instrument_responses, roll, sample(pos, bore_los, ell, roll));
}

GaussianAiryAntenna::GaussianAiryAntenna(ZenGrid zen_grid, Numeric aperture_diameter, Size azi_grid_size)
    : zen_grid(std::move(zen_grid)), azi_grid(make_azi_grid(azi_grid_size)), aperture_diameter(aperture_diameter) {}

Numeric GaussianAiryAntenna::std(Numeric frequency) const { return gaussian_airy_std(frequency, aperture_diameter); }

Sensor GaussianAiryAntenna::operator()(std::span<const Channel> channels,
                                       std::span<const Stokvec> instrument_responses,
                                       const Vector3&           pos,
                                       const Vector2&           bore_los,
                                       const Vector2&           ell,
                                       Numeric                  roll) const {
  if (aperture_diameter <= 0.0) arts::user_error("Gaussian Airy antenna aperture_diameter must be positive");

  const auto responses = rolled(instrument_responses, roll);
  auto       q         = channel_quadratures(channels, responses);

  const auto antenna_geom = make_antenna_geometry_layout(
      Matrix(zen_grid.size(), azi_grid.size(), 1.0), zen_grid, azi_grid, pos, bore_los, ell, roll);

  std::vector<SparseStokvecMatrix> elements;
  elements.reserve(channels.size());
  for (Size ichan = 0; ichan < channels.size(); ++ichan) {
    const auto& [freq_grid, channel_weights] = q.channels[ichan];
    const auto& columns                      = q.columns[ichan];

    if (freq_grid.front() <= 0.0)
      arts::user_error(
          "Gaussian Airy antenna requires strictly positive channel frequencies because sensor builder only provides the channel frequency grid, channel {} has {} Hz",
          ichan,
          freq_grid.front());

    // The beam at each frequency, normalized over the lines of sight, as it widens with the wavelength
    Matrix beam(channel_weights.size(), antenna_geom.size(), 0.0);
    for (Size ifreq = 0; ifreq < channel_weights.size(); ++ifreq) {
      if (channel_weights[ifreq] == 0.0) continue;

      const Numeric airy_std = std(freq_grid[ifreq]);
      for (Size ipos = 0; ipos < antenna_geom.size(); ++ipos) {
        beam[ifreq, ipos] =
            gaussian_airy_response(antenna_geom[ipos].local_los[0], airy_std) * antenna_geom[ipos].solid_angle;
      }

      beam[ifreq] /= sum(beam[ifreq]);
    }

    Size count = 0;
    for (Size i = 0; i < antenna_geom.size(); ++i) {
      for (Size j = 0; j < channel_weights.size(); j++) count += channel_weights[j] != 0.0 and beam[j, i] != 0.0;
    }

    // In order of line of sight and then frequency, which keeps the weights sorted
    auto& weight_matrix = elements.emplace_back();
    weight_matrix.resize(antenna_geom.size(), q.freq_grid.size(), count);
    auto weight = weight_matrix.begin();
    for (Size i = 0; i < antenna_geom.size(); ++i) {
      const Stokvec sample_response = antenna_geom[i].basis_from_boresight * responses[ichan];
      for (Size j = 0; j < channel_weights.size(); j++) {
        if (channel_weights[j] == 0.0 or beam[j, i] == 0.0) continue;
        *weight++ = {.irow = i, .icol = columns[j], .data = channel_weights[j] * beam[j, i] * sample_response};
      }
    }
  }

  return one_pixel(std::move(q.freq_grid), make_poslos_grid(antenna_geom), std::move(elements));
}

CameraAntenna CameraAntenna::thin_lens(Size        n_rows,
                                       Size        n_cols,
                                       Numeric     ccd_height,
                                       Numeric     ccd_width,
                                       Numeric     focal_length,
                                       Numeric     focus_distance,
                                       BeamPattern beam) {
  if (n_rows < 1 or n_cols < 1)
    arts::user_error("A camera needs at least one row and one column of pixels, got {} by {}", n_rows, n_cols);
  if (ccd_height <= 0.0 or ccd_width <= 0.0)
    arts::user_error("A camera needs a CCD of positive size, got {} by {} m", ccd_height, ccd_width);
  if (focal_length <= 0.0) arts::user_error("A camera needs a positive focal length, got {} m", focal_length);
  if (focus_distance <= focal_length)
    arts::user_error("A camera must be focused beyond its focal length, got focus distance {} m and focal length {} m",
                     focus_distance,
                     focal_length);

  // The thin-lens equation 1 / f = 1 / d_o + 1 / d_i gives the distance from the lens to the CCD
  const Numeric image_distance = focal_length * focus_distance / (focus_distance - focal_length);

  // The angle of each pixel centre seen from the lens, along one side of the CCD
  const auto offsets = [image_distance](Size n, Numeric size) {
    const Numeric pitch = size / static_cast<Numeric>(n);
    Vector        out(n);
    for (Size i = 0; i < n; ++i) {
      const Numeric centre = (static_cast<Numeric>(i) - 0.5 * static_cast<Numeric>(n - 1)) * pitch;
      out[i]               = Conversion::atan2d(centre, image_distance);
    }
    return AscendingGrid{std::move(out)};
  };

  return {.grid = {.rows = offsets(n_rows, ccd_height), .cols = offsets(n_cols, ccd_width)}, .beam = std::move(beam)};
}

PixelGrid CameraAntenna::pixels() const { return grid; }

Sensor CameraAntenna::operator()(std::span<const Channel> channels,
                                 std::span<const Stokvec> instrument_responses,
                                 const Vector3&           pos,
                                 const Vector2&           bore_los,
                                 const Vector2&           ell,
                                 Numeric                  roll) const {
  using Conversion::cosd, Conversion::sind, Conversion::tand;

  if (grid.rows.empty() or grid.cols.empty())
    arts::user_error(
        "A camera needs at least one row and one column of pixels, got {} by {}", grid.rows.size(), grid.cols.size());
  for (const AscendingGrid* offsets : {&grid.rows, &grid.cols}) {
    if (offsets->front() <= -90.0 or offsets->back() >= 90.0)
      arts::user_error("A camera's pixel offsets must be within 90 degrees of the optical axis, got {:B,}", *offsets);
  }

  // In the local east-north-up frame: the optical axis, the instrument's directions of increasing zenith and azimuth,
  // those at the optical axis rolled with it, and the polarization basis of the radiation it receives
  const Numeric za         = bore_los[0];
  const Numeric aa         = bore_los[1];
  const Vector3 bore       = enu_direction(bore_los);
  const Vector3 e_zen      = rolled(Vector3{cosd(za) * sind(aa), cosd(za) * cosd(aa), -sind(za)}, bore, roll);
  const Vector3 e_azi      = rolled(Vector3{cosd(aa), -sind(aa), 0.0}, bore, roll);
  const auto    bore_basis = received_basis(bore_los);
  const auto    responses  = rolled(instrument_responses, roll);

  // The beam of each pixel, by row and then column
  std::vector<Sensor> pixels;
  pixels.reserve(grid.size());
  for (const Numeric row : grid.rows) {
    for (const Numeric col : grid.cols) {
      // CCD coordinates: the lens inverts the image, so a positive column offset looks towards decreasing azimuth
      Vector3 direction = bore + e_zen * tand(row) - e_azi * tand(col);
      direction         = direction / hypot(direction);

      const Vector2 los{Conversion::acosd(std::clamp(direction[2], -1.0, 1.0)),
                        Conversion::atan2d(direction[0], direction[1])};

      const Muelmat        basis = carried_basis_change(bore, bore_basis, direction, los);
      std::vector<Stokvec> pixel_responses(
          std::from_range, responses | stdv::transform([&basis](const Stokvec& r) { return basis * r; }));

      // Each pixel's beam is laid out in the frame of the pixel's line of sight, with or without a roll
      pixels.push_back(
          std::visit([&](const auto& b) { return b(channels, pixel_responses, pos, los, ell, 0.0); }, beam));
    }
  }

  // Every pixel samples the frequencies of all channels; its lines of sight follow those of the pixels before it
  Size ngeom = 0;
  for (const auto& p : pixels) ngeom += p.geometry.size();

  const AscendingGrid& freq_grid = pixels.front().freq_grid;
  std::vector<Size>    same_freqs(freq_grid.size());
  std::iota(same_freqs.begin(), same_freqs.end(), Size{0});

  CameraGriddedField meta;
  meta.data_name     = "antenna";
  meta.gridname<0>() = "row_offset_deg";
  meta.gridname<1>() = "col_offset_deg";
  meta.gridname<2>() = "channel";
  meta.grid<0>()     = grid.rows;
  meta.grid<1>()     = grid.cols;
  meta.grid<2>()     = channel_axis(channels.size());
  meta.data.resize(grid.rows.size(), grid.cols.size(), channels.size());
  meta.data = 0.0;

  Sensor out{.freq_grid = freq_grid, .geometry = PosLosVector(ngeom), .elements = {}, .meta = std::move(meta)};
  out.elements.reserve(pixels.size() * channels.size());

  Size offset = 0;
  for (auto& p : pixels) {
    for (Size i = 0; i < p.geometry.size(); i++) out.geometry[offset + i] = p.geometry[i];
    for (auto& element : p.elements) {
      out.elements.push_back(embed(std::move(element), ngeom, freq_grid.size(), offset, same_freqs));
    }
    offset += p.geometry.size();
  }

  return out;
}

PixelGrid GaussianProjectionSampler::pixels() const { return {}; }

BeamSamples GaussianProjectionSampler::sample(const Vector3& pos,
                                              const Vector2& bore_los,
                                              const Vector2& ell,
                                              Numeric) const {
  using Conversion::cosd;

  if (altitudes.empty()) arts::user_error("Empty GaussianProjectionSampler altitudes");
  if (n_disk == 0 or n_azi == 0) arts::user_error("GaussianProjectionSampler n_disk and n_azi must be positive");
  if (std <= 0.0) arts::user_error("GaussianProjectionSampler std must be positive, got {}", std);
  if (max_std < 0.0) arts::user_error("GaussianProjectionSampler max_std must be non-negative, got {}", max_std);

  const auto [ecef, decef] = geodetic_los2ecef(pos, bore_los, ell);
  const Vector3 bore       = enu_direction(bore_los);
  const auto    bore_basis = received_basis(bore_los);
  const Numeric cos_max    = cosd(max_std);

  const Vector3 u_nadir   = (ecef * -1.0) / hypot(ecef);
  const Vector3 ref_nadir = std::abs(u_nadir[2]) < 0.9 ? Vector3{0.0, 0.0, 1.0} : Vector3{1.0, 0.0, 0.0};
  const Vector3 e_x_raw   = cross(ref_nadir, u_nadir);
  const Vector3 e_x       = e_x_raw / hypot(e_x_raw);
  const Vector3 e_y       = cross(u_nadir, e_x);

  auto find_limb_angle = [&](const Vector3& u_rad, Numeric alt) -> Numeric {
    Numeric lo = 0.0;
    Numeric hi = 0.5 * Constant::pi;
    if (intersection_altitude(ecef, u_nadir * std::cos(hi) + u_rad * std::sin(hi), ell, alt) >= 0.0) return hi;
    for (int iter = 0; iter < 28; ++iter) {
      const Numeric mid = 0.5 * (lo + hi);
      const Vector3 d   = u_nadir * std::cos(mid) + u_rad * std::sin(mid);
      if (intersection_altitude(ecef, d, ell, alt) >= 0.0)
        lo = mid;
      else
        hi = mid;
    }
    return lo;
  };

  struct Sample {
    Vector2 los;
    Vector3 enu;
    Numeric gain;
  };
  std::vector<Sample>  samples;
  std::vector<Numeric> area_vec;
  std::vector<Numeric> beam_vec;
  Numeric              space_area = 0.0;
  Numeric              space_beam = 0.0;
  Vector3              space_dir_sum{0.0, 0.0, 0.0};

  const Numeric surf_alt = altitudes.front();
  const Numeric toa_alt  = altitudes.back();

  auto make_sample = [&](const Vector3& d_ecef) -> Sample {
    const Numeric cos_angle = std::clamp(dot(decef, d_ecef), -1.0, 1.0);
    const Numeric angle     = Conversion::acosd(cos_angle);
    const Vector2 los       = ecef2geodetic_los(ecef, d_ecef, ell).second;
    return {.los = los, .enu = enu_direction(los), .gain = std::exp(-0.5 * Math::pow2(angle / this->std))};
  };

  if (max_std == 0.0) {
    // Degenerate pencil beam at bore_los
    if (intersection_altitude(ecef, decef, ell, toa_alt) >= 0.0) {
      samples.push_back({.los = bore_los, .enu = bore, .gain = 1.0});
      area_vec.push_back(1.0);
      beam_vec.push_back(1.0);
    } else {
      space_area    = 1.0;
      space_beam    = 1.0;
      space_dir_sum = bore;
    }
  } else {
    const Numeric dphi = Constant::two_pi / static_cast<Numeric>(n_azi);

    auto integrate_sector_cell = [&](Numeric theta_lo, Numeric theta_hi, Numeric phi_lo, Numeric phi_hi) {
      constexpr Size n_sub = 4;
      Numeric        area  = 0.0;
      Numeric        beam  = 0.0;
      if (theta_hi <= theta_lo) return std::pair{area, beam};

      const Numeric dt = (theta_hi - theta_lo) / static_cast<Numeric>(n_sub);
      const Numeric dp = (phi_hi - phi_lo) / static_cast<Numeric>(n_sub);
      for (Size it = 0; it < n_sub; ++it) {
        const Numeric t0    = theta_lo + dt * static_cast<Numeric>(it);
        const Numeric t1    = t0 + dt;
        const Numeric t_mid = 0.5 * (t0 + t1);
        const Numeric ct    = std::cos(t_mid);
        const Numeric st    = std::sin(t_mid);
        const Numeric sa    = dp * (std::cos(t0) - std::cos(t1));
        for (Size ip = 0; ip < n_sub; ++ip) {
          const Numeric p_mid     = phi_lo + dp * (static_cast<Numeric>(ip) + 0.5);
          const Vector3 u_rad     = e_x * std::cos(p_mid) + e_y * std::sin(p_mid);
          const Vector3 d_ecef    = u_nadir * ct + u_rad * st;
          const Numeric cos_angle = std::clamp(dot(decef, d_ecef), -1.0, 1.0);
          const Numeric angle     = Conversion::acosd(cos_angle);
          if (angle <= max_std) {
            area += sa;
            beam += std::exp(-0.5 * Math::pow2(angle / this->std)) * sa;
          }
        }
      }
      return std::pair{area, beam};
    };

    Numeric              nadir_area = 0.0;
    Numeric              nadir_beam = 0.0;
    std::vector<Numeric> thetas;
    thetas.reserve(1 + n_disk + altitudes.size());

    for (Size iazi = 0; iazi < n_azi; ++iazi) {
      const Numeric phi   = dphi * static_cast<Numeric>(iazi);
      const Vector3 u_rad = e_x * std::cos(phi) + e_y * std::sin(phi);

      thetas.clear();
      thetas.push_back(0.0);

      const Numeric theta_surf = find_limb_angle(u_rad, surf_alt);
      for (Size idisk = 1; idisk <= n_disk; ++idisk) {
        const Numeric t = static_cast<Numeric>(idisk) / static_cast<Numeric>(n_disk);
        thetas.push_back(theta_surf * std::sin(0.5 * Constant::pi * t));
      }

      if (altitudes.size() >= 2 and toa_alt > surf_alt) {
        for (Size ialt = 1; ialt < altitudes.size(); ++ialt) {
          const Numeric theta = find_limb_angle(u_rad, altitudes[ialt]);
          // Slightly inward so the ray is cleanly inside the tangent shell
          thetas.push_back(std::max(0.0, theta - 1e-7));
        }
      }

      if (thetas.size() < 2) continue;

      const auto [na, nb] = integrate_sector_cell(0.0, 0.5 * thetas[1], phi - 0.5 * dphi, phi + 0.5 * dphi);
      nadir_area         += na;
      nadir_beam         += nb;

      for (Size k = 1; k < thetas.size(); ++k) {
        const Numeric theta_lo = 0.5 * (thetas[k - 1] + thetas[k]);
        const Numeric theta_hi = (k + 1 < thetas.size()) ? 0.5 * (thetas[k] + thetas[k + 1]) : thetas[k];
        const auto [ca, cb]    = integrate_sector_cell(theta_lo, theta_hi, phi - 0.5 * dphi, phi + 0.5 * dphi);
        if (cb > 0.0) {
          samples.push_back(make_sample(u_nadir * std::cos(thetas[k]) + u_rad * std::sin(thetas[k])));
          area_vec.push_back(ca);
          beam_vec.push_back(cb);
        }
      }
    }

    if (nadir_beam > 0.0) {
      samples.push_back(make_sample(u_nadir));
      area_vec.push_back(nadir_area);
      beam_vec.push_back(nadir_beam);
    }

    const Vector3 ref = std::abs(bore[2]) < 0.9 ? Vector3{0.0, 0.0, 1.0} : Vector3{1.0, 0.0, 0.0};
    const Vector3 u   = normalized(cross(ref, bore));
    const Vector3 v   = cross(bore, u);

    const Size    n_fib      = std::max<Size>(8192, 16 * std::max<Size>(1, samples.size()));
    const Numeric cone_sa    = Constant::two_pi * (1.0 - cos_max);
    const Numeric cell_sa    = cone_sa / static_cast<Numeric>(n_fib);
    const Numeric golden_ang = Constant::pi * (3.0 - std::sqrt(5.0));

    for (Size k = 0; k < n_fib; ++k) {
      const Numeric frac      = (static_cast<Numeric>(k) + 0.5) / static_cast<Numeric>(n_fib);
      const Numeric cos_theta = 1.0 - frac * (1.0 - cos_max);
      const Numeric sin_theta = std::sqrt(std::max(0.0, 1.0 - cos_theta * cos_theta));
      const Numeric phi       = (static_cast<Numeric>(k) + 0.5) * golden_ang;
      const Vector3 dir_enu   = bore * cos_theta + (u * std::cos(phi) + v * std::sin(phi)) * sin_theta;
      const Vector3 dir_ecef  = enu2ecef(dir_enu, pos[1], pos[2]);

      if (intersection_altitude(ecef, dir_ecef, ell, toa_alt) < 0.0) {
        const Numeric theta = Conversion::acosd(std::clamp(cos_theta, -1.0, 1.0));
        const Numeric gain  = std::exp(-0.5 * Math::pow2(theta / this->std));
        space_area         += cell_sa;
        space_beam         += gain * cell_sa;
        space_dir_sum      += dir_enu * (gain * cell_sa);
      }
    }
  }

  if (space_beam > 0.0 and hypot(space_dir_sum) > 0.0) {
    const Vector3 space_enu   = space_dir_sum / hypot(space_dir_sum);
    const Vector2 space_los   = enu2los(space_enu);
    const Numeric space_angle = Conversion::acosd(std::clamp(dot(bore, space_enu), -1.0, 1.0));
    samples.push_back(
        {.los = space_los, .enu = space_enu, .gain = std::exp(-0.5 * Math::pow2(space_angle / this->std))});
    area_vec.push_back(space_area);
    beam_vec.push_back(space_beam);
  }

  // Keep only samples with non-zero beam weight
  Size n_active = 0;
  for (const Numeric b : beam_vec) n_active += (b > 0.0);
  if (n_active == 0) arts::user_error("The GaussianProjectionSampler has no gain on its grid");

  PosLosVector         geometry(n_active);
  Vector               pure_weights(n_active);
  Vector               area_weights(n_active);
  Vector               beam_weights(n_active);
  std::vector<Muelmat> basis(n_active);

  Size out_i = 0;
  for (Size i = 0; i < samples.size(); ++i) {
    if (beam_vec[i] <= 0.0) continue;
    geometry[out_i]     = {.pos = pos, .los = samples[i].los};
    pure_weights[out_i] = samples[i].gain;
    area_weights[out_i] = area_vec[i];
    beam_weights[out_i] = beam_vec[i];
    basis[out_i]        = carried_basis_change(bore, bore_basis, samples[i].enu, samples[i].los);
    ++out_i;
  }

  beam_weights /= sum(beam_weights);

  return {.geometry           = std::move(geometry),
          .pure_weights       = std::move(pure_weights),
          .area_weights       = std::move(area_weights),
          .beam_weights       = std::move(beam_weights),
          .polarization_basis = std::move(basis)};
}

Sensor GaussianProjectionSampler::operator()(std::span<const Channel> channels,
                                             std::span<const Stokvec> instrument_responses,
                                             const Vector3&           pos,
                                             const Vector2&           bore_los,
                                             const Vector2&           ell,
                                             Numeric                  roll) const {
  return build_one_pixel_sensor(channels, instrument_responses, roll, sample(pos, bore_los, ell, roll));
}

namespace {
/** The ECEF unit vector towards larger zenith angles at the boresight, the direction of the zero azimuth offset at
 *  roll 0
 *
 *  It is the direction of the line of sight 90 degrees further from the zenith, so it follows the conventions of the
 *  geodetic lines of sight, also at the poles, where the azimuth is the longitude the line of sight goes along.
 */
Vector3 zenith_direction(const Vector3& pos, const Vector2& bore_los, const Vector2& ell) {
  return geodetic_los2ecef(pos, {bore_los[0] + 90.0, bore_los[1]}, ell).second;
}
}  // namespace

Vector3 instrument_reference(const Vector3& pos, const Vector2& bore_los, const Vector2& ell, Numeric roll) {
  // The offsets of the pattern are turned by their azimuth minus the roll about the boresight
  return turn(zenith_direction(pos, bore_los, ell), geodetic_los2ecef(pos, bore_los, ell).second, -roll);
}

Numeric instrument_roll(const Vector3& pos, const Vector2& bore_los, const Vector2& ell, const Vector3& reference) {
  const Vector3 bore = geodetic_los2ecef(pos, bore_los, ell).second;
  const Vector3 zero = zenith_direction(pos, bore_los, ell);
  return -Conversion::atan2d(dot(bore, cross(zero, reference)), dot(zero, reference));
}

PixelGrid antenna_pixels(const AntennaPattern& antenna) {
  return std::visit([](const auto& pattern) { return pattern.pixels(); }, antenna);
}

Sensor antenna_sensor(const AntennaPattern&    antenna,
                      std::span<const Channel> channels,
                      std::span<const Stokvec> responses,
                      const Vector3&           pos,
                      const Vector2&           bore_los,
                      const Vector2&           ell,
                      Numeric                  roll) {
  return std::visit([&](const auto& pattern) { return pattern(channels, responses, pos, bore_los, ell, roll); },
                    antenna);
}

Sensor antenna_sensor(const AntennaPattern& antenna,
                      const Channel&        channel,
                      const Stokvec&        response,
                      const Vector3&        pos,
                      const Vector2&        bore_los,
                      const Vector2&        ell,
                      Numeric               roll) {
  return antenna_sensor(antenna, std::span{&channel, 1}, std::span{&response, 1}, pos, bore_los, ell, roll);
}

static_assert(AntennaPatternSelection<GriddedAntennaPattern>);
static_assert(AntennaPatternSelection<PencilBeamAntenna>);
static_assert(AntennaPatternSelection<GaussianAntenna>);
static_assert(AntennaPatternSelection<GaussianAiryAntenna>);
static_assert(AntennaPatternSelection<CameraAntenna>);
static_assert(AntennaPatternSelection<GaussianRectangularAntenna>);
static_assert(AntennaPatternSelection<GaussianProjectionSampler>);
}  // namespace sensor

void xml_io_stream<sensor::GriddedAntennaPattern>::write(std::ostream&                        os,
                                                         const sensor::GriddedAntennaPattern& n,
                                                         bofstream*                           pbofs,
                                                         std::string_view                     name) {
  XMLTag tag(xml_io_stream_name_v<sensor::GriddedAntennaPattern>, "name", name);
  tag.write_to_stream(os);

  xml_write_to_stream(os, n.data, pbofs);

  tag.write_to_end_stream(os);
}

void xml_io_stream<sensor::GriddedAntennaPattern>::read(std::istream&                  is,
                                                        sensor::GriddedAntennaPattern& n,
                                                        bifstream*                     pbifs) {
  XMLTag tag{};
  tag.read_from_stream(is);
  tag.check_name(xml_io_stream_name_v<sensor::GriddedAntennaPattern>);

  xml_read_from_stream(is, n.data, pbifs);

  tag.read_from_stream(is);
  tag.check_end_name(xml_io_stream_name_v<sensor::GriddedAntennaPattern>);
}

void xml_io_stream<sensor::GaussianAntenna>::write(std::ostream&                  os,
                                                   const sensor::GaussianAntenna& n,
                                                   bofstream*                     pbofs,
                                                   std::string_view               name) {
  XMLTag tag(xml_io_stream_name_v<sensor::GaussianAntenna>, "name", name);
  tag.write_to_stream(os);
  xml_write_to_stream(os, n.std, pbofs);
  xml_write_to_stream(os, n.zen_grid, pbofs);
  xml_write_to_stream(os, n.azi_grid, pbofs);
  tag.write_to_end_stream(os);
}

void xml_io_stream<sensor::GaussianAntenna>::read(std::istream& is, sensor::GaussianAntenna& n, bifstream* pbifs) {
  XMLTag tag{};
  tag.read_from_stream(is);
  tag.check_name(xml_io_stream_name_v<sensor::GaussianAntenna>);

  xml_read_from_stream(is, n.std, pbifs);
  xml_read_from_stream(is, n.zen_grid, pbifs);
  xml_read_from_stream(is, n.azi_grid, pbifs);

  tag.read_from_stream(is);
  tag.check_end_name(xml_io_stream_name_v<sensor::GaussianAntenna>);
}

void xml_io_stream<sensor::GaussianRectangularAntenna>::write(std::ostream&                             os,
                                                              const sensor::GaussianRectangularAntenna& n,
                                                              bofstream*                                pbofs,
                                                              std::string_view                          name) {
  XMLTag tag(xml_io_stream_name_v<sensor::GaussianRectangularAntenna>, "name", name);
  tag.write_to_stream(os);
  xml_write_to_stream(os, n.std, pbofs);
  xml_write_to_stream(os, n.zen_offsets, pbofs);
  xml_write_to_stream(os, n.azi_offsets, pbofs);
  tag.write_to_end_stream(os);
}

void xml_io_stream<sensor::GaussianRectangularAntenna>::read(std::istream&                       is,
                                                             sensor::GaussianRectangularAntenna& n,
                                                             bifstream*                          pbifs) {
  XMLTag tag{};
  tag.read_from_stream(is);
  tag.check_name(xml_io_stream_name_v<sensor::GaussianRectangularAntenna>);

  xml_read_from_stream(is, n.std, pbifs);
  xml_read_from_stream(is, n.zen_offsets, pbifs);
  xml_read_from_stream(is, n.azi_offsets, pbifs);

  tag.read_from_stream(is);
  tag.check_end_name(xml_io_stream_name_v<sensor::GaussianRectangularAntenna>);
}

void xml_io_stream<sensor::GaussianProjectionSampler>::write(std::ostream&                            os,
                                                             const sensor::GaussianProjectionSampler& n,
                                                             bofstream*                               pbofs,
                                                             std::string_view                         name) {
  XMLTag tag(xml_io_stream_name_v<sensor::GaussianProjectionSampler>, "name", name);
  tag.write_to_stream(os);
  xml_write_to_stream(os, n.altitudes, pbofs);
  xml_write_to_stream(os, n.n_disk, pbofs);
  xml_write_to_stream(os, n.n_azi, pbofs);
  xml_write_to_stream(os, n.std, pbofs);
  xml_write_to_stream(os, n.max_std, pbofs);
  tag.write_to_end_stream(os);
}

void xml_io_stream<sensor::GaussianProjectionSampler>::read(std::istream&                      is,
                                                            sensor::GaussianProjectionSampler& n,
                                                            bifstream*                         pbifs) {
  XMLTag tag{};
  tag.read_from_stream(is);
  tag.check_name(xml_io_stream_name_v<sensor::GaussianProjectionSampler>);

  xml_read_from_stream(is, n.altitudes, pbifs);
  xml_read_from_stream(is, n.n_disk, pbifs);
  xml_read_from_stream(is, n.n_azi, pbifs);
  xml_read_from_stream(is, n.std, pbifs);
  xml_read_from_stream(is, n.max_std, pbifs);

  tag.read_from_stream(is);
  tag.check_end_name(xml_io_stream_name_v<sensor::GaussianProjectionSampler>);
}

void xml_io_stream<sensor::GaussianAiryAntenna>::write(std::ostream&                      os,
                                                       const sensor::GaussianAiryAntenna& n,
                                                       bofstream*                         pbofs,
                                                       std::string_view                   name) {
  XMLTag tag(xml_io_stream_name_v<sensor::GaussianAiryAntenna>, "name", name);
  tag.write_to_stream(os);
  xml_write_to_stream(os, n.aperture_diameter, pbofs);
  xml_write_to_stream(os, n.zen_grid, pbofs);
  xml_write_to_stream(os, n.azi_grid, pbofs);
  tag.write_to_end_stream(os);
}

void xml_io_stream<sensor::GaussianAiryAntenna>::read(std::istream&                is,
                                                      sensor::GaussianAiryAntenna& n,
                                                      bifstream*                   pbifs) {
  XMLTag tag{};
  tag.read_from_stream(is);
  tag.check_name(xml_io_stream_name_v<sensor::GaussianAiryAntenna>);

  xml_read_from_stream(is, n.aperture_diameter, pbifs);
  xml_read_from_stream(is, n.zen_grid, pbifs);
  xml_read_from_stream(is, n.azi_grid, pbifs);

  tag.read_from_stream(is);
  tag.check_end_name(xml_io_stream_name_v<sensor::GaussianAiryAntenna>);
}

void xml_io_stream<sensor::PencilBeamAntenna>::write(std::ostream& os,
                                                     const sensor::PencilBeamAntenna&,
                                                     bofstream*,
                                                     std::string_view name) {
  XMLTag tag(xml_io_stream_name_v<sensor::PencilBeamAntenna>, "name", name);
  tag.write_to_stream(os);
  tag.write_to_end_stream(os);
}

void xml_io_stream<sensor::PencilBeamAntenna>::read(std::istream& is, sensor::PencilBeamAntenna&, bifstream*) {
  XMLTag tag{};
  tag.read_from_stream(is);
  tag.check_name(xml_io_stream_name_v<sensor::PencilBeamAntenna>);
  tag.read_from_stream(is);
  tag.check_end_name(xml_io_stream_name_v<sensor::PencilBeamAntenna>);
}
