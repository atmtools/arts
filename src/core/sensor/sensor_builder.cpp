#include "sensor_builder.h"

#include <debug.h>
#include <frequency_bandpass_filters.h>
#include <geodetic.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <format>
#include <optional>

namespace sensor {
namespace {
//! The indices 0, 1, ..., n - 1
AscendingGrid index_axis(Size n) {
  Vector out(n);
  for (Size i = 0; i < n; ++i) out[i] = static_cast<Numeric>(i);
  return AscendingGrid{std::move(out)};
}

//! The structure of the elements: placement by channel, by pixel rows and columns when the antenna has more than one
SensorMetaInfo make_meta_info(const String& name, const PixelGrid& pixels, Size nplacements, Size nchannels) {
  if (pixels.size() == 1) {
    SortedGriddedField2 gf;
    gf.data_name     = name;
    gf.gridname<0>() = "placement";
    gf.gridname<1>() = "channel";
    gf.grid<0>()     = index_axis(nplacements);
    gf.grid<1>()     = index_axis(nchannels);
    gf.data.resize(nplacements, nchannels);
    gf.data = 0.0;

    return gf;
  }

  SortedGriddedField4 gf;
  gf.data_name     = name;
  gf.gridname<0>() = "placement";
  gf.gridname<1>() = "row_offset_deg";
  gf.gridname<2>() = "col_offset_deg";
  gf.gridname<3>() = "channel";
  gf.grid<0>()     = index_axis(nplacements);
  gf.grid<1>()     = pixels.rows;
  gf.grid<2>()     = pixels.cols;
  gf.grid<3>()     = index_axis(nchannels);
  gf.data.resize(nplacements, pixels.rows.size(), pixels.cols.size(), nchannels);
  gf.data = 0.0;

  return gf;
}
}  // namespace

Builder Builder::from(const Spectrometer& spectrometer, AntennaPattern antenna) {
  return {.channels = spectrometer.channels, .antenna = std::move(antenna)};
}

Builder Builder::from(const Spectrometer& spectrometer, const FrequencyRange& backend, AntennaPattern antenna) {
  return {.channels = make_bandpass_channels(backend, spectrometer), .antenna = std::move(antenna)};
}

namespace {
struct BoreGeometry {
  Vector3 pos;
  Vector2 los;
  //! The roll [deg] of the instrument about the boresight
  Numeric roll;
  //! Signed scan angle [deg], when the geometry is a scan
  std::optional<Numeric> scan_angle;
};

//! The name of the sensor: the given name, or one after its number of channels if the given name is empty
String sensor_name(const Builder& builder, const String& name) {
  return name.empty() ? arts::format("sensor-with-{}-channels", builder.channels.size()) : name;
}

/** The placement a fraction t of the way from start to end, in Cartesian coordinates
 *
 * The position moves along the straight line between the two positions.  The attitude of the instrument, its
 * boresight and the direction of its zero azimuth offset, turns at a constant rate about one axis from the start to
 * the end, the shortest such rotation.  Neither depends on the geodetic coordinates, which are singular at the poles.
 */
BoreGeometry interpolate(const BoreGeometry& start, const BoreGeometry& end, Numeric t, const Vector2& ell) {
  const auto [x0, d0] = geodetic_los2ecef(start.pos, start.los, ell);
  const auto [x1, d1] = geodetic_los2ecef(end.pos, end.los, ell);
  const Vector3 r0    = instrument_reference(start.pos, start.los, ell, start.roll);
  const Vector3 r1    = instrument_reference(end.pos, end.los, ell, end.roll);

  // The rotation from the start's orthonormal frame a to the end's frame b, R = sum_k b_k a_k^T
  const std::array<Vector3, 3> a{d0, r0, cross(d0, r0)}, b{d1, r1, cross(d1, r1)};
  const auto R = [&](Size i, Size j) { return b[0][i] * a[0][j] + b[1][i] * a[1][j] + b[2][i] * a[2][j]; };

  // Its axis and angle: the antisymmetric part is sin(angle) times the axis, the trace 1 + 2 cos(angle)
  const Vector3 sine_axis{0.5 * (R(2, 1) - R(1, 2)), 0.5 * (R(0, 2) - R(2, 0)), 0.5 * (R(1, 0) - R(0, 1))};
  const Numeric sine   = hypot(sine_axis);
  const Numeric cosine = 0.5 * (R(0, 0) + R(1, 1) + R(2, 2) - 1.0);
  if (sine == 0.0 and cosine < 0.0)
    arts::user_error(
        "The end attitude of a placement is turned half a turn from its start attitude, so no rotation is the shortest");

  const Numeric angle = std::atan2(sine, cosine);
  const auto    turn  = [&](const Vector3& v) -> Vector3 {
    if (sine == 0.0) return v;
    const Vector3 k = sine_axis / sine;
    const Numeric c = std::cos(t * angle), s = std::sin(t * angle);
    return v * c + cross(k, v) * s + k * dot(k, v) * (1.0 - c);
  };

  const auto [pos, los] = ecef2geodetic_los(x0 + t * (x1 - x0), turn(d0), ell);
  return {.pos = pos, .los = los, .roll = instrument_roll(pos, los, ell, turn(r0)), .scan_angle = std::nullopt};
}

/** The sensor of the placements, samples consecutive sub-placements to each element
 *
 *  The element of a placement is the mean of those of its sub-placements.
 */
Sensor build(const Builder&                   builder,
             const std::vector<BoreGeometry>& placements,
             const Vector2&                   ell,
             const String&                    name,
             Size                             samples) {
  const auto& channels = builder.channels;

  if (channels.empty()) arts::user_error(R"(Sensor "{}": the builder requires at least one channel)", name);
  if (placements.empty()) arts::user_error(R"(Sensor "{}": the builder requires at least one geometry)", name);

  const PixelGrid pixels  = antenna_pixels(builder.antenna);
  const Size      npixels = pixels.size();

  // The sensor of all channels at each placement, one element per pixel and channel
  std::vector<Sensor> placed;
  placed.reserve(placements.size());
  for (Size iplace = 0; iplace < placements.size(); ++iplace) {
    const auto& placement = placements[iplace];

    if (npixels > 1 and placement.scan_angle)
      arts::user_error(
          R"(Sensor "{}": a scan of an antenna with more than one pixel is not defined, got {} rows by {} columns)",
          name,
          pixels.rows.size(),
          pixels.cols.size());

    std::vector<Stokvec> responses;
    responses.reserve(channels.size());
    for (Size ichan = 0; ichan < channels.size(); ++ichan) {
      const auto& polarization = channels[ichan].polarization;
      if (polarization.scan_rotation != 0.0 and not placement.scan_angle)
        arts::user_error(
            R"(Sensor "{}": channel {} has a polarization that turns with the scan, scan_rotation = {},
but the side of the scan of a bare line of sight is not known.  Build the sensor from a scan geometry instead.
)",
            name,
            ichan,
            polarization.scan_rotation);

      responses.push_back(polarization.at(placement.scan_angle.value_or(0.0)));
    }

    auto& sensor = placed.emplace_back([&] {
      try {
        return antenna_sensor(builder.antenna, channels, responses, placement.pos, placement.los, ell, placement.roll);
      } catch (const std::exception& e) {
        throw std::runtime_error(arts::format(R"(Sensor "{}", placement {}:
{})",
                                              name,
                                              iplace,
                                              e.what()));
      }
    }());
    if (sensor.elements.size() != npixels * channels.size())
      arts::user_error(R"(Sensor "{}": the antenna gave {} elements for its {} pixels and {} channels)",
                       name,
                       sensor.elements.size(),
                       npixels,
                       channels.size());
  }

  // Every placement samples the frequencies of all channels
  const Size nfreq = placed.front().freq_grid.size();

  // The lines of sight of each placement follow those of the placements before it
  std::vector<Size> geometry_offsets(placements.size());
  Size              ngeom = 0;
  for (Size iplace = 0; iplace < placements.size(); ++iplace) {
    geometry_offsets[iplace]  = ngeom;
    ngeom                    += placed[iplace].geometry.size();
  }

  const Size nobs   = placements.size() / samples;
  const Size nelem  = npixels * channels.size();
  const auto weight = 1.0 / static_cast<Numeric>(samples);

  Sensor out{.freq_grid = std::move(placed.front().freq_grid),
             .geometry  = PosLosVector(ngeom),
             .elements  = {},
             .meta      = make_meta_info(name, pixels, nobs, channels.size())};

  for (Size iplace = 0; iplace < placements.size(); ++iplace) {
    const auto& geometry = placed[iplace].geometry;
    for (Size i = 0; i < geometry.size(); ++i) out.geometry[geometry_offsets[iplace] + i] = geometry[i];
  }

  // By placement, then by pixel and then by channel, as the meta.  The weights of the sub-placements of a placement
  // follow one another, as their lines of sight do, so they stay sorted.
  out.elements.reserve(nobs * nelem);
  for (Size iobs = 0; iobs < nobs; ++iobs) {
    for (Size ielem = 0; ielem < nelem; ++ielem) {
      Size nruns = 0, nvalues = 0;
      for (Size k = 0; k < samples; ++k) {
        nruns   += placed[iobs * samples + k].elements[ielem].runs().size();
        nvalues += placed[iobs * samples + k].elements[ielem].size();
      }

      auto& element = out.elements.emplace_back(ngeom, nfreq);
      element.reserve(nruns, nvalues);
      for (Size k = 0; k < samples; ++k) {
        const Size  iplace = iobs * samples + k;
        const auto& w      = placed[iplace].elements[ielem];
        const auto  values = w.values();
        for (const auto& r : w.runs()) {
          for (Size i = 0; i < r.n; i++)
            element.push_back(r.ip + geometry_offsets[iplace], r.f0 + i, weight * values[r.start + i]);
        }
      }
    }
  }

  out.check();
  return out;
}
}  // namespace

Sensor Builder::operator()(std::span<const Vector3> pos,
                           std::span<const Vector2> los,
                           const Vector2&           ell,
                           const String&            name,
                           std::span<const Numeric> roll,
                           Size                     samples,
                           std::span<const Vector3> end_pos,
                           std::span<const Vector2> end_los,
                           std::span<const Numeric> end_roll) const {
  const String sensor = sensor_name(*this, name);

  if (pos.empty()) arts::user_error(R"(Sensor "{}": the builder requires at least one sensor position)", sensor);
  if (los.empty()) arts::user_error(R"(Sensor "{}": the builder requires at least one bore LOS)", sensor);
  if (pos.size() != los.size())
    arts::user_error(
        R"(Sensor "{}": the builder requires matching position and LOS counts. Got {} positions and {} LOS values.)",
        sensor,
        pos.size(),
        los.size());
  if (not roll.empty() and roll.size() != pos.size())
    arts::user_error(
        R"(Sensor "{}": the builder requires one roll per position, or none. Got {} positions and {} rolls.)",
        sensor,
        pos.size(),
        roll.size());
  if (not end_pos.empty() and end_pos.size() != pos.size())
    arts::user_error(
        R"(Sensor "{}": the builder requires one end position per position, or none. Got {} positions and {} end positions.)",
        sensor,
        pos.size(),
        end_pos.size());
  if (not end_los.empty() and end_los.size() != los.size())
    arts::user_error(
        R"(Sensor "{}": the builder requires one end LOS per LOS, or none. Got {} LOS values and {} end LOS values.)",
        sensor,
        los.size(),
        end_los.size());
  if (not end_roll.empty() and end_roll.size() != pos.size())
    arts::user_error(
        R"(Sensor "{}": the builder requires one end roll per position, or none. Got {} positions and {} end rolls.)",
        sensor,
        pos.size(),
        end_roll.size());
  if (samples == 0) arts::user_error(R"(Sensor "{}": the builder requires at least one sample per placement)", sensor);
  const bool moves = not(end_pos.empty() and end_los.empty() and end_roll.empty());
  if (samples == 1 and moves)
    arts::user_error(
        R"(Sensor "{}": a placement that moves to an end position, LOS or roll requires at least two samples, the start and the end)",
        sensor);
  if (samples > 1 and not moves)
    arts::user_error(
        R"(Sensor "{}": {} samples per placement require an end position, an end LOS or an end roll to move to)",
        sensor,
        samples);

  std::vector<BoreGeometry> placements;
  placements.reserve(pos.size() * samples);
  for (Size i = 0; i < pos.size(); ++i) {
    const Numeric      r = roll.empty() ? 0.0 : roll[i];
    const BoreGeometry start{.pos = pos[i], .los = los[i], .roll = r, .scan_angle = std::nullopt};
    const BoreGeometry end{.pos        = end_pos.empty() ? pos[i] : end_pos[i],
                           .los        = end_los.empty() ? los[i] : end_los[i],
                           .roll       = end_roll.empty() ? r : end_roll[i],
                           .scan_angle = std::nullopt};

    for (Size k = 0; k < samples; ++k) {
      if (k == 0) {
        placements.push_back(start);
      } else if (k + 1 == samples) {
        placements.push_back(end);
      } else {
        placements.push_back(interpolate(start, end, static_cast<Numeric>(k) / static_cast<Numeric>(samples - 1), ell));
      }
    }
  }

  return build(*this, placements, ell, sensor, samples);
}

Sensor Builder::cross_track(std::span<const Vector3> pos,
                            std::span<const Numeric> heading,
                            const Vector&            scan_angles,
                            const Vector2&           ell,
                            const String&            name) const {
  const String sensor = sensor_name(*this, name);

  if (pos.empty()) arts::user_error(R"(Sensor "{}": the builder requires at least one platform position)", sensor);
  if (scan_angles.empty()) arts::user_error(R"(Sensor "{}": the builder requires at least one scan angle)", sensor);
  if (pos.size() != heading.size())
    arts::user_error(R"(Sensor "{}": the builder requires one heading per position. Got {} positions and {} headings.)",
                     sensor,
                     pos.size(),
                     heading.size());

  std::vector<BoreGeometry> placements;
  placements.reserve(pos.size() * scan_angles.size());
  for (Size i = 0; i < pos.size(); ++i) {
    for (const Numeric s : scan_angles) {
      const Numeric azimuth = std::remainder(heading[i] + (s < 0.0 ? -90.0 : 90.0), 360.0);
      placements.push_back({.pos = pos[i], .los = {180.0 - std::abs(s), azimuth}, .roll = 0.0, .scan_angle = s});
    }
  }

  return build(*this, placements, ell, sensor, 1);
}
}  // namespace sensor
