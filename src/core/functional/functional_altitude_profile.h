#pragma once

#include <matpack.h>

//! A value that is linear in altitude between the altitudes of a profile, and that of the nearest altitude outside
struct AltitudeProfile {
  AscendingGrid alt;
  Vector        value;

  Numeric operator()(Numeric h, Numeric lat, Numeric lon) const;

  //! The values at all points of the lists, point i at (h[i], lat[i], lon[i])
  Vector operator()(ConstVectorView, ConstVectorView, ConstVectorView) const;
};

template <> struct xml_io_stream_name<AltitudeProfile> {
  static constexpr std::string_view name = "AltitudeProfile";
};

template <> struct xml_io_stream_aggregate<AltitudeProfile> {
  static constexpr bool value = true;
};
