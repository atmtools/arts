#pragma once

#include <functional_polyfit.h>
#include <matpack.h>
#include <sensor.h>

#include <memory>

#include "jacobian_names.h"

struct polyfit_sensor_offset_t {
  polyfit_t fit;
  SensorKey key;

  //! The fit over the sensor grid mapped to [-1, 1]
  [[nodiscard]] polyfit_t normalized() const;

  Vector operator()(ConstVectorView y, const ArrayOfSensor&) const;
};

struct polyinv_sensor_offset_t {
  polyinv_t inv;
  SensorKey key;

  //! The inverse over the sensor grid mapped to [-1, 1]
  [[nodiscard]] polyinv_t normalized() const;

  Vector operator()(ConstVectorView x, const ArrayOfSensor& y) const;
};

void make_polyfit(Jacobian::ErrorTarget&, const Size, const Vector&);
void make_polyoffset(Jacobian::SensorTarget&, const Size, const ArrayOfSensor&);

template <> struct xml_io_stream_name<polyfit_sensor_offset_t> {
  constexpr static std::string_view name = "polyfit_sensor_offset_t";
};

template <> struct xml_io_stream_name<polyinv_sensor_offset_t> {
  constexpr static std::string_view name = "polyinv_sensor_offset_t";
};

template <> struct xml_io_stream_aggregate<polyfit_sensor_offset_t> {
  constexpr static bool value = true;
};

template <> struct xml_io_stream_aggregate<polyinv_sensor_offset_t> {
  constexpr static bool value = true;
};
