#include "jac_polyfit.h"

#include <utility>

#include "jacobian.h"

void make_polyfit(Jacobian::ErrorTarget& x, const Size polyorder, const Vector& t) {
  auto            st = std::make_shared<const Vector>(t);
  const polyfit_t pfit{.st = st, .polyorder = polyorder};
  const polyinv_t pinv{.st = st, .polyorder = polyorder};
  x.x_size           = polyorder + 1;
  x.inverse_state    = {pinv};
  x.inverse_jacobian = {pinv};
  x.transform_state  = {pfit};
}

namespace {
Vector rem_frq(const Sensor& v, const ConstVectorView x) {
  if (x.size() != v.freq_grid.size())
    arts::user_error(
        R"(Sensor "{}": bad size. x.size(): {}, freq_grid.size(): {})", v.name(), x.size(), v.freq_grid.size());

  const auto& fs = v.freq_grid;

  Vector out(fs);
  out -= x;
  return out;
}

template <bool pos, Index k> Vector rem_poslos(const Sensor& v, const ConstVectorView x) {
  if (x.size() != v.geometry.size())
    arts::user_error(
        R"(Sensor "{}": bad size. x.size(): {}, geometry.size(): {})", v.name(), x.size(), v.geometry.size());

  const SensorPosLosVector& xsv = v.geometry;

  Vector out(xsv.size());
  std::transform(xsv.begin(), xsv.end(), x.begin(), out.begin(), [](auto poslos, Numeric val) {
    if constexpr (pos) {
      return poslos.pos[k] - val;
    } else {
      return poslos.los[k] - val;
    }
  });
  return out;
}

Vector rem_alt(const Sensor& v, const ConstVectorView x) { return rem_poslos<true, 0>(v, x); }

Vector rem_lat(const Sensor& v, const ConstVectorView x) { return rem_poslos<true, 1>(v, x); }

Vector rem_lon(const Sensor& v, const ConstVectorView x) { return rem_poslos<true, 2>(v, x); }

Vector rem_zen(const Sensor& v, const ConstVectorView x) { return rem_poslos<false, 0>(v, x); }

Vector rem_azi(const Sensor& v, const ConstVectorView x) { return rem_poslos<false, 1>(v, x); }

//! The sensor grid mapped to [-1, 1], so the polynomial offset is well-conditioned and all its coefficients are shifts
std::shared_ptr<const Vector> normalized_grid(const std::shared_ptr<const Vector>& grid) {
  if (not grid or grid->size() == 0) arts::user_error("No sensor grid provided for the polynomial offset.");

  const auto [lo, hi] = stdr::minmax(*grid);
  const Numeric mid   = 0.5 * (hi + lo);
  const Numeric half  = hi > lo ? 0.5 * (hi - lo) : 1.0;

  auto t = std::make_shared<Vector>(*grid);
  for (auto& v : *t) v = (v - mid) / half;
  return t;
}
}  // namespace

polyfit_t polyfit_sensor_offset_t::normalized() const {
  return {.st = normalized_grid(fit.st), .polyorder = fit.polyorder};
}

polyinv_t polyinv_sensor_offset_t::normalized() const {
  return {.st = normalized_grid(inv.st), .polyorder = inv.polyorder};
}

Vector polyfit_sensor_offset_t::operator()(ConstVectorView, const ArrayOfSensor& x) const {
  if (not fit.st) arts::user_error("No t-vector provided for polyfit.");
  const Vector&   o = *fit.st;
  const Sensor&   v = x.at(key.sensor_elem);
  const polyfit_t f = normalized();

  switch (key.type) {
    using enum SensorKeyType;
    case freq: return f(rem_frq(v, o)); break;
    case zen:  return f(rem_zen(v, o)); break;
    case azi:  return f(rem_azi(v, o)); break;
    case alt:  return f(rem_alt(v, o)); break;
    case lat:  return f(rem_lat(v, o)); break;
    case lon:  return f(rem_lon(v, o)); break;
  }

  std::unreachable();
}

Vector polyinv_sensor_offset_t::operator()(ConstVectorView x, const ArrayOfSensor&) const {
  if (not inv.st) arts::user_error("No t-vector provided for polyinv.");
  const Vector& o = *inv.st;

  return normalized()(x, o);
}

void make_polyoffset(Jacobian::SensorTarget& x, const Size polyorder, const ArrayOfSensor& sensor) {
  const Sensor& v  = sensor.at(x.type.sensor_elem);
  auto          st = std::make_shared<const Vector>(v.flat(x.type.type));

  if (polyorder >= st->size())
    arts::user_error(R"(Sensor "{}": a polynomial offset of order {} needs more than {} sensor grid points)",
                     v.name(),
                     polyorder,
                     st->size());

  const polyfit_sensor_offset_t pfit{.fit = polyfit_t{.st = st, .polyorder = polyorder}, .key = x.type};
  const polyinv_sensor_offset_t pinv{.inv = polyinv_t{.st = st, .polyorder = polyorder}, .key = x.type};
  x.x_size          = polyorder + 1;
  x.inverse_state   = {pinv};
  x.transform_state = {pfit};
}
