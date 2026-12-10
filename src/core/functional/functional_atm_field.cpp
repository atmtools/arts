#include "functional_atm_field.h"

#include <arts_constants.h>
#include <arts_conversions.h>
#include <functional_list.h>
#include <geodetic.h>

#include <utility>

#include "functional_atm_field_interp.h"
#include "lagrange_interp.h"

namespace Atm {
Numeric MagnitudeField::operator()(Numeric alt, Numeric lat, Numeric lon) const {
  const Numeric M = Atm::interp::get<lagrange_interp::value_identity>(magnitude, alt, lat, lon);
  const Numeric T = Atm::interp::get<lagrange_interp::value_identity>(theta, alt, lat, lon);
  const Numeric P = Atm::interp::get<lagrange_interp::value_identity>(phi, alt, lat, lon);

  const Vector3 x = geocentric2ecef({M, T, P});

  switch (component) {
    case FieldComponent::u: return x[0];
    case FieldComponent::v: return x[1];
    case FieldComponent::w: return x[2];
  }
  std::unreachable();
}

Vector MagnitudeField::operator()(ConstVectorView alt, ConstVectorView lat, ConstVectorView lon) const {
  Vector v(list_size("MagnitudeField", alt, lat, lon));

  // Fields on other grids than the magnitude's are interpolated each on their own, as at a single point
  if (magnitude.grids != theta.grids or magnitude.grids != phi.grids) {
    for (Size i = 0; i < v.size(); i++) v[i] = (*this)(alt[i], lat[i], lon[i]);
    return v;
  }

  for (const auto *f : {&magnitude, &theta, &phi}) {
    if (not f->ok())
      arts::user_error(
          "The atmospheric field data shape {:B,} does not match its grid sizes {:B,}", f->data.shape(), f->shape());
  }

  const Size c = component == FieldComponent::u ? 0 : component == FieldComponent::v ? 1 : 2;
  for (Size i = 0; i < v.size(); i++) {
    v[i] = std::visit(
        [&](const auto &a, const auto &b, const auto &d) {
          return geocentric2ecef({lagrange_interp::interp(magnitude.data, a, b, d),
                                  lagrange_interp::interp(theta.data, a, b, d),
                                  lagrange_interp::interp(phi.data, a, b, d)})[c];
        },
        interp::altlag(magnitude.grid<0>(), alt[i]),
        interp::latlag(magnitude.grid<1>(), lat[i]),
        interp::lonlag(magnitude.grid<2>(), lon[i]));
  }
  return v;
}

ConstVectorView MagnitudeField::x() const { return magnitude.data.view_as(magnitude.data.size()); }

VectorView MagnitudeField::x() { return magnitude.data.view_as(magnitude.data.size()); }

std::vector<std::pair<Index, Numeric>> MagnitudeField::w(Numeric alt, Numeric lat, Numeric lon) const {
  if (magnitude.grids != theta.grids or magnitude.grids != phi.grids)
    arts::user_error(
        "MagnitudeField grids do not match: {:Bs,} != {:Bs,} != {:Bs,}", magnitude.grids, theta.grids, phi.grids);

  std::vector<std::pair<Index, Numeric>> out;
  interp::flat_weight(out, magnitude, alt, lat, lon);

  switch (component) {
    case FieldComponent::u:
      for (auto& [i, v] : out) v *= geocentric2ecef({1.0, theta.data.elem_at(i), phi.data.elem_at(i)})[0];
      break;
    case FieldComponent::v:
      for (auto& [i, v] : out) v *= geocentric2ecef({1.0, theta.data.elem_at(i), phi.data.elem_at(i)})[1];
      break;
    case FieldComponent::w:
      for (auto& [i, v] : out) v *= geocentric2ecef({1.0, theta.data.elem_at(i), phi.data.elem_at(i)})[2];
      break;
  }

  return out;
}

Numeric RigidPlanetRotation::operator()(Numeric alt, Numeric lat, Numeric) const {
  return Constant::two_pi / period * Conversion::cosd(lat) * (prime_vertical_radius(ell, lat) + alt);
}

Vector RigidPlanetRotation::operator()(ConstVectorView alt, ConstVectorView lat, ConstVectorView lon) const {
  Vector v(list_size("RigidPlanetRotation", alt, lat, lon));
  for (Size i = 0; i < v.size(); i++) v[i] = (*this)(alt[i], lat[i], lon[i]);
  return v;
}
}  // namespace Atm
