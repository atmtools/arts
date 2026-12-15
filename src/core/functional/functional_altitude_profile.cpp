#include "functional_altitude_profile.h"

#include <functional_list.h>

#include <algorithm>

Numeric AltitudeProfile::operator()(Numeric h, Numeric, Numeric) const {
  if (alt.empty() or alt.size() != value.size())
    arts::user_error("The profile has {} altitudes and {} values, it needs as many of both and at least one",
                     alt.size(),
                     value.size());

  if (alt.size() == 1) return value[0];

  return lagrange_interp::interp(value,
                                 alt.lag<1, lagrange_interp::grid_identity>(std::clamp(h, alt.front(), alt.back())));
}

Vector AltitudeProfile::operator()(ConstVectorView h, ConstVectorView lat, ConstVectorView lon) const {
  Vector v(list_size("AltitudeProfile", h, lat, lon));
  for (Size i = 0; i < v.size(); i++) v[i] = (*this)(h[i], lat[i], lon[i]);
  return v;
}
