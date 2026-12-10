#include "jac_rh.h"

#include <debug.h>
#include <functional_list.h>

#include <stdexcept>

#include "jacobian.h"
#include "operators.h"

namespace {
//! The pressure and the water equivalent saturation pressure at all points of the grids of the data of key, the
//! altitude slowest and the longitude fastest, by lists
std::pair<Vector, Vector> pressures(const NumericUnaryOperator& psat, const AtmField& atm, const AtmKeyVal& key) {
  const auto& [alt, lat, lon] = atm[key].get<GeodeticField3>().grids;

  const Size n = alt.size() * lat.size() * lon.size();
  Vector     a(n), la(n), lo(n);
  Size       i = 0;
  for (auto& x : alt) {
    for (auto& y : lat) {
      for (auto& z : lon) {
        a[i]  = x;
        la[i] = y;
        lo[i] = z;
        i++;
      }
    }
  }

  Vector t(n), p(n);
  atm[AtmKey::t].at(t, a, la, lo);
  atm[AtmKey::p].at(p, a, la, lo);
  return {std::move(p), list_values(psat(t), n)};
}
}  // namespace

Vector rhfwd::operator()(ConstVectorView x, const AtmField& atm) const try {

  const auto& [alt, lat, lon] = atm[self_key].get<GeodeticField3>().grids;

  if ((alt.size() * lat.size() * lon.size()) != x.size())
    arts::user_error(R"(Mismatch expected size:

x must have the size of alt x lat x lon

x.size():   {}
alt.size(): {}
lat.size(): {}
lon.size(): {}
)",
                     x.size(),
                     alt.size(),
                     lat.size(),
                     lon.size());

  Vector out{x};

  const auto [p, ps] = pressures(psat, atm, self_key);
  for (Size i = 0; i < out.size(); i++) {
    out[i] *= p[i] / ps[i];
    if (self_fix) out[i] = std::max(out[i], 0.0);
  }

  return out;
} catch (std::invalid_argument& e) {
  throw std::runtime_error(arts::format("Error in rhfwd for key {}:\n{}", self_key, e.what()));
}

Vector rhinv::operator()(ConstVectorView x, const AtmField& atm) const try {

  const auto& [alt, lat, lon] = atm[self_key].get<GeodeticField3>().grids;

  if ((alt.size() * lat.size() * lon.size()) != x.size())
    arts::user_error(R"(Mismatch expected size:

x must have the size of alt x lat x lon

x.size():   {}
alt.size(): {}
lat.size(): {}
lon.size(): {}
)",
                     x.size(),
                     alt.size(),
                     lat.size(),
                     lon.size());

  Vector out{x};

  const auto [p, ps] = pressures(psat, atm, self_key);
  for (Size i = 0; i < out.size(); i++) {
    out[i] *= ps[i] / p[i];
    if (self_fix) out[i] = std::max(out[i], 0.0);
  }

  return out;
} catch (std::invalid_argument& e) {
  throw std::runtime_error(arts::format("Error in rhinv for key {}:\n{}", self_key, e.what()));
}

Matrix rhinv::operator()(ConstMatrixView dy, ConstVectorView x, const AtmField& atm) const try {

  const auto& [alt, lat, lon] = atm[self_key].get<GeodeticField3>().grids;

  if ((alt.size() * lat.size() * lon.size()) != x.size() or static_cast<Size>(dy.ncols()) != x.size())
    arts::user_error(R"(Mismatch expected size:

x must have the size of alt x lat x lon, the same as the column size of dy

x.size():   {}
alt.size(): {}
lat.size(): {}
lon.size(): {}
dy.shape(): {:B,}
)",
                     x.size(),
                     alt.size(),
                     lat.size(),
                     lon.size(),
                     dy.shape());

  Matrix out{dy};

  const auto [p, ps] = pressures(psat, atm, self_key);
  for (Size i = 0; i < x.size(); i++) {
    //! The inverse state is clamped to zero for negative x, where the field no longer depends on x
    if (self_fix and x[i] < 0.0) {
      out[joker, i] = 0.0;
    } else {
      out[joker, i] *= ps[i] / p[i];
    }
  }

  return out;
} catch (std::invalid_argument& e) {
  throw std::runtime_error(arts::format("Error in rhinv for key {}:\n{}", self_key, e.what()));
}

void make_rhfit(Jacobian::AtmTarget& x, const AtmField&, const NumericUnaryOperator& unary_op, const bool self_fix) {
  const rhfwd rfwd{.psat = unary_op, .self_key = x.type, .self_fix = self_fix};
  const rhinv rinv{.psat = unary_op, .self_key = x.type, .self_fix = self_fix};
  x.inverse_state    = {rinv};
  x.inverse_jacobian = {rinv};
  x.transform_state  = {rfwd};
}
