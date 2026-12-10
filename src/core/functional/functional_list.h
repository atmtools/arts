#pragma once

#include <debug.h>
#include <matpack.h>

#include <array>
#include <concepts>

//! The number of points, throwing unless every list of coordinates has as many elements
inline Size list_size(const char* name, ConstVectorView x0, std::same_as<ConstVectorView> auto... x) {
  if (((x.size() != x0.size()) or ...))
    arts::user_error("{}: points of {:B,} coordinates", name, std::array{x0.size(), x.size()...});
  return x0.size();
}

//! The values that a function of lists returned, throwing unless there is one value per point
inline Vector list_values(Vector v, Size n) {
  if (v.size() != n) arts::user_error("The function returned {} values for {} points", v.size(), n);
  return v;
}
