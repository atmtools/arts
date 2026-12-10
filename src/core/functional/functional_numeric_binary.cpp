#include "functional_numeric_binary.h"

#include <debug.h>
#include <functional_list.h>
#include <xml_io_stream_functional_definition.h>

template struct xml_io_stream_function_declaration<Geodetic2Functional>;

namespace binary {
Vector Geodetic2FunctionalNumeric::operator()(ConstVectorView lat, ConstVectorView lon) const {
  if (not f) arts::user_error("Geodetic2FunctionalNumeric: no function");

  Vector v(list_size("Geodetic2FunctionalNumeric", lat, lon));
  for (Size i = 0; i < v.size(); ++i) v[i] = f(lat[i], lon[i]);
  return v;
}
}  // namespace binary
