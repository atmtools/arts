#include "functional_numeric_quaternary.h"

#include <debug.h>
#include <functional_list.h>
#include <xml_io_stream_functional_definition.h>

template struct xml_io_stream_function_declaration<SpectralGeodetic3Functional>;

namespace quaternary {
Vector SpectralGeodetic3FunctionalNumeric::operator()(ConstVectorView frq,
                                                      ConstVectorView alt,
                                                      ConstVectorView lat,
                                                      ConstVectorView lon) const {
  if (not f) arts::user_error("SpectralGeodetic3FunctionalNumeric: no function");

  Vector v(list_size("SpectralGeodetic3FunctionalNumeric", frq, alt, lat, lon));
  for (Size i = 0; i < v.size(); ++i) v[i] = f(frq[i], alt[i], lat[i], lon[i]);
  return v;
}
}  // namespace quaternary
