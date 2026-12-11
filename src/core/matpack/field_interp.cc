#include "field_interp.h"

namespace field_interp {
VectorView value_buffer(const Size n) {
  auto &out = buffer<Numeric, 0>();
  out.resize(n);
  return VectorView{out};
}
}  // namespace field_interp
