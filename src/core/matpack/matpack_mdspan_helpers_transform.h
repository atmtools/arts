#pragma once

#include <nonstd.h>

#include <algorithm>
#include <type_traits>

#include "matpack_mdspan_common_types.h"
#include "matpack_mdspan_elemwise_mditer.h"

namespace matpack {
/** Reverse the matpack type elementwise in-place */
template <mut_any_md Self> constexpr auto reverse_inplace(Self&& self) { return stdr::reverse(self | by_elem); }

/** Reverse the matpack type by copy
 * 
 * Wraps and calls reverse_inplace(), returning the copied md-type
 */
template <any_md Self> constexpr auto reverse(const Self& self) {
  using T    = value_type<Self>;
  using md_t = std::conditional_t<any_cdata<Self>, std::remove_cvref_t<Self>, data_t<T, 1>>;

  md_t out{self};
  reverse_inplace(out);
  return out;
}

/** The x repeated n times, as data of one more dimension: out[i] = x for every i < n */
template <any_md Self> constexpr auto repeat(const Size n, const Self& x) {
  constexpr Size N = rank<Self>();

  std::array<Index, N + 1> shape{static_cast<Index>(n)};
  stdr::copy(mdshape(x), shape.begin() + 1);

  data_t<value_type<Self>, N + 1> out(shape);
  for (Size i = 0; i < n; i++) out[i] = x;
  return out;
}

/** Projects a on b */
template <any_md Self> constexpr auto proj(const Self& a, Self b) {
  b *= dot(a, b) / dot(b, b);
  return b;
}
}  // namespace matpack
