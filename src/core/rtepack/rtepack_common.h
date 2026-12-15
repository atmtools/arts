#pragma once

#include <matpack.h>

namespace rtepack {
struct propmat;
struct muelmat;
struct specmat;
struct stokvec;
}  // namespace rtepack

namespace matpack {
template <> struct any_cdata_t<rtepack::propmat> : std::true_type {};
template <> struct any_cdata_t<rtepack::muelmat> : std::true_type {};
template <> struct any_cdata_t<rtepack::specmat> : std::true_type {};
template <> struct any_cdata_t<rtepack::stokvec> : std::true_type {};
}  // namespace matpack

namespace rtepack {
/** The elements of every fixed-size matrix of x, as a view with one more, trailing, dimension
 *
 * The trailing dimension runs over the elements of each matrix in its storage
 * order: row-major for a muelmat or specmat, [F11, F12, F22, F33, F34, F44]
 * for a compact_planar_muelmat.  The view has the value type of the matrices:
 * Numeric, or Complex for a specmat.  It is for algorithms that work on one
 * element at a time, such as spherical-harmonic transforms and interpolation,
 * the way matpack's real() and imag() view complex data.  The view of a
 * data_t or view_t is a view_t, so that view_as can merge its dimensions, as
 * in elements(x).view_as(n, 4 * nf) for a stokvec_matrix x [n, nf].
 *
 * @param x A data_t, view_t or strided_view_t of muelmat, compact_planar_muelmat, specmat or alike
 */
template <typename X> constexpr auto elements(X &&x) {
  using T           = std::remove_reference_t<decltype(*x.data_handle())>;
  using E           = matpack::value_type<T>;
  using U           = std::conditional_t<std::is_const_v<T>, const E, E>;
  constexpr Size  N = std::remove_cvref_t<X>::rank();
  constexpr Index K = sizeof(T) / sizeof(E);
  static_assert(K * sizeof(E) == sizeof(T));

  if constexpr (matpack::any_data<X> or matpack::any_view<X>) {
    std::array<Index, N + 1> shape;
    for (Size i = 0; i < N; i++) shape[i] = x.extent(i);
    shape[N] = K;
    return matpack::view_t<U, N + 1>{matpack::mdview_t<U, N + 1>{reinterpret_cast<U *>(x.data_handle()), shape}};
  } else {
    const matpack::strided_view_t<T, N> v{x};
    std::array<Index, N + 1>            shape, strides;
    for (Size i = 0; i < N; i++) {
      shape[i]   = v.extent(i);
      strides[i] = K * v.stride(i);
    }
    shape[N]   = K;
    strides[N] = 1;
    return matpack::strided_view_t<U, N + 1>{
        matpack::mdstrided_t<U, N + 1>{reinterpret_cast<U *>(v.data_handle()), {shape, strides}}};
  }
}
}  // namespace rtepack
