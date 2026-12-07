#pragma once

#include <double_imanip.h>

#include <algorithm>
#include <concepts>
#include <type_traits>

#include "matpack_mdspan_data_t.h"

namespace matpack {
template <typename T, Size... dims> struct [[nodiscard]] cdata_t {
  constexpr static Size N     = sizeof...(dims);
  constexpr static Size ndata = (dims * ...);

  static_assert(std::is_trivially_copyable_v<T>, "Non-trivial type");

  using extents_type     = view_t<T, N>::extents_type;
  using layout_type      = view_t<T, N>::layout_type;
  using accessor_type    = view_t<T, N>::accessor_type;
  using mapping_type     = view_t<T, N>::mapping_type;
  using element_type     = view_t<T, N>::element_type;
  using value_type       = view_t<T, N>::value_type;
  using index_type       = view_t<T, N>::index_type;
  using size_type        = view_t<T, N>::size_type;
  using rank_type        = view_t<T, N>::rank_type;
  using data_handle_type = view_t<T, N>::data_handle_type;
  using reference        = view_t<T, N>::reference;

  static_assert(not std::is_const_v<T>);
  static_assert(ndata > 0);

  std::array<T, ndata> data{};

  static constexpr std::array<Index, N>        shape_ = {dims...};
  static constexpr const std::array<Index, N>& shape() { return shape_; }

#if __cpp_lib_submdspan >= 202603L
  constexpr std::mdspan<const T, std::extents<Size, dims...>> cview() const {
    return std::mdspan<const T, std::extents<Size, dims...>>{const_cast<T*>(data.data())};
  }

  constexpr std::mdspan<T, std::extents<Size, dims...>> cview() {
    return std::mdspan<T, std::extents<Size, dims...>>{const_cast<T*>(data.data())};
  }
#else
  constexpr stdx::mdspan<const T, stdx::extents<Size, dims...>> cview() const {
    return stdx::mdspan<const T, stdx::extents<Size, dims...>>{const_cast<T*>(data.data())};
  }

  constexpr stdx::mdspan<T, stdx::extents<Size, dims...>> cview() {
    return stdx::mdspan<T, stdx::extents<Size, dims...>>{const_cast<T*>(data.data())};
  }
#endif

  constexpr view_t<const T, N> view() const {
    return view_t<const T, N>{mdview_t<T, N>{const_cast<T*>(data.data()), shape_}};
  }

  constexpr view_t<T, N> view() { return view_t<T, N>{mdview_t<T, N>{const_cast<T*>(data.data()), shape_}}; }

  constexpr auto base_md() const { return cview(); }
  constexpr auto base_md() { return cview(); }

  constexpr          operator view_t<T, N>() { return view(); }
  constexpr          operator view_t<const T, N>() const { return view(); }
  constexpr          operator strided_view_t<T, N>() { return view(); }
  constexpr          operator strided_view_t<const T, N>() const { return view(); }
  explicit constexpr operator data_t<T, N>() const { return data_t<T, N>{view()}; }
  constexpr          operator std::span<T, ndata>() requires(N == 1) { return data; }
  constexpr          operator std::span<const T, ndata>() const requires(N == 1) { return data; }

  /*

   Common operators using both data and view

   */

  constexpr void swap(cdata_t& other) noexcept { data.swap(other.data); }

  /*

  Operations purely on the view

   */

  static constexpr auto rank() { return view_t<T, N>::rank(); }
  static constexpr auto rank_dynamic() { return view_t<T, N>::rank_dynamic(); }
  static constexpr auto static_extent() { return view_t<T, N>::static_extent(); }

  static constexpr bool is_const      = false;
  static constexpr bool is_exhaustive = view_t<T, N>::is_always_exhaustive();
  static constexpr bool is_strided    = view_t<T, N>::is_always_strided();
  static constexpr bool is_unique     = view_t<T, N>::is_always_unique();

  //! Sizes
  [[nodiscard]] constexpr auto ncols() const { return extent(N - 1); }
  [[nodiscard]] constexpr auto nrows() const { return extent(N - 2); }
  [[nodiscard]] constexpr auto npages() const { return extent(N - 3); }
  [[nodiscard]] constexpr auto nbooks() const { return extent(N - 4); }
  [[nodiscard]] constexpr auto nshelves() const { return extent(N - 5); }
  [[nodiscard]] constexpr auto nvitrines() const { return extent(N - 6); }
  [[nodiscard]] constexpr auto nlibraries() const { return extent(N - 7); }

  template <typename Self, Index M> constexpr auto view_as(this Self&& self, const std::array<Index, M>& exts) {
    return std::forward<Self>(self).view().view_as(exts);
  }

  template <typename Self, integral... inds> constexpr auto view_as(this Self&& self, inds... exts) {
    return std::forward<Self>(self).view().view_as(std::forward<inds>(exts)...);
  }

  template <access_operator... Acc> [[nodiscard]] constexpr decltype(auto) operator[](Acc&&... i)
      requires(sizeof...(Acc) <= N) {
    if constexpr (sizeof...(Acc) == N and (integral<Acc> and ...)) {
      return cview()[std::forward<Acc>(i)...];
    } else {
      return view()[std::forward<Acc>(i)...];
    }
  }

  template <access_operator... Acc> [[nodiscard]] constexpr decltype(auto) operator[](Acc&&... i) const
      requires(sizeof...(Acc) <= N) {
    if constexpr (sizeof...(Acc) == N and (integral<Acc> and ...)) {
      return cview()[std::forward<Acc>(i)...];
    } else {
      return view()[std::forward<Acc>(i)...];
    }
  }

  template <typename U> constexpr cdata_t& operator+=(U&& x) {
    if constexpr (std::derived_from<std::remove_cvref_t<U>, cdata_t>) {
      for (Size i = 0; i < ndata; i++) data[i] += x.data[i];
    } else if constexpr (requires(T& a, const std::remove_cvref_t<U>& b) { a += b; }) {
      for (T& a : data) a += x;
    } else {
      view() += std::forward<U>(x);
    }
    return *this;
  }

  template <typename U> constexpr cdata_t& operator-=(U&& x) {
    if constexpr (std::derived_from<std::remove_cvref_t<U>, cdata_t>) {
      for (Size i = 0; i < ndata; i++) data[i] -= x.data[i];
    } else if constexpr (requires(T& a, const std::remove_cvref_t<U>& b) { a -= b; }) {
      for (T& a : data) a -= x;
    } else {
      view() -= std::forward<U>(x);
    }
    return *this;
  }

  template <typename U> constexpr cdata_t& operator*=(U&& x) {
    if constexpr (std::derived_from<std::remove_cvref_t<U>, cdata_t>) {
      for (Size i = 0; i < ndata; i++) data[i] *= x.data[i];
    } else if constexpr (requires(T& a, const std::remove_cvref_t<U>& b) { a *= b; }) {
      for (T& a : data) a *= x;
    } else {
      view() *= std::forward<U>(x);
    }
    return *this;
  }

  template <typename U> constexpr cdata_t& operator/=(U&& x) {
    if constexpr (std::derived_from<std::remove_cvref_t<U>, cdata_t>) {
      for (Size i = 0; i < ndata; i++) data[i] /= x.data[i];
    } else if constexpr (requires(T& a, const std::remove_cvref_t<U>& b) { a /= b; }) {
      for (T& a : data) a /= x;
    } else {
      view() /= std::forward<U>(x);
    }
    return *this;
  }

  template <typename Self> constexpr decltype(auto) elem_at(this Self&& self, Index i) {
    return std::forward<Self>(self).data[i];
  }

  template <typename Self> constexpr auto elem_begin(this Self&& self) { return std::forward<Self>(self).data.begin(); }

  template <typename Self> constexpr auto elem_end(this Self&& self) { return std::forward<Self>(self).data.end(); }

  template <typename Self> constexpr auto begin(this Self&& self) { return std::forward<Self>(self).view().begin(); }

  template <typename Self> constexpr auto end(this Self&& self) { return std::forward<Self>(self).view().end(); }

  template <typename Self> constexpr auto imag(this Self&& self) { return std::forward<Self>(self).view().imag(); }

  template <typename Self> constexpr auto real(this Self&& self) { return std::forward<Self>(self).view().real(); }

  template <typename Self> constexpr auto accessor(this Self&& self) {
    return std::forward<Self>(self).view().accessor();
  }

  template <typename Self> constexpr auto data_handle(this Self&& self) { return std::forward<Self>(self).data.data(); }

  template <typename Self> constexpr auto empty(this Self&& self) { return std::forward<Self>(self).view().empty(); }

  template <typename Self> constexpr decltype(auto) front(this Self&& self) {
    return std::forward<Self>(self).data.front();
  }

  template <typename Self> constexpr decltype(auto) back(this Self&& self) {
    return std::forward<Self>(self).data.back();
  }

  template <typename Self> constexpr auto extent(this Self&& self, Index i) {
    return std::forward<Self>(self).view().extent(i);
  }

  template <typename Self> constexpr auto extents(this Self&& self) {
    return std::forward<Self>(self).view().extents();
  }

  template <typename Self> constexpr auto mapping(this Self&& self) {
    return std::forward<Self>(self).view().mapping();
  }

  template <typename Self> constexpr auto size(this Self&& self) { return std::forward<Self>(self).view().size(); }

  template <typename Self> constexpr auto stride(this Self&& self, integral auto i) {
    return std::forward<Self>(self).view().stride(i);
  }

  //! Tuple interface:
  template <Index i> constexpr T& get() & { return std::get<i>(data); }

  template <Index i> constexpr const T& get() const& { return std::get<i>(data); }

  template <Index i> constexpr T&& get() && { return std::get<i>(data); }

  friend std::istream& operator>>(std::istream& is, cdata_t& x) {
    if constexpr (std::same_as<Numeric, T>)
      for (auto& a : x.data) is >> double_imanip() >> a;
    else
      for (auto& a : x.data) is >> a;
    return is;
  }

  //! array interface:
  constexpr void fill(const T& value) { data.fill(value); }
};

//! A view of the values of fixed-size elements, of the view's shape followed by the elements' shape
template <any_cdata E, Size N> constexpr auto view(view_t<E, N> x) {
  using base       = fixed_base_t<E>;
  using T          = std::conditional_t<std::is_const_v<E>, const typename base::value_type, typename base::value_type>;
  constexpr Size M = N + base::N;

  std::array<Index, M> new_shape{};
  stdr::copy(x.shape(), new_shape.begin());
  stdr::copy(base::shape(), new_shape.begin() + N);

  return view_t<T, M>{mdview_t<T, M>{x.size() ? x.elem_at(0).data.data() : nullptr, new_shape}};
}

template <any_cdata out, exact_md<value_type<out>, rank<out>()> in> constexpr out to(const in& x) {
  out o{};

  assert(x.shape() == o.shape());

  stdr::copy(x | by_elem, o.data.begin());

  return o;
}

template <any_cdata T> constexpr T operator+(const T& x, const T& y) {
  T z  = x;
  z   += y;
  return z;
}

template <any_cdata T> constexpr T operator-(const T& x, const T& y) {
  T z  = x;
  z   -= y;
  return z;
}

template <any_cdata T> constexpr T operator*(T x, const std::convertible_to<value_type<T>> auto& y) {
  x *= static_cast<value_type<T>>(y);
  return x;
}

template <any_cdata T> constexpr T operator*(const std::convertible_to<value_type<T>> auto& y, T x) {
  x *= static_cast<value_type<T>>(y);
  return x;
}

template <any_cdata T> constexpr T operator/(T x, const std::convertible_to<value_type<T>> auto& y) {
  x /= static_cast<value_type<T>>(y);
  return x;
}

template <any_cdata T> constexpr T normalized(T x) {
  x /= hypot(x);
  return x;
}
}  // namespace matpack

//! Ranges iterate over the first dimension, so their size is extent(0), not the member size() element count
template <matpack::any_cdata T> inline constexpr bool stdr::disable_sized_range<T> = matpack::fixed_base_t<T>::N > 1;

template <typename T, Size... dims> struct std::formatter<matpack::cdata_t<T, dims...>> {
  std::formatter<matpack::view_t<const T, sizeof...(dims)>> fmt;

  [[nodiscard]] constexpr auto& inner_fmt() { return fmt.inner_fmt(); }
  [[nodiscard]] constexpr auto& inner_fmt() const { return fmt.inner_fmt(); }

  constexpr std::format_parse_context::iterator parse(std::format_parse_context& ctx) { return fmt.parse(ctx); }

  template <class FmtContext>
  FmtContext::iterator format(const matpack::cdata_t<T, dims...>& v, FmtContext& ctx) const {
    return fmt.format(v, ctx);
  }
};

//! Make the constant data structured, so "[a,b,c] = Vector3{1,2,3};" works
namespace std {
template <matpack::any_cdata T> struct tuple_size<T> : std::integral_constant<Size, T::ndata> {};

template <std::size_t I, matpack::any_cdata T> struct tuple_element<I, T> {
  using type = matpack::value_type<T>;
};
}  // namespace std

using Vector2         = matpack::cdata_t<Numeric, 2>;
using Vector3         = matpack::cdata_t<Numeric, 3>;
using Vector4         = matpack::cdata_t<Numeric, 4>;
using Vector6         = matpack::cdata_t<Numeric, 6>;
using Vector7         = matpack::cdata_t<Numeric, 7>;
using Matrix33        = matpack::cdata_t<Numeric, 3, 3>;
using Matrix44        = matpack::cdata_t<Numeric, 4, 4>;
using ComplexMatrix44 = matpack::cdata_t<Complex, 4, 4>;
