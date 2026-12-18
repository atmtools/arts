#pragma once

#include <lagrange_interp.h>
#include <thread_buffer.h>

#include <array>
#include <optional>
#include <span>
#include <variant>
#include <vector>

#include "field_concepts.h"
#include "matpack.h"

/** Flat interpolation of the gridded data of fields at many points, see field_concepts.h
 *
 * The points are given by one vector per coordinate.  A field first extrapolates
 * the coordinates of each point as its data wants them, leaving out the points
 * where its data is zero, see valid_points().  The lags of each coordinate are
 * then made for all points at once, see lags(), and the data interpolated at the
 * points by flat interpolation, values(), or their flat weights given,
 * weights().  The grids do not limit the coordinates; a grid of one point is
 * constant.
 *
 * The points, the lags and the values are kept in buffers of the thread, see
 * arts::thread_buffer, so that repeated calls, and single points, do not
 * allocate.  A buffer is in use from the call that fills it to the end of the
 * evaluation of the data it was filled for, which calls no other evaluation of a
 * field in between.  Functional data, which may evaluate other fields, does not
 * use them.
 */
namespace field_interp {
//! The vectors of T of field interpolation that are in use at the same time, one for each slot
template <typename T> struct slots {
  std::array<std::vector<T>, 4> x;
};

//! The vector of T of the slot, a buffer of the thread, see arts::thread_buffer
template <typename T, Size slot> std::vector<T> &buffer() {
  static_assert(slot < 4, "Add more slots");
  return arts::thread_buffer<slots<T>>().x[slot];
}

//! The points that have values, their indices among all points and their N coordinates, one vector each
template <Size N> struct points {
  std::vector<Size>                   index;
  std::array<std::vector<Numeric>, N> x;

  [[nodiscard]] std::span<const Numeric> coordinate(const Size d) const { return x[d]; }
};

/** The points of n among which coordinates(i) gives the extrapolated coordinates of point i, or nothing
 *
 * coordinates(i) returns an std::optional of the N coordinates; nothing where the data is zero.  The points are a
 * buffer of the thread, see field_interp.h.
 */
template <Size N> const points<N> &valid_points(const Size n, auto &&coordinates) {
  auto &out = arts::thread_buffer<points<N>>();
  out.index.clear();
  for (auto &v : out.x) v.clear();

  for (Size i = 0; i < n; i++) {
    if (const auto c = coordinates(i)) {
      out.index.push_back(i);
      for (Size d = 0; d < N; d++) out.x[d].push_back((*c)[d]);
    }
  }

  return out;
}

//! The lags of a list of coordinates: linear, or constant on a grid of one point
template <typename transform> using lag_list = std::variant<const std::vector<lagrange_interp::lag_t<0, transform>> *,
                                                            const std::vector<lagrange_interp::lag_t<1, transform>> *>;

//! The lags of the coordinates x on the grid, in the buffers of the slot, see field_interp.h
template <typename transform, Size slot>
lag_list<transform> lags(const std::span<const Numeric> grid, const std::span<const Numeric> x) {
  if (grid.size() == 1) {
    auto &out = buffer<lagrange_interp::lag_t<0, transform>, slot>();
    lagrange_interp::make_lags<0, transform>(out, grid, x, 0.0);
    return &out;
  }

  auto &out = buffer<lagrange_interp::lag_t<1, transform>, slot>();
  lagrange_interp::make_lags<1, transform>(out, grid, x, 0.0);
  return &out;
}

//! A vector of n values, a buffer of the thread, see field_interp.h
VectorView value_buffer(const Size n);

//! values[i], the data interpolated at the lags i of each list, log interpolated if log
void values(VectorView values, const auto &data, const bool log, const auto &...lists) {
  std::visit(
      [&](const auto *...l) {
        if (log) {
          lagrange_interp::flat_interp<lagrange_interp::log_transform>(values, data, *l...);
        } else {
          lagrange_interp::flat_interp(values, data, *l...);
        }
      },
      lists...);
}

/** weights(i) gets the flat index into the data of the shape and the weight of each value that point i interpolates
 *
 * The values of zero weight are left out.  The weights are those of linear interpolation; a field scales them for its
 * log interpolation.
 */
template <Size N> void weights(auto &&weights, const std::array<Index, N> &shape, const auto &...lists) {
  static_assert(sizeof...(lists) == N, "One list of lags per dimension of the data");

  std::array<Index, N> stride;
  stride[N - 1] = 1;
  for (Size d = N - 1; d > 0; d--) stride[d - 1] = stride[d] * shape[d];

  std::visit(
      [&](const auto *...l) {
        const Size n = std::get<0>(std::tie(*l...)).size();
        for (Size i = 0; i < n; i++) {
          auto      &w = weights(i);
          const auto x = lagrange_interp::interpweights((*l)[i]...);
          lagrange_interp::nested_for(std::array<Index, N>{static_cast<Index>((*l)[i].size())...}, [&](auto... k) {
            if (x[k...] == 0.0) return;
            Index flat = 0;
            Size  d    = 0;
            ((flat += (*l)[i].indx[k] * stride[d++]), ...);
            w.emplace_back(flat, x[k...]);
          });
        }
      },
      lists...);
}
}  // namespace field_interp
