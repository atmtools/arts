#pragma once

#include <concepts>
#include <ranges>
#include <type_traits>
#include <utility>
#include <vector>

#include "matpack.h"

/** The core concepts of fields
 *
 * A field holds data by key.  The data of a key is one parameter as a
 * function of some coordinates, e.g., altitude, latitude and longitude.
 * However it is stored (on a grid, as a single value, or as a function), the
 * data gives
 *
 * - at(x...): the parameter at the coordinates;
 * - flat_weight(weights, x...): the derivative of that parameter with respect
 *   to the stored values, as the flat index into flat_view() and the weight of
 *   each stored value that contributes (none for a function).  weights is
 *   cleared first, so a caller reuses its allocation over many calls;
 * - flat_view(): the stored values as one vector, which a retrieval reads and
 *   writes;
 * - ok(): whether the stored data is consistent.
 *
 * Each of at() and flat_weight() also takes many points at once, each
 * coordinate as a vector of the same length, point i at the i-th element of
 * each: at(values, xs...) gives values[i], and flat_weight(weights, xs...) one
 * list of flat weights per point, weights[i].  The gridded data are
 * interpolated with flat interpolation over the points, see field_interp.h.
 * A single point is the case of one.
 *
 * The data of a spectral field has frequency as an extra, first, coordinate,
 * so its flat weights are those of a frequency and a position.  Given a
 * frequency grid in place of the frequency, at(freq_grid, x...) gives the
 * parameter as one value per frequency.  Every point has its own frequencies,
 * as wind and the motion of the observer, or the rotation of the planet below
 * its surface, shift them differently at each point: at(values, freqs, xs...)
 * gives values[i, j] at the frequency freqs[i, j] of point i, and
 * flat_weight(weights, frq, xs...) the flat weights at the frequency frq[i] of
 * point i.
 *
 * The concepts take the types of the coordinates, so the atmospheric and
 * subsurface fields are fields of Numeric, Numeric, Numeric (altitude,
 * latitude, longitude) and the surface field of Numeric, Numeric (latitude,
 * longitude).  Their spectral variants have the same coordinates besides
 * frequency.
 */

//! The flat weights of one position: the flat index into flat_view() and the weight of each stored value
using FlatWeights = std::vector<std::pair<Index, Numeric>>;

//! The values of one coordinate of many points, see field_concepts.h
template <typename Coord> using CoordinateList = ConstVectorView;

//! The frequencies of n points that all see the frequencies of freq_grid, freqs[i] = freq_grid, see field_concepts.h
inline Matrix same_frequencies(const Size n, ConstVectorView freq_grid) {
  Matrix out(n, freq_grid.size());
  for (Size i = 0; i < n; i++) out[i] = freq_grid;
  return out;
}

//! The data of a field of the coordinates Coords..., see field_concepts.h
template <typename T, typename... Coords>
concept field_data = requires(const std::remove_cvref_t<T>& c,
                              std::remove_cvref_t<T>&       m,
                              FlatWeights&                  weights,
                              std::vector<FlatWeights>&     list_weights,
                              VectorView                    values,
                              const Coords&... x,
                              const CoordinateList<Coords>&... xs) {
  { c.at(x...) } -> std::same_as<Numeric>;
  { c.at(values, xs...) } -> std::same_as<void>;
  { c.flat_weight(weights, x...) } -> std::same_as<void>;
  { c.flat_weight(list_weights, xs...) } -> std::same_as<void>;
  { c.flat_view() } -> std::same_as<ConstVectorView>;
  { m.flat_view() } -> std::same_as<VectorView>;
  { c.ok() } -> std::same_as<bool>;
};

//! The data of a spectral field of the coordinates Coords... besides frequency, see field_concepts.h
template <typename T, typename... Coords>
concept spectral_field_data = requires(const std::remove_cvref_t<T>& c,
                                       std::remove_cvref_t<T>&       m,
                                       FlatWeights&                  weights,
                                       std::vector<FlatWeights>&     list_weights,
                                       MatrixView                    values,
                                       const AscendingGrid&          freq_grid,
                                       ConstMatrixView               freqs,
                                       ConstVectorView               frq_list,
                                       const Numeric                 frq,
                                       const Coords&... x,
                                       const CoordinateList<Coords>&... xs) {
  { c.at(frq, x...) } -> std::same_as<Numeric>;
  { c.at(freq_grid, x...) } -> std::same_as<Vector>;
  { c.at(values, freqs, xs...) } -> std::same_as<void>;
  { c.flat_weight(weights, frq, x...) } -> std::same_as<void>;
  { c.flat_weight(list_weights, frq_list, xs...) } -> std::same_as<void>;
  { c.flat_view() } -> std::same_as<ConstVectorView>;
  { m.flat_view() } -> std::same_as<VectorView>;
  { c.ok() } -> std::same_as<bool>;
};

//! A field of the coordinates Coords... with data by Key
template <typename T, typename Key, typename... Coords>
concept field = requires(const T& c, T& m, const Key& key, const CoordinateList<Coords>&... xs) {
  { c[key] } -> field_data<Coords...>;
  { m[key] } -> field_data<Coords...>;
  { c.contains(key) } -> std::same_as<bool>;
  { c.keys() } -> std::ranges::range;
  { c.at(xs...) } -> std::ranges::range;
};

//! A spectral field of the coordinates Coords... besides frequency with data by Key
template <typename T, typename Key, typename... Coords>
concept spectral_field =
    requires(const T& c, T& m, const Key& key, ConstMatrixView freqs, const CoordinateList<Coords>&... xs) {
      { c[key] } -> spectral_field_data<Coords...>;
      { m[key] } -> spectral_field_data<Coords...>;
      { c.contains(key) } -> std::same_as<bool>;
      { c.keys() } -> std::ranges::range;
      { c.at(freqs, xs...) } -> std::ranges::range;
    };
