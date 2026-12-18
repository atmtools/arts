#pragma once

#include <debug.h>
#include <matpack.h>

#include <algorithm>
#include <tuple>
#include <unordered_map>
#include <vector>

/* Data that a model gives from the data of other keys of its field
 *
 * The same for the atmospheric, surface and subsurface fields: each has a key type, its operator of models in
 * operators.h, and the coordinates of its functional data.  See Atm::ModelField, Surf::ModelField and
 * Subsurface::ModelField.
 */
namespace field_model {
//! The derivative of a value at a point with respect to stored values: their key, flat index into its flat_view(), and weight
template <typename KeyVal> using KeyedFlatWeights = std::vector<std::tuple<KeyVal, Index, Numeric>>;

//! Throws, as only its field evaluates the data of a model
[[noreturn]] void evaluated_by_field_only();

/** The derivatives of the value at each point, from the Jacobians of a model by the stored values of its inputs
 *
 * jacobians has a Jacobian by each input, and by nothing else, with a row per point and a column per stored value of
 * the input, the flat_view() of its data.  The derivatives of point i are (key, j, J[i, j]) of the nonzero elements.
 */
template <typename KeyVal>
std::vector<KeyedFlatWeights<KeyVal>> keyed_flat_weights(const std::unordered_map<KeyVal, Matrix> &jacobians,
                                                         const std::vector<KeyVal>                &inputs,
                                                         Size                                      npoints) {
  if (jacobians.size() != inputs.size() or
      std::ranges::any_of(inputs, [&jacobians](const KeyVal &key) { return not jacobians.contains(key); })) {
    std::vector<KeyVal> keys;
    for (const auto &[key, _] : jacobians) keys.push_back(key);
    arts::user_error("The model gave Jacobians by {:B,}, but it gives one by each of its inputs, {:B,}", keys, inputs);
  }

  std::vector<KeyedFlatWeights<KeyVal>> out(npoints);
  for (const KeyVal &key : inputs) {
    const Matrix &jac = jacobians.at(key);
    if (static_cast<Size>(jac.nrows()) != npoints)
      arts::user_error(
          "The Jacobian by {} has {} rows, but there are {} points, a row per point", key, jac.nrows(), npoints);

    for (Size i = 0; i < npoints; i++) {
      for (Index j = 0; j < jac.ncols(); j++) {
        if (const Numeric w = jac[i, j]; w != 0.0) out[i].emplace_back(key, j, w);
      }
    }
  }
  return out;
}

/** Data that a model gives from the data of other keys of the field
 *
 * Such as a temperature from the densities and conductivities that a thermal model takes.  It is functional data,
 * but only the field evaluates it, as the model reads the data of the inputs from the field: model(coords..., field,
 * derivatives) gives the values at the points and, if derivatives, their Jacobians by the stored values of the inputs,
 * so that a retrieval of the inputs includes their effect through this data.
 */
template <typename KeyVal, typename Operator, typename... Coords> struct ModelField {
  //! The keys of the field whose data the model reads
  std::vector<KeyVal> inputs;

  //! The model, which gives the Jacobians by the inputs, see keyed_flat_weights
  Operator model;

  //! Throws, as only the field evaluates the model
  Vector operator()(Coords...) const { evaluated_by_field_only(); }
};
}  // namespace field_model
