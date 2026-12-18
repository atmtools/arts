#pragma once

#include <matpack.h>

#include <tuple>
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

/** The values of a model at points, and their derivatives if asked for
 *
 * derivatives[k] is the Jacobian of the values by the stored values of input k of the model, the flat_view() of its
 * data: a row per point and a column per stored value.
 */
struct ModelValues {
  //! The value at each point
  Vector values;

  //! The Jacobian of the values by the stored values of each input, in the order of the inputs; empty if not asked for
  std::vector<Matrix> derivatives;
};

//! Throws, as only its field evaluates the data of a model
[[noreturn]] void evaluated_by_field_only();

//! Throws unless there is a Jacobian per input, with a row per point
void check_jacobians(const std::vector<Matrix> &jacobians, Size ninputs, Size npoints);

/** The derivatives of the value at each point, from the Jacobians of a model by the stored values of its inputs
 *
 * The derivatives of point i are (inputs[k], j, jacobians[k][i, j]) of the nonzero elements.
 */
template <typename KeyVal>
std::vector<KeyedFlatWeights<KeyVal>> keyed_flat_weights(const std::vector<Matrix> &jacobians,
                                                         const std::vector<KeyVal> &inputs,
                                                         Size                       npoints) {
  check_jacobians(jacobians, inputs.size(), npoints);

  std::vector<KeyedFlatWeights<KeyVal>> out(npoints);
  for (Size k = 0; k < inputs.size(); k++) {
    const Matrix &jac = jacobians[k];
    for (Size i = 0; i < npoints; i++) {
      for (Index j = 0; j < jac.ncols(); j++) {
        if (const Numeric w = jac[i, j]; w != 0.0) out[i].emplace_back(inputs[k], j, w);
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

  //! The model, which gives the Jacobians by the inputs in their order, see ModelValues
  Operator model;

  //! Throws, as only the field evaluates the model
  Vector operator()(Coords...) const { evaluated_by_field_only(); }
};
}  // namespace field_model
