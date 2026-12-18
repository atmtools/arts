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

//! Throws, as only its field evaluates the data of a model
[[noreturn]] void evaluated_by_field_only();

/** Data that a model gives from the data of other keys of the field
 *
 * Such as a temperature from the densities and conductivities that a thermal model takes.  It is functional data,
 * but only the field evaluates it, as the model reads the data of the inputs from the field: model(coords..., field,
 * derivatives) gives the values at the points and, if derivatives, the derivatives of each value with respect to the
 * stored values of the inputs, so that a retrieval of the inputs includes their effect through this data.
 */
template <typename KeyVal, typename Operator, typename... Coords> struct ModelField {
  //! The keys of the field whose data the model reads
  std::vector<KeyVal> inputs;

  //! The model
  Operator model;

  //! Throws, as only the field evaluates the model
  Vector operator()(Coords...) const { evaluated_by_field_only(); }
};
}  // namespace field_model
