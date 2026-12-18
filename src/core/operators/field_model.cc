#include "field_model.h"

#include <debug.h>

namespace field_model {
void evaluated_by_field_only() {
  arts::user_error("The data of a model is evaluated by its field only, as the model reads the data of the field");
}

void check_jacobians(const std::vector<Matrix> &jacobians, Size ninputs, Size npoints) {
  if (jacobians.size() != ninputs)
    arts::user_error("The model gave {} Jacobians, but it has {} inputs, and it gives one per input in their order",
                     jacobians.size(),
                     ninputs);

  for (Size k = 0; k < ninputs; k++) {
    if (static_cast<Size>(jacobians[k].nrows()) != npoints)
      arts::user_error("The Jacobian by input {} of the model has {} rows, but there are {} points, a row per point",
                       k,
                       jacobians[k].nrows(),
                       npoints);
  }
}
}  // namespace field_model
