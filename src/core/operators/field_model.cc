#include "field_model.h"

#include <debug.h>

namespace field_model {
void evaluated_by_field_only() {
  arts::user_error("The data of a model is evaluated by its field only, as the model reads the data of the field");
}

}  // namespace field_model
