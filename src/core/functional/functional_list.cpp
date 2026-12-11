#include "functional_list.h"

Vector list_values(Vector v, Size n) {
  if (v.size() != n) arts::user_error("The function returned {} values for {} points", v.size(), n);
  return v;
}
