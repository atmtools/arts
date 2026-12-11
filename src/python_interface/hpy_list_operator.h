#pragma once

#include <nanobind/nanobind.h>
#include <operators.h>

#include <utility>

#include "hpy_arts.h"
#include "hpy_python_callable.h"

namespace Python {
template <typename> using as_vector = Vector;

/** A Python function of an operator called with lists: one Vector per coordinate in, a Vector of the values out
 *
 * The coordinates are given by value, so that each is copied once and then moved to Python, which owns them.
 */
template <typename... Args> using list_python_function = py::typed<py::callable, Vector(as_vector<Args>...)>;

//! The operator called with lists by a Python function of one Vector per coordinate, which returns the values
template <typename... Args> CustomOperator<Vector, Args...> list_operator(const py::object& f) {
  return {.f = [c = python_callable{f}](Args... x) -> Vector {
    return c.template call<Vector>(Vector{std::from_range, x}...);
  }};
}

//! The data of a field, made directly from a Python function of the coordinates as its functional data
template <typename Data, typename... Args>
void list_function_data(py::class_<Data>& c, std::type_identity<CustomOperator<Vector, Args...>>) {
  c.def(
      "__init__",
      [](Data* d, const list_python_function<Args...>& f) { new (d) Data(list_operator<Args...>(f)); },
      "f"_a,
      "Initialize with a function of one Vector per coordinate that returns a Vector of the values");
  py::implicitly_convertible<list_python_function<Args...>, Data>();
}
}  // namespace Python
