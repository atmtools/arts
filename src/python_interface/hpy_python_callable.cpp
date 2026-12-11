#include "hpy_python_callable.h"

namespace Python {
namespace {
py::object* checked(py::object fn) {
  if (not PyCallable_Check(fn.ptr())) throw py::type_error("A Python function is required");
  return new py::object(std::move(fn));
}

//! Releases the Python object with the GIL held, as releasing it may run any Python code, or leaks it if the
//! interpreter is already gone
void release(py::object* ptr) {
  if (py::is_alive()) {
    py::gil_scoped_acquire gil{};
    delete ptr;
  } else {
    ptr->release();
    delete ptr;
  }
}
}  // namespace

python_callable::python_callable(py::object fn) : f(checked(std::move(fn)), release) {}

const py::object& python_callable::function() const { return *f; }
}  // namespace Python
