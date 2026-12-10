#pragma once

#include <debug.h>
#include <nanobind/nanobind.h>

#include <concepts>
#include <functional>
#include <memory>
#include <type_traits>
#include <utility>

namespace Python {
namespace py = nanobind;

/** A Python function held by C++
 *
 * The C++ copies share the one Python object, so copying or destroying a copy never touches Python.  The last copy
 * releases the object with the GIL held, as releasing it may run any Python code, or leaks it if the interpreter is
 * already gone.  The function is called with the GIL held, as it may run any Python code, for the whole call: the
 * conversion of the arguments to Python, the call, and the conversion of its result back to C++.
 */
class python_callable {
  std::shared_ptr<py::object> f;

  static py::object* checked(py::object fn) {
    if (not PyCallable_Check(fn.ptr())) throw py::type_error("A Python function is required");
    return new py::object(std::move(fn));
  }

 public:
  //! Holds fn, which must be callable; created with the GIL held, as from a binding
  explicit python_callable(py::object fn)
      : f(checked(std::move(fn)), [](py::object* ptr) {
          if (py::is_alive()) {
            py::gil_scoped_acquire gil{};
            delete ptr;
          } else {
            ptr->release();
            delete ptr;
          }
        }) {}

  //! The Python function itself, only to be used with the GIL held
  [[nodiscard]] const py::object& function() const { return *f; }

  //! Calls the function with args and returns its result as an R, all with the GIL held
  template <typename R, typename... Ts> R call(Ts&&... args) const {
    py::gil_scoped_acquire gil{};
    const py::object       result = (*f)(std::forward<Ts>(args)...);

    if constexpr (not std::is_void_v<R>) {
      static_assert(std::default_initializable<R>, "Implement the conversion of a result that cannot be default made");
      R out{};
      if (not py::try_cast(result, out))
        arts::user_error("The Python function returned {}, which is not of the type that it must return",
                         py::repr(result).c_str());
      return out;
    }
  }
};

/** A Python function, given as the std::function F = std::function<R(Args...)> that it is used as
 *
 * The binding takes it as a Python callable of that signature, and makes the F that calls it by python_function_of.
 */
template <typename F> struct python_function_type;

template <typename R, typename... Args> struct python_function_type<std::function<R(Args...)>> {
  //! The Python callable of the signature of F, as a binding takes it
  using type = py::typed<py::callable, R(Args...)>;

  //! The F that calls the Python function
  static std::function<R(Args...)> make(python_callable c) {
    return [c = std::move(c)](Args... args) -> R { return c.template call<R>(std::forward<Args>(args)...); };
  }
};

//! The Python callable of the signature of the std::function F, as a binding takes it
template <typename F> using python_function = typename python_function_type<F>::type;

//! The std::function F that calls the Python function f
template <typename F> F python_function_of(const py::object& f) {
  return python_function_type<F>::make(python_callable{f});
}
}  // namespace Python
