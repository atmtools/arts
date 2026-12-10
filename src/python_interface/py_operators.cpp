#include <functional_list.h>
#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>
#include <nanobind/stl/function.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/string_view.h>
#include <nanobind/stl/variant.h>
#include <nanobind/stl/vector.h>
#include <operators.h>

#include <ranges>

#include "henyey_greenstein.h"
#include "hpy_arts.h"
#include "hpy_list_operator.h"
#include "hpy_numpy.h"

namespace Python {
namespace {
template <typename> using as_object = py::object;

template <typename R, typename... Args>
py::class_<CustomOperator<R, Args...>>& defaults_to_python(py::class_<CustomOperator<R, Args...>>& cop, auto... py_args)
    requires(sizeof...(Args) == sizeof...(py_args)) {
  using self_t    = CustomOperator<R, Args...>;
  using func_t    = self_t::func_t;
  using structs_t = xml_io_stream_functional<func_t>::structs_t;

  // The structs are kept as they are (not wrapped as Python callables), so they can be saved.
  // These must come before the callable, as the structs are themselves callable.
  if constexpr (not std::same_as<void, structs_t>) {
    [&cop]<typename... Ts>(std::type_identity<std::variant<Ts...>>) {
      (cop.def("__init__", [](self_t* op, const Ts& x) { new (op) self_t{.f = x}; }, "f"_a), ...);
      (py::implicitly_convertible<Ts, self_t>(), ...);
    }(std::type_identity<structs_t>{});
  }

  cop.def(
      "__init__",
      [](self_t* op, func_t f) {
        new (op) self_t([f = std::move(f)](Args... args) {
          py::gil_scoped_acquire gil{};
          return f(args...);
        });
      },
      "f"_a);
  py::implicitly_convertible<func_t, self_t>();

  if constexpr ((std::same_as<Args, Numeric> and ...)) {
    // Purely numeric operators also take numpy arrays, element by element
    cop.def(
        "__call__",
        [](const self_t& self, as_object<Args>... args) {
          return vectorize([op = &self](Args... x) { return (*op)(x...); }, args...);
        },
        py_args...);
  } else {
    cop.def("__call__", [](const self_t& self, Args... args) { return self(args...); }, py_args...);
  }

  generic_interface(cop);
  return cop;
}

template <typename> using numpy_coordinate = py::object;

/** The Python interface of an operator called with lists, CustomOperator<Vector, ConstVectorView...>
 *
 * It is made from a Python function of one Vector per coordinate that returns a Vector of the values, from a function
 * of the coordinates of a single point by the number-to-list struct Numeric (the static from_numeric, named by
 * the arity), or from one of the structs that such a function can be saved as, so that it can still be saved.  It is
 * called with the coordinates, and returns the values.
 */
template <typename Numeric_t, typename... Args>
void list_operator_to_python(py::class_<CustomOperator<Vector, Args...>>& cop,
                             const char*                                  from_numeric,
                             auto... py_args) requires(sizeof...(Args) == sizeof...(py_args)) {
  using self_t    = CustomOperator<Vector, Args...>;
  using numeric_t = decltype(Numeric_t::f);
  using structs_t = xml_io_stream_functional<typename self_t::func_t>::structs_t;

  // The structs that evaluate lists themselves, as they are saved, which come first, as they are themselves callable
  [&cop]<typename... Ts>(std::type_identity<std::variant<Ts...>>) {
    const auto add = [&cop]<typename T>(std::type_identity<T>) {
      if constexpr (not std::same_as<T, Numeric_t>) {
        cop.def("__init__", [](self_t* op, const T& x) { new (op) self_t{x}; }, "f"_a);
        py::implicitly_convertible<T, self_t>();
      }
    };
    (add(std::type_identity<Ts>{}), ...);
  }(std::type_identity<structs_t>{});

  cop.def(
      "__init__",
      [](self_t* op, list_python_function<Args...> f) { new (op) self_t{list_operator<Args...>(std::move(f))}; },
      "f"_a,
      "Initialize with a function of one Vector per coordinate that returns a Vector of the values");
  py::implicitly_convertible<list_python_function<Args...>, self_t>();

  cop.def_static(
      from_numeric,
      [](numeric_t f) { return self_t{Numeric_t{std::move(f)}}; },
      "func"_a,
      "Create the operator from a function of the coordinates of a single point, called at each point.");

  // The values at points: numbers or arrays, broadcast against each other, and the values of their shape
  cop.def(
      "__call__",
      [](const self_t& f, numpy_coordinate<Args>... x) -> py::object {
        auto             np    = py::module_::import_("numpy");
        const py::object b     = np.attr("broadcast_arrays")(np.attr("asarray")(x, "dtype"_a = "float64")...);
        const py::object shape = b[0].attr("shape");

        const auto flat = [&](const py::object& a) {
          return py::cast<Vector>(np.attr("ascontiguousarray")(np.attr("ravel")(a)));
        };
        const auto xs = [&]<Size... I>(std::index_sequence<I...>) {
          return std::array<Vector, sizeof...(Args)>{flat(b[I])...};
        }(std::make_index_sequence<sizeof...(Args)>{});

        Vector out = list_values(std::apply(f, xs), xs[0].size());

        if (py::len(shape) == 0) return py::cast(out[0]);
        return np.attr("reshape")(np.attr("array")(py::cast(std::move(out))), shape);
      },
      py_args...,
      "The values at points, given as numbers or arrays of their coordinates, of their broadcast shape");

  generic_interface(cop);
}
}  // namespace

void py_operators(py::module_& m) {
  py::class_<WaterEquivalentPressureMK05> mk05(m, "WaterEquivalentPressureMK05");
  generic_interface(mk05);
  mk05.def(
          "__init__",
          [](WaterEquivalentPressureMK05* x, bool only_liquid) { new (x) WaterEquivalentPressureMK05{only_liquid}; },
          "only_liquid"_a)
      .def_rw("only_liquid",
              &WaterEquivalentPressureMK05::only_liquid,
              "Use the pressure over liquid water also below 0 C, otherwise over ice.\n\n.. :class:`bool`")
      .def(
          "__call__",
          [](const WaterEquivalentPressureMK05& self, py::object t) {
            return vectorize([&self](Numeric t) { return self(t); }, t);
          },
          "t"_a,
          "The water equivalent saturation pressure [Pa] at the temperature [K]");
  mk05.doc() = "Water equivalent saturation pressure [Pa] from temperature [K], by Murphy and Koop (2005)";

  py::class_<ScatteringGeneralSpectralTROFunc> sgstro(m, "ScatteringGeneralSpectralTROFunc");
  defaults_to_python(sgstro, "point"_a, "spectral_point"_a, "f_grid"_a, "degree"_a);
  sgstro.doc() =
      "A callback to get the bulk Legendre series of a species at a point, an AtmPoint or a SubsurfacePoint, and "
      "its spectral point, an AtmSpectralPoint or a SubsurfaceSpectralPoint.";

  py::class_<NumericUnaryOperator> nuop(m, "NumericUnaryOperator");
  list_operator_to_python<unary::UnaryFunctionalNumeric>(nuop, "from_unary", "x"_a);
  nuop.doc() = "A function of a list of numbers, called with the whole list at once, one value per element.";

  py::class_<Geodetic2Operator> g2op(m, "Geodetic2Operator");
  list_operator_to_python<binary::Geodetic2FunctionalNumeric>(g2op, "from_binary", "lat"_a, "lon"_a);
  g2op.doc() = "A callback to get the values of a field at points, given by their lat, lon coordinates.";

  py::class_<Geodetic3Operator> geop(m, "Geodetic3Operator");
  list_operator_to_python<ternary::Geodetic3FunctionalNumeric>(geop, "from_ternary", "alt"_a, "lat"_a, "lon"_a);
  geop.doc() =
      "A callback to get the values of a geodetic field at points, given by their alt, lat, lon coordinates (or by "
      "their frq, lat, lon coordinates for a spectral surface field).";

  py::class_<SpectralGeodetic3Operator> sg3op(m, "SpectralGeodetic3Operator");
  list_operator_to_python<quaternary::SpectralGeodetic3FunctionalNumeric>(
      sg3op, "from_quaternary", "frq"_a, "alt"_a, "lat"_a, "lon"_a);
  sg3op.doc() =
      "A callback to get the values of a spectral field at points, given by their frq, alt, lat, lon coordinates.";
}
}  // namespace Python
