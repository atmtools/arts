#include <nanobind/stl/bind_vector.h>
#include <nanobind/stl/variant.h>
#include <nanobind/stl/vector.h>

#include "hpy_arts.h"
#include "hpy_numpy.h"
#include "hpy_vector.h"
#include "py_rtepack_helpers.h"

namespace Python {
void py_rtepack_muelmat(py::module_ &m) {
  py::class_<Jones> jm(m, "Jones");
  jm.doc() = R"(A Jones matrix.

The linear map of the field of an incident ray to that of an outgoing ray,
``[E_v', E_h'] = J [E_v, E_h]``, with each field in its ray's polarization basis
(see :func:`~pyarts3.arts.rtepack.meridional_basis`).  Rows are the outgoing
components and columns the incident ones.  ``Muelmat(J)`` is its Mueller
matrix, and ``Jones(M)`` the Jones matrix of a non-depolarizing Mueller matrix.
)";
  jm.def(py::init<>(), "The identity")
      .def(py::init<Complex, Complex, Complex, Complex>(), "vv"_a, "vh"_a, "hv"_a, "hh"_a, "The elements, row by row")
      .def(
          "__init__",
          [](Jones *j, const py::ndarray<const Complex, py::shape<2, 2>, py::device::cpu> &a) {
            new (j) Jones{a(0, 0), a(0, 1), a(1, 0), a(1, 1)};
          },
          "J"_a,
          "From a 2 x 2 complex array")
      .def(py::init<const Muelmat &>(),
           "M"_a,
           "The Jones matrix of a non-depolarizing Mueller matrix, up to a global phase that makes its largest "
           "element real and positive.  Throws for a Mueller matrix of no Jones matrix.")
      .def_static("diagonal",
                  &Jones::diagonal,
                  "v"_a,
                  "h"_a,
                  "Independent amplitudes of the vertical and horizontal components, e.g. Fresnel reflection")
      .def_static("rotation",
                  &Jones::rotation,
                  "cos_psi"_a,
                  "sin_psi"_a,
                  "The change to the basis of the same ray turned by psi about its propagation direction")
      .def(
          "__mul__", [](const Jones &a, const Jones &b) { return a * b; }, "b"_a, "The composition: first b, then this")
      .def(
          "__array__",
          [](Jones &x, py::object dtype, py::object copy)
              -> std::variant<py::ndarray<py::numpy, Complex, py::shape<2, 2>, py::c_contig>, py::object> {
            std::array<size_t, 2> shape = {2, 2};
            auto                  np    = py::module_::import_("numpy");
            auto                  w     = py::ndarray<py::numpy, Complex, py::shape<2, 2>, py::c_contig>(
                x.data.data(), 2, shape.data(), py::cast(&x));

            if (not dtype.is_none()) { return np.attr("asarray")(w, "dtype"_a = dtype, "copy"_a = copy); }

            if (copy.is_none() or not py::bool_(copy)) { return w.cast(py::rv_policy::automatic_reference); }
            return w.cast(py::rv_policy::copy);
          },
          "dtype"_a.none() = py::none(),
          "copy"_a.none()  = py::none(),
          "Returns a :class:`~numpy.ndarray` of the object.");

  py::class_<Muelmat> mm(m, "Muelmat");
  mm.def(py::init_implicit<Numeric>())
      .def(py::init_implicit<std::array<Numeric, 16>>())
      .def(
          "__init__",
          [](Muelmat *x, const Jones &J) { new (x) Muelmat{rtepack::to_muelmat(J)}; },
          "J"_a,
          "The Mueller matrix of a :class:`~pyarts3.arts.Jones` matrix")
      .def("is_polarized", &Muelmat::is_polarized, "Check if the Mueller matrix represents a polarized state.")
      .def(
          "__array__",
          [](Muelmat &x, py::object dtype, py::object copy)
              -> std::variant<py::ndarray<py::numpy, Numeric, py::shape<4, 4>, py::c_contig>, py::object> {
            std::array<size_t, 2> shape = {4, 4};
            auto                  np    = py::module_::import_("numpy");
            auto                  w     = py::ndarray<py::numpy, Numeric, py::shape<4, 4>, py::c_contig>(
                x.data.data(), 2, shape.data(), py::cast(&x));

            if (not dtype.is_none()) { return np.attr("asarray")(w, "dtype"_a = dtype, "copy"_a = copy); }

            if (copy.is_none() or not py::bool_(copy)) { return w.cast(py::rv_policy::automatic_reference); }
            return w.cast(py::rv_policy::copy);
          },
          "dtype"_a.none() = py::none(),
          "copy"_a.none()  = py::none(),
          "Returns a :class:`~numpy.ndarray` of the object.")
      .def_prop_rw(
          "value",
          [](py::object &x) { return x.attr("__array__")(); },
          [](Muelmat &x, Muelmat &y) { x = y; },
          "A :class:`~numpy.ndarray` of the object.\n\n.. :class:`~numpy.ndarray`");
  cdata_from_resizable<Muelmat, Numeric, 4, 4>(mm);
  common_ndarray(mm);
  generic_interface(mm);

  auto amm = py::bind_vector<std::vector<Muelmat>>(m, "ArrayOfMuelmat");
  generic_interface(amm);
  vector_interface(amm);
  amm.doc() = "A list of :class:`~pyarts3.arts.Muelmat`";

  py::class_<MuelmatVector> vmm(m, "MuelmatVector");
  vmm.def(
      "is_polarized",
      [](const MuelmatVector &m) { return stdr::any_of(m, [](const Muelmat &mm) { return mm.is_polarized(); }); },
      "Check if the Mueller matrix represents a polarized state.");
  vmm.def(
      "__init__",
      [](MuelmatVector *v, const std::vector<Numeric> &a) {
        new (v) MuelmatVector(a.size());
        stdr::transform(a, v->begin(), [](const Numeric &x) { return Muelmat{x}; });
      },
      "a"_a);
  vmm.def(
      "__init__",
      [](MuelmatVector *v, const std::vector<Muelmat> &a) {
        new (v) MuelmatVector(a.size());
        stdr::transform(a, v->begin(), [](const Muelmat &x) { return x; });
      },
      "a"_a);
  rtepack_array<Muelmat, 1, 4, 4>(vmm);
  generic_interface(vmm);
  py::implicitly_convertible<std::vector<Numeric>, MuelmatVector>();
  py::implicitly_convertible<std::vector<Muelmat>, MuelmatVector>();

  py::class_<MuelmatMatrix> mmm(m, "MuelmatMatrix");
  rtepack_array<Muelmat, 2, 4, 4>(mmm);
  generic_interface(mmm);

  py::class_<MuelmatTensor3> mt3(m, "MuelmatTensor3");
  rtepack_array<Muelmat, 3, 4, 4>(mt3);
  generic_interface(mt3);

  py::class_<MuelmatTensor4> mt4(m, "MuelmatTensor4");
  mt4.doc() = "A 4-tensor of :class:`~pyarts3.arts.Muelmat`";
  rtepack_array<Muelmat, 4, 4, 4>(mt4);
  generic_interface(mt4);

  py::class_<MuelmatTensor5> mt5(m, "MuelmatTensor5");
  mt5.doc() = "A 5-tensor of :class:`~pyarts3.arts.Muelmat`";
  rtepack_array<Muelmat, 5, 4, 4>(mt5);
  generic_interface(mt5);

  py::class_<MuelmatTensor6> mt6(m, "MuelmatTensor6");
  mt6.doc() = "A 6-tensor of :class:`~pyarts3.arts.Muelmat`";
  rtepack_array<Muelmat, 6, 4, 4>(mt6);
  generic_interface(mt6);

  py::class_<CompactPlanarMuelmat> cpm(m, "CompactPlanarMuelmat");
  cpm.def(py::init<Numeric, Numeric, Numeric, Numeric, Numeric, Numeric>(),
          "F11"_a,
          "F12"_a,
          "F22"_a,
          "F33"_a,
          "F34"_a,
          "F44"_a)
      .def(py::init_implicit<std::array<Numeric, 6>>())
      .def("expand", &CompactPlanarMuelmat::expand, "The full 4 x 4 :class:`~pyarts3.arts.Muelmat`")
      .def(
          "__array__",
          [](CompactPlanarMuelmat &x,
             py::object            dtype,
             py::object copy) -> std::variant<py::ndarray<py::numpy, Numeric, py::shape<6>, py::c_contig>, py::object> {
            std::array<size_t, 1> shape = {6};
            auto                  np    = py::module_::import_("numpy");
            auto                  w     = py::ndarray<py::numpy, Numeric, py::shape<6>, py::c_contig>(
                x.data.data(), 1, shape.data(), py::cast(&x));

            if (not dtype.is_none()) { return np.attr("asarray")(w, "dtype"_a = dtype, "copy"_a = copy); }

            if (copy.is_none() or not py::bool_(copy)) { return w.cast(py::rv_policy::automatic_reference); }
            return w.cast(py::rv_policy::copy);
          },
          "dtype"_a.none() = py::none(),
          "copy"_a.none()  = py::none(),
          "Returns a :class:`~numpy.ndarray` of the object, [F11, F12, F22, F33, F34, F44].")
      .def_prop_rw(
          "value",
          [](py::object &x) { return x.attr("__array__")(); },
          [](CompactPlanarMuelmat &x, CompactPlanarMuelmat &y) { x = y; },
          "A :class:`~numpy.ndarray` of the object.\n\n.. :class:`~numpy.ndarray`");
  for (const auto &[name, i] : std::initializer_list<std::pair<const char *, Size>>{
           {"F11", 0}, {"F12", 1}, {"F22", 2}, {"F33", 3}, {"F34", 4}, {"F44", 5}}) {
    cpm.def_prop_rw(
        name,
        [i](const CompactPlanarMuelmat &x) { return x.data[i]; },
        [i](CompactPlanarMuelmat &x, Numeric v) { x.data[i] = v; },
        "An element of the scattering-plane phase matrix\n\n.. :class:`float`");
  }
  cdata_from_resizable<CompactPlanarMuelmat, Numeric, 6>(cpm);
  common_ndarray(cpm);
  generic_interface(cpm);

  py::class_<CompactPlanarMuelmatVector> vcpm(m, "CompactPlanarMuelmatVector");
  rtepack_array<CompactPlanarMuelmat, 1, 6>(vcpm);
  generic_interface(vcpm);
  vcpm.doc() = "A vector of :class:`~pyarts3.arts.CompactPlanarMuelmat`; as an array [n, 6]";

  py::class_<CompactPlanarMuelmatMatrix> mcpm(m, "CompactPlanarMuelmatMatrix");
  rtepack_array<CompactPlanarMuelmat, 2, 6>(mcpm);
  generic_interface(mcpm);

  py::class_<CompactPlanarMuelmatTensor3> tcpm(m, "CompactPlanarMuelmatTensor3");
  rtepack_array<CompactPlanarMuelmat, 3, 6>(tcpm);
  generic_interface(tcpm);
  tcpm.doc() = "A 3-tensor of :class:`~pyarts3.arts.CompactPlanarMuelmat`; as an array [n, m, k, 6]";
}
}  // namespace Python
