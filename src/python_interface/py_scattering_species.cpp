#include <core/scattering/particle_habit.h>
#include <core/scattering/single_scattering_data.h>
#include <nanobind/nanobind.h>
#include <nanobind/stl/bind_vector.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/shared_ptr.h>
#include <nanobind/stl/string_view.h>
#include <nanobind/stl/variant.h>
#include <nanobind/stl/vector.h>
#include <python_interface.h>

#include <stdexcept>

#include "hpy_arts.h"
#include "hpy_numpy.h"
#include "hpy_python_callable.h"

namespace Python {

[[nodiscard]] static auto bind_phase_matrix_data_tro_gridded(py::module_& m, const std::string& class_name) {
  using PMD = scattering::PhaseMatrixData<scattering::Format::TRO, scattering::Representation::Gridded>;

  py::class_<PMD, CompactPlanarMuelmatTensor3> s(m, class_name.c_str());
  s.def(
       "__init__",
       [](PMD*                          self,
          std::shared_ptr<const Vector> t_grid,
          std::shared_ptr<const Vector> f_grid,
          scattering::ZenithAngleGrid   za_grid) {
         new (self) PMD{t_grid, f_grid, std::make_shared<const scattering::ZenithAngleGrid>(std::move(za_grid))};
       },
       py::arg("t_grid"),
       py::arg("f_grid"),
       py::arg("za_scat_grid"))
      // Bind methods, such as `extract_backscatter_matrix` and `extract_forwardscatter_matrix`
      //   .def("extract_backscatter_matrix",
      //        &PMD::extract_backscatter_matrix,
      //        "Extract backscatter matrix")
      //   .def("extract_forwardscatter_matrix",
      //        &PMD::extract_forwardscatter_matrix,
      //        "Extract forward scatter matrix")

      .def("get_t_grid", &PMD::get_t_grid, "Get temperature grid")
      .def("get_f_grid", &PMD::get_f_grid, "Get frequency grid")
      .def(
          "get_za_scat_grid",
          [](const PMD& pmd) {
            if (pmd.get_za_scat_grid()) return *(pmd.get_za_scat_grid());
            throw std::runtime_error("PMD Zenith angle grid not initialized");
          },
          "Get scattering zenith angle grid")

      .def(
          "to_spectral",
          [](const PMD& obj, Index degree) { return obj.to_spectral(degree); },
          "degree"_a,
          R"(The Legendre series to degree, exactly that of the function the data define

That function is linear in the scattering angle between the nodes and constant
beyond the first and the last.  Use legendre_report to see how well the degree
resolves it.)")
      .def("legendre_report",
           &PMD::legendre_report,
           "spectral"_a,
           "How well a Legendre series (e.g. to_spectral(degree)) represents this phase matrix")

      // Bind other member functions
      .def("integrate_phase_matrix", &PMD::integrate_phase_matrix, "Integrate phase matrix")

      // Bind the extraction of stokes coefficients
      .def("extract_stokes_coeffs", &PMD::extract_stokes_coeffs, "Extract stokes coefficients from phase matrix");

  // Bind regrid method
  //   .def("regrid", &PMD::regrid, "Regrid phase matrix");
  return s;
}

[[nodiscard]] static auto bind_phase_matrix_data_tro_spectral(py::module_& m, const std::string& class_name) {
  using PMD = scattering::PhaseMatrixData<scattering::Format::TRO, scattering::Representation::Spectral>;
  py::class_<PMD, CompactPlanarMuelmatTensor3> s(m, class_name.c_str());
  s.def(py::init<>())
      //   .def(py::init<std::shared_ptr<const Vector>,
      //                 std::shared_ptr<const Vector>,
      //                 std::shared_ptr<scattering::SHT>>(),
      //        py::arg("t_grid"),
      //        py::arg("f_grid"),
      //        py::arg("sht"))

      //   .def("extract_backscatter_matrix",
      //        &PMD::extract_backscatter_matrix,
      //        "Extract backscatter matrix")
      //   .def("extract_forwardscatter_matrix",
      //        &PMD::extract_forwardscatter_matrix,
      //        "Extract forward scatter matrix")

      .def("get_t_grid", &PMD::get_t_grid, "Get temperature grid")
      .def("get_f_grid", &PMD::get_f_grid, "Get frequency grid")

      .def("get_degree", &PMD::get_degree, "The highest Legendre degree")
      .def(
          "to_gridded",
          [](const PMD& obj) { return obj.to_gridded(); },
          "The series at the 2 degree + 2 Gauss-Legendre nodes")
      .def(
          "to_gridded",
          [](const PMD& obj, scattering::ZenithAngleGrid za_scat_grid) {
            return obj.to_gridded(std::make_shared<const scattering::ZenithAngleGrid>(std::move(za_scat_grid)));
          },
          "za_scat_grid"_a,
          "The series at the scattering angles of a grid, exactly")
      .def(
          "to_lab_frame_fourier_modes",
          [](const PMD& obj, const Vector& za_inc_grid, scattering::ZenithAngleGrid za_scat_grid, Index max_mode) {
            return obj.to_lab_frame_fourier_modes(
                std::make_shared<const Vector>(za_inc_grid),
                std::make_shared<const scattering::ZenithAngleGrid>(std::move(za_scat_grid)),
                max_mode);
          },
          "za_inc_grid"_a,
          "za_scat_grid"_a,
          "max_mode"_a,
          "The azimuthal Fourier modes of the laboratory-frame phase matrix of the series, exactly")
      .def("integrate_phase_matrix", &PMD::integrate_phase_matrix, "Integrate phase matrix")
      .def("extract_stokes_coeffs", &PMD::extract_stokes_coeffs, "Extract stokes coefficients from phase matrix");
  //   .def("regrid", &PMD::regrid, "Regrid phase matrix");
  return s;
}

[[nodiscard]] static auto bind_phase_matrix_data_aro_gridded(py::module_& m, const std::string& class_name) {
  using PMD = scattering::PhaseMatrixData<scattering::Format::ARO, scattering::Representation::Gridded>;

  py::class_<PMD, MuelmatTensor5> s(m, class_name.c_str());
  s.def(py::init<>())
      .def("to_fourier",
           &PMD::to_fourier,
           "max_mode"_a,
           "The azimuthal Fourier modes, exactly those of the data linear in the azimuth difference over one period");
  return s;
}

[[nodiscard]] static auto bind_phase_matrix_data_aro_fourier(py::module_& m, const std::string& class_name) {
  using PMD = scattering::PhaseMatrixData<scattering::Format::ARO, scattering::Representation::Fourier>;

  py::class_<PMD, MuelmatTensor6> s(m, class_name.c_str());
  s.def(py::init<>())
      .def("get_t_grid", &PMD::get_t_grid, "Temperature grid")
      .def("get_f_grid", &PMD::get_f_grid, "Frequency grid")
      .def("get_za_inc_grid", &PMD::get_za_inc_grid, "Incidence zenith angles [deg]")
      .def(
          "get_za_scat_grid", [](const PMD& p) { return *p.get_za_scat_grid(); }, "Scattering zenith angles [deg]")
      .def("get_max_mode", &PMD::get_max_mode, "The highest Fourier mode")
      .def("get_phase_integral",
           &PMD::get_phase_integral,
           "int Z11 dOmega over all scattering directions [t, f, za_inc]; NaN where the data do not tell")
      .def(
          "to_gridded",
          [](const PMD& p, const Vector& delta_aa_grid) {
            return p.to_gridded(std::make_shared<const Vector>(delta_aa_grid));
          },
          "delta_aa_grid"_a,
          "The phase matrix at azimuth differences [deg], exactly")
      .def("to_fourier", &PMD::to_fourier, "max_mode"_a, "The modes truncated to a lower highest mode");
  s.doc() = R"(Azimuthal Fourier modes of a laboratory-frame phase matrix

Mueller matrices [t, f, za_inc, za_scat, m, 2]: Z(Delta) = sum_m C_m cos(m Delta) + S_m sin(m Delta),
with C at index 0 and S at index 1 of the sixth axis; as an array [t, f, za_inc, za_scat, m, 2, 4, 4].)";
  return s;
}

template <scattering::Representation repr> [[nodiscard]]
auto bind_absorption_vector_data_tro(py::module_& m, const std::string& name) {
  using AVD = scattering::AbsorptionVectorData<scattering::Format::TRO, repr>;
  py::class_<AVD, CompactPlanarStokvecMatrix> s(m, name.c_str());
  s.def(py::init<>())
      .def(py::init<std::shared_ptr<const Vector>, std::shared_ptr<const Vector>>(), "t_grid"_a, "f_grid"_a);
  return s;
}

template <scattering::Representation repr> [[nodiscard]]
auto bind_absorption_vector_data_aro(py::module_& m, const std::string& name) {
  using AVD = scattering::AbsorptionVectorData<scattering::Format::ARO, repr>;
  py::class_<AVD, CompactPlanarStokvecTensor3> s(m, name.c_str());
  s.def(py::init<>())
      .def(py::init<std::shared_ptr<const Vector>, std::shared_ptr<const Vector>, std::shared_ptr<const Vector>>(),
           "t_grid"_a,
           "f_grid"_a,
           "za_inc_grid"_a);
  //   .def("regrid",
  //        &AVD::regrid,
  //        "grids"_a,
  //        "weights"_a,
  //        "Regrid absorption vector");
  return s;
}

template <scattering::Representation repr> [[nodiscard]]
auto bind_extinction_matrix_data_tro(py::module_& m, const std::string& name) {
  using EMD = scattering::ExtinctionMatrixData<scattering::Format::TRO, repr>;
  py::class_<EMD, CompactPlanarPropmatMatrix> s(m, name.c_str());
  s.def(py::init<>())
      .def(py::init<std::shared_ptr<const Vector>, std::shared_ptr<const Vector>>(), "t_grid"_a, "f_grid"_a);
  //   .def("regrid",
  //        &EMD::regrid,
  //        "grids"_a,
  //        "weights"_a,
  //        "Regrid extinction matrix");
  return s;
}

template <scattering::Representation repr> [[nodiscard]]
auto bind_extinction_matrix_data_aro(py::module_& m, const std::string& name) {
  using EMD = scattering::ExtinctionMatrixData<scattering::Format::ARO, repr>;
  py::class_<EMD, CompactPlanarPropmatTensor3> s(m, name.c_str());
  s.def(py::init<>())
      .def(py::init<std::shared_ptr<const Vector>, std::shared_ptr<const Vector>, std::shared_ptr<const Vector>>(),
           "t_grid"_a,
           "f_grid"_a,
           "za_inc_grid"_a);
  //   .def("regrid",
  //        &EMD::regrid,
  //        "grids"_a,
  //        "weights"_a,
  //        "Regrid extinction matrix");
  return s;
}

template <scattering::Format format, scattering::Representation repr> [[nodiscard]]
auto bind_single_scattering_data(py::module_& m, const std::string& name) {
  using SSDClass = scattering::SingleScatteringData<format, repr>;

  py::class_<SSDClass> s(m, name.c_str());
  //   s.def(py::init<scattering::PhaseMatrixData<format, repr>,
  //                  scattering::ExtinctionMatrixData<format, repr>,
  //                  scattering::AbsorptionVectorData<format, repr>,
  //                  scattering::BackscatterMatrixData<format>,
  //                  scattering::ForwardscatterMatrixData<format>>(),
  //         "phase_matrix"_a,
  //         "extinction_matrix"_a,
  //         "absorption_vector"_a,
  //         "backscatter_matrix"_a,
  //         "forwardscatter_matrix"_a)
  //   s.def(py::init<scattering::ParticleProperties,
  //                 scattering::PhaseMatrixData<format, repr>,
  //                 scattering::ExtinctionMatrixData<format, repr>,
  //                 scattering::AbsorptionVectorData<format, repr>,
  //                 scattering::BackscatterMatrixData<format>,
  //                 scattering::ForwardscatterMatrixData<format>>(),
  //        "properties"_a,
  //        "phase_matrix"_a,
  //        "extinction_matrix"_a,
  //        "absorption_vector"_a,
  //        "backscatter_matrix"_a,
  //        "forwardscatter_matrix"_a)
  s.def_rw("properties", &SSDClass::properties, "Particle properties\n\n.. :class:`object`")
      .def_rw("phase_matrix", &SSDClass::phase_matrix, "Phase matrix\n\n.. :class:`object`")
      .def_rw("extinction_matrix", &SSDClass::extinction_matrix, "Extinction matrix\n\n.. :class:`object`")
      .def_rw("absorption_vector", &SSDClass::absorption_vector, "Absorption vector\n\n.. :class:`object`")
      .def_rw("backscatter_matrix", &SSDClass::backscatter_matrix, "Back scatter matrix\n\n.. :class:`object`")
      .def_rw("forwardscatter_matrix", &SSDClass::forwardscatter_matrix, "Forward scatter matrix\n\n.. :class:`object`")
      .def_static("from_legacy_tro", &SSDClass::from_legacy_tro, "ssd"_a, "smd"_a, "Create from legacy TRO")
      .def(
          "to_spectral",
          &SSDClass::to_spectral,
          "l"_a,
          "m"_a = 0,
          "The spectral form: TRO data as the Legendre series to degree l (m = 0), ARO data as the SHT of degree l and order m")
      .def("__repr__", [](const SSDClass& ssd) {
        std::ostringstream oss;
        oss << ssd;
        return oss.str();
      });
  if constexpr (format == scattering::Format::TRO and repr == scattering::Representation::Gridded) {
    s.def(
        "to_spectral_with_report",
        [](const SSDClass& ssd, Index degree) { return scattering::to_spectral_with_report(ssd, degree); },
        "degree"_a,
        "The Legendre series to degree and the report on how well it represents the data");
  }
  return s;
}

template <scattering::Format format, scattering::Representation repr> [[nodiscard]]
auto bind_bulk_scattering_properties(py::module_& m, const std::string& name) {
  py::class_<scattering::BulkScatteringProperties<format, repr>> s(m, name.c_str());
  s.def_rw("phase_matrix",
           &scattering::BulkScatteringProperties<format, repr>::phase_matrix,
           "Phase matrix\n\n.. :class:`object`")
      .def_rw("extinction_matrix",
              &scattering::BulkScatteringProperties<format, repr>::extinction_matrix,
              "Extinction matrix\n\n.. :class:`object`")
      .def_rw("absorption_vector",
              &scattering::BulkScatteringProperties<format, repr>::absorption_vector,
              "Absorption vector\n\n.. :class:`object`");
  return s;
}

namespace {
using BulkScatteringPropertiesTROGridded =
    std::variant<scattering::BulkScatteringProperties<scattering::Format::TRO, scattering::Representation::Gridded>>;
using BulkScatteringPropertiesAROGridded =
    std::variant<scattering::BulkScatteringProperties<scattering::Format::ARO, scattering::Representation::Gridded>>;

//! Calls f<Point, SpectralPoint>() for each medium: AtmPoint with AtmSpectralPoint, SubsurfacePoint with SubsurfaceSpectralPoint
template <typename F> void for_each_medium(F&& f) {
  f.template operator()<AtmPoint, AtmSpectralPoint>();
  f.template operator()<SubsurfacePoint, SubsurfaceSpectralPoint>();
}

template <typename T> void def_tro_spectral(py::class_<T>& c, const char* doc) {
  for_each_medium([&]<typename Point, typename SpectralPoint>() {
    c.def(
        "tro_spectral",
        [](const T& x, const Point& point, const SpectralPoint& spectral_point, const Vector& f_grid, Index degree) {
          return x.tro_spectral(point, spectral_point, f_grid, degree);
        },
        "point"_a,
        "spectral_point"_a,
        "f_grid"_a,
        "degree"_a,
        doc);
  });
}

template <typename T> void def_tro_gridded(py::class_<T>& c, const char* doc) {
  for_each_medium([&]<typename Point, typename SpectralPoint>() {
    c.def(
        "tro_gridded",
        [](const T&                    x,
           const Point&                point,
           const SpectralPoint&        spectral_point,
           const Vector&               f_grid,
           scattering::ZenithAngleGrid za_grid) {
          return BulkScatteringPropertiesTROGridded{x.tro_gridded(
              point, spectral_point, f_grid, std::make_shared<scattering::ZenithAngleGrid>(std::move(za_grid)))};
        },
        "point"_a,
        "spectral_point"_a,
        "f_grid"_a,
        "za_grid"_a,
        doc);
  });
}

template <typename T> void def_aro_gridded(py::class_<T>& c, const char* doc) {
  for_each_medium([&]<typename Point, typename SpectralPoint>() {
    c.def(
        "aro_gridded",
        [](const T&                    x,
           const Point&                point,
           const SpectralPoint&        spectral_point,
           const Vector&               f_grid,
           const Vector&               za_inc_grid,
           const Vector&               delta_aa_grid,
           scattering::ZenithAngleGrid za_scat_grid) {
          return BulkScatteringPropertiesAROGridded{
              x.aro_gridded(point,
                            spectral_point,
                            f_grid,
                            za_inc_grid,
                            delta_aa_grid,
                            std::make_shared<scattering::ZenithAngleGrid>(std::move(za_scat_grid)))};
        },
        "point"_a,
        "spectral_point"_a,
        "f_grid"_a,
        "za_inc_grid"_a,
        "delta_aa_grid"_a,
        "za_scat_grid"_a,
        doc);
  });
}

template <typename T> void def_aro_fourier(py::class_<T>& c, const char* doc) {
  for_each_medium([&]<typename Point, typename SpectralPoint>() {
    c.def(
        "aro_fourier",
        [](const T&             x,
           const Point&         point,
           const SpectralPoint& spectral_point,
           const Vector&        f_grid,
           const Vector&        za_inc_grid,
           const Vector&        za_scat_grid,
           Index                max_mode) {
          return x.aro_fourier(point, spectral_point, f_grid, za_inc_grid, za_scat_grid, max_mode);
        },
        "point"_a,
        "spectral_point"_a,
        "f_grid"_a,
        "za_inc_grid"_a,
        "za_scat_grid"_a,
        "max_mode"_a,
        doc);
  });
}
}  // namespace

void py_scattering_species(py::module_& m) try {
  py::class_<ScatteringTroSpectralVector> stsv(m, "ScatteringTroSpectralVector");
  stsv.def(py::init<>())
      .def(
          "__init__",
          [](ScatteringTroSpectralVector*              s,
             std::optional<CompactPlanarMuelmatMatrix> phase_matrix,
             CompactPlanarPropmatVector                extinction_matrix,
             CompactPlanarStokvecVector                absorption_vector) {
            new (s) ScatteringTroSpectralVector{.phase_matrix      = std::move(phase_matrix),
                                                .extinction_matrix = std::move(extinction_matrix),
                                                .absorption_vector = std::move(absorption_vector)};
          },
          "phase_matrix"_a.none(),
          "extinction_matrix"_a,
          "absorption_vector"_a,
          "From the bulk Legendre series [f, l] on Y_l0, and the extinction and absorption [f]");
  stsv.def_rw("phase_matrix", &ScatteringTroSpectralVector::phase_matrix, "Phase matrix\n\n.. :class:`object`")
      .def_rw("extinction_matrix",
              &ScatteringTroSpectralVector::extinction_matrix,
              "Extinction matrices [f], K11 as A\n\n.. :class:`~pyarts3.arts.CompactPlanarPropmatVector`")
      .def_rw("absorption_vector",
              &ScatteringTroSpectralVector::absorption_vector,
              "Absorption vectors [f], a1 as I\n\n.. :class:`~pyarts3.arts.CompactPlanarStokvecVector`");
  stsv.def_static(
      "to_gridded",
      [](const CompactPlanarMuelmatMatrix& phase_matrix, const std::shared_ptr<Vector>& f) {
        if (f) { return ScatteringTroSpectralVector::to_general(phase_matrix, f).to_gridded(); }

        const Index nf = phase_matrix.nrows();
        const auto  fs = std::make_shared<Vector>(nlinspace(1, static_cast<Numeric>(nf), nf));
        return ScatteringTroSpectralVector::to_general(phase_matrix, fs).to_gridded();
      },
      "spectral_pm"_a,
      "f"_a.none() = py::none(),
      "Convert spectral to gridded");
  str_interface(stsv);
  stsv.doc() = "Scattering TRO spectral vector";

  py::class_<ScatteringGeneralSpectralTRO> sgstro(m, "ScatteringGeneralSpectralTRO");
  sgstro.def(py::init<>());
  sgstro.def(py::init_implicit<ScatteringGeneralSpectralTROFunc>());
  using sgstro_func_t = ScatteringGeneralSpectralTROFunc::func_t;
  sgstro.def("__init__", [](ScatteringGeneralSpectralTRO* self, const python_function<sgstro_func_t>& f) {
    new (self)
        ScatteringGeneralSpectralTRO{.f = ScatteringGeneralSpectralTROFunc{python_function_of<sgstro_func_t>(f)}};
  });
  py::implicitly_convertible<python_function<sgstro_func_t>, ScatteringGeneralSpectralTRO>();
  sgstro.def(py::init<ScatteringGeneralSpectralTROFunc, Index>(), "f"_a, "degree"_a);
  sgstro.def_rw(
      "f",
      &ScatteringGeneralSpectralTRO::f,
      "The bulk Legendre series as a function of the point (an AtmPoint or a SubsurfacePoint), its "
      "spectral point (an AtmSpectralPoint or a SubsurfaceSpectralPoint), the frequency grid and the degree\n\n.. :class:`~pyarts3.arts.ScatteringGeneralSpectralTROFunc`");
  sgstro.def_rw("degree",
                &ScatteringGeneralSpectralTRO::degree,
                "The degree of the series when the caller does not choose it, as for the azimuthal Fourier modes; "
                "unset while negative\n\n.. :class:`int`");
  sgstro.def("aro_fourier",
             &ScatteringGeneralSpectralTRO::aro_fourier,
             "point"_a,
             "spectral_point"_a,
             "f_grid"_a,
             "za_inc_grid"_a,
             "za_scat_grid"_a,
             "max_mode"_a,
             "The azimuthal Fourier modes to max_mode of the laboratory-frame bulk phase matrix of the series to "
             "degree, at exactly the given zenith angles [deg]");
  sgstro.doc() = "Scattering general spectral TRO";
  str_interface(sgstro);

  py::class_<CallbackScatteringSpecies> css(m, "CallbackScatteringSpecies");
  css.def(py::init<>());
  css.def(py::init_implicit<ScatteringGeneralSpectralTRO>());
  css.def_rw(
      "callback",
      &CallbackScatteringSpecies::callback,
      "The callback, one type per representation of the bulk properties\n\n.. :class:`~pyarts3.arts.ScatteringGeneralSpectralTRO`");
  def_tro_spectral(css,
                   "The bulk Legendre series to degree at a point and its spectral point, of the atmosphere or of the "
                   "subsurface");
  css.doc() = "A scattering species given by a user's callback";
  str_interface(css);

  //
  // ScatSpeciesProperty
  //

  py::class_<ScatteringSpeciesProperty> ssp(m, "ScatteringSpeciesProperty");
  generic_interface(ssp);
  ssp.def(
      "__hash__",
      [](const ScatteringSpeciesProperty& x) { return std::hash<ScatteringSpeciesProperty>{}(x); },
      "Allows hashing");
  ssp.def(py::init<std::string, ParticulateProperty>(), "Constructor")
      .def_rw("species_name", &ScatteringSpeciesProperty::species_name, "Species name\n\n.. :class:`str`")
      .def_rw("pproperty",
              &ScatteringSpeciesProperty::pproperty,
              "Particulate property\n\n.. :class:`~pyarts3.arts.ParticulateProperty`");
  ssp.def("__init__", [](ScatteringSpeciesProperty* self, std::string_view name) {
    new (self) ScatteringSpeciesProperty{ScatteringSpeciesProperty::from_string(name)};
  });
  py::implicitly_convertible<std::string_view, ScatteringSpeciesProperty>();

  //   using BulkScatteringPropertiesTROSpectral =
  //       std::variant<scattering::BulkScatteringProperties<
  //           scattering::Format::TRO,
  //           scattering::Representation::Spectral>>;
  //   using BulkScatteringPropertiesAROSpectral =
  //       std::variant<scattering::BulkScatteringProperties<
  //           scattering::Format::ARO,
  //           scattering::Representation::Spectral>>;

  //
  // Modified gamma PSD
  //

  py::class_<scattering::AirSimpleGasScattering>(m, "AirSimpleGasScattering").def(py::init<>()).doc() =
      "AirSimple molecular scattering coefficient model";

  py::class_<scattering::ConstantGasScattering>(m, "ConstantGasScattering")
      .def(py::init<Numeric>(), "cross_section"_a)
      .def_rw("cross_section",
              &scattering::ConstantGasScattering::cross_section,
              "Molecular scattering cross-section [m^2]\n\n.. :class:`~pyarts3.arts.Numeric`")
      .doc() = "Constant molecular scattering cross-section model";

  py::class_<scattering::IsotropicGasScattering>(m, "IsotropicGasScattering").def(py::init<>()).doc() =
      "Isotropic unpolarized gas-scattering phase matrix";

  py::class_<scattering::RayleighGasScattering>(m, "RayleighGasScattering")
      .def(py::init<Numeric>(), "depolarization_factor"_a = 0.0)
      .def_rw("depolarization_factor",
              &scattering::RayleighGasScattering::depolarization_factor,
              "Rayleigh depolarization factor\n\n.. :class:`~pyarts3.arts.Numeric`")
      .doc() = "Polarized Rayleigh gas-scattering phase matrix";

  py::class_<GasScatterer> gas(m, "GasScatterer");
  gas.def(py::init<>())
      .def(py::init<scattering::GasScatteringCoefficient, scattering::GasScatteringPhaseMatrix>(),
           "coefficient"_a,
           "phase_matrix"_a)
      .def_rw("coefficient",
              &GasScatterer::coefficient,
              "Gas-scattering coefficient model\n\n.. :class:`~pyarts3.arts.AirSimpleGasScattering` or "
              ":class:`~pyarts3.arts.ConstantGasScattering`")
      .def_rw("phase_matrix",
              &GasScatterer::phase_matrix,
              "Gas-scattering phase-matrix model\n\n.. :class:`~pyarts3.arts.IsotropicGasScattering` or "
              ":class:`~pyarts3.arts.RayleighGasScattering`")
      .def_static(
          "air_simple_rayleigh",
          [](Numeric depolarization_factor) {
            return GasScatterer{scattering::AirSimpleGasScattering{},
                                scattering::RayleighGasScattering{depolarization_factor}};
          },
          "depolarization_factor"_a = 0.0,
          "Create an AirSimple coefficient model with a Rayleigh phase matrix.")
      .def_static(
          "constant_isotropic",
          [](Numeric cross_section) {
            return GasScatterer{scattering::ConstantGasScattering{cross_section}, scattering::IsotropicGasScattering{}};
          },
          "cross_section"_a,
          "Create a constant-cross-section model with an isotropic phase matrix.")
      .doc() = "A molecular gas-scattering species";
  def_tro_gridded(gas, "Get bulk scattering properties");
  def_tro_spectral(gas, "Get bulk scattering properties");

  py::class_<HenyeyGreensteinScatterer> hg(m, "HenyeyGreensteinScatterer");
  hg.def(py::init<>())
      .def(py::init<String, String, String>(), "extinction_name"_a, "ssa_name"_a, "g_name"_a)
      .def_rw("extinction_name",
              &HenyeyGreensteinScatterer::extinction_name,
              "The name of the spectral property that is the extinction [m^-1]\n\n.. :class:`~pyarts3.arts.String`")
      .def_rw(
          "ssa_name",
          &HenyeyGreensteinScatterer::ssa_name,
          "The name of the spectral property that is the single scattering albedo\n\n.. :class:`~pyarts3.arts.String`")
      .def_rw(
          "g_name",
          &HenyeyGreensteinScatterer::g_name,
          "The name of the spectral property that is the asymmetry parameter, in [-1, 1]\n\n.. :class:`~pyarts3.arts.String`")
      .doc() =
      "Henyey-Greenstein scatterer: F11 = F22 = p, F33 = F44 = p (3 cos(Theta) - cos^3(Theta)) / 2 and "
      "F12 = F34 = 0, with p the Henyey-Greenstein phase function.  The extinction, single scattering albedo "
      "and asymmetry parameter are the spectral properties of the spectral point with the names held.";
  def_tro_spectral(hg, "Get bulk scattering properties");
  def_tro_gridded(hg, "Get bulk scattering properties");

  py::class_<scattering::IrregularZenithAngleGrid> irr_grid(m, "IrregularZenithAngleGrid");
  irr_grid.def(py::init<Vector>())
      .def_ro("value",
              &scattering::IrregularZenithAngleGrid::angles,
              "Zenith angle grid [deg], strictly ascending in [0, 180]\n\n.. :class:`~pyarts3.arts.ZenGrid`")
      .doc() = "Irregular zenith angle grid";
  common_ndarray(irr_grid);

  py::class_<scattering::GaussLegendreGrid> gauss_grid(m, "GaussLegendreGrid");
  gauss_grid.def(py::init<Index>())
      .def_ro(
          "value",
          &scattering::GaussLegendreGrid::angles,
          "Zenith angle grid for Legendre calculations [deg], strictly ascending in [0, 180]\n\n.. :class:`~pyarts3.arts.ZenGrid`")
      .doc() = "Gaussian Legendre grid";
  common_ndarray(gauss_grid);

  py::class_<scattering::DoubleGaussGrid> double_gauss_grid(m, "DoubleGaussGrid");
  double_gauss_grid.def(py::init<Index>())
      .def_ro(
          "value",
          &scattering::DoubleGaussGrid::angles,
          "Zenith angle grid for Double Gauss calculations [deg], strictly ascending in [0, 180]\n\n.. :class:`~pyarts3.arts.ZenGrid`")
      .doc() = "Double Gaussian grid";
  common_ndarray(double_gauss_grid);

  py::class_<scattering::LobattoGrid> lobatto_grid(m, "LobattoGrid");
  lobatto_grid.def(py::init<Index>())
      .def_ro(
          "value",
          &scattering::LobattoGrid::angles,
          "Zenith angle grid for Lobatto calculations [deg], strictly ascending in [0, 180]\n\n.. :class:`~pyarts3.arts.ZenGrid`")
      .doc() = "Lobatto grid";
  common_ndarray(lobatto_grid);

  py::class_<scattering::FejerGrid> fejer_grid(m, "FejerGrid");
  fejer_grid.def(py::init<Index>())
      .def_ro(
          "value",
          &scattering::FejerGrid::angles,
          "Zenith angle grid for Fejer calculations [deg], strictly ascending in [0, 180]\n\n.. :class:`~pyarts3.arts.ZenGrid`")
      .doc() = "Fejer grid";
  common_ndarray(fejer_grid);

  py::class_<ArrayOfScatteringSpecies> aoss(m, "ArrayOfScatteringSpecies");
  aoss.def(py::init<>())
      .def(py::init_implicit<std::vector<ScatteringSpecies>>())
      .def("add", &ArrayOfScatteringSpecies::add, "Add scattering species");
  def_tro_spectral(aoss, "Get bulk scattering properties");
  def_tro_gridded(aoss, "Get bulk scattering properties");
  def_aro_gridded(aoss, "Get bulk scattering properties");
  def_aro_fourier(
      aoss,
      "The azimuthal Fourier modes m = 0..max_mode of the laboratory-frame bulk phase matrix at the zenith angles");

  generic_interface(aoss);

  bind_phase_matrix_data_tro_gridded(m, "PhaseMatrixDataTROGridded4").doc() =
      "Scattering-plane phase matrices [t, f, za_scat] of totally randomly oriented particles";
  bind_phase_matrix_data_tro_spectral(m, "PhaseMatrixDataTROSpectral4").doc() =
      "The Legendre series [t, f, l] of the scattering-plane phase matrix of totally randomly oriented particles";
  bind_phase_matrix_data_aro_gridded(m, "PhaseMatrixDataAROGridded4").doc() =
      "Laboratory-frame phase matrices [t, f, za_inc, delta_aa, za_scat] of azimuthally randomly oriented particles";
  (void)bind_phase_matrix_data_aro_fourier(m, "PhaseMatrixDataAROFourier4");

  py::class_<scattering::LegendreReport>(m, "LegendreReport")
      .def_ro("reconstruction_error",
              &scattering::LegendreReport::reconstruction_error,
              "[t, f]: the largest :math:`|\\text{series} - \\text{data}|` at the nodes per element, relative to "
              "the largest :math:`|F_{11}|`\n\n.. :class:`CompactPlanarMuelmatMatrix`")
      .def_ro("tail",
              &scattering::LegendreReport::tail,
              "[t, f]: :math:`|a_\\text{degree}|` per element relative to :math:`|a_0|` of F11\n\n"
              ".. :class:`CompactPlanarMuelmatMatrix`")
      .def_ro("min_f11",
              &scattering::LegendreReport::min_f11,
              "[t, f]: the smallest F11 of the series, relative; negative is truncation ringing\n\n.. :class:`Matrix`")
      .def_ro("asymmetry",
              &scattering::LegendreReport::asymmetry,
              "[t, f]: the asymmetry parameter of the series\n\n.. :class:`Matrix`")
      .def_ro("normalisation_error",
              &scattering::LegendreReport::normalisation_error,
              "[t, f]: (2 pi int F11 dcos(Theta) - (K11 - a1)) / K11 of the series, NaN without optics\n\n.. "
              ":class:`Matrix`")
      .doc() = "How well a Legendre series represents gridded TRO scattering data";

  bind_absorption_vector_data_tro<scattering::Representation::Gridded>(m, "AbsorptionVectorDataGriddedTRO4").doc() =
      "Absorption vector data";
  bind_absorption_vector_data_tro<scattering::Representation::Spectral>(m, "AbsorptionVectorDataSpectralTRO4").doc() =
      "Absorption vector data";
  bind_absorption_vector_data_aro<scattering::Representation::Gridded>(m, "AbsorptionVectorDataGriddedARO4").doc() =
      "Absorption vector data";
  bind_absorption_vector_data_aro<scattering::Representation::Spectral>(m, "AbsorptionVectorDataSpectralARO4").doc() =
      "Absorption vector data";
  bind_absorption_vector_data_aro<scattering::Representation::Fourier>(m, "AbsorptionVectorDataFourierARO4").doc() =
      "Absorption vector data";

  bind_extinction_matrix_data_tro<scattering::Representation::Gridded>(m, "ExtinctionMatrixDataGriddedTRO4").doc() =
      "Extinction matrix data";
  bind_extinction_matrix_data_tro<scattering::Representation::Spectral>(m, "ExtinctionMatrixDataSpectralTRO4").doc() =
      "Extinction matrix data";
  bind_extinction_matrix_data_aro<scattering::Representation::Gridded>(m, "ExtinctionMatrixDataGriddedARO4").doc() =
      "Extinction matrix data";
  bind_extinction_matrix_data_aro<scattering::Representation::Spectral>(m, "ExtinctionMatrixDataSpectralARO4").doc() =
      "Extinction matrix data";
  bind_extinction_matrix_data_aro<scattering::Representation::Fourier>(m, "ExtinctionMatrixDataFourierARO4").doc() =
      "Extinction matrix data";

  // ForwardscatterMatrixData is an alias of BackscatterMatrixData. Bind each
  // format once so both existing SSD endpoint properties are usable in Python.
  py::class_<scattering::BackscatterMatrixData<scattering::Format::TRO>, CompactPlanarMuelmatMatrix>(
      m, "BackscatterMatrixDataTRO")
      .doc() = "Forward or backward TRO scattering matrices [temperature, frequency].";
  py::class_<scattering::BackscatterMatrixData<scattering::Format::ARO>, MuelmatTensor3>(m, "BackscatterMatrixDataARO")
      .doc() = "Forward or backward ARO Mueller matrices [temperature, frequency, incident zenith].";

  py::class_<scattering::ParticleProperties>(m, "ParticleProperties")
      .def(py::init<>())
      .def_rw("name", &scattering::ParticleProperties::name, "Name\n\n.. :class:`str`")
      .def_rw("source", &scattering::ParticleProperties::source, "Source\n\n.. :class:`str`")
      .def_rw("refractive_index",
              &scattering::ParticleProperties::refractive_index,
              "Refractive index\n\n.. :class:`float`")
      .def_rw("mass", &scattering::ParticleProperties::mass, "Mass\n\n.. :class:`float`")
      .def_rw("d_veq", &scattering::ParticleProperties::d_veq, "Diameter\n\n.. :class:`float`")
      .def_rw("d_max", &scattering::ParticleProperties::d_max, "Max diameter\n\n.. :class:`float`")
      .doc() = "Particle properties";

  bind_single_scattering_data<scattering::Format::TRO, scattering::Representation::Gridded>(
      m, "SingleScatteringDataTROGridded4")
      .doc() = "Single scattering data";

  bind_single_scattering_data<scattering::Format::ARO, scattering::Representation::Gridded>(
      m, "SingleScatteringDataAROGridded1")
      .doc() = "Single scattering data";
  bind_single_scattering_data<scattering::Format::TRO, scattering::Representation::Spectral>(
      m, "SingleScatteringDataTROSpectral4")
      .doc() = "Single scattering data";
  bind_single_scattering_data<scattering::Format::ARO, scattering::Representation::Spectral>(
      m, "SingleScatteringDataAROSpectral1")
      .doc() = "Single scattering data";

  bind_bulk_scattering_properties<scattering::Format::TRO, scattering::Representation::Gridded>(
      m, "BulkScatteringPropertiesTROGridded4")
      .doc() = "Bulk scattering properties";
  bind_bulk_scattering_properties<scattering::Format::TRO, scattering::Representation::Spectral>(
      m, "BulkScatteringPropertiesTROSpectral4")
      .doc() = "Bulk scattering properties";
  bind_bulk_scattering_properties<scattering::Format::ARO, scattering::Representation::Gridded>(
      m, "BulkScatteringPropertiesAROGridded4")
      .doc() = "Bulk scattering properties";
  bind_bulk_scattering_properties<scattering::Format::ARO, scattering::Representation::Fourier>(
      m, "BulkScatteringPropertiesAROFourier4")
      .doc() = "Bulk scattering properties as azimuthal Fourier modes";

  py::class_<ParticleHabit>(m, "ParticleHabit")
      .def_static("tmatrix",
                  &ParticleHabit::tmatrix,
                  "t_grid"_a,
                  "f_grid"_a,
                  "diameters"_a,
                  "refractive_index"_a,
                  "density"_a,
                  "aspect_ratio"_a       = Vector{1.0},
                  "shape"_a              = ParticleShape::spheroid,
                  "degree"_a             = 0,
                  "coefficients"_a       = ArrayOfVector{},
                  "accuracy"_a           = 0.001,
                  "surface_quadrature"_a = 2,
                  R"(Generate an in-memory, totally randomly oriented particle habit.

The particles hold spectral TRO data: the exact Legendre series of their
scattering matrices.  habit.to_tro_gridded evaluates them on any grid exactly.

Temperatures are in K, frequencies in Hz, volume-equivalent diameters in m,
and material density in kg/m^3. Grids must be positive and strictly increasing.
refractive_index is a complex matrix with shape (temperature, frequency),
using a nonnegative imaginary part. shape is a :class:`~pyarts3.arts.ParticleShape`:
a spheroid (aspect_ratio is the horizontal to rotational axis ratio), a
cylinder (diameter to length ratio), a Chebyshev particle
r_0 (1 + aspect_ratio cos(degree theta)) (aspect_ratio is the deformation, of
magnitude below 1, and degree at least 1; degree is 0 for the other shapes),
or a generalized Chebyshev particle r_0 (1 + c_0 + sum_n c_n cos(n theta)),
whose coefficients c_0, ..., c_N give the shape (aspect_ratio is unused).
aspect_ratio, 1 by default, has one element for all diameters or one per
diameter, and so do the coefficients, which the other shapes must leave empty.
The maximum dimension is the largest distance between two surface points.
accuracy is the T-matrix's convergence accuracy and surface_quadrature its
number of surface quadrature points per degree, which highly aspherical
particles may need more of (see tmatrix.random).

Each diameter represents one particle size; combine the resulting habit with
an ARTS PSD using ScatteringHabit. No external scattering files are needed.
See :doc:`user.tmatrix` for usage and :doc:`dev.tmatrix` for build requirements.
)",
                  py::call_guard<py::gil_scoped_release>())
      .def_static("tmatrix_aro",
                  &ParticleHabit::tmatrix_aro,
                  "t_grid"_a,
                  "f_grid"_a,
                  "diameters"_a,
                  "refractive_index"_a,
                  "density"_a,
                  "za_inc_grid"_a,
                  "delta_aa_grid"_a,
                  "za_scat_grid"_a,
                  "tilt_angles"_a,
                  "tilt_weights"_a,
                  "aspect_ratio"_a       = Vector{1.0},
                  "shape"_a              = ParticleShape::spheroid,
                  "degree"_a             = 0,
                  "coefficients"_a       = ArrayOfVector{},
                  "accuracy"_a           = 0.001,
                  "surface_quadrature"_a = 2,
                  R"(Generate an in-memory, azimuthally randomly oriented particle habit.

The particles hold gridded ARO data on za_inc_grid, delta_aa_grid and
za_scat_grid, in degrees and strictly increasing: the zenith angles of the
incident and scattered propagation directions and the scattered minus the
incident azimuth.  The
particle's symmetry axis is tilted from the vertical by tilt_angles, in
degrees, with tilt_weights, which need not be normalized, and takes every
azimuth alike.  The average over the azimuth and the absorption vector's
integral over the incident directions are exact for the truncated T-matrix.

The other arguments are those of tmatrix.
)",
                  py::call_guard<py::gil_scoped_release>())
      .def_static(
          "sphere",
          [](Vector                             t,
             Vector                             f,
             Vector                             d,
             const scattering::ZenithAngleGrid& za,
             const ComplexMatrix&               m,
             Numeric                            density) { return ParticleHabit::sphere(t, f, d, za, m, density); },
          "t_grid"_a,
          "f_grid"_a,
          "diameters"_a,
          "za_scat_grid"_a,
          "refractive_index"_a,
          "density"_a,
          "Create a Mie sphere habit. Supply temperature [K], frequency [Hz], diameters [m], density [kg/m3], and complex refractive indices with axes (temperature, frequency). Imaginary parts must be nonnegative.")
      .def_static(
          "liquid_sphere",
          [](Vector t_grid, Vector f_grid, Vector diameters, const scattering::ZenithAngleGrid& za_scat_grid) {
            return ParticleHabit::liquid_sphere(t_grid, f_grid, diameters, za_scat_grid);
          },
          "t_grid"_a,
          "f_grid"_a,
          "diameters"_a,
          "za_scat_grid"_a,
          "Create a totally-random liquid-sphere habit with ARTS' Mie solver")
      .def_static("from_legacy_tro", &ParticleHabit::from_legacy_tro, "ssd"_a, "smd"_a, "Create from legacy TRO")
      .def_static("from_legacy_aro", &ParticleHabit::from_legacy_aro, "ssd"_a, "smd"_a, "Create from legacy ARO")
      .def("to_tro_spectral",
           &ParticleHabit::to_tro_spectral,
           "t_grid"_a,
           "f_grid"_a,
           "l"_a,
           "Convert scattering data to TRO spectral format")
      .def(
          "to_tro_spectral_with_report",
          [](const ParticleHabit& habit, const Vector& t_grid, const Vector& f_grid, Index l) {
            return scattering::to_tro_spectral_with_report(habit, t_grid, f_grid, l);
          },
          "t_grid"_a,
          "f_grid"_a,
          "l"_a,
          R"(The habit as Legendre series to degree l on the grids, and a LegendreReport per particle

The reports are on each particle's own grids, before regridding.)")

      .def(
          "__getitem__",
          [](ParticleHabit& habit, Index ind) { return habit[ind % habit.size()]; },
          py::rv_policy::reference_internal)
      .def("__len__", [](ParticleHabit& habit) { return habit.size(); })
      .def(
          "size", [](ParticleHabit& habit) { return habit.size(); }, "Get the size")
      .def(
          "get_sizes",
          [](ParticleHabit& habit, const SizeParameter& param) { return habit.get_sizes(param); },
          "Get sizes")
      .def(
          "get_size_mass_info",
          [](ParticleHabit& habit, const SizeParameter& param) { return habit.get_size_mass_info(param); },
          "Get mass information")
      .doc() = "Particle habit";

  py::class_<ScatteringHabit> habit(m, "ScatteringHabit");
  habit
      .def(py::init<const ParticleHabit&, const PSD&, Numeric, Numeric>(),
           py::arg("particle_habit"),
           py::arg("psd"),
           py::arg("mass_size_rel_a") = -1.0,
           py::arg("mass_size_rel_b") = -1.0)
      .doc() =
      "A scattering habit combines a particle habit with a PSD so that it can be used as a scattering species.";
  def_tro_spectral(
      habit,
      "The bulk Legendre series to degree; every particle must hold a TRO Legendre series of at least that degree");
  def_aro_fourier(habit, "The azimuthal Fourier modes of the laboratory-frame bulk phase matrix");

} catch (std::exception& e) {
  throw std::runtime_error(arts::format("DEV ERROR:\nCannot initialize scattering species:\n{}", e.what()));
};
}  // namespace Python
