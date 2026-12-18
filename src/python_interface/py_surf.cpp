
#include <auto_wsm.h>
#include <debug.h>
#include <nanobind/nanobind.h>
#include <nanobind/stl/array.h>
#include <nanobind/stl/bind_vector.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/tuple.h>
#include <nanobind/stl/unordered_map.h>
#include <nanobind/stl/variant.h>
#include <nanobind/stl/vector.h>
#include <python_interface.h>
#include <species_tags.h>
#include <subsurf_field.h>
#include <subsurf_spectral_field.h>
#include <surf.h>

#include "hpy_arts.h"
#include "hpy_list_operator.h"
#include "hpy_python_callable.h"

namespace Python {
void py_surf(py::module_ &m) try {
  auto tessem = py::class_<TessemNN>(m, "TessemNN");
  tessem.def(py::init<>())
      .def_rw("nb_inputs", &TessemNN::nb_inputs, "Number of neural-network inputs\n\n.. :class:`~pyarts3.arts.Index`")
      .def_rw(
          "nb_outputs", &TessemNN::nb_outputs, "Number of neural-network outputs\n\n.. :class:`~pyarts3.arts.Index`")
      .def_rw(
          "nb_cache", &TessemNN::nb_cache, "Number of hidden neural-network nodes\n\n.. :class:`~pyarts3.arts.Index`")
      .def_rw("b1", &TessemNN::b1, "Hidden-layer biases\n\n.. :class:`~pyarts3.arts.Vector`")
      .def_rw("b2", &TessemNN::b2, "Output-layer biases\n\n.. :class:`~pyarts3.arts.Vector`")
      .def_rw("w1", &TessemNN::w1, "Hidden-layer weights\n\n.. :class:`~pyarts3.arts.Matrix`")
      .def_rw("w2", &TessemNN::w2, "Output-layer weights\n\n.. :class:`~pyarts3.arts.Matrix`")
      .def_rw("x_min", &TessemNN::x_min, "Minimum values used to scale the inputs\n\n.. :class:`~pyarts3.arts.Vector`")
      .def_rw("x_max", &TessemNN::x_max, "Maximum values used to scale the inputs\n\n.. :class:`~pyarts3.arts.Vector`")
      .def_rw("y_min", &TessemNN::y_min, "Minimum values used to scale the outputs\n\n.. :class:`~pyarts3.arts.Vector`")
      .def_rw("y_max", &TessemNN::y_max, "Maximum values used to scale the outputs\n\n.. :class:`~pyarts3.arts.Vector`")
      .def(
          "__call__",
          [](const TessemNN &self, const Vector &input) { return tessem_emissivity(self, input); },
          "input"_a,
          "Evaluate the neural network")
      .def_static(
          "from_ascii",
          [](const String &filename) {
            TessemNN out;
            tessem_read_ascii(filename, out);
            return out;
          },
          "filename"_a,
          "Read an original TESSEM2 neural-network parameter file");
  generic_interface(tessem);

  auto telsem = py::class_<TelsemAtlas>(m, "TelsemAtlas");
  telsem.def(py::init<>())
      .def_ro("ndat", &TelsemAtlas::ndat, "Number of populated atlas cells\n\n.. :class:`~pyarts3.arts.Index`")
      .def_ro_static("nchan", &TelsemAtlas::nchan, "Number of atlas channels\n\n.. :class:`~pyarts3.arts.Index`")
      .def_ro("name", &TelsemAtlas::name, "Atlas name\n\n.. :class:`~pyarts3.arts.String`")
      .def_ro("month", &TelsemAtlas::month, "Atlas month\n\n.. :class:`~pyarts3.arts.Index`")
      .def_ro("dlat", &TelsemAtlas::dlat, "Atlas latitude resolution [degrees]\n\n.. :class:`~pyarts3.arts.Numeric`")
      .def("contains", &TelsemAtlas::contains, "cell_number"_a, "Check whether an atlas cell contains data")
      .def("cell_number", &TelsemAtlas::calc_cellnum, "lat"_a, "lon"_a, "Return the atlas cell number at a position")
      .def("coordinates", &TelsemAtlas::get_coordinates, "cell_number"_a, "Return the coordinates of an atlas cell")
      .def(
          "emissivity",
          [](const TelsemAtlas &self,
             Numeric            lat,
             Numeric            lon,
             Numeric            incidence_angle,
             Numeric            frequency,
             Numeric            max_distance) {
            const auto out = self.emissivity(lat, lon, incidence_angle, frequency, max_distance);
            return std::pair{out[0], out[1]};
          },
          "lat"_a,
          "lon"_a,
          "incidence_angle"_a,
          "frequency"_a,
          "max_distance"_a = -1,
          "Evaluate vertical and horizontal emissivity")
      .def_static(
          "from_ascii",
          [](const String &filename, Index month) {
            TelsemAtlas out;
            telsem_read_ascii(filename, out, month);
            return out;
          },
          "filename"_a,
          "month"_a = 0,
          "Read an original TELSEM2 monthly atlas file");
  generic_interface(telsem);

  auto skfw = py::bind_vector<SurfaceKeyedFlatWeights, py::rv_policy::reference_internal>(m, "SurfaceKeyedFlatWeights");
  skfw.doc() =
      "The derivative of a value at a point with respect to stored values of a *SurfaceField*, as a list of (key, "
      "index, weight): the key of the data, the index into its stored values, and the derivative with respect to that "
      "value";
  generic_interface(skfw);

  auto askfw = py::bind_vector<ArrayOfSurfaceKeyedFlatWeights, py::rv_policy::reference_internal>(
      m, "ArrayOfSurfaceKeyedFlatWeights");
  askfw.doc() = "A list of *SurfaceKeyedFlatWeights*, the derivatives of a value at each point";
  generic_interface(askfw);
  vector_interface(askfw);

  py::class_<Surf::ModelValues> smv(m, "SurfaceModelValues");
  smv.doc() = "The values of a model at points, and the derivatives of each value if asked for";
  generic_interface(smv);
  smv.def(
         "__init__",
         [](Surf::ModelValues *x, Vector values, ArrayOfSurfaceKeyedFlatWeights derivatives) {
           new (x) Surf::ModelValues{.values = std::move(values), .derivatives = std::move(derivatives)};
         },
         "values"_a,
         "derivatives"_a = ArrayOfSurfaceKeyedFlatWeights{})
      .def_rw("values", &Surf::ModelValues::values, "The value at each point.\n\n.. :class:`~pyarts3.arts.Vector`")
      .def_rw("derivatives",
              &Surf::ModelValues::derivatives,
              "The derivatives of the value at each point, with respect to the stored values of the data the model "
              "reads; empty if not asked for.\n\n.. :class:`~pyarts3.arts.ArrayOfSurfaceKeyedFlatWeights`");

  using surface_model_function = py::typed<py::callable, py::object(Vector, Vector, SurfaceField, bool)>;

  py::class_<Surf::ModelField> smf(m, "SurfaceModelField");
  generic_interface(smf);
  smf.def(
         "__init__",
         [](Surf::ModelField *x, std::vector<SurfaceKeyVal> inputs, const surface_model_function &model) {
           new (x) Surf::ModelField{
               .inputs = std::move(inputs),
               .model  = {[c = python_callable{model}](ConstVectorView     lat,
                                                       ConstVectorView     lon,
                                                       const SurfaceField &field,
                                                       bool                derivatives) -> Surf::ModelValues {
                 if (not derivatives)
                   return {.values = c.call<Vector>(Vector{lat}, Vector{lon}, &field, false), .derivatives = {}};

                 auto [values, d] =
                     c.call<std::pair<Vector, ArrayOfSurfaceKeyedFlatWeights>>(Vector{lat}, Vector{lon}, &field, true);
                 return {.values = std::move(values), .derivatives = std::move(d)};
               }}};
         },
         "inputs"_a,
         "model"_a,
         R"(Data that a model gives from the data of other keys of the field.

The model must not read keys whose data is itself that of a model, and must not
evaluate the whole field, as that evaluates the model again.

Parameters
----------
inputs : list
    The keys of the field whose data the model reads.
model : Callable
    ``model(lat, lon, field, derivatives)`` with the coordinates of the points, one
    :class:`~pyarts3.arts.Vector` each, and the field.  It returns the values at the points.  If
    ``derivatives`` is true, it returns ``(values, derivatives)`` from the same evaluation, where
    ``derivatives[i]`` is a list of ``(key, index, weight)`` of point ``i``: the key of an input,
    the index into its stored values, and the derivative of the value at the point with respect
    to that stored value.
)")
      .def_rw(
          "inputs", &Surf::ModelField::inputs, "The keys of the field whose data the model reads.\n\n.. :class:`list`")
      .def(
          "__call__",
          [](const Surf::ModelField &self,
             const Vector           &lat,
             const Vector           &lon,
             const SurfaceField     &field,
             bool                    derivatives) { return self.model(lat, lon, field, derivatives); },
          "lat"_a,
          "lon"_a,
          "field"_a,
          "derivatives"_a = false,
          "The values of the model at the points, and their derivatives if asked for");

  py::class_<Surf::Data> surfdata(m, "SurfaceData");
  surfdata.def(py::init_implicit<GeodeticField2>())
      .def(py::init_implicit<IrregularSphericalData2>())
      .def(py::init_implicit<Numeric>())
      .def(py::init_implicit<Surf::FunctionalData>())
      .def(
          "__init__",
          [](Surf::Data *a, const GriddedField2 &v) { new (a) Surf::Data(GeodeticField2(v)); },
          "v"_a,
          "Initialize with a sorted field")
      .def_rw(
          "data",
          &Surf::Data::data,
          "The data\n\n.. :class:`~pyarts3.arts.GeodeticField2`\n\n.. :class:`~pyarts3.arts.IrregularSphericalData2`\n\n.. :class:`~pyarts3.arts.Numeric`\n\n.. :class:`~pyarts3.arts.Geodetic2Operator`")
      .def_rw("lat_upp",
              &Surf::Data::lat_upp,
              "Upper latitude limit\n\n.. :class:`~pyarts3.arts.InterpolationExtrapolation`")
      .def_rw("lat_low",
              &Surf::Data::lat_low,
              "Lower latitude limit\n\n.. :class:`~pyarts3.arts.InterpolationExtrapolation`")
      .def_rw("lon_upp",
              &Surf::Data::lon_upp,
              "Upper longitude limit\n\n.. :class:`~pyarts3.arts.InterpolationExtrapolation`")
      .def_rw("lon_low",
              &Surf::Data::lon_low,
              "Lower longitude limit\n\n.. :class:`~pyarts3.arts.InterpolationExtrapolation`")
      .def(
          "set_extrapolation",
          [](Surf::Data &self, InterpolationExtrapolation x) {
            self.lat_upp = x;
            self.lat_low = x;
            self.lon_upp = x;
            self.lon_low = x;
          },
          "extrapolation"_a,
          "Set the extrapolation for all dimensions")
      .def(
          "__call__",
          [](const Surf::Data &d, Numeric lat, Numeric lon) { return d.at(lat, lon); },
          "lat"_a,
          "lon"_a,
          "Get a point of data at the position")
      .def(
          "__call__",
          [](const SurfaceData &surf, const Vector &latv, const Vector &lonv) {
            const Size N = latv.size();
            if (N != lonv.size())
              throw std::logic_error(arts::format(R"(Not same size:
  lat: {:B,} (size: {})
  lon: {:B,} (size: {})
)",
                                                  latv,
                                                  latv.size(),
                                                  lonv,
                                                  lonv.size()));

            Vector out(N);
            surf.at(out, latv, lonv);
            return out;
          },
          "lat"_a,
          "lon"_a,
          "Get the data at a list of points")
      .def(
          "ws",
          [](const Surf::Data &d, Numeric lat, Numeric lon) {
            std::vector<std::pair<Index, Numeric>> weights;
            d.flat_weight(weights, lat, lon);
            return weights;
          },
          "lat"_a,
          "lon"_a,
          "Get the weights of neighbors at a position")
      .def_prop_ro("data_type", &Surf::Data::data_type, "The data type\n\n.. :class:`~pyarts3.arts.String`");
  surfdata.doc() = "Surface data";
  py::implicitly_convertible<Surf::FunctionalData, Surf::Data>();
  surfdata.def(
      "__init__",
      [](Surf::Data *a, const Surf::ModelField &model) { new (a) Surf::Data(Surf::FunctionalData{.f = model}); },
      "model"_a,
      "Initialize with the data of a model");
  py::implicitly_convertible<Surf::ModelField, Surf::Data>();
  list_function_data(surfdata, std::type_identity<Surf::FunctionalData>{});
  py::implicitly_convertible<GriddedField2, Surf::Data>();
  generic_interface(surfdata);

  auto aosd  = py::bind_vector<Array<SurfaceData>, py::rv_policy::reference_internal>(m, "ArrayOfSurfaceData");
  aosd.doc() = "A list of surface data";
  vector_interface(aosd);
  generic_interface(aosd);

  py::class_<SurfacePropertyTag> spt(m, "SurfacePropertyTag");
  generic_interface(spt);
  spt.def_rw("name", &SurfacePropertyTag::name, "Name of property\n\n.. :class:`~pyarts3.arts.String`");
  spt.def(py::init_implicit<String>());

  auto pnt = py::class_<SurfacePoint>(m, "SurfacePoint");
  generic_interface(pnt);

  auto asp  = py::bind_vector<ArrayOfSurfacePoint, py::rv_policy::reference_internal>(m, "ArrayOfSurfacePoint");
  asp.doc() = "Array of SurfacePoint";
  generic_interface(asp);
  vector_interface(asp);

  auto fld = py::class_<SurfaceField>(m, "SurfaceField");
  fld.def(
         "__init__",
         [](SurfaceField *sf, const String &planet) {
           new (sf) SurfaceField();
           surf_fieldPlanet(*sf, planet, 0.0);
         },
         "planet"_a)
      .def_rw("ellipsoid",
              &SurfaceField::ellipsoid,
              "Ellipsoid parameters (semi-major axis, semi-minor axis)\n\n.. :class:`~pyarts3.arts.Vector2`");
  fld.def("keys", &SurfaceField::keys, "Available keys");
  fld.def(
      "single_value",
      [](const SurfaceField &f, const SurfaceKeyVal &key, Numeric lat, Numeric lon) {
        return f.single_value(key, lat, lon);
      },
      "key"_a,
      "lat"_a,
      "lon"_a,
      "Get a single value at a position");
  generic_interface(fld);

  py::class_<SurfaceSpectralData> surfsd(m, "SurfaceSpectralData");
  surfsd.def(py::init_implicit<SpectralGeodeticField3>())
      .def(py::init_implicit<IrregularSpectralSphericalData2>())
      .def(py::init_implicit<Numeric>())
      .def(py::init_implicit<Surf::SpectralFunctionalData>())
      .def(
          "__init__",
          [](Surf::SpectralData *a, const GriddedField3 &v) { new (a) Surf::SpectralData(SpectralGeodeticField3(v)); },
          "v"_a,
          "Initialize with a gridded field")
      .def_rw(
          "data",
          &Surf::SpectralData::data,
          "The data.\n\n.. :class:`~pyarts3.arts.SpectralGeodeticField3`\n\n.. :class:`~pyarts3.arts.IrregularSpectralSphericalData2`\n\n.. :class:`~pyarts3.arts.Numeric`\n\n.. :class:`~pyarts3.arts.Geodetic3Operator`")
      .def_rw("frq_upp",
              &Surf::SpectralData::frq_upp,
              "Upper frequency limit\n\n.. :class:`~pyarts3.arts.InterpolationExtrapolation`")
      .def_rw("frq_low",
              &Surf::SpectralData::frq_low,
              "Lower frequency limit\n\n.. :class:`~pyarts3.arts.InterpolationExtrapolation`")
      .def_rw("lat_upp",
              &Surf::SpectralData::lat_upp,
              "Upper latitude limit\n\n.. :class:`~pyarts3.arts.InterpolationExtrapolation`")
      .def_rw("lat_low",
              &Surf::SpectralData::lat_low,
              "Lower latitude limit\n\n.. :class:`~pyarts3.arts.InterpolationExtrapolation`")
      .def_rw("lon_upp",
              &Surf::SpectralData::lon_upp,
              "Upper longitude limit\n\n.. :class:`~pyarts3.arts.InterpolationExtrapolation`")
      .def_rw("lon_low",
              &Surf::SpectralData::lon_low,
              "Lower longitude limit\n\n.. :class:`~pyarts3.arts.InterpolationExtrapolation`")
      .def_rw("log_interpolation",
              &Surf::SpectralData::log_interpolation,
              "Interpolate the logarithm of the data, which must then be positive\n\n.. :class:`bool`")
      .def(
          "set_extrapolation",
          [](Surf::SpectralData &self, InterpolationExtrapolation x) {
            self.frq_upp = x;
            self.frq_low = x;
            self.lat_upp = x;
            self.lat_low = x;
            self.lon_upp = x;
            self.lon_low = x;
          },
          "extrapolation"_a,
          "Set the extrapolation for all dimensions")
      .def(
          "__call__",
          [](const Surf::SpectralData &d, const Matrix &freqs, const Vector &lat, const Vector &lon) {
            Matrix out(freqs.shape());
            d.at(out, freqs, lat, lon);
            return out;
          },
          "freqs"_a,
          "lat"_a,
          "lon"_a,
          "Get the data at the frequencies freqs[i] of the points, point i at (lat[i], lon[i])")
      .def(
          "__call__",
          [](const Surf::SpectralData &d, Numeric frq, Numeric lat, Numeric lon) { return d.at(frq, lat, lon); },
          "frq"_a,
          "lat"_a,
          "lon"_a,
          "Get the data at a frequency and position")
      .def(
          "__call__",
          [](const Surf::SpectralData &d, const AscendingGrid &freq_grid, Numeric lat, Numeric lon) {
            return d.at(freq_grid, lat, lon);
          },
          "freq_grid"_a,
          "lat"_a,
          "lon"_a,
          "Get the data at each frequency of a grid at a position")
      .def(
          "ws",
          [](const Surf::SpectralData &d, Numeric frq, Numeric lat, Numeric lon) {
            std::vector<std::pair<Index, Numeric>> weights;
            d.flat_weight(weights, frq, lat, lon);
            return weights;
          },
          "frq"_a,
          "lat"_a,
          "lon"_a,
          "Get the weights of neighbors at a frequency and position")
      .def_prop_ro("data_type", &Surf::SpectralData::data_type, "The data type\n\n.. :class:`~pyarts3.arts.String`");
  py::implicitly_convertible<Surf::SpectralFunctionalData, Surf::SpectralData>();
  list_function_data(surfsd, std::type_identity<Surf::SpectralFunctionalData>{});
  py::implicitly_convertible<GriddedField3, Surf::SpectralData>();
  generic_interface(surfsd);

  py::class_<SurfaceSpectralPropertyTag> surfsptag(m, "SurfaceSpectralPropertyTag");
  surfsptag.def_rw("name",
                   &SurfaceSpectralPropertyTag::name,
                   "Name of the spectral surface property\n\n.. :class:`~pyarts3.arts.String`");
  surfsptag.def(py::init_implicit<String>());
  generic_interface(surfsptag);

  py::class_<SurfaceSpectralField> surfsf(m, "SurfaceSpectralField");
  surfsf.def(py::init<>());
  surfsf.def_rw(
      "props",
      &SurfaceSpectralField::props,
      "Properties of the spectral surface field\n\n.. :class:`dict[SurfaceSpectralPropertyTag, SurfaceSpectralData]`");
  surfsf
      .def("__setitem__",
           [](SurfaceSpectralField &field, const SurfaceSpectralPropertyTag &x, const SurfaceSpectralData &data) {
             field[x] = data;
           })
      .def(
          "__getitem__",
          [](SurfaceSpectralField &field, const SurfaceSpectralPropertyTag &x) -> SurfaceSpectralData & {
            if (not field.contains(x)) {
              const auto error_message = arts::format("{}", x);
              throw py::key_error(error_message.c_str());
            }
            return field[x];
          },
          py::rv_policy::reference_internal)
      .def("__contains__",
           [](const SurfaceSpectralField &field, const SurfaceSpectralPropertyTag &x) { return field.contains(x); });
  surfsf.def(
      "keys",
      [](const SurfaceSpectralField &field) {
        // Array<SurfaceSpectralPropertyTag> is opaque without a binding, so the keys are returned as a list
        py::list out;
        for (auto &key : field.keys()) out.append(py::cast(key));
        return out;
      },
      "Available keys");
  surfsf.def(
      "__call__",
      [](const SurfaceSpectralField &field, const AscendingGrid &freq_grid, Numeric lat, Numeric lon) {
        return field.at(freq_grid, lat, lon);
      },
      "freq_grid"_a,
      "lat"_a,
      "lon"_a,
      "Get the parameters at each frequency of a grid at a position");
  generic_interface(surfsf);

  py::class_<SurfaceSpectralPoint> surfsp(m, "SurfaceSpectralPoint");
  surfsp.def(py::init<>());
  surfsp.def_rw(
      "props",
      &SurfaceSpectralPoint::props,
      "The parameters, as values on a frequency grid\n\n.. :class:`dict[SurfaceSpectralPropertyTag, Vector]`");
  surfsp
      .def("__setitem__",
           [](SurfaceSpectralPoint &point, const SurfaceSpectralPropertyTag &x, const Vector &v) { point[x] = v; })
      .def(
          "__getitem__",
          [](SurfaceSpectralPoint &point, const SurfaceSpectralPropertyTag &x) -> Vector & {
            if (not point.contains(x)) {
              const auto error_message = arts::format("{}", x);
              throw py::key_error(error_message.c_str());
            }
            return point[x];
          },
          py::rv_policy::reference_internal)
      .def("__contains__",
           [](const SurfaceSpectralPoint &point, const SurfaceSpectralPropertyTag &x) { return point.contains(x); });
  surfsp.def(
      "keys",
      [](const SurfaceSpectralPoint &point) {
        // Array<SurfaceSpectralPropertyTag> is opaque without a binding, so the keys are returned as a list
        py::list out;
        for (auto &key : point.keys()) out.append(py::cast(key));
        return out;
      },
      "Available keys");
  generic_interface(surfsp);
  py::implicitly_convertible<String, SurfaceField>();

  pnt.def_rw("temperature", &SurfacePoint::temperature, "Temperature [K]\n\n.. :class:`~pyarts3.arts.Numeric`")
      .def_rw("elevation", &SurfacePoint::elevation, "Surface elevation [m]\n\n.. :class:`~pyarts3.arts.Numeric`")
      .def_rw("normal", &SurfacePoint::normal, "Surface normal vector\n\n.. :class:`~pyarts3.arts.Vector2`")
      .def(
          "__getitem__",
          [](SurfacePoint &surf, const SurfaceKeyVal &x) {
            if (not surf.contains(x)) {
              const auto error_message = arts::format("{}", x);
              throw py::key_error(error_message.c_str());
            }
            return surf[x];
          },
          py::rv_policy::reference_internal)
      .def("__setitem__", [](SurfacePoint &surf, const SurfaceKeyVal &x, Numeric data) { surf[x] = data; })
      .def("__contains__", [](const SurfacePoint &self, const SurfaceKeyVal &x) { return self.contains(x); })

      .def("keys", &SurfacePoint::keys, "Available keys");

  fld.def(
         "__getitem__",
         [](SurfaceField &surf, const SurfaceKeyVal &x) -> Surf::Data & {
           if (not surf.contains(x)) {
             const auto error_message = arts::format("{}", x);
             throw py::key_error(error_message.c_str());
           }
           return surf[x];
         },
         py::rv_policy::reference_internal)
      .def("__setitem__", [](SurfaceField &surf, const SurfaceKeyVal &x, const Surf::Data &data) { surf[x] = data; })
      .def("__contains__", [](const SurfaceField &self, const SurfaceKeyVal &x) { return self.contains(x); })
      .def(
          "__call__",
          [](const SurfaceField &surf, Numeric lat, Numeric lon) { return surf.at(lat, lon); },
          "lat"_a,
          "lon"_a,
          "Get the data at a point")
      .def(
          "__call__",
          [](const SurfaceField &surf, const Vector &latv, const Vector &lonv) {
            const Size N = latv.size();
            if (N != lonv.size())
              throw std::logic_error(arts::format(R"(Not same size:
  lat: {:B,} (size: {})
  lon: {:B,} (size: {})
)",
                                                  latv,
                                                  latv.size(),
                                                  lonv,
                                                  lonv.size()));

            Array<SurfacePoint> out(N);
            for (Size i = 0; i < N; i++) { out[i] = surf.at(latv[i], lonv[i]); }
            return out;
          },
          "lat"_a,
          "lon"_a,
          "Get the data at a list of points");
  fld.def_rw(
         "other", &SurfaceField::other, "Other data in the surface field\n\n.. :class:`dict[SurfaceKey, SurfaceData]`")
      .def_rw("props",
              &SurfaceField::props,
              "Properties of the surface field\n\n.. :class:`dict[SurfacePropertyTag, SurfaceData]`");

  py::class_<SubsurfacePropertyTag> sptag(m, "SubsurfacePropertyTag");
  sptag.def_rw(
      "name", &SubsurfacePropertyTag::name, "Name of the subsurface property\n\n.. :class:`~pyarts3.arts.String`");
  sptag.def(py::init_implicit<String>());
  generic_interface(sptag);

  py::class_<SubsurfaceField> ssf(m, "SubsurfaceField");
  ssf.def(
      "__init__",
      [](SubsurfaceField *sf, Numeric bottom_depth) {
        new (sf) SubsurfaceField();
        sf->bottom_depth = bottom_depth;
      },
      "bottom_depth"_a);
  ssf.def_rw("other",
             &SubsurfaceField::other,
             "Other data in the subsurface field\n\n.. :class:`dict[SubsurfaceKey, SubsurfaceData]`");
  ssf.def_rw("props",
             &SubsurfaceField::props,
             "Properties of the subsurface field\n\n.. :class:`dict[SubsurfacePropertyTag, SubsurfaceData]`");
  ssf.def_rw("bottom_depth",
             &SubsurfaceField::bottom_depth,
             "The depth of the bottom of the subsurface [m]\n\n.. :class:`~pyarts3.arts.Numeric`");
  ssf.def(
      "__call__",
      [](const SubsurfaceField &d, Numeric alt, Numeric lat, Numeric lon) { return d.at(alt, lat, lon); },
      "alt"_a,
      "lat"_a,
      "lon"_a,
      "Get a point of data at the position, with alt relative to the local surface (negative below it)");
  ssf.def(
      "__call__",
      [](const SubsurfaceField &atm, const Vector &hv, const Vector &latv, const Vector &lonv) {
        const Size N = hv.size();
        if (latv.size() != lonv.size() or N != latv.size())
          throw std::logic_error(arts::format(R"(Not same size:
  h:   {:B,} (size: {})
  lat: {:B,} (size: {})
  lon: {:B,} (size: {})
)",
                                              hv,
                                              hv.size(),
                                              latv,
                                              latv.size(),
                                              lonv,
                                              lonv.size()));
        ArrayOfSubsurfacePoint out;
        out.reserve(N);
        for (Size i = 0; i < N; i++) out.emplace_back(atm.at(hv[i], latv[i], lonv[i]));
        return out;
      },
      "h"_a,
      "lat"_a,
      "lon"_a,
      "Get the data as a list");
  ssf.def("__setitem__",
          [](SubsurfaceField &surf, const SubsurfaceKeyVal &x, const SubsurfaceData &data) { surf[x] = data; })
      .def(
          "__getitem__",
          [](SubsurfaceField &surf, const SubsurfaceKeyVal &x) -> SubsurfaceData & {
            if (not surf.contains(x)) {
              const auto error_message = arts::format("{}", x);
              throw py::key_error(error_message.c_str());
            }
            return surf[x];
          },
          py::rv_policy::reference_internal)
      .def("__contains__", [](const SubsurfaceField &surf, const SubsurfaceKeyVal &x) { return surf.contains(x); });
  ssf.def("keys", &SubsurfaceField::keys, "Available keys");
  generic_interface(ssf);

  py::class_<SubsurfacePoint> ssp(m, "SubsurfacePoint");
  ssp.def_rw("temperature", &SubsurfacePoint::temperature, "Temperature [K]\n\n.. :class:`~pyarts3.arts.Numeric`");
  ssp.def_rw("density", &SubsurfacePoint::density, "Density [kg/m^3]\n\n.. :class:`~pyarts3.arts.Numeric`");
  ssp.def_rw("props",
             &SubsurfacePoint::props,
             "Properties of the subsurface point\n\n.. :class:`dict[SubsurfacePropertyTag, Numeric]`");
  ssp.def("__getitem__", [](SubsurfacePoint &self, const SubsurfaceKeyVal &key) {
    if (self.contains(key)) return self[key];
    throw py::key_error(arts::format("{}", key).c_str());
  });
  ssp.def("__setitem__", [](SubsurfacePoint &self, const SubsurfaceKeyVal &key, Numeric x) { self[key] = x; });
  ssp.def("__contains__", [](const SubsurfacePoint &self, const SubsurfaceKeyVal &x) { return self.contains(x); });
  ssp.def("keys", &SubsurfacePoint::keys, "Available keys");
  generic_interface(ssp);

  auto sskfw =
      py::bind_vector<SubsurfaceKeyedFlatWeights, py::rv_policy::reference_internal>(m, "SubsurfaceKeyedFlatWeights");
  sskfw.doc() =
      "The derivative of a value at a point with respect to stored values of a *SubsurfaceField*, as a list of (key, "
      "index, weight): the key of the data, the index into its stored values, and the derivative with respect to that "
      "value";
  generic_interface(sskfw);

  auto asskfw = py::bind_vector<ArrayOfSubsurfaceKeyedFlatWeights, py::rv_policy::reference_internal>(
      m, "ArrayOfSubsurfaceKeyedFlatWeights");
  asskfw.doc() = "A list of *SubsurfaceKeyedFlatWeights*, the derivatives of a value at each point";
  generic_interface(asskfw);
  vector_interface(asskfw);

  py::class_<Subsurface::ModelValues> ssmv(m, "SubsurfaceModelValues");
  ssmv.doc() = "The values of a model at points, and the derivatives of each value if asked for";
  generic_interface(ssmv);
  ssmv.def(
          "__init__",
          [](Subsurface::ModelValues *x, Vector values, ArrayOfSubsurfaceKeyedFlatWeights derivatives) {
            new (x) Subsurface::ModelValues{.values = std::move(values), .derivatives = std::move(derivatives)};
          },
          "values"_a,
          "derivatives"_a = ArrayOfSubsurfaceKeyedFlatWeights{})
      .def_rw(
          "values", &Subsurface::ModelValues::values, "The value at each point.\n\n.. :class:`~pyarts3.arts.Vector`")
      .def_rw("derivatives",
              &Subsurface::ModelValues::derivatives,
              "The derivatives of the value at each point, with respect to the stored values of the data the model "
              "reads; empty if not asked for.\n\n.. :class:`~pyarts3.arts.ArrayOfSubsurfaceKeyedFlatWeights`");

  using subsurface_model_function = py::typed<py::callable, py::object(Vector, Vector, Vector, SubsurfaceField, bool)>;

  py::class_<Subsurface::ModelField> ssmf(m, "SubsurfaceModelField");
  generic_interface(ssmf);
  ssmf.def(
          "__init__",
          [](Subsurface::ModelField *x, std::vector<SubsurfaceKeyVal> inputs, const subsurface_model_function &model) {
            new (x) Subsurface::ModelField{
                .inputs = std::move(inputs),
                .model  = {[c = python_callable{model}](ConstVectorView        alt,
                                                        ConstVectorView        lat,
                                                        ConstVectorView        lon,
                                                        const SubsurfaceField &field,
                                                        bool                   derivatives) -> Subsurface::ModelValues {
                  if (not derivatives)
                    return {.values      = c.call<Vector>(Vector{alt}, Vector{lat}, Vector{lon}, &field, false),
                            .derivatives = {}};

                  auto [values, d] = c.call<std::pair<Vector, ArrayOfSubsurfaceKeyedFlatWeights>>(
                      Vector{alt}, Vector{lat}, Vector{lon}, &field, true);
                  return {.values = std::move(values), .derivatives = std::move(d)};
                }}};
          },
          "inputs"_a,
          "model"_a,
          R"(Data that a model gives from the data of other keys of the field.

The model must not read keys whose data is itself that of a model, and must not
evaluate the whole field, as that evaluates the model again.

Parameters
----------
inputs : list
    The keys of the field whose data the model reads.
model : Callable
    ``model(alt, lat, lon, field, derivatives)`` with the coordinates of the points, one
    :class:`~pyarts3.arts.Vector` each, and the field.  It returns the values at the points.  If
    ``derivatives`` is true, it returns ``(values, derivatives)`` from the same evaluation, where
    ``derivatives[i]`` is a list of ``(key, index, weight)`` of point ``i``: the key of an input,
    the index into its stored values, and the derivative of the value at the point with respect
    to that stored value.
)")
      .def_rw("inputs",
              &Subsurface::ModelField::inputs,
              "The keys of the field whose data the model reads.\n\n.. :class:`list`")
      .def(
          "__call__",
          [](const Subsurface::ModelField &self,
             const Vector                 &alt,
             const Vector                 &lat,
             const Vector                 &lon,
             const SubsurfaceField        &field,
             bool                          derivatives) { return self.model(alt, lat, lon, field, derivatives); },
          "alt"_a,
          "lat"_a,
          "lon"_a,
          "field"_a,
          "derivatives"_a = false,
          "The values of the model at the points, and their derivatives if asked for");

  py::class_<SubsurfaceData> ssd(m, "SubsurfaceData");
  ssd.def(py::init_implicit<GeodeticField3>())
      .def(py::init_implicit<IrregularSphericalData3>())
      .def(py::init_implicit<Numeric>())
      .def(py::init_implicit<Subsurface::FunctionalData>())
      .def(
          "__init__",
          [](Subsurface::Data *a, const GriddedField3 &v) { new (a) Subsurface::Data(GeodeticField3(v)); },
          "v"_a,
          "Initialize with a gridded field")
      .def_rw(
          "data",
          &Subsurface::Data::data,
          "The data.\n\n.. :class:`~pyarts3.arts.GeodeticField3`\n\n.. :class:`~pyarts3.arts.IrregularSphericalData3`\n\n.. :class:`~pyarts3.arts.Numeric`\n\n.. :class:`~pyarts3.arts.Geodetic3Operator`")
      .def_rw("alt_upp",
              &Subsurface::Data::alt_upp,
              "Upper altitude limit\n\n.. :class:`~pyarts3.arts.InterpolationExtrapolation`")
      .def_rw("alt_low",
              &Subsurface::Data::alt_low,
              "Lower altitude limit\n\n.. :class:`~pyarts3.arts.InterpolationExtrapolation`")
      .def_rw("lat_upp",
              &Subsurface::Data::lat_upp,
              "Upper latitude limit\n\n.. :class:`~pyarts3.arts.InterpolationExtrapolation`")
      .def_rw("lat_low",
              &Subsurface::Data::lat_low,
              "Lower latitude limit\n\n.. :class:`~pyarts3.arts.InterpolationExtrapolation`")
      .def_rw("lon_upp",
              &Subsurface::Data::lon_upp,
              "Upper longitude limit\n\n.. :class:`~pyarts3.arts.InterpolationExtrapolation`")
      .def_rw("lon_low",
              &Subsurface::Data::lon_low,
              "Lower longitude limit\n\n.. :class:`~pyarts3.arts.InterpolationExtrapolation`")
      .def(
          "set_extrapolation",
          [](Subsurface::Data &self, InterpolationExtrapolation x) {
            self.alt_upp = x;
            self.alt_low = x;
            self.lat_upp = x;
            self.lat_low = x;
            self.lon_upp = x;
            self.lon_low = x;
          },
          "extrapolation"_a,
          "Set the extrapolation for all dimensions")
      .def(
          "__call__",
          [](const Subsurface::Data &d, Numeric alt, Numeric lat, Numeric lon) { return d.at(alt, lat, lon); },
          "alt"_a,
          "lat"_a,
          "lon"_a,
          "Get a point of data at the position")
      .def(
          "__call__",
          [](const Subsurface::Data &d, const Vector &alt, const Vector &lat, const Vector &lon) {
            Vector out(alt.size());
            d.at(out, alt, lat, lon);
            return out;
          },
          "alt"_a,
          "lat"_a,
          "lon"_a,
          "Get the data at the points, point i at (alt[i], lat[i], lon[i])")
      .def(
          "ws",
          [](const Subsurface::Data &d, Numeric alt, Numeric lat, Numeric lon) {
            std::vector<std::pair<Index, Numeric>> weights;
            d.flat_weight(weights, alt, lat, lon);
            return weights;
          },
          "alt"_a,
          "lat"_a,
          "lon"_a,
          "Get the weights of neighbors at a position")
      .def_prop_ro("data_type", &Subsurface::Data::data_type, "The data type\n\n.. :class:`~pyarts3.arts.String`");
  py::implicitly_convertible<Subsurface::FunctionalData, Subsurface::Data>();
  ssd.def(
      "__init__",
      [](Subsurface::Data *a, const Subsurface::ModelField &model) {
        new (a) Subsurface::Data(Subsurface::FunctionalData{.f = model});
      },
      "model"_a,
      "Initialize with the data of a model");
  py::implicitly_convertible<Subsurface::ModelField, Subsurface::Data>();
  list_function_data(ssd, std::type_identity<Subsurface::FunctionalData>{});
  py::implicitly_convertible<GriddedField3, Subsurface::Data>();
  generic_interface(ssd);

  py::class_<SubsurfaceSpectralData> sssd(m, "SubsurfaceSpectralData");
  sssd.def(py::init_implicit<SpectralGeodeticField4>())
      .def(py::init_implicit<IrregularSpectralSphericalData3>())
      .def(py::init_implicit<Numeric>())
      .def(py::init_implicit<Subsurface::SpectralFunctionalData>())
      .def(
          "__init__",
          [](Subsurface::SpectralData *a, const GriddedField4 &v) {
            new (a) Subsurface::SpectralData(SpectralGeodeticField4(v));
          },
          "v"_a,
          "Initialize with a gridded field")
      .def_rw(
          "data",
          &Subsurface::SpectralData::data,
          "The data.\n\n.. :class:`~pyarts3.arts.SpectralGeodeticField4`\n\n.. :class:`~pyarts3.arts.IrregularSpectralSphericalData3`\n\n.. :class:`~pyarts3.arts.Numeric`\n\n.. :class:`~pyarts3.arts.SpectralGeodetic3Operator`")
      .def_rw("frq_upp",
              &Subsurface::SpectralData::frq_upp,
              "Upper frequency limit\n\n.. :class:`~pyarts3.arts.InterpolationExtrapolation`")
      .def_rw("frq_low",
              &Subsurface::SpectralData::frq_low,
              "Lower frequency limit\n\n.. :class:`~pyarts3.arts.InterpolationExtrapolation`")
      .def_rw("alt_upp",
              &Subsurface::SpectralData::alt_upp,
              "Upper altitude limit\n\n.. :class:`~pyarts3.arts.InterpolationExtrapolation`")
      .def_rw("alt_low",
              &Subsurface::SpectralData::alt_low,
              "Lower altitude limit\n\n.. :class:`~pyarts3.arts.InterpolationExtrapolation`")
      .def_rw("lat_upp",
              &Subsurface::SpectralData::lat_upp,
              "Upper latitude limit\n\n.. :class:`~pyarts3.arts.InterpolationExtrapolation`")
      .def_rw("lat_low",
              &Subsurface::SpectralData::lat_low,
              "Lower latitude limit\n\n.. :class:`~pyarts3.arts.InterpolationExtrapolation`")
      .def_rw("lon_upp",
              &Subsurface::SpectralData::lon_upp,
              "Upper longitude limit\n\n.. :class:`~pyarts3.arts.InterpolationExtrapolation`")
      .def_rw("lon_low",
              &Subsurface::SpectralData::lon_low,
              "Lower longitude limit\n\n.. :class:`~pyarts3.arts.InterpolationExtrapolation`")
      .def_rw("log_interpolation",
              &Subsurface::SpectralData::log_interpolation,
              "Interpolate the logarithm of the data, which must then be positive\n\n.. :class:`bool`")
      .def(
          "set_extrapolation",
          [](Subsurface::SpectralData &self, InterpolationExtrapolation x) {
            self.frq_upp = x;
            self.frq_low = x;
            self.alt_upp = x;
            self.alt_low = x;
            self.lat_upp = x;
            self.lat_low = x;
            self.lon_upp = x;
            self.lon_low = x;
          },
          "extrapolation"_a,
          "Set the extrapolation for all dimensions")
      .def(
          "__call__",
          [](const Subsurface::SpectralData &d,
             const Matrix                   &freqs,
             const Vector                   &alt,
             const Vector                   &lat,
             const Vector                   &lon) {
            Matrix out(freqs.shape());
            d.at(out, freqs, alt, lat, lon);
            return out;
          },
          "freqs"_a,
          "alt"_a,
          "lat"_a,
          "lon"_a,
          "Get the data at the frequencies freqs[i] of the points, point i at (alt[i], lat[i], lon[i])")
      .def(
          "__call__",
          [](const Subsurface::SpectralData &d, Numeric frq, Numeric alt, Numeric lat, Numeric lon) {
            return d.at(frq, alt, lat, lon);
          },
          "frq"_a,
          "alt"_a,
          "lat"_a,
          "lon"_a,
          "Get the data at a frequency and position")
      .def(
          "__call__",
          [](const Subsurface::SpectralData &d, const AscendingGrid &freq_grid, Numeric alt, Numeric lat, Numeric lon) {
            return d.at(freq_grid, alt, lat, lon);
          },
          "freq_grid"_a,
          "alt"_a,
          "lat"_a,
          "lon"_a,
          "Get the data at each frequency of a grid at a position")
      .def(
          "ws",
          [](const Subsurface::SpectralData &d, Numeric frq, Numeric alt, Numeric lat, Numeric lon) {
            std::vector<std::pair<Index, Numeric>> weights;
            d.flat_weight(weights, frq, alt, lat, lon);
            return weights;
          },
          "frq"_a,
          "alt"_a,
          "lat"_a,
          "lon"_a,
          "Get the weights of neighbors at a frequency and position")
      .def_prop_ro(
          "data_type", &Subsurface::SpectralData::data_type, "The data type\n\n.. :class:`~pyarts3.arts.String`");
  py::implicitly_convertible<Subsurface::SpectralFunctionalData, Subsurface::SpectralData>();
  list_function_data(sssd, std::type_identity<Subsurface::SpectralFunctionalData>{});
  py::implicitly_convertible<GriddedField4, Subsurface::SpectralData>();
  generic_interface(sssd);

  py::class_<SubsurfaceSpectralPropertyTag> ssptag(m, "SubsurfaceSpectralPropertyTag");
  ssptag.def_rw("name",
                &SubsurfaceSpectralPropertyTag::name,
                "Name of the spectral subsurface property\n\n.. :class:`~pyarts3.arts.String`");
  ssptag.def(py::init_implicit<String>());
  generic_interface(ssptag);

  py::class_<SubsurfaceSpectralField> sssf(m, "SubsurfaceSpectralField");
  sssf.def(py::init<>());
  sssf.def_rw(
      "props",
      &SubsurfaceSpectralField::props,
      "Properties of the spectral subsurface field\n\n.. :class:`dict[SubsurfaceSpectralPropertyTag, SubsurfaceSpectralData]`");
  sssf.def("__setitem__",
           [](SubsurfaceSpectralField             &field,
              const SubsurfaceSpectralPropertyTag &x,
              const SubsurfaceSpectralData        &data) { field[x] = data; })
      .def(
          "__getitem__",
          [](SubsurfaceSpectralField &field, const SubsurfaceSpectralPropertyTag &x) -> SubsurfaceSpectralData & {
            if (not field.contains(x)) {
              const auto error_message = arts::format("{}", x);
              throw py::key_error(error_message.c_str());
            }
            return field[x];
          },
          py::rv_policy::reference_internal)
      .def("__contains__", [](const SubsurfaceSpectralField &field, const SubsurfaceSpectralPropertyTag &x) {
        return field.contains(x);
      });
  sssf.def(
      "keys",
      [](const SubsurfaceSpectralField &field) {
        // Array<SubsurfaceSpectralPropertyTag> is opaque without a binding, so the keys are returned as a list
        py::list out;
        for (auto &key : field.keys()) out.append(py::cast(key));
        return out;
      },
      "Available keys");
  sssf.def(
      "__call__",
      [](const SubsurfaceSpectralField &field, const AscendingGrid &freq_grid, Numeric alt, Numeric lat, Numeric lon) {
        return field.at(freq_grid, alt, lat, lon);
      },
      "freq_grid"_a,
      "alt"_a,
      "lat"_a,
      "lon"_a,
      "Get the parameters at each frequency of a grid at a position");
  generic_interface(sssf);

  py::class_<SubsurfaceSpectralPoint> sssp(m, "SubsurfaceSpectralPoint");
  sssp.def(py::init<>());
  sssp.def_rw(
      "props",
      &SubsurfaceSpectralPoint::props,
      "The parameters, as values on a frequency grid\n\n.. :class:`dict[SubsurfaceSpectralPropertyTag, Vector]`");
  sssp.def(
          "__setitem__",
          [](SubsurfaceSpectralPoint &point, const SubsurfaceSpectralPropertyTag &x, const Vector &v) { point[x] = v; })
      .def(
          "__getitem__",
          [](SubsurfaceSpectralPoint &point, const SubsurfaceSpectralPropertyTag &x) -> Vector & {
            if (not point.contains(x)) {
              const auto error_message = arts::format("{}", x);
              throw py::key_error(error_message.c_str());
            }
            return point[x];
          },
          py::rv_policy::reference_internal)
      .def("__contains__", [](const SubsurfaceSpectralPoint &point, const SubsurfaceSpectralPropertyTag &x) {
        return point.contains(x);
      });
  sssp.def(
      "keys",
      [](const SubsurfaceSpectralPoint &point) {
        // Array<SubsurfaceSpectralPropertyTag> is opaque without a binding, so the keys are returned as a list
        py::list out;
        for (auto &key : point.keys()) out.append(py::cast(key));
        return out;
      },
      "Available keys");
  generic_interface(sssp);

  auto assp = py::bind_vector<Array<SubsurfacePoint>, py::rv_policy::reference_internal>(m, "ArrayOfSubsurfacePoint");
  generic_interface(assp);
  vector_interface(assp);
} catch (std::exception &e) {
  throw std::runtime_error(arts::format("DEV ERROR:\nCannot initialize surf\n{}", e.what()));
}
}  // namespace Python
