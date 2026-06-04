#include "workspace_groups.h"

#include <arts_options.h>
#include <unique_unordered_map.h>

#include <algorithm>
#include <ranges>
#include <set>
#include <stdexcept>
#include <string>

#include "workspace_agendas.h"

namespace stdr = std::ranges;

void add_arrays_of(std::unordered_map<std::string, WorkspaceGroupRecord>& wsg_data,
                   const std::vector<std::string>&                        types,
                   std::vector<std::string>                               extra_headers) {
  for (const auto& type : types) {
    auto& v = wsg_data["ArrayOf" + type] = {
        .file     = "vector",
        .desc     = "A list of *" + type + "*\n",
        .dim_size = {"{}.size()"},
    };
    if (not extra_headers.empty()) {
      v.file = extra_headers.back();
      extra_headers.pop_back();
    }
  }
}

namespace {
void add_select_options(UniqueMap<std::string, WorkspaceGroupRecord>& wsg_data,
                        const std::vector<std::string>&               select_options) {
  const auto& options = internal_options();

  for (const auto& opt : select_options) {
    auto it = stdr::find_if(options, [&opt](const auto& o) { return o.name == opt; });

    if (it == options.end()) throw std::runtime_error("Option " + opt + " not found in internal options.");

    wsg_data[opt] = {
        .file = "enums.h",
        .desc = it->docs(),
    };
  }
}

void agenda_operators(UniqueMap<std::string, WorkspaceGroupRecord>& wsg_data) {
  std::set<std::string> ops{};
  for (auto& [name, ag] : internal_workspace_agendas()) {
    if (not ag.named_operator.empty()) {
      ops.insert(ag.named_operator);
      continue;
    }

    wsg_data[name + "Operator"] = {
        .file = "auto_agenda_operators.h",
        .desc = ag.desc + "\n\nThis is the free-form customization point of the agenda *" + name +
                "*\n\n.. note::\n    Output constraints must be followed\n\n",
    };
  }

  for (const auto& op : ops) {
    auto& v = wsg_data[op];
    v       = {.file = "auto_agenda_operators.h", .desc = "A common agenda operator"};

    for (auto& [name, ag] : internal_workspace_agendas()) {
      if (ag.named_operator != op) continue;

      v.desc += "\n\n" + ag.desc + "\n\nThis is the free-form customization point of the agenda *" + name + "*";
    }

    v.desc += "\n\n.. note::\n    Output constraints must be followed\n\n";
  }
}

std::unordered_map<std::string, WorkspaceGroupRecord> internal_workspace_groups_creator() {
  UniqueMap<std::string, WorkspaceGroupRecord> wsg_data;

  wsg_data["AbsorptionBands"] = {
      .file     = "lbl.h",
      .desc     = "A map of *QuantumIdentifier* to *AbsorptionBand*\n",
      .map_type = true,
  };

  wsg_data["SpeciesEnumVectors"] = {
      .file     = "atm.h",
      .desc     = "A map of *SpeciesEnum* to *Vector*\n",
      .map_type = true,
  };

  wsg_data["Agenda"] = {
      .file = "workspace_agenda_class.h",
      .desc = R"(Describes a set of function calls and variable definitions

Agendas are effectively constrained callback methods.
They define a set of inputs and outputs.  These variables
are always local to a method that uses the agenda.
In addition to these local variables, the agenda has full access to copy or share any workspace variables.
However, by tracking how named workspace variables are used in an agenda, ARTS ensures that the agenda
does not change the global workspace while minimizing the number of variables that need to be copied or shared.
)",
  };

  wsg_data["Any"] = {
      .file = "supergeneric.h",
      .desc = "Meta type for any workspace group (see :doc:`workspace.groups`)\n",
  };

  wsg_data["ArrayOfScatteringSpecies"] = {
      .file = "scattering/scattering_species.h",
      .desc =
          R"--(Species of scatterers, of the atmosphere (*atm_scat_species*) or the subsurface (*subsurf_scat_species*).

Each species is evaluated at a point of its medium and the spectral point at the same position, an *AtmPoint* with an
*AtmSpectralPoint* or a *SubsurfacePoint* with a *SubsurfaceSpectralPoint*.  The bulk scattering properties are the
sums over the species.
)--",
  };

  wsg_data["LambertianSurfaceScatterer"] = {
      .file = "surface_scattering/lambertian.h",
      .desc = R"(A Lambertian surface scattering model.

Implements a Lambertian (isotropic) bidirectional reflectance distribution
function (BRDF):

  BRDF(I->I) = reflectivity[f] / pi

and the corresponding emissivity:

  emissivity(I) = 1 - reflectivity[f]

where ``reflectivity`` is a *Vector* over the frequency grid carried inside
the struct (analogous to the asymmetry parameter ``g`` in
``HenyeyGreensteinScatterer``).  The *SurfacePropertyTag* names the surface
property this model represents for later lookup.
)",
  };

  wsg_data["LambertianSurfaceScattererField"] = {
      .file = "surface_scattering/lambertian.h",
      .desc = R"(A spatially-varying Lambertian surface scattering model.

Extends *LambertianSurfaceScatterer* by storing the reflectivity as a
three-dimensional field over latitude [deg], longitude [deg], and
frequency [Hz] (a *SortedGriddedField3*).  At runtime the field is
bilinearly interpolated in the geographic dimensions and linearly
interpolated onto the simulation frequency grid, so both the stored
spatial and spectral resolutions are fully independent of the simulation.

  BRDF(I->I) = reflectivity[lat, lon, f] / pi
  emissivity(I) = 1 - reflectivity[lat, lon, f]

Values are clamped to [0, 1] after interpolation.
Extrapolation beyond the stored grids is permitted.
)",
  };


  wsg_data["MapOfSurfaceScatteringModel"] = {
      .file = "surface_scattering/surface_scattering_model.h",
      .desc = R"(A named map of surface scattering models.

Models are stored by string name for individual lookup and their bulk
surface scattering properties are accumulated when
``get_bulk_surface_scattering_properties`` is called.
)",
  };

  wsg_data["ScatteringSpeciesProperty"] = {
      .file = "scattering/properties.h",
      .desc = R"(Meta data for scattering species.

This is used to identify atmospheric data that are required for scattering calculations.

It is a combination of free-form strings and a *ParticulateProperty* - you need
to see the specific scattering models/methods for what type of data is required.
)",
  };

  wsg_data["SurfacePropertyTag"] = {
      .file = "surf.h",
      .desc = R"--(A surface property.

These tags are part of the keys that can be used to access a *SurfaceField* or *SurfacePoint*.
They are completely free-form and currently not used by ARTS internally.
Instead, they offer a customization point for users to define their own
surface properties and ensures we can access them in a consistent way.

Please see individual surface models/methods for keys that are relevant to run them.
They will generally throw an error if you lack the data.
)--",
  };

  wsg_data["Sun"] = {
      .file = "sun.h",
      .desc = R"-x-(A single sun.
          
Each sun is described by a struct with its spectrum, radius
distance from center of planet to center of sun,
temperature (if possible), latitude in the sky of the planet,
longitude in the sky of the planet and the type)-x-",
  };

  wsg_data["AtmSpectralField"] = {
      .file = "atm.h",
      .desc =
          R"--(A spectral atmospheric field.

It holds parameters of the atmosphere for the methods that use them, as
functions of frequency and position.  It is a map of *AtmSpectralPropertyTag*
to *AtmSpectralData*.  See each method for the properties it needs.
)--",
  };

  wsg_data["AtmSpectralPropertyTag"] = {
      .file = "atm.h",
      .desc = R"--(A custom property tag for spectral atmospheric fields data.

These tags are the keys of an *AtmSpectralField*.  They are free-form.
Please see individual atmospheric models/methods for keys that are relevant to run them.
)--",
  };

  wsg_data["AtmField"] = {
      .file = "atm.h",
      .desc = R"--(An atmospheric field.

An atmospheric field holds two things:

#. The top of the atmosphere altitude, which is the altitude at which the atmosphere ends.  Unit: m

#. A virtual map of *AtmData*.  The available types of keys are:

   #. *AtmKey* - holds basic data temperature, pressure, wind, magnetic field, and the rotation of the planet.

   #. *SpeciesEnum* - holds volume mixing ratios of absorption species.  Some species might have a different unit.

   #. *SpeciesIsotope* - holds isotopologue ratios of absorption species.  Defaults to built-in values

   #. *QuantumLevelIdentifier* - holds Non-LTE data - i.e., the direct ratios of upper and lower states (which are instead computed on-the-fly when LTE conditions are assumed).

   #. *ScatteringSpeciesProperty* - holds data required for scattering calculations.  The units and type of data are free-form and depend on the scattering model/method.
)--",
  };

  wsg_data["AtmPoint"] = {
      .file = "atm.h",
      .desc = R"--(An atmospheric point.

This can be thought of as the sampling all the *AtmData* of and *AtmField*
at a single altitude-latitude-longitude coordinate.
It, like *AtmField* also acts like a map.  They keys are the same as for *AtmField*. However,
the values are simply the *Numeric* data at that point in the atmosphere.

Always holds an acceptable representation of temperature, pressure, wind, magnetic field,
and the rotation of the planet, although these might be 0 or NaN.  The wind and the rotation
are kept apart, and are added together for the Doppler shift, see *freq_gridWindShift*.

See *AtmField* for the type of data that the atmospheric point can
contain.
)--",
  };

  wsg_data["CallbackOperator"] = {
      .file = "callback.h",
      .desc = R"(Used to inject custom code into *Agenda*.

.. warning::
    This completely breaks the type system of ARTS and should only be used.
    You are on your own when things go wrong with this.
)",
  };

  wsg_data["BlockMatrix"] = {
      .file = "covariance_matrix.h",
      .desc =
          R"(The data for a single *Block*, likely part of a *CovarianceMatrix*.

This holds either a shared *Matrix* or a shared *Sparse* matrix.
)",
      .dim_size = {"{}.nrows()", "{}.ncols()"},
  };

  wsg_data["OptimalEstimationSettings"] = {
      .file                 = "oem_settings.h",
      .desc                 = "Algorithm, convergence, solver and output controls for optimal estimation.\n",
      .invariant            = "{}.validate()",
      .invariant_desc       = "settings are valid",
      .invariant_printables = {"{}"},
  };

  wsg_data["OptimalEstimationData"] = {
      .file     = "oem_settings.h",
      .desc     = "Owning OEM problem, basis information and retrieval results. Used by oemCalc and oemCalcReduced.\n",
      .dim_size = {"{}.model_state_vec_apriori.size()",
                   "{}.measurement_vec.size()",
                   "{}.model_state_basis_mat.ncols()",
                   "{}.measurement_basis_mat.nrows()"},
  };

  wsg_data["CovarianceMatrix"] = {
      .file = "covariance_matrix.h",
      .desc =
          R"(A covariance matrix is a square matrix that describes the covariance of some property.  

Please see the different workspace variables of this type for more information.

In ARTS, this square matrix is represented by two lists of *Block*.
These are used to give both the covariance matrix and the inverse covariance matrix.
The block-structure allows for efficient storage and computation of the covariance matrix.
)",
      .dim_size = {"{}.nrows()", "{}.ncols()"},
  };

  wsg_data["GriddedField2"] = {
      .file = "matpack.h",
      .desc =
          R"--(A 2 dimensional gridded set of *Numeric* data

The grid is a combination of 2 *Vector*

Both the data and the grid may be named.  The grids are not sorted.
)--",
      .dim_size             = {"{}.data.nrows()", "{}.data.ncols()"},
      .invariant            = "{}.ok()",
      .invariant_desc       = "has grids whose sizes are the shape of its data.",
      .invariant_printables = {"{}.shape()", "{}.data.shape()"},
  };

  wsg_data["QuantumIdentifierVectorMap"] = {
      .file = "lbl.h",
      .desc =
          R"--(A map from *QuantumIdentifier* to *Vector*.
)--",
      .map_type = true,
  };

  wsg_data["QuantumIdentifierGriddedField1Map"] = {
      .file = "lbl.h",
      .desc =
          R"--(A map from *QuantumIdentifier* to *GriddedField1*.
)--",
      .map_type = true,
  };

  wsg_data["Index"] = {
      .file       = "matpack.h",
      .desc       = "A 64 bit signed integer type\n",
      .value_type = true,
      .dim_size   = {"{}"},  // In case we want to use this
  };

  wsg_data["LinemixingEcsData"] = {
      .file = "lbl.h",
      .desc =
          R"--(A map from *SpeciesIsotope* to *LinemixingSpeciesEcsData*
)--",
      .map_type = true,
  };

  wsg_data["Matrix"] = {
      .file     = "matpack.h",
      .desc     = R"(A 2 dimensional array of *Numeric*.

The python mapping allows treating this as a same rank :class:`~numpy.ndarray` in python.
)",
      .dim_size = {"{}.nrows()", "{}.ncols()"},
  };

  wsg_data["MCAntenna"] = {
      .file = "mc_antenna.h",
      .desc = R"(Transmit/receive antenna pattern used by Monte Carlo radiative-transfer methods.)",
  };

  wsg_data["Numeric"] = {
      .file       = "matpack.h",
      .desc       = "IEEE 754 binary64 floating point number\n",
      .value_type = true,
  };

  wsg_data["PredefinedModelData"] = {
      .file = "predef.h",
      .desc =
          R"--(A map of *SpeciesIsotope* to *PredefinedModelDataVariant*
)--",
      .map_type = true,
  };

  wsg_data["QuantumIdentifier"] = {
      .file = "quantum.h",
      .desc =
          R"--(An ID for an absorption species state

It contains upper and lower level information of a quantum state.

It can identify:

1. a species
2. an isotopologue of a species
3. an absorption band of an isotopologue
4. an absorption line of an isotopologue
)--",
  };

  wsg_data["QuantumLevelIdentifier"] = {
      .file = "quantum.h",
      .desc =
          R"--(An ID for an absorption species state

It contains the level information of a quantum state.

It can identify:

1. a species
2. an isotopologue of a species
3. the energy level of absorption band(s) of an isotopologue
4. the energy level of absorption line(s) of an isotopologue

When used in the context of the atmosphere via *AtmField* or *AtmPoint*,
this is used to store Non-LTE data - i.e., the direct ratios of upper and
lower states (which are instead computed on-the-fly when LTE conditions
are assumed).
)--",
  };

  wsg_data["String"] = {
      .file       = "mystring.h",
      .desc       = "Basic string type\n",
      .value_type = true,
      .dim_size   = {"{}.size()"},
  };

  wsg_data["SurfaceSpectralField"] = {
      .file = "surf.h",
      .desc =
          R"--(A spectral surface field.

It holds parameters of the surface for the methods that use them, as
functions of frequency and position.  It is a map of *SurfaceSpectralPropertyTag*
to *SurfaceSpectralData*.  See each method for the properties it needs.
)--",
  };

  wsg_data["SurfaceSpectralPropertyTag"] = {
      .file = "surf.h",
      .desc = R"--(A custom property tag for spectral surface fields data.

These tags are the keys of a *SurfaceSpectralField*.  They are a type of
their own, distinct from *SurfacePropertyTag*, but equally free-form.
Please see individual surface models/methods for keys that are relevant to run them.
)--",
  };

  wsg_data["SurfaceField"] = {
      .file = "surf.h",
      .desc =
          R"--(A surface field.

A surface field effectively holds two things:

#. A *Vector2* of the ellipsoid.  a and b parameters.  Unit: m

#. A map of *SurfaceData*.  The available types of keys are:

   #. *SurfaceKey* - holds basic surface data like elevation and temperature.

   #. *SurfacePropertyTag* - holds free-form surface properties.  The type of data is free-form and depends on the surface model/method.
)--",
      .invariant            = "not {}.bad_ellipsoid()",
      .invariant_desc       = "has a reference ellipsoid with positive axes.",
      .invariant_printables = {"{}.ellipsoid"},
  };

  wsg_data["TessemNN"] = {
      .file = "tessem.h",
      .desc = R"--(A TESSEM2 neural-network model.

The horizontal- and vertical-polarization networks are stored separately.
Use *tessem_nnReadAscii* to read the original TESSEM ASCII parameter files.
)--",
  };

  wsg_data["TelsemAtlas"] = {
      .file = "telsem.h",
      .desc = R"--(A TELSEM2 monthly land-surface emissivity atlas.

The atlas stores its cells and the data needed by the TELSEM frequency and
incidence-angle interpolation model.  Use *telsem_atlasReadAscii* to read an
original TELSEM atlas file.
)--",
  };

  wsg_data["SensorBuilder"] = {
      .file = "sensor_builder.h",
      .desc = R"--(An instrument: its channels and its antenna pattern.

Each channel has a frequency response and a polarization response.  Placing
the instrument at sensor positions and bore lines of sight gives the *Sensor*
of those geometries.
)--",
  };

  wsg_data["SubsurfaceSpectralField"] = {
      .file = "subsurf.h",
      .desc =
          R"--(A spectral sub-surface field.

It holds parameters of the subsurface for the methods that use them, as
functions of frequency and position.  The vertical position is the altitude
relative to the local surface, as for *SubsurfaceField*.  It is a map of *SubsurfaceSpectralPropertyTag*
to *SubsurfaceSpectralData*.  See each method for the properties it needs.
)--",
  };

  wsg_data["SubsurfaceSpectralPropertyTag"] = {
      .file = "subsurf.h",
      .desc = R"--(A custom property tag for spectral subsurface fields data.

These tags are the keys of a *SubsurfaceSpectralField*.  They are a type of
their own, distinct from *SubsurfacePropertyTag*, but equally free-form.
Please see individual subsurface models/methods for keys that are relevant to run them.
)--",
  };

  wsg_data["SubsurfaceField"] = {
      .file = "subsurf.h",
      .desc =
          R"--(A sub-surface field.

A sub-surface field effectively holds two things:

#. A *Numeric* of the deepest depth of the subsurface.  Unit: m

The vertical coordinate of the subsurface is the altitude relative to the
local surface, i.e., the surface elevation of the *SurfaceField*: it is 0 at
the surface and negative below it.  The deepest depth is in this coordinate.

#. A map of *SubsurfaceData*.  The available types of keys are:

   #. *SubsurfaceKey*

   #. *SubsurfacePropertyTag*

   See each key for more information on what type of data it allows holding.
)--",
  };

  wsg_data["SubsurfacePropertyTag"] = {
      .file = "subsurf.h",
      .desc = R"--(A custom property tag for subsurface fields data.

These tags are part of the keys that can be used to access a *SubsurfaceField* or *SubsurfacePoint*.
They are completely free-form and currently not used by ARTS internally.
Instead, they offer a customization point for users to define their own
subsurface properties and ensures we can access them in a consistent way.

Please see individual subsurface models/methods for keys that are relevant to run them.
They will generally throw an error if you lack the data.
)--",
  };

  wsg_data["Time"] = {
      .file = "artstime.h",
      .desc = R"(Represents a time stamp

A time is a point in time and the timezone it is shown in, as an offset from UTC.
It is read as ``"YYYY-MM-DD hh:mm:ss"`` or, as in RFC 3339, ``"YYYY-MM-DDThh:mm:ss"``,
optionally with fractional seconds and the offset, ``"Z"``, ``"+hh:mm"`` or ``"-hh:mm"``,
e.g., ``"2000-01-01T12:00:00.5+09:00"``, where times without an offset are UTC.
Times compare as points in time, whatever their timezones.
)",
  };

  wsg_data["Vector"] = {
      .file     = "matpack.h",
      .desc     = R"(A 1 dimensional array of *Numeric*.

The python mapping allows treating this as a same rank :class:`~numpy.ndarray` in python.
)",
      .dim_size = {"{}.size()"},
  };

  wsg_data["Stokvec"] = {
      .file = "rtepack.h",
      .desc = R"(A single Stokes vector (of length 4).

.. math::
    \vec{I} = \left[ \begin {array} {r}
      I \\ Q \\ U \\ V
    \end {array} \right]

The Stokes vector is used to represent the state of polarization of light.

The components of the Stokes vector are:

#. :math:`I` - the total intensity of the light.

#. :math:`Q` - the difference in intensity between vertically and horizontally polarized light.

#. :math:`U` - the difference in intensity between light polarized at +45 degrees and -45 degrees.

#. :math:`V` - the difference in intensity between right and left circularly polarized light.

The python mapping allows treating this 4-long :class:`~numpy.ndarray` in python.
)",
  };

  wsg_data["PropmatVector"] = {
      .file     = "rtepack.h",
      .desc     = R"(A vector of *Propmat*.

The python mapping allows treating this as a 2-dimensional :class:`~numpy.ndarray` with size 7 as columns.
)",
      .dim_size = {"{}.size()"},
  };

  wsg_data["MuelmatVector"] = {
      .file     = "rtepack.h",
      .desc     = R"(A vector of *Muelmat*.

The python mapping allows treating this as a 3-dimensional :class:`~numpy.ndarray` with size 4x4 as rows and columns.
)",
      .dim_size = {"{}.size()"},
  };

  wsg_data["MuelmatMatrix"] = {
      .file     = "rtepack.h",
      .desc     = R"(A matrix of *Muelmat*..

The python mapping allows treating this as a 4-dimensional :class:`~numpy.ndarray` with size 4x4 as rows and columns.
)",
      .dim_size = {"{}.nrows()", "{}.ncols()"},
  };

  wsg_data["StokvecVector"] = {
      .file     = "rtepack.h",
      .desc     = R"(A vector of *Stokvec*.

The python mapping allows treating this as a 2-dimensional :class:`~numpy.ndarray` with size 4 as columns.
)",
      .dim_size = {"{}.size()"},
  };

  wsg_data["StokvecTensor3"] = {
      .file     = "rtepack.h",
      .desc     = R"(A *Tensor3* but holds *Stokvec*.

When converted to a :class:`~numpy.ndarray` this will look
like a 4-dimensional array with the last dimension of size 4.
)",
      .dim_size = {"{}.npages()", "{}.nrows()", "{}.ncols()"},
  };

  wsg_data["CompactPlanarMuelmatMatrix"] = {
      .file     = "rtepack.h",
      .desc     = R"(A matrix of *CompactPlanarMuelmat*.

The python mapping allows treating this as a 3-dimensional :class:`~numpy.ndarray` with size 6 as columns.
)",
      .dim_size = {"{}.nrows()", "{}.ncols()"},
  };

  wsg_data["StokvecMatrix"] = {
      .file     = "rtepack.h",
      .desc     = R"(A matrix of *Stokvec*.

The python mapping allows treating this as a 3-dimensional :class:`~numpy.ndarray` with size 4 for columns.
)",
      .dim_size = {"{}.nrows()", "{}.ncols()"},
  };

  wsg_data["StokvecSortedGriddedField1"] = {
      .file                 = "rtepack.h",
      .desc                 = R"--(A 1-dimensional grid of *Stokvec*.

The grids are 1 *AscendingGrid*.  The grids are fully sorted.
)--",
      .dim_size             = {"{}.data.ncols()"},
      .invariant            = "{}.ok()",
      .invariant_desc       = "has grids whose sizes are the shape of its data.",
      .invariant_printables = {"{}.shape()", "{}.data.shape()"},
  };

  wsg_data["StokvecSortedGriddedField2"] = {
      .file                 = "rtepack.h",
      .desc                 = R"--(A 2-dimensional grid of *Stokvec*.

The grids are 2 *AscendingGrid*.  The grids are fully sorted.
)--",
      .dim_size             = {"{}.data.nrows()", "{}.data.ncols()"},
      .invariant            = "{}.ok()",
      .invariant_desc       = "has grids whose sizes are the shape of its data.",
      .invariant_printables = {"{}.shape()", "{}.data.shape()"},
  };

  wsg_data["StokvecSortedGriddedField3"] = {
      .file                 = "rtepack.h",
      .desc                 = R"--(A 3-dimensional grid of *Stokvec*.

The grids are 3 *AscendingGrid*.  The grids are fully sorted.
)--",
      .dim_size             = {"{}.data.npages()", "{}.data.nrows()", "{}.data.ncols()"},
      .invariant            = "{}.ok()",
      .invariant_desc       = "has grids whose sizes are the shape of its data.",
      .invariant_printables = {"{}.shape()", "{}.data.shape()"},
  };

  wsg_data["StokvecSortedGriddedField4"] = {
      .file                 = "rtepack.h",
      .desc                 = R"--(A 4-dimensional grid of *Stokvec*.

The grids are 4 *AscendingGrid*.  The grids are fully sorted.
)--",
      .dim_size             = {"{}.data.nbooks()", "{}.data.npages()", "{}.data.nrows()", "{}.data.ncols()"},
      .invariant            = "{}.ok()",
      .invariant_desc       = "has grids whose sizes are the shape of its data.",
      .invariant_printables = {"{}.shape()", "{}.data.shape()"},
  };

  wsg_data["StokvecSortedGriddedField5"] = {
      .file      = "rtepack.h",
      .desc      = R"--(A 5-dimensional grid of *Stokvec*.

The grids are 5 *AscendingGrid*.  The grids are fully sorted.
)--",
      .dim_size  = {"{}.data.nshelves()", "{}.data.nbooks()", "{}.data.npages()", "{}.data.nrows()", "{}.data.ncols()"},
      .invariant = "{}.ok()",
      .invariant_desc       = "has grids whose sizes are the shape of its data.",
      .invariant_printables = {"{}.shape()", "{}.data.shape()"},
  };

  wsg_data["StokvecSortedGriddedField6"] = {
      .file                 = "rtepack.h",
      .desc                 = R"--(A 6-dimensional grid of *Stokvec*.

The grids are 6 *AscendingGrid*.  The grids are fully sorted.
)--",
      .dim_size             = {"{}.data.nvitrines()",
                               "{}.data.nshelves()",
                               "{}.data.nbooks()",
                               "{}.data.npages()",
                               "{}.data.nrows()",
                               "{}.data.ncols()"},
      .invariant            = "{}.ok()",
      .invariant_desc       = "has grids whose sizes are the shape of its data.",
      .invariant_printables = {"{}.shape()", "{}.data.shape()"},
  };

  wsg_data["GriddedSpectralField6"] = {
      .file                 = "rtepack.h",
      .desc                 = R"--(A 6-dimensional grid of *Stokvec*.

The grids are altitude x latitude x longitude x zenith x azimuth x frequency of types
*AscendingGrid* x *LatGrid* x *LonGrid* x *ZenGrid* x *AziGrid* x *AscendingGrid* x.
The grids are fully sorted.
)--",
      .dim_size             = {"{}.data.nvitrines()",
                               "{}.data.nshelves()",
                               "{}.data.nbooks()",
                               "{}.data.npages()",
                               "{}.data.nrows()",
                               "{}.data.ncols()"},
      .invariant            = "{}.ok()",
      .invariant_desc       = "has grids whose sizes are the shape of its data.",
      .invariant_printables = {"{}.shape()", "{}.data.shape()"},
  };

  wsg_data["NumericUnaryOperator"] = {
      .file = "operators.h",
      .desc = R"--(A function of a list of numbers, called with the whole list at once.

It gives one value per element of the list:

.. math::

    m_i = f(x_i)

A function of a single number is one of these by calling it at each element.
)--",
  };

  wsg_data["Geodetic3Operator"] = {
      .file = "operators.h",
      .desc = R"--(A function of three coordinates of many points, called with all the points at once.

It gives one value per point, from the lists of the coordinates of the points,
usually altitude, latitude and longitude:

.. math::

    m_i = f(h_i, \phi_i, \lambda_i)

A function of the coordinates of a single point is one of these by calling it
at each point.
)--",
  };

  wsg_data["JacobianTargets"] = {
      .file     = "jacobian.h",
      .desc     = R"--(A list of targets for use in Jacobian Matrix calculations

This type flags the type of calculations that should be performed
when computing the Jacobian matrix or partial derivatives.
)--",
      .dim_size = {"{}.target_count()", "{}.x_size()"},
  };

  wsg_data["PropagationPathPoint"] = {
      .file = "path_point.h",
      .desc = R"--(A simple path-point of a propagation path

This point describes the origin and line-of-sight of the tracked
radiation.
)--",
  };

  wsg_data["Vector3"] = {
      .file = "matpack.h",
      .desc = R"(A fixed-size 3D version of *Vector*.

The python mapping allows treating this as a 3-long :class:`~numpy.ndarray`.
)",
  };

  wsg_data["Vector2"] = {
      .file = "matpack.h",
      .desc = R"(A fixed-size 2D version of *Vector*.

The python mapping allows treating this as a 3-long :class:`~numpy.ndarray`.
)",
  };

  wsg_data["DescendingGrid"] = {
      .file     = "matpack.h",
      .desc     = R"(A sorted *Vector* of always descending values.

The python mapping allows treating this as a :class:`~numpy.ndarray`.
But because it has to be sorted in descending order,
modifying the values are not allowed.
)",
      .dim_size = {"{}.size()"},
  };

  wsg_data["AscendingGrid"] = {
      .file     = "matpack.h",
      .desc     = R"(A sorted *Vector* of always ascending values.

The python mapping allows treating this as a :class:`~numpy.ndarray`.
But because it has to be sorted in ascending order,
modifying the values are not allowed.
)",
      .dim_size = {"{}.size()"},
  };

  wsg_data["SpectralRadianceOperator"] = {
      .file     = "fwd.h",
      .desc     = R"--(An operator for getting the *spectral_rad*

An object of this type can be called with a frequency, position and
line-of-sight to get the corresponding spectral radiance.
)--",
      .dim_size = {"{}.altitude().size()", "{}.latitude().size()", "{}.longitude().size()"},
  };

  wsg_data["SpeciesIsotope"] = {
      .file = "isotopologues.h",
      .desc = R"(Contains name and data about an isotope.

This is used to identify a specific isotope in a species.
The allowed values for the isotope are predefined, see *abs_speciesSet* for available species.

For *PredefinedModelData*, this identifies the predefined model by name
and return any associated data.

For *LinemixingEcsData*, this identifies the linemixing ECS data by name
and returns any associated data.

For *AtmField* and *AtmPoint*, this identifies the isotopologue ratio by name
and returns any associated data.
)",
  };

  wsg_data["FluxComponentsProfile"] = {
      .file     = "disort.h",
      .desc     = R"(The profiles of the flux components of DISORT and VDISORT.

#. *AscendingGrid* frequency grid
#. *DescendingGrid* level altitude grid
#. *Matrix* upwelling flux
#. *Matrix* diffuse downwelling flux
#. *Matrix* direct downwelling flux
#. *Matrix* derivative of net upward flux with respect to downward optical depth (DFDT)

The fluxes are those of I.  The matrices have shape (frequency, layer) and are
evaluated at the lower boundary of each layer, corresponding to ``alt_grid[1:]``.
The top boundary is omitted.  Flux and DFDT are in W/(m^2 Hz); DFDT is not a
temperature tendency.  Multiply DFDT by physical extinction [1/m], divide
by density [kg/m^3] and mass specific heat capacity [J/(kg K)], and integrate
over frequency to obtain heating in K/s.  The Python recipe
``pyarts3.recipe.heating_rates.from_disort`` performs this conversion.
)",
      .dim_size = {"{}.freq_grid.size()", "(std::max<Size>({}.alt_grid.size(), 1) - 1)"},
  };

  wsg_data["DisortRadiance"] = {
      .file     = "disort.h",
      .desc     = R"(The radiance result variable for Disort.

#. *AscendingGrid* frequency grid
#. *DescendingGrid* level altitude grid
#. *AziGrid* azimuth grid
#. *ZenGrid* zenith grid
#. *Tensor4* radiance data

The data have shape (frequency, layer, azimuth, zenith). The layer axis
corresponds to ``alt_grid[1:]``; the top boundary is omitted.
)",
      .dim_size = {"{}.freq_grid.size()",
                   "(std::max<Size>({}.alt_grid.size(), 1) - 1)",
                   "{}.azi_grid.size()",
                   "{}.zen_grid.size()"},
  };

  wsg_data["DisortSettings"] = {
      .file                     = "disort.h",
      .desc                     = R"(The settings required to run Disort.

#. *Index* Quadrature dimension
#. *Index* Legendre order
#. *Index* Fourier order
#. *Index* The frequency grid
#. *Index* The level altitude grid
#. *Vector* Solar azimuth angles
#. *Vector* Solar zenith angles
#. *Vector* Solar source
#. *Tensor4* The Fourier modes of the surface's bidirectional reflectance distribution function between the streams
#. *Tensor3* The same from the direct beam
#. *Vector* The beam cosine of the beam's reflection, NaN where it was computed without a beam
#. *Matrix* Optical thicknesses
#. *Matrix* Single scattering albedos
#. *Matrix* Fractional scattering
#. *Tensor3* Source function polynomial
#. *Tensor3* Legendre polynomial coefficients
#. *Tensor3* Positive boundary condition
#. *Tensor3* Negative boundary condition
)",
      .dim_size                 = {"{}.freq_grid.size()",
                                   "(std::max<Size>({}.alt_grid.size(), 1) - 1)",
                                   "{}.quadrature_dimension",
                                   "{}.legendre_polynomial_dimension",
                                   "{}.fourier_mode_dimension"},
      .invariant                = "{}.ok()",
      .invariant_desc           = "agrees with its own frequency grid, level grid and dimensions.",
      .invariant_needs_complete = true,
      .invariant_printables     = {"{}"},
  };

  wsg_data["VDisortRadiance"] = {
      .file     = "vdisort_settings.h",
      .desc     = R"(The radiance result variable for VDISORT, as *DisortRadiance* with Stokes vectors.

#. *AscendingGrid* frequency grid
#. *DescendingGrid* level altitude grid
#. *AziGrid* azimuth grid
#. *ZenGrid* zenith grid
#. *StokvecTensor4* radiance data

The data have shape (frequency, layer, azimuth, zenith). The layer axis
corresponds to ``alt_grid[1:]``; the top boundary is omitted.  The zenith
and azimuth grids are those of the propagation direction of the radiation,
as the line of sight of a *ray_point*.
)",
      .dim_size = {"{}.freq_grid.size()",
                   "(std::max<Size>({}.alt_grid.size(), 1) - 1)",
                   "{}.azi_grid.size()",
                   "{}.zen_grid.size()"},
  };

  wsg_data["VDisortSettings"] = {
      .file           = "vdisort_settings.h",
      .desc           = R"(The settings required to run VDISORT, the polarized counterpart of *DisortSettings*.

#. *Index* Quadrature dimension
#. *Index* Legendre order
#. *Index* Fourier order
#. *AscendingGrid* The frequency grid
#. *DescendingGrid* The level altitude grid
#. *Vector* Solar azimuth angles, of the line of sight toward the sun
#. *Vector* Solar zenith angles, of the line of sight toward the sun
#. *StokvecVector* Solar source
#. MuelmatTensor5 The combined Fourier modes of the surface's bidirectional reflectance distribution function between the streams
#. MuelmatTensor4 The same from the direct beam
#. *Vector* The beam cosine of the beam's reflection, NaN where it was computed without a beam
#. *MuelmatMatrix* The specular part on the streams, or none
#. *Matrix* Optical thicknesses
#. *Matrix* Single scattering albedos
#. *StokvecTensor3* Source function polynomial
#. *Tensor4* Legendre moments of the six scattering-plane matrix elements [F11, F12, F22, F33, F34, F44]
#. *StokvecTensor4* Positive boundary condition, combined cosine and sine Fourier modes
#. *StokvecTensor4* Negative boundary condition, combined cosine and sine Fourier modes
)",
      .dim_size       = {"{}.freq_grid.size()",
                         "(std::max<Size>({}.alt_grid.size(), 1) - 1)",
                         "{}.quadrature_dimension",
                         "{}.legendre_polynomial_dimension",
                         "{}.fourier_mode_dimension"},
      .invariant      = "{}.ok()",
      .invariant_desc = "agrees with its own frequency grid, level grid and dimensions.",
      .invariant_needs_complete = true,
      .invariant_printables     = {"{}"},
  };

  wsg_data["AbsorptionLookupTables"] = {
      .file     = "lookup_map.h",
      .desc     = "A map of *SpeciesEnum* to *AbsorptionLookupTable*.\n",
      .map_type = true,
  };

  wsg_data["ZenGriddedField1"] = {
      .file                 = "matpack.h",
      .desc                 = R"--(A 1-dimensional grid of *Numeric*.

The grids are 1 *ZenGrid*.  This grid is sorted.
)--",
      .dim_size             = {"{}.data.ncols()"},
      .invariant            = "{}.ok()",
      .invariant_desc       = "has grids whose sizes are the shape of its data.",
      .invariant_printables = {"{}.shape()", "{}.data.shape()"},
  };

  wsg_data["SortedGriddedField1"] = {
      .file                 = "matpack.h",
      .desc                 = R"--(A 1-dimensional grid of *Numeric*.

The grids are 1 *AscendingGrid*.  This grid is sorted.
)--",
      .dim_size             = {"{}.data.ncols()"},
      .invariant            = "{}.ok()",
      .invariant_desc       = "has grids whose sizes are the shape of its data.",
      .invariant_printables = {"{}.shape()", "{}.data.shape()"},
  };

  wsg_data["SortedGriddedField2"] = {
      .file                 = "matpack.h",
      .desc                 = R"--(A 2-dimensional grid of *Numeric*.

The grids are 2 *AscendingGrid*.  The grids are fully sorted.
)--",
      .dim_size             = {"{}.data.nrows()", "{}.data.ncols()"},
      .invariant            = "{}.ok()",
      .invariant_desc       = "has grids whose sizes are the shape of its data.",
      .invariant_printables = {"{}.shape()", "{}.data.shape()"},
  };

  wsg_data["GeodeticField2"] = {
      .file                 = "matpack.h",
      .desc                 = R"--(A 2-dimensional grid of *Numeric*.

The grids are *lat_grid* x *lon_grid*.
The types are *LatGrid* x *LonGrid*.  The grids are fully sorted.
)--",
      .dim_size             = {"{}.data.nrows()", "{}.data.ncols()"},
      .invariant            = "{}.ok()",
      .invariant_desc       = "has grids whose sizes are the shape of its data.",
      .invariant_printables = {"{}.shape()", "{}.data.shape()"},
  };

  wsg_data["SortedGriddedField3"] = {
      .file                 = "matpack.h",
      .desc                 = R"--(A 3-dimensional grid of *Numeric*.

The grids are 3 *AscendingGrid*.  The grids are fully sorted.
)--",
      .dim_size             = {"{}.data.npages()", "{}.data.nrows()", "{}.data.ncols()"},
      .invariant            = "{}.ok()",
      .invariant_desc       = "has grids whose sizes are the shape of its data.",
      .invariant_printables = {"{}.shape()", "{}.data.shape()"},
  };

  wsg_data["SortedGriddedField4"] = {
      .file                 = "matpack.h",
      .desc                 = R"--(A 4-dimensional grid of *Numeric*.

The grids are 4 *AscendingGrid*.  The grids are fully sorted.
)--",
      .dim_size             = {"{}.data.nbooks()", "{}.data.npages()", "{}.data.nrows()", "{}.data.ncols()"},
      .invariant            = "{}.ok()",
      .invariant_desc       = "has grids whose sizes are the shape of its data.",
      .invariant_printables = {"{}.shape()", "{}.data.shape()"},
  };

  wsg_data["SortedGriddedField5"] = {
      .file      = "matpack.h",
      .desc      = R"--(A 5-dimensional grid of *Numeric*.

The grids are 5 *AscendingGrid*.  The grids are fully sorted.
)--",
      .dim_size  = {"{}.data.nshelves()", "{}.data.nbooks()", "{}.data.npages()", "{}.data.nrows()", "{}.data.ncols()"},
      .invariant = "{}.ok()",
      .invariant_desc       = "has grids whose sizes are the shape of its data.",
      .invariant_printables = {"{}.shape()", "{}.data.shape()"},
  };

  wsg_data["SortedGriddedField6"] = {
      .file                 = "matpack.h",
      .desc                 = R"--(A 6-dimensional grid of *Numeric*.

The grids are 6 *AscendingGrid*.  The grids are fully sorted.
)--",
      .dim_size             = {"{}.data.nvitrines()",
                               "{}.data.nshelves()",
                               "{}.data.nbooks()",
                               "{}.data.npages()",
                               "{}.data.nrows()",
                               "{}.data.ncols()"},
      .invariant            = "{}.ok()",
      .invariant_desc       = "has grids whose sizes are the shape of its data.",
      .invariant_printables = {"{}.shape()", "{}.data.shape()"},
  };

  wsg_data["ZenGrid"] = {
      .file = "matpack.h",
      .desc =
          R"--(A 1-dimensional vector of *Numeric* that are guaranteed to be within the range [0, 180].

In addition, the values are sorted in ascending order.

The python mapping allows treating this as a :class:`~numpy.ndarray`.  But because it has to be sorted in ascending order,
modifying the values are not allowed.
)--",
      .dim_size = {"{}.size()"},
  };

  wsg_data["AziGrid"] = {
      .file = "matpack.h",
      .desc =
          R"--(A 1-dimensional vector of *Numeric* that are guaranteed to be within the range [0, 360).

In addition, the values are sorted in ascending order.

The python mapping allows treating this as a :class:`~numpy.ndarray`.  But because it has to be sorted in ascending order,
modifying the values are not allowed.
)--",
      .dim_size = {"{}.size()"},
  };

  wsg_data["LonGrid"] = {
      .file = "matpack.h",
      .desc =
          R"--(A 1-dimensional vector of *Numeric* that are guaranteed to be within the range [-180, 180).

In addition, the values are sorted in ascending order.

The python mapping allows treating this as a :class:`~numpy.ndarray`.  But because it has to be sorted in ascending order,
modifying the values are not allowed.
)--",
      .dim_size = {"{}.size()"},
  };

  wsg_data["LatGrid"] = {
      .file = "matpack.h",
      .desc =
          R"--(A 1-dimensional vector of *Numeric* that are guaranteed to be within the range [-90, 90].

In addition, the values are sorted in ascending order.

The python mapping allows treating this as a :class:`~numpy.ndarray`.  But because it has to be sorted in ascending order,
modifying the values are not allowed.
)--",
      .dim_size = {"{}.size()"},
  };

  wsg_data["Propmat"] = {
      .file = "rtepack.h",
      .desc = R"--(A single propagation matrix.

Due to the properties of a propagation matrix, only 7 independents need be stored.
The propagation matrix is thus represented as:

.. math::
    \mathbf{K} = \left[ \begin {array} {rrrr}
    A & B & C & D \\
    B & A & U & V \\
    C &-U & A & W \\
    D &-V &-W & A
    \end {array} \right]

This type is related to *Stokvec* in that its first 4 elements are the same as
the first 4 elements of *Stokvec* for pure clearsky radiative transfers.

This type is also related to *Muelmat* because it is computed often as the exponent
of this term multiplied by a negative distance.
)--",
  };

  wsg_data["SpectralPropmat"] = {
      .file                 = "rtepack.h",
      .desc                 = R"--(The propagation of one point at several frequencies.

It holds the propagation matrix ``K`` and the non-LTE source ``nlte``, with one
value per frequency, and their derivatives ``dK`` and ``dnlte``, with one row per
Jacobian target and one column per frequency.

``nlte_on`` tells if there is a non-LTE source.  While it is false, ``nlte`` and
``dnlte`` are all zeros, and the methods that compute the source of the radiative
transfer do not use them.  Set it to true when writing a non-LTE source.
)--",
      .dim_size             = {"{}.shape()[0]", "{}.shape()[1]"},
      .invariant            = "{}.ok()",
      .invariant_desc       = "has all its values on the same frequencies and both derivatives for the same targets.",
      .invariant_printables = {"{}.K.shape()", "{}.dK.shape()", "{}.nlte.shape()", "{}.dnlte.shape()"},
  };

  wsg_data["SourceVector"] = {
      .file                 = "rtepack.h",
      .desc                 = R"--(Source vector and derivatives.
)--",
      .dim_size             = {"{}.shape()[0]", "{}.shape()[1]", "{}.shape()[2]"},
      .invariant            = "{}.ok()",
      .invariant_desc       = "has a value and a derivative of the same shape.",
      .invariant_printables = {"{}.J.shape()", "{}.dJ.shape()"},
  };

  wsg_data["TransmittanceMatrix"] = {
      .file                 = "rtepack.h",
      .desc                 = R"--(Transmittance matrix and derivatives.
)--",
      .dim_size             = {"{}.shape()[0]", "{}.shape()[1]", "{}.shape()[2]"},
      .invariant            = "{}.ok()",
      .invariant_desc       = "has members that agree with each other for its transmittance option.",
      .invariant_printables = {"{}"},
  };

  wsg_data["ArrayOfRadarAuxiliary"] = {
      .file     = "radar.h",
      .desc     = "A list of *RadarAuxiliary*\n",
      .dim_size = {"{}.size()"},
  };

  wsg_data["XsecRecords"] = {
      .file = "xsec_fit.h",
      .desc = R"--(A map from *SpeciesEnum* to *XsecRecord*
)--",
  };

  wsg_data["CIARecords"] = {
      .file = "cia.h",
      .desc = R"--(A map from *SpeciesEnumPair* to *CIARecord*
)--",
  };

  add_select_options(wsg_data,
                     {
                         "InterpolationExtrapolation",
                         "SpeciesEnum",
                         "TransmittanceOption",
                         "AtmKey",
                         "LineByLineVariable",
                         "LineShapeModelCoefficient",
                         "LineShapeModelVariable",
                         "SurfaceKey",
                         "SubsurfaceKey",
                         "SpectralRadianceUnitType",
                         "RadarUnit",
                         "RadarRangeMode",
                     });

  agenda_operators(wsg_data);

  add_arrays_of(wsg_data,
                {
                    "AtmPoint",
                    "SpectralPropmat",
                    "Sensor",
                    "SpeciesTag",
                    "SpeciesEnum",
                    "QuantumLevelIdentifier",
                    "Sun",
                    "String",
                    "SubsurfacePoint",
                    "PropmatVector",
                    "StokvecVector",
                    "CompactPlanarMuelmatMatrix",
                    "ArrayOfSpectralPropmat",
                    "PropagationPathPoint",
                    "ArrayOfPropagationPathPoint",
                    "ArrayOfArrayOfPropagationPathPoint",
                    "Vector2",
                    "Vector3",
                    "AscendingGrid",
                },
                {"optproperties.h"});

  add_arrays_of(wsg_data, {"JplSpeciesInfo"}, {"jpl_species_info.h"});
  add_arrays_of(wsg_data, {"GriddedSpectralField6"}, {"rtepack.h"});

  return wsg_data;
}
}  // namespace

const std::unordered_map<std::string, WorkspaceGroupRecord>& internal_workspace_groups() {
  static const auto wsg_data = internal_workspace_groups_creator();
  return wsg_data;
}
