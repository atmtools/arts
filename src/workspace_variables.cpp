#include "workspace_variables.h"

#include <unique_unordered_map.h>

#include "workspace_agendas.h"

namespace {
void agendas(UniqueMap<std::string, WorkspaceVariableInternalRecord>& wsv_data) {
  for (auto& [name, ag] : internal_workspace_agendas()) {
    if (ag.enum_default.empty()) {
      wsv_data[name] = {
          .desc = ag.desc,
          .type = "Agenda",
      };
    } else {
      wsv_data[name] = {
          .desc          = ag.desc,
          .type          = "Agenda",
          .default_value = "get_" + name + "(\"" + ag.enum_default + "\"sv)",
      };
    }
  }
}

std::unordered_map<std::string, WorkspaceVariableInternalRecord> internal_workspace_variables_creator() {
  UniqueMap<std::string, WorkspaceVariableInternalRecord> wsv_data;

  //! Absorption and scattering

  wsv_data["abs_bands"] = {
      .desc =
          R"--(Bands of absorption lines for line-by-line (LBL) calculations.

See methods that consume this variable for more details on its content.

Also see :doc:`concept.absorption.lbl` for more information on LBL calculations.
)--",
      .type = "AbsorptionBands",
  };

  wsv_data["abs_lookup_data"] = {
      .desc =
          R"--(Absorption lookup table for scalar gas absorption coefficients.

Precomputing this table replaces the need for the calculation of scalar gas line-by-line
absorption.

See :doc:`concept.absorption.lookup` for more information on lookup table calculations.
)--",
      .type = "AbsorptionLookupTables",
  };

  wsv_data["abs_cia_data"] = {
      .desc = R"--(HITRAN Collision-Induced Absorption (CIA) Data.

This variable holds HITRAN CIA data (binary absorption
cross-sections). The data itself is described in :cite:t:`Richard2012`.

The binary absorption cross-sections have to be multiplied with the
densities of both molecules to get a scalar absorption coefficient.

Dimensions:

The length of this array should be equal to the number of pairs
of molecules that have CIA data available.
Some methods that split the data might not work as intended otherwise.

See also :doc:`concept.absorption.cia` for more information on CIA calculations.
)--",
      .type = "CIARecords",
  };

  wsv_data["abs_xfit_data"] = {
      .desc = R"--(Fitting model coefficients for cross section species.

Dimensions: [ n_species ]

XsecRecord:

- fitcoeffs:

  -  Fit model coefficients as an *ArrayOfGriddedField2*
  -  Dimensions: [ n_bands ]

    -   GriddedField2: [ n_band_frequencies, n_coeffs ]

      -    The fit model:

        -     z = p00 + p10*x + p01*y + p20*x^2
        -     z = Xsec [m^2]
        -     x = T / T0
        -     y = P / P0
        -     T0 = 1 [K]
        -     P0 = 1 [Pa]
        -     fitcoeffs(:, 0)           p00  [m^2]
        -     fitcoeffs(:, 1)           p10  [m^2]
        -     fitcoeffs(:, 2)           p01  [m^2]
        -     fitcoeffs(:, 3)           p20  [m^2]

- fitminpressures:

  -  Minimum pressure available in source xsec data to generate the fit coefficients.
  -  Dimensions: [ n_bands ]

- fitmaxpressures:

  -  Maximum pressure available in source xsec data to generate the fit coefficients.
  -  Dimensions: [ n_bands ]

- fitmintemperatures:

  -  Minimum temperature available in source xsec data to generate the fit coefficients.
  -  Dimensions: [ n_bands ]

- fitmaxtemperatures:

  -  Maximum temperature available in source xsec data to generate the fit coefficients.
  -  Dimensions: [ n_bands ]

fitminpressures, fitmaxpressures, fitmintemperatures and fitmaxtemperatures
are not used to apply the model and solely serve for informational purposes.

See also :doc:`concept.absorption.xsec` for more information on these calculations.
)--",
      .type = "XsecRecords",
  };

  wsv_data["abs_ecs_data"] = {
      .desc          = R"--(Error-corrected sudden data

Dimensions: [num Isotopologues] [num Species]

Used in line-by-line calculations requiring ECS data.
)--",
      .type          = "LinemixingEcsData",
      .default_value = " ",
  };

  wsv_data["abs_predef_data"] = {
      .desc =
          R"--(This contains predefined model data.

Can currently only contain data for new MT CKD models of water.

See :doc:`concept.absorption.predef` for more information on predefined model calculations.
)--",
      .type = "PredefinedModelData",
  };

  wsv_data["abs_species"] = {
      .desc = R"--(Tag groups for gas absorption.

This allows the user to set up groups of species tags that are used
to load the correct data.

It is only used to let data-reading methods know which
species they should read from the available input files.
)--",
      .type = "ArrayOfSpeciesTag",
  };

  wsv_data["legendre_degree"] = {
      .desc     = R"(The degree of a Legendre polynomial.
)",
      .type     = "Index",
      .dims     = {"NLEGENDRE"},
      .dim_size = {"{} + 1"},
  };

  wsv_data["select_species"] = {
      .desc          = R"--(Species selection.

When Bath is selected, all species are used.  Otherwise, this variable should control so that only the selected species is used.
)--",
      .type          = "SpeciesEnum",
      .default_value = "SpeciesEnum::Bath",
  };

  wsv_data["select_species_list"] = {
      .desc = R"--(Species selection when multiple species must be chosen.
)--",
      .type = "ArrayOfSpeciesEnum",
  };

  wsv_data["atm_scat_species"] = {
      .desc = R"--(The scattering species of the atmosphere
)--",
      .type = "ArrayOfScatteringSpecies",
  };

  wsv_data["subsurf_scat_species"] = {
      .desc = R"--(The scattering species of the subsurface

They are evaluated at the points of the subsurface and its spectral points,
see *vdisort_settingsSubsurfaceScatteringSpecies*.
)--",
      .type = "ArrayOfScatteringSpecies",
  };

  wsv_data["mc_antenna"] = {
      .desc = R"--(Transmit and receive antenna pattern for Monte Carlo calculations.
)--",
      .type = "MCAntenna",
  };

  wsv_data["mc_spectral_rad"] = {
      .desc = R"(Passive Monte Carlo spectral radiance at one frequency.)",
      .type = "Stokvec",
  };

  wsv_data["mc_error"] = {
      .desc = R"(Standard error of *mc_spectral_rad*.)",
      .type = "Stokvec",
  };

  wsv_data["mc_iteration_count"] = {
      .desc = R"(Number of photon histories used by *MCGeneral*.)",
      .type = "Index",
  };

  wsv_data["radar_signal"] = {
      .desc = R"--(Monte Carlo radar return with one Stokes vector per range bin.
)--",
      .type = "StokvecVector",
  };

  wsv_data["radar_error"] = {
      .desc = R"--(Component-wise standard error of *radar_signal* for each range bin.
)--",
      .type = "StokvecVector",
  };

  wsv_data["radar_time"] = {
      .desc = R"--(Mean round-trip time of every radar range gate [s].

The time includes the path group refractive indices and the leg from the
radar to the first path point.  It is the mean over the part of the gate that
the paths cover, and NaN for gates that no path reaches.
)--",
      .type = "Vector",
  };

  wsv_data["radar_range_limits"] = {
      .desc = R"--(Range-gate limits for active-radar measurements.

The matrix has one row per element of *measurement_sensors* and two columns
holding the lower and upper edge.  The coordinate represented by the limits is
selected by the radar forward method (altitude, one-way distance, or
round-trip time).
)--",
      .type = "Matrix",
  };

  wsv_data["radar_aux"] = {
      .desc = R"--(Auxiliary active-radar quantities.

Rows follow the requested auxiliary-variable names and columns follow
*measurement_vec*.
)--",
      .type = "Matrix",
      .dims = {"NAUX", "NFREQ"},
  };

  //! Atmosphere

  wsv_data["atm_field"] = {
      .desc =
          R"--(An atmospheric field in ARTS, this is the main atmospheric data structure in ARTS.

The atmospheric field defines the altitude of the top-of-the-atmosphere,
as well as the variables that are required for the radiative transfer
calculations along a path through the atmosphere.  The field can be
accessed at any altitude, latitude, longitude path that is within the
atmosphere to access the relevant atmospheric point data (*atm_point*).

Note that constraints on the various field parameters may be imposed by
extrapolation limitations on the field parameter itself, causing some or
large swaths of the atmosphere to be inaccessible.

The atmospheric field may, but does not have to, consist of the following:

-  Temperature                     - Atmospheric temperatures in Kelvin
-  Pressure                        - Atmospheric pressure in Pascal
-  Wind                            - Atmospheric wind field in meters per second
-  Magnetic Field                  - Magnetic field in Tesla
-  Species content                 - Usually the volume-mixing ratio of various species, with some exceptions. See *SpeciesEnum* for more details.
-  Isotopologue ratios             - The isotopologue ratios of various species.  See *SpeciesIsotope* for more details.
-  Non-local thermodynamics ratios - Unitless [pure-style] OR Kelvin [vibrational-style] ratios replacing the Boltzman distribution used in the LTE calculations.
-  Scattering species content      - See user guide for more information.  This is custom data to aid scattering calculations.

For more information, see :doc:`user.atm_field`.
)--",
      .type = "AtmField",
  };

  wsv_data["atm_spectral_field"] = {
      .desc          = R"--(The spectral atmospheric field.

It holds the parameters of the atmosphere that depend on frequency, such as
the spectral properties of scattering species.  The methods that evaluate
scattering species take it at each position on the frequencies they use.

See *AtmSpectralField*.
)--",
      .type          = "AtmSpectralField",
      .default_value = "AtmSpectralField()",
  };

  wsv_data["atm_path"] = {
      .desc = R"--(Atmospheric points along the propagation path.

See *atm_point* for information about atmospheric points

Usage: Output of radiative transfer methods.
)--",
      .type = "ArrayOfAtmPoint",
      .dims = {"NPATH"},
  };

  wsv_data["atm_path_derivatives"] = {
      .desc = R"--(The derivatives of the atmospheric values along the propagation path.

Element ``[x, ip * nt + it]`` is the derivative of the value of the Jacobian target at
target position ``it`` at path point ``ip`` with respect to element ``x`` of the state, for
the ``nt`` targets of *jac_targets*.  For a key that a model gives from other keys of
*atm_field* (see *AtmModelField*), these are the derivatives the model gives with respect
to the stored values of its inputs, from the same call that gives its values.

The columns of the targets that are not atmospheric are empty.

Usage: Output of *atm_pathFromPathWithDerivatives*.
)--",
      .type = "Sparse",
  };

  wsv_data["atm_point"] = {
      .desc =
          R"--(An atmospheric point in ARTS.

The atmospheric point consists of all the relevant atmospheric field data
at a discrete point in the atmosphere.  It is often extracted from an *AtmField*
at a single altitude-latitude-longitude but may of course be generated manually.

See *atm_field* for the data that may be available in the atmospheric point.

For more information, see :doc:`user.atm_field`.
)--",
      .type = "AtmPoint",
  };

  wsv_data["atm_profile"] = {
      .desc =
          R"--(A special case atmospheric profile in ARTS for 1D/2D calculations, see *atm_field* for the common interface.

This exists to interface between the fully 3D atmospheric field native to ARTS
and various 1D and 2D solvers that make use of profiles for fixed geometries.

The atmospheric profile consists of all the relevant atmospheric field data
at a discrete profile in the atmosphere.  It is often extracted from an *AtmField*
at a single latitude-longitude coordinate but may of course be generated manually.

See *atm_field* for the data that may be available in the atmospheric point.

The size of the profile is the same as *alt_grid*.

For more information, see :doc:`user.atm_field`.
)--",
      .type = "ArrayOfAtmPoint",
      .dims = {"NALT"},
  };

  //! Spectral coordinates (frequency)

  wsv_data["freq"] = {
      .desc = R"--(A single frequency.  Unit: Hz.
)--",
      .type = "Numeric",
  };

  wsv_data["freq_grid"] = {
      .desc = R"--(A frequency grid.  Unit: Hz.

.. note::
    There is no global grid system in ARTS, so beware of the local
    nature of all grids.
)--",
      .type = "AscendingGrid",
      .dims = {"NFREQ"},
  };

  wsv_data["freq_grid_path"] = {
      .desc       = R"--(All *freq_grid* along the propagation path.
)--",
      .type       = "ArrayOfAscendingGrid",
      .dims       = {"NPATH"},
      .inner_dims = {"NFREQ"},
  };

  wsv_data["freq_grid_profile"] = {
      .desc = R"--(The frequency grid of a propagation profile.

It is *freq_grid* with points added beyond both ends, so that the profile
also covers the frequencies that the wind shifts *freq_grid* to along a path.
See *ProfileFromAltitude*.
)--",
      .type = "AscendingGrid",
      .dims = {"NFREQ_PROFILE"},
  };

  wsv_data["freq_wind_shift_jac"] = {
      .desc =
          R"--(The frequency wind shift Jacobian.

Used because all methods inside *spectral_propmat_agenda* work on
the frequency grid, not on the actual wind speed for the sake of
wind shift Jacobian calculations.

The order is

.. math::
    \left[ \begin{array}{c} \frac{\partial f}{\partial u} \\ \frac{\partial f}{\partial v} \\ \frac{\partial f}{\partial w} \end{array} \right]
)--",
      .type          = "Vector3",
      .default_value = "0.0, 0.0, 0.0",
  };

  wsv_data["freq_wind_shift_jac_path"] = {
      .desc =
          R"--(A list of *freq_wind_shift_jac* for a ray path.
)--",
      .type = "ArrayOfVector3",
      .dims = {"NPATH"},
  };

  //! Spectral

  wsv_data["spectral_absvec_scat"] = {
      .desc =
          R"--(The absorption vector of totally random orientation particles at a single point along a path using spectral representation
)--",
      .type = "StokvecVector",
      .dims = {"NFREQ"},
  };

  wsv_data["spectral_absvec_scat_path"] = {
      .desc =
          R"--(The absorption vector of totally random orientation particles along the propagation path using spectral representation
)--",
      .type       = "ArrayOfStokvecVector",
      .dims       = {"NPATH"},
      .inner_dims = {"NFREQ"},
  };

  wsv_data["spectral_flux_profile"] = {
      .desc = R"--(An altitude profile of spectral flux.
)--",
      .type = "Matrix",
      .dims = {"NALT", "NFREQ"},
  };

  wsv_data["spectral_phamat_spectral"] = {
      .desc =
          R"--(The spectral phase matrix of totally random orientation particles at a single point along a path using spectral representation

Each element is the coefficient on the orthonormal Y_l0 of the scattering-plane phase matrix
[F11, F12, F22, F33, F34, F44] at one frequency and Legendre degree.
)--",
      .type = "CompactPlanarMuelmatMatrix",
      .dims = {"NFREQ", "NLEGENDRE"},
  };

  wsv_data["spectral_phamat_spectral_path"] = {
      .desc =
          R"--(The spectral phase matrix of totally random orientation particles along the propagation path using spectral representation
)--",
      .type       = "ArrayOfCompactPlanarMuelmatMatrix",
      .dims       = {"NPATH"},
      .inner_dims = {"NFREQ", "NLEGENDRE"},
  };

  wsv_data["spectral_propmat"] = {
      .desc =
          R"--(The propagation of the current path point: the propagation matrix, the non-LTE source and their derivatives.

The propagation matrix, ``K``, is fully polarized.  It can be used to compute the transmission matrix as:

.. math:: \mathbf{T} = \exp\left(-\mathbf{K} r\right),

where :math:`\mathbf{K}` is the propagation matrix, and :math:`r` is some distance
over which it is considered constant.  The unit is [1 / m].

The non-LTE source, ``nlte``, is the part of the source vector that is due to non-LTE.
Given the level source term:

.. math:: \vec{J} = \mathbf{K}^{-1} \left(\vec{\alpha}B + \vec{J}_n + \cdots\right),

it holds :math:`\vec{J}_n`.  Here, :math:`\vec{\alpha}` is the first
column of :math:`\mathbf{K}` and :math:`B` is the Planck function.  The ellipsis
denotes other terms that can come from more sources, such as scattering and/or
transmitting equipment.  The unit is in *spectral_rad* per meter.

The derivatives, ``dK`` and ``dnlte``, are the partial derivatives of the two with
regards to *jac_targets*.  Their units are those above per unit of the target.

There is a non-LTE source only if ``nlte_on`` is true, see *SpectralPropmat*.
)--",
      .type = "SpectralPropmat",
      .dims = {"NFREQ", "NTARGET"},
  };

  wsv_data["spectral_propmat_path"] = {
      .desc       = R"--(The propagation along the propagation path, as *spectral_propmat* for each point
)--",
      .type       = "ArrayOfSpectralPropmat",
      .dims       = {"NPATH"},
      .inner_dims = {"NFREQ", "NTARGET"},
  };

  wsv_data["spectral_propmat_profile"] = {
      .desc =
          R"--(The propagation in a propagation profile, as *spectral_propmat* for each altitude, on *freq_grid_profile*

.. note::
    Polarization is considered but if the profile is polarized,
    using it in anyways will yield invalid results.
)--",
      .type       = "ArrayOfSpectralPropmat",
      .dims       = {"NALT"},
      .inner_dims = {"NFREQ_PROFILE", "NTARGET"},
  };

  wsv_data["spectral_propmat_scat"] = {
      .desc =
          R"--(This contains the propagation matrix for scattering for the current path point.

This needs to be used when scattering into the line of sight is considered. And it needs then to
also be added to the *spectral_propmat*, which you should see for more information.

The unit is [1 / m].
)--",
      .type = "PropmatVector",
      .dims = {"NFREQ"},
  };

  wsv_data["spectral_propmat_scat_path"] = {
      .desc =
          R"--(Propagation matrices along the propagation path for scattering
)--",
      .type       = "ArrayOfPropmatVector",
      .dims       = {"NPATH"},
      .inner_dims = {"NFREQ"},
  };

  wsv_data["spectral_rad"] = {
      .desc = R"--(A spectral radiance vector.

This is the representation of the spectral radiances at discrete frequencies for
a discrete viewing direction.

The unit of spectral radiance is [W / m :math:`^2` sr Hz].

Note that there are conversion routines that changes this unit,
e.g., *spectral_radApplyUnit*.  After conversion,
the use of *spectral_rad* in any method no marked as safe for different units,
will lead to undefined behavior with possibly bad values being computed.
)--",
      .type = "StokvecVector",
      .dims = {"NFREQ"},
  };

  wsv_data["spectral_rad_bkg"] = {
      .desc = R"--(Spectral radiance from the background
)--",
      .type = "StokvecVector",
      .dims = {"NFREQ"},
  };

  wsv_data["spectral_rad_bkg_jac"] = {
      .desc = R"--(Spectral radiance derivative from the background

The same layout as *spectral_rad_jac*.
)--",
      .type = "StokvecMatrix",
      .dims = {"NFREQ", "NSTATE"},
  };

  wsv_data["spectral_rad_field"] = {
      .desc = R"(The spectral radiance field.

*spectral_rad* but for a field.
)",
      .type = "GriddedSpectralField6",
      .dims = {"NALT", "NLAT", "NLON", "NZENITH", "NAZIMUTH", "NFREQ"},
  };

  wsv_data["spectral_rad_jac"] = {
      .desc =
          R"--(Jacobian of *spectral_rad* with respect to *jac_targets*.

The size of this variable should be the size of the local *spectral_rad* as rows
times the local *jac_targets* as columns.  Element ``[f, x]`` is the derivative
of the spectral radiance at frequency ``f`` with respect to state element ``x``.
)--",
      .type = "StokvecMatrix",
      .dims = {"NFREQ", "NSTATE"},
  };

  wsv_data["spectral_rad_jac_path"] = {
      .desc = R"--(Spectral radiance derivative along the propagation path
)--",
      .type = "StokvecTensor3",
      .dims = {"NFREQ", "NPATH", "NTARGET"},
  };

  wsv_data["spectral_rad_scat_path"] = {
      .desc       = R"--(Spectral radiance scattered into the propagation path
)--",
      .type       = "ArrayOfStokvecVector",
      .dims       = {"NPATH"},
      .inner_dims = {"NFREQ"},
  };

  wsv_data["spectral_rad_srcvec_path"] = {
      .desc = R"--(Source vectors along the propagation path

The dimensions of the internal arrays are:

- Source vector: *freq_grid* x *ray_path*
- Jacobian: *freq_grid* x *ray_path* x *jac_targets* (target count)
)--",
      .type = "SourceVector",
      .dims = {"NFREQ", "NPATH", "NTARGET"},
  };

  wsv_data["spectral_rad_transform_operator"] = {
      .desc          = R"(The unit that the spectral radiance is transformed to

This is responsible for things like converting the spectral radiance
into a different unit, e.g., from [W / m :math:`^2` sr Hz] to Kelvin.
)",
      .type          = "SpectralRadianceUnitType",
      .default_value = "SpectralRadianceUnitType::unit",
  };

  wsv_data["spectral_surf_refl"] = {
      .desc = R"--(Spectral surface reflectance.

Shape: *freq_grid*
)--",
      .type = "MuelmatVector",
      .dims = {"NFREQ"},
  };

  wsv_data["spectral_surf_refl_jac"] = {
      .desc = R"--(Spectral surface reflectance jacobian.

Shape: *jac_targets* - target count x *freq_grid*
)--",
      .type = "MuelmatMatrix",
      .dims = {"NTARGET", "NFREQ"},
  };

  wsv_data["spectral_tramat_path"] = {
      .desc =
          R"--(Transmission matrices and derivatives along the propagation path.

The inner dimensions depends on *rte_option* and *jac_targets*.

The object should have these sizes internally:
- Transmission matrices: *freq_grid* x *ray_path*
- Jacobian matrices: *freq_grid* x *ray_path* x *jac_targets* (target count)
- Linear evolution operators: *freq_grid* x *ray_path* (if *rte_option* requires it)
- Linear evolution operator Jacobians: *freq_grid* x *ray_path* x *jac_targets* (target count - if *rte_option* requires it)
- Cumulated transmission matrices: *freq_grid* x *ray_path* (if *jac_targets* has any elements)
)--",
      .type = "TransmittanceMatrix",
      .dims = {"NFREQ", "NPATH", "NTARGET"},
  };

  wsv_data["rte_option"] = {
      .desc          = R"--(The radiative transfer equation (RTE) option.)--",
      .type          = "TransmittanceOption",
      .default_value = "TransmittanceOption::linsrc",
  };

  //! Surface

  wsv_data["surf_field"] = {
      .desc = R"--(The surface field.

This contains the global surface values, such as elevation and
temperature but also entirely abstract properties and types that
are used by specific surface-related methods.

It is a 2D field with *lat*, and *lon* dimensions.

For more information, see :doc:`user.surf_field`.
)--",
      .type = "SurfaceField",
  };

  wsv_data["surf_spectral_field"] = {
      .desc          = R"--(The spectral surface field.

It holds the parameters of the surface that depend on frequency, for the
methods that use them.

See *SurfaceSpectralField*.
)--",
      .type          = "SurfaceSpectralField",
      .default_value = "SurfaceSpectralField()",
  };

  wsv_data["subsurf_spectral_rad_field"] = {
      .desc = R"--(The spectral radiance within the subsurface just below its interface, on a horizontal grid.

The radiance at each latitude and longitude, of radiation that propagates
towards the interface along each zenith and azimuth, as the line of sight of
a *ray_point* within the subsurface.  Its altitude grid is the depth relative
to the local surface, 0 just below the interface.  *subsurf_spectral_rad_fieldVDisort*
computes it, with *subsurf_spectral_rad_field_jac*, before the measurement is
simulated, and *spectral_radSubsurfaceFromField* reads it for each ray that
meets the surface.  It must be computed again when the fields it depends on
change, e.g., in *inversion_iterate_agenda* after *UpdateModelStates*.
)--",
      .type = "GriddedSpectralField6",
      .dims = {"NDEPTH", "NLAT", "NLON", "NZENITH", "NAZIMUTH", "NFREQ"},
  };

  wsv_data["subsurf_spectral_rad_field_jac"] = {
      .desc       = R"--(The derivatives of *subsurf_spectral_rad_field* by the model state.

One *GriddedSpectralField6* per element of the model state of the
*jac_targets* it was computed for, each on the grids of
*subsurf_spectral_rad_field*.  The elements of targets that
*subsurf_spectral_rad_field* does not depend on have zero derivatives.

A method that reads it may be given fewer targets than it holds derivatives
for, as when the derivatives are not wanted, but not more.
)--",
      .type       = "ArrayOfGriddedSpectralField6",
      .dims       = {""},
      .inner_dims = {"NDEPTH", "NLAT", "NLON", "NZENITH", "NAZIMUTH", "NFREQ"},
  };

  wsv_data["subsurf_spectral_field"] = {
      .desc          = R"--(The spectral sub-surface field.

It holds the parameters of the subsurface that depend on frequency, for the
methods that use them.  Its vertical position is the altitude relative to the
local surface, as for *subsurf_field*.

See *SubsurfaceSpectralField*.
)--",
      .type          = "SubsurfaceSpectralField",
      .default_value = "SubsurfaceSpectralField()",
  };

  wsv_data["tessem_neth"] = {
      .desc = R"--(TESSEM neural network for horizontal-polarization emissivity.)--",
      .type = "TessemNN",
  };

  wsv_data["tessem_netv"] = {
      .desc = R"--(TESSEM neural network for vertical-polarization emissivity.)--",
      .type = "TessemNN",
  };

  wsv_data["telsem_atlas"] = {
      .desc = R"--(TELSEM monthly land-surface emissivity atlas.)--",
      .type = "TelsemAtlas",
  };

  //! Subsurface

  wsv_data["subsurf_field"] = {
      .desc          = R"--(The sub-surface field.

This contains global subsurface properties, such as temperature.
It also contains many properties that are used by specific
subsurface-related methods.

It is a 3D field with *alt*, *lat*, and *lon* dimensions.

For more information, see :doc:`user.subsurf_field`.
)--",
      .type          = "SubsurfaceField",
      .default_value = "SubsurfaceField()",
  };

  wsv_data["subsurf_profile"] = {
      .desc =
          R"--(A profile of subsurface points.  Supposed to be ordered from top to bottom.

For more information, see :doc:`user.subsurf_field`.
)--",
      .type = "ArrayOfSubsurfacePoint",
      .dims = {"NDEPTH"},
  };

  wsv_data["surface_models"] = {
      .desc =
          R"--(A Map of surface scattering models.
)--",
      .type = "MapOfSurfaceScatteringModel",
  };

  //! Operators

  wsv_data["gravity_operator"] = {
      .desc = R"--(The gravity operator.

Usage: *gravity_operator* ( gravity, *alt*, *lat*, *lon* ), all lists of the
same length, one element per point.

Parameters
----------
gravity : Vector
    The gravity in :math:`\textrm{m/s}^2`, the output.
alt : Vector
    Altitude in meters.
lat : Vector
    Latitude in degrees.
lon : Vector
    Longitude in degrees.
)--",
      .type = "Geodetic3Operator",
  };

  wsv_data["absorption_estimate_operator"] = {
      .desc = R"--(An estimate of the absorption coefficient, to make the steps of a path optically thin.

Usage: absorption = *absorption_estimate_operator* ( *alt*, *lat*, *lon* ), all lists of the
same length, one element per point.

It is the same for all frequencies, so it should be the largest absorption
coefficient of the frequencies of the calculation, in :math:`\textrm{m}^{-1}`.
See *ray_pathFillGeometricByAbsorption*.

Parameters
----------
alt : Vector
    Altitude in meters.
lat : Vector
    Latitude in degrees.
lon : Vector
    Longitude in degrees.
)--",
      .type = "Geodetic3Operator",
  };

  wsv_data["spectral_rad_operator"] = {.desc = R"--(The spectral radiance operator.

This is a class that can compute the spectral radiance
along a path for a single viewing direction and frequency.

It provides several methods to get the path of the spectral
radiance.
)--",
                                       .type = "SpectralRadianceOperator",
                                       .dims = {"NALT", "NLAT", "NLON"}};

  wsv_data["water_equivalent_pressure_operator"] = {
      .desc = R"--(The water equivalent pressure operator.

Usage: water_equivalent_pressure_operator(psat, temperature), both lists of the
same length, one element per point.

Parameters
----------
psat : Vector
    The water equivalent pressure in Pascal, the output.
temperature : Vector
    Temperature in Kelvin.
)--",
      .type = "NumericUnaryOperator",
  };

  //! Inversion

  wsv_data["model_state_targets"] = {
      .desc = R"(Complete mapping from *model_state_vec* to physical model fields and measurement errors.

During *oemCalc*, this always contains the full retrieval targets.  The separate
*jac_targets* may be empty to disable derivatives without disabling state updates.
)",
      .type = "JacobianTargets",
      .dims = {"NTARGET", "NSTATE"},
  };
  wsv_data["jac_targets"] = {
      .desc          = R"--(A list of targets for the Jacobian Matrix calculations.

See *JacobianTargetType* for more information.  The targets are
sorted by their type.  A target must have information about its
position in the target count, as well as the number of parameters
it contributes to the *model_state_vec*.  It must know these
things because it is able to map data between the *model_state_vec*
and the actual model field, e.g., the *atm_field*, the *surf_field*,
the *subsurf_field*, the *abs_bands*, the *measurement_sensors*, etc.
)--",
      .type          = "JacobianTargets",
      .default_value = " ",
      .dims          = {"NTARGET", "NSTATE"},
  };

  wsv_data["oem"] = {
      .desc = R"(Numerical problem and results for *oemCalc* and *oemCalcReduced*.

Use *oemInit* to move the primitive state, measurement, fit and Jacobian
into this object. Covariance helpers and oemFinalizeDiagonal fill its
covariance members. Basis helpers retain their spectrum and losses here.
The physical fields and Jacobian targets remain in the workspace.

The state basis B has shape (NSTATE, NSTATE_REDUCED), and the measurement
basis C has shape (NMEAS_REDUCED, NMEAS). The full sizes are read from the
prior and observation vectors, even when the current state or fit is empty.
Reduced sizes are zero until the corresponding bases are set.
)",
      .type = "OptimalEstimationData",
      .dims = {"NSTATE", "NMEAS", "NSTATE_REDUCED", "NMEAS_REDUCED"},
  };

  wsv_data["measurement_jac"] = {
      .desc =
          R"(The first order partial derivatives of the *measurement_vec*.

This variable represents the matrix

.. math::
    \mathbf{J} = \frac{\partial \vec{y}} {\partial \vec{x}},

where :math:`\vec{y}` is the *measurement_vec* and :math:`\vec{x}` is the *model_state_vec*.
Please refer to those variables for more information.
This workspace variable belongs to forward calculations and state mapping.
*oemCalc* and *oemCalcReduced* return their result in ``oem.measurement_jac``;
they do not replace this independent workspace variable.
)",
      .type = "Matrix",
      .dims = {"NMEAS", "NSTATE"},
  };

  wsv_data["measurement_jac_error"] = {
      .desc = R"(The partial derivatives of the *measurement_vec_error*.

This is otherwise the same as *measurement_jac*.  See it for more details.
)",
      .type = "Matrix",
      .dims = {"NMEAS", "NSTATE"},
  };

  wsv_data["measurement_vec"] = {
      .desc = R"(The measurement vector for, e.g., a sensor.

This is the core variable describing the measured data, or the model of measured data.  It is the vector that is used in the inversion process to retrieve a model state vector.

This must often be the same size as *measurement_sensors*.

The notation in ARTS, for the purpose of *oemCalc*, is that

.. math::
    \vec{y} = \mathbf{F}\left(\vec{x}\right) + \vec{y}_\epsilon\left(\vec{x}\right) + \epsilon

where
:math:`\mathbf{F}` is the forward model function of the physics of the simulation space,
:math:`\vec{x}` is the *model_state_vec*,
:math:`\vec{y}_\epsilon` is the *measurement_vec_error*, and
:math:`\epsilon` are any additional errors, such as random noise.

Throughout ARTS, *measurement_vec* have different contextual meanings.
These are:

1. :math:`\vec{y}` - the measured data by a sensor, i.e., the vector of observations.
2. :math:`\vec{y} - \epsilon` - e.g., the best fit to measured data, *measurement_vec_fit*.
3. :math:`\mathbf{F}\left(\vec{x}\right)` - i.e., the physical model of the measurement.
)",
      .type = "Vector",
      .dims = {"NMEAS"},
  };

  wsv_data["measurement_vec_error"] = {
      .desc = R"(The error *measurement_vec*.

This must often be the same size as *measurement_sensors*.

See *measurement_vec* for more details.
In that notation, this is :math:`\vec{y}_\epsilon`.
)",
      .type = "Vector",
      .dims = {"NMEAS"},
  };

  wsv_data["measurement_vec_error_covmat"] = {
      .desc = R"(Covariance matrix for observation uncertainties.
)",
      .type = "CovarianceMatrix",
      .dims = {"NMEAS", "NMEAS"},
  };

  wsv_data["measurement_vec_fit"] = {
      .desc          = R"(As *measurement_vec*, but fitted to the model.

This must often be the same size as *measurement_sensors*.

See *measurement_vec* for more details.
In that notation, and in the notation of *oemCalc*,
:math:`\vec{y}_f \approx \vec{y} - \epsilon`.
Or at least this should be the case depending on how good of a fit of :math:`\vec{x}`
has been produced and if the measurement can be understood properly.

.. tip::
    It is often useful to present :math:`\vec{y} -  \vec{y}_\epsilon`
    and :math:`\vec{y}_f - \vec{y}_\epsilon` instead of
    :math:`\vec{y}_f` and :math:`\vec{y}` directly.  This removes the
    known measurement error from both the data and the fit,
    showing the physical signal from the target rather than
    known sensor noise.

This workspace variable belongs to forward calculations and state mapping.
*oemCalc* and *oemCalcReduced* return their result in ``oem.measurement_vec_fit``;
they do not replace this independent workspace variable.
)",
      .type          = "Vector",
      .default_value = " ",
      .dims          = {"NMEAS"},
  };

  wsv_data["model_state_covmat"] = {
      .desc = R"(Covariance matrix of a priori distribution.
)",
      .type = "CovarianceMatrix",
      .dims = {"NSTATE", "NSTATE"},
  };

  wsv_data["model_state_vec"] = {
      .desc          = R"(A state vector of the model.

This represents the :emphasis:`chosen` state of the model.
In the notation of *measurement_vec* and *oemCalc*,
:math:`\vec{x}` is the *model_state_vec*.

To choose the state of the model, you must setup *jac_targets* to
include the state parameters you want to be able to change.
This workspace variable belongs to forward calculations and state mapping.
*oemCalc* and *oemCalcReduced* return their result in ``oem.model_state_vec``;
they do not replace this independent workspace variable.
)",
      .type          = "Vector",
      .default_value = " ",
      .dims          = {"NSTATE"},
  };

  //! Ray tracing

  wsv_data["max_stepsize"] = {
      .desc =
          R"--(A control parameter for stepping through layers in ray tracing.
)--",
      .type          = "Numeric",
      .default_value = "1000.0",
  };

  wsv_data["obs_los"] = {
      .desc = R"--(The line-of-sight of the observer of spectral radiance.

Most likely only makes sense in combination with *obs_pos*.
)--",
      .type = "Vector2",
  };

  wsv_data["obs_pos"] = {
      .desc = R"--(The position of an observer of spectral radiance.

Most likely only makes sense in combination with *obs_los*.
)--",
      .type = "Vector3",
  };

  wsv_data["ray_path"] = {
      .desc = R"--(A list path points making up a propagation path.
)--",
      .type = "ArrayOfPropagationPathPoint",
      .dims = {"NPATH"},
  };

  wsv_data["ray_path_field"] = {
      .desc =
          R"--(A list of *ray_path* intended to build up a field of observations.

This is used by some methods to set up representative fields to help speed up computations.
)--",
      .type = "ArrayOfArrayOfPropagationPathPoint",
  };

  wsv_data["ray_path_observers"] = {
      .desc =
          R"--(A list path points making up the observers of a propagation path.

These can be used directly for *obs_pos* and *obs_los*
)--",
      .type = "ArrayOfPropagationPathPoint",
  };

  wsv_data["ray_point"] = {
      .desc = R"--(A single path point.

This consists of

#. The altitude in meters as a *Numeric* .
#. The latitude in degrees as a *Numeric* .
#. The longitude in degrees as a *Numeric* .
#. The zenith angle in degrees as a *Numeric* .
#. The azimuth angle in degrees as a *Numeric* .
#. The *PathPositionType* of the path if it moves forward along its line of sight.
#. The *PathPositionType* of the of the path at its current position.
#. Bulk refractive index at the path point as a *Numeric* .
#. Group refractive index at the path point as a *Numeric* .
)--",
      .type = "PropagationPathPoint",
  };

  //! Pointing coordinates (zenith and azimuth)

  wsv_data["zen_grid"] = {
      .desc = R"--(A single zenith angle grid.

Units: degrees

.. note::
    There is no global grid system in ARTS, so beware of the local
    nature of all grids.
)--",
      .type = "ZenGrid",
      .dims = {"NZENITH"},
  };

  wsv_data["az_grid"] = {
      .desc = R"--(A single azimuth angle grid.

Units: degrees

.. note::
    There is no global grid system in ARTS, so beware of the local
    nature of all grids.
)--",
      .type = "AziGrid",
  };

  wsv_data["az_grid_weights"] = {
      .desc = R"--(Azimut angle integration weights..

Units: Unitless
)--",
      .type = "Vector",
  };

  wsv_data["zen_grid_weights"] = {
      .desc = R"--(Zenith angle integration weights..

Units: Unitless
)--",
      .type = "Vector",
  };

  //! Non-LTE

  wsv_data["nlte_line_flux_profile"] = {
      .desc = R"--(A per-line flux profile.
)--",
      .type = "QuantumIdentifierVectorMap",
  };

  //! Sensors

  wsv_data["measurement_sensors"] = {
      .desc = R"(A list of sensors that fully describe the measurement.

Each *Sensor* has one frequency grid and one list of geometries, at which the
radiance is simulated, and a list of observation elements that weight that
radiance into the values of the measurement.  The elements of the sensors, in
order, are the elements of *measurement_vec*.  A sensor is the unit of the
sensor parameters of the inversion process: a sensor Jacobian target changes
the frequency grid or the geometries of one sensor.
)",
      .type = "ArrayOfSensor",
  };

  wsv_data["measurement_ray_paths"] = {
      .desc = R"(The propagation paths of the geometries of *measurement_sensors*, computed beforehand.

Dimensions: *measurement_sensors* x geometries of the sensor x points of the path.

Each path is a *ray_path* as *ray_path_observer_agenda* gives it for the
position and line of sight of its geometry.  *measurement_vecFromRayPaths*
uses them instead of computing them, so they can be computed once for many
simulations that do not change the paths, e.g., for all iterations of a
retrieval whose targets do not move the paths.  It is up to the user to
compute them again when the paths change.
)",
      .type = "ArrayOfArrayOfArrayOfPropagationPathPoint",
  };

  //! Solar input

  wsv_data["sun"] = {
      .desc = R"(A sun.
)",
      .type = "Sun",
  };

  wsv_data["suns"] = {
      .desc = R"(A list of *Sun*.

Size is number of suns.
)",
      .type = "ArrayOfSun",
  };

  wsv_data["sun_path"] = {
      .desc = R"(A path to a sun if it is visible.

A related variable is *ray_path*

Size is number of path points for the sun.
)",
      .type = "ArrayOfPropagationPathPoint",
  };

  wsv_data["ray_path_suns_path"] = {
      .desc = R"(A list of paths to the suns from the ray path.

Dimensions: *ray_path* x *suns* x *sun_path*
)",
      .type = "ArrayOfArrayOfArrayOfPropagationPathPoint",
  };

  //! DISORT and VDISORT: the shared dimensions and fluxes, then the settings and radiance field of each

  wsv_data["fourier_mode_dimension"] = {
      .desc = R"(The number of azimuthal Fourier modes of DISORT and VDISORT.
)",
      .type = "Index",
  };

  wsv_data["legendre_polynomial_dimension"] = {
      .desc = R"(The number of Legendre polynomials of the phase function or matrix of DISORT and VDISORT.
)",
      .type = "Index",
  };

  wsv_data["quadrature"] = {
      .desc = R"(The quadrature zenith angles of DISORT and VDISORT with their weights.

Size is *quadrature_dimension*, as the zenith grid of the radiance fields.
)",
      .type = "ZenGriddedField1",
  };

  wsv_data["quadrature_dimension"] = {
      .desc = R"(The number of quadrature angles of DISORT and VDISORT, both hemispheres together.
)",
      .type = "Index",
  };

  wsv_data["spectral_flux_components_profile"] = {
      .desc = R"(The profiles of the spectral flux components of DISORT or VDISORT.
)",
      .type = "FluxComponentsProfile",
      .dims = {"NFREQ", "NLAYER"},
  };

  wsv_data["disort_spectral_rad_field"] = {
      .desc = R"(The spectral radiance field from Disort.
)",
      .type = "DisortRadiance",
      .dims = {"NFREQ", "NLAYER", "NAZIMUTH", "NZENITH"},
  };

  wsv_data["disort_settings"] = {
      .desc = R"(Contains the full settings of spectral Disort calculations.
)",
      .type = "DisortSettings",
      .dims = {"NFREQ", "NLAYER", "NQUADRATURE", "NDISORT_LEGENDRE", "NFOURIER"},
  };

  wsv_data["atm_disort_settings"] = {
      .desc = R"(Contains the full settings of spectral Disort calculations for atmospheric conditions.
)",
      .type = "DisortSettings",
      // Coupled components share frequency and angular dimensions, but not layer counts.
      .dims = {"NFREQ", "", "NQUADRATURE", "", "NFOURIER"},
  };

  wsv_data["subsurf_disort_settings"] = {
      .desc = R"(Contains the full settings of spectral Disort calculations for subsurface conditions.
)",
      .type = "DisortSettings",
      .dims = {"NFREQ", "", "NQUADRATURE", "", "NFOURIER"},
  };

  //! VDISORT, the polarized counterparts of the Disort settings and radiance field

  wsv_data["vdisort_spectral_rad_field"] = {
      .desc = R"(The spectral radiance field from VDISORT, Stokes vectors.
)",
      .type = "VDisortRadiance",
      .dims = {"NFREQ", "NLAYER", "NAZIMUTH", "NZENITH"},
  };

  wsv_data["vdisort_settings"] = {
      .desc = R"(Contains the full settings of spectral VDISORT calculations.
)",
      .type = "VDisortSettings",
      .dims = {"NFREQ", "NLAYER", "NQUADRATURE", "NDISORT_LEGENDRE", "NFOURIER"},
  };

  //! Geodetic coordinates (altitude, latitude and longitude)

  wsv_data["alt"] = {
      .desc =
          R"--(A single altitude in the atmosphere.

Unit: m
)--",
      .type          = "Numeric",
      .default_value = "0.0",
  };

  wsv_data["alt_grid"] = {
      .desc =
          R"--(An ascending list of *alt*.  Often related to a field or a profile.

Unit: m

.. note::
    There is no global grid system in ARTS, so beware of the local
    nature of all grids.
)--",
      .type = "AscendingGrid",
      .dims = {"NALT"},
  };

  wsv_data["lat"] = {
      .desc =
          R"--(A single latitude.

Units: degrees
)--",
      .type          = "Numeric",
      .default_value = "0.0",
  };

  wsv_data["lat_grid"] = {
      .desc =
          R"--(An ascending list of *lat*.  Often related to a field or a profile.

Units: degrees

.. note::
    There is no global grid system in ARTS, so beware of the local
    nature of all grids.
)--",
      .type = "LatGrid",
      .dims = {"NLAT"},
  };

  wsv_data["lon"] = {
      .desc =
          R"--(A single longitude.

Units: degrees
)--",
      .type          = "Numeric",
      .default_value = "0.0",
  };

  wsv_data["lon_grid"] = {
      .desc =
          R"--(An ascending list of *lon*.  Often related to a field or a profile.

Units: degrees

.. note::
    There is no global grid system in ARTS, so beware of the local
    nature of all grids.
)--",
      .type = "LonGrid",
      .dims = {"NLON"},
  };

  //! Spectral single-frequency variables

  wsv_data["single_dispersion"] = {
      .desc = R"--(A dispersion at a single *freq* point.

This is the refractivity, n - 1, so that the real part of the refractive index is 1 + *single_dispersion*.

Unit: dimensionless
)--",
      .type = "Numeric",
  };

  wsv_data["single_dispersion_jac"] = {
      .desc = R"--(A dispersion Jacobian at a single *freq* point.

See *single_dispersion*.
)--",
      .type = "Vector",
      .dims = {"NTARGET"},
  };

  wsv_data["single_nlte_srcvec"] = {
      .desc = R"--(A non-LTE source vector at a single *freq* point.

See *spectral_propmat* for more information.
)--",
      .type = "Stokvec",
  };

  wsv_data["single_nlte_srcvec_jac"] = {
      .desc =
          R"--(A non-LTE source vector Jacobian at a single *freq* point.

See *spectral_propmat* for more information.
)--",
      .type = "StokvecVector",
      .dims = {"NTARGET"},
  };

  wsv_data["single_propmat"] = {
      .desc = R"--(A propagation matrix at a single *freq* point.

See *spectral_propmat* for more information.
)--",
      .type = "Propmat",
  };

  wsv_data["single_propmat_jac"] = {
      .desc =
          R"--(A propagation matrix Jacobian at a single *freq* point.

See *spectral_propmat* for more information.
)--",
      .type = "PropmatVector",
      .dims = {"NTARGET"},
  };

  wsv_data["single_rad"] = {
      .desc = R"--(Single value version of *spectral_rad*.
)--",
      .type = "Stokvec",
  };

  wsv_data["single_rad_jac"] = {
      .desc = R"--(Single value version of *spectral_rad_jac*.
)--",
      .type = "StokvecVector",
      .dims = {"NSTATE"},
  };

  agendas(wsv_data);

  return wsv_data;
}
}  // namespace

std::string_view any_is_typename(const std::string& type) {
  if (type == "Any") return "T";
  return type;
}

const std::unordered_map<std::string, WorkspaceVariableInternalRecord>& internal_workspace_variables() {
  static const auto wsv_data = internal_workspace_variables_creator();
  return wsv_data;
}
