.. _Sec Atmospheric field:

The atmosphere
##############

The atmosphere of ARTS is always fully 3D with coordinates of altitude, geodetic latitude, and longitude.

The atmosphere in ARTS is represented by three key components:
the atmospheric field, the atmospheric field data, and the atmospheric point.

The atmospheric field contains all physical data of the entire atmosphere.
Each property of the atmospheric field (temperature field, pressure field, VMR fields, etc.)
is stored as an atmospheric field data object, representing the full 3D field of that property.
The local state of the atmospheric field is represented by an atmospheric point.
An atmospheric point effectively holds the local state of the atmosphere at a specific location.

Key notations:

- :class:`~pyarts3.arts.AtmField`: The atmospheric field. An instance is in this text named: ``atm_field``.  An example from the workspace is :attr:`~pyarts3.workspace.Workspace.atm_field`.
- :class:`~pyarts3.arts.AtmData`: The atmospheric field data. An instance is in this text named: ``atm_data``.  These do not generally live on the workspace.
- :class:`~pyarts3.arts.AtmPoint`: The local atmospheric state. An instance is in this text named: ``atm_point``.  An example from the workspace is :attr:`~pyarts3.workspace.Workspace.atm_point`.

.. note::

  This text will also only deal with the core functionality of each of these three classes.
  For more advanced and supplementary functionality, please see the API documentation of the classes themselves.
  We will explicitly not cover file handling, data conversion, or other such topics in this text.

The full atmospheric field
**************************

An atmospheric field is represented by the class :class:`~pyarts3.arts.AtmField`.

The atmospheric field holds a collection of atmospheric field data, :class:`~pyarts3.arts.AtmData`,
that can be accessed and modified through a :class:`dict`-like interface.
An atmospheric field has a maximum altitude, :attr:`~pyarts3.arts.AtmField.top_of_atmosphere`, above which it is considered undefined.
It has no minimum altitude, instead relying on an external ellipsoid and elevation field to define the surface of the planet below it.
The ellipsoid and the elevation field are (often) part of the :class:`~pyarts3.arts.SurfaceField` class
and are described in :ref:`Sec Surface Field`.
The atmospheric field can be called as if it were a function taking altitude, geodetic latitude, and longitude 
coordinate arguments to compute or extract the local atmospheric state, :class:`~pyarts3.arts.AtmPoint`.

The core operations on ``atm_field`` are:

- ``atm_field[key]``: Accessing relevant atmospheric field data: :class:`~pyarts3.arts.AtmData`. See `Atmospheric field/point data access`_ for more information on what constitutes a valid ``key``
- ``atm_field.top_of_atmosphere``: The maximum altitude of the atmosphere.
  This is the altitude above which the atmospheric field is undefined.
- ``atm_field(alt, lat, lon)``: Compute the local atmospheric state (:class:`~pyarts3.arts.AtmPoint`) at the given coordinate.
  It is an error to call this with ``alt > atm_field.top_of_atmosphere``.

Shorthand graph for ``atm_field``:

.. graphviz::

  digraph g {
    bgcolor="#00000000";
    rankdir = "TD";
    ratio = auto;
    node [ color = "#0271BB" fontcolor = "white" style = "filled,rounded" shape = "rectangle" ];
    "Named data" [ label = "atm_field" style = "filled" ];
    "Access Operator" [ label = "atm_field[key]" shape = "ellipse" ];
    "Data attribute" [ label = "atm_field.top_of_atmosphere" shape = "ellipse" ];
    "Call operator" [ label = "atm_field(alt, lat, lon)" shape = "ellipse" ];
    "Single type of data" [ label = "AtmData" ];
    "The altitude that defines the top of the atmosphere";
    "Point-wise state of the atmosphere" [ label = "AtmPoint" ];
    "Named data" -> "Access Operator" [ arrowhead = "none" ];
    "Named data" -> "Data attribute" [ arrowhead = "none" ];
    "Named data" -> "Call operator" [ arrowhead = "none" ];
    "Access Operator" -> "Single type of data";
    "Call operator" -> "Point-wise state of the atmosphere";
    "Data attribute" -> "The altitude that defines the top of the atmosphere";
  }

A single atmospheric point
**************************

An atmospheric point holds the local state of the atmosphere.
This is required for local calculations of radiative transfer properties,
such as absorption, scattering, emission, etc.
An atmospheric point is represented by an instance of :class:`~pyarts3.arts.AtmPoint`.

The main use on an atmospheric point is to access the local, numerical state of the atmosphere.

The core operations on ``atm_point`` are:

- ``atm_point[key]``: The local state as a :class:`float`. See `Atmospheric field/point data access`_ for more information on what constitutes a valid ``key``.
- ``atm_point.pressure``: The local :attr:`~pyarts3.arts.AtmPoint.pressure` [Pa] as a :class:`float`.
- ``atm_point.temperature``: The local :attr:`~pyarts3.arts.AtmPoint.temperature` [K] as a :class:`float`.
- ``atm_point.mag``: The local magnetic field (:attr:`~pyarts3.arts.AtmPoint.mag`) as a :class:`~pyarts3.arts.Vector3` [T].
- ``atm_point.wind``: The local wind field (:attr:`~pyarts3.arts.AtmPoint.wind`) as a :class:`~pyarts3.arts.Vector3` [m/s].
- ``atm_point.rot_u``: The local eastward speed of the rotation of the planet (:attr:`~pyarts3.arts.AtmPoint.rot_u`) as a :class:`float` [m/s].
  It is kept apart from the wind, which is relative to the rotating planet, and the two are added together for the Doppler shift.
  See :func:`~pyarts3.workspace.Workspace.atm_fieldRigidPlanetRotation`.

Shorthand graph for ``atm_point``:

.. graphviz::

  digraph g {
    bgcolor="#00000000";
    rankdir = "TD";
    ratio = auto;
    node [ color = "#0271BB" fontcolor = "white" style = "filled,rounded" shape = "rectangle" ];
    "Named data" [ label = "atm_point" style = "filled" ];
    "Access Operator" [ label = "atm_point[key]" shape = "ellipse" ];
    "pressure" [ label = "atm_point.pressure" shape = "ellipse" ];
    "temperature" [ label = "atm_point.temperature" shape = "ellipse" ];
    "mag" [ label = "atm_point.mag" shape = "ellipse" ];
    "wind" [ label = "atm_point.wind" shape = "ellipse" ];
    "rot_u" [ label = "atm_point.rot_u" shape = "ellipse" ];
    "float" [ label = "float" ];
    "Vector3" [ label = "Vector3" ];
    "Named data" -> "Access Operator" [ arrowhead = "none" ];
    "Named data" -> "temperature" [ arrowhead = "none" ];
    "Named data" -> "pressure" [ arrowhead = "none" ];
    "Named data" -> "mag" [ arrowhead = "none" ];
    "Named data" -> "wind" [ arrowhead = "none" ];
    "Named data" -> "rot_u" [ arrowhead = "none" ];
    "Access Operator" -> "float";
    "pressure" -> "float";
    "temperature" -> "float";
    "rot_u" -> "float";
    "mag" -> "Vector3";
    "wind" -> "Vector3";
  }

.. note::

  The atmospheric point does not know where it is in the atmosphere.  This information is only available in the atmospheric field.
  Positional data must be retained by the user if it is needed for calculations.

Atmospheric field/point data access
***********************************

The access operator ``atm_field[key]`` is used to get and set atmospheric field data (:class:`~pyarts3.arts.AtmData`)
in the atmospheric field through the use of types of keys.
Likewise, the access operator ``atm_point[key]`` is used to get and set data in the atmospheric point,
though it deals with pure floating point data.
Each type of key is meant to represent a different type of atmospheric data.
The following types of keys are available:

- :class:`~pyarts3.arts.AtmKey`: Basic atmospheric data.
  Defines temperature [K], pressure [Pa], wind [m/s], and magnetic [T] components,
  and the rotation of the planet [m/s].
- :class:`~pyarts3.arts.SpeciesEnum`: Content of species.
  This most often means "volume mixing ratio" (VMR) but for historical reasons there are exceptions.
  VMRs need not sum up to 1 for practical reasons.
- :class:`~pyarts3.arts.SpeciesIsotope`: Isotopologue ratios.
  These are ratios of different isotopologues of the same species.
  As for VMRs they need not sum up to 1 per species for practical reasons.
  These are defaulted to values extracted from `HITRAN <https://hitran.org/>`_,
  complemented by other sources as necessary.
- :class:`~pyarts3.arts.QuantumLevelIdentifier`: Non-LTE data.
  These are the state distributions of energy levels of molecules required for non-LTE calculations.
- :class:`~pyarts3.arts.ScatteringSpeciesProperty`: Scattering properties of the atmosphere.
  These are properties of the atmosphere that are relevant for scattering calculations.

Shorthand graph for ``key`` of different types:

.. graphviz::

  digraph g {
    bgcolor="#00000000";
    rankdir = "TD";
    ratio = auto;
    node [ color = "#0271BB" fontcolor = "white" style = "filled,rounded" shape = "rectangle" ];
    "a0" [ label = "key type" style = "filled" ];
    "b0" [ label = "AtmKey" shape = "ellipse" ];
    "b1" [ label = "SpeciesEnum" shape = "ellipse" ];
    "b2" [ label = "SpeciesIsotope" shape = "ellipse" ];
    "b3" [ label = "QuantumLevelIdentifier" shape = "ellipse" ];
    "b4" [ label = "ScatteringSpeciesProperty" shape = "ellipse" ];
    "c0" [ label = "T, P, Mag, Wind, Rot" ];
    "c1" [ label = "VMR of O2, H2O, N2, CO2, ..." ];
    "c2" [ label = "Isotopologue ratios of O2-66, O2-67, H2O-161, H2O-162, ..." ];
    "c3" [ label = "Energy level distributions" ];
    "c4" [ label = "Scattering properties" ];
    a0 -> b0 [ arrowhead = "none" ];
    a0 -> b1 [ arrowhead = "none" ];
    a0 -> b2 [ arrowhead = "none" ];
    a0 -> b3 [ arrowhead = "none" ];
    a0 -> b4 [ arrowhead = "none" ];
    b0 -> c0;
    b1 -> c1;
    b2 -> c2;
    b3 -> c3;
    b4 -> c4;
  }

.. tip::

  Both ``atm_field["temperature"]`` and ``atm_field[pyarts3.arts.AtmKey.temperature]`` will give
  the same :class:`~pyarts3.arts.AtmData` back in python.  This is
  because ``pyarts3.arts.AtmKey("temperature") == pyarts3.arts.AtmKey.temperature``.
  The same is also true when accessing ``atm_point``, though it gives floating point values.

.. note::

  Using python :class:`str` instead of the correct type may in very rare circumstances cause name-collisions.
  Such name-collisions cannot be checked for. If it happens to you, please use the appropriate key
  type manually to correct the problem.

Atmospheric field data
**********************

The atmospheric field data is a core component of the atmospheric field.
It is stored in an instance of :class:`~pyarts3.arts.AtmData`.
This type holds the entire atmospheric data for a single atmospheric property,
such as the full 3D temperature field, the full 3D pressure field, etc.
It also holds the logic for how to interpolate and extrapolate this data to any altitude, geodetic latitude, and longitude point.
As such, atmospheric field data can also be called as if it were a function taking altitude, geodetic latitude, and longitude
to return the local floating point state of the atmospheric property it holds.

These are the core operations on ``atm_data``:

- ``atm_data.data``: The core data in variant form.  See `Data types`_ for what it represents.
- ``atm_data.alt_upp``: The settings for how to extrapolate above the allowed altitude.
  What is "allowed" is defined by the data type.
- ``atm_data.alt_low``: The settings for how to extrapolate below the allowed altitude.
  What is "allowed" is defined by the data type.
- ``atm_data.lat_upp``: The settings for how to extrapolate above the allowed geodetic latitude.
  What is "allowed" is defined by the data type.
- ``atm_data.lat_low``: The settings for how to extrapolate below the allowed geodetic latitude.
  What is "allowed" is defined by the data type.
- ``atm_data.lon_upp``: The settings for how to extrapolate above the allowed longitude.
  What is "allowed" is defined by the data type.
- ``atm_data.lon_low``: The settings for how to extrapolate below the allowed longitude.
  What is "allowed" is defined by the data type.
- ``atm_data(alt, lat, lon)``: Extract the floating point value of the data at one
  specific altitude, geodetic latitude, and longitude.  Returns a single float.
  Cannot respect the top of the atmosphere because it is not available to the data.
  Instead, will strictly respect the extrapolation settings.

Shorthand graph:

.. graphviz::

  digraph g {
    bgcolor="#00000000";
    rankdir = "TD";
    ratio = auto;
    node [ color = "#0271BB" fontcolor = "white" style = "filled,rounded" shape = "rectangle" ];
    "Named data" [ label = "atm_data" style = "filled" ];
    "Data variant" [ label = "atm_data.data" shape = "ellipse" ];
    "Extrapolation settings" [ label = <atm_data.alt_upp<BR/>atm_data.alt_low<BR/>atm_data.lat_upp<BR/>atm_data.lat_low<BR/>atm_data.lon_upp<BR/>atm_data.lon_low> shape = "ellipse" ];
    "Call operator -> float" [ label = "atm_data(alt, lat, lon)" shape = "ellipse" ];
    "The variant data" [ label = "The data type" ];
    "Type of extrapolation" [ label = "Extrapolation settings" ];
    "float" [ label = "Point-wise data; a float" ];
    "Named data" -> "Data variant" [ arrowhead = "none" ];
    "Named data" -> "Extrapolation settings" [ arrowhead = "none" ];
    "Named data" -> "Call operator -> float" [ arrowhead = "none" ];
    "Data variant" -> "The variant data";
    "Extrapolation settings" -> "Type of extrapolation";
    "Call operator -> float" -> "float";
  }

.. tip:: 
  
  An :class:`~pyarts3.arts.AtmData` is implicitly constructible from each of the `Data types`_ described below.
  The extrapolation settings will be set to appropriate defaults when an implicit construction takes place.
  These default settings depend on the type and even available data.

.. note::

  If the extrapolation settings or the data itself cannot be used to extract a value at a point using the call-operator,
  the :class:`~pyarts3.arts.AtmData` will raise an exception.  This is to ensure that the user is aware of the problem.
  Changing the extrapolation settings will likely fix the immediate problem, but be aware that the consequences of doing so
  might yield numerical differences from what was originally expected.

Extrapolation rules
-------------------

The rules for extrapolation is governed by :class:`~pyarts3.arts.InterpolationExtrapolation`.
Please see its documentation for more information.
Extrapolation happens only outside the grids of the data.
Interpreting the data inside a grid is done on a type-by-type basis.

Data types
----------

Below are the types of data that can be stored in the atmospheric data.
Each data type has its own rules for how to interpret, interpolate, and extrapolate the data.

.. tip::

  Different atmospheric field data types can be mixed in the same atmospheric field.
  There are no restrictions on how many types can be used in the same atmospheric field.

Numeric
^^^^^^^

:class:`~pyarts3.arts.Numeric` data simply means that the atmosphere contains constant data.
Extrapolation rules are not relevant for this data type as it is constant everywhere.
An example of using :class:`~pyarts3.arts.Numeric` as atmospheric field data is given in the following code block.

.. plot::
  :include-source:

  import matplotlib.pyplot as plt
  import numpy as np
  import pyarts3 as pyarts

  atm_field = pyarts.arts.AtmField(toa=100e3)
  atm_field["mag_u"] = 50e-6
  atm_field["mag_v"] = 0
  atm_field["mag_w"] = 3.14

  fig = plt.figure(figsize=(14, 8))
  fig, subs = pyarts.plots.AtmField.plot(atm_field, alts=np.linspace(0, 100e3), fig=fig, keys=["mag_u", "mag_v", "mag_w"])
  subs.flatten()[0].set_title("Magnetic profile u-component")
  subs.flatten()[1].set_title("Magnetic profile v-component")
  subs.flatten()[2].set_title("Magnetic profile w-component")
  subs.flatten()[0].set_ylabel("Altitude [m]")
  [sub.set_xlabel("Field strength [T]") for sub in subs.flatten()]

GeodeticField3
^^^^^^^^^^^^^^

If the atmospheric data is of the type :class:`~pyarts3.arts.GeodeticField3`,
the data is defined on a grid of altitude, geodetic latitude, and longitude.
It interpolates linearly between the grid points when extracting point-wise data.
For sake of this linear interpolation, longitude is treated as a cyclic coordinate between [-180, 180) - please ensure your grid is defined accordingly.
This data type fully respects the rules of extrapolation outside its grid.
An example of using :class:`~pyarts3.arts.GeodeticField3` as atmospheric field data is given in the following code block.

.. plot::
  :include-source:

  import matplotlib.pyplot as plt
  import numpy as np
  import pyarts3 as pyarts

  atm_field = pyarts.arts.AtmField(toa=100e3)
  atm_field["t"] = pyarts.arts.GeodeticField3.fromxml("planets/Earth/afgl/tropical/t.xml")
  atm_field["O2"] = pyarts.arts.GeodeticField3.fromxml("planets/Earth/afgl/tropical/O2.xml")
  atm_field["H2O"] = pyarts.arts.GeodeticField3.fromxml("planets/Earth/afgl/tropical/H2O.xml")

  fig = plt.figure(figsize=(14, 8))
  fig, subs = pyarts.plots.AtmField.plot(atm_field, alts=np.linspace(0, 100e3), fig=fig, keys=["t", "O2", "H2O"])
  subs.flatten()[0].set_title("Temperature profile")
  subs.flatten()[1].set_title("O$_2$ VMR profile")
  subs.flatten()[2].set_title("H$_2$O VMR profile")
  subs.flatten()[0].set_ylabel("Altitude [m]")
  subs.flatten()[0].set_xlabel("Temperature [K]")
  subs.flatten()[1].set_xlabel("O$_2$ VMR [-]")
  subs.flatten()[2].set_xlabel("H$_2$O VMR [-]")
  subs.flatten()[2].set_xscale("log")

.. tip::

  It is possible to use any number of 1-long grids in a :class:`~pyarts3.arts.GeodeticField3` meant for use as a :class:`~pyarts3.arts.AtmData`.
  The 1-long grids will by default apply the "nearest" interpolation rule for those grids, potentially reducing the atmospheric data
  to a 1D profile if only the altitude is given, or even a constant if all three grids are 1-long.

.. note::

  If the :class:`~pyarts3.arts.GeodeticField3` does not cover the full range of the atmosphere, the extrapolation rules will be used to
  extrapolate it.  By default, these rules are set to not allow any extrapolation.  This can be changed by setting the
  extrapolation settings as needed.  See headers `Extrapolation rules`_ and `Atmospheric field data`_ for more information.

.. warning::

  Even though the longitude grid is cyclic, only longitude values [-540, 540) are allowed when interpolating
  the field.  This is because we need the interpolation to be very fast and this is only possible for single
  cycles of the longitude.  Most algorithm will produce values [-360, 360] for the longitude, so this should
  in practice not be a problem for normal use-cases.  Please still ensure that the grid is defined properly
  or the interpolation routines will fail.

Geodetic3Operator
^^^^^^^^^^^^^^^^^

This operator (:class:`~pyarts3.arts.Geodetic3Operator`) represents that the atmospheric property is purely
a function of altitude, geodetic latitude, and longitude.  It is called with all the points at once:
it takes one vector of each coordinate, one element per point, and returns a vector of the values, one per point.
Extrapolation rules are not relevant for this data type as it is a function.
An example of using :class:`~pyarts3.arts.Geodetic3Operator` as atmospheric field data is given in the following code block.

.. plot::
  :include-source:

  import matplotlib.pyplot as plt
  import numpy as np
  import pyarts3 as pyarts

  h = pyarts.arts.GeodeticField3.fromxml("planets/Earth/afgl/tropical/p.xml").grids[0]
  p = pyarts.arts.GeodeticField3.fromxml("planets/Earth/afgl/tropical/p.xml").data.flatten()

  def h2p(alt, *args):
      return np.interp(alt, h, p)

  atm_field = pyarts.arts.AtmField(toa=100e3)
  atm_field["O3"] = lambda alt, lat, lon: np.where((25e3 < alt) & (alt < 45e3), 6e-6, 0.0)
  atm_field["p"] = h2p

  fig = plt.figure(figsize=(14, 8))
  fig, subs = pyarts.plots.AtmField.plot(atm_field, alts=np.linspace(0, 100e3), fig=fig, keys=["O3",'p'])
  subs.flatten()[0].set_title("Ozone profile using lambda-expression")
  subs.flatten()[0].legend().remove()
  subs.flatten()[1].set_title("Pressure profile using python function")
  subs.flatten()[0].set_ylabel("Altitude [m]")
  subs.flatten()[0].set_xlabel("O$_3$ VMR [-]")
  subs.flatten()[1].set_xlabel("Pressure [Pa]")
  subs.flatten()[1].set_xscale("log")

.. tip::

  Any kind of python function-like object can be used as
  a :class:`~pyarts3.arts.Geodetic3Operator`.  It must take three vectors, of the altitudes, latitudes and
  longitudes of the points, and return a vector of the values, one per point, as numpy functions do.
  If you want to pass in a custom class all you need is to define ``__call__(self, alt, lat, lon)`` for it.
  A function of the coordinates of a single point, which takes three floats and returns another float,
  is called at each point by :func:`~pyarts3.arts.Geodetic3Operator.from_ternary`.

.. note::

  Some workspace methods populate parts of the atmospheric field with :class:`~pyarts3.arts.Geodetic3Operator` objects.
  One example is :func:`~pyarts3.workspace.Workspace.atm_fieldIGRF`.
  These functions are generally faster than manually created :class:`~pyarts3.arts.Geodetic3Operator` in python.
  They have 3 advantages: 1) C++ is faster than python, 2) there is no python wrapper overhead for the function call,
  and 3) we can know if these methods are safe for parallel execution, so we do not need to engage the python GIL.

The spectral atmospheric field
******************************

Some properties depend on frequency as well as position.  They are held in a field of their own,
:class:`~pyarts3.arts.AtmSpectralField`, of which the workspace has :attr:`~pyarts3.workspace.Workspace.atm_spectral_field`.
It maps names, :class:`~pyarts3.arts.AtmSpectralPropertyTag`, to :class:`~pyarts3.arts.AtmSpectralData`.
The names are free-form; the methods and models that use a property name it.
The scattering species, for example, take their spectral properties from it, see :doc:`user.scattering_species`.

A property is one of these data types:

- :class:`~pyarts3.arts.Numeric`: the same at all frequencies and positions.
- :class:`~pyarts3.arts.SpectralGeodeticField4`: data on grids of frequency [Hz], altitude, geodetic latitude, and longitude, in that order.
  It is interpolated linearly in all dimensions, or, with ``log_interpolation``, its logarithm is.
  Outside a grid, the extrapolation of that side of that dimension applies
  (``frq_upp``, ``frq_low``, ``alt_upp``, ``alt_low``, ``lat_upp``, ``lat_low``, ``lon_upp`` and ``lon_low``); by default it is an error, except for grids of a single value, which are used as they are.
- :class:`~pyarts3.arts.SpectralGeodetic3Operator`: a function of frequency, altitude, geodetic latitude, and longitude,
  called with one vector of each for all points at once.

Called with a frequency grid and a position, ``atm_spectral_field(freq_grid, alt, lat, lon)`` gives a :class:`~pyarts3.arts.AtmSpectralPoint`:
every property as a vector on the frequency grid.  Methods evaluate the field like this at each position they use,
on the frequencies they compute.

.. code-block:: python

  import numpy as np
  import pyarts3 as pyarts

  atm_spectral_field = pyarts.arts.AtmSpectralField()
  atm_spectral_field["ice g"] = 0.5
  atm_spectral_field["ice extinction"] = pyarts.arts.SpectralGeodeticField4(
      data=np.full((2, 3, 1, 1), 1e-4),
      grid_names=["frequency", "altitude", "latitude", "longitude"],
      grids=[[89e9, 183e9], [0.0, 5e3, 10e3], [0.0], [0.0]],
  )
  atm_spectral_point = atm_spectral_field([89e9, 183e9], 2e3, 0.0, 0.0)
  atm_spectral_point["ice extinction"]  # [1e-4, 1e-4]

Properties of the spectral field can be retrieved, see :doc:`user.oem`.
