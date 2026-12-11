import numpy as np
import pyarts3 as pyarts

"""
Operators are functions that ARTS calls for you.  ARTS provides many of
them, but you can also give your own Python function in their place.

Every operator returns its values.  Your function is given its
arguments and must return the values computed from them.

A *Geodetic3Operator* is called with one list per coordinate: the
altitudes, latitudes, and longitudes of all the points.  Your function
must return one value per point.  Numpy arithmetic on the lists does
this naturally:
"""


def temperature(alt, lat, lon):
    return 288.0 - 0.0065 * np.asarray(alt)


op = pyarts.arts.Geodetic3Operator(temperature)

"""
The operator can be called with numbers or arrays of coordinates, which
are broadcast against each other.  It returns the values in their shape:
"""
print(op(1000.0, 0.0, 0.0))
print(op([0.0, 1000.0, 2000.0], 0.0, 0.0))
assert np.allclose(op([0.0, 1000.0, 2000.0], 0.0, 0.0), [288.0, 281.5, 275.0])

"""
If your function is easier to write for a single point, it can be made
an operator with ``from_ternary``.  It is then called once per point,
which is much slower than a function of the lists:
"""
op_point = pyarts.arts.Geodetic3Operator.from_ternary(
    lambda alt, lat, lon: 288.0 - 0.0065 * alt
)
assert np.allclose(op_point([0.0, 1000.0], 0.0, 0.0), op([0.0, 1000.0], 0.0, 0.0))

"""
Fields accept such functions directly as their data:
"""
atm_field = pyarts.arts.AtmField(toa=100e3)
atm_field["t"] = temperature
print(atm_field(1000.0, 0.0, 0.0).temperature)

"""
The arguments are your own copies of the coordinates.  Changing them
changes nothing in ARTS, so a function that changes its arguments in
place, and returns nothing, does not work.  ARTS tells you so:
"""


def wrong(alt, lat, lon):
    alt *= 0.0065  # Only changes your own copy of the altitudes


try:
    pyarts.arts.Geodetic3Operator(wrong)([0.0, 1000.0], 0.0, 0.0)
except RuntimeError as e:
    print(e)
else:
    raise AssertionError("A function that returns nothing must not work")
