import copy
from pathlib import Path

import numpy as np
import pyarts3.arts as cxx


x = cxx.Size(7)
assert isinstance(x, cxx.Size)
assert int(x) == 7
assert float(x) == 7.0
assert bool(x)
assert bool(cxx.Size(0)) is False
assert x.value.shape == ()
assert int(x.value) == 7
assert x.value == np.uint64(7)
assert (x + cxx.Size(2)) == 9
assert (x * 2) == 14
assert (2 + x) == 9
assert (x - cxx.Size(2)) == 5
assert x == cxx.Size(7)
assert x != cxx.Size(8)

y = cxx.Size(x)
assert int(y) == 7
assert int(copy.copy(x)) == 7
assert int(copy.deepcopy(x)) == 7
assert int(cxx.Size()) == 0

z = cxx.Size(3)
z.value = cxx.Size(5)
assert isinstance(z.value, np.ndarray)
assert int(z.value) == 5

xml_file = "size-type.xml"
try:
    z.savexml(xml_file)
    assert int(cxx.Size.fromxml(xml_file)) == 5
finally:
    Path(xml_file).unlink(missing_ok=True)
