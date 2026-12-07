"""
Fixed-size and rtepack types have the XML format of the resizable matpack type of their shape.

A Stokvec is written as a Vector of 4 elements, a Muelmat as a 4 by 4 Matrix, a StokvecVector of n elements as an n by
4 Matrix, and so on.  So pyarts3.xml.load returns the resizable type, from which the type is constructed again, and a
file of the resizable type is read by the type.  The resizable type of another shape is rejected.
"""

import os
import tempfile

import numpy as np
import pyarts3 as pa

A = pa.arts

# The type, the resizable type of its file, and its shape
CASES = [
    ("Vector4", "Vector", (4,)),
    ("Vector7", "Vector", (7,)),
    ("Matrix33", "Matrix", (3, 3)),
    ("Matrix44", "Matrix", (4, 4)),
    ("Stokvec", "Vector", (4,)),
    ("Propmat", "Vector", (7,)),
    ("Muelmat", "Matrix", (4, 4)),
    ("Specmat", "ComplexMatrix", (4, 4)),
    ("CompactPlanarStokvec", "Vector", (2,)),
    ("CompactPlanarPropmat", "Vector", (3,)),
    ("CompactPlanarMuelmat", "Vector", (6,)),
    ("StokvecVector", "Matrix", (3, 4)),
    ("PropmatVector", "Matrix", (3, 7)),
    ("MuelmatVector", "Tensor3", (3, 4, 4)),
    ("SpecmatVector", "ComplexTensor3", (3, 4, 4)),
    ("StokvecMatrix", "Tensor3", (2, 3, 4)),
    ("MuelmatMatrix", "Tensor4", (2, 3, 4, 4)),
]


def values(common, shape):
    x = np.arange(1.0, np.prod(shape) + 1).reshape(shape)
    return x + 0.5j * x if common.startswith("Complex") else x


with tempfile.TemporaryDirectory() as tmp:
    for name, common, shape in CASES:
        cls, common_cls = getattr(A, name), getattr(A, common)
        x = values(common, shape)

        obj = cls(common_cls(x))
        np.testing.assert_array_equal(np.array(obj), x, err_msg=f"{name} from {common}")

        for filetype in ("ascii", "binary"):
            f = os.path.join(tmp, f"{name}.{filetype}.xml")
            obj.savexml(f, type=filetype)

            loaded = pa.xml.load(f)
            assert type(loaded) is common_cls, f"{name} loads as {type(loaded).__name__}, not {common}"
            np.testing.assert_array_equal(np.array(loaded), x, err_msg=f"{name} loaded as {common}")
            np.testing.assert_array_equal(np.array(cls(loaded)), x, err_msg=f"{name} from loaded {common}")
            np.testing.assert_array_equal(np.array(cls.fromxml(f)), x, err_msg=f"{name} read back")

            common_cls(x).savexml(f, type=filetype)
            np.testing.assert_array_equal(np.array(cls.fromxml(f)), x, err_msg=f"{name} read from {common}")

        # The last dimension is one too long
        wrong = common_cls(values(common, shape[:-1] + (shape[-1] + 1,)))
        try:
            cls(wrong)
        except ValueError:
            pass
        else:
            raise AssertionError(f"{name} accepts a {common} of the wrong shape")

        f = os.path.join(tmp, f"{name}.wrong.xml")
        wrong.savexml(f)
        try:
            cls.fromxml(f)
        except RuntimeError:
            pass
        else:
            raise AssertionError(f"{name} reads a {common} of the wrong shape")
