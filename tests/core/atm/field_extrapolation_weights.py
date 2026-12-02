import itertools

import numpy as np
import pyarts3 as pa

# The flat weights of the atmosphere, subsurface and surface data are the
# weights of their value, also outside the grids: None throws in both, Zero
# gives no weights, Nearest gives the weights at the edge, and Linear the
# weights of the linear extrapolation.  The weights of log-interpolated data
# are the derivatives of exp(sum w ln x), which also sum with the data to the
# value.

grids = {"alt": [0.0, 1.0, 3.0], "lat": [-10.0, 0.0, 10.0], "lon": [-20.0, 0.0, 20.0]}
vals = 1.0 + np.arange(27.0).reshape(3, 3, 3) ** 1.5


def gf3():
    return pa.arts.GeodeticField3(data=vals, grid_names=["alt", "lat", "lon"], grids=list(grids.values()))


cases = [
    ("atm", pa.arts.AtmData(gf3()), ["alt", "lat", "lon"], vals, True),
    ("subsurf", pa.arts.SubsurfaceData(gf3()), ["alt", "lat", "lon"], vals, False),
    (
        "surf",
        pa.arts.SurfaceData(
            pa.arts.GeodeticField2(data=vals[0], grid_names=["lat", "lon"], grids=[grids["lat"], grids["lon"]])
        ),
        ["lat", "lon"],
        vals[0],
        False,
    ),
]

for kind, d, dims, data, has_log in cases:
    flat = data.flatten()
    inner = [0.7, 3.0, -5.0][-len(dims):]

    # Each dimension outside on either side, and two dimensions outside at once
    outside = [[(k, side)] for k in range(len(dims)) for side in ["low", "upp"]]
    outside.append([(0, "upp"), (1, "low")])

    for log in [False, True] if has_log else [False]:
        if has_log:
            d.log_interpolation = log

        for out in outside:
            for modes in itertools.product(["None", "Zero", "Nearest", "Linear"], repeat=len(out)):
                d.set_extrapolation("Linear")
                pos = list(inner)
                for (k, side), mode in zip(out, modes):
                    grid = grids[dims[k]]
                    setattr(d, f"{dims[k]}_{side}", mode)
                    pos[k] = grid[0] - 2.5 if side == "low" else grid[-1] + 2.5

                if "None" in modes:
                    for f in (d, d.ws):
                        try:
                            f(*pos)
                            raise AssertionError(f"{kind}: expected an error for {out} {modes}")
                        except RuntimeError:
                            pass
                    continue

                v = d(*pos)
                ws = d.ws(*pos)

                if "Zero" in modes:
                    assert v == 0.0 and ws == [], (kind, out, modes, v, ws)
                    continue

                got = sum(w * flat[i] for i, w in ws)
                assert np.isclose(got, v, rtol=1e-12, atol=0), (kind, log, out, modes, v, got)
