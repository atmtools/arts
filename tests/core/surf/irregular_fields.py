import os
import tempfile

import numpy as np
import pyarts3 as pa
from scipy.spatial import ConvexHull

# Irregular (lat, lon) data in all six fields, against an independent reference:
# linear in the triangles of the spherical Delaunay triangulation of the positions,
# from Qhull's convex hull of their unit vectors, and linear in frequency and altitude
latlons = np.array([[1.0, 1.0], [50.0, 50.0], [1.0, 5.0], [30.0, 1.0]])
alts = np.array([0.0, 1000.0, 3000.0])
freqs = np.array([1e9, 2e9, 4e9])

rng = np.random.default_rng(42)
values = {
    1: 1.0 + rng.random(len(latlons)),
    2: 1.0 + rng.random((len(alts), len(latlons))),
}


def unit(lat, lon):
    lat, lon = np.deg2rad(lat), np.deg2rad(lon)
    return np.stack([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)], axis=-1)


units = unit(latlons[:, 0], latlons[:, 1])
hull = ConvexHull(units)
# The faces with the centre on their inner side are the triangles; the others face it, below the positions
triangles = [s for s, eq in zip(hull.simplices, hull.equations) if eq[3] < 0]


def idw(lat, lon):
    """The weights of the corners of the triangle at (lat, lon): of the point where the line from the centre
    through it crosses the triangle's plane"""
    q = unit(lat, lon)
    for corners in triangles:
        w = np.linalg.solve(units[corners].T, q)
        if np.all(w >= -1e-12):
            out = np.zeros(len(latlons))
            out[corners] = w / w.sum()
            return out
    raise AssertionError(f"({lat}, {lon}) is outside the triangles")


def linear(grid, x):
    i = min(max(np.searchsorted(grid, x) - 1, 0), len(grid) - 2)
    t = (x - grid[i]) / (grid[i + 1] - grid[i])
    w = np.zeros(len(grid))
    w[i], w[i + 1] = 1 - t, t
    return w


def reference(data, lin_ws, pos, log):
    w = idw(*pos)
    for lw in reversed(lin_ws):
        w = np.multiply.outer(lw, w)
    x = np.log(data) if log else data
    v = np.sum(w * x)
    return np.exp(v) if log else v


def dense(pairs, size):
    out = np.zeros(size)
    for i, w in pairs:
        out[i] += w
    return out


grid = pa.arts.IrregularSphericalGrid(latlons.tolist())
pos = (20.0, 10.0)


def make(kind, data):
    if kind == "surf":
        return pa.arts.SurfaceData(pa.arts.IrregularSphericalData2(data=data, grids=(grid,)))
    if kind == "surf_spectral":
        return pa.arts.SurfaceSpectralData(
            pa.arts.IrregularSpectralSphericalData2(data=data, grids=(freqs, grid))
        )
    if kind in ("atm", "subsurf"):
        cls = pa.arts.AtmData if kind == "atm" else pa.arts.SubsurfaceData
        return cls(pa.arts.IrregularSphericalData3(data=data, grids=(alts, grid)))
    cls = pa.arts.AtmSpectralData if kind == "atm_spectral" else pa.arts.SubsurfaceSpectralData
    return cls(pa.arts.IrregularSpectralSphericalData3(data=data, grids=(freqs, alts, grid)))


# kind: (data, the linear grids in order, expected data type, has log_interpolation)
cases = {
    "surf": (values[1], [], "IrregularSphericalData2", False),
    "atm": (values[2], [alts], "IrregularSphericalData3", True),
    "subsurf": (values[2], [alts], "IrregularSphericalData3", False),
    "surf_spectral": (
        1.0 + rng.random((len(freqs), len(latlons))),
        [freqs],
        "IrregularSpectralSphericalData2",
        True,
    ),
    "atm_spectral": (
        1.0 + rng.random((len(freqs), len(alts), len(latlons))),
        [freqs, alts],
        "IrregularSpectralSphericalData3",
        True,
    ),
    "subsurf_spectral": (
        1.0 + rng.random((len(freqs), len(alts), len(latlons))),
        [freqs, alts],
        "IrregularSpectralSphericalData3",
        True,
    ),
}

nearest = pa.arts.InterpolationExtrapolation("Nearest")

for kind, (data, lin_grids, data_type, has_log) in cases.items():
    d = make(kind, data)
    assert d.data_type == data_type, (kind, d.data_type)

    # The latitude and longitude extrapolations do not apply, the grid has no edges
    assert d.lat_low == nearest and d.lat_upp == nearest
    assert d.lon_low == nearest and d.lon_upp == nearest

    inner = [0.5 * (g[0] + g[1]) + 0.1 * (g[1] - g[0]) for g in lin_grids]
    lin_ws = [linear(g, x) for g, x in zip(lin_grids, inner)]
    flat = data.flatten()

    for log in [False, True] if has_log else [False]:
        if has_log:
            d.log_interpolation = log

        v = d(*inner, *pos)
        assert np.isclose(v, reference(data, lin_ws, pos, log), rtol=1e-12, atol=0), (kind, log)

        ws = d.ws(*inner, *pos)
        if not log:
            # The weights reproduce the value from the flat data
            assert np.isclose(dense(ws, flat.size) @ flat, v, rtol=1e-12, atol=0), (kind, log)
        else:
            # The weights are the derivatives by the flat data
            dx = 1e-6
            for i in range(flat.size):
                pert = flat.copy()
                pert[i] += dx
                dp = make(kind, pert.reshape(data.shape))
                dp.log_interpolation = True
                fd = (dp(*inner, *pos) - v) / dx
                assert np.isclose(dense(ws, flat.size)[i], fd, rtol=1e-4, atol=1e-10), (kind, i)

        # At a data position only that position contributes
        at = d(*inner, *latlons[2])
        assert np.isclose(at, reference(data, lin_ws, latlons[2], log), rtol=1e-12, atol=0)
        assert all(i % len(latlons) == 2 for i, w in d.ws(*inner, *latlons[2]) if w != 0)

    if has_log:
        d.log_interpolation = False

    # Frequency and altitude extrapolations apply as for gridded data
    names = ["frq" if g is freqs else "alt" for g in lin_grids]
    for k, (name, g) in enumerate(zip(names, lin_grids)):
        outside = list(inner)
        outside[k] = g[-1] + 0.5 * (g[-1] - g[-2])
        edge = list(inner)
        edge[k] = g[-1]

        setattr(d, f"{name}_upp", "None")
        try:
            d(*outside, *pos)
            raise AssertionError(f"{kind}: expected an error above the {name} grid")
        except RuntimeError:
            pass

        setattr(d, f"{name}_upp", "Zero")
        assert d(*outside, *pos) == 0.0
        assert d.ws(*outside, *pos) == []

        setattr(d, f"{name}_upp", "Nearest")
        assert d(*outside, *pos) == d(*edge, *pos)

        setattr(d, f"{name}_upp", "Linear")
        ows = [linear(gg, x) for gg, x in zip(lin_grids, outside)]
        assert np.isclose(d(*outside, *pos), reference(data, ows, pos, False), rtol=1e-12, atol=0)
        ws = d.ws(*outside, *pos)
        assert np.isclose(dense(ws, flat.size) @ flat, d(*outside, *pos), rtol=1e-12, atol=0)

    # The frequency grid gives the same values as each frequency on its own
    if lin_grids and lin_grids[0] is freqs:
        fs = np.array([1.5e9, 2e9, 3e9])
        vals = d(pa.arts.AscendingGrid(fs), *inner[1:], *pos)
        assert all(vals[i] == d(fs[i], *inner[1:], *pos) for i in range(len(fs)))

    # XML round trip
    with tempfile.TemporaryDirectory() as tmp:
        fn = os.path.join(tmp, "data.xml")
        d.savexml(fn)
        r = type(d).fromxml(fn)
        assert r.data_type == data_type
        assert r(*inner, *pos) == d(*inner, *pos)
