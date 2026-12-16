"""
Save simulation results to file and read them back.

A spectrum is saved as ARTS XML (ASCII and binary), as part of a whole
workspace, and as netCDF, and each file is read back.  Notice that every copy
equals the original.
"""

import numpy as np
import pyarts3 as pa
import xarray as xr

pa.data.download()
ws = pa.Workspace()

# %% A quick downlooking simulation to have something to save
ws.abs_speciesSet(species=["O2-PWR98", "H2O-PWR98"])
ws.ReadCatalogData()
ws.spectral_propmat_agendaAuto()
ws.surf_fieldPlanet(option="Earth")
ws.surf_field["t"] = 295.0
ws.atm_fieldRead(toa=100e3, basename="planets/Earth/afgl/tropical/", missing_is_zero=1)
ws.freq_grid = np.linspace(50e9, 60e9, 11)
ws.spectral_rad_transform_operator = "Tb"
ws.ray_pathGeometricDownlooking(lat=0, lon=0, max_stepsize=1000.0)
ws.spectral_radClearskyEmission()
ws.spectral_radApplyUnitFromSpectralRadiance()

# %% ARTS XML, ASCII and binary (the binary data goes to an extra .bin file)
ws.spectral_rad.savexml("spectral_rad.xml")
ws.spectral_rad.savexml("spectral_rad_binary.xml", "binary")
ascii_copy = pa.arts.StokvecVector.fromxml("spectral_rad.xml")
binary_copy = pa.arts.StokvecVector.fromxml("spectral_rad_binary.xml")

# %% The whole workspace
ws.savexml("workspace.xml")
ws_copy = pa.Workspace.fromxml("workspace.xml")

# %% netCDF via xarray
ds = xr.Dataset({"tb": ("freq", np.asarray(ws.spectral_rad)[:, 0])}, coords={"freq": np.asarray(ws.freq_grid)})
ds.to_netcdf("spectral_rad.nc")
with xr.open_dataset("spectral_rad.nc") as nc_copy:
    nc_values = nc_copy.tb.values.copy()

original = np.asarray(ws.spectral_rad)[:, 0]
ascii_values = np.asarray(ascii_copy)[:, 0]
binary_values = np.asarray(binary_copy)[:, 0]
workspace_values = np.asarray(ws_copy.spectral_rad)[:, 0]

print("Original:  ", original)
print("XML ascii: ", ascii_values)
print("XML binary:", binary_values)
print("Workspace: ", workspace_values)
print("netCDF:    ", nc_values)

np.testing.assert_allclose(ascii_values, original)
np.testing.assert_allclose(binary_values, original)
np.testing.assert_allclose(workspace_values, original)
np.testing.assert_allclose(nc_values, original)
