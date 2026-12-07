"""
Build a microwave sensor from scratch with a SensorBuilder.

A channel is a frequency response, made of one or more pass bands, and a
polarization response.  Notice that the vertically and horizontally polarized
channels at 31.4 GHz differ because the flat surface reflects them differently.
"""

import pyarts3 as pa

sensors = pa.arts.sensors

ws = pa.Workspace()
pa.data.download()

# %% Cheap absorption, a tropical atmosphere, and a flat dielectric surface
ws.abs_speciesSet(species=["O2-PWR98", "H2O-PWR98"])
ws.ReadCatalogData()
ws.spectral_propmat_agendaAuto()
ws.surf_fieldPlanet(option="Earth")
ws.surf_field["t"] = 300.0
ws.surf_field["scalar refractive index"] = 2.0
ws.atm_fieldRead(toa=100e3, basename="planets/Earth/afgl/tropical/", missing_is_zero=1)
ws.spectral_rad_surface_agendaSet(option="SurfaceReflectance")
ws.spectral_surf_refl_agendaSet(option="FlatRealFresnel")
ws.ray_path_observer_agendaSetGeometric()
ws.spectral_rad_transform_operatorSet(option="Tb")

# %% The channels: one pass band each at 23.8 and 31.4 GHz, two pass bands at 183.31 +- 7 GHz
water = sensors.BoxChannel(23.6e9, 24.0e9, 5)
window_v = sensors.BoxChannel(31.3e9, 31.5e9, 3)
window_v.polarization = "Iv"
window_h = sensors.BoxChannel(31.3e9, 31.5e9, 3)
window_h.polarization = "Ih"
lower = sensors.BoxChannel(175.31e9, 177.31e9, 5)
upper = sensors.BoxChannel(189.31e9, 191.31e9, 5)
sideband = sensors.Channel([*lower.response, *upper.response])

# %% The instrument, with a pencil beam, placed 817 km up and looking 50 degrees off nadir
builder = pa.arts.SensorBuilder([water, window_v, window_h, sideband], sensors.PencilBeamAntenna())
ws.measurement_sensorsInit()
ws.measurement_sensorsAddSensorBuilder(pos=[[817e3, 0, 0]], los=[[130, 0]], sensor_builder=builder)

# %% Simulate the channels
ws.measurement_vecFromSensor()
for name, tb in zip(["23.8 GHz", "31.4 GHz V", "31.4 GHz H", "183.31+-7 GHz"], ws.measurement_vec):
    print(f"{name:>14}: {tb:.2f} K")
