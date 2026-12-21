"""atm_fieldKeepSpeciesIsotopologues removes only isotopologue ratios that no calculation uses

A field starts with the ratio of every isotopologue that ARTS knows of.  Keeping only those of its species must leave
unchanged what uses the ratios: the lines, here of O2 near 118.75 GHz, through the radiance of a nadir observer and its
Jacobian, and the mean mass of the atmosphere, through the hydrostatic pressure.  N2 has no lines here, but its volume
mixing ratio makes its isotopologues part of the mean mass.

The lines look their ratios up, so the radiances and Jacobians are the same to the bit.  The mean mass of a species is
a sum over its ratios, in an order that depends on how many ratios a point holds, so the pressures agree to rounding.
"""

import numpy as np
import pyarts3 as pyarts

ws = pyarts.Workspace()
ws.freq_grid = np.linspace(-2e6, 2e6, 101) + 118750348044.712
ws.abs_speciesSet(species=["O2-66"])
ws.ReadCatalogData()
ws.abs_bandsSelectFrequencyByLine(fmin=118e9, fmax=119e9)
ws.WignerInit()
ws.spectral_propmat_agendaAuto()
ws.surf_fieldPlanet(option="Earth")
ws.surf_field[pyarts.arts.SurfaceKey("t")] = 295.0
ws.gravity_opCentralMass(mass=5.972168e24)
ws.ray_path_obs_agendaSetGeometric()
ws.atm_fieldRead(toa=100e3, basename="planets/Earth/afgl/tropical/", missing_is_zero=1)
ws.atm_field[pyarts.arts.SpeciesEnum("N2")] = 0.78

ws.measurement_sensors = []
ws.jac_targetsInit()
ws.jac_targetsAddTemperature()
ws.jac_targetsAddSpeciesVMR(species="O2")
ws.jac_targetsFinalize()

ALTITUDES = np.linspace(0.0, 100e3, 101)


def ratios(field):
    return len(field.keys(core=False, specs=False, isots=True, nlte=False, ssprops=False))


def outcomes(field):
    """The radiance of a nadir observer, its Jacobian, and the hydrostatic pressure from the mean mass, of field"""
    ws.atm_field = field  # The workspace gets a copy, so field stays as it is
    ws.spectral_rad_obs_agendaExecute(obs_pos=[600e3, 0.0, 0.0], obs_los=[180.0, 0.0])
    radiance = np.array(ws.spectral_rad)
    jacobian = np.array(ws.spectral_rad_jac)
    ws.atm_fieldHydrostaticPressure(alt_grid=ALTITUDES, p0=101325.0)
    pressure = np.array([ws.atm_field["p"](z, 0.0, 0.0) for z in ALTITUDES])
    return radiance, jacobian, pressure


full = ws.atm_field
ws.atm_field = full  # The workspace gets a copy, so full stays as it is
ws.atm_fieldKeepSpeciesIsotopologues()
kept = ws.atm_field

print(f"Isotopologue ratios: {ratios(full)} in the field, {ratios(kept)} kept")
assert ratios(kept) < ratios(full), "The field must have had ratios of isotopologues of other species"

radiance, jacobian, pressure = outcomes(full)
kept_radiance, kept_jacobian, kept_pressure = outcomes(kept)
assert np.array_equal(kept_radiance, radiance), "The lines must not change"
assert np.array_equal(kept_jacobian, jacobian), "The Jacobian of the lines must not change"
np.testing.assert_allclose(kept_pressure, pressure, rtol=1e-12, atol=0, err_msg="The mean mass must not change")
