"""
Clear-sky heating rates from the net flux profile.

Heating follows from the pressure derivative of the net upward flux, for
solar and thermal radiation.  Notice the thermal cooling of the troposphere
and the solar heating by ozone that grows with altitude in the stratosphere.
"""

import os

import matplotlib.pyplot as plt
import numpy as np
import pyarts3 as pa
from pyarts3.recipe import heating_rates

pa.data.download()

# %% Fluxes for the tropical atmosphere with an overhead sun
fop = pa.recipe.AtmosphericFlux(
    species=["H2O-161", "O2-66", "N2-44", "CO2-626", "O3-XFIT"],
    remove_lines_percentile={"H2O": 70},
)
solar, thermal, altitude = fop()
pressure = np.asarray(fop.get_atmosphere()["p"])

# %% Heating rates with constant heat capacity of dry air and constant gravity
cp, g = 1004.0, 9.81
day = 86400.0
solar_heating = day * heating_rates.from_flux(solar.up - solar.down, pressure, cp, g)
thermal_heating = day * heating_rates.from_flux(thermal.up - thermal.down, pressure, cp, g)

# %% Plot
plt.plot(solar_heating, altitude / 1e3, label="Solar")
plt.plot(thermal_heating, altitude / 1e3, label="Thermal")
plt.plot(solar_heating + thermal_heating, altitude / 1e3, "k--", label="Net")
plt.xlabel("Heating rate [K/day]")
plt.ylabel("Altitude [km]")
plt.legend()

if "ARTS_HEADLESS" not in os.environ:
    plt.show()
