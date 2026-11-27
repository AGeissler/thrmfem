r"""
Detailed Surface Convection
===========================

.. topic:: Slab with detailed surface convection on top.

   * use :class:`~felupe.thermal.SolidBodyThermal` and
     :class:`~felupe.thermal.SolidBodySurfaceConvection`

   * calculate detailed convection transfer coefficient using
     :class:`~felupe.constitution.heat_transfer.FreeConvection`

   * evaluate the convective surface heat flux at the top boundary
     with a job :class:`~felupe.Plugin`

   * view top surface heat flux, convective transfer coefficient and the
     temperature field


This example describes a concrete slab using a simplified model and geometry.
The model is two-dimensional. The system is set up with a
:class:`solid <felupe.thermal.SolidBodyThermal>`. The temperature boundary
condition is the room air temperature which is ramped from 15 °C to 25 °C during
the simulation.

Surface heat transfer at the top is modelled with a detailed approach for
convection.
"""
import matplotlib.pyplot as plt
import numpy as np

import felupe as fem
import thrmfem as thf

hc_fun = np.vectorize(thf.FreeConvection(5, 5, 'top').hc_fun)

# %%
# Set up slab mesh
# ----------------
#
# The slab is defined as a simple rectangle. A top-level temperature field is
# defined on the whole construction with an initial temperature value of 30 °C.
mesh = fem.Rectangle(b=(1.0, 0.25), n=(11, 11))  # rectangle w/ 10x10 cells
region = fem.RegionQuad(mesh)
temperature = fem.Field(region, dim=1, values=30.0)
field = fem.FieldContainer([temperature])

region_convection = fem.RegionQuadBoundary(mesh, mask=mesh.y == mesh.y.max())
temperature_convection = fem.Field(region_convection, dim=1)
field_convection = fem.FieldContainer([temperature_convection])

# %%
# Define slab as thermal body
# ---------------------------
#
# The slab is set up as :class:`SolidBodyThermal <felupe.thermal.SolidBodyThermal>`
# and materialized with values for lightweight concrete. The simulation time-step
# is set to 12 min.
solid = thf.SolidBodyThermal(
    field=field,
    mass_density=1400.0,  # kg / m^3
    specific_heat_capacity=1000.0,  # J / (kg K)
    time_step=720.0,  # s
    thermal_conductivity=1.0,  # W / (m K)
)

# %%
# Set boundary conditions
# -----------------------
#
# The bottom face of the slab is set to the constant temperature value of 30 °C.
boundaries = fem.BoundaryDict(
    bottom=fem.Boundary(temperature, fy=0, value=30.0),
)

# %%
# The top face of the slab is set up with a detailed convection model (see
# :class:`~felupe.constitution.heat_transfer.FreeConvection`).
convection_function = thf.SolidBodySurfaceConvection(
    field=field_convection,
    convection_coefficient=hc_fun,  # W/(m^2 K)
    temperature=20.0,  # °C
)

# %%
# Define data collection for time-step logging
# ------------------------------------------
#
# A data collector records the mean surface heat flux at the top boundary and
# the top convection coefficient and surface temperature after each completed
# time step. The mean surface heat flux is calculated by the
# :meth:`~felupe.thermal.SolidBodyThermal.heat_flux_boundary` method of the
# thermal solid body, which returns the integrated surface heat flux for a given
# boundary region and time step.
#
# The data collection works with both modern Plugin system (felupe 12.0+) and
# older callback mechanism (felupe 10.x).

# Try to import Plugin for newer felupe versions
Plugin = None
try:
    from felupe.mechanics import Plugin
except ImportError:
    try:
        from felupe.plugins import Plugin
    except ImportError:
        pass  # Plugin not available in this felupe version


if Plugin is not None:
    # Use Plugin system for felupe 12.0+
    class TimeStepDataCollectorPlugin(Plugin):
        """A plugin to collect time-step data during job evaluation."""

        def __init__(self, solid, region_convection, convection_function, ramp):
            """Initialize the data collector plugin.
            
            Parameters
            ----------
            solid : SolidBodyThermal
                The thermal solid body
            region_convection : Region
                The convection boundary region
            convection_function : SolidBodySurfaceConvection
                The convection model
            ramp : dict
                The ramp dictionary for accessing time values
            """
            self.solid = solid
            self.region_convection = region_convection
            self.convection_function = convection_function
            self.ramp = ramp
            
            self._data = {
                "tstep.s": [],
                "tamb.degC": [],
                "ts_top.degC": [],
                "hc_top.W.m-2.K-1": [],
                "qc_top.W.m-2": [],
                "hc_fun_top.W.m-2.K-1": [],
            }

        def after_substep(self, context, state):
            """Called after each completed substep (time step).
            
            Parameters
            ----------
            context : felupe.Context
                The context object containing current state information
            state : felupe.SubstepState
                The state of the current substep
            """
            tamb = list(self.ramp.values())[1][state.substepnumber]
            ts = list(self.convection_function.field.extract(grad=False)[0])[0][0:1][0].mean()
            heat_flux = self.solid.heat_flux_boundary
            qc = heat_flux(region=self.region_convection)
            
            self._data["tstep.s"].append(list(self.ramp.values())[0][state.substepnumber])
            self._data["qc_top.W.m-2"].append(qc)
            self._data["tamb.degC"].append(tamb)
            self._data["ts_top.degC"].append(ts)
            self._data["hc_top.W.m-2.K-1"].append(
                self.convection_function.results.convection_coefficient.mean())
            self._data["hc_fun_top.W.m-2.K-1"].append(hc_fun(ts, tamb).mean())

        @property
        def results(self):
            """Return the collected time step data."""
            return self._data
else:
    # Use callback for older felupe versions (10.x)
    def callback(stepnumber, substepnumber, substep, tstep_data):
        """Save time step data at top (convective) boundary.
        """
        tamb = list(ramp.values())[1][substepnumber]
        ts = list(convection_function.field.extract(grad=False)[0])[0][0:1][0].mean()
        heat_flux = solid.heat_flux_boundary
        qc = heat_flux(region=region_convection)
        tstep_data["tstep.s"].append(list(ramp.values())[0][substepnumber])
        tstep_data["qc_top.W.m-2"].append(qc)
        tstep_data["tamb.degC"].append(tamb)
        tstep_data["ts_top.degC"].append(ts)
        tstep_data["hc_top.W.m-2.K-1"].append(
            convection_function.results.convection_coefficient.mean())
        tstep_data["hc_fun_top.W.m-2.K-1"].append(hc_fun(ts, tamb).mean())


# %%
# Final set-up and run
# --------------------
n_steps = 20
time = thf.TimeStep([solid, convection_function])
table = fem.math.linsteps([0, 1], num=n_steps)
air_temperature = fem.math.linsteps([15, 25], num=n_steps)

ramp = {
    time: 18000 * table,  # five hours
    convection_function: air_temperature,
}

step = fem.Step(
    items=[time, solid, convection_function], ramp=ramp, boundaries=boundaries
)

# Use Plugin if available (felupe 12.0+), otherwise fall back to callback
if Plugin is not None:
    data_collector = TimeStepDataCollectorPlugin(
        solid, region_convection, convection_function, ramp
    )
    job = fem.Job(steps=[step], plugins=[data_collector]).evaluate(
        verbose=False
    )
    tstep_data = data_collector.results
else:
    tstep_data = {
        "tstep.s": [], "tamb.degC": [], "ts_top.degC": [],
        "hc_top.W.m-2.K-1": [], "qc_top.W.m-2": [],
        "hc_fun_top.W.m-2.K-1": []
    }
    job = fem.Job(steps=[step], callback=callback, tstep_data=tstep_data).evaluate(
        verbose=False
    )

# %%
# View results
# ------------
# 
# Final temperature distribution
# ..............................
#
# Temperature distribution at the end of the simulation.
mesh.view(
    point_data={"Temperature in °C": temperature.values}
).plot("Temperature in °C").show()

# %%
# Detailed top surface results
# ............................
#
# Plot top convection surface heat transfer coefficient, surface and air temperatures
# and surface heat flux over time.
fig, ax = plt.subplots()
fig.subplots_adjust(right=0.75)

twin1 = ax.twinx()
twin2 = ax.twinx()

ax.set_xlabel("Time (s)")
ax.set_ylabel("Convection coefficient (W/(m2 K))")
twin1.set_ylabel("Temperature (°C)")
twin2.set_ylabel("Heat flux (W/m2)")

p1 = ax.plot(tstep_data["tstep.s"], tstep_data["hc_top.W.m-2.K-1"],
                label="hc", color='lightblue')
p2 = ax.plot(tstep_data["tstep.s"], tstep_data["hc_fun_top.W.m-2.K-1"],
                label="hc_fun(ts_top - t_amb)", color='darkblue')
p3 = twin1.plot(tstep_data["tstep.s"], tstep_data["tamb.degC"],
                 label="t_amb", color='blue')
p4 = twin1.plot(tstep_data["tstep.s"], tstep_data["ts_top.degC"],
                 label="ts_top", color='red')
p5 = twin2.plot(tstep_data["tstep.s"], tstep_data["qc_top.W.m-2"],
                 label="qc_top", color='magenta')

ax.legend(handles=p1+p2+p3+p4+p5, labelcolor="linecolor")

twin2.spines['right'].set_position(('outward', 45))

plt.show()
