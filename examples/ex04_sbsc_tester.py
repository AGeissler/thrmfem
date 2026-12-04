# SPDX-FileCopyrightText: 2026 Achim Geissler <achim.geissler@acatalepsy.ch>
#
# SPDX-License-Identifier: GPL-3.0-or-later

r"""
Detailed Surface Convection
===========================

.. topic:: Slab with detailed surface convection on top.

   * use :class:`~felupe.Rectangle` and :class:`~felupe.RegionQuad` for mesh and
     :class:`~felupe.RegionQuadBoundary` for boundary region definition

   * use :class:`~thrmfem.thermal_base.SolidBodyThermal` and
     :class:`~thrmfem.thermal_base.SolidBodySurfaceConvection`

   * calculate detailed convection transfer coefficient using
     :class:`~thrmfem.FreeConvection`

   * evaluate the convective surface heat flux at the top boundary
     with a job-specific :class:`~thrmfem.func_base.ThermalDataCollectorPlugin`

   * view top surface heat flux, convective transfer coefficient and the
     temperature field


This example describes a concrete slab using a simplified model and geometry.
The model is two-dimensional. The system is set up with a
:class:`solid <thrmfem.thermal_base.SolidBodyThermal>`. The temperature boundary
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
# :class:`~thrmfem.FreeConvection`).
convection_function = thf.SolidBodySurfaceConvection(
    field=field_convection,
    convection_coefficient=hc_fun,  # W/(m^2 K)
    temperature=20.0,  # °C
)

# %%
# Define data collection plugin for time-step logging
# ---------------------------------------------------
#
# The package's :class:`~thrmfem.ThermalDataCollectorPlugin` records named
# measurements after each completed time step. The callables below use the
# current FElupe substep to access the ramp and the solved surface values.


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

def surface_temperature():
    return convection_function.field.extract(grad=False)[0][0][0].mean()


data_collector = thf.ThermalDataCollectorPlugin(measurements={
    "tstep.s": lambda context, state: ramp[time][state.substepnumber],
    "tamb.degC": lambda context, state: ramp[convection_function][state.substepnumber],
    "ts_top.degC": lambda context, state: surface_temperature(),
    "hc_top.W.m-2.K-1": lambda context, state:
        convection_function.results.convection_coefficient.mean(),
    "qc_top.W.m-2": lambda context, state:
        solid.heat_flux_boundary(region=region_convection),
    "hc_fun_top.W.m-2.K-1": lambda context, state:
        hc_fun(surface_temperature(), ramp[convection_function][state.substepnumber]).mean(),
})

job = fem.Job(steps=[step], plugins=[data_collector]).evaluate(
    verbose=False
)

tstep_data = data_collector.results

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
