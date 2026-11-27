r"""
TABS system - simple setup
==========================

.. topic:: Analysis of a thermally activated slab setup.

   * use :class:`~thrmfem.SolidBodyThermal`,
     :class:`~thrmfem.SolidBodyHeatFlux`,
     :class:`~thrmfem.SolidBodySurfaceRadiation` and
     :class:`~thrmfem.SolidBodySurfaceConvection`

   * calculate detailed convection transfer coefficient using
     :class:`~thrmfem.FreeConvection`

   * evaluate the surface heat flux at top and bottom boundaries
     with a job :class:`~felupe.Plugin`

   * view top/bottom surface heat flux, convective and radiative transfer
     coefficients and the temperature field


This example describes a thermally activated concrete slab using a simplified
model and geometry. The model is two-dimensional. The system is set up with two
:class:`solids <thrmfem.SolidBodyThermal>`. The temperature boundary
conditions include the floor temperature, the ceiling temperature and the room
air temperatures, each with a :math:`\pm \Delta\theta` K sinusoidal variation
around its average value with a period of 24 h.

The heat injection via the pipe layer is constant at 231 W/m2 and directly
injected at the internal concrete surfaces (no pipe material is modelled).

Surface heat transfer at the top and bottom surfaces is modelled separately for
convection and radiation.
"""
import matplotlib.pyplot as plt
import numpy as np

import felupe as fem
import thrmfem as thf

# %%
# Set up materials and geometry
# -----------------------------
#
# Material properties are defined as lists for (reinforced) concrete and insulation.
# This includes mass density, specific heat capacity and thermal conductivity.
density = [2100, 20]  # kg/m^3
specific_heat = [1000, 1450]  # J/(kg K)
thermal_conductivity = [2.1, 0.035]  # W/(m K)

# %%
# One mesh per material is set up. If a material consists of multiple areas, these
# are collected in a :class:`mesh container <felupe.MeshContainer>` and are
# merged into one mesh per material. These meshes per material are then added
# to a mesh container for the construction.
concrete_1a = fem.Rectangle(a=(0.0, 0.0), b=(0.18, 0.22), n=(19, 23))  # left / right
concrete_1b = fem.Rectangle(a=(0.0, 0.0), b=(0.02, 0.10), n=(3, 11))  # pipe bottom / top
concrete_1 = fem.MeshContainer(
    [
        concrete_1a.translate(0.02, axis=0),  # left
        concrete_1b.translate(0.20, axis=0),  # pipe 1, bottom
        concrete_1b.translate(0.20, axis=0).translate(0.12, axis=1),  # pipe1, top
    ],
    merge=True,
    decimals=6,
).stack()

concrete = fem.MeshContainer(
    [
        concrete_1,  # left
        concrete_1.translate(0.2, axis=0),  #
        concrete_1.translate(0.4, axis=0),  #
        concrete_1.translate(0.6, axis=0),  #
        concrete_1a.translate(0.82, axis=0),  # right
    ],
    merge=True,
    decimals=6,
).stack()

insulation_1 = fem.Rectangle(a=(0.0, 0.0), b=(0.02, 0.22), n=(3, 23))  # left / right
insulation = fem.MeshContainer(
    [
        insulation_1,
        insulation_1.translate(1.0, axis=0),
    ],
    merge=True,
    decimals=6,
).stack()

container = fem.MeshContainer([concrete, insulation], merge=True, decimals=6)

container.plot(
    colors=["lightgrey", "sepia"],
    labels=["Concrete", "Insulation"],
    show_edges=False,
).show()

# %%
# A top-level temperature field is defined on the whole construction with an
# initial temperature value of 20 °C, and separate fields are defined for each
# material. Thermal solid bodies are created for each material.
regions = [fem.RegionQuad(m) for m in container]
fields = [fem.Field(r, dim=1).as_container() for r in regions]
mesh = container.stack()
region = fem.RegionQuad(mesh)
temperature = fem.Field(region, dim=1, values=20.0)  # initial temperature 20 °C
field = fem.FieldContainer([temperature])

materials = []
for mfield, rho, cp, k in zip(fields, density, specific_heat, thermal_conductivity):
    materials.append(
        thf.SolidBodyThermal(
            field=mfield,
            mass_density=rho,
            specific_heat_capacity=cp,
            thermal_conductivity=k,
        )
    )

# %%
# The surface heat transfer is defined for the side, top and bottom surfaces.
side_region1 = fem.RegionQuadBoundary(mesh, mask=mesh.x == mesh.x.min())
side_temperature1 = fem.Field(side_region1, dim=1)
side_field1 = fem.FieldContainer([side_temperature1])

side_region2 = fem.RegionQuadBoundary(mesh, mask=mesh.x == mesh.x.max())
side_temperature2 = fem.Field(side_region2, dim=1)
side_field2 = fem.FieldContainer([side_temperature2])

bottom_region = fem.RegionQuadBoundary(mesh, mask=mesh.y == mesh.y.min())
bottom_temperature = fem.Field(bottom_region, dim=1)
bottom_field = fem.FieldContainer([bottom_temperature])

top_region = fem.RegionQuadBoundary(mesh, mask=mesh.y == mesh.y.max())
top_temperature = fem.Field(top_region, dim=1)
top_field = fem.FieldContainer([top_temperature])

# For the sides, combined transfer coefficients are used.
side1_heat_transfer = thf.SolidBodySurfaceHeatTransfer(
    field=side_field1,
    coefficient=7.69,  # W/(m^2 K)
    temperature=20.0,  # °C
)
side2_heat_transfer = thf.SolidBodySurfaceHeatTransfer(
    field=side_field2,
    coefficient=7.69,  # W/(m^2 K)
    temperature=20.0,  # °C
)

# %%
# For the top and bottom surfaces, the detailed calculation approaches defined
# in :class:`~thrmfem.SolidBodySurfaceConvection` and
# :class:`~thrmfem.SolidBodySurfaceRadiation` are used for convection
# and radiation, respectively. For convection, the convection coefficient
# function defined in :class:`~thrmfem.FreeConvection` is used.
hc_top = np.vectorize(thf.FreeConvection(5, 5, 'top').hc_fun)
hc_bottom = np.vectorize(thf.FreeConvection(5, 5, 'bottom').hc_fun)

top_convection = thf.SolidBodySurfaceConvection(
    field=top_field,
    convection_coefficient=hc_top,  # W/(m^2 K)
    temperature=20.0,  # °C
)
bottom_convection = thf.SolidBodySurfaceConvection(
    field=bottom_field,
    convection_coefficient=hc_bottom,  # W/(m^2 K)
    temperature=20.0,  # °C
)

top_radiation = thf.SolidBodySurfaceRadiation(
    field=top_field,
    emissivity=0.9,
    temperature=20.0,  # °C
)

bottom_radiation = thf.SolidBodySurfaceRadiation(
    field=bottom_field,
    emissivity=0.9,
    temperature=20.0,  # °C
)

# %%
# Define heat flux on pipe walls (negative value injects heat into the slab).
center_points = np.asarray([[0.21, 0.11], [0.41, 0.11], [0.61, 0.11], [0.81, 0.11]])

pipe_region = []
pipe_field = []
pipe_flux = []
for idx, p in enumerate(center_points):
    # Inelegant, but seems to work:
    mask = np.isclose(mesh.points[:, None, :], p[:], rtol=0.05, atol=0.0101).all(axis=2).any(axis=1)
    pipe_region.append(fem.RegionQuadBoundary(mesh, mask=mask))
    pipe_field.append(fem.FieldContainer([fem.Field(pipe_region[idx], dim=1)]))
    pipe_flux.append(thf.SolidBodyHeatFlux(
        field=pipe_field[idx],
        heat_flux=-231.25,  # W / m^2, 74/(4*4*0.02)
    ))

# %%
# Set up solver
# -------------
#
# Data Collection Plugin
# ..............................
#
# In felupe 12.1.2+, the callback mechanism was replaced with a Plugin system.
# A custom plugin class records the mean surface heat flux at the top and bottom
# boundaries, the top and bottom convection coefficients as well as the top and
# bottom radiation coefficients after each completed time step.
# The mean surface heat flux is calculated by the
# :meth:`~thrmfem.SolidBodyThermal.heat_flux_boundary` method of the
# thermal solid body, which returns the integrated surface heat flux for a given
# boundary region and time step.
#
# The plugin stores collected data in a dictionary accessible via the
# :meth:`results` property after job evaluation.
try:
    from felupe.mechanics import Plugin
except ImportError:
    from felupe.plugins import Plugin


class ThermalDataCollectorPlugin(Plugin):
    """A custom plugin to collect thermal data during job evaluation.
    
    This plugin collects heat flux and convection/radiation coefficients
    after each completed substep (time step).
    """

    def __init__(self, materials, top_region, bottom_region, pipe_region,
                 top_convection, bottom_convection, top_radiation, bottom_radiation):
        """Initialize the data collector plugin.
        
        Parameters
        ----------
        materials : list
            List of thermal materials (SolidBodyThermal objects)
        top_region : Region
            Top boundary region for heat flux calculation
        bottom_region : Region
            Bottom boundary region for heat flux calculation
        pipe_region : list of Region
            List of pipe regions for heat flux calculation
        top_convection : SolidBodySurfaceConvection
            Top convection model
        bottom_convection : SolidBodySurfaceConvection
            Bottom convection model
        top_radiation : SolidBodySurfaceRadiation
            Top radiation model
        bottom_radiation : SolidBodySurfaceRadiation
            Bottom radiation model
        """
        self.materials = materials
        self.top_region = top_region
        self.bottom_region = bottom_region
        self.pipe_region = pipe_region
        self.top_convection = top_convection
        self.bottom_convection = bottom_convection
        self.top_radiation = top_radiation
        self.bottom_radiation = bottom_radiation

        # Initialize data storage
        self._data = {
            "top": [],
            "bottom": [],
            "hc_top.W.m-2.K-1": [],
            "hr_top.W.m-2.K-1": [],
            "hc_bottom.W.m-2.K-1": [],
            "hr_bottom.W.m-2.K-1": [],
            "pipes": []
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
        heat_flux = self.materials[0].heat_flux_boundary
        self._data["top"].append(heat_flux(region=self.top_region))
        self._data["bottom"].append(heat_flux(region=self.bottom_region))

        self._data["hc_top.W.m-2.K-1"].append(
            self.top_convection.results.convection_coefficient.mean())
        self._data["hr_top.W.m-2.K-1"].append(
            self.top_radiation.results.radiation_coefficient.mean())

        self._data["hc_bottom.W.m-2.K-1"].append(
            self.bottom_convection.results.convection_coefficient.mean())
        self._data["hr_bottom.W.m-2.K-1"].append(
            self.bottom_radiation.results.radiation_coefficient.mean())

        pflux = 0
        for p_ in self.pipe_region:
            pflux += heat_flux(region=p_)
        self._data["pipes"].append(pflux)

    @property
    def results(self):
        """Return the collected thermal data."""
        return self._data

# %%
# Time stepping
# .............
N_DAYS = 2
time_steps = fem.math.linsteps([0, N_DAYS * 24 * 3600],
                               num=int(N_DAYS * 24 * 3600 / 720))[1:]

t_air = 20 + 2 * np.sin(2 * np.pi * time_steps / 86400)
t_ceil = 20 + 0.5 * np.sin(2 * np.pi * time_steps / 86400)
t_floor = 18 + 0.5 * np.sin(2 * np.pi * time_steps / 86400)

pipe_heat_flux = np.concatenate(
    (fem.math.linsteps([-231.25, -231.25], num=int(len(time_steps)/2)-1),
    fem.math.linsteps([231.25, 231.25], num=int(len(time_steps)/2)-1))
)


# %%
# The time step item is created with the thermal solid bodies. It must be located
# as the first item in the step to properly update the time step in the materials.
# The side, top and bottom heat transfer item values as well as the pipe flux
# values are defined in the ramp, which specifies how their values change over
# time. Finally, a job is created with the step and a custom plugin to collect
# thermal data, and evaluated with the top-level temperature field. A result file
# is created for visualization in Paraview, and the temperature field is saved as
# point-data in the result file.
model_list = [*materials, side1_heat_transfer, side2_heat_transfer,
              top_convection, bottom_convection, top_radiation, bottom_radiation]

time = fem.thermal.TimeStep(model_list)
ramp = {
    time: time_steps,
    side1_heat_transfer: t_air,
    side2_heat_transfer: t_air,
    top_convection: t_air,
    bottom_convection: t_air,
    top_radiation: t_ceil,
    bottom_radiation: t_floor,
    pipe_flux[0]: pipe_heat_flux,
    pipe_flux[1]: pipe_heat_flux,
    pipe_flux[2]: pipe_heat_flux,
    pipe_flux[3]: pipe_heat_flux,
}
step = fem.Step(
    items=[time] + model_list + pipe_flux,
    ramp=ramp,
)

# Create data collector plugin
data_collector = ThermalDataCollectorPlugin(
    materials=materials,
    top_region=top_region,
    bottom_region=bottom_region,
    pipe_region=pipe_region,
    top_convection=top_convection,
    bottom_convection=bottom_convection,
    top_radiation=top_radiation,
    bottom_radiation=bottom_radiation,
)

job = fem.Job(steps=[step], plugins=[data_collector]).evaluate(
    x0=field,
    filename="ex06_result.xdmf",  # create a result file for Paraview
    point_data={"Temperature": lambda field, substep: temperature.values},
    point_data_default=False,
    cell_data_default=False,
)

# Access collected thermal data
tstep_data = data_collector.results

# %%
# View surface heat flux
# ----------------------
#
# Top and bottom surface heat flux values are plotted over time.
#
# .. note::
#
#    The heat flux is **positive** when **heat leaves the construction** (here,
#    on both top and bottom surfaces in 'heating mode', and **negative** when
#    **heat enters the construction** (here, on both the top and bottom
#    surfaces in 'cooling mode'.
fig, ax = plt.subplots()
ax.plot(time_steps / 3600, tstep_data["top"], color="C3", label="top")
ax.plot(time_steps / 3600, tstep_data["bottom"], color="C0", label="bottom")

tmin, tmax = ax.get_xlim()
ax.plot([tmin, tmax], np.zeros(2), "black", lw=0.5)

text_kwargs = dict(transform=ax.transAxes, ha="center", va="center")
ax.text(0.5, 0.97, "heat leaves construction", **text_kwargs)
ax.text(0.5, 0.03, "heat enters construction", **text_kwargs)

ax.legend()
ax.set(xlim=(tmin, tmax), xlabel="time in h", ylabel=r"surface heat flux in W/m$^2$")

# %%
# View surface heat transfer coefficients
# ---------------------------------------
#
# Top and bottom convection and radiation surface heat transfer coefficients
# and pipe heat flux are plotted over time.
fig, ax = plt.subplots()
fig.subplots_adjust(right=0.75)

twin1 = ax.twinx()
twin2 = ax.twinx()

ax.set_xlabel("Time (s)")
ax.set_ylabel("Convection coefficient in W/(m$^2$ K)")
twin1.set_ylabel("Temperature in °C")
twin2.set_ylabel("Pipe heat flux in W/m$^2$")

time_steps_h = time_steps / 3600

p1 = ax.plot(time_steps_h, tstep_data["hc_top.W.m-2.K-1"],
                label="hc_top", color='lightblue')
p2 = ax.plot(time_steps_h, tstep_data["hc_bottom.W.m-2.K-1"],
                label="hc_bottom", color='darkblue')
p3 = twin1.plot(time_steps_h, tstep_data["hr_top.W.m-2.K-1"],
                 label="hr_top", color='blue')
p4 = twin1.plot(time_steps_h, tstep_data["hr_bottom.W.m-2.K-1"],
                 label="hr_bottom", color='red')
p5 = twin2.plot(time_steps_h, tstep_data["pipes"],
                 label="pipe_flux", color='magenta')

ax.legend(handles=p1+p2+p3+p4+p5, labelcolor="linecolor")

twin2.spines['right'].set_position(('outward', 45))

# %%
# View temperature field
# ----------------------
#
# A view on the temperature field at the end of the simulation period visualizes
# the temperature distribution.
field.plot("Field", scalar_bar_vertical=True).show()
