r"""
TABS system
===========

.. topic:: Set up and simulate a concrete-embedded-pipes system (TABS).

   * use :class:`~thrmfem.func_slab.PipeLayer` and :class:`~thrmfem.func_slab.SlabData`
     as basis for setting up a thermally activated slab construction

   * use :class:`~thrmfem.func_slab.SlabMeshContainer` and :class:`~thrmfem.func_slab.SlabFemModel`
     to create the mesh and build the model

   * set up a 'solver' using native `FElupe` methods

This example describes ...

"""
import numpy as np
import matplotlib.pyplot as plt

import felupe as fem
import thrmfem as thf

# %%
# Define base components
# ----------------------
#
# Set base parameters for pipe layer and slab using the corresponding bespoke data
# classes.
pipe_layer = thf.PipeLayer(
    ri=0.01,
    re=0.013,
    n_pipes=4,
    first_pipe_x=0.2,
    pipe_relative_z=0.5,
    pipe_distance=0.2,
    n_pipe_wall=4
)

the_slab = thf.SlabData(
    [1.0, 1.0, 0.22],  # l_xyz
    [0., 0., 0.],  # x0, y0, z0
    pipe_layer=pipe_layer
)


# %%
# Create slab model
# -----------------
#
# Set up slab mesh using the bespoke class :class:`~thrmfem.func_slab.SlabMeshContainer`,
# define material properties and build FEM model using :class:`~thrmfem.func_slab.SlabFemModel`.
N_POINTS = 6  # mesh points per pipe_near_field_size

the_slab_mesh = thf.SlabMeshContainer(the_slab, N_POINTS)

material_data = {
    'density': [700, 2100],  # kg/m^3
    'specific_heat': [1000, 1000],  # J/(kg K)
    'thermal_conductivity': [0.3, 2.1]  # W/(m K)
}

the_model = thf.SlabFemModel(the_slab_mesh, material_data)

# Set the top level initial temperature.
the_model.set_tinit(20.0)

# Set surface heat transfer coefficients (top, bottom).
the_model.set_surface_coefficients(7.69, 5.0)


# %%
# Set up solver
# -------------
#
# Time stepping
# .............
#
# Set up necessary parameters for time-stepping of transient simulation.
N_DAYS = 1
N_TIMESTEPS = int(N_DAYS * 24 * 3600 / 720)

time_steps = fem.math.linsteps([0, N_DAYS * 24 * 3600], num=N_TIMESTEPS)[1:]


# %%
# TimeStep
# ........
#
# The time step item is created with the thermal solid bodies. It must be located as the
# first item in the step to properly update the time step in the materials. The internal
# and external heat transfer item values are defined in the ramp, which specifies how
# their values change over time. Finally, a job is created with the step and the
# callback function, and evaluated with the top-level temperature field. A result file
# is created for visualization in Paraview, and the temperature field is saved as
# point-data in the result file.
object_list = [*the_model.thermal.materials, the_model.boundaries.top_heat_transfer,
               the_model.boundaries.bottom_heat_transfer] + the_model.pipes.pipe_flux

time = thf.TimeStep(object_list)

# %%
# Temperatures and pipe flux
# ..........................
t_int = fem.math.linsteps([21, 21], num=N_TIMESTEPS)[1:]
t_ext = fem.math.linsteps([21, 21], num=N_TIMESTEPS)[1:]

# Set the desired pipe heat flux per pipe area (W/m2), negative values indicate heat
# injection into the slab (extraction from fluid).
the_model.set_flux_value(-294.6)  # 74/(4*3.14*2*ri)

# %%
# Ramp, step and job setup
# ........................
ramp = {
    time: time_steps,
    the_model.boundaries.top_heat_transfer: t_int,
    the_model.boundaries.bottom_heat_transfer: t_ext,
}

step = fem.Step(
    items=object_list,
    ramp=ramp,
)

ts_data = {"top": [], "bottom": [], "pipes": []}

# Use Plugin if available (felupe 12.1.2+), otherwise fall back to callback
try:
    from thrmfem.func_tabs import SlabFemModelDataCollectorPlugin
    
    if SlabFemModelDataCollectorPlugin is not None:
        # Use Plugin system (preferred)
        data_collector = SlabFemModelDataCollectorPlugin(the_model)
        job = fem.Job(steps=[step], plugins=[data_collector]).evaluate(
            x0=the_model.thermal.field,
            filename="ex07_result.xdmf",  # create a result file for Paraview
            point_data={"Temperature": lambda field, substep: the_model.thermal.temperature.values},
            point_data_default=False,
            cell_data_default=False,
            verbose=0,
        )
        ts_data = data_collector.results
    else:
        raise ImportError("Plugin not available")
except (ImportError, AttributeError):
    # Fall back to old callback mechanism for older felupe versions
    job = fem.Job(steps=[step], callback=the_model.callback, flux_data=ts_data).evaluate(
        x0=the_model.thermal.field,
        filename="ex07_result.xdmf",  # create a result file for Paraview
        point_data={"Temperature": lambda field, substep: the_model.thermal.temperature.values},
        point_data_default=False,
        cell_data_default=False,
        verbose=0,
    )


# %%
# View surface heat flux
# ----------------------
#
# Plot internal and external surface heat flux values over time.
fig, ax = plt.subplots()
fig.subplots_adjust(right=0.85)

twin1 = ax.twinx()

tmin, tmax = ax.get_xlim()

ax.set(xlim=(tmin, tmax),
       xlabel="time in h",
       ylabel=r"slab surface heat flux in W/m$^2$")

twin1.set_ylabel(r"pipe surface heat flux in W/m$^2$")

ax.plot([tmin, tmax], np.zeros(2), "black", lw=0.5)

p1 = ax.plot(time_steps / 3600, ts_data["top"], color="C3", label="top")
p2 = ax.plot(time_steps / 3600, ts_data["bottom"], color="C0", label="bottom")
p3 = twin1.plot(time_steps / 3600, ts_data["pipes"], color="C1", label="pipes")

text_kwargs = {"transform": ax.transAxes, "ha": "center", "va": "center"}
ax.text(0.5, 0.97, "q > 0: heat heat leaves construction", **text_kwargs)
ax.text(0.5, 0.03, "q < 0: heat is injected into construction", **text_kwargs)

ax.legend(handles=p1+p2+p3, labelcolor="linecolor")

plt.show()


# %%
# View temperature field
# ----------------------
#
# A view on the temperature field at the end of the simulation period
# visualizes the temperature distribution.
view = the_model.mesh.view(point_data={"Field": the_model.thermal.temperature.values})
view.plot("Field", scalar_bar_vertical=True).show()
