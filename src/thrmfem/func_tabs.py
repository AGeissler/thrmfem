# -*- coding: utf-8 -*-
"""
This file is part of thrmFEM.

thrmFEM is free software: you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

thrmFEM is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with thrmFEM.  If not, see <http://www.gnu.org/licenses/>.
"""
from dataclasses import dataclass
import felupe as fem
import numpy as np

import matplotlib.pyplot as plt

@dataclass
class TheSlab:
    r""" A dataclass for the basic data of a thermally activated slab.
    
    Parameters
    ----------
    l_xyz: list
        List with slab dimensions in (m).
    origin: list
        List with origin coordinates x, y, z in (m).
    n_pipes: int
        Number of pipes embedded in slab.
    first_pipe_x: float
        x coordinate of first pipe center point in (m).
    pipe_relative_z: float
        relative z coordinate of pipe layer
    pipe_distance: float
        distance between pipe center points in (m).

    """
    l_xyz: list[float, float, float]  # [lx, ly, lz]
    origin: list[float, float, float] # [x0, y0, z0]
    n_pipes: int
    first_pipe_x: float
    pipe_relative_z: float
    pipe_distance: float

    def pipe_center_points(self):
        r"""Calculate pipe center points ((currently including a mapping
        to x-y!)).

        Returns
        -------
        list of tuples
            Center point coordinates (x,z->y) for all pipes in slab.
        """
        p_centers = []
        for p in range(self.n_pipes):
            p_centers.append(
                (round(self.origin[0] + self.first_pipe_x +\
                       p*self.pipe_distance, 6),
                       round(self.l_xyz[2]*self.pipe_relative_z, 6)
                )
            )
        return p_centers


def circ_coord(radius, facets, center=(0,0), hemispheres=2):
    r"""
    A coordinate generator for faceted circular FEM objects in two dimensions.

    :param radius: Radius of circle.
    :type kind: float
    :param facets: Number of facets to use for circle or circle section.
    :type facets: float
    :param center: Cartesian coordinates of circle center.
    :type center: tuple
    :type hemispheres: integer
    :param hemispheres: Number of hemispheres for which to generate coordinates.
    :return: The coordinates of facet points.
    :rtype: ndarray

    Notes
    -----
    This function ...

    """
    n_add = 0
    if hemispheres < 2:
        n_add = 1
    phi = np.linspace(1, 0, facets + n_add) * hemispheres * np.pi
    x_ = [round(center[0]+radius * np.cos(t), 6) for t in phi]
    y_ = [round(center[1]+radius * np.sin(t), 6) for t in phi]
    return np.vstack([x_, y_]).T


# Create mesh with pipe(s).
# Slab size, pipe locations.
slabdim = [1.0, 1.0, 0.22]
xmin, ymin, zmin = 0., 0., 0.
origin = [xmin, ymin, zmin]

the_slab = TheSlab(slabdim, origin, n_pipes=4, first_pipe_x=0.2,
                   pipe_relative_z=0.5, pipe_distance=0.2)

p_centers = the_slab.pipe_center_points()

# Pipe internal radius r_i and wall thickness d, external radius re(d).
ri = 0.01  # m
d = 0.003  # m
re = round(ri + d, 6)

# Base mesh data.
pipe_near_field = round(2*(2*re), 6)  # size of 'near field' mesh
n_pipe_wall=6  # mesh points for pipe wall thickness
n_points = 6  # mesh points per pipe_near_field length

# Create list of pipe near field meshs.
near_fields = []
for p in range(the_slab.n_pipes):
    # Create quarter circle in concrete for pipe p.
    top=np.vstack([np.linspace(p_centers[p][0],
                               p_centers[p][0] + pipe_near_field,
                               n_points),
                   np.linspace(p_centers[p][1] + pipe_near_field,
                               p_centers[p][1] + pipe_near_field,
                               n_points)]).T
    right=np.vstack([np.linspace(p_centers[p][0] + pipe_near_field,
                                 p_centers[p][0] + pipe_near_field,
                                 n_points),
                     np.linspace(p_centers[p][1] + pipe_near_field,
                                 p_centers[p][1],
                                 n_points)]).T

    # Put top and right lines together, drop duplicate 'corner point'
    # coordinates.
    angle = np.concatenate((top[:-1],right))

    # Set number of pipe points and facets for quarter of circumference.
    n_points_quarter = len(angle)
    n_facets_quarter = n_points_quarter -1

    base_line = fem.mesh.Line(n=n_points_quarter)
    top_line=base_line.copy(angle)

    # Create coordinates for quarter circle.
    quarter_circle=circ_coord(re, n_facets_quarter,
                              p_centers[p], hemispheres=0.5)

    bottom_line=base_line.copy(quarter_circle)
    face = bottom_line.fill_between(top_line, n=11)

    # Create half hole mesh by mirroring top quarter along x-axis.
    #
    # y ^  (here, y is used for 'area spread')
    #   |
    #   ------
    #   |    |
    #   ⊃---------->
    #   |    |     x
    #   ------
    half_hole = fem.mesh.concatenate(
        [face,
         face.mirror(normal=[0, 1, 0],
                     centerpoint=[p_centers[p][0], p_centers[p][1], 0])]
    ).merge_duplicate_points()

    # Create full hole mesh by mirroring right-side half-hole along y-axis.
    full_hole = fem.mesh.concatenate(
        [half_hole,
         half_hole.mirror(normal=[-1,0,0],
                          centerpoint=[p_centers[p][0], p_centers[p][1], 0])]
    ).merge_duplicate_points()

    near_fields.append(full_hole)

# Create remaining (concrete) mesh fields.
# z ^
#   |
#   ----------------------------
#   |                          |  upper mesh field
#
#   |     o    o    o    o     |  left fill, n_pipes - 1 fillers, right fill
#
#   |                          |  lower mesh field
#   --------------------------------> x
#
n_points = len(angle)  # reset number of grid points
fillers = []

# Create filler mesh fields, store x0 for each field.
x0_list = []
x0_list.append(xmin)
x0_list.append(round(p_centers[0][0] - pipe_near_field, 6))
fillers.append(
    fem.mesh.Rectangle(
        a=(xmin, p_centers[0][1] - pipe_near_field),
        b=(p_centers[0][0] - pipe_near_field, p_centers[0][1] + pipe_near_field),
        n=(n_points, n_points)))

for mf in range(the_slab.n_pipes-1):
    x0 = round(p_centers[mf][0] + pipe_near_field, 6)
    x0_list.append(x0)
    x1 = round(p_centers[mf+1][0] - pipe_near_field, 6)
    x0_list.append(x1)
    fillers.append(
        fem.mesh.Rectangle(
            a=(x0, p_centers[0][1] - pipe_near_field),
            b=(x1, p_centers[0][1] + pipe_near_field),
            n=(n_points, n_points)
        )
    )

fillers.append(
    fem.mesh.Rectangle(
        a=(round(p_centers[the_slab.n_pipes-1][0] + pipe_near_field, 6),
                 p_centers[0][1] - pipe_near_field),
        b=(xmin + slabdim[0], p_centers[0][1] + pipe_near_field),
        n=(n_points, n_points)))

x0_list.append(round(p_centers[the_slab.n_pipes-1][0] + pipe_near_field, 6))
x0_list.append(xmin+slabdim[0])

# Now create lower and upper mesh fields.
for i in range(len(x0_list) - 1):
    fillers.append(
        fem.mesh.Rectangle(
            a=(x0_list[i], zmin),
            b=(x0_list[i+1], p_centers[0][1] - pipe_near_field),
            n=(n_points, n_points)))
    # Upper mesh field.
    fillers.append(
        fem.mesh.Rectangle(
            a=(x0_list[i], p_centers[0][1] + pipe_near_field),
            b=(x0_list[i+1], zmin + slabdim[2]),
            n=(n_points, n_points)))

# Combine all concrete meshes.
concrete_mesh = fem.mesh.concatenate(fillers + near_fields).\
    merge_duplicate_points()

# N pipes.
pipes_ri = []  # needed for masking RegionQuadBoundary()
pipes = []

n_points_full_circle = 4*n_points_quarter - 3 # correct for beginning/end points!

base_line = fem.mesh.Line(n=n_points_full_circle)
for cntr in p_centers:
    pipes_ri.append(circ_coord(ri, n_points_full_circle, cntr))
    p_ri = base_line.copy(points=circ_coord(ri, n_points_full_circle, cntr))
    p_re = base_line.copy(points=circ_coord(re, n_points_full_circle, cntr))

    pipes.append(p_ri.fill_between(p_re, n=n_pipe_wall))


# %%
# Set up one mesh per material. If a material consists of multiple areas, the
# separate rectangles are collected in a :class:`mesh container
# <felupe.MeshContainer>` and are merged into one mesh per material. These
# meshes per material are then added to a mesh container for the construction.
pipe_container = fem.MeshContainer(
    pipes,
    merge=True,
).stack()

concrete_container = fem.MeshContainer(
    fillers + near_fields,
    merge=True,
).stack()

container = fem.MeshContainer([pipe_container, concrete_container], merge=True)

# container.plot(
#     colors=["sepia", "lightgrey"],
#     labels=["Pipes", "Concrete"],
#     show_edges=False,
# ).show()


# %%
# Define material properties as lists for plasterboard, insulation and wood. This
# includes mass density, specific heat capacity and thermal conductivity.
density = [700, 2100]  # kg/m^3
specific_heat = [1000, 1000]  # J/(kg K)
thermal_conductivity = [0.3, 2.1]  # W/(m K)


# %%
# A top-level temperature field is defined on the whole construction with an
# initial temperature value of 20 °C, and separate fields are defined for each
# material. Thermal solid bodies are created for each material.
regions = [fem.RegionQuad(m) for m in container]
fields = [fem.Field(r, dim=1).as_container() for r in regions]

# top level temperature field
mesh = container.stack()
region = fem.RegionQuad(mesh)
temperature = fem.Field(region, dim=1, values=20.0)  # initial temperature 20 °C
field = fem.FieldContainer([temperature])

materials = []
for mfield, rho, cp, k in zip(fields, density, specific_heat, thermal_conductivity):
    materials.append(
        fem.thermal.SolidBodyThermal(
            field=mfield,
            mass_density=rho,
            specific_heat_capacity=cp,
            thermal_conductivity=k,
        )
    )


# %%
# The surface heat transfer coefficients and ambient temperatures are defined
# for the top and bottom surfaces.
bottom_region = fem.RegionQuadBoundary(mesh, mask=mesh.y == mesh.y.min())
bottom_temperature = fem.Field(bottom_region, dim=1)
bottom_field = fem.FieldContainer([bottom_temperature])

top_region = fem.RegionQuadBoundary(mesh, mask=mesh.y == mesh.y.max())
top_temperature = fem.Field(top_region, dim=1)
top_field = fem.FieldContainer([top_temperature])

bottom_heat_transfer = fem.thermal.SolidBodySurfaceHeatTransfer(
    field=bottom_field,
    coefficient=5.0,  # W/(m^2 K)
    temperature=20.0,  # °C
)
top_heat_transfer = fem.thermal.SolidBodySurfaceHeatTransfer(
    field=top_field,
    coefficient=7.69,  # W/(m^2 K)
    temperature=20.0,  # °C
)


# %%
# The heat flux injected to the pipes is defined for all four pipes. Overall
# embedded pipe length is $p_{len}$ (m), total injected heat is $q_p$ (W).
#
# $\qquad p_{in}\,=\,\frac{q_p}{p_{len}\,\pi\,2\,r_i}
#
# mask: ndarray or None, optional
#        A boolean array to select a specific set of points (default is None).
# Mask should be the ri points of each pipe ...
# type(pipes_ri[0])
# Out[11]: numpy.ndarray
pipe_region = []
pipe_field = []
pipe_flux = []
for idx, p in enumerate(pipes_ri):
    mask = (mesh.points[:, None, :] == p[None, :, :]).all(axis=2).any(axis=1)
    pipe_region.append(fem.RegionQuadBoundary(mesh, mask=mask))
    pipe_field.append(fem.FieldContainer([fem.Field(pipe_region[idx], dim=1)]))
    pipe_flux.append(fem.thermal.SolidBodyHeatFlux(
        field=pipe_field[idx],
        heat_flux=294.6,  # W / m^2, 74/(4*3.14*2*ri)
    ))


# %%
# A callback-function records the mean surface heat flux at the internal and
# external boundaries after each completed time step. The mean surface heat
# flux is calculated by the
# :meth:`~felupe.thermal.SolidBodyThermal.heat_flux_boundary` method of the
# thermal solid body, which returns the integrated surface heat flux for a
# given boundary region and time step. The mean surface heat flux is stored in
# the ``flux_data`` dictionary, which is passed to the callback function as
# an argument.
def callback(stepnumber, substepnumber, substep, flux_data):
    """Save mean surface heat flux at internal and external boundaries."""

    heat_flux = materials[0].heat_flux_boundary
    flux_data["top"].append(heat_flux(region=top_region))
    flux_data["bottom"].append(heat_flux(region=bottom_region))
    pflux = 0
    for p in pipe_region:
        pflux += heat_flux(region=p)
    flux_data["pipes"].append(pflux)

n_days = 1
n_timesteps = int(n_days * 24 * 3600 / 720)

time_steps = fem.math.linsteps([0, n_days * 24 * 3600], num=n_timesteps)[1:]

# %%
# The time step item is created with the thermal solid bodies. It must be
# located as the first item in the step to properly update the time step in the
# materials. The internal and external heat transfer item values are defined
# in the ramp, which specifies how their values change over time. Finally, a
# job is created with the step and the callback function, and evaluated with
# the top-level temperature field. A result file is created for visualization
# in Paraview, and the temperature field is saved as point-data in the result
# file.
time = fem.thermal.TimeStep(
    [*materials, top_heat_transfer, bottom_heat_transfer] + pipe_flux
)

t_int = fem.math.linsteps([21, 21], num=n_timesteps)
t_ext = fem.math.linsteps([21, 21], num=n_timesteps)

ramp = {
    time: time_steps,
    top_heat_transfer: t_int,
    bottom_heat_transfer: t_ext,
}
step = fem.Step(
    items=[time, *materials, top_heat_transfer, bottom_heat_transfer] + pipe_flux,
    ramp=ramp,
)

flux_data = {"top": [], "bottom": [], "pipes": []}

job = fem.Job(steps=[step], callback=callback, flux_data=flux_data).evaluate(
    x0=field,
    filename="result.xdmf",  # create a result file for Paraview
    point_data={"Temperature": lambda field, substep: temperature.values},
    point_data_default=False,
    cell_data_default=False,
)


# %%
# Internal and external surface heat flux values are plotted over time.
fig, ax = plt.subplots()
ax.plot(time_steps / 3600, flux_data["top"], color="C3", label="top")
ax.plot(time_steps / 3600, flux_data["bottom"], color="C0", label="bottom")
ax.plot(time_steps / 3600, flux_data["pipes"], color="C1", label="pipes")

tmin, tmax = ax.get_xlim()
ax.plot([tmin, tmax], np.zeros(2), "black", lw=0.5)

text_kwargs = dict(transform=ax.transAxes, ha="center", va="center")
ax.text(0.5, 0.97, "heat goes here", **text_kwargs)
ax.text(0.5, 0.03, "heat goes there", **text_kwargs)

ax.legend()
ax.set(xlim=(tmin, tmax),
       xlabel="time in h",
       ylabel=r"surface heat flux in W/m$^2$")


# %%
# A view on the temperature field at the end of the simulation period
# visualizes the temperature distribution.
view = mesh.view(point_data={"Field": temperature.values})
view.plot("Field", scalar_bar_vertical=True).show()

