# -*- coding: utf-8 -*-
# This file is part of thrmFEM.
#
# thrmFEM is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# thrmFEM is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with thrmFEM.  If not, see <http://www.gnu.org/licenses/>.
from dataclasses import dataclass
from typing import Optional
import numpy as np

import felupe as fem

# Try to import Plugin from current felupe
try:
    from felupe.mechanics import Plugin
except ImportError:
    try:
        from felupe.plugins import Plugin
    except ImportError:
        Plugin = None  # Plugin not available in this version

# Local imports
try:
    from .thermal_base import *
except ImportError:  # pragma: no cover - fallback for script-style execution
    from thermal_base import *

PRECISION=8  # Number of digits for all rounding of float values


@dataclass
class PipeLayer:
    r"""
    A dataclass for the data of a pipe layer (in a slab). It is assumed that the slab
    surface is in x,y directions and the slab thickness in z. It is further assumed that
    the pipes extend along the y direction and the pipe grid is along the x direction.

    Parameters
    ----------
    ri: float
        Pipe internal radius in (m).
    re: float
        Pipe external radius in (m).
    n_pipes: int
        Number of pipes embedded in slab.
    first_pipe_x: float
        x coordinate of first pipe center point in (m).
    pipe_relative_z: float
        relative z coordinate of pipe layer in (m).
    pipe_distance: float
        distance between pipe center points in (m).
    n_pipe_wall: int
        Number of mesh points for pipe wall thickness.

    """
    ri: float
    re: float
    n_pipes: int
    first_pipe_x: float
    pipe_relative_z: float
    pipe_distance: float
    n_pipe_wall: int


@dataclass
class SlabData:
    r"""
    A dataclass for the basic data of a three-dimensional slab. If a pipe layer is given
    at instantiation, the slab is assumed to be thermally activated.

    Methods of this class set up a cross-section of the three-dimensional slab using
    x,z coordinates.

    Parameters
    ----------
    l_xyz: list
        List with slab dimensions in (m).
    origin: list
        List with origin coordinates x, y, z in (m).
    pipe_layer: PipeLayer (optional)
        Instance of dataclass PipeLayer.

    """
    l_xyz: list[float, float, float]  # [lx, ly, lz]
    origin: list[float, float, float] # [x0, y0, z0]
    pipe_layer: Optional[PipeLayer] = None
    # reinforcement_layer: Optional[ReinforcementLayer] = None

    def corner_points(self):
        r"""
        Return slab corner points as 2d numpy.array, use x and z values.::

            3 - 4
            |   |
            1 - 2
        """
        x0 = self.origin[0]
        x1 = self.origin[0] + self.l_xyz[0]
        y0 = self.origin[2]
        y1 = self.origin[2] + self.l_xyz[2]

        return np.around(
            np.array([[x0, y0], [x1, y0], [x0, y1], [x1, y1]]),
            decimals=PRECISION)

    # Base mesh data.
    def pipe_near_field_size(self):
        r"""
        Side length of near fields, i.e. side length of 'plate' sections.
        """
        if self.pipe_layer:
            return round(2*(2*self.pipe_layer.re), PRECISION)  # size of 'near field' mesh
        return None

    def pipe_center_points(self):
        r"""
        Calculate pipe center points ((currently including a mapping to x-y!)).

        Returns
        -------
        list of tuples
            Center point coordinates (x,z->y) for all pipes in slab.
        """
        if self.pipe_layer:
            center_points = []
            for p_ in range(self.pipe_layer.n_pipes):
                center_points.append(
                    (round(self.origin[0] + self.pipe_layer.first_pipe_x +\
                           p_*self.pipe_layer.pipe_distance, PRECISION),
                           round(self.l_xyz[2]*self.pipe_layer.pipe_relative_z, PRECISION)
                    )
                )
            return center_points
        return None


class SlabMeshContainer:
    r"""
    A class to set up a mesh container for a optionally hydronic slab model.

    Parameters
    ----------
    slab : :class:`thrmfem.SlabData`
        Basic geometry data for the slab, including an optional hydronic pipe
        layer.
    n_points : int
        Number of points used for pipe near-field edges.

    """
    def __init__(self, slab, n_points):
        self.slab = slab
        self.n_points = n_points

        self.pipes_ri = None
        self.container = self.mesh_container()

        if slab.pipe_layer:
            self.is_hydronic = True
        else:
            self.is_hydronic = False

    def _circle_points(self, radius, facets, center=(0,0), hemispheres=2):
        r"""
        A mesh point coordinate generator for faceted 'circular' FEM objects in two
        dimensions.

        Parameters
        ----------
        radius : float
            Radius of circle.
        facets : float
            Number of facets to use for circle or circle section.
        center : tuple of float
            Cartesian coordinates of circle center.
        hemispheres : integer, default: 2
            Number of hemispheres for which to generate coordinates.

        Returns
        -------
        numpy.array of circle points.

        Notes
        -----
        This function ...
        """
        n_add = 0
        if hemispheres < 2:
            n_add = 1
        phi = np.around(np.linspace(1, 0, facets + n_add) * hemispheres * np.pi,
                        decimals=PRECISION)
        x_ = [round(center[0]+radius * np.cos(t), PRECISION) for t in phi]
        y_ = [round(center[1]+radius * np.sin(t), PRECISION) for t in phi]

        return np.vstack([x_, y_]).T


    def _create_quarter_hole(self, center, n_mesh_points):
        r"""
        Create mesh for quarter circle in plate.

        Parameters
        ----------
        center: list
            2d-Coordinates (x, y) of hole center.
        radius: float
            Desired radius of hole.
        side_length: float
            Desired side length of plate (should be greater than radius).
        n_mesh_points: integer
            Number of mesh points to use for plate edges.

        Returns
        -------
        quarter hole in plate mesh


        Notes
        -----
        A quarter circle is created at the bottom left corner of a block::

            y ^  (here, y is used for 'area spread')
              |
              ------
              |    |
              ⊃---------> x

        """
        x_ = [center[0], center[0] + self.slab.pipe_near_field_size()]
        y_ = [center[1], center[1] + self.slab.pipe_near_field_size()]
        top = np.vstack([np.linspace(x_[0], x_[1], n_mesh_points),
                         np.linspace(y_[1], y_[1], n_mesh_points)]).T
        right = np.vstack([np.linspace(x_[1], x_[1], n_mesh_points),
                           np.linspace(y_[1], y_[0], n_mesh_points)]).T

        # Put top and right lines together, drop duplicate 'corner point'
        # coordinates.
        angle = np.around(np.concatenate((top[:-1],right)), decimals=PRECISION)

        # Set number of pipe points and facets for quarter of circumference.
        n_points_quarter = len(angle)

        line_dummy = fem.mesh.Line(n=n_points_quarter)
        top_line = line_dummy.copy(angle)

        # Create point coordinates for quarter circle and quarter circle line.
        quarter_circle = self._circle_points(
            self.slab.pipe_layer.re,
                                       n_points_quarter - 1,
                                       center,
                                       hemispheres=0.5)
        bottom_line = line_dummy.copy(quarter_circle)

        # Fill between bottom line (quarter circle) and top line (plate corner).
        quarter_hole = bottom_line.fill_between(top_line, n=11)

        return quarter_hole, n_points_quarter

    def _create_pipe_near_fields(self, n_mesh_points=6):
        """
        Create list of pipe near field meshs.

        Parameters
        ----------
        slab: instance of Slab
            Instance of class Slab defining the base parameters of the slab.
        n_mesh_points: integer
            Number of mesh points to use for near field edges.

        Returns
        -------
        list: [mesh, mesh, ...]
            List of slab.n_pipes near field meshs.
        float:
            Number of mesh points to use for full circle.

        """
        centers = self.slab.pipe_center_points()

        near_field_list = []
        for p_ in range(self.slab.pipe_layer.n_pipes):
            quarter_hole, n_points_quarter = self._create_quarter_hole(
                centers[p_], n_mesh_points)

            # Create half hole mesh by mirroring top quarter along x-axis.
            half_hole = fem.mesh.concatenate(
                [quarter_hole,
                 quarter_hole.mirror(normal=[0, 1, 0],
                                     centerpoint=[centers[p_][0],
                                                  centers[p_][1],
                                                  0])
                 ]
            ).merge_duplicate_points(decimals=PRECISION)

            # Create full hole mesh by mirroring right-side half-hole along y-axis.
            full_hole = fem.mesh.concatenate(
                [half_hole,
                 half_hole.mirror(normal=[1,0,0],
                                  centerpoint=[centers[p_][0], centers[p_][1], 0])]
            ).merge_duplicate_points(decimals=PRECISION)

            near_field_list.append(full_hole)

        return near_field_list, 4*n_points_quarter - 3 # correct for beginning/end points!


    def _create_single_pipe_far_fields(self, near_field, n_points_y=None):
        r"""
        Create rectangular mesh areas above and below the 'near_field' of a single
        pipe which fill the space between upper and lower edges of the near field
        and the boundaries of the slab.

        Parameters
        ----------
        near_field : :class:`felupe.mesh.Mesh`
            Single near field mesh
        n_points_y: integer (optional)
            Number of mesh points to use for far fields.

        Returns
        -------
        list : [mesh, mesh]
            Mesh above near_field, mesh below near_field.

        Notes
        -----
        Vertice sequence::

            3---4
            |   |
            1---2

            (x0, y0), (x1, y0), (x0, y1), (x1, y1)
        """
        nf_x0, nf_y0 = np.round(
            near_field.points[near_field.get_point_ids_corners()][0],
            decimals=PRECISION)
        nf_x1, nf_y1 = np.round(
            near_field.points[near_field.get_point_ids_corners()][3],
            decimals=PRECISION)
        _, s_y0 = np.round(self.slab.corner_points()[0], decimals=PRECISION)
        _, s_y1 = np.round(self.slab.corner_points()[3], decimals=PRECISION)

        n_points_x = len(near_field.get_point_ids(nf_y0, mode=np.any))
        if n_points_y is None:
            n_points_y = n_points_x  # ... for now

        upper = fem.mesh.Rectangle(a=(nf_x0, nf_y1), b=(nf_x1, s_y1),
                                   n=(n_points_x, n_points_y))

        lower = fem.mesh.Rectangle(a=(nf_x0, s_y0), b=(nf_x1, nf_y0),
                                   n=(n_points_x, n_points_y))

        return [upper, lower]

    def _create_single_filler(self, pipe_idx, near_field):
        r"""
        Create rectangular mesh area left of 'pipe_idx' belonging to 'near_field'
        exept for the last pipe, where the created mesh is to the right of the pipe
        'near_field'.

        Returns
        -------
        mesh : :class:`felupe.mesh.Mesh`
            Filler mesh
        """
        _x0, _x1 = None, None
        _y = [0., 0., 0., 0.]

        if pipe_idx == 0:
            # Pipe with lowest x value, filler starts at left edge of slab.
            _x0, _ = np.round(self.slab.corner_points()[0], decimals=PRECISION)
        else:
            # Filler starts at right (x1) edge of *prior* pipe region.
            _x0 = round(
                near_field.points[near_field.get_point_ids_corners()][3][0]\
                    - self.slab.pipe_center_points()[pipe_idx][0], PRECISION)
            _x0 = round(self.slab.pipe_center_points()[pipe_idx - 1][0] + _x0, PRECISION)

        # Filler ends at left (x0) edge of pipe region.
        _x1, _ = np.round(
            near_field.points[near_field.get_point_ids_corners()][0],
            decimals=PRECISION)

        _, _y[0] = np.round(self.slab.corner_points()[0], decimals=PRECISION)
        _, _y[1] = np.round(
            near_field.points[near_field.get_point_ids_corners()][0],
            decimals=PRECISION)
        _, _y[2] = np.round(
            near_field.points[near_field.get_point_ids_corners()][3],
            decimals=PRECISION)
        _, _y[3] = np.round(self.slab.corner_points()[3], decimals=PRECISION)

        n_points_y = len(near_field.get_point_ids(
            near_field.points[near_field.get_point_ids_corners()][0][1],
            mode=np.any))
        n_points_x = n_points_y  # ... for now

        def build_filler_sections(x0, x1, y):
            upper = fem.mesh.Rectangle(a=(x0, y[2]), b=(x1, y[3]),
                                       n=(n_points_x, n_points_y))
            middle = fem.mesh.Rectangle(a=(x0, y[1]), b=(x1, y[2]),
                                        n=(n_points_x, n_points_y))
            lower = fem.mesh.Rectangle(a=(x0, y[0]), b=(x1, y[1]),
                                       n=(n_points_x, n_points_y))
            return [upper, middle, lower]

        the_fillers = build_filler_sections(_x0, _x1, _y)

        if pipe_idx == self.slab.pipe_layer.n_pipes - 1:
            # For the last pipe the final filler starting at the right (x1) edge of
            # 'near_field' needs to be added.
            _x0, _ = np.round(
                near_field.points[near_field.get_point_ids_corners()][3],
                decimals=PRECISION)
            # Filler ends at right edge of slab.
            _x1, _ = np.round(self.slab.corner_points()[3], decimals=PRECISION)

            the_fillers = the_fillers + build_filler_sections(_x0, _x1, _y)

        return fem.mesh.concatenate(the_fillers).merge_duplicate_points(
            decimals=PRECISION)

    def _create_all_fillers(self, near_fields):
        r"""
        Create filler meshs for the slab.::

            z \^
              |
              ---- --- -- --- -- --- -- --- ----
              |                                | upper mesh field

              |     o      o      o      o     | left fill, n_pipes - 1 fillers, right fill

              |                                | lower mesh field
              ---- --- -- --- -- --- -- --- -------------> x
                0       1      2      3      3   pipe_idx

        Returns
        -------
        mesh : :class:`felupe.mesh.Mesh`
            Complete filler mesh
        """
        far_fields = []
        all_fillers = []
        for p_idx in range(self.slab.pipe_layer.n_pipes):
            far_fields += self._create_single_pipe_far_fields(
                near_fields[p_idx], n_points_y=None)
            all_fillers.append(
                self._create_single_filler(p_idx, near_fields[p_idx])
                )

        return fem.mesh.concatenate(far_fields + all_fillers).\
            merge_duplicate_points(decimals=PRECISION)

    def mesh_container(self):
        r"""
        Put slab model together.

        Set up one mesh per material. If a material spans across multiple areas, the
        separate rectangles are collected in a :class:`felupe.MeshContainer>` and are
        merged into one mesh per material.

        Add the material meshes to a mesh container to generate the overall construction
        mesh.

        Returns
        -------
        :class:`felupe.mesh.MeshContainer` of material meshs.
        """
        pipe_near_fields, n_points_circle = self._create_pipe_near_fields(
            n_mesh_points=self.n_points
        )

        fillers = self._create_all_fillers(pipe_near_fields)

        # N pipes.
        self.pipes_ri = []  # needed for masking RegionQuadBoundary()
        pipes = []

        base_line = fem.mesh.Line(n=n_points_circle)
        for cntr in self.slab.pipe_center_points():
            self.pipes_ri.append(
                self._circle_points(self.slab.pipe_layer.ri, n_points_circle, cntr))
            p_ri = base_line.copy(
                points=self._circle_points(self.slab.pipe_layer.ri, n_points_circle, cntr))
            p_re = base_line.copy(
                points=self._circle_points(self.slab.pipe_layer.re, n_points_circle, cntr))

            pipes.append(p_ri.fill_between(p_re, n=self.slab.pipe_layer.n_pipe_wall))

        pipe_container = fem.MeshContainer(
            pipes,
            merge=True,
        ).stack()

        concrete_container = fem.MeshContainer(
            [fillers] + pipe_near_fields,
            merge=True,
        ).stack()

        return fem.MeshContainer([pipe_container, concrete_container],
                                 merge=True)

    def view(self):
        r"""Show slab model.
        """
        self.container.plot(
            colors=["sepia", "lightgrey"],
            labels=["Pipes", "Concrete"],
            show_edges=False,
        ).show()


@dataclass
class ThermalState:
    """Encapsulate thermal field and material data for the slab."""
    field: Optional = None
    temperature: Optional = None
    materials: list = None

    def __post_init__(self):
        if self.materials is None:
            self.materials = []


@dataclass
class BoundaryConditions:
    """Encapsulate slab boundary conditions (top/bottom surfaces)."""
    top_region: Optional = None
    bottom_region: Optional = None
    top_heat_transfer: Optional = None
    bottom_heat_transfer: Optional = None
    hs_top: float = 7.69  # W/(m^2 K)
    hs_bottom: float = 5.0  # W/(m^2 K)


@dataclass
class PipeModel:
    """Encapsulate pipe-specific FEM model data."""
    pipe_region: list = None
    pipe_flux: list = None

    def __post_init__(self):
        if self.pipe_region is None:
            self.pipe_region = []
        if self.pipe_flux is None:
            self.pipe_flux = []


class SlabBoundaryConditions:
    """Helper class to set up and manage slab boundary conditions.

    Parameters
    ----------
    mesh : :class:`felupe.mesh.Mesh`
        The mesh object for the slab
    mesh_container : :class:`thrmfem.SlabMeshContainer`
        Container with mesh and geometry info
    boundaries : :class:`thrmfem.BoundaryConditions`
        Data object to store boundary condition objects
    pipes : :class:`thrmfem.PipeModel`
        Data object to store pipe-specific objects
    """
    def __init__(self, mesh, mesh_container, boundaries, pipes):
        """Initialize boundary conditions setup helper."""
        self.mesh = mesh
        self.mesh_container = mesh_container
        self.boundaries = boundaries
        self.pipes = pipes

    def setup(self, flux_value=None):
        """
        Set up all slab boundary conditions including optional pipe heat flux.

        Parameters
        ----------
        flux_value : float, optional
            The heat flux to be injected in W/m2
        """
        self._setup_slab_surfaces()
        if self.mesh_container.is_hydronic:
            self._setup_pipe_heat_flux(flux_value)

    def _setup_slab_surfaces(self):
        """
        Define surface heat transfer coefficients for top and bottom surfaces.
        """
        # Bottom surface
        self.boundaries.bottom_region = fem.RegionQuadBoundary(
            self.mesh, mask=self.mesh.y == self.mesh.y.min())
        bottom_temperature = fem.Field(self.boundaries.bottom_region, dim=1)
        bottom_field = fem.FieldContainer([bottom_temperature])

        self.boundaries.bottom_heat_transfer = SolidBodySurfaceHeatTransfer(
            field=bottom_field,
            coefficient=self.boundaries.hs_bottom,
            temperature=20.0,  # °C
        )

        # Top surface
        self.boundaries.top_region = fem.RegionQuadBoundary(
            self.mesh, mask=self.mesh.y == self.mesh.y.max())
        top_temperature = fem.Field(self.boundaries.top_region, dim=1)
        top_field = fem.FieldContainer([top_temperature])

        self.boundaries.top_heat_transfer = SolidBodySurfaceHeatTransfer(
            field=top_field,
            coefficient=self.boundaries.hs_top,
            temperature=20.0,  # °C
        )

    def _setup_pipe_heat_flux(self, flux_value):
        """
        Set the heat flux injected by the pipes using :class:`felupe.thermal.SolidBodyHeatFlux`.

        Parameters
        ----------
        flux_value : float
            The specific heat flux :math:`q_p` to be injected in (W/m2).

        Notes
        -----
        The flux value given here should be defined for the overall embedded pipe length
        :math:`p_{len}` in (m) according to a pertinent pipe-flux equation. The total
        injected heat is :math:`Q_p` in (W).
        """
        for idx, p in enumerate(self.mesh_container.pipes_ri):
            # Create mask for pipe inner radius points
            mask = (
                self.mesh.points[:, None, :] == p[None, :, :]
            ).all(axis=2).any(axis=1)
            self.pipes.pipe_region.append(fem.RegionQuadBoundary(self.mesh, mask=mask))
            pipe_field = fem.FieldContainer([fem.Field(self.pipes.pipe_region[idx], dim=1)])
            self.pipes.pipe_flux.append(SolidBodyHeatFlux(
                field=pipe_field,
                heat_flux=flux_value
            ))


class SlabFemModel:
    r"""
    Set up (2d) FEM model of a slab. This can optionally have a hydronic pipe layer for
    heating/cooling.

    Parameters
    ----------
    slab_mesh_container : :class:`thrmfem.SlabMeshContainer`
        Container with mesh geometry and (optional) pipe information.
    material_dict : dict
        Dictionary with material properties (density, specific_heat, thermal_conductivity)
    tinit : float, optional
        The temperature value for top level field initialisation in (°C).
    flux_value : float, optional
        The desired pipe heat flux value per pipe inside face area in (W/m2). Negative
        values indicate heat injection into the slab.
    """
    def __init__(self, slab_mesh_container, material_dict, tinit=20., flux_value=0.0):
        """Initialize the slab FEM model with grouped attributes.
        """
        self.mesh_container = slab_mesh_container
        self.material_data = material_dict
        self.mesh = slab_mesh_container.container.stack()

        # Group related attributes into logical data containers
        self.thermal = ThermalState()
        self.boundaries = BoundaryConditions()
        self.pipes = PipeModel()

        self._tinit = tinit
        self._flux_value = flux_value

        self.slab_fem_model()

    @property
    def tinit(self):
        r"""Top level field initialisation temperature in (°C). Setting this
        value after model creation updates the temperature field in place.
        """
        return self._tinit

    def set_tinit(self, value):
        """Set top level field initialisation temperature in (°C)."""
        self._tinit = value
        if self.thermal.temperature is not None:
            self.thermal.temperature.values[:] = value

    def set_surface_coefficients(self, hs_top=None, hs_bottom=None):
        r"""Set the top and/or bottom surface heat transfer coefficient, updating
        the existing boundary items in place."""
        if hs_top is not None:
            self.boundaries.hs_top = hs_top
            self.boundaries.top_heat_transfer._update_coefficient(hs_top)
        if hs_bottom is not None:
            self.boundaries.hs_bottom = hs_bottom
            self.boundaries.bottom_heat_transfer._update_coefficient(hs_bottom)

    @property
    def flux_value(self):
        r"""Pipe heat flux value in (W/m2)."""
        return self._flux_value

    def set_flux_value(self, value):
        r"""Set the pipe heat flux value, updating existing pipe flux items in place."""
        self._flux_value = value
        for item in self.pipes.pipe_flux:
            item.update(value)

    def _build_slab_fem_model(self, t_init: float):
        r"""
        Based on the slab mesh container, the FEM model is set up using material
        data. A top-level temperature field is defined on the whole construction
        with an initial temperature value.

        Separate fields are defined for each material using the lists of material
        properties passed. The necessary material property lists are mass density,
        specific heat capacity and thermal conductivity.

        A thermal solid body is created for each material.

        Parameters
        ----------
        t_init: float
            The temperature value for top level field initialisation in (°C).

        """
        region = fem.RegionQuad(self.mesh)
        self.thermal.temperature = fem.Field(region, dim=1, values=t_init)
        self.thermal.field = fem.FieldContainer([self.thermal.temperature])

        regions = [fem.RegionQuad(m) for m in self.mesh_container.mesh_container()]
        fields = [fem.Field(r, dim=1).as_container() for r in regions]

        for mfield, rho, cp, k in zip(fields,
                                      self.material_data['density'],
                                      self.material_data['specific_heat'],
                                      self.material_data['thermal_conductivity']):
            self.thermal.materials.append(
                SolidBodyThermal(
                    field=mfield,
                    mass_density=rho,
                    specific_heat_capacity=cp,
                    thermal_conductivity=k,
                )
            )

    def _set_slab_boundary_conditions(self, flux_value=None):
        r"""
        Define the surface heat transfer coefficients for the top and bottom
        surfaces of a slab using the SlabBoundaryConditions helper.

        Parameters
        ----------
        flux_value: float
            The desired pipe heat flux value.

        """
        bc_helper = SlabBoundaryConditions(self.mesh, self.mesh_container,
                                           self.boundaries, self.pipes)
        bc_helper.setup(flux_value=flux_value)

    def slab_fem_model(self):
        r"""Put it all together."""
        self._build_slab_fem_model(self._tinit)
        self._set_slab_boundary_conditions(flux_value=self._flux_value)


    def callback(self, stepnumber, substepnumber, substep, flux_data):
        r"""Save mean surface heat flux at internal and external boundaries for
        postprocessing. A callback-function records specified data after each
        completed time step.

        The mean surface heat flux is calculated by the
        :meth:`~felupe.thermal.SolidBodyThermal.heat_flux_boundary` method of the
        thermal solid body, which returns the integrated surface heat flux for a
        given boundary region and time step. The mean surface heat flux is stored in
        the ``flux_data`` dictionary, which is passed to the callback function as
        an argument.

        .. deprecated:: 0.3.0
            The callback mechanism is deprecated. Use
            :class:`SlabFemModelDataCollectorPlugin` instead for felupe 12.1.2+.

        """
        heat_flux = self.thermal.materials[0].heat_flux_boundary
        flux_data["top"].append(heat_flux(region=self.boundaries.top_region))
        flux_data["bottom"].append(heat_flux(region=self.boundaries.bottom_region))

        # Only process pipes if they exist (hydronic system)
        if self.pipes.pipe_region:
            pflux = 0.
            for p_ in self.pipes.pipe_region:
                pflux += heat_flux(region=p_)
            flux_data["pipes"].append(pflux / len(self.pipes.pipe_region))
        else:
            flux_data["pipes"].append(0.)


if Plugin is not None:
    class SlabFemModelDataCollectorPlugin(Plugin):
        r"""A plugin to collect thermal data from SlabFemModel during job evaluation.

        This plugin replaces the deprecated callback mechanism and collects mean
        surface heat flux at internal and external boundaries after each completed
        time step. Compatible with felupe 12.1.2+.

        Parameters
        ----------
        slab_model : SlabFemModel
            The slab FEM model instance to collect data from.

        """

        def __init__(self, slab_model):
            """Initialize the data collector plugin.

            Parameters
            ----------
            slab_model : SlabFemModel
                The slab FEM model instance
            """
            self.slab_model = slab_model
            self._data = {
                "top": [],
                "bottom": [],
                "pipes": [],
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
            heat_flux = self.slab_model.thermal.materials[0].heat_flux_boundary
            self._data["top"].append(heat_flux(region=self.slab_model.boundaries.top_region))
            self._data["bottom"].append(heat_flux(region=self.slab_model.boundaries.bottom_region))

            # Only process pipes if they exist (hydronic system)
            if self.slab_model.pipes.pipe_region:
                pflux = 0.
                for p_ in self.slab_model.pipes.pipe_region:
                    pflux += heat_flux(region=p_)
                self._data["pipes"].append(pflux / len(self.slab_model.pipes.pipe_region))
            else:
                self._data["pipes"].append(0.)

        @property
        def results(self):
            """Return the collected thermal data."""
            return self._data
