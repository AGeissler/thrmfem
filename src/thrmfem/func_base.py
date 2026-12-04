# -*- coding: utf-8 -*-
# SPDX-FileCopyrightText: 2026 Achim Geissler <achim.geissler@acatalepsy.ch>
#
# SPDX-License-Identifier: GPL-3.0-or-later

# This file is part of thrmFEM.
import math
from collections.abc import Callable, Mapping

import numpy as np
import pandas as pd
import felupe as fp

try:
    from felupe import Plugin
except ImportError:
    from felupe.plugins import Plugin

# Local imports
try:
    from .thermal_base import *
    from .load_data import fem_models, the_db
    from .func_utility import write_felupe_model_to_vtk
except ImportError:  # pragma: no cover - fallback for script-style execution
    from .thermal_base import *
    from .load_data import fem_models, the_db
    from .func_utility import write_felupe_model_to_vtk


class ThermalDataCollectorPlugin(Plugin):
    """Collect configured measurements after each completed FElupe substep.

    Parameters
    ----------
    model : dict, optional
        Model returned by :func:`build_felupe_model`. When provided, collect
        material flux arrays and per-edge boundary flux arrays as used by
        :func:`felupe_solver`.
    measurements : mapping of str to callable, optional
        Named measurements. Each callable receives ``(context, state)`` from
        FElupe's ``after_substep`` hook and returns the value to store. Capture
        materials, boundary regions or ramps in the callable as needed. Use
        ``state.substepnumber`` to index a ramp for the current step.

    Attributes
    ----------
    results : dict
        A list of values per measurement, in substep order. With ``model``,
        integer keys ``0..N-1`` contain material flux arrays, and keys
        ``N`` and ``N+1`` contain the two boundary flux arrays in model
        selection order. Named measurements use their supplied string keys.
        The dictionary accumulates across steps and repeated job evaluations;
        create a new collector to start a new history. Values returned by
        measurements are stored as-is; return a copy of mutable data when
        a snapshot is required.

    Examples
    --------
    With a FElupe step, convection item, solid and boundary region already
    defined, record a coefficient and a boundary heat flux::

        import felupe as fem
        from thrmfem import ThermalDataCollectorPlugin

        collector = ThermalDataCollectorPlugin(measurements={
            "hc": lambda context, state:
                convection.results.convection_coefficient.mean(),
            "q": lambda context, state:
                solid.heat_flux_boundary(region=boundary_region),
        })
        job = fem.Job(steps=[step], plugins=[collector]).evaluate()
        heat_flux = collector.results["q"]

    Exceptions raised by a measurement propagate to the job evaluation.
    """

    def __init__(self, model=None, *, measurements: Mapping[str, Callable] | None = None):
        self.model = model
        self.measurements = dict(measurements) if measurements is not None else {}
        if any(not isinstance(name, str) or not callable(measurement)
               for name, measurement in self.measurements.items()):
            raise ValueError("measurements must map string names to callables")
        self._flux_data = {name: [] for name in self.measurements}
        if model is not None:
            self.materials = model['materials']
            self.boundary_flux_selection = model['boundary_flux_selection']
            self._flux_data.update({
                i: [] for i in range(len(self.materials) + max(2, len(self.boundary_flux_selection)))
            })

    def after_substep(self, context, state):
        """Record one value per configured measurement for a completed substep."""
        values = {}
        if self.model is not None:
            for i, mat in enumerate(self.materials):
                values[i] = mat.evaluate.stress(self.model['field_list'][i])[0][0].T

            for boundary_index, selections in enumerate(self.boundary_flux_selection):
                boundary_fluxes = [
                    boundary_flux(material=material, selection=selection)
                    for material, selection in zip(self.materials, selections)
                ]
                values[len(self.materials) + boundary_index] = (
                    np.concatenate(boundary_fluxes) if boundary_fluxes else np.array([])
                )

        values.update({name: measurement(context, state)
                       for name, measurement in self.measurements.items()})
        for name, value in values.items():
            self._flux_data[name].append(value)

    @property
    def results(self):
        """Return the accumulated measurement histories."""
        return self._flux_data


def symmetric_bell_grid(
    start: float,
    stop: float,
    initial_interval: float,
    max_interval: float,
    growth_type: str = "exponential",  # exponential, linear, polynomial, custom
    fraction_to_max: float = 0.3,  # portion of half-range for growth phase
    poly_power: float = 2.0,  # polynomial exponent
    growth_func=None  # optional custom growth function
):
    r"""
    Generate grid-point coordinates required for a symmetric bell grid on any given
    line [u0, u1] using a given distribution function (options: 'exponential', 'linear',
    'polynomial' or 'bespoke' (custom), see :py:func:`~thrmfem.func_base.smooth_growth`
    for an example of a custom function). Code adapted from base code by FHNW GPT
    Buddy, 19.02.2026.

    Parameters
    ----------
    start : float
        First grid point 'u0', i.e. x,y(,z) coordinates of the line origin.
    stop : float
        Last grid point 'u1', i.e. x,y(,z) coordinates of the line end-point.
    initial_interval : float
        Minimum grid point spacing at both ends of the line.
    max_interval : float
        Maximum grid point spacing in the center part of the line.
    growth_type : str, default: 'exponential'
        One of 'exponential', 'linear', 'polynomial', 'custom'.
    fraction_to_max : float, default: 0.3
        Fraction of half-range used for growth phase.
    poly_power : float, default: 2.0
        Polynomial exponent.
    growth_func : callable, optional
        Custom growth function(distance_fraction) -> step_size.

    Returns
    -------
    numpy.array of grid points on the line [u0, u1].

    """
    total_range = stop - start
    half_range = total_range/2
    distance_to_max = round(fraction_to_max*half_range, 5)
    half_range -= max_interval/2

    # Compute exponential growth factor if needed.
    if growth_type == "exponential":
        approx_steps_to_max = int(distance_to_max / initial_interval)
        growth_factor = (max_interval / initial_interval)\
                                         ** (1.0 / max(approx_steps_to_max, 1))
    else:
        growth_factor = None

    # --- Left half step sizes ---
    step_sizes_left = []
    step = initial_interval
    distance = 0.0

    # Growth phase
    while step < max_interval and distance < distance_to_max:
        step_sizes_left.append(round(step,5))
        distance += step
        if distance_to_max > 0:
            frac = min(distance / distance_to_max, 1.0)
        else:
            frac = 1.0

        if growth_type == "exponential":
            step *= growth_factor
        elif growth_type == "linear":
            step = initial_interval + (max_interval - initial_interval) * frac
        elif growth_type[:7] == "polynom":
            step = initial_interval +\
                       (max_interval - initial_interval) * (frac ** poly_power)
        elif growth_type == "custom" and callable(growth_func):
            step = growth_func(frac, f1=initial_interval, f2=max_interval)

    # Plateau between steps left endpoint and right startpoint (from left).
    growth_endpoint = sum(step_sizes_left)
    plateau_length = total_range - 2*growth_endpoint  # symmetrical growth
    if plateau_length/max_interval > 1:
        # Possibly more than one 'plateau step' required.
        if plateau_length/max_interval > 2:
            # More than one 'plateau steps' required.
            num_max = plateau_length/max_interval - plateau_length/max_interval % 2
            num_max /= 2
            for _ in range(int(num_max)):
                step_sizes_left.append(max_interval)
            filler = round((plateau_length/max_interval % 2)*max_interval, 5)
        else:
            # Final step-size is 1/2 of plateau length, no filler needed.
            step_sizes_left.append(round(plateau_length/2, 5))
            filler = 0
    else:
        # Required 'filler' is the full plateau length (single central element).
        filler = plateau_length

    # Mirror to right half.
    step_sizes_right = step_sizes_left[::-1]

    # Combine step sizes.
    all_step_sizes = step_sizes_left + ([filler] if filler != 0 else []) + step_sizes_right
    if any(size <= 0 for size in all_step_sizes):
        raise ValueError("bell-grid intervals must produce positive element sizes")

    # Build points from step sizes.
    points = [start]
    for s in all_step_sizes:
        points.append(points[-1] + s)

    # Scale to exact stop.
    if (points[-1] - start) > 0:
        scale_factor = (stop - start) / (points[-1] - start)
    else:
        scale_factor = 1
    points = np.array(start + (np.array(points) - start) * scale_factor)

    return points


def smooth_growth(frac, f1=0.01, f2=0.08):
    r"""
    Example custom smooth-step growth: sinusoidal easing.

    Parameters
    ----------
    frac : float
        Should be min(cur_distance / distance_to_max, 1.0)
    f1 : float, default: 0.01
        Offset for growth function.
    f2 : float, default: 0.08
        Multiplier for growth function.

    """
    return f1 + (f2 - f1) * (math.sin(frac * math.pi / 2) ** 2)


def _match_points(points, reference_points, decimals=9):
    r"""
    Vectorized point-membership test: for each row in ``points``, return True
    if it matches (within rounding) a row in ``reference_points``.

    Replaces an O(n_points * n_reference) nested-loop comparison with an
    O(n log n) set/array lookup, used for mapping a global boundary mask onto
    a region-local mesh.

    Parameters
    ----------
    points : array-like, shape (n, 2)
        Points to test.
    reference_points : array-like, shape (m, 2)
        Points to test membership against.
    decimals : int, default: 9
        Rounding precision for the coordinate comparison.

    Returns
    -------
    mask : ndarray of bool, shape (n,)

    """
    points = np.asarray(points, dtype=float)
    reference_points = np.asarray(reference_points, dtype=float)
    if len(points) == 0 or len(reference_points) == 0:
        return np.zeros(len(points), dtype=bool)

    def _keys(array):
        rounded = np.round(array, decimals)
        return rounded.view(
            [('', rounded.dtype)] * rounded.shape[1]
        ).reshape(-1)

    return np.isin(_keys(points), _keys(reference_points))


#| code-summary: "_boundary_mask_for_mesh()"
def boundary_mask_for_mesh(mesh, axis='y', side='max', geometry=None) -> list[bool]:
    r"""
    Return a mask for the mesh vertices on the outer contour of the occupied rectilinear
    geometry. Code generated by github copilot.

    For flat plates the usual min/max face selection is returned. For ribbed or stepped
    construction systems, ``side`` selects the corresponding occupied envelope, so rib
    flanges are included on the appropriate side.

    Parameters
    ----------
    mesh : felupe.Mesh
        Meshed region.
    axis : {'x', 'y'}, default: 'y'
        Boundary coordinate: ``x`` for walls and ``y`` for ceilings.
    side : {'min', 'max'}, default: 'max'
        Select the minimum or maximum occupied envelope.
    geometry : dict, optional
        Construction system description including ``type``, ``dx``, ``dy`` and
        ``material_matrix``.

    Returns
    -------
    mask : list of bool
        List of length 'mesh.points' with 'True' for points identified as being on the
        boundary 'side'.

    """
    if geometry is None:
        coords = mesh.x if axis == 'x' else mesh.y
        target = coords.min() if side == 'min' else coords.max()
        return np.isclose(coords, target)

    xse = [geometry['xmin']] + list(np.round(np.cumsum(geometry['dx']), 5))
    yse = [geometry['ymin']] + list(np.round(np.cumsum(geometry['dy']), 5))
    material_matrix = np.asarray(geometry['material_matrix'])
    occupied = ~np.isnan(material_matrix)

    rects = []
    for x_idx, (x0, x1) in enumerate(zip(xse[:-1], xse[1:])):
        for y_idx, (y0, y1) in enumerate(zip(yse[:-1], yse[1:])):
            if occupied[y_idx, x_idx]:
                rects.append((x0, x1, y0, y1))

    if not rects:
        coords = mesh.x if axis == 'x' else mesh.y
        target = coords.min() if side == 'min' else coords.max()
        return np.isclose(coords, target)

    def point_in_rect(pt, rect):
        x0, x1, y0, y1 = rect
        x, y = pt
        eps = 1e-9
        return x0 - eps <= x <= x1 + eps and y0 - eps <= y <= y1 + eps

    n_rows, n_cols = occupied.shape

    #: Flood-fill void cells connected to the requested exterior. This keeps vertical
    #: step faces connected to the selected flat surface.
    seed_row = 0 if side == 'min' else n_rows - 1
    exterior = np.zeros_like(occupied, dtype=bool)
    pending = [(seed_row, column) for column in range(n_cols)
               if not occupied[seed_row, column]]
    while pending:
        row, column = pending.pop()
        if exterior[row, column]:
            continue
        exterior[row, column] = True
        for next_row, next_column in (
            (row - 1, column), (row + 1, column),
            (row, column - 1), (row, column + 1),
        ):
            if (0 <= next_row < n_rows and 0 <= next_column < n_cols
                    and not occupied[next_row, next_column]
                    and not exterior[next_row, next_column]):
                pending.append((next_row, next_column))

    points = np.asarray(mesh.points)
    mask = np.zeros(len(points), dtype=bool)
    tolerance = 1e-9

    for point_index, point in enumerate(points):
        x, y = point
        for row in range(n_rows):
            for column in range(n_cols):
                if not occupied[row, column]:
                    continue
                x0, x1 = xse[column], xse[column + 1]
                y0, y1 = yse[row], yse[row + 1]
                if not (x0 - tolerance <= x <= x1 + tolerance
                        and y0 - tolerance <= y <= y1 + tolerance):
                    continue

                faces = (
                    ('bottom', np.isclose(y, y0), row - 1, column),
                    ('top', np.isclose(y, y1), row + 1, column),
                    ('left', np.isclose(x, x0), row, column - 1),
                    ('right', np.isclose(x, x1), row, column + 1),
                )
                for face, on_face, neighbor_row, neighbor_column in faces:
                    if not on_face:
                        continue
                    if (geometry['type'] == 'ceil'
                            and face == 'left' and column == 0):
                        continue
                    if (geometry['type'] == 'ceil'
                            and face == 'right' and column == n_cols - 1):
                        continue
                    if (geometry['type'] == 'wall'
                            and face == 'bottom' and row == 0):
                        continue
                    if (geometry['type'] == 'wall'
                            and face == 'top' and row == n_rows - 1):
                        continue
                    neighbor_is_exterior = (
                        0 <= neighbor_row < n_rows
                        and 0 <= neighbor_column < n_cols
                        and exterior[neighbor_row, neighbor_column]
                    )
                    at_global_side = (
                        (geometry['type'] == 'ceil'
                         and face == 'bottom' and row == 0 and side == 'min')
                        or (geometry['type'] == 'ceil'
                            and face == 'top' and row == n_rows - 1 and side == 'max')
                        or (geometry['type'] == 'wall'
                            and face == 'left' and column == 0 and side == 'min')
                        or (geometry['type'] == 'wall'
                            and face == 'right' and column == n_cols - 1 and side == 'max')
                    )
                    if (geometry['type'] == 'ceil'
                            and face in ('bottom', 'top')
                            and (np.isclose(x, xse[0]) or np.isclose(x, xse[-1]))):
                        continue
                    selected = neighbor_is_exterior or at_global_side
                    if selected:
                        mask[point_index] = True
                        break
                if mask[point_index]:
                    break
            if mask[point_index]:
                break

    return mask


def build_felupe_model(cn_sys, growth_type='polynomial3', with_h=True, write_vtk=False,
                       *, initial_divisor=40, max_divisor=10, uniform_subdivisions=None):
    r"""
    Build mesh using :class:`felupe.mesh.Grid` function which allows for using
    pre-defined x,y-coordinates for cell vertices.

    Parameters
    ----------
    cn_sys : str
        Name of construction system.
    growth_type : str, default: 'polynomial3'
        Type of mesh growth, one of [exponential, linear, polynomial[exp], custom]
    with_h: bool, default: True
        Toggle for calculation with or without heat transfer coefficient.
    write_vtk : bool, default: False
        Toggle for vtk output file.
    initial_divisor : float, default: 40
        Divide each region's side length by this value to obtain the bell grid's
        initial interval.
    max_divisor : float, default: 10
        Divide each region's side length by this value to obtain the bell grid's
        maximum interval. Must be positive and no greater than ``initial_divisor``.
    uniform_subdivisions : int, optional
        Use this many equally sized elements along each side of every region instead
        of a bell grid. Must be a positive integer; the resulting mesh must have at
        least one selected edge on each boundary. Bell-grid options are ignored.

    Returns
    -------
    dict 'FElupe model' (materialised mesh w/ boundary conditions).

    """
    if uniform_subdivisions is None:
        if (not np.isfinite(initial_divisor) or not np.isfinite(max_divisor)
                or max_divisor <= 0 or initial_divisor < max_divisor):
            raise ValueError("bell-grid divisors must be finite and satisfy "
                             "initial_divisor >= max_divisor > 0")
    elif (isinstance(uniform_subdivisions, (bool, np.bool_))
          or not isinstance(uniform_subdivisions, (int, np.integer))
          or uniform_subdivisions < 1):
        raise ValueError("uniform_subdivisions must be a positive integer")

    cn_type = fem_models[cn_sys]["type"]
    # Region start- and end coordinates.
    xse = [fem_models[cn_sys]["xmin"]] +\
            list(np.round(np.cumsum(fem_models[cn_sys]["dx"]), 5))
    yse = [fem_models[cn_sys]["ymin"]] +\
            list(np.round(np.cumsum(fem_models[cn_sys]["dy"]), 5))

    exp = 2.0  # set default value
    if 'polynom' in growth_type:
        if growth_type[-1].isdigit():
            exp = float(growth_type[-1])  # extract desired exponent from growth_type

    mesh_list = []
    material_index = []
    for x_ in range(len(xse)-1):
        # x0[i], x1[i] start- and stop x-coordinates of rectangle 'i'
        x0 = xse[:len(xse)-1][x_]
        x1 = xse[1:][x_]
        for y_ in range(len(yse)-1):
            # y0[i], y1[i] start- and stop y-coordinates of rectangle 'i'
            y0 = yse[:len(yse)-1][y_]
            y1 = yse[1:][y_]
            mat_idx = fem_models[cn_sys]["material_matrix"].T[x_][y_]
            if np.isnan(mat_idx):
                continue

            if uniform_subdivisions is not None:
                x = np.linspace(x0, x1, uniform_subdivisions + 1)
                y = np.linspace(y0, y1, uniform_subdivisions + 1)
            else:
                x = symmetric_bell_grid(x0, x1,
                                        (x1-x0)/initial_divisor,
                                        (x1-x0)/max_divisor,
                                        growth_type=growth_type,
                                        poly_power=exp,
                                        growth_func=smooth_growth(1))
                y = symmetric_bell_grid(y0, y1,
                                        (y1-y0)/initial_divisor,
                                        (y1-y0)/max_divisor,
                                        growth_type=growth_type,
                                        poly_power=exp,
                                        growth_func=smooth_growth(1))
            mesh_list.append(fp.mesh.Grid(x, y))
            material_index.append(int(mat_idx))

    # ------------ Define region meshes and fields ---------
    #: decimals=8: without rounding, floating-point noise in independently
    #: generated bell-grids can leave shared boundaries unmerged, disconnecting
    #: part of the mesh from the rest (no conductive coupling across the gap).
    mesh_container = fp.MeshContainer(mesh_list, merge=True, decimals=8)
    regions = [fp.RegionQuad(m) for m in mesh_container]
    field_list = [fp.Field(r, dim=1).as_container() for r in regions]

    # top level
    mesh = mesh_container.stack()
    region = fp.RegionQuad(mesh)
    field = fp.Field(region, dim=1).as_container()

    temperature = field[0]  #: define top-level field values as temperature

    x, y = field.region.mesh.points.T
    geo = fem_models[cn_sys]

    # Set boundary masks (for walls 'inside' is on the right side of the model).
    # Assume 'partition', i.e. construction does not face the ambient.
    if cn_type == 'wall':
        mask_int = boundary_mask_for_mesh(mesh, axis='x', side='max', geometry=geo)
        rsi = 0.13
        mask_ext = boundary_mask_for_mesh(mesh, axis='x', side='min', geometry=geo)
        rse = 0.13
    else:  # 'ceil'
        mask_int = boundary_mask_for_mesh(mesh, axis='y', side='min', geometry=geo)
        rsi = 0.1
        mask_ext = boundary_mask_for_mesh(mesh, axis='y', side='max', geometry=geo)
        rse = 0.17

    # Precompute (once) the flux-array indices for each boundary/region pair,
    # avoiding an O(n_points^2) recompute inside callback() on every substep.
    # Edge lengths are precomputed alongside so that ribbed/stepped boundaries
    # (whose air-contact surface is longer than the model's projected width)
    # can be integrated correctly instead of naively point-averaged.
    boundary_flux_selection = []
    boundary_edge_lengths = []
    for boundary_mask in (mask_int, mask_ext):
        boundary_points = mesh.points[np.asarray(boundary_mask, dtype=bool)]
        selections = []
        for fld in field_list:
            local_mask = _match_points(fld.region.mesh.points, boundary_points)
            selections.append(_boundary_flux_selection(fld.region.mesh, local_mask))
        boundary_flux_selection.append(selections)
        lengths = [sel[4] for sel in selections if len(sel[4])]
        boundary_edge_lengths.append(
            np.concatenate(lengths) if lengths else np.array([])
        )

    if uniform_subdivisions is not None and any(
            not len(lengths) for lengths in boundary_edge_lengths):
        raise ValueError("uniform mesh must contain at least one selected edge "
                         "on each boundary; increase uniform_subdivisions")

    # Reference (projected/nominal) width of the construction, used to
    # normalize boundary heat flow to a per-m2-of-footprint quantity, per
    # ISO 13786 convention, regardless of any ribs/steps on the surface.
    projected_length = sum(geo['dy']) if cn_type == 'wall' else sum(geo['dx'])

    boundaries = None
    if with_h:
        internal_loc = fp.RegionQuadBoundary(mesh, mask=mask_int)
        external_loc = fp.RegionQuadBoundary(mesh, mask=mask_ext)

        # Set surface heat transfer.
        def surface_heat_transfer(_loc, _h):
            _temp = fp.Field(_loc, dim=1)
            _fld = fp.FieldContainer([_temp])
            return SolidBodySurfaceHeatTransfer(
                       field=_fld,
                       coefficient=_h,  # W/(m^2 K)
                       temperature=20.0,  # °C
                   )

        hx_list = [surface_heat_transfer(external_loc, h_tot(r=rse)),
                   surface_heat_transfer(internal_loc, h_tot(r=rsi))]
    else:
        # Attach the boundary temperature directly to the surface (Dirichlet
        # condition), instead of approximating it via a near-zero resistance.
        hx_list = None
        boundaries = {
            'external': fp.Boundary(temperature, mask=mask_ext, value=20.0),
            'internal': fp.Boundary(temperature, mask=mask_int, value=20.0),
        }

    materials = []
    for imat, fld in enumerate(field_list):
        cur_mat = the_db.materials[
                fem_models[cn_sys]['materials'][material_index[imat]]
            ]
        materials.append(
            SolidBodyThermal(
                fld,
                cur_mat.density,
                cur_mat.specific_heat,
                cur_mat.thermal_conductivity)
            )

    fp_model = {
        'mesh': mesh,
        'mesh_list': mesh_list,
        'boundary_list': [mask_int, mask_ext],
        'boundary_flux_selection': boundary_flux_selection,
        'boundary_edge_lengths': boundary_edge_lengths,
        'projected_length': projected_length,
        'field': field,
        'field_list': field_list,
        'temperature': temperature,
        'heat_transfer': hx_list,
        'boundaries': boundaries,
        'materials': materials,
        'material_index': material_index  # [mat_idx, ...], N=num_regions
    }

    if write_vtk:
        write_felupe_model_to_vtk(cn_sys, field, material_index)

    return fp_model


def h_tot(r=0.13):
    r"""
    Total surface heat transfer coefficient (convection and radiation) in
    :math:`W/(m^{2} K)` calculated from the surface heat transfer resistance.

    Parameters
    ----------
    r : float, default: 0.13
        Surface heat transfer resistance, default value corresponds to 'inside
        surface, horizontal heat flux' from [ISO_6946]_.

    Notes
    -----
    Heat transfer coefficients are assumed to be combined radiative and convective
    coefficients and are based on the corresponding heat transfer resistance.

    .. math::

       h = \frac{1}{R}

    where

    .. math::

       R = \frac{1}{h_r + h_c}


    .. [ISO_6946] SN EN ISO 6946, “Bauteile - Wärmedurchlasswiderstand und
                  Wärmedurchgangskoeffizient - Berechnungsverfahren.” SIA 180.071, 2007.

    """
    return round(1/r, 5)


def t_air(t_s, t0_=20, amplitude=1, period_length=86400.0):
    r"""
    Bulk air temperature in °C. By default, sinusoidally changing temperatures with a
    default period length value of one day are returned. Optionally (amplitude=None)
    the steady-state temperature 't0\_' is returned.

    The former is for the calculation of thermal capacity according to [ISO_13786]_.

    Parameters
    ----------
    t_s : float
        Current time in (s).
    t0 : float, default: 20
        Air temperature, constant or average value.
    amplitude : float, default: 1
        Temperature amplitude in (K) of a sinusiodal temperature variation around t0.
        If called with amplitude=None|0, a constant value t_air = t0\_ is returned.
    period_length : float, default: 86400.0
        Period length of temperature fluctuation in (s).

    Returns
    -------
    t_ : Value at time t_s derived from sine curve with period length ``period_length``
         or constant value t0\_.


    .. [ISO_13786] SN EN ISO 13786, “Wärmetechnisches Verhalten von Bauteilen -
                       Dynamisch-thermische Kenngrössen - Berechnungsverfahren
                       (ISO 13786:2017).” SIA 180.073, 2018.

    """
    if amplitude:
        t_ = t0_ + amplitude * np.sin(2*np.pi * t_s / period_length)
        return np.around(t_, 5)
    return t0_  # constant, for U-value


def _boundary_flux_selection(bmesh, boundary_mask):
    r"""
    Precompute, once, the flux-array indices selected by a boundary point mask per
    boundary edge (rather than per vertex), together with each edge's physical length.

    Returns
    -------
    (normal_idx, first_idx, second_idx, cell_idx, length) : tuple of ndarray
        One row per boundary edge. ``normal_idx``/``first_idx``/``second_idx``/
        ``cell_idx`` are integer index arrays suitable for ``stress[normal_idx,
        first_idx, cell_idx]`` fancy indexing (and likewise for
        ``second_idx``); ``length`` is the edge's physical length, used to
        area-weight the flux (needed for ribbed/stepped boundaries whose
        air-contact surface has unequally-sized edges). Computing this once at
        model-build time (instead of inside ``callback()`` on every substep)
        avoids an O(n_points^2) recompute per timestep.

    """
    empty_i = np.array([], dtype=int)
    empty_f = np.array([], dtype=float)
    local_mask = np.asarray(boundary_mask, dtype=bool)
    if not local_mask.any():
        return empty_i, empty_i, empty_i, empty_i, empty_f

    points = bmesh.points[bmesh.cells]
    vertex_mask = local_mask[bmesh.cells]
    edges = []
    for cell_index, on_boundary in enumerate(vertex_mask):
        if not on_boundary.any():
            continue
        cell_points = points[cell_index]
        for first, second in ((0, 1), (1, 2), (2, 3), (3, 0)):
            if not (on_boundary[first] and on_boundary[second]):
                continue
            dx = cell_points[first, 0] - cell_points[second, 0]
            dy = cell_points[first, 1] - cell_points[second, 1]
            normal_index = int(abs(dx) > abs(dy))
            edges.append((normal_index, first, second, cell_index, math.hypot(dx, dy)))

    if not edges:
        return empty_i, empty_i, empty_i, empty_i, empty_f

    normal_idx, first_idx, second_idx, cell_idx, length = zip(*edges)
    return (np.asarray(normal_idx), np.asarray(first_idx), np.asarray(second_idx),
            np.asarray(cell_idx), np.asarray(length))


def boundary_flux(bmesh=None, material=None, boundary_mask=None,
                  coord_index=0, coord_value=0., selection=None):
    r"""
    Extract boundary flux from mesh/material. Extended code by GitHub Copilot based on
    original code by adtzlr.

    Parameters
    ----------
    bmesh : felupe.Mesh, optional
        Mesh whose cells and material field are aligned. Not required if
        ``selection`` is given.
    material : list of SolidBodyThermal()
        List of ``felupe.thermal.SolidBodyThermal()`` objects.
    boundary_mask : array-like of bool, optional
        Point mask on ``bmesh``. Boundary cell edges are selected from this mask.
        If omitted, the legacy coordinate mask is used.
    coord_index : int, default: 0
        Coordinate index for the legacy flat-boundary mode.
    coord_value : float, default: 0.
        Coordinate value for the legacy flat-boundary mode.
    selection : tuple of ndarray, optional
        Precomputed ``(normal_idx, first_idx, second_idx, cell_idx, length)``
        from ``_boundary_flux_selection()``. When given, this fast path is
        used and ``bmesh``/``boundary_mask`` are ignored.

    Returns
    -------
    flux : array of float values, one per boundary edge (average of its two
        vertex flux values).

    """
    stress = material.evaluate.stress()[0]

    if selection is not None:
        normal_idx, first_idx, second_idx, cell_idx, _length = selection
        if len(normal_idx) == 0:
            return np.array([])
        return 0.5*(stress[normal_idx, first_idx, cell_idx]
                     + stress[normal_idx, second_idx, cell_idx])

    if boundary_mask is None:
        points = bmesh.points[bmesh.cells]
        mask = np.isclose(points[..., coord_index], coord_value).T
        return stress[coord_index, mask]

    normal_idx, first_idx, second_idx, cell_idx, _length =\
        _boundary_flux_selection(bmesh, boundary_mask)
    if len(normal_idx) == 0:
        return np.array([])
    return 0.5*(stress[normal_idx, first_idx, cell_idx]
                + stress[normal_idx, second_idx, cell_idx])


def _area_weighted_flux(raw_flux, edge_lengths, ref_length):
    """
    Area-weight flux by edge length and normalize by the model's projected (nominal)
    width, rather than plain-averaging over the developed air-contact surface. For
    ribbed/stepped construction systems the developed surface (incl. rib flanks) is
    longer than the projected width, so a naive average under-reports the heat flow
    density relative to the reference (footprint) area.

    Parameters
    ----------
    raw_flux :
        Raw ...
    edge_lengths :
        Edge ...
    ref_length : float
        Reference length for footprint area, i.e. model height for type 'wall' and
        model width for type 'ceil'.

    Returns
    -------

    """
    flux_array = np.asarray(raw_flux)
    if edge_lengths.size == 0 or ref_length <= 0:
        return np.mean(flux_array, axis=1)
    return (flux_array @ edge_lengths) / ref_length

def felupe_solver(model, transient=True, num_days=6,
                  tstep=720, verbosity=0, paraview=None):
    r"""
    Bespoke transient or steady-state FElupe solver for thermal domain.

    Parameters
    ----------
    model : thrmFEM FElupe-based model
        whatever
    transient : bool, default: True
        Toggle for transient or steady-state calculation mode.
    num_days : integer, default: 12
        Number of days to simulate. The added surface resistance in the
        ``with_h=True`` case increases the system's time constant; 4 days is
        not enough to reach periodic steady state (biases results by ~8 %),
        6 days is a compromise between convergence and run-time (8 days is converged).
    tstep : integer, default 720
        Time step for transient simulation.
    verbosity : integer, default 0
        Toggle for verbosity of run-time messages from :class:`felupe.job.evaluate`.
    paraview : str, default: None
        File name (part) for output of paraview file(s).

    Returns
    -------
    flux_data : dict
        Result values from callback.
    res_df : dataframe
        Full set of result values.
    tstep : integer
        Time step used in simulation in (s).

    """
    time = TimeStep(model['materials'])

    hours = num_days*24
    time_steps = fp.math.linsteps([0, hours*3600], num=int(hours*3600/tstep))

    if transient:
        bnd_int = t_air(time_steps)
        bnd_ext = t_air(time_steps)
    else:
        bnd_int = np.full(shape=len(time_steps), fill_value=t_air(0), dtype=np.float64())
        bnd_ext = np.full(shape=len(time_steps), fill_value=t_air(0, t0_=10), dtype=np.float64())

    if model['heat_transfer'] is not None:
        ramp = {model['heat_transfer'][0]: bnd_ext,
                model['heat_transfer'][1]: bnd_int,
                time: time_steps}
        items = [time] + model['materials'] + model['heat_transfer']
        step = fp.Step(items=items, ramp=ramp)
    else:
        boundaries = model['boundaries']
        ramp = {boundaries['external']: bnd_ext,
                boundaries['internal']: bnd_int,
                time: time_steps}
        items = [time] + model['materials']
        step = fp.Step(items=items, ramp=ramp, boundaries=boundaries)

    # Create data collector plugin
    data_collector = ThermalDataCollectorPlugin(model)

    if paraview:
        fnam = paraview + "res.xdmf"
    else:
        fnam = None

    job = fp.Job(
        steps=[step],
        plugins=[data_collector]).evaluate(
            x0=model['field'],
            filename=fnam,  # result file for Paraview
            point_data={"Temperature": lambda field, substep: model['temperature'].values},
            point_data_default=False,
            cell_data_default=False,
            verbose=verbosity
        )

    # Postprocess.
    flux_data = data_collector.results
    q_int = _area_weighted_flux(flux_data[len(model['materials'])],
                                model['boundary_edge_lengths'][0],
                                model['projected_length'])  # W/m2
    q_ext = _area_weighted_flux(flux_data[len(model['materials'])+1],
                                model['boundary_edge_lengths'][1],
                                model['projected_length'])  # W/m2

    col_dat = [time_steps/3600, bnd_int, bnd_int, q_int, bnd_ext, q_ext]
    res_df = pd.DataFrame(col_dat).T
    res_df.columns=["Time (h)", "T_int (°C)", "T_int_avg (°C)", "q_int_avg (W/m2)",
                    "T_ext_avg (°C)", "q_ext_avg (W/m2)"]

    return flux_data, res_df, tstep


def plot(subfield, field, temperature, _plotter=None):
    r"""
    Create view on solid body and show final temperature distribution
    (adapted from code by adtzlr).

    Parameters
    ----------
    subfield :
        Subfield of FElupe model.
    field :
        Mesh field.
    temperature :
        FElupe field Variable.
    _plotter :

    Returns
    -------
    view :

    """
    view = subfield.region.mesh.view(
        point_data={"Temperature in °C": field[0].values}
    )
    return view.plot(
        "Temperature in °C",
        plotter=_plotter,
        clim=[temperature.values.min(), temperature.values.max()],
    )
