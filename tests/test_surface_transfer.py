# SPDX-FileCopyrightText: 2026 Achim Geissler <achim.geissler@acatalepsy.ch>
#
# SPDX-License-Identifier: GPL-3.0-or-later

import felupe as fem
import numpy as np
import pytest
from scipy.constants import sigma

from thrmfem.thermal_base import SolidBodySurfaceConvection, SolidBodySurfaceRadiation


@pytest.fixture
def boundary_field():
    mesh = fem.Rectangle(n=(3, 3))
    region = fem.RegionQuadBoundary(mesh, mask=mesh.y == 1.0)
    return fem.Field(region, dim=1, values=30.0).as_container()


@pytest.mark.parametrize("surface_temperature", [20.0, 20.0 + 1e-10, 30.0])
def test_radiation_matches_felupe(boundary_field, surface_temperature):
    boundary_field[0].values[:] = surface_temperature
    item = SolidBodySurfaceRadiation(boundary_field, emissivity=0.8, temperature=20.0)
    reference = fem.thermal.SolidBodySurfaceRadiation(
        boundary_field, emissivity=0.8, temperature=20.0
    )
    assert item.results.radiation_coefficient == pytest.approx(
        4 * 0.8 * sigma * (20.0 + 273.15) ** 3
    )
    np.testing.assert_allclose(
        item.assemble.vector().toarray(), reference.assemble.vector().toarray()
    )
    np.testing.assert_allclose(
        item.assemble.matrix().toarray(), reference.assemble.matrix().toarray()
    )
    np.testing.assert_allclose(
        item.results.radiation_coefficient,
        4 * 0.8 * sigma * (surface_temperature + 273.15) ** 3,
    )
    assert item.assemble.multiplier == -1.0


def test_convection_matches_constant_felupe_heat_transfer(boundary_field):
    item = SolidBodySurfaceConvection(boundary_field, 5.0, 20.0)
    reference = fem.thermal.SolidBodySurfaceHeatTransfer(boundary_field, 5.0, 20.0)
    np.testing.assert_allclose(
        item.assemble.vector().toarray(), reference.assemble.vector().toarray()
    )
    np.testing.assert_allclose(
        item.assemble.matrix().toarray(), reference.assemble.matrix().toarray()
    )
    assert item.assemble.multiplier == -1.0


def test_convection_coefficient_updates_only_on_update(boundary_field):
    item = SolidBodySurfaceConvection(
        boundary_field, lambda surface, ambient: surface - ambient, 20.0
    )
    np.testing.assert_allclose(item.results.convection_coefficient, 10.0)
    boundary_field[0].values[:] = 35.0
    item.assemble.vector()
    item.assemble.matrix()
    np.testing.assert_allclose(item.results.convection_coefficient, 10.0)
    item.update(25.0)
    np.testing.assert_allclose(item.results.convection_coefficient, 10.0)
    item.update(20.0)
    np.testing.assert_allclose(item.results.convection_coefficient, 15.0)

    item["temperature"].update(25.0)
    assert item.results.temperature == 25.0
    np.testing.assert_allclose(item.results.convection_coefficient, 15.0)


@pytest.mark.parametrize(
    "item_type,parameter",
    [(SolidBodySurfaceConvection, 5.0), (SolidBodySurfaceRadiation, 0.8)],
)
def test_inactive_step_preserves_results_and_accepts_replacement_field(
    boundary_field, item_type, parameter
):
    item = item_type(boundary_field, parameter, 20.0)
    force = item.assemble.vector()
    stiffness = item.assemble.matrix()
    coefficient = getattr(item.results, "radiation_coefficient", None)
    replacement = boundary_field.copy()
    item.time_step = 0
    assert item.assemble.vector(field=replacement).shape == (1, 1)
    assert item.field is replacement
    assert item.assemble.matrix().shape == (1, 1)
    assert item.results.force is force
    assert item.results.stiffness is stiffness
    if coefficient is not None:
        np.testing.assert_array_equal(item.results.radiation_coefficient, coefficient)


@pytest.mark.parametrize(
    "item_type,parameter,matrix_dtype",
    [
        (SolidBodySurfaceConvection, 5.0, np.float64),
        (SolidBodySurfaceRadiation, 0.8, np.float32),
    ],
)
def test_inactive_step_preserves_matrix_dtypes(
    boundary_field, item_type, parameter, matrix_dtype
):
    boundary_field[0].values = boundary_field[0].values.astype(np.float32)
    item = item_type(boundary_field, parameter, 20.0)
    item.time_step = 0
    assert item.assemble.vector().dtype == np.float32
    assert item.assemble.matrix().dtype == matrix_dtype


def test_active_radiation_matrix_uses_replacement_field(boundary_field):
    item = SolidBodySurfaceRadiation(boundary_field, 0.8, 20.0)
    replacement = boundary_field.copy()
    replacement[0].values[:] = 40.0
    item.assemble.matrix(field=replacement)
    assert item.field is replacement
    np.testing.assert_allclose(
        item.results.radiation_coefficient, 4 * 0.8 * sigma * (40.0 + 273.15) ** 3
    )


def test_radiation_parameter_updates(boundary_field):
    item = SolidBodySurfaceRadiation(boundary_field, 0.8, 20.0)
    item["emissivity"].update(0.5)
    item["temperature"].update(25.0)
    item.assemble.matrix()
    assert item.results.emissivity == 0.5
    assert item.results.temperature == 25.0
    np.testing.assert_allclose(
        item.results.radiation_coefficient, 4 * 0.5 * sigma * (30.0 + 273.15) ** 3
    )


def test_surface_items_in_felupe_job():
    mesh = fem.Rectangle(n=(3, 3))
    region = fem.RegionQuad(mesh)
    temperature = fem.Field(region, dim=1, values=30.0)
    field = temperature.as_container()
    boundary = fem.RegionQuadBoundary(mesh, mask=mesh.y == 1.0)
    boundary_field = fem.Field(boundary, dim=1).as_container()
    solid = fem.thermal.SolidBodyThermal(
        field, mass_density=1400.0, specific_heat_capacity=1000.0,
        time_step=720.0, thermal_conductivity=1.0,
    )
    convection = SolidBodySurfaceConvection(boundary_field, 5.0, 20.0)
    radiation = SolidBodySurfaceRadiation(boundary_field, 0.8, 20.0)
    time = fem.mechanics.TimeStep([solid, convection, radiation])
    step = fem.Step(
        items=[time, solid, convection, radiation],
        ramp={
            time: [0.0, 720.0],
            convection: [20.0, 25.0],
            radiation["temperature"]: [20.0, 25.0],
            radiation["emissivity"]: [0.8, 0.6],
        },
        boundaries=fem.BoundaryDict(
            bottom=fem.Boundary(temperature, fy=0, value=30.0)
        ),
    )
    fem.Job(steps=[step]).evaluate(verbose=False)

    assert convection.results.temperature == 25.0
    assert radiation.results.temperature == 25.0
    assert radiation.results.emissivity == 0.6
    assert np.isfinite(temperature.values).all()
    assert np.isfinite(radiation.results.radiation_coefficient).all()
