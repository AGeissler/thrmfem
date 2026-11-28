# SPDX-FileCopyrightText: 2026 Achim Geissler <achim.geissler@acatalepsy.ch>
#
# SPDX-License-Identifier: GPL-3.0-or-later

from types import SimpleNamespace

import felupe as fem
import numpy as np
import pytest

import thrmfem as thf
from thrmfem import func_base


def test_model_fluxes_and_named_measurements(monkeypatch):
    fields = [object(), object()]
    stresses = [np.arange(6).reshape(1, 2, 3), np.arange(6, 12).reshape(1, 2, 3)]
    materials = [
        SimpleNamespace(evaluate=SimpleNamespace(stress=lambda field, stress=stress: [stress]))
        for stress in stresses
    ]
    selections = [[1, 2], [3, 4], []]
    monkeypatch.setattr(
        func_base, "boundary_flux",
        lambda material, selection: np.array([selection]),
    )
    model = {
        "materials": materials,
        "field_list": fields,
        "boundary_flux_selection": selections,
    }
    collector = thf.ThermalDataCollectorPlugin(
        model, measurements={"substep": lambda context, state: state.substepnumber}
    )
    for substep in range(2):
        collector.after_substep(None, SimpleNamespace(substepnumber=substep))

    assert collector.results["substep"] == [0, 1]
    for i, stress in enumerate(stresses):
        np.testing.assert_array_equal(collector.results[i][0], stress[0].T)
        assert len(collector.results[i]) == 2
    np.testing.assert_array_equal(collector.results[2][0], [1, 2])
    np.testing.assert_array_equal(collector.results[3][0], [3, 4])
    assert collector.results[4][0].shape == (0,)


def test_measurement_failure_does_not_append_partial_substep():
    def fail(context, state):
        raise RuntimeError("measurement failed")

    collector = thf.ThermalDataCollectorPlugin(
        measurements={"first": lambda context, state: 1, "failed": fail}
    )
    with pytest.raises(RuntimeError, match="measurement failed"):
        collector.after_substep(None, None)
    assert collector.results == {"first": [], "failed": []}


@pytest.mark.parametrize("measurements", [{1: lambda c, s: 0}, {"invalid": 1}])
def test_invalid_measurements_are_rejected(measurements):
    with pytest.raises(ValueError, match="string names to callables"):
        thf.ThermalDataCollectorPlugin(measurements=measurements)


def test_collector_in_felupe_job():
    mesh = fem.Rectangle(b=(1.0, 0.25), n=(3, 3))
    region = fem.RegionQuad(mesh)
    temperature = fem.Field(region, dim=1, values=30.0)
    field = fem.FieldContainer([temperature])
    boundary_region = fem.RegionQuadBoundary(mesh, mask=mesh.y == mesh.y.max())
    boundary_field = fem.Field(boundary_region, dim=1).as_container()
    solid = thf.SolidBodyThermal(
        field=field, mass_density=1400.0, specific_heat_capacity=1000.0,
        time_step=720.0, thermal_conductivity=1.0,
    )
    convection = thf.SolidBodySurfaceConvection(
        field=boundary_field, convection_coefficient=np.vectorize(
            thf.FreeConvection(5, 5, "top").hc_fun
        ), temperature=20.0,
    )
    time = thf.TimeStep([solid, convection])
    ramp = {time: [0.0, 720.0, 1440.0], convection: [15.0, 20.0, 25.0]}
    step = fem.Step(
        items=[time, solid, convection], ramp=ramp,
        boundaries=fem.BoundaryDict(bottom=fem.Boundary(temperature, fy=0, value=30.0)),
    )
    collector = thf.ThermalDataCollectorPlugin(measurements={
        "time": lambda context, state: ramp[time][state.substepnumber],
        "air": lambda context, state: ramp[convection][state.substepnumber],
        "flux": lambda context, state: solid.heat_flux_boundary(region=boundary_region),
        "hc": lambda context, state: convection.results.convection_coefficient.mean(),
    })
    fem.Job(steps=[step], plugins=[collector]).evaluate(verbose=False)

    assert collector.results["time"] == ramp[time]
    assert collector.results["air"] == ramp[convection]
    assert len(collector.results["flux"]) == 3
    assert np.isfinite(collector.results["flux"]).all()
    assert np.isfinite(collector.results["hc"]).all()
