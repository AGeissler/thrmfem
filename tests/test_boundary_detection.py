# SPDX-FileCopyrightText: 2026 Achim Geissler <achim.geissler@acatalepsy.ch>
#
# SPDX-License-Identifier: GPL-3.0-or-later

import numpy as np
import pytest

from thrmfem.func_base import boundary_mask_for_mesh, build_felupe_model, symmetric_bell_grid
from thrmfem.load_data import fem_models


def _make_mesh_for_geometry(cn_sys):
    import felupe as fp
    from thrmfem.func_base import symmetric_bell_grid, smooth_growth

    xse = [cn_sys["xmin"]] + list(np.round(np.cumsum(cn_sys["dx"]), 5))
    yse = [cn_sys["ymin"]] + list(np.round(np.cumsum(cn_sys["dy"]), 5))
    mesh_list = []
    for x_idx, (x0, x1) in enumerate(zip(xse[:-1], xse[1:])):
        for y_idx, (y0, y1) in enumerate(zip(yse[:-1], yse[1:])):
            mat_idx = cn_sys["material_matrix"].T[x_idx][y_idx]
            if np.isnan(mat_idx):
                continue

            x = symmetric_bell_grid(
                x0,
                x1,
                (x1 - x0) / 40,
                (x1 - x0) / 10,
                growth_type="polynomial3",
                poly_power=3.0,
                growth_func=smooth_growth(1),
            )
            y = symmetric_bell_grid(
                y0,
                y1,
                (y1 - y0) / 40,
                (y1 - y0) / 10,
                growth_type="polynomial3",
                poly_power=3.0,
                growth_func=smooth_growth(1),
            )
            mesh_list.append(fp.mesh.Grid(x, y))
    return fp.MeshContainer(mesh_list, merge=True).stack()


def _make_mesh_for(system_name):
    return _make_mesh_for_geometry(fem_models[system_name])


def test_ribbed_ceiling_boundary_ignores_model_edges_for_axis_y():
    geometry = fem_models["ribbed_ceiling_cmu"]
    mesh = _make_mesh_for("ribbed_ceiling_cmu")

    inside = boundary_mask_for_mesh(mesh, axis='y', side='min', geometry=geometry)
    outside = boundary_mask_for_mesh(mesh, axis='y', side='max', geometry=geometry)
    inside_points = mesh.points[inside]
    outside_points = mesh.points[outside]

    assert np.any(np.isclose(inside_points[:, 0], 0.15))
    assert np.any(np.isclose(outside_points[:, 0], 0.45))
    assert not np.any(np.isclose(inside_points[:, 0], geometry["xmin"]))
    assert not np.any(np.isclose(outside_points[:, 0], geometry["xmin"] + np.sum(geometry["dx"])))
    assert np.sum(inside) != np.sum(outside)
    assert not np.array_equal(inside, outside)


def test_wall_boundary_ignores_model_edges_for_axis_x():
    geometry = fem_models["test_wall"]
    mesh = _make_mesh_for("test_wall")

    outside = boundary_mask_for_mesh(mesh, axis='x', side='min', geometry=geometry)
    inside = boundary_mask_for_mesh(mesh, axis='x', side='max', geometry=geometry)
    outside_points = mesh.points[outside]
    inside_points = mesh.points[inside]

    assert np.any(np.isclose(outside_points[:, 0], geometry["xmin"]))
    assert np.any(np.isclose(inside_points[:, 0], geometry["xmin"] + np.sum(geometry["dx"])))
    assert not np.array_equal(outside, inside)


@pytest.mark.parametrize("divisors", [(40, 10), (16, 4)])
def test_model_bell_grid_uses_requested_divisors(divisors):
    initial_divisor, max_divisor = divisors
    kwargs = {} if divisors == (40, 10) else {
        "initial_divisor": initial_divisor, "max_divisor": max_divisor,
    }
    model = build_felupe_model("test_wall", **kwargs)
    mesh = model["mesh_list"][0]
    for coordinates, length in ((mesh.points[:, 0], np.float64(0.05)),
                                (mesh.points[:, 1], np.float64(0.2))):
        expected = symmetric_bell_grid(
            0, length, length / initial_divisor, length / max_divisor,
            growth_type="polynomial3", poly_power=3.0,
        )
        np.testing.assert_allclose(np.unique(coordinates), expected)


@pytest.mark.parametrize("subdivisions", [1, 3])
def test_uniform_grid_is_conforming_and_has_requested_subdivisions(subdivisions):
    model = build_felupe_model("composite_ceiling", with_h=False,
                               uniform_subdivisions=subdivisions)
    assert len(model["mesh"].cells) == 7 * 8 * subdivisions**2
    assert len(model["mesh"].points) == (7 * subdivisions + 1) * (8 * subdivisions + 1)
    for mesh in model["mesh_list"]:
        for axis in (0, 1):
            coordinates = np.unique(mesh.points[:, axis])
            assert len(coordinates) == subdivisions + 1
            np.testing.assert_allclose(np.diff(coordinates), np.diff(coordinates)[0])
    assert all(len(lengths) > 0 for lengths in model["boundary_edge_lengths"])


def test_bell_grid_omits_zero_width_central_element():
    points = symmetric_bell_grid(
        0, 0.05, 0.05 / 16, 0.05 / 4, growth_type="polynomial3", poly_power=3,
    )
    assert np.all(np.diff(points) > 0)
    np.testing.assert_allclose(points, 0.05 - points[::-1], atol=1e-14)


def test_uniform_grid_rejects_missing_boundary_edges(monkeypatch):
    geometry = dict(fem_models["composite_ceiling"])
    geometry.update(dx=[0.1], dy=[0.1], material_matrix=np.array([[0]]))
    monkeypatch.setitem(fem_models, "single_region_ceiling", geometry)
    with pytest.raises(ValueError, match="at least one selected edge"):
        build_felupe_model("single_region_ceiling", uniform_subdivisions=1)


@pytest.mark.parametrize("kwargs", [
    {"initial_divisor": 0},
    {"initial_divisor": 5, "max_divisor": 10},
    {"max_divisor": float("inf")},
    {"uniform_subdivisions": 0},
    {"uniform_subdivisions": 3.5},
    {"uniform_subdivisions": True},
])
def test_invalid_mesh_parameters_are_rejected(kwargs):
    with pytest.raises(ValueError):
        build_felupe_model("test_wall", **kwargs)
