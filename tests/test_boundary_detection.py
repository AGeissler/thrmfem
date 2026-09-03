import numpy as np

from thrmfem.func_base import boundary_mask_for_mesh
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
    geometry = {
        "type": "wall",
        "xmin": 0.0,
        "ymin": 0.0,
        "dx": [0.2],
        "dy": [0.1, 0.1, 0.1],
        "material_matrix": np.array([[np.nan], [1], [np.nan]], dtype=float),
    }
    mesh = _make_mesh_for_geometry(geometry)

    outside = boundary_mask_for_mesh(mesh, axis='x', side='min', geometry=geometry)
    inside = boundary_mask_for_mesh(mesh, axis='x', side='max', geometry=geometry)
    outside_points = mesh.points[outside]
    inside_points = mesh.points[inside]

    assert np.any(np.isclose(outside_points[:, 1], 0.1))
    assert np.any(np.isclose(inside_points[:, 1], 0.2))
    assert not np.any(np.isclose(outside_points[:, 1], geometry["ymin"]))
    assert not np.any(np.isclose(inside_points[:, 1], geometry["ymin"] + np.sum(geometry["dy"])))
    assert not np.array_equal(outside, inside)
