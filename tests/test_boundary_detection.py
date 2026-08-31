import numpy as np

from thrmfem.func_base import boundary_mask_for_mesh
from thrmfem.load_data import fem_models


def _make_mesh_for(system_name):
    import felupe as fp
    from thrmfem.func_base import symmetric_bell_grid, smooth_growth

    cn_sys = fem_models[system_name]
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


def test_ribbed_ceiling_boundary_ignores_model_edges_for_axis_y():
    geometry = fem_models["ribbed_ceiling_cmu"]
    mesh = _make_mesh_for("ribbed_ceiling_cmu")

    boundary = boundary_mask_for_mesh(mesh, axis='y', geometry=geometry)
    x_values = mesh.points[boundary, 0]
    y_values = mesh.points[boundary, 1]

    assert np.any(np.isclose(y_values, geometry["ymin"]))
    assert np.any(np.isclose(y_values, geometry["ymin"] + np.sum(geometry["dy"])))
    assert not np.any(np.isclose(x_values, geometry["xmin"]))
    assert not np.any(np.isclose(x_values, geometry["xmin"] + np.sum(geometry["dx"])))


def test_wall_boundary_ignores_model_edges_for_axis_x():
    geometry = fem_models["test_wall"]
    mesh = _make_mesh_for("test_wall")

    boundary = boundary_mask_for_mesh(mesh, axis='x', geometry=geometry)
    x_values = mesh.points[boundary, 0]
    y_values = mesh.points[boundary, 1]

    assert np.any(np.isclose(x_values, geometry["xmin"]))
    assert np.any(np.isclose(x_values, geometry["xmin"] + np.sum(geometry["dx"])))
    assert not np.any(np.isclose(y_values, geometry["ymin"]))
    assert not np.any(np.isclose(y_values, geometry["ymin"] + np.sum(geometry["dy"])))
