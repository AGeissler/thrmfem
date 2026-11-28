# SPDX-FileCopyrightText: 2026 Achim Geissler <achim.geissler@acatalepsy.ch>
#
# SPDX-License-Identifier: GPL-3.0-or-later

from . import (
    thermal_base
)
from .__about__ import __version__

__all__ = [
    "the_db",
    "fem_models",
    "merge_blocks",
    "visualize_model_colored",
    "plot_boundary_lines",
    "write_felupe_model_to_vtk",
    "bell_grid_tester",
    "harmonic_amplitude",
    "postprocess",
    "crangf",
    "find_replacement_specific_heat",
    "symmetric_bell_grid",
    "build_felupe_model",
    "felupe_solver",
    "ThermalDataCollectorPlugin",
    "plot",
    "PipeLayer",
    "SlabData",
    "SlabMeshContainer",
    "SlabBoundaryConditions",
    "get_package_data_dir",
    "get_user_data_dir",
    "create_user_data_dir",
    "get_all_data_dirs",
    "find_data_file",
    "FreeConvection",
    "SolidBodyHeatFlux",
    "SolidBodySurfaceHeatTransfer",
    "SolidBodySurfaceConvection",
    "SolidBodySurfaceRadiation",
    "SolidBodyThermal",
    "TimeStep",
]


def __getattr__(name):
    if name in {"SolidBodyHeatFlux", "SolidBodySurfaceHeatTransfer",
                "SolidBodySurfaceConvection", "SolidBodySurfaceRadiation",
                "SolidBodyThermal", "TimeStep"}:
        from .thermal_base import (
            SolidBodyHeatFlux,
            SolidBodySurfaceHeatTransfer,
            SolidBodySurfaceConvection,
            SolidBodySurfaceRadiation,
            SolidBodyThermal,
            TimeStep,
        )
        return {
            "SolidBodyHeatFlux": SolidBodyHeatFlux,
            "SolidBodySurfaceHeatTransfer": SolidBodySurfaceHeatTransfer,
            "SolidBodySurfaceConvection": SolidBodySurfaceConvection,
            "SolidBodySurfaceRadiation": SolidBodySurfaceRadiation,
            "SolidBodyThermal": SolidBodyThermal,
            "TimeStep": TimeStep,
        }[name]
    if name in {"FreeConvection"}:
        from ._free_convection import FreeConvection
        return {
            "FreeConvection": FreeConvection
        }[name]
    if name in {"the_db", "fem_models"}:
        from .load_data import the_db, fem_models
        return {
            "the_db": the_db,
            "fem_models": fem_models
        }[name]
    if name in {"merge_blocks", "visualize_model_colored", "plot_boundary_lines",
                "write_felupe_model_to_vtk", "bell_grid_tester", "harmonic_amplitude",
                "postprocess", "crangf", "find_replacement_specific_heat"}:
        from .func_utility import (
            merge_blocks, visualize_model_colored,
            plot_boundary_lines,
            write_felupe_model_to_vtk,
            bell_grid_tester,
            harmonic_amplitude,
            postprocess,
            crangf,
            find_replacement_specific_heat
        )
        return {
            "merge_blocks": merge_blocks,
            "visualize_model_colored": visualize_model_colored,
            "plot_boundary_lines": plot_boundary_lines,
            "write_felupe_model_to_vtk": write_felupe_model_to_vtk,
            "bell_grid_tester": bell_grid_tester,
            "harmonic_amplitude": harmonic_amplitude,
            "postprocess": postprocess,
            "crangf": crangf,
            "find_replacement_specific_heat": find_replacement_specific_heat
        }[name]
    if name in {"symmetric_bell_grid", "build_felupe_model", "felupe_solver", "plot",
                "ThermalDataCollectorPlugin"}:
        from .func_base import (symmetric_bell_grid, build_felupe_model, felupe_solver,
                                plot, ThermalDataCollectorPlugin)
        return {
            "symmetric_bell_grid": symmetric_bell_grid,
            "build_felupe_model": build_felupe_model,
            "felupe_solver": felupe_solver,
            "ThermalDataCollectorPlugin": ThermalDataCollectorPlugin,
            "plot": plot,
        }[name]
    if name in {"PipeLayer", "SlabData", "SlabMeshContainer", "SlabBoundaryConditions", "SlabFemModel"}:
        from .func_tabs import (
            PipeLayer,
            SlabData,
            SlabMeshContainer,
            SlabBoundaryConditions,
            SlabFemModel
        )
        return {"PipeLayer": PipeLayer,
                "SlabData": SlabData,
                "SlabMeshContainer": SlabMeshContainer,
                "SlabBoundaryConditions": SlabBoundaryConditions,
                "SlabFemModel": SlabFemModel
                }[name]
    if name in {"get_package_data_dir", "get_user_data_dir", "create_user_data_dir",
                "get_all_data_dirs", "find_data_file"}:
        from .data_manager import (
            get_package_data_dir,
            get_user_data_dir,
            create_user_data_dir,
            get_all_data_dirs,
            find_data_file,
        )
        return {
            "get_package_data_dir": get_package_data_dir,
            "get_user_data_dir": get_user_data_dir,
            "create_user_data_dir": create_user_data_dir,
            "get_all_data_dirs": get_all_data_dirs,
            "find_data_file": find_data_file,
        }[name]
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
