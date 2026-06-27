# from .__about__ import __version__

__all__ = [
    "symmetric_bell_grid",
    "build_felupe_model",
    "felupe_solver",
    "PipeLayer",
    "SlabData",
]


def __getattr__(name):
    if name in {"symmetric_bell_grid", "build_felupe_model", "felupe_solver"}:
        from .func_base import symmetric_bell_grid, build_felupe_model, felupe_solver
        return {
            "symmetric_bell_grid": symmetric_bell_grid,
            "build_felupe_model": build_felupe_model,
            "felupe_solver": felupe_solver,
        }[name]
    if name in {"PipeLayer", "SlabData"}:
        from .func_tabs import PipeLayer, SlabData
        return {"PipeLayer": PipeLayer, "SlabData": SlabData}[name]
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
