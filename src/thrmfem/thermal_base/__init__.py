# -*- coding: utf-8 -*-
"""
Thermal domain extensions for thrmfem.

This module extends felupe's core thermal classes with additional functionality
for detailed thermal analysis, particularly for modeling thermally activated
building slabs (TABS) and advanced surface heat transfer mechanisms.

Core thermal classes (imported from felupe)
--------------------------------------------
SolidBodyThermal
    Thermal properties and behavior of a solid body material.
SolidBodyHeatFlux
    Heat flux boundary condition on the surface of a thermal solid body.
SolidBodySurfaceHeatTransfer
    Surface heat transfer with a constant transfer coefficient.
TimeStep
    Time stepping for transient thermal analysis.

Extended classes (thrmfem-specific)
-----------------------------------
SolidBodySurfaceConvection
    Convective heat transfer with temperature-dependent convection coefficient.
SolidBodySurfaceRadiation
    Radiative heat transfer based on Stefan-Boltzmann law.

Notes
-----
The core thermal classes (SolidBodyThermal, SolidBodyHeatFlux,
SolidBodySurfaceHeatTransfer) are imported from felupe's thermal module to
avoid code duplication. TimeStep is imported from felupe.mechanics (felupe
12.1.2+) or felupe.thermal (earlier versions).

Only extensions and new functionality specific to thrmfem are defined in this
module.

For free convection calculations based on empirical correlations, see
:class:`thrmfem.FreeConvection`.
"""

# Import core thermal classes from felupe
from felupe.thermal import (
    SolidBodyHeatFlux,
    SolidBodySurfaceHeatTransfer,
    SolidBodyThermal,
)

# Import TimeStep from the correct location
# (felupe 12.1.2+ moved it to mechanics, earlier versions had it in thermal)
try:
    from felupe.mechanics import TimeStep
except ImportError:
    from felupe.thermal import TimeStep

# Import thrmfem-specific extensions
from ._solidbody_surface_convection import SolidBodySurfaceConvection
from ._solidbody_surface_radiation import SolidBodySurfaceRadiation

__all__ = [
    "SolidBodyThermal",
    "SolidBodyHeatFlux",
    "SolidBodySurfaceHeatTransfer",
    "SolidBodySurfaceConvection",
    "SolidBodySurfaceRadiation",
    "TimeStep",
]
