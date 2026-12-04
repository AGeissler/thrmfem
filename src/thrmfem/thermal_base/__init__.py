# -*- coding: utf-8 -*-
# SPDX-FileCopyrightText: 2026 Achim Geissler <achim.geissler@acatalepsy.ch>
#
# SPDX-License-Identifier: GPL-3.0-or-later

"""
Thermal domain extensions for thrmfem.

This module extends felupe's core thermal classes with additional functionality
for detailed thermal analysis, particularly for modeling thermally activated
building slabs (TABS) and advanced surface heat transfer mechanisms.

Core thermal classes (imported from felupe)
-------------------------------------------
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
    Radiative heat transfer based on the Stefan-Boltzmann law, with the
    radiation coefficient available in the results object.

Notes
-----
The core thermal classes (SolidBodyThermal, SolidBodyHeatFlux,
SolidBodySurfaceHeatTransfer) are imported from felupe's thermal module to
avoid code duplication.

TimeStep is imported from felupe.mechanics.

The convection and radiation implementations share their assembly mechanics;
their heat flux and tangent calculations remain specific to each mechanism.

For free convection calculations based on empirical correlations, see
:class:`thrmfem.FreeConvection`.
"""

# Import core thermal classes from felupe.
from felupe.thermal import (
    SolidBodyHeatFlux,
    SolidBodySurfaceHeatTransfer,
    SolidBodyThermal,
)

# Import TimeStep.
from felupe.mechanics import TimeStep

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
