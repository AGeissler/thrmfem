# -*- coding: utf-8 -*-
# SPDX-FileCopyrightText: 2026 Andreas Dutzler <a.dutzler@gmail.com>
# SPDX-FileContributor: Achim Geissler <achim.geissler@acatalepsy.ch>
# Based on the FElupe implementation: https://github.com/adtzlr/felupe
#
# SPDX-License-Identifier: GPL-3.0-or-later

# This file is part of thrmFEM.
from scipy.constants import sigma

from ._solidbody_surface_base import _SolidBodySurfaceTransferBase


class SolidBodySurfaceRadiation(_SolidBodySurfaceTransferBase):
    r"""Long wave radiative heat transfer on the surface of a thermal solid body.

    Parameters
    ----------
    field : felupe.FieldContainer
        Field container with the temperature in °C as first field.
    emissivity : float
        Emissivity :math:`\varepsilon` of the surface (dimensionless,
        :math:`0 \le \varepsilon \le 1`).
    temperature : float
        The surrounding temperature :math:`\theta_{sur}` in °C.

    Notes
    -----
    This class represents a boundary condition for a thermal solid body, which
    is used to model long wave radiative heat transfer between the boundary of a
    solid material and a surrounding hemispherical body with an emissivity of
    :math:`\epsilon_{sur}` = 1.0 and temperature :math:`\theta_{sur}` in °C.

    The hemispherical long wave surface emissivity :math:`\epsilon` is used to
    define the corresponding solid surface property.

    The heat flux at the boundary is calculated according to Eq.
    :eq:`long-wave-radiation-flux` where 'T' denotes temperatures in K.

    ``results.radiation_coefficient`` is initially evaluated at the surrounding
    temperature. During active matrix assembly it is updated to the tangent
    coefficient :math:`4\epsilon\sigma_B T_s^3` at the surface temperature.
    
    .. math::
       :label: long-wave-radiation-flux

       q_r = \epsilon\,\sigma_B\,\left(T_s^4 - T_{sur}^4\right)

    ..  note:

        A thermal analysis must use temperatures in °C, if
        :class:`~thrmfem.thermal_base.SolidBodySurfaceRadiation` is included.

    Examples
    --------
    ..  pyvista-plot::

        >>> import felupe as fem
        >>> import thrmfem as thf
        >>> import numpy as np
        >>>
        >>> mesh = fem.Rectangle(n=11)
        >>> region = fem.RegionQuad(mesh)
        >>> temperature = fem.Field(region, dim=1, values=20.0)
        >>> field = fem.FieldContainer([temperature])
        >>>
        >>> region_radiation = fem.RegionQuadBoundary(mesh, mask=mesh.x == 1.0)
        >>> temperature_radiation = fem.Field(region_radiation, dim=1)
        >>> field_radiation = fem.FieldContainer([temperature_radiation])
        >>>
        >>> boundaries = fem.BoundaryDict(
        ...     left=fem.Boundary(temperature, fx=0, value=20.0),
        ... )
        >>>
        >>> solid = thf.thermal_base.SolidBodyThermal(
        ...     field=field,
        ...     mass_density=1400.0,  # kg / m^3
        ...     specific_heat_capacity=1000.0,  # J / (kg K)
        ...     time_step=720.0,  # s
        ...     thermal_conductivity=1.0,  # W / (m K)
        ... )
        >>> radiation = thf.thermal_base.SolidBodySurfaceRadiation(
        ...     field=field_radiation,
        ...     emissivity=0.8,
        ...     temperature=20.0,  # °C
        ... )
        >>> time = thf.thermal_base.TimeStep([solid])
        >>> table = fem.math.linsteps([0, 1], num=15)
        >>> air_temperature = fem.math.linsteps([20, 40], num=15)  # air temperature
        >>> emissivity = fem.math.linsteps([0.6, 0.8], num=15)  # a value between 0 ... 1
        >>> ramp = {
        ...     time: 18000 * table,  # five hours
        ...     radiation["temperature"]: air_temperature,
        ...     radiation["emissivity"]: emissivity,
        ... }
        >>> step = fem.Step(
        ...     items=[time, solid, radiation], ramp=ramp, boundaries=boundaries
        ... )
        >>> job = fem.Job(steps=[step]).evaluate()
        >>>
        >>> mesh.view(
        ...     point_data={"Temperature in °C": temperature.values}
        ... ).plot("Temperature in °C").show()

    See Also
    --------
    thrmfem.thermal_base.TimeStep : A time step item.
    thrmfem.thermal_base.SolidBodyThermal : A thermal solid body for heat conduction.

    """

    def __init__(self, field, emissivity, temperature):
        super().__init__(field, temperature)
        self.results.emissivity = emissivity
        self.results.radiation_coefficient =\
                          4 * emissivity * sigma * (temperature + 273.15) ** 3

        self._sigma = sigma  # Stefan-Boltzmann constant

    def _update_emissivity(self, emissivity):
        self.results.emissivity = emissivity

    def _surface_flux(self, temperature):
        return (
            -self.results.emissivity
            * self._sigma
            * ((temperature + 273.15) ** 4 - (self.results.temperature + 273.15) ** 4)
        )

    def _surface_tangent(self):
        temperature = self.field.extract(grad=False)[0]
        self.results.radiation_coefficient = (
            4 * self.results.emissivity * self._sigma * (temperature + 273.15) ** 3
        )
        return self.results.radiation_coefficient
