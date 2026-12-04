# -*- coding: utf-8 -*-
# SPDX-FileCopyrightText: 2026 Andreas Dutzler <a.dutzler@gmail.com>
# SPDX-FileContributor: Achim Geissler <achim.geissler@acatalepsy.ch>
# Based on the FElupe implementation: https://github.com/adtzlr/felupe
#
# SPDX-License-Identifier: GPL-3.0-or-later

import numpy as np
from scipy.sparse import csr_matrix

from felupe import IntegralForm
from felupe.mechanics import Assemble, Results, UpdateItem


class _SolidBodySurfaceTransferBase:
    """Shared assembly for specialized surface heat transfer items."""

    _inactive_matrix_uses_field_dtype = True

    def __init__(self, field, temperature):
        self.field = field
        self.time_step = None
        self.results = Results()
        self.results.temperature = temperature
        self.assemble = Assemble(
            vector=self._vector, matrix=self._matrix, multiplier=-1.0
        )

    def __getitem__(self, key):
        return UpdateItem(self, key)

    def update(self, temperature):
        self._update_temperature(temperature)

    def _update_temperature(self, temperature):
        self.results.temperature = temperature

    def _vector(self, field=None, **kwargs):
        if field is not None:
            self.field = field

        if self.time_step is not None and self.time_step == 0:
            return csr_matrix(
                ([0.0], ([0], [0])), shape=(1, 1),
                dtype=self.field[0].values.dtype,
            )

        temperature = self.field.extract(grad=False)[0]
        self.results.force = IntegralForm(
            fun=[self._surface_flux(temperature)],
            v=self.field,
            dV=self.field.region.dV,
            grad_v=[False],
        ).assemble(**kwargs)
        return self.results.force

    def _matrix(self, field=None, **kwargs):
        if field is not None:
            self.field = field

        if self.time_step is not None and self.time_step == 0:
            dtype = (
                self.field[0].values.dtype
                if self._inactive_matrix_uses_field_dtype
                else None
            )
            return csr_matrix(([0.0], ([0], [0])), shape=(1, 1), dtype=dtype)

        dim = self.field[0].dim
        fun = [
            -self._surface_tangent()
            * np.eye(dim, dtype=self.field[0].values.dtype).reshape(dim, dim, 1, 1)
        ]
        self.results.stiffness = IntegralForm(
            fun=fun,
            v=self.field,
            u=self.field,
            dV=self.field.region.dV,
            grad_v=[False],
            grad_u=[False],
        ).assemble(**kwargs)
        return self.results.stiffness

    def _surface_flux(self, temperature):
        raise NotImplementedError

    def _surface_tangent(self):
        raise NotImplementedError
