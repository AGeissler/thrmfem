# SPDX-FileCopyrightText: 2026 Achim Geissler <achim.geissler@acatalepsy.ch>
#
# SPDX-License-Identifier: GPL-3.0-or-later

r"""
Wood-frame wall construction
============================

.. topic:: Set up and run wood-frame construction.

   * use :func:`~thrmfem.func_utility.visualize_model_colored`

   * use :func:`~thrmfem.func_base.build_felupe_model` using default parameters

   * use :func:`~thrmfem.func_base.felupe_solver` using default parameters

   * use :func:`~thrmfem.func_utility.postprocess`

   * evaluate 24 h internal surface thermal capacity


This example describes a wood-frame construction system.

Surface heat transfer is modelled with a bulk approach for convection and
radiation.

"""
import matplotlib.pyplot as plt
import numpy as np

import thrmfem as thf

# %%
# Set case
# --------
#
# Set demo/validation case from thf.fem_models.
CON_NAME = "wood-frame_18x60x250"

thf.visualize_model_colored(CON_NAME, merge=False).show()

# %%
# Create model an Run
# -------------------
flp_model = thf.build_felupe_model(CON_NAME)
flx_dat, res_df, dt = thf.felupe_solver(flp_model)

# %%
# Temperature distribution
# ------------------------
#
# View at the end of the simulation.
plotter = None
for fld in flp_model['field_list']:
    plotter = thf.plot(fld, flp_model['field'], flp_model['temperature'],
                       _plotter=plotter)

plotter.show()

# %%
# Internal surface thermal capacity
# ---------------------------------
#
# Calculate internal surface thermal capacity according to the ISO 13786 method using
# the [krec_berechnung_2007]_ approach.
#
# Reference value: wood-frame wall, HTflux: 6.465 Wh/(m2 K).

the_result = thf.postprocess(CON_NAME, res_df, dt)

print(f"c_i = {the_result[CON_NAME]['c_int Wh/m2']} Wh/(m2 K)")
