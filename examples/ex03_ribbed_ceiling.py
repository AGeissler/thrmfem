# SPDX-FileCopyrightText: 2026 Achim Geissler <achim.geissler@acatalepsy.ch>
#
# SPDX-License-Identifier: GPL-3.0-or-later

r"""
Ribbed ceiling construction
===========================

.. topic:: Set up and run ribbed ceiling construction.

   * use :func:`~thrmfem.func_utility.visualize_model_colored`

   * use :func:`~thrmfem.func_base.build_felupe_model` using default parameters

   * use :func:`~thrmfem.func_utility.plot_boundary_lines`

   * use :func:`~thrmfem.func_base.felupe_solver` using default parameters

   * use :func:`~thrmfem.func_utility.postprocess`

   * evaluate 24 h internal surface thermal capacity


This example describes a ribbed ceiling construction system.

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
# Set and show demo/validation case from :py:func:`thrmfem.load_data.fem_models`.
CON_NAME = "ribbed_ceiling_cmu"

thf.visualize_model_colored(CON_NAME, merge=False).show()

# %%
# Create model
# ------------
#
# Create model and show boundary lines for checking.
flp_model = thf.build_felupe_model(CON_NAME)

thf.plot_boundary_lines(flp_model['mesh'],
                        flp_model['boundary_list'][0],
                        flp_model['boundary_list'][1]).show()

# %%
# Run case
# --------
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
the_result = thf.postprocess(CON_NAME, res_df, dt)

print(f"c_i = {the_result[CON_NAME]['c_int Wh/m2']} Wh/(m2 K)")
