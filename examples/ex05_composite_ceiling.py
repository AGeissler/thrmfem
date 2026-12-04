# SPDX-FileCopyrightText: 2026 Achim Geissler <achim.geissler@acatalepsy.ch>
#
# SPDX-License-Identifier: GPL-3.0-or-later

r"""
Composite ceiling construction
==============================

.. topic:: Find replacement single-material layer values for composite ceiling construction.

   * use :func:`~thrmfem.func_utility.visualize_model_colored`

   * use :func:`~thrmfem.func_base.build_felupe_model` with parameters reducing computational cost

   * use :func:`~thrmfem.func_base.felupe_solver` with parameters consistent with short run times

   * use :func:`~thrmfem.func_utility.postprocess`

   * find value of :math:`c_p` for replacement single-material layer


This example describes a composite ceiling construction system for which a single-layer
replacement material is needed. The replacement material is to be used in a transient
building simulation model.

"""
import numpy as np

import thrmfem as thf
import pyiso13786 as iso

# %%
# Set construction
# ----------------
#
# Set and show construction case from :py:func:`thrmfem.load_data.fem_models`.
CON_NAME = "composite_ceiling"

thf.visualize_model_colored(CON_NAME, merge=False).show()

# %%
# Create model
# ------------
#
# Create the model. For the described purpose, not including the surface heat transfer
# coefficients seems prudent. A coarse uniform mesh keeps this example quick to run;
# refine it for applications requiring higher accuracy.
flp_model = thf.build_felupe_model(CON_NAME, with_h=False, uniform_subdivisions=5)

# %%
# Run steady-state
# ----------------
#
# Run steady-state FEM calculation. Set replacement layer thickness d to construction
# value and material property :math:`\lambda` to derived "average thermal conductivity"
# for the composite construction. 
# A 24-minute time step is sufficient for this illustrative calculation.
flx_dat, res_df, dt = thf.felupe_solver(flp_model, transient=False, num_days=3,
                                        tstep=1440)

final = res_df[-1:]

d = sum(thf.fem_models[CON_NAME].get('dy', ()))  # m
lam = round(abs(final['q_int_avg (W/m2)'].values[0])*d/10,4)

print(f"Average thermal conductivity found: lam = {lam} W/(m K).")

# %%
# Run transient
# -------------
#
# Run transient FEM calculation.
flx_dat, res_df, dt = thf.felupe_solver(flp_model, tstep=1440)


# %%
# Temperature distribution
# ------------------------
#
# View the temperature distribution at the end of the transient calculation.
plotter = None
for fld in flp_model['field_list']:
    plotter = thf.plot(fld, flp_model['field'], flp_model['temperature'],
                       _plotter=plotter)

plotter.show()

# %%
# Replacement material thermal capacity
# -------------------------------------
#
# Calculate internal surface thermal capacity according to the ISO 13786 method using
# the [krec_berechnung_2007]_ approach for a 24 h period. Use this to calculate the
# replacement value of :math:`c_p` for an equivalent single-layer material (again see
# [krec_berechnung_2007]_). Set replacement layer material property :math:`\rho` to an
# average of materials comprising the main body of the composite construction.
the_result = thf.postprocess(CON_NAME, res_df, dt)

rho = 0.5*(700 + 2200)  # kg/m^3
chi = the_result[CON_NAME]['c_int Wh/m2']
cp = thf.find_replacement_specific_heat(chi, d, lam, rho)  # J/(kg K)

print(f"c_i = {the_result[CON_NAME]['c_int Wh/m2']} Wh/(m2 K)\n",
      f"cp = {cp} J/(kg K)")

# %%
# Compare result
# --------------
#
# Using the ``pyiso13786`` package, calculate internal thermal capacity for the
# single-layer material derived.
new_mat = iso.Material("layer-mat", lam, 10, rho, cp)
new_lay = iso.Layer("layer", d, new_mat)
new_con = iso.Construction("single-layer", [new_lay], 'ceiling')

ci_ref  =np.round(new_con.internal_area_heat_capacity(Rs=False), decimals=3)

print(f"c_i_ISO = {ci_ref} Wh/(m2 K).")
