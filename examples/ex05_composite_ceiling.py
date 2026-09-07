r"""
Composite ceiling construction
==============================

.. topic:: Find replacement single-material layer values for composite ceiling construction.

   * use :func:`~thrmfem.func_utility.visualize_model_colored`

   * use :func:`~thrmfem.func_base.build_felupe_model`

   * use :func:`~thrmfem.func_base.felupe_solver`

   * use :func:`~thrmfem.func_utility.postprocess`

   * find value of :math:`c_p` for replacement single-material layer


This example describes a composite ceiling construction system for which a single-layer
replacement material is needed. The replacement material is to be used in a transient
building simulation model.

Surface heat transfer is modelled with a bulk approach for convection and
radiation.

"""
import matplotlib.pyplot as plt
import numpy as np

import felupe as fem
import thrmfem as thf
import ISO_13786 as iso

# %%
# Set case
# --------
#
# Set and show demo/validation case from :py:func:`thrmfem.load_data.fem_models`.
CON_NAME = "composite_ceiling"

thf.visualize_model_colored(CON_NAME, merge=False).show()

# %%
# Create and run model
# --------------------
#
# Create the model and run FEM calculation.
flp_model = thf.build_felupe_model(CON_NAME)
flx_dat, res_df, dt = thf.felupe_solver(flp_model)

# %%
# Temperature distribution
# ------------------------
#
# View the temperature distribution at the end of the calculation.
plotter = None
for fld in flp_model['field_list']:
    plotter = thf.plot(fld, flp_model['field'], flp_model['temperature'],
                       _plotter=plotter)

plotter.show()

# %%
# Replacement material thermal capacity
# -------------------------------------
#
# Calculate internal surface thermal capacity according to ISO 13786 specifications for
# a 24 h period. Use this to calculate the replacement value of :math:`c_p` for an
# equivalent single-layer material. Set replacement layer thickness d and material
# properties :math:`\lambda` and :math:`\rho` to typical values of materials comprising
# the main body of the composite construction.
the_result = thf.postprocess(CON_NAME, res_df, dt)

d = 0.27  # m
lam = 0.5*(0.16 + 2.1)  # W/(m K)
rho = 0.5*(700 + 2200)  # kg/m^3
chi = the_result[CON_NAME]['c_int Wh/m2']
cp = thf.find_replacement_specific_heat(chi, 0.27, 1.5, 2100)  # J/(kg K)

print(f"c_i = {the_result[CON_NAME]['c_int Wh/m2']} Wh/(m2 K)\n",
      f"cp  = {cp} J/(kg K)")

# %%
# Compare result
# --------------
#
# Using 'ISO 13786', calculate internal thermal capacity for the single-layer
# material derived.
new_mat = iso.Material("layer-mat", lam, 10, rho, cp)
new_lay = iso.Layer("layer", d, new_mat)
new_con = iso.Construction("single-layer", [new_lay], 'ceiling')

print(f"c_i_ISO = {np.round(new_con.internal_area_heat_capacity(), decimals=3)} Wh/(m2 K)")
