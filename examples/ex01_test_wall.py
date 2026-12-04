# SPDX-FileCopyrightText: 2026 Achim Geissler <achim.geissler@acatalepsy.ch>
#
# SPDX-License-Identifier: GPL-3.0-or-later

r"""
Simple test wall construction
=============================

.. topic:: Set up and run simple construction.

   * use :func:`~thrmfem.func_utility.visualize_model_colored` to show the model
     geometry and materials.

   * use :func:`~thrmfem.func_base.build_felupe_model` to set up FEM model based on
     :py:func:`thrmfem.load_data.fem_models` entry using default parameters

   * use :func:`~thrmfem.func_base.felupe_solver` to run model in mode 'steady-state'
     and in mode 'transient', both using default parameters

   * access :py:func:`thrmfem.load_data.the_db` for comparison values calculated
     according to 'ISO 13786' using `pyiso13786 <https://pyiso13786.readthedocs.io/>`_

   * use :func:`~thrmfem.func_utility.postprocess` to analyse transient result values
     for 24 h internal surface thermal capacity


This example describes a simple construction system. It is first used to compare
steady-state heat flux against one-dimensional U-value based calculation. The example
also shows how to extract data from the embedded 'ISO 13786' (``pyiso13786`` package)
example value database which is used as reference.

The simple construction system is then used to compare FEM-based 24 h surface thermal
capacity with and without taking surface heat transfer into account. Again, the reference
is taken from the 'ISO 13786' (`pyiso13786 <https://pyiso13786.readthedocs.io/>`_ package)
example value database.

Surface heat transfer is modelled with a bulk approach for convection and radiation.

"""
import thrmfem as thf

# %%
# Set construction
# ----------------
#
# Set and show construction case from :py:func:`thrmfem.load_data.fem_models`.
CON_NAME = "test_wall"

thf.visualize_model_colored(CON_NAME, merge=False).show()

# %%
# Create model
# ------------
#
# Create the model including the surface heat transfer coefficients (the default).
flp_model = thf.build_felupe_model(CON_NAME)


# %%
# Run steady-state
# ----------------
#
# Run steady-state FEM calculation and extract final heat flux.
#
# .. note::
#    In method :py:func:`thrmfem.func_base.felupe_solver` the temperature difference
#    for 'steady-state' is set to :math:`\Delta\theta=10 K`.
#
flx_dat, res_df, dt = thf.felupe_solver(flp_model, transient=False)

final = res_df[-1:]

q_fem = abs(final['q_int_avg (W/m2)'].values[0])


# %%
# Steady-state validation
# -----------------------
#
# Compare steady-state result against 1d calculation.
#
# .. note::
#    The construction 'test_wall' in :py:func:`thrmfem.load_data.fem_models` corresponds
#    to the construction 'FElupe_test' in :py:func:`thrmfem.load_data.the_db`. The
#    construction is defined as 'partition', i.e. :math:`R_{si}=R_{se}=0.13 m^2 K/W`.
#
q_ref = thf.the_db.constructions['FElupe_test'].thermal_transmittance()*10

print(f"q_ref = {round(q_ref, 3)} W/m^2\n",
      f"q_fem = {round(q_fem, 3)} W/m^2\n",
      f"div = {round(100*(q_fem/q_ref-1),1)} %"
      )


# %%
# Run transient
# -------------
#
# Run transient FEM calculation w/ and w/o heat transfer coefficients and postprocess
# both result sets using the simple package postprocessing method
# :py:func:`thrmfem.func_utility.postprocess`.
flp_model_no_h = thf.build_felupe_model(CON_NAME, with_h=False)

flx_dat, res_df, dt = thf.felupe_solver(flp_model)
flx_dat_no_h, res_df_no_h, _ = thf.felupe_solver(flp_model_no_h)

the_result = thf.postprocess(CON_NAME, res_df, dt)
the_result_no_h = thf.postprocess(CON_NAME, res_df_no_h, dt)


# %%
# Transient validation
# --------------------
#
# Gather result values from the ISO 13786 (``pyiso13786`` package) example values and
# 'thrmFEM' and summarise in a simple table.
#
ci_iso_no_h = thf.the_db.constructions['FElupe_test'].internal_area_heat_capacity(Rs=False)
ce_iso_no_h = thf.the_db.constructions['FElupe_test'].external_area_heat_capacity(Rs=False)
ci_iso = thf.the_db.constructions['FElupe_test'].internal_area_heat_capacity()
ce_iso = thf.the_db.constructions['FElupe_test'].external_area_heat_capacity()

ci = the_result[CON_NAME]["c_int Wh/m2"]
ce = the_result[CON_NAME]["c_ext Wh/m2"]
ci_no_h = the_result_no_h[CON_NAME]["c_int Wh/m2"]
ce_no_h = the_result_no_h[CON_NAME]["c_ext Wh/m2"]

print("Construction 'test_wall'/'FElupe_test'")
print("w/o heat transfer, Wh/(m2 K)")
print("Case\tISO 13786\tthrmFEM\tdivergence (%)")
print(f"c_i:\t{round(ci_iso_no_h, 2)}\t\t{round(ci_no_h, 2)}\t{round(100*(ci_no_h/ci_iso_no_h-1), 1)}")
print(f"c_e:\t{round(ce_iso_no_h, 2)}\t\t{round(ce_no_h, 2)}\t{round(100*(ce_no_h/ce_iso_no_h-1), 1)}")

print("\nw/ heat transfer, Wh/(m2 K)")
print("Case\tISO 13786\tthrmFEM\tdivergence (%)")
print(f"c_i:\t{round(ci_iso, 2)}\t\t{round(ci, 2)}\t{round(100*(ci/ci_iso-1), 1)}")
print(f"c_e:\t{round(ce_iso, 2)}\t\t{round(ce, 2)}\t{round(100*(ce/ce_iso-1), 1)}")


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
