r"""
Simple test wall construction
=============================

.. topic:: Set up and run simple construction.

   * use :func:`~thrmfem.func_base.build_felupe_model`

   * use :func:`~thrmfem.func_base.felupe_solver`

   * use :func:`~thrmfem.func_utility.postprocess`

   * evaluate 24 h internal surface thermal capacity


This example describes a simple construction system.

Surface heat transfer is modelled with a bulk approach for convection and
radiation.

"""
import matplotlib.pyplot as plt
import numpy as np

import felupe as fem
import thrmfem as thf

# %%
# Set demo/validation case from thf.fem_models.
CON_NAME = "test_wall"
# CON_NAME = "wood-frame_18x60x250"
# CON_NAME = "ribbed_ceiling_cmu"

# %%
# Validation.
# Steady state check.
#     10/(0.05/0.04+0.15/1.7+0.015/.7)
#     Out[69]: 7.354758961681089
#

flp_model = thf.build_felupe_model(CON_NAME)
flx_dat, res_df, dt = thf.felupe_solver(flp_model)

the_result = thf.postprocess(CON_NAME, res_df, dt)

# "test_wall" (w/o heat transfer, Wh/(m2 K))
# ISO 13786/FElupe base/FElupe bell: c_i = 49.83/??/48.86 => d = ??/-1.9 %
#                                    c_e =  2.75/??/2.72 => d = ??/-1.1 %
#
# "test_wall" (w/ heat transfer, Wh/(m2 K))
# ISO 13786/FElupe base/FElupe bell: c_i = 19.35/??/20.96 => d = ??/+8.3 %
#                                    c_e =  2.55/??/2.77 => d = ??/+8.6 %
#
# "wood-frame_18x60x250"
# FElupe bell: c_e = c_i = 8.359 w/o heat transfer
# FElupe bell: c_e = c_i = 7.113 w/ heat transfer

plotter = None
for fld in flp_model['field_list']:
    plotter = thf.plot(fld, flp_model['field'], flp_model['temperature'],
                       _plotter=plotter)

plotter.show()

# if '__file__' in globals():
#     imgf = Path(__file__).resolve().parents[2] / 'docs' / '_static'
# else:
#     # Fallback for Quarto and interactive environments
#     imgf = Path("../../docs") / "_static"

# plotter.save_graphic(str(imgf) + '/' + CON_NAME +".svg", raster=False)
# plotter.close()  # has no effect ...
