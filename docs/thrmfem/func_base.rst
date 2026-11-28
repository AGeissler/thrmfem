.. _thrmfem-api-base-functions:

Base Functions
~~~~~~~~~~~~~~

Base functions for 'thrmFEM'. Getting started is easy, see examples for help.

.. currentmodule:: thrmfem

Collecting simulation results
-----------------------------

Use :class:`~thrmfem.func_base.ThermalDataCollectorPlugin` with a FElupe job to
record named measurements after each completed substep. Each measurement is a
callable receiving the FElupe context and substep state; its return value is
appended to the corresponding list in ``collector.results``. This supports
surface fluxes, coefficients, ramp values and other model-specific quantities
without writing another plugin. See the detailed convection and simple TABS
examples for complete configurations.

For models returned by :func:`~thrmfem.func_base.build_felupe_model`, passing
the model to the collector also records the indexed material and boundary flux
arrays used by :func:`~thrmfem.func_base.felupe_solver`. Named measurements
may be supplied alongside the model. Histories accumulate until a new
collector is created.

.. automodule:: thrmfem.func_base
   :members:
   :private-members:
