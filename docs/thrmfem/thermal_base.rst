.. _thrmfem-api-thermal-base:

Thermal base
~~~~~~~~~~~~

.. automodule:: thrmfem.thermal_base

.. note::

   The heat flux is **positive** when **heat leaves** a solid body, and **negative**
   when **heat enters** a solid body.

.. currentmodule:: thrmfem

**Solid Bodies**

.. autosummary::

   thermal_base.SolidBodyThermal
   thermal_base.SolidBodySurfaceHeatTransfer
   thermal_base.SolidBodySurfaceConvection
   thermal_base.SolidBodySurfaceRadiation
   thermal_base.SolidBodyHeatFlux

**Helpers**

.. autosummary::

   FreeConvection
   thermal_base.TimeStep

**Detailed API Reference**

.. autoclass:: thrmfem.FreeConvection
   :members:
   :undoc-members:
   :show-inheritance:

.. autoclass:: thrmfem.thermal_base.SolidBodyThermal
   :members:
   :undoc-members:
   :show-inheritance:

.. autoclass:: thrmfem.thermal_base.SolidBodySurfaceHeatTransfer
   :members:
   :undoc-members:
   :show-inheritance:

.. autoclass:: thrmfem.thermal_base.SolidBodySurfaceConvection
   :members:
   :undoc-members:
   :show-inheritance:

.. autoclass:: thrmfem.thermal_base.SolidBodySurfaceRadiation
   :members:
   :undoc-members:
   :show-inheritance:

.. autoclass:: thrmfem.thermal_base.SolidBodyHeatFlux
   :members:
   :undoc-members:
   :show-inheritance:

.. autoclass:: thrmfem.thermal_base.TimeStep
   :members:
   :undoc-members:
   :show-inheritance:
