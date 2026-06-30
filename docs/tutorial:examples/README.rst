.. _tutorials:

Beginner's Guide
================

This minimal code-block covers the essential high-level parts of creating and solving
problems with thrmFEM.

First, let’s import FElupe and ...

.. pyvista-plot::
   :context:

   import felupe as fem

   mesh = fem.Cube(n=6)
   region = fem.RegionHexahedron(mesh)
   field = fem.FieldContainer([fem.Field(region, dim=3)])


Tutorials
---------

This section is all about learning. Each tutorial focuses on some lessons to learn.
