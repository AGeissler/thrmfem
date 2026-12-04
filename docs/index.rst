thrmFEM documentation
=====================

thrmFEM is a Python 3.11+ 'frontend' kind of package for the finite element analysis
package 'FElupe' focusing on the formulation and numerical solution of problems in
the thermal domain of the built environment. This package is intended for experimenting
and research, but is also aimed at supporting thermal FEM simulations in general.

.. grid::

   .. grid-item-card:: 🏃 Getting Started
      :link: tutorials
      :link-type: ref

      New to thrmFEM? The Tutorials describe the required installation
      and give an overview of how to add materials to the database. See
      the examples for practical usage.

   .. grid-item-card:: 📖 API reference
      :link: thrmfem-api
      :link-type: ref

      The reference guide contains a detailed description of the thrmFEM API.
      The method documentation describes how the methods work and which parameters
      can be used.

.. grid::

   .. grid-item-card:: 📚 Examples
      :link: examples
      :link-type: ref

      A gallery of examples from the built environment.

.. admonition:: Highlights
   :class: admonition

   + 100 % Python package based on `FElupe <https://felupe.readthedocs.io/>`_

   + offers using `pyiso13786 <https://pyiso13786.readthedocs.io/>`_ materials

   + easy to learn and productive high-level :ref:`API <thrmfem-api>`


Installation
------------
Install (virtual) Python environment, activate the environment, open a
terminal, go to the subdirectory of `thrmFEM` and run

.. code-block:: shell

   pip install thrmfem[all]

where ``[all]`` is a combination of ``[plot,view]`` and installs all *optional*
dependencies.

.. note::
   Use `pip` even if the virtual environment is based on conda/mamba as the
   package is not (yet) available via conda/mamba install.

Required packages which are installed if not already available are

* `felupe <https://github.com/adtzlr/felupe>`_ for FEM engine
* `numpy <https://numpy.org>`_ for array operations
* `pandas <https://pandas.pydata.org>`_ for data manipulation
* `scipy <https://scipy.org>`_ for sparse matrices

In order to make use of all features, it is suggested to install the optional
dependencies.

* `matplotlib <https://matplotlib.org>`_ for plotting graphs
* `pyvista <https://pyvista.org>`_ for interactive visualizations


.. toctree::
   :maxdepth: 1
   :caption: Contents:
   
   tutorial/index
   examples/index
   thrmfem

License
-------

thrmFEM - FE Analysis in the thermal domain (C) 2026-2026 Achim Geissler,
Muttenz (Switzerland).

This program is free software: you can redistribute it and/or modify it under
the terms of the GNU General Public License as published by the Free Software
Foundation, either version 3 of the License, or (at your option) any later version.

This program is distributed in the hope that it will be useful, but WITHOUT ANY
WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A
PARTICULAR PURPOSE. See the GNU General Public License for more details.

You should have received a copy of the GNU General Public License along with
this program. If not, see `<https://www.gnu.org/licenses/>`_.

Indices and tables
==================

* :ref:`genindex`
* :ref:`modindex`
* :ref:`search`
