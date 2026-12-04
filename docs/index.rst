thrmFEM documentation
=====================

`thrmFEM` is a 'frontend' kind of package for the finite element analysis package
'`FElupe <https://felupe.readthedocs.io/>`_' focusing on the formulation and
numerical solution of problems in the thermal domain of the built environment. This
package is intended for experimenting and possibly research, but is also aimed at
supporting thermal FEM simulations in general.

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
   Use `pip` even if your virtual environment is based on conda/mamba as the
   package is not (yet) available via conda/mamba install.

Required packages which are installed if not already available in your environment are

* `felupe <https://felupe.readthedocs.io/>`_ for FEM engine
* `numpy <https://numpy.org>`_ for array operations
* `scipy <https://scipy.org>`_ for sparse matrices
* `pandas <https://pandas.pydata.org>`_ for data manipulation.

In order to make use of all features (and run all the examples), it is suggested to
install all the optional dependencies, some of which are required for specific 
features and are (among others)

* `pyfluids <https://github.com/portyanikhin/pyfluids>`_ for fluid properties (used
  for detailed free convection calculation)
* `pyiso13786 <https://pyiso13786.readthedocs.io/>`_ for ISO 13786 calculations (used
  for 'benchmarking' replacement property calculation, see examples)
* `matplotlib <https://matplotlib.org>`_ for plotting graphs
* `pyvista <https://pyvista.org>`_ for interactive visualizations.


.. toctree::
   :maxdepth: 1
   :caption: Contents:
   
   tutorial/index
   examples/index
   thrmfem

License
-------

The code and documentation in this repository are provided under the project's 
open-source licenses (see [LICENSES](./LICENSES)). Any use of this software is 
subject to those licenses.

Indices and tables
==================

* :ref:`genindex`
* :ref:`modindex`
* :ref:`search`
