# SPDX-FileCopyrightText: 2026 Achim Geissler <achim.geissler@acatalepsy.ch>
#
# SPDX-License-Identifier: GPL-3.0-or-later

r"""
Setting up an environment
=========================

The following instructions are for MacOS on ARM hardware. The installation of
FElupe/thrmFEM for usage in Spyder (or similar), without Jupyter Notebooks is
described. If Miniforge and conda and/or mamba is already installed, jump to
:ref:`sec-felupe`, otherwise sections :ref:`sec-brew-base` and :ref:`sec-miniforge3`
are required as preliminary installation steps.
"""

# %%
# .. _sec-brew-base:
#
# Add necessary brew packages
# ---------------------------
#
# .. code-block:: console
#
#    brew install --cask macforge
#    brew install --cask mambaforge


# %%
# .. _sec-miniforge3:
#
# Get and install miniforge3
# --------------------------


# %%
# Standard base install
# .....................
#
# .. code-block:: console
#
#    curl -L -O  [Miniforge3-MacOSX-arm64](https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-MacOSX-arm64.sh)
#    bash Miniforge3-MacOSX-*.sh
#
#
# If shell profiles were updated to automatically initialize conda,
# conda is activated on startup and changes the command prompt when activated.
#
# If you'd prefer that conda's base environment not be activated on startup,
# run the following command when conda is activated:
#
# .. code-block:: console
#
#    conda config --set auto_activate_base false
#
# Note: You can undo the shell update later by running
#
# .. code-block:: console
#
#    conda init --reverse $SHELL
#


# %%
# Optional Mamba installation (faster)
# ....................................
#
# If Mamba is desired:
#
# .. code-block:: console
#
#    conda install -n base -c conda-forge mamba
#
#    (base) <base prompt> <current path> %
#
# when either conda and/or mamba are initialised.
#


# %%
# Get started after new boot
# ..........................
#
# If shell scripts were not modified by conda/mamba at installation time,
# activate conda's or mamba's base environment in your current shell session
# by entering
#
# .. code-block:: console
#
#    eval "$(<path_to>/miniforge3/bin/conda shell.YOUR_SHELL_NAME hook)"
#
# for conda or
#
# .. code-block:: console
#
#    eval "$(mamba shell hook --shell YOUR_SHELL_NAME)"
#
# for mamba.
#
# On MacOS 'YOUR_SHELL_NAME' should be set to 'zsh'.
#
# To install conda's shell functions for easier access, first activate, then:
#
# .. code-block:: console
#
#    conda init
#
#
# Afterwards, 'conda' can be replaced by 'mamba' in any commands listed.
# If Mamba is not installed, simply use 'conda' for all further steps - this
# is simply slower. The prompt of the active environment ('base') should look like
#
# .. code-block:: console
#
#    (base) <base prompt> <current path> %


# %%
# Create Python environment
# -------------------------
#
# It is good practice to never install any 'project specific' packages into the
# miniforge conda/mamba 'base' environment. Therefore, a specific environment -- for
# FEM analysis in this case -- is created.
#
# Using Mamba (fast):
#
# .. code-block:: console
#
#    mamba create -n thrmfem-env -c conda-forge felupe
#
# Using Conda (slower):
#
# .. code-block:: console
#
#    conda create -n thrmfem-env -c conda-forge felupe
#
#
# Or, to use a specific Python version for the environment (as of Jan '26 this
# is necessary for vtk to work with FElupe/pyvista), do
#
# .. code-block:: console
#
#    mamba create -n thrmfem-3.12 python=3.12
#
# and then (after activation of the new environment (see :ref:`sec-activate-mamba-py-env`)
# install the desired packages using
#
# .. code-block:: console
#
#    mamba install <package-name> [<package-name> <...>]


# %%
# .. _sec-felupe:
#
# Install FElupe and Spyder
# -------------------------
#
# If using a central Spyder-IDE installation is planned, the package
#
# .. code-block:: console
#
#    mamba install spyder-kernels=3.1
#
# is required.
#
# For FElupe the (minimum) installation is
#
# .. code-block:: console
#
#    mamba install felupe [spyder | spyder-kernels=3.1] meshio pandas matplotlib pyvista
#
# Docs
# ====
#
# mamba install sphinx-gallery sphinx-inline-tabs sphinx-copybutton sphinx-design
# mamba install myst-parser trame-vtk pydata-sphinx-theme pypandoc
#
# pip install sphinx-code-include
# pip install pyfluids pyiso13786
#
# with 'spyder' only necessary if it is to be part of the env and not available
# centrally, see a above.


# %%
# .. _sec-activate-mamba-py-env:
#
# Activate Python environment
# ---------------------------
#
# .. code-block:: console
#
#    mamba activate thrmfem-3.12
#
# or
#
# .. code-block:: console
#
#    conda activate thrmfem-3.12
#
# if conda is desired – both work`. The prompt will look like so
#
# .. code-block:: console
#
#    (felupe-3.12) <base prompt> <current path> %
#


# %%
# Start Spyder
# ------------
#
# .. code-block:: console
#
#    (thrmfem-3.12) <base prompt> <current path> % spyder &
#
# Use the ampersand to avoid blocking the console. For Spyder to 'see' the
# FElupe packages, 'thrmfem-env' must be the active environment (check status
# line at the bottom or via 'Tools').


# %%
# Test FElupe in Spyder (or the console)
# --------------------------------------
#
# .. code-block:: python
#
#    import felupe as fem
#    domain = <tbd>
#    print(domain.topology.dim)
#
# If a number is printed, FElupe works.


# %%
# In summary
# ----------
#
# conda
# : always works
#
# mamba
# : works the same, but faster
#
#
# Basically, 'conda' can be replaced by 'mamba' in any command as soon as it has been
# installed.
#
# .. note::
#    Avoid installing packages using pip when working with conda/mamba
#    environment, use
#
#    .. code-block:: console
#
#       (thrmfem-3.12) $ conda/mamba install <package-name> [<package-name> <...>]
#
#    instead!
#
# There are exceptions, where either the python packages are not available via
# conda/mamba, the available version is (too) old and local or the installation
# of own (local) packages. For full functionality of thrmFEM, following pip
# installations are necessary.
#
# .. code-block:: console
#
#    pip install pyfluids
#    pip install ../pyiso13786/
#


# %%
# Initialisation of conda/mamba and FElupe Python environment
# -----------------------------------------------------------
#
# In a new console or after a restart of the computer, the following steps
# re-initialise the environment.
#
# .. code-block:: console
#
#    <base prompt> <current path> % eval "$(mamba shell hook --shell zsh)"
#    <base prompt> <current path> % mamba activate thrmfem-3.12
#    (thrmfem-3.12) <base prompt> <current path> %


# %%
# Mamba package dependency analysis
# ---------------------------------
#
# Search all versions available on your platform, as example 'vtk' is used,
# here.
#
# .. code-block:: console
#
#    mamba repoquery search vtk --channel conda-forge
#
# List packages depending on `vtk`:
#
# .. code-block:: console
#
#    mamba repoquery whoneeds vtk --channel conda-forge
#
# List dependencies of `vtk`:
#
# .. code-block:: console
#
#    mamba repoquery depends vtk --channel conda-forge
#
# Finally,
#
# .. code-block:: console
#
#    mamba list > requirements_YYYYMMDD.txt
#
# gives an overview which packages are installed in the environment and can be
# used for a re-installation, should this become necessary.
