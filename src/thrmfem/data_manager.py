# %% [markdown]
# ---
# jupyter:
#   jupytext:
#     formats: qmd,py:percent
#     text_representation:
#       extension: .py
#       format_name: percent
#       format_version: '1.3'
#       jupytext_version: 1.16.2
#   kernelspec:
#     display_name: Python 3 (ipykernel)
#     language: python
#     name: python3
# ---

# %%
#| echo: false
# """
# This file is part of thrmFEM.

# thrmFEM is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.

# thrmFEM is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.

# You should have received a copy of the GNU General Public License
# along with thrmFEM.  If not, see <http://www.gnu.org/licenses/>.
# """

# %%
#| code-summary: "Imports"
from pathlib import Path

try:
    from importlib.resources import files
    PACKAGE_DATA_DIR = Path(str(files('thrmfem').joinpath('data')))
except ImportError:
    import importlib_resources
    PACKAGE_DATA_DIR = Path(str(importlib_resources.files('thrmfem').joinpath('data')))

USER_DATA_DIR = Path.home() / ".thrmfem" / "data"

# %% [markdown]
# # Data management utilities for thrmFEM.
#
# This module provides functions to access and extend package data.
# Users can add custom data files to the user data directory.

# %%
def get_package_data_dir() -> Path:
    """
    Get the path to the package's built-in data directory.
    
    Returns
    -------
    Path
        Path to the package data directory.
    """
    return PACKAGE_DATA_DIR


def get_user_data_dir() -> Path:
    """
    Get the path to the user's custom data directory.
    
    Users can place custom CSV files here to extend the package data.
    The directory follows the XDG Base Directory standard and is located at:
    ~/.thrmfem/data/
    
    Returns
    -------
    Path
        Path to the user data directory (may not exist yet).
    """
    return USER_DATA_DIR


def create_user_data_dir() -> Path:
    """
    Create the user data directory if it doesn't exist.
    
    This is useful for users who want to add custom data files.
    
    Returns
    -------
    Path
        Path to the (now existing) user data directory.
    """
    USER_DATA_DIR.mkdir(parents=True, exist_ok=True)
    return USER_DATA_DIR


def get_all_data_dirs() -> list[Path]:
    """
    Get all available data directories (package + user).
    
    Returns
    -------
    list of Path
        List of data directories, with package data first.
    """
    dirs = [PACKAGE_DATA_DIR]
    if USER_DATA_DIR.exists():
        dirs.append(USER_DATA_DIR)
    return dirs


def find_data_file(filename: str) -> Path | None:
    """
    Find a data file in package or user directories.
    
    Searches package data first, then user data directory.
    User data takes precedence if a file exists in both locations.
    
    Parameters
    ----------
    filename : str
        Name of the file to find (e.g., 'materials.csv').
    
    Returns
    -------
    Path or None
        Path to the file if found, None otherwise.
    """
    # Check user data first (takes precedence)
    if USER_DATA_DIR.exists():
        user_file = USER_DATA_DIR / filename
        if user_file.exists():
            return user_file
    
    # Fall back to package data
    package_file = PACKAGE_DATA_DIR / filename
    if package_file.exists():
        return package_file
    
    return None
