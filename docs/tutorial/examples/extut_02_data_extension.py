# SPDX-FileCopyrightText: 2026 Achim Geissler <achim.geissler@acatalepsy.ch>
#
# SPDX-License-Identifier: GPL-3.0-or-later

r"""
Extending thrmFEM Data
======================

Package users can extend the built-in material and construction data by adding custom
CSV files. The database management and data structure used is from
:class:`~pyiso13786.database.Database`.
"""
# %%
# How to Add Custom Data
# ----------------------
#
# .. caution:: This feature is not (yet) functional!
#
#
# Step 1: Create the user data directory
import thrmfem

# %%
# Create the user data directory if it doesn't exist
thrmfem.create_user_data_dir()

# %%
# The user data directory is located at: `~/.thrmfem/data/`
#
# Step 2: Add your custom CSV files
#
# Copy or create your custom CSV files in the user data directory:
#
#|  ~/.thrmfem/data/
#|  ├── materials.csv          # Custom materials
#|  ├── constructions.csv      # Custom construction systems
#|  ├── layers.csv            # Custom layers
#|  └── spaces.csv            # Custom spaces
#
# Step 3: Access your data
#
# When you import thrmfem, both package data and user data will be available:
from thrmfem import find_data_file, get_all_data_dirs

# %%
# Find a specific file (checks user data first, then package data)
file_path = find_data_file("materials.csv")

# %%
# Get all available data directories
all_dirs = get_all_data_dirs()
print(f"Package data: {all_dirs[0]}")

if len(all_dirs) > 1:
    print(f"User data: {all_dirs[1]}")

# %%
# Data File Format
# ----------------
#
# Custom data files should follow the same CSV format as the built-in package data.
#
# .. table:: Example: Custom materials.csv
#    :widths: auto
#
#    ================ ==== ====  ======  ===
#    name             rho  c     lambda  mu
#    ================ ==== ====  ======  ===
#    CustomMaterial_1 2400 1000  1.5     0.5
#    CustomMaterial_2 1800  900  0.8     0.3
#    ================ ==== ====  ======  ===
#
# How It Works
#
# - Package data is always available and located inside the installed package
# - User data overrides package data when files have the same name
# - Files are searched in this order:
#   1. User data directory (`~/.thrmfem/data/`)
#   2. Package data directory (built-in)
#
# This allows you to:
#
# - Add completely new materials and construction systems
# - Override or supplement built-in data
# - Maintain your custom data across package updates
#
# Available Utility Functions
# ---------------------------
#
# The `thrmfem` package provides several helper functions for construction data
# management:
#
# .. table:: Function overview.
#    :widths: auto
#
#    ==========================  ====================================
#    Function                    Purpose
#    ==========================  ====================================
#    `get_package_data_dir()`    Get path to built-in package data
#    `get_user_data_dir()`       Get path to user extension directory
#    `create_user_data_dir()`    Create user data directory
#    `get_all_data_dirs()`       Get list of all data directories
#    `find_data_file(filename)`  Find a file in package or user data
#    ==========================  ====================================
#
