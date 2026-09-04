# -*- coding: utf-8 -*-
"""
This file is part of thrmFEM.

thrmFEM is free software: you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

thrmFEM is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with thrmFEM.  If not, see <http://www.gnu.org/licenses/>.
"""

import inspect
from pathlib import Path
import pandas as pd
import numpy as np
from pygments import highlight
from pygments.lexers.python import PythonLexer
from pygments.formatters import ImageFormatter

# %%
# Use importlib.resources for robust package data access (material, construction, space
# data).
try:
    # Python 3.9+
    from importlib.resources import files
    PACKAGE_DATA_DIR = Path(str(files('thrmfem').joinpath('data')))
except ImportError:
    # Fallback for Python 3.7-3.8
    import importlib_resources
    PACKAGE_DATA_DIR = Path(str(importlib_resources.files('thrmfem').joinpath('data')))

from ISO_13786 import Database

# %%
# Load and space data is managed via an ISO 13786 database.
#
# .. code-include:: :func:`Database.__init__`
#     :language: python
#     :link-at-bottom:
#     :link-to-documentation:
#     :link-to-source:

# code=inspect.getsource(Database.__init__)

# DATABASE_INIT_CODE = "./images/database_init_code.png"
# highlight(code, PythonLexer(),
#                 ImageFormatter(style='friendly'),
#                 outfile=DATABASE_INIT_CODE)

# %%
# Allow users to extend with custom data.
# User data directory follows platform convention: ~/.thrmfem/data
USER_DATA_DIR = Path.home() / ".thrmfem" / "data"

# %%
# Combine package data with user extensions.
#
# ..  note::
#     This feature does not yet work, code by Github:Copilot incomplete.
#     To add custom data, users should create files in: ~/.thrmfem/data/
DATA_DIRS = [PACKAGE_DATA_DIR]
if USER_DATA_DIR.exists():
    DATA_DIRS.append(USER_DATA_DIR)

# %%
# For now, use package data directory as data source.
DATA_DIR = PACKAGE_DATA_DIR

# %%
# To use of ISO 13786 data, creat the singleton instance of the ISO 13786 database with
# package data.
the_db = Database.get_instance(data_dir=DATA_DIR)
r"""Database instance for data found in `DATA_DIR`.
"""

# %%
# Definition of FEM construction system models as dicts.
fem_models = {
    "wood-frame_18x0x250" : {
        "type": "wall",  # boundary cnd's "left" and "right"
        "xmin": 0.0,
        "ymin": 0.0,
        "dx": [0.018, 0.25, 0.018],  # column width, m
        "dy": [0.47, 0.06, 0.47],  # row height, m
        "material_matrix" : np.array([[0, 1, 0],
                                      [0, 1, 0],
                                      [0, 1, 0]]),
        "materials": ['plasterboard_HTflx', 'Insulation_panel_HTflx']
    },
    "wood-frame_18x60x250" : {
        "type": "wall",  # boundary cnd's "left" and "right"
        "xmin": 0.0,
        "ymin": 0.0,
        "dx": [0.018, 0.25, 0.018],  # column width, m
        "dy": [0.47, 0.06, 0.47],  # row height, m
        "material_matrix" : np.array([[0, 1, 0],
                                      [0, 2, 0],
                                      [0, 1, 0]]),
        "materials": ['plasterboard_HTflx', 'Insulation_panel_HTflx',
                      'Bauholz_Mittel_M1']
    },
    "test_wall" : {
        "type": "wall",  # boundary cnd's "left" and "right"
        "xmin": 0.0,
        "ymin": 0.0,
        "dx": [0.05, 0.15, 0.018],  # column width, m
        "dy": [0.20],  # 0.05, 0.10],  # row height, m
        "material_matrix" : np.array([[0, 1, 2]]),
                                      # [0, 1, 2],
                                      # [0, 1, 2]]),
        "materials": ['Insulation_panel_HTflx', 'Concrete_2400_HTflx',
                      'plasterboard_HTflx', ]
    },
    "composite_ceiling": {
        "type": "ceil",  # boundary cnd's "top" and "bottom"
        "xmin": 0.0,
        "ymin": 0.0,
        "dx": [0.1185, 0.003, 0.0105, 0.216, 0.0105, 0.003, 0.1185],
        "dy": [0.02, 0.03, 0.032, 0.018, 0.14, 0.03, 0.02, 0.09],
        "material_matrix": np.array([[ 3,  3,  3,  3,  3,  3,  3],
                                     [ 2,  2,  2,  2,  2,  2,  2],
                                     [ 1,  1,  1,  1,  1,  1,  5],
                                     [ 1,  1,  1,  1,  1,  1,  1],
                                     [ 5,  5,  5,  1,  5,  5,  5],
                                     [ 5,  2,  0,  0,  0,  2,  5],
                                     [ 4,  2,  0,  0,  0,  2,  2],
                                     [ 4,  2,  0,  0,  0,  2,  4],]),
        "materials": ['Concrete_2400_HTflx', 'Concrete_2200_HTflx', 'Insulation_panel_HTflx',
                      'Cement_screed_HTflx', 'Bauholz_Mittel_M1', 'Bauholz_Schwer_M1']
    },
    "ribbed_ceiling_cmu": {
        "type": "ceil",  # boundary cnd's "top" and "bottom"
        "xmin": 0.0,
        "ymin": 0.0,
        "dx": [0.15, 0.015, 0.27, 0.015, 0.15],  # column width, m
        "dy": [0.05, 0.20, 0.05, 0.30, 0.02],  # row height, m
        "material_matrix": np.array([[ 2.,  2.,  2.,  2.,  2.],
                                     [ 1.,  1.,  1.,  1.,  1.],
                                     [np.nan,  1., 1,  1., np.nan],
                                     [np.nan,  0., 1,  0., np.nan],
                                     [np.nan,  1., 1,  1., np.nan]]),
        "materials": ['Insulation_panel_HTflx', 'Concrete_2200_HTflx',
                      'Bauholz_Mittel_M1']
    }
}
"""
Dictionary of construction system dictionaries. The construction system name is used as
the key for the construction system data dictionary. The structure of the system data
dictionary is as follows.

.. code-block:: python

   "<str:construction-system-name>": {
       "type": <str>  # 'wall' or 'ceil'
       "xmin": <float>,
       "ymin": <float>,
       "dx": <list of float values>,  # column width, m
       "dy": <list of float values>,  # row height, m
       "materials": <list of materials>,  # from the_db
       "material_matrix": np.array([
           <lists of material index per cell>
       ], dtype=int)
   }

"""

# %%
# It is necessary to flip 'material_matrix' so that row 0, as authored, maps to
# the top of the model (highest y). For 'ceil' systems the column (x) order is
# also reversed, matching the existing validated convention for asymmetric
# ceilings (e.g. 'composite_ceiling'). For 'wall' systems the column order must
# stay as authored (left-to-right = increasing x), otherwise materials end up
# mirrored onto the wrong (internal/external) side for x-asymmetric walls.
for key, data in fem_models.items():
    if data["type"] == "wall":
        data["material_matrix"] = np.flipud(data["material_matrix"])
    else:
        data["material_matrix"] = np.rot90(data["material_matrix"], k=2)
