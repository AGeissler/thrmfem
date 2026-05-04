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
#| code-summary: "Imports"
import inspect
import pandas as pd
import numpy as np
from pygments import highlight
from pygments.lexers.python import PythonLexer
from pygments.formatters import ImageFormatter

# Local imports.
from ISO_13786 import Database

# %% [markdown]
# # Load and space data
# ## Data dictionaries for internal loads {#sec-int-load-dicts}
#

# %%
#| echo: true
#| code-summary: "q_int_data dict"
# Specific internal gains for occupants and small power, W/m2.
q_int_data = {
    "occ_mfh": {"smallp_low": 4.044, "smallp_avg": 5.788, "smallp_high": 6.66},
    "occ_efh": {"smallp_low": 3.144, "smallp_avg": 4.888, "smallp_high": 5.76},
    "occ_low": {"smallp_low": 7, "smallp_avg": 9, "smallp_high": 14},
    "occ_avg": {"smallp_low": 13, "smallp_avg": 18, "smallp_high": 28},
    "occ_high": {"smallp_low": 26, "smallp_avg": 36, "smallp_high": 56},
    "occ_c1_180":  {"smallp_low": 5, "smallp_avg": 5, "smallp_high": 5}
             }

# %%
#| echo: true
#| code-summary: "q_illum_data dict"
# 300: low, 400: avg, 500: high (Lux), corresponding power values in W/m2.
q_illum_data = {'mfh': 2.7, 'efh': 2.7, 'low': 8, 'avg': 10, 'high': 12,
                'c1_180': 0}

# %%
#| echo: true
#| code-summary: "t_usage_data dict"
# Daily usage duration in h/d.
t_usage_data = {"occ_sp": {"living": 14, "single_office": 9,
                           "group_office": 7, "open_plan": 6,
                           "c1_180": 24},
                "illum": {"living": 7, "single_office": 9,
                          "group_office": 12, "open_plan": 12,
                          "c1_180": 24}
               }

# %% [markdown]
# ## ISO 13786 database
# ### Instantiate
#
# Creation of the singleton instance of the ISO 13786 data available and define
# some variables for specific spaces and construction systems used in other
# parts of the project code for brevity.

# %%
#| code-summary: "Create image file for Database.__init__()"
code=inspect.getsource(Database.__init__)

# DATABASE_INIT_CODE = "./images/database_init_code.png"
# highlight(code, PythonLexer(),
#                 ImageFormatter(style='friendly'),
#                 outfile=DATABASE_INIT_CODE)

# %%
#| echo: true
#| code-summary: "DB instance"
# the_db = Database.get_instance()
#
# room_25 = the_db.spaces["room 25"]
# room_30 = the_db.spaces["room 30"]
# room_35 = the_db.spaces["room 35"]
# room_40 = the_db.spaces["room 40"]
# room_45 = the_db.spaces["room 45"]
# room_50 = the_db.spaces["room 50"]
# room_55 = the_db.spaces["room 55"]
# room_60 = the_db.spaces["room 60"]
# room_65 = the_db.spaces["room 65"]
# room_70 = the_db.spaces["room 70"]
# room_75 = the_db.spaces["room 75"]
# room_80 = the_db.spaces["room 80"]
# room_85 = the_db.spaces["room 85"]
# room_4004 = the_db.spaces["room 4004"]
# room_deep = the_db.spaces["room deep"]

# roof_space_3020 = the_db.spaces["roof-space 30_20"]
# roof_space_3025 = the_db.spaces["roof-space 30_25"]
# roof_space_3030 = the_db.spaces["roof-space 30_30"]
# roof_space_3035 = the_db.spaces["roof-space 30_35"]
# roof_space_3040 = the_db.spaces["roof-space 30_40"]
# roof_space_3045 = the_db.spaces["roof-space 30_45"]
# roof_space_3053 = the_db.spaces["roof-space 30_53"]
#
# roof_space_6020 = the_db.spaces["roof-space 60_21"]
# roof_space_6025 = the_db.spaces["roof-space 60_25"]
# roof_space_6030 = the_db.spaces["roof-space 60_30"]
# roof_space_6035 = the_db.spaces["roof-space 60_35"]
# roof_space_6040 = the_db.spaces["roof-space 60_40"]
# roof_space_6045 = the_db.spaces["roof-space 60_45"]

# ext_wall = the_db.constructions["ext"]
# floor = the_db.constructions["floor"]
# int_wall = the_db.constructions["partition"]
# decke_me_schwer = the_db.constructions["Decke schwer"]
# decke_me_leicht = the_db.constructions["Decke leicht"]
#
# space_list = [room_25, room_30, room_35, room_40, room_45,
#               roof_space_3025, roof_space_3030, roof_space_3035,
#               roof_space_3040, roof_space_3045,
#               roof_space_6025, roof_space_6030, roof_space_6035,
#               roof_space_6040, roof_space_6045]
#
# space_data = {}
# for idx, space in enumerate(space_list):
#     invers = False
#     if space.roof_space:
#         west, north, east = 3, 4, 5
#         if (len(space.construction_list) == 8 and
#             'leicht' in space.construction_list[7][1].name):
#             invers = True
#     else:
#         west, north, east = 2, 3, 4
#         if (len(space.construction_list) == 7 and
#             'leicht' in space.construction_list[6][1].name):
#             invers = True
#
#     space_data[idx] = {}
#     # space_data[idx]["Case"] = idx
#     space_data[idx]["CR/ANGF"] = round(space.thermal_capacity(), 1)
#     space_data[idx]["roof space"] = str(space.roof_space)
#     space_data[idx]["roof tilt"] = str(space.roof_tilt) + '°'\
#                                               if space.roof_space else 'n.a.'
#     if invers:
#         space_data[idx]["ceil. heavy"] = 1 - space.ceiling_split_fraction
#     else:
#         space_data[idx]["ceil. heavy"] = space.ceiling_split_fraction
#     space_data[idx]["west wall"] = space.construction_list[west][1].name[:12]
#     space_data[idx]["north wall"] = space.construction_list[north][1].name[:12]
#     space_data[idx]["east wall"] = space.construction_list[east][1].name[:12]
#     space_data[idx]["jamb wall"] = space.construction_list[2][1].name[:12]\
#                                               if space.roof_space else 'n.a.'
#
# space_data = pd.DataFrame(space_data).T

# %% [markdown]
# ## SIA 2021:2002 solar irradiation {#sec-solar-irradiation-2021-2002}
#
# The retracted/obsolete 'Merkblatt' SIA 2021:2002 [@sia_2021_2002] gives
# solar radiation data for main elevations which is used in the energy balance
# for the calculation of the required g-value as a function of elevation and
# glass/facade area ratio. The data is provided as dict, here (see also
# @tbl-irrad-klo-sp150-w).

# %%
#| code-summary: "Irradiation data 2021:2002"
G_2021_2002 = {'Horizontal': [244.0, 5402.0, 5646.0],
               'Sued': [377.0, 3194.0, 3571.0],
               'Suedost': [510.0, 3184.0, 3694.0],
               'Ost': [598, 2692, 3290],
               'Nordost': [744, 1607, 2351],
               'Nord': [1183, 521, 1704],
               'Nordwest': [768, 1585, 2353],
               'West': [617, 2646, 3263],
               'Suedwest': [507, 3145, 3652]}

# %% [markdown]
# ## FEM construction systems {#sec-fem-construction-systems}
#
# Definition of FEM construction system models as dicts.

# %%
#| code-summary: "FEM construction system dict"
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

for key, data in fem_models.items():
    data["material_matrix"] = np.rot90(data["material_matrix"], k=2)
