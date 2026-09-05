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
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import meshio

# Local imports
try:
    from .load_data import fem_models
except ImportError:  # pragma: no cover - fallback for script-style execution
    from load_data import fem_models

# %% [markdown]
# # FEM utility functions
#
# ## Material regions {#sec-material-regions}
#
# For a well-defined and -structured mesh it may be desirable that all
# material regions are merged into as few rectangular areas as possible. To
# this end, the geometry defined by "material_matrix" as given above can
# optionally be optimised. However, the `merge` option should be used with
# caution, it does not always lead to a correct result, see @fig-merge-success
# for a successful merge and @fig-merge-failure for a botched merge.

# %%
#| code-summary: "merge_blocks()"
def merge_blocks(mat_matrix, _dx, _dy, xmin=0., ymin=0., merge=True):
    r"""
    Merge contiguous cells with the same material into maximal, grid-aligned
    rectangles, or return individual cells.

    Parameters
    ----------
    mat_matrix : numpy.ndarray
        2D numpy array of material indices.
    _dx, _dy : list, list
        Cell sizes in x and y directions.
    xmin : float, default: 0.
        X-coordinate of model origin.
    ymin : float, default: 0.
        Y-coordinate of model origin.
    merge : bool, default: True
        Toggle, if True, merge contiguous cells; if False, return individual cells

    Returns
    -------
    list of (mat_id, x0, y0, w, h, run_w, run_h)

    """
    ny, nx = mat_matrix.shape

    if not merge:
        # Return individual cells without merging
        merged_rects = []
        for j in range(ny):  # row index (y direction)
            for i in range(nx):  # column index (x direction)
                mat_id = mat_matrix[j, i]

                # Calculate cell geometry
                x0 = xmin + 0 if i == 0 else round(sum(_dx[0:i]),4)
                y0 = ymin + 0 if j == 0 else round(sum(_dy[0:j]),4)
                w = _dx[i]  # individual cell width
                h = _dy[j]  # individual cell height

                merged_rects.append((mat_id, x0, y0, w, h, 1, 1))
        return merged_rects

    # Original merging logic (skip np.nan materials)
    processed = np.zeros_like(mat_matrix, dtype=bool)
    merged_rects = []
    for j in range(ny):  # row index (y direction)
        for i in range(nx):  # column index (x direction)
            if processed[j, i]:
                continue
            mat_id = mat_matrix[j, i]

            # Skip np.nan materials - treat them as individual cells
            if isinstance(mat_id, float) and np.isnan(mat_id):
                # Calculate cell geometry for np.nan
                x0 = xmin + 0 if i == 0 else round(sum(_dx[0:i]),4)
                y0 = ymin + 0 if j == 0 else round(sum(_dy[0:j]),4)
                w = _dx[i]
                h = _dy[j]
                merged_rects.append((mat_id, x0, y0, w, h, 1, 1))
                processed[j, i] = True
                continue

            # 1. horizontal run length.
            run_w = 1
            while (i + run_w < nx and
                   not processed[j, i + run_w] and
                   mat_matrix[j, i + run_w] == mat_id):
                run_w += 1

            # 2. vertical run length, keeping same width (i.e. columns).
            run_h = 1
            while j + run_h < ny:
                row_seg = mat_matrix[j + run_h, i:i + run_w]
                proc_seg = processed[j + run_h, i:i + run_w]
                if np.all(row_seg == mat_id) and not np.any(proc_seg):
                    run_h += 1
                else:
                    break

            # 3. record this rectangle (geometry units).
            # <first_expr> if <condition> else <second_expr>
            x0 = xmin + 0 if i == 0 else round(sum(_dx[0:i]),4)
            y0 = ymin + 0 if j == 0 else round(sum(_dy[0:j]),4)
            w  = _dx[0] if i == 0 else round(sum(_dx[0:(i + run_w)]) - x0,4)
            h  = round(sum(_dy[0:(j + run_h)]) - y0,4)

            merged_rects.append((mat_id, x0, y0, w, h, run_w, run_h))

            # 4. mark processed cells.
            processed[j:j+run_h, i:i+run_w] = True

    return merged_rects


# %% [markdown]
# ## Construction visualisation
#
# A bespoke function to generate a colored graphic from the material
# matrix entry (merged or not) of a construction system is defined (based on
# code outlined by [@openai_gpt_buddy_fhnw]).

# %%
#| code-summary: "visualize_model_colored()"
def visualize_model_colored(construction_name,
                            outfolder='./examples/images/', merge=True):
    r"""
    Visualize (merged) rectangles with colored materials.

    Parameters
    ----------
    construction_name : str
        Name of the construction.
    outfolder : str, default: './examples/images/'
        Path to images output folder.
    merge : bool, default: True
        Toggle for material area merge.

    """
    data = fem_models[construction_name]
    merged_rects = merge_blocks(data["material_matrix"], data["dx"], data["dy"],
                                data["xmin"], data["ymin"], merge=merge)
    materials = data["materials"]
    fig, ax = plt.subplots()
    ax.set_aspect("equal")

    # Create color map for materials (excluding np.nan)
    material_ids = []
    for mat_id, _, _, _, _, _, _ in merged_rects:
        if not (isinstance(mat_id, float) and np.isnan(mat_id)):
            material_ids.append(int(mat_id))

    unique_materials = sorted(set(material_ids))

    # Use different colors for each material
    cmap_colors = list(mcolors.TABLEAU_COLORS.values())
    color_map = {mat_id: cmap_colors[i % len(cmap_colors)]
                 for i, mat_id in enumerate(unique_materials)}

    # Add color for np.nan (empty space).
    color_map[np.nan] = 'white'

    # Draw rectangles.
    for mat_id, x0, y0, w, h, _, _ in merged_rects:
        if isinstance(mat_id, float) and np.isnan(mat_id):
            # Skip or draw empty space
            rect = plt.Rectangle((x0, y0), w, h,
                                facecolor='white',
                                edgecolor='gray',
                                linewidth=0.5,
                                alpha=0.3)
            ax.add_patch(rect)
        else:
            mat_id_int = int(mat_id)
            color = color_map[mat_id_int]
            mat_name = materials[mat_id_int] if mat_id_int < len(materials)\
                           else f"Material_{mat_id_int}"

            rect = plt.Rectangle((x0, y0), w, h,
                                facecolor=color,
                                edgecolor='black',
                                linewidth=1,
                                alpha=0.7,
                                label=mat_name if mat_name not in\
                                   [p.get_label() for p in ax.patches] else "")
            ax.add_patch(rect)

    # Set plot limits and labels
    ax.set_title(f"Construction: {construction_name}")
    ax.set_xlabel("X [m]")
    ax.set_ylabel("Y [m]")
    ax.grid(True, alpha=0.3)

    # Create legend.
    handles = []
    labels = []
    for mat_id in unique_materials:
        if mat_id < len(materials):
            handles.append(plt.Rectangle((0, 0), 1, 1,
                                         facecolor=color_map[mat_id],
                                         alpha=0.7))
            labels.append(materials[mat_id])

    if handles:
        ax.legend(handles, labels, loc='upper right')

    # Auto-scale
    ax.relim()
    ax.autoscale_view()

    merge_str = ''
    if merge:
        merge_str = '_merged'

    fnam = outfolder + construction_name + merge_str + '.png'

    plt.savefig(fnam, dpi=300, bbox_inches='tight')
    plt.close()

    return fnam


# %%
#| code-summary: "plot_boundary_lines()"
def plot_boundary_lines(mesh, internal_mask, external_mask,
                        filename='boundary_lines.png', outfolder=None):
    r"""
    Plot internal and external boundary points in the mesh coordinate domain.

    Parameters
    ----------
    mesh : felupe.Mesh
        Mesh whose points are plotted.
    internal_mask : array-like of bool
        Mask for the internal boundary, plotted in red.
    external_mask : array-like of bool
        Mask for the external boundary, plotted in blue.
    filename : str, default: 'boundary_lines.png'
        Output filename. Absolute paths are used unchanged.
    outfolder : path-like, optional
        Output folder. Defaults to the project ``docs/_static`` folder.

    Returns
    -------
    str
        Path to the generated PNG file.
    """
    if outfolder is None:
        project_root = Path(__file__).resolve().parents[2]
        outfolder = project_root / 'docs' / '_static'
    else:
        outfolder = Path(outfolder)

    output_path = Path(filename)
    if not output_path.is_absolute():
        output_path = outfolder / output_path
    output_path.parent.mkdir(parents=True, exist_ok=True)

    points = np.asarray(mesh.points)
    internal_mask = np.asarray(internal_mask, dtype=bool)
    external_mask = np.asarray(external_mask, dtype=bool)
    if len(points) != len(internal_mask) or len(points) != len(external_mask):
        raise ValueError('Boundary masks must have one entry per mesh point.')

    fig, ax = plt.subplots()
    ax.scatter(points[internal_mask, 0], points[internal_mask, 1],
               color='red', s=8, label='Internal boundary')
    ax.scatter(points[external_mask, 0], points[external_mask, 1],
               color='blue', s=8, label='External boundary')
    ax.set_aspect('equal')
    ax.set_xlabel('X [m]')
    ax.set_ylabel('Y [m]')
    ax.grid(True, alpha=0.3)
    ax.legend()
    fig.savefig(output_path, dpi=300, bbox_inches='tight')
    plt.close(fig)

    return str(output_path)


# Handle __file__ not being defined in Quarto/interactive contexts
if '__file__' in globals():
    imgf = Path(__file__).resolve().parents[2] / 'docs' / '_static'
else:
    # Fallback for Quarto and interactive environments
    imgf = Path("docs") / "_static"

imgf.mkdir(parents=True, exist_ok=True)
imgf_str = str(imgf) + "/"
UNMERGED0 = visualize_model_colored("wood-frame_18x60x250", outfolder=imgf_str,
                                    merge=False)
MERGED0 = visualize_model_colored("wood-frame_18x60x250", outfolder=imgf_str)

UNMERGED1 = visualize_model_colored("composite_ceiling", outfolder=imgf_str,
                                   merge=False)
MERGED1 = visualize_model_colored("composite_ceiling", outfolder=imgf_str)


# %% [markdown]
# ::: {#fig-merge-success layout-ncol=2}
#
# ![not merged](`{python} UNMERGED0`){#fig-construction-unmerged0 .lightbox}
#
# ![merged](`{python} MERGED0`){#fig-construction-merged0 .lightbox}
#
# Example construction system model derived from a dict entry according to the
# format described in @sec-fem-model-description-dict. Unmerged on the left,
# successfully merged on the right.
# :::
#
#
# ::: {#fig-merge-failure layout-ncol=2}
#
# ![not merged](`{python} UNMERGED1`){#fig-construction-unmerged1 .lightbox}
#
# ![merged](`{python} MERGED1`){#fig-construction-merged1 .lightbox}
#
# More complex example construction system model derived from a dict entry
# according to the format described in @sec-fem-model-description-dict.
# Unmerged on the left, unsuccessfully merged on the right.
# :::

# %%
def write_felupe_model_to_vtk(cn_sys, field, material_index):
    r"""
    Write a FElupe model to vtk file.

    Parameters
    ----------
    cn_sys : str
        Name of construction system.
    field : Field
        FElupe field.
    material_index : int
        Index of current material.

    """
    # cell_data: dict[str, list[ArrayLike]] | None = None,
    matdat = []
    for blk in range(len(field.mesh_container.cells())):
        # Build arrays of material tags (material list index + 1).
        matdat.append(
            np.full((len(field.mesh_container.cells()[blk][1]),),
                    material_index[blk]+1)
            )

    # --- from 'write .vtk': if 2D expand with z=0 to avoid warning. DOLFINx
    #     also expects 3d points.
    def pad(array):
        return np.pad(array, ((0, 0), (0, 1)), "constant")

    if field.mesh_container.points.shape[1] == 2:
        field.mesh_container.points = pad(field.mesh_container.points)

    # Works including material & bc tags (tbc)
    mio_msh = meshio.Mesh(field.mesh_container.points,
                          field.mesh_container.cells(),
                          cell_data = {"materials": matdat},
                          )
    mio_msh.write("../docs/_static/" + cn_sys +".vtk")
    # Does not seem to work:
    # mio_msh.write("./files/fem/" + cn_sys +".msh", binary=False)
    # Basically seems to work, however, no boundary conditions:
    # mio_msh.write("./files/fem/" + cn_sys +".xdmf")


# %% [markdown]
# ### Bell grid tester
#
# Tester function for the generation of a set of (symmetric) bell grid points.
# See @sec-symmetric-bell-grid-func.

# %%
#| code-summary: "bell_grid_tester()"
def bell_grid_tester(bell_fun, growth_fun, p0=0, p1=0.018):
    r"""Function to facilitate testing of bell grid generation.
    """
    gtype = ['exponential', 'linear', 'polynomial2', 'polynomial3', 'custom']

    xx_ = {}
    for typ in gtype:
        if 'polynom' in typ:
            exp_ = float(typ[-1])
        else:
            exp_ = 2.0

        xx_[typ] = bell_fun(p0,
                            p1,
                            (p1-p0)/40,
                            (p1-p0)/10,
                            growth_type=typ,
                            poly_power=exp_,
                            growth_func=growth_fun(1)
                            )

    xx_ = pd.DataFrame({(key, pd.Series(value)) for key, value in xx_.items()})
    xx_.index.set_names("idx", inplace=True)
    xx_.to_csv('./symm_bell_' + str(p0) + '-' + str(p1) + '.csv', float_format='%.5f')


def harmonic_amplitude(values, time_hours, period_hours=24.0):
    """Calculate the harmonic amplitude from time-series data.

    Parameters
    ----------
    values : series
        Time-step values, typically hourly average values of internal heat flux (W/m2).
    time_hours : numpy array
        Time stamp for values.
    period_hours : float, default: 24.0
        Desired period length for evaluation.

    Returns
    -------

    """
    values = np.asarray(values, dtype=float)
    time_hours = np.asarray(time_hours, dtype=float)

    omega = 2 * np.pi / period_hours
    matrix = np.column_stack((
        np.ones_like(time_hours),
        np.cos(omega * time_hours),
        np.sin(omega * time_hours),
    ))

    # Fit and remove the stationary heat-flow component.
    coefficients, *_ = np.linalg.lstsq(matrix, values, rcond=None)
    return np.hypot(coefficients[1], coefficients[2])


def postprocess(construction_name, resdf, dt):
    r"""Simple postprocessor for the evaluation of 'internal thermal capacity' according
    to the approach described in [krec_berechnung_2007].

    Parameters
    ----------
    construction_name : string
        Name of construction to be processed.
    resdf : DataFrame
        Dataframe containing results data for construction.
    df : int
        Timestep in seconds.

    Returns
    -------

    """
    # Use last day of data.
    resdf = resdf.iloc[-int(24*3600/dt+1):]

    # q_int_avg/q_ext_avg are already normalized to the model's projected
    # (nominal) reference area (W/m2), including for ribbed/stepped
    # constructions (see felupe_solver()'s area-weighted flux integration);
    # crangf() must not be normalized again by an arbitrary model dimension.
    _len = 1.0

    # U-value (partition): (2*0.13 + 2*0.018/0.4 + 0.25/0.035)^(-1) =
    # 1/7.49285714 = 0.13346 W(m2 K)
    # q(20 K) = 2.6692 W/m2
    #
    # resdf.iloc[-1]['q_int_avg (W/m2)']
    # Out[26]: 2.672

    # Assume dt to be equal for int and ext as exitation is symmetrical for ISO 13786.
    excite_dt = round(max(resdf["T_int (°C)"]) - min(resdf["T_int (°C)"]), 4)
    amp_t = excite_dt/2

    time_hours = resdf["Time (h)"].to_numpy()

    m_phi_int = round(
        harmonic_amplitude(
            resdf["q_int_avg (W/m2)"],
            time_hours,
        ),
        4,
    )

    m_phi_ext = round(
        harmonic_amplitude(
            resdf["q_ext_avg (W/m2)"],
            time_hours,
        ),
        4,
    )

    c_wh_int = round(crangf(m_phi_int, amp_t, l=_len), 3)
    c_wh_ext = round(crangf(m_phi_ext, amp_t, l=_len), 3)

    # w/o wood frame: SIA: 6.27, HTflux: 6.173 (-1.5 %)
    # func_fem_felupe: 6.157 => -0.3 % (vs. HTflux)
    # w/ wood frame HTflux: 6.465
    # func_fem_felupe: 7.113 => +10 %

    return {construction_name:
               {"excite dt": excite_dt,
                "m phi_int": m_phi_int,
                "m phi_ext": m_phi_ext,
                "amp t": amp_t,
                "c_int Wh/m2": c_wh_int,
                "c_ext Wh/m2": c_wh_ext,
                "res": resdf}
           }

# Test
# postprocess(con_name, res_, params['dt'])


# %%
#| echo: true
#| code-summary: "crangf()"
def crangf(phi, a_t, l=1.0):
    r"""
    Function to calculate specific transient thermal capacity C in 
    :math:`Wh/(m^2 K)` based on heat flux amplitude and exitation
    temperature amplitude from 2d transient results.
    
    Parameters
    ----------
    phi: float
        <tbc>
    a_t: float
        <tbc>
    l: float, default: 1.0
        Length of construction model, used for calculation of area.

    """
    ret = 24/np.pi/2/l
    ret *= phi
    if a_t > 0:
        return ret/a_t
    return 0
