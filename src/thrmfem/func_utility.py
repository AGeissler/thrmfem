# -*- coding: utf-8 -*-
# SPDX-FileCopyrightText: 2026 Achim Geissler <achim.geissler@acatalepsy.ch>
#
# SPDX-License-Identifier: GPL-3.0-or-later


# This file is part of thrmFEM.
#
# thrmFEM is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# thrmFEM is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with thrmFEM.  If not, see <http://www.gnu.org/licenses/>.
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import root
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

    .. note::
        Code fails for non-simple composite construction systems!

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


def visualize_model_colored(construction_name,
                            outfolder='./examples/images/', no_file=True, merge=True):
    r"""Method to to generate a colored graphic from a material matrix entry (see
    :py:func:`thrmfem.load_data.fem_models`), either merged or not of a construction
    system (based on code outlined by [openai_gpt_buddy_fhnw]).

    Parameters
    ----------
    construction_name : str
        Name of the construction.
    outfolder : str, default: './examples/images/'
        Path to images output folder.
    no_file : bool, default: True
        Toggle for output. If False, a file is created in 'outfolder' and the filename
        is returned instead of the 'fig' object.
    merge : bool, default: True
        Toggle for material area merge.

    Returns
    -------
    fig : matplotlib plt | fnam : str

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

    if no_file:
        return fig

    merge_str = ''
    if merge:
        merge_str = '_merged'

    fnam = outfolder + construction_name + merge_str + '.png'

    plt.savefig(fnam, dpi=300, bbox_inches='tight')
    plt.close()

    return fnam


def plot_boundary_lines(mesh, internal_mask, external_mask, no_file=True,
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
    no_file : bool, default: True
        Toggle for output. If False, a file 'filename' is saved to 'outfolder' and its
        path is returned as `str`.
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
    ax.set_aspect('equal')  # ToDo: aspect ratio should reflect model side-ratio!
    ax.set_xlabel('X [m]')
    ax.set_ylabel('Y [m]')
    ax.grid(True, alpha=0.3)
    ax.legend()

    if no_file:
        return fig

    fig.savefig(output_path, dpi=300, bbox_inches='tight')
    plt.close(fig)

    return str(output_path)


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


def bell_grid_tester(bell_fun, growth_fun, p0=0, p1=0.018):
    r"""Method to facilitate testing of bell grid generation (see
    py:func:`thrmfem.func_base.symmetric_bell_grid`.

    Parameters
    ----------
    bell_fun : method
        Bell grid function to be tested.
    growth_fun : method
        Custom growth function to be included in test.
    p0 : float, default: 0.0
        Starting point of line on which points are generated.
    p1 : float, default: 0.018
        End point of line on which points are generated.

    Notes
    -----
    The method creates an output file in the current directory.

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
    r"""Calculate the harmonic amplitude :math:`\phi` from time-series data according to

    .. math::
        \omega &= \frac{2\,\pi}{T}

        \Phi &= ...

    Parameters
    ----------
    values : series
        Time-step values, typically hourly average values of internal heat flux (W/m2).
    time_hours : numpy array
        Time stamp for values.
    period_hours : float, default: 24.0
        Period length T of exitation and thus for evaluation.

    Returns
    -------
    numpy.ndarray of amplitude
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


def postprocess(construction_name, resdf, dt, period_hours=24.0, harmonic=True):
    r"""Simple postprocessor for the evaluation of 'internal thermal capacity' according
    to the approach described in [krec_berechnung_2007]_.

    Parameters
    ----------
    construction_name : str
        Name of construction to be processed.
    resdf : pandas.DataFrame
        Dataframe containing results data for construction.
    df : int
        Timestep in seconds.
    period_hours : float, default: 24.0
        Desired period length of exitation and for evaluation.
    harmonic : bool, default: True
        Toggle for mode of heat flux amplitude calculation (simple maximum value or
        harmonic).

    Returns
    -------
    dict of result values.

    Notes
    -----
    The heat flux values :math:`q_{int,avg}` and :math:`q_{ext,avg}` which are returned
    from the method :py:func:`thrmfem.func_base.felupe_solver` are normalized to the
    model's projected (nominal) reference area and thus have the unit (W/m2). This is
    also the case for ribbed/stepped construction systems (see felupe_solver()'s
    area-weighted flux integration); therefore, :py:func:`thrmfem.func_utility.crangf`
    must not be normalized again by an arbitrary model dimension.

    .. [krec_berechnung_2007] K. Krec, “Berechnung der spezifischen Wärmekapazität der
                              Ersatzkonstruktion”, Büro für Bauphysik, Schönberg am
                              Kamp, A2, Nov. 2007.
    """
    # Use last 'period_hours' of data.
    resdf = resdf.iloc[-int(period_hours*3600/dt+1):]

    # Assume dt to be equal for int and ext as exitation is symmetrical for ISO 13786.
    excite_dt = round(max(resdf["T_int (°C)"]) - min(resdf["T_int (°C)"]), 4)
    amp_t = excite_dt/2

    time_hours = resdf["Time (h)"].to_numpy()

    if harmonic:
        m_phi_int = round(harmonic_amplitude(resdf["q_int_avg (W/m2)"], time_hours), 4)
        m_phi_ext = round(harmonic_amplitude(resdf["q_ext_avg (W/m2)"], time_hours), 4)
    else:
        m_phi_int = round(max(resdf["q_int_avg (W/m2)"]), 4)
        m_phi_ext = round(max(resdf["q_ext_avg (W/m2)"]), 4)

    c_wh_int = round(crangf(m_phi_int, amp_t), 3)
    c_wh_ext = round(crangf(m_phi_ext, amp_t), 3)

    # w/o wood frame: SIA: 6.27, HTflux: 6.173 (-1.5 %)
    # func_fem_felupe: 6.157 => -0.3 % (vs. HTflux)

    return {construction_name:
               {"excite dt": excite_dt,
                "m phi_int": m_phi_int,
                "m phi_ext": m_phi_ext,
                "amp t": amp_t,
                "c_int Wh/m2": c_wh_int,
                "c_ext Wh/m2": c_wh_ext,
                "res": resdf}
           }


def crangf(phi, a_t, period_hours=24.0, l=1.0):
    r"""
    Calculate specific transient thermal capacity C/A according to

    .. math::
        \frac{C}{A} = \Phi\,\frac{T}{\pi\,2\,l\,a_\theta}

    Parameters
    ----------
    phi: float
        Surface average maximum or harmonic heat flux amplitude from 2d transient
        calculation.
    a_t: float
        Exitation temperature amplitude used in 2d transient calculation.
    period_hours : float, default: 24.0
        Desired period length of exitation and for evaluation.
    l: float, default: 1.0
        Length of construction model simulated; used for conversion to area-specific
        value if :math:`\Phi` given is not already per unit area.

    Returns
    -------
    float C/A in :math:`Wh/(m^{2} K)`
    """
    ret = period_hours/np.pi/2/l
    ret *= phi
    if a_t > 0:
        return ret/a_t
    return 0


def find_replacement_specific_heat(chi, d, lam, rho, tau=86400):
    r"""
    Calculate replacement value for specific heat :math:`c_p` such that 'chi' is
    achieved for periodic exitation with period length 'tau'. Using this value,
    an equivalent single-material layer with thickness d, thermal conductivity
    :math:`\lambda` and density :math:`\rho` has the same internal surface thermal
    capacity according to ISO 13786 as the actual construction.

    Based on the specific thermal capacity derived from transient FEM analysis of
    a construction a method is described in [krec_berechnung_2007]_ on how to
    generate a replacement value for the specific heat of a homogeneous material
    layer which has the same thermal capacity as the original construction.

    Parameters
    ----------
    chi : float
        Area specific thermal capacity in (Wh/(m2 K)) found by transient FEM simulation.
    d : float
        Thickness of replacement single-material layer in (m).
    lam : float
        Thermal conductivity of replacement material in (W/(m K)).
    rho : float
        Density of replacement material in (kg/m3).
    tau : int, default: 86400
        Considered exitation period length in (s).

    Returns
    -------
    cp : float
        Replacement material value for specific heat in (J/(kg K)).

    """
    def fun_xi(xi, chi, d, lam, tau=86400):
        """
        Function f(xi) for iterative root calculation, see (A2.12) from Krec.
        xi (-), xi = d/delta where delta is 'penetration depth'
        """
        val = xi*lam*tau/np.pi/d
        val *= np.sqrt(0.5*(np.cosh(xi)-np.cos(xi))/(np.cosh(xi)+np.cos(xi)))

        return val - chi*3600

    initial_guess = 10*d*np.sqrt(10*np.pi*rho/lam/tau)

    # Solve the equation.
    slv = root(fun_xi, initial_guess, args=(chi, d, lam, tau)).x[0]

    # Calculate replacement value for specific heat from xi.
    slv = lam*tau*slv**2/np.pi/rho/d**2

    return round(slv, 1)  # J/(kg K)
