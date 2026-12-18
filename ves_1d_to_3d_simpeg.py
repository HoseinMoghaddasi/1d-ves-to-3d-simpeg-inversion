"""
Upcycling Legacy 1D VES Soundings into 3D Resistivity Models (SimPEG)
=====================================================================
Author: Hosein Moghaddasi — Principal Exploration Geophysicist | JK Geoscience Partners
ORCID:  0009-0008-0943-3407

Workflow Overview:
1. Reconstructs true 3D (A, B, M, N) electrode geometry from multi-azimuth 1D VES data.
2. Converts apparent resistivity (Ro_a) to normalized potential (dV/I) via exact geometric factor K.
3. Builds an adaptive Octree (TreeMesh) refined around electrode locations.
4. Runs 3D nodal DC resistivity inversion in SimPEG with custom Huber outlier reweighting,
   sensitivity weights, and horizontally favored smoothness (alpha_z = 0.25) to preserve sharp
   stratigraphic/bedrock contacts.
5. Computes 95th-percentile normalized Jacobian sensitivity to mask unconstrained cells.
6. Exports an interactive 3D Plotly HTML model and launches an interactive 2D slice dashboard.
"""

import os
import gc

os.environ["KMP_DUPLICATE_LIB_OK"] = "TRUE"
os.environ["OMP_NUM_THREADS"] = "8"
os.environ["MKL_NUM_THREADS"] = "8"

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

import plotly.graph_objects as go
import ipywidgets as widgets
from IPython.display import display

import discretize
from discretize import TreeMesh
from discretize.utils import mesh_builder_xyz, refine_tree_xyz

from simpeg import (
    data, data_misfit, directives, inversion,
    inverse_problem, maps, optimization, regularization
)
import simpeg.electromagnetics.static.resistivity as dc

try:
    from pymatsolver import Pardiso as Solver
    print("Pardiso high-performance solver loaded.")
except ImportError:
    try:
        from simpeg import SolverLU as Solver
    except ImportError:
        from simpeg.utils.solver_utils import SolverLU as Solver
    print("Using standard SolverLU solver.")

gc.collect()

# =========================================================================
# Project Configuration (Adjust for your survey geometry and AB/2 spread)
# =========================================================================
INPUT_CSV = "ves_s1_s10_electrodes.csv"
FLAT_SURFACE_Z = 0.0
INJECTED_CURRENT_A = 1.0
CORE_CELL_SIZE = [1.5, 1.5, 1.0]
# Note: For larger AB/2 spreads (>100 m), increase HORIZONTAL_PADDING_M to 2x-3x max AB/2
# to prevent numerical boundary effects in 3D DC nodal simulations.
HORIZONTAL_PADDING_M = 40.0
BOTTOM_PADDING_M = 140.0
DEPTH_CORE_M = 105.0
MAX_DISPLAY_DEPTH_M = 100.0
HUBER_CUTOFF = 1.5
SENS_CUTOFF_3D = 1e-3
OUTPUT_HTML = "VES_3D_Model_100m_Depth.html"

# =========================================================================
# Step 1: Load 3D Georeferenced VES Electrode Data (Flat Surface Z = 0)
# =========================================================================
if not os.path.exists(INPUT_CSV):
    raise FileNotFoundError(f"File '{INPUT_CSV}' not found!")

df = pd.read_csv(INPUT_CSV)
df = df.dropna(subset=["Ro_a"])
df = df[df["Ro_a"] > 0].reset_index(drop=True)

source_list = []
dobs_list = []
std_list = []
all_electrode_pts = []

# Note: Assumes standard positive Schlumberger/collinear polarity (A-M-N-B).
for _, row in df.iterrows():
    A = np.array([row["A_E"], row["A_N"], FLAT_SURFACE_Z])
    B = np.array([row["B_E"], row["B_N"], FLAT_SURFACE_Z])
    M = np.array([row["M_E"], row["M_N"], FLAT_SURFACE_Z])
    N = np.array([row["N_E"], row["N_N"], FLAT_SURFACE_Z])

    all_electrode_pts.extend([A, B, M, N])

    eps = 1e-12
    rAM = np.linalg.norm(A - M)
    rBM = np.linalg.norm(B - M)
    rAN = np.linalg.norm(A - N)
    rBN = np.linalg.norm(B - N)
    term = (1 / (rAM + eps) - 1 / (rBM + eps)) - (1 / (rAN + eps) - 1 / (rBN + eps))

    if abs(term) < eps:
        continue

    K = abs(2 * np.pi / term)
    dV_obs = row["Ro_a"] * INJECTED_CURRENT_A / K  # V/I

    rx = dc.receivers.Dipole(locations_m=M.reshape(1, 3), locations_n=N.reshape(1, 3))
    src = dc.sources.Dipole([rx], location_a=A, location_b=B, current=INJECTED_CURRENT_A)

    source_list.append(src)
    dobs_list.append(dV_obs)
    std_list.append(abs(dV_obs) * 0.03 + 1e-4)

survey = dc.Survey(source_list)
data_obj = data.Data(
    survey=survey,
    dobs=np.array(dobs_list),
    standard_deviation=np.array(std_list),
)
all_electrode_pts = np.array(all_electrode_pts)
print(f"Valid 3D VES data points: {data_obj.nD}")

unique_stations = df.groupby("Station").first().reset_index()

# =========================================================================
# Step 2: Adaptive Octree (TreeMesh) Generation
# =========================================================================
mesh = mesh_builder_xyz(
    all_electrode_pts,
    CORE_CELL_SIZE,
    padding_distance=[
        [HORIZONTAL_PADDING_M, HORIZONTAL_PADDING_M],
        [HORIZONTAL_PADDING_M, HORIZONTAL_PADDING_M],
        [BOTTOM_PADDING_M, 0.0],
    ],
    mesh_type="tree",
    depth_core=DEPTH_CORE_M,
)

mesh = refine_tree_xyz(
    mesh, all_electrode_pts, method="radial", octree_levels=[2, 3], finalize=True
)

cc = mesh.cell_centers
active_cells = cc[:, 2] <= FLAT_SURFACE_Z
survey.drape_electrodes_on_topography(mesh, active_cells)

print(f"3D mesh constructed. Total cells: {mesh.nC} | Active cells: {active_cells.sum()}")

# =========================================================================
# Step 3: Initial Model, Huber Data Reweighting & 3D DC Inversion
# =========================================================================
median_rho = np.median(df["Ro_a"])
m0 = np.ones(active_cells.sum()) * np.log(1.0 / median_rho)

act_map = maps.InjectActiveCells(mesh, active_cells, np.log(1e-8))
mapping = maps.ExpMap(mesh) * act_map

# Note: storeJ=True accelerates small/medium grids; set storeJ=False for very large meshes.
simulation = dc.Simulation3DNodal(
    mesh=mesh, survey=survey, sigmaMap=mapping, solver=Solver, storeJ=True
)

dmis = data_misfit.L2DataMisfit(data=data_obj, simulation=simulation)

# Reduced alpha_z preserves sharp sub-horizontal contacts (e.g., alluvial aquifer over bedrock)
reg = regularization.WeightedLeastSquares(
    mesh=mesh,
    active_cells=active_cells,
    reference_model=m0,
    alpha_s=0.01,
    alpha_x=1.0,
    alpha_y=1.0,
    alpha_z=0.25,
)

opt = optimization.ProjectedGNCG(
    maxIter=12,
    maxIterCG=20,
    tolCG=1e-3,
    lower=np.log(1 / 10000),
    upper=np.log(1 / 1),
)
opt.remember("xc")

inv_prob = inverse_problem.BaseInvProblem(dmis, reg, opt)


class DirectiveHuberDataReweighting(directives.InversionDirective):
    """Robust Huber reweighting to down-weight noisy legacy VES outlier readings."""

    def __init__(self, huber_cutoff=1.5, **kwargs):
        super().__init__(**kwargs)
        self.huber_cutoff = huber_cutoff
        self.base_uncert = None

    def _get_dmis(self):
        if hasattr(self.dmisfit, "objfcts"):
            return self.dmisfit.objfcts[0]
        return self.dmisfit

    def initialize(self):
        dmis_obj = self._get_dmis()
        self.base_uncert = dmis_obj.data.standard_deviation.copy()

    def endIter(self):
        dmis_obj = self._get_dmis()
        dpred = self.invProb.dpred
        dobs_val = dmis_obj.data.dobs
        r = np.abs((dpred - dobs_val) / self.base_uncert)
        c = self.huber_cutoff
        w = np.ones_like(r)
        outliers = r > c
        w[outliers] = np.sqrt(c / r[outliers])
        dmis_obj.W = discretize.utils.sdiag(w / self.base_uncert)


save_dict = directives.SaveOutputDictEveryIteration()

directive_list = [
    DirectiveHuberDataReweighting(huber_cutoff=HUBER_CUTOFF),
    directives.UpdateSensitivityWeights(every_iteration=False),
    directives.BetaEstimate_ByEig(beta0_ratio=1e0),
    directives.UpdatePreconditioner(),
    directives.BetaSchedule(coolingFactor=2.0, coolingRate=1),
    directives.TargetMisfit(chifact=1.0),
    save_dict,
]

inv = inversion.BaseInversion(inv_prob, directiveList=directive_list)

print("\nRunning 3D DC resistivity inversion...")
mopt = inv.run(m0)
print("3D inversion completed successfully!")

# =========================================================================
# Step 4: Jacobian Sensitivity Normalization (95th Percentile Clipping)
# =========================================================================
print("\nComputing normalized Jacobian sensitivity...")
J = simulation.getJ(mopt)
W = 1.0 / data_obj.standard_deviation
sens_raw = np.sum(np.abs(W[:, None] * J), axis=0)

p95_sens = np.percentile(sens_raw, 95)
norm_sens = np.clip(sens_raw / p95_sens, 1e-8, 1.0)

full_sens = np.zeros(mesh.nC)
full_sens[active_cells] = norm_sens
rho_final = 1.0 / (mapping * mopt)

# =========================================================================
# Step 5: Interactive 3D Plotly HTML Export
# =========================================================================
core_depth_mask = cc[:, 2] >= -MAX_DISPLAY_DEPTH_M
mask_3d = (full_sens >= SENS_CUTOFF_3D) & active_cells & core_depth_mask

x_sens, y_sens, z_sens = cc[mask_3d, 0], cc[mask_3d, 1], cc[mask_3d, 2]
rho_sens = rho_final[mask_3d]

fig_3d = go.Figure()
fig_3d.add_trace(
    go.Scatter3d(
        x=x_sens,
        y=y_sens,
        z=z_sens,
        mode="markers",
        marker=dict(
            size=4.5,
            color=np.log10(rho_sens),
            colorscale="Turbo",
            cmin=np.log10(max(np.percentile(rho_sens, 2), 5.0)),
            cmax=np.log10(min(np.percentile(rho_sens, 98), 350.0)),
            colorbar=dict(
                title="<b>Resistivity</b><br>(Ohm-m)",
                tickvals=np.log10([10, 20, 40, 80, 150, 300]),
                ticktext=["10", "20", "40", "80", "150", "300"],
                len=0.75,
            ),
            opacity=0.75,
        ),
        text=[
            f"<b>Easting:</b> {x:.1f} m<br><b>Northing:</b> {y:.1f} m<br><b>Depth:</b> {-z:.1f} m<br><b>Resistivity:</b> {r:.1f} Ohm-m"
            for x, y, z, r in zip(x_sens, y_sens, z_sens, rho_sens)
        ],
        hoverinfo="text",
        name=f"Resistivity (0 to {int(MAX_DISPLAY_DEPTH_M)} m)",
    )
)

fig_3d.add_trace(
    go.Scatter3d(
        x=unique_stations["Center_E"],
        y=unique_stations["Center_N"],
        z=np.zeros(len(unique_stations)),
        mode="markers+text",
        marker=dict(size=8, color="black", symbol="diamond"),
        text=unique_stations["Station"],
        textposition="top center",
        name="VES Stations",
    )
)

fig_3d.update_layout(
    title=f"<b>3D Resistivity Inversion Model (Depth down to {int(MAX_DISPLAY_DEPTH_M)} m)</b>",
    scene=dict(
        xaxis_title="Easting (m)",
        yaxis_title="Northing (m)",
        zaxis_title="Depth (m)",
        zaxis=dict(range=[-(MAX_DISPLAY_DEPTH_M + 5), 5]),
        aspectratio=dict(x=1, y=1, z=0.4),
    ),
    template="plotly_white",
    height=800,
)
fig_3d.write_html(OUTPUT_HTML)
print(f"Saved interactive 3D HTML model: '{OUTPUT_HTML}'")

# =========================================================================
# Step 6: Interactive 2D Slice Dashboard (Jupyter Widgets)
# =========================================================================
saved_iters = sorted(list(save_dict.outDict.keys()))
best_iter = saved_iters[-1]


def plot_3d_slice(iteration, slice_axis, slice_coord, sens_log10):
    m_it = save_dict.outDict[iteration]["m"]
    rho_display = (1.0 / (mapping * m_it)).copy()
    mask = (full_sens < 10**sens_log10) | (~active_cells) | (cc[:, 2] < -MAX_DISPLAY_DEPTH_M)
    rho_display[mask] = np.nan

    fig, ax = plt.subplots(1, 1, figsize=(11, 6))
    ax.set_facecolor("#e0e0e0")

    if slice_axis == "Z-Slice (Map View)":
        normal = "Z"
        ax.scatter(
            unique_stations["Center_E"], unique_stations["Center_N"],
            color="yellow", marker="*", s=160, edgecolor="black", linewidth=1.2,
            zorder=5, label="VES Soundings",
        )
        for _, st_row in unique_stations.iterrows():
            ax.text(
                st_row["Center_E"], st_row["Center_N"] + 5, str(st_row["Station"]),
                fontsize=9, fontweight="bold", ha="center", va="bottom", zorder=6,
                bbox=dict(boxstyle="round,pad=0.2", facecolor="white", alpha=0.8, edgecolor="black", linewidth=0.5),
            )
        ax.set_xlabel("Easting (X - m)", fontweight="bold")
        ax.set_ylabel("Northing (Y - m)", fontweight="bold")
        title_prefix = f"Map Slice at Depth Z = {slice_coord:.1f} m"
    elif slice_axis == "Y-Slice (E-W Section)":
        normal = "Y"
        ax.scatter(
            unique_stations["Center_E"], np.zeros(len(unique_stations)),
            color="yellow", marker="v", s=100, edgecolor="black", linewidth=1.2,
            zorder=5, label="VES Soundings",
        )
        for _, st_row in unique_stations.iterrows():
            alpha_val = 1.0 if abs(st_row["Center_N"] - slice_coord) <= 30.0 else 0.45
            ax.text(
                st_row["Center_E"], 2.5, str(st_row["Station"]),
                fontsize=8, fontweight="bold", ha="center", va="bottom", color="black", alpha=alpha_val, zorder=6,
                bbox=dict(boxstyle="round,pad=0.15", facecolor="white", alpha=alpha_val * 0.8, edgecolor="gray", linewidth=0.5),
            )
        ax.set_xlabel("Easting (X - m)", fontweight="bold")
        ax.set_ylabel("Depth (Z - m)", fontweight="bold")
        ax.set_ylim([-MAX_DISPLAY_DEPTH_M, 10.0])
        title_prefix = f"E-W Section at Northing Y = {slice_coord:.1f} m"
    else:
        normal = "X"
        ax.scatter(
            unique_stations["Center_N"], np.zeros(len(unique_stations)),
            color="yellow", marker="v", s=100, edgecolor="black", linewidth=1.2,
            zorder=5, label="VES Soundings",
        )
        for _, st_row in unique_stations.iterrows():
            alpha_val = 1.0 if abs(st_row["Center_E"] - slice_coord) <= 30.0 else 0.45
            ax.text(
                st_row["Center_N"], 2.5, str(st_row["Station"]),
                fontsize=8, fontweight="bold", ha="center", va="bottom", color="black", alpha=alpha_val, zorder=6,
                bbox=dict(boxstyle="round,pad=0.15", facecolor="white", alpha=alpha_val * 0.8, edgecolor="gray", linewidth=0.5),
            )
        ax.set_xlabel("Northing (Y - m)", fontweight="bold")
        ax.set_ylabel("Depth (Z - m)", fontweight="bold")
        ax.set_ylim([-MAX_DISPLAY_DEPTH_M, 10.0])
        title_prefix = f"N-S Section at Easting X = {slice_coord:.1f} m"

    try:
        out = mesh.plot_slice(
            rho_display, normal=normal, ind=None, slice_loc=slice_coord,
            ax=ax, pcolor_opts={"cmap": "turbo", "norm": LogNorm(vmin=10, vmax=300)},
        )
        cb = plt.colorbar(out[0], ax=ax, fraction=0.04, pad=0.04)
        cb.set_label("Resistivity (Ohm-m)", fontweight="bold")
    except Exception:
        ax.text(0.5, 0.5, "Slice position is outside the active mesh domain", ha="center", va="center", transform=ax.transAxes, fontsize=12, color="red")

    ax.set_title(f"{title_prefix} | Iteration: {iteration}", fontsize=13, fontweight="bold")
    ax.legend(loc="upper right", framealpha=0.9)
    ax.grid(True, linestyle=":", alpha=0.6)
    plt.tight_layout()
    plt.show()


iter_slider = widgets.IntSlider(min=saved_iters[0], max=saved_iters[-1], value=best_iter, description="Iteration:")
axis_dropdown = widgets.Dropdown(options=["Z-Slice (Map View)", "Y-Slice (E-W Section)", "X-Slice (N-S Section)"], value="Y-Slice (E-W Section)", description="Section:")
coord_slider = widgets.FloatSlider(min=cc[:, 1].min(), max=cc[:, 1].max(), step=5, value=unique_stations["Center_N"].mean(), description="Position:")
sens_slider = widgets.FloatSlider(min=-5.0, max=-1.0, step=0.25, value=-3.0, description="Sensitivity (Log):")


def update_coord_bounds(*_):
    if axis_dropdown.value == "Z-Slice (Map View)":
        coord_slider.min, coord_slider.max, coord_slider.value = -MAX_DISPLAY_DEPTH_M, 0.0, -20.0
    elif axis_dropdown.value == "Y-Slice (E-W Section)":
        coord_slider.min, coord_slider.max = round(cc[:, 1].min(), -1), round(cc[:, 1].max(), -1)
        coord_slider.value = round(unique_stations["Center_N"].mean(), -1)
    else:
        coord_slider.min, coord_slider.max = round(cc[:, 0].min(), -1), round(cc[:, 0].max(), -1)
        coord_slider.value = round(unique_stations["Center_E"].mean(), -1)


axis_dropdown.observe(update_coord_bounds, "value")
update_coord_bounds()
display(widgets.interactive(plot_3d_slice, iteration=iter_slider, slice_axis=axis_dropdown, slice_coord=coord_slider, sens_log10=sens_slider))
