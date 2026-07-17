"""绘制液滴撞击亲水与疏水壁面的密度演化。"""

from pathlib import Path
import sys

import matplotlib.pyplot as plt
import numpy as np
from matplotlib import rcParams
from scipy.io import loadmat


DATA_ROOT = Path(__file__).resolve().parent
MODEL_DIR = DATA_ROOT.parent
FILES_DIR = MODEL_DIR.parent
DOC_DIR = FILES_DIR.parent
FIG_DIR = DOC_DIR / "fig" / MODEL_DIR.name
CASE_DIR = DATA_ROOT / "wall_impact"
CONTACT_DATA = FILES_DIR / "壁面接触角模型" / "data_plot"
sys.path.insert(0, str(CONTACT_DATA))
from contact_angle_tools import measure_contact_angle  # noqa: E402

rcParams["font.family"] = "serif"
rcParams["font.serif"] = "DejaVu Serif"
rcParams["mathtext.fontset"] = "stix"

Gw_values = [0.6, -0.3]
cases = [
    loadmat(CASE_DIR / f"Gw{Gw:+.2f}.mat", squeeze_me=True)
    for Gw in Gw_values
]
angles = [
    measure_contact_angle(
        CONTACT_DATA / "contact_angle" / f"Gw{Gw:+.2f}.mat"
    )["angle"]
    for Gw in Gw_values
]
times = np.atleast_1d(cases[0]["snapshot_times"]).astype(int)
vmin = min(np.asarray(case["rho_snapshots"]).min() for case in cases)
vmax = max(np.asarray(case["rho_snapshots"]).max() for case in cases)

figure, axes = plt.subplots(4, 3, figsize=(8.5, 7.4), dpi=150)
case_labels = []
for case_index, (case, Gw, angle) in enumerate(zip(cases, Gw_values, angles)):
    snapshots = np.asarray(case["rho_snapshots"])
    angle_text = r"$\theta\approx0^\circ$" if angle == 0.0 else rf"$\theta={angle:.1f}^\circ$"
    case_labels.append(rf"$G_w={Gw:g}$" + "\n" + angle_text)
    for column, time in enumerate(times):
        row = 2 * case_index + column // 3
        panel = column % 3
        axis = axes[row, panel]
        image = axis.imshow(
            snapshots[:, :, column].T,
            origin="lower",
            cmap="coolwarm",
            vmin=0,
            vmax=8,
            interpolation="nearest",
            aspect="equal",
        )
        axis.axhline(-0.5, color="k", lw=1.0)
        axis.set_title(rf"$t={time}$", fontsize=10)
        axis.set_xticks([])
        axis.set_yticks([])
figure.text(0.025, 0.72, case_labels[0], rotation=90, va="center", ha="center")
figure.text(0.025, 0.29, case_labels[1], rotation=90, va="center", ha="center")
colorbar_axis = figure.add_axes((0.92, 0.13, 0.015, 0.74))
colorbar = figure.colorbar(image, cax=colorbar_axis)
colorbar.set_label(r"$\rho$")
FIG_DIR.mkdir(parents=True, exist_ok=True)
figure.subplots_adjust(left=0.06, right=0.89, bottom=0.05, top=0.96, wspace=0.05, hspace=0.22)
figure.savefig(FIG_DIR / "wall_impact_wettability.png", dpi=300)
plt.close(figure)
