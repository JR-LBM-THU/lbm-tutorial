"""绘制两个等径液滴正碰和偏心碰撞的密度演化。"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib import rcParams
from scipy.io import loadmat


DATA_ROOT = Path(__file__).resolve().parent
MODEL_DIR = DATA_ROOT.parent
DOC_DIR = MODEL_DIR.parent.parent
FIG_DIR = DOC_DIR / "fig" / MODEL_DIR.name
CASE_DIR = DATA_ROOT / "droplet_collision"

rcParams["font.family"] = "serif"
rcParams["font.serif"] = "DejaVu Serif"
rcParams["mathtext.fontset"] = "stix"

cases = [
    loadmat(CASE_DIR / "head_on.mat", squeeze_me=True),
    loadmat(CASE_DIR / "off_center.mat", squeeze_me=True),
]
row_labels = ["Head-on", "Off-center"]
times = np.atleast_1d(cases[0]["snapshot_times"]).astype(int)
vmin = min(np.asarray(case["rho_snapshots"]).min() for case in cases)
vmax = max(np.asarray(case["rho_snapshots"]).max() for case in cases)

figure, axes = plt.subplots(4, 3, figsize=(8.5, 7.4), dpi=150)
for case_index, (case, row_label) in enumerate(zip(cases, row_labels)):
    snapshots = np.asarray(case["rho_snapshots"])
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
        axis.set_title(rf"$t={time}$", fontsize=10)
        axis.set_xticks([])
        axis.set_yticks([])
figure.text(0.025, 0.72, row_labels[0], rotation=90, va="center", ha="center")
figure.text(0.025, 0.29, row_labels[1], rotation=90, va="center", ha="center")
colorbar_axis = figure.add_axes((0.92, 0.13, 0.015, 0.74))
colorbar = figure.colorbar(image, cax=colorbar_axis)
colorbar.set_label(r"$\rho$")
FIG_DIR.mkdir(parents=True, exist_ok=True)
figure.subplots_adjust(left=0.06, right=0.89, bottom=0.05, top=0.96, wspace=0.05, hspace=0.22)
figure.savefig(FIG_DIR / "droplet_collision.png", dpi=300)
plt.close(figure)
