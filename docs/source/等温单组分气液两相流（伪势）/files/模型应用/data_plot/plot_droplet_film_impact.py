"""绘制液滴撞击薄液膜并形成稳定液冠的密度演化。"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib import rcParams
from scipy.io import loadmat


DATA_ROOT = Path(__file__).resolve().parent
MODEL_DIR = DATA_ROOT.parent
DOC_DIR = MODEL_DIR.parent.parent
FIG_DIR = DOC_DIR / "fig" / MODEL_DIR.name
CASE_FILE = DATA_ROOT / "film_impact" / "film_impact.mat"

rcParams["font.family"] = "serif"
rcParams["font.serif"] = "DejaVu Serif"
rcParams["mathtext.fontset"] = "stix"

case = loadmat(CASE_FILE, squeeze_me=True)
snapshots = np.asarray(case["rho_snapshots"])
times = np.atleast_1d(case["snapshot_times"]).astype(int)

figure, axes = plt.subplots(2, 3, figsize=(8.5, 4.8), dpi=150)
for column, time in enumerate(times):
    axis = axes[column // 3, column % 3]
    image = axis.imshow(
        snapshots[:, :, column].T,
        origin="lower",
        cmap="coolwarm",
        vmin=0,
        vmax=8,
        interpolation="nearest",
        aspect="equal",
    )
    axis.set_ylim(-0.5, 100)
    axis.set_title(rf"$t={time}$", fontsize=10)
    axis.set_xticks([])
    axis.set_yticks([])
axes[0, 0].set_ylabel(r"$y$")
axes[1, 0].set_ylabel(r"$y$")
colorbar_axis = figure.add_axes((0.92, 0.25, 0.015, 0.5))
colorbar = figure.colorbar(image, cax=colorbar_axis)
colorbar.set_label(r"$\rho$")
FIG_DIR.mkdir(parents=True, exist_ok=True)
figure.subplots_adjust(left=0.05, right=0.89, bottom=0.07, top=0.94, wspace=0.05, hspace=0.20)
figure.savefig(FIG_DIR / "droplet_film_impact.png", dpi=300)
plt.close(figure)
