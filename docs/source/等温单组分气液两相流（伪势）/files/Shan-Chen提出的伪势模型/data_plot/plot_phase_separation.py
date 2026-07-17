"""绘制自发相分离演化过程和最终密度直方图。"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib import rcParams
from scipy.io import loadmat


DATA_ROOT = Path(__file__).resolve().parent
MODEL_DIR = DATA_ROOT.parent
DOC_DIR = MODEL_DIR.parent.parent
FIG_DIR = DOC_DIR / "fig" / MODEL_DIR.name
CASE_FILE = DATA_ROOT / "phase_separation" / "G1.15_tau1.00.mat"

rcParams["font.family"] = "serif"
rcParams["font.serif"] = "DejaVu Serif"
rcParams["mathtext.fontset"] = "stix"

data = loadmat(CASE_FILE, squeeze_me=True)
snapshots = np.asarray(data["density_snapshots"])
steps = np.atleast_1d(data["snapshot_steps"]).astype(int)

figure, axes = plt.subplots(2, 3, figsize=(9.0, 5.7), dpi=150)
vmin = float(snapshots.min())
vmax = float(snapshots.max())
labels = ["(a)", "(b)", "(c)", "(d)", "(e)"]

for index, (axis, step) in enumerate(zip(axes.flat[:5], steps)):
    image = axis.imshow(
        snapshots[:, :, index].T,
        origin="lower",
        cmap="coolwarm",
        vmin=vmin,
        vmax=vmax,
        interpolation="nearest",
    )
    axis.set_title(rf"{labels[index]} $t={step}$")
    axis.set_xlabel(r"$x$")
    axis.set_ylabel(r"$y$")
    axis.set_aspect("equal")

histogram_axis = axes.flat[-1]
histogram_axis.hist(
    snapshots[:, :, -1].ravel(),
    bins=40,
    color="b",
    edgecolor="white",
    linewidth=0.5,
)
histogram_axis.set_xlabel(r"$\rho$")
histogram_axis.set_ylabel(r"$N$")
histogram_axis.set_title("(f) Final density histogram")
histogram_axis.tick_params(direction="in")

figure.tight_layout(rect=[0, 0, 0.88, 1])
colorbar_axis = figure.add_axes([0.90, 0.15, 0.018, 0.70])
colorbar = figure.colorbar(image, cax=colorbar_axis)
colorbar.set_label(r"$\rho$")
figure.savefig(FIG_DIR / "sc_phase_separation.png", dpi=300)
plt.close(figure)
