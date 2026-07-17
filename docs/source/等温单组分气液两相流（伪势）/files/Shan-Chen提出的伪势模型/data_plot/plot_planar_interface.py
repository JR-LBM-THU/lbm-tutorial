"""绘制代表性的液-气-液双平面界面密度场。"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib import rcParams
from scipy.io import loadmat


DATA_ROOT = Path(__file__).resolve().parent
MODEL_DIR = DATA_ROOT.parent
DOC_DIR = MODEL_DIR.parent.parent
FIG_DIR = DOC_DIR / "fig" / MODEL_DIR.name
CASE_FILE = (
    DATA_ROOT / "thermodynamic_consistency" / "G1.15_tau1.00.mat"
)

rcParams["font.family"] = "serif"
rcParams["font.serif"] = "DejaVu Serif"
rcParams["mathtext.fontset"] = "stix"

data = loadmat(CASE_FILE, squeeze_me=True)
density = np.asarray(data["rho"])
ratio = float(data["G_ratio"])
tau = float(data["tau"])

figure, axis = plt.subplots(figsize=(5.0, 4.0), dpi=150)
image = axis.imshow(
    density.T,
    origin="lower",
    cmap="coolwarm",
    vmin=float(density.min()),
    vmax=float(density.max()),
    interpolation="bilinear",
)
axis.set_xlabel(r"$x$")
axis.set_ylabel(r"$y$")
axis.set_title(rf"$G/G_c={ratio:.2f},\ \tau={tau:g}$")
axis.set_aspect("auto")
colorbar = figure.colorbar(image, ax=axis)
colorbar.set_label(r"$\rho$")
figure.tight_layout()
figure.savefig(FIG_DIR / "sc_planar_interface.png", dpi=300)
plt.close(figure)
