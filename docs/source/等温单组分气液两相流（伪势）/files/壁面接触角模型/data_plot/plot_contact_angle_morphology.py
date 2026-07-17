"""绘制疏水、中性和亲水壁面上的平衡液滴密度云图。"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib import rcParams

from contact_angle_tools import measure_contact_angle


DATA_ROOT = Path(__file__).resolve().parent
MODEL_DIR = DATA_ROOT.parent
DOC_DIR = MODEL_DIR.parent.parent
FIG_DIR = DOC_DIR / "fig" / MODEL_DIR.name
CASE_DIR = DATA_ROOT / "contact_angle"

rcParams["font.family"] = "serif"
rcParams["font.serif"] = "DejaVu Serif"
rcParams["mathtext.fontset"] = "stix"

Gw_values = [-0.3, 0.0, 0.6]
results = [
    measure_contact_angle(CASE_DIR / f"Gw{Gw:+.2f}.mat") for Gw in Gw_values
]
vmin = min(float(result["case"]["rho_vapor"]) for result in results)
vmax = max(float(result["case"]["rho_liquid"]) for result in results)

figure, axes = plt.subplots(1, 3, figsize=(9, 2.8), dpi=150)
for axis, Gw, result in zip(axes, Gw_values, results):
    rho = result["rho"]
    image = axis.imshow(
        rho.T,
        origin="lower",
        extent=(0.5, rho.shape[0] + 0.5, 0.5, rho.shape[1] + 0.5),
        cmap="coolwarm",
        vmin=0,
        vmax=8,
        interpolation="nearest",
        aspect="equal",
    )
    points = result["contour"]
    axis.plot(points[:, 0], points[:, 1], "k-", lw=1.0)
    axis.axhline(0.5, color="k", lw=1.2)
    if result["complete_wetting"]:
        title = rf"$G_w={Gw:g},\ \theta\approx0^\circ$"
    else:
        title = rf"$G_w={Gw:g},\ \theta={result['angle']:.1f}^\circ$"
    axis.set_title(title, fontsize=10)
    axis.set_xlabel(r"$x$")
    axis.tick_params(direction="in")
axes[0].set_ylabel(r"$y$")
colorbar_axis = figure.add_axes((0.92, 0.25, 0.015, 0.5))
colorbar = figure.colorbar(image, cax=colorbar_axis)
colorbar.set_label(r"$\rho$")
FIG_DIR.mkdir(parents=True, exist_ok=True)
figure.subplots_adjust(left=0.07, right=0.90, bottom=0.17, top=0.88, wspace=0.18)
figure.savefig(FIG_DIR / "contact_angle_morphology.png", dpi=300)
plt.close(figure)
