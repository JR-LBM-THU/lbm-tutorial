"""绘制稳定液滴和三组C_sigma的二维Yang-Laplace验证。"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib import rcParams
from scipy.io import loadmat


DATA_ROOT = Path(__file__).resolve().parent
MODEL_DIR = DATA_ROOT.parent
DOC_DIR = MODEL_DIR.parent.parent
FIG_DIR = DOC_DIR / "fig" / MODEL_DIR.name
DROPLET_DIR = DATA_ROOT / "droplet"

rcParams["font.family"] = "serif"
rcParams["font.serif"] = "DejaVu Serif"
rcParams["mathtext.fontset"] = "stix"

C_sigma_values = [0.5, 1.0, 2.0]
radii = [18, 21, 24, 27, 30]
colors = ["b", "r", "g"]
markers = ["o", "s", "^"]
fit_rows = []
all_cases = {}

for C_sigma in C_sigma_values:
    cases = []
    for radius in radii:
        case = loadmat(
            DROPLET_DIR
            / f"Tr0.80_eps2.00_Cs{C_sigma:.2f}_R{radius}.mat",
            squeeze_me=True,
        )
        cases.append(case)
    all_cases[C_sigma] = cases
    x = np.array([1 / float(case["effective_radius"]) for case in cases])
    y = np.array([float(case["pressure_difference"]) for case in cases])
    sigma = float(np.dot(x, y) / np.dot(x, x))
    residual = y - sigma * x
    origin_r_squared = 1 - np.dot(residual, residual) / np.dot(y, y)
    fit_rows.append([C_sigma, sigma, origin_r_squared])

fit_rows = np.asarray(fit_rows)
np.savetxt(
    DATA_ROOT / "laplace_fit.csv",
    fit_rows,
    delimiter=",",
    header=(
        "C_sigma,surface_tension,origin_R_squared"
    ),
    comments="",
)

representative = all_cases[1.0][0]
figure, axes = plt.subplots(1, 2, figsize=(7.5, 3.2), dpi=150)
image = axes[0].imshow(
    np.asarray(representative["rho"]).T,
    origin="lower",
    cmap="coolwarm",
    interpolation="nearest",
)
axes[0].set_aspect("equal")
axes[0].set_xlabel(r"$x$")
axes[0].set_ylabel(r"$y$")
axes[0].set_title(r"(a) $C_\sigma=1,\ R_0=18$")
colorbar = figure.colorbar(image, ax=axes[0], shrink=0.86, pad=0.03)
colorbar.set_label(r"$\rho$")

maximum_inverse_radius = 0
minimum_pressure = 0
maximum_pressure = 0
for index, (C_sigma, color, marker) in enumerate(
    zip(C_sigma_values, colors, markers)
):
    cases = all_cases[C_sigma]
    x = np.array([1 / float(case["effective_radius"]) for case in cases])
    y = np.array([float(case["pressure_difference"]) for case in cases])
    sigma = fit_rows[index, 1]
    origin_r_squared = fit_rows[index, 2]
    x_fit = np.linspace(0, 1.05 * x.max(), 100)
    axes[1].plot(
        x,
        y,
        color=color,
        marker=marker,
        ls="none",
        ms=6,
        mfc="none",
        label=(
            rf"$C_\sigma={C_sigma:g},\ \sigma={sigma:.5f},\ "
            rf"R_0^2={origin_r_squared:.3f}$"
        ),
    )
    axes[1].plot(x_fit, sigma * x_fit, color=color, ls="--", lw=1.2)
    maximum_inverse_radius = max(maximum_inverse_radius, x_fit.max())
    minimum_pressure = min(minimum_pressure, y.min())
    maximum_pressure = max(maximum_pressure, y.max())

axes[1].set_xlim(0, maximum_inverse_radius)
pressure_margin = 0.08 * (maximum_pressure - minimum_pressure)
axes[1].set_ylim(
    minimum_pressure - pressure_margin,
    maximum_pressure + pressure_margin,
)
axes[1].axhline(0, color="k", lw=1.0)
axes[1].set_xlabel(r"$1/R_{\rm eff}$")
axes[1].set_ylabel(r"$\Delta p$")
axes[1].set_title("(b) Yang-Laplace relation")
axes[1].legend(frameon=True, fontsize=8)
axes[1].tick_params(direction="in")

FIG_DIR.mkdir(parents=True, exist_ok=True)
figure.tight_layout()
figure.savefig(FIG_DIR / "improved_laplace_validation.png", dpi=300)
plt.close(figure)
