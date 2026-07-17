"""比较不同润湿参数下的泊肃叶速度和密度误差。"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib import rcParams
from scipy.io import loadmat


DATA_ROOT = Path(__file__).resolve().parent
MODEL_DIR = DATA_ROOT.parent
DOC_DIR = MODEL_DIR.parent.parent
FIG_DIR = DOC_DIR / "fig" / MODEL_DIR.name
CASE_DIR = DATA_ROOT / "poiseuille"

rcParams["font.family"] = "serif"
rcParams["font.serif"] = "DejaVu Serif"
rcParams["mathtext.fontset"] = "stix"

Gw_values = [-0.5, 0.0, 0.5]
colors = ["b", "r", "g"]
markers = ["o", "s", "^"]
cases = [
    loadmat(CASE_DIR / f"Gw{Gw:+.2f}.mat", squeeze_me=True)
    for Gw in Gw_values
]
ny = np.asarray(cases[0]["rho"]).shape[1]
y = np.arange(ny, dtype=float) + 0.5
height = float(ny)
acceleration = float(cases[0]["body_acceleration"])
viscosity = float(cases[0]["kinematic_viscosity"])
analytical = acceleration * y * (height - y) / (2 * viscosity)
reference_profile = np.asarray(cases[1]["physical_u"]).mean(axis=0)

rows = []
profiles = []
for Gw, case in zip(Gw_values, cases):
    rho = np.asarray(case["rho"])
    profile = np.asarray(case["physical_u"]).mean(axis=0)
    profiles.append(profile)
    analytical_error = np.sqrt(np.mean((profile - analytical) ** 2)) / np.max(
        analytical
    )
    additional_error = np.max(np.abs(profile - reference_profile)) / np.max(
        reference_profile
    )
    density_fluctuation = (rho.max() - rho.min()) / rho.mean()
    rows.append(
        [
            Gw,
            analytical_error,
            additional_error,
            density_fluctuation,
            int(case["steps"]),
            float(case["mass_drift"]),
        ]
    )
rows = np.asarray(rows)
np.savetxt(
    DATA_ROOT / "poiseuille_error.csv",
    rows,
    delimiter=",",
    header=(
        "Gw,normalized_analytical_L2,additional_velocity_error,"
        "relative_density_fluctuation,steps,mass_drift"
    ),
    comments="",
)

figure, axes = plt.subplots(1, 2, figsize=(7.2, 3.2), dpi=150)
axes[0].plot(analytical / analytical.max(), y / height, "k-", lw=1.5, label="Analytical")
for Gw, color, marker, profile in zip(Gw_values, colors, markers, profiles):
    axes[0].plot(
        profile[::3] / analytical.max(),
        y[::3] / height,
        color=color,
        marker=marker,
        ls="none",
        ms=5,
        mfc="none",
        label=rf"$G_w={Gw:g}$",
    )
axes[0].set_xlabel(r"$u_x/u_{\max}^{\mathrm{th}}$")
axes[0].set_ylabel(r"$y/H$")
axes[0].set_title("(a) Velocity profile")
axes[0].legend(frameon=True, fontsize=8)
axes[0].tick_params(direction="in")

metric = np.maximum(rows[:, 3], 1.0e-18)
axes[1].bar(np.arange(3), metric, color="none", edgecolor=colors, linewidth=1.2)
axes[1].set_xticks(np.arange(3), [rf"${Gw:g}$" for Gw in Gw_values])
axes[1].set_yscale("log")
axes[1].set_xlabel(r"$G_w$")
axes[1].set_ylabel(r"$(\rho_{\max}-\rho_{\min})/\bar\rho$")
axes[1].set_title("(b) Density fluctuation")
axes[1].tick_params(direction="in")

FIG_DIR.mkdir(parents=True, exist_ok=True)
figure.tight_layout()
figure.savefig(FIG_DIR / "poiseuille_wettability.png", dpi=300)
plt.close(figure)
