"""汇总液滴case，执行过原点拟合并输出Yang-Laplace图和CSV。"""

import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib import rcParams
from scipy.io import loadmat


DATA_ROOT = Path(__file__).resolve().parent
MODEL_DIR = DATA_ROOT.parent
DOC_DIR = MODEL_DIR.parent.parent
FIG_DIR = DOC_DIR / "fig" / MODEL_DIR.name
CASE_DIR = DATA_ROOT / "laplace_validation"

rcParams["font.family"] = "serif"
rcParams["font.serif"] = "DejaVu Serif"
rcParams["mathtext.fontset"] = "stix"

records = []
for case_file in sorted(CASE_DIR.glob("G*_R*.mat")):
    data = loadmat(case_file, squeeze_me=True)
    records.append(
        {
            "G_ratio": float(data["G_ratio"]),
            "initial_radius": int(data["initial_radius"]),
            "rho_gas": float(data["rho_gas"]),
            "rho_liquid": float(data["rho_liquid"]),
            "effective_radius": float(data["effective_radius"]),
            "pressure_difference": float(data["pressure_difference"]),
            "rho": np.asarray(data["rho"]),
        }
    )

ratios = np.array(sorted({record["G_ratio"] for record in records}))
colors = ["b", "r", "g"]
markers = ["o", "s", "^"]
fit_results = []

figure, axes = plt.subplots(1, 2, figsize=(8.3, 3.5), dpi=150)
representative = next(
    record
    for record in records
    if np.isclose(record["G_ratio"], 1.15)
    and record["initial_radius"] == 21
)
density = representative["rho"]
image = axes[0].imshow(
    density.T,
    origin="lower",
    cmap="coolwarm",
    vmin=float(density.min()),
    vmax=float(density.max()),
    interpolation="bilinear",
)
axes[0].set_xlabel(r"$x$")
axes[0].set_ylabel(r"$y$")
axes[0].set_title(r"(a) Stable droplet, $G/G_c=1.15$")
axes[0].set_aspect("equal")
colorbar = figure.colorbar(image, ax=axes[0], shrink=0.88)
colorbar.set_label(r"$\rho$")

for ratio, color, marker in zip(ratios, colors, markers):
    group = sorted(
        (record for record in records if np.isclose(record["G_ratio"], ratio)),
        key=lambda record: record["initial_radius"],
    )
    inverse_radius = np.array(
        [1 / record["effective_radius"] for record in group]
    )
    pressure = np.array([record["pressure_difference"] for record in group])
    sigma = np.dot(inverse_radius, pressure) / np.dot(
        inverse_radius, inverse_radius
    )
    fitted_pressure = sigma * inverse_radius
    r_squared = 1 - np.sum((pressure - fitted_pressure) ** 2) / np.sum(
        pressure**2
    )
    fit_results.append(
        {
            "G_ratio": ratio,
            "rho_gas": group[0]["rho_gas"],
            "rho_liquid": group[0]["rho_liquid"],
            "sigma": sigma,
            "r_squared": r_squared,
        }
    )

    fit_x = np.linspace(0, 1.05 * inverse_radius.max())
    axes[1].plot(
        inverse_radius,
        pressure,
        linestyle="none",
        marker=marker,
        mfc="none",
        mec=color,
        ms=6,
        label=rf"$G/G_c={ratio:.2f},\ \sigma={sigma:.5f}$",
    )
    axes[1].plot(fit_x, sigma * fit_x, "--", color=color, lw=1.5)

with (DATA_ROOT / "laplace_fit.csv").open(
    "w", newline="", encoding="utf-8"
) as csv_file:
    writer = csv.writer(csv_file)
    writer.writerow(
        [
            "G_over_Gc",
            "rho_g",
            "rho_l",
            "surface_tension",
            "origin_R_squared",
        ]
    )
    for result in fit_results:
        writer.writerow(
            [
                result["G_ratio"],
                result["rho_gas"],
                result["rho_liquid"],
                result["sigma"],
                result["r_squared"],
            ]
        )

axes[1].set_xlabel(r"$1/R_{\mathrm{eff}}$")
axes[1].set_ylabel(r"$\Delta p$")
axes[1].set_title("(b) Two-dimensional Yang-Laplace relation")
axes[1].set_xlim(left=0)
axes[1].set_ylim(bottom=0)
axes[1].tick_params(direction="in")
axes[1].legend(fontsize=8, frameon=True)
figure.tight_layout()
figure.savefig(FIG_DIR / "sc_laplace_validation.png", dpi=300)
plt.close(figure)
