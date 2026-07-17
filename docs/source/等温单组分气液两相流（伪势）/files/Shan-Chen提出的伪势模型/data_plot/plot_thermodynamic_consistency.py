"""汇总平面界面case，绘制共存曲线并输出CSV。"""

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
CASE_DIR = DATA_ROOT / "thermodynamic_consistency"

rcParams["font.family"] = "serif"
rcParams["font.serif"] = "DejaVu Serif"
rcParams["mathtext.fontset"] = "stix"

records = []
for case_file in sorted(CASE_DIR.glob("G*_tau*.mat")):
    data = loadmat(case_file, squeeze_me=True)
    records.append(
        {
            "G_ratio": float(data["G_ratio"]),
            "tau": float(data["tau"]),
            "rho_gas": float(data["rho_gas"]),
            "rho_liquid": float(data["rho_liquid"]),
            "rho_gas_maxwell": float(data["rho_gas_maxwell"]),
            "rho_liquid_maxwell": float(data["rho_liquid_maxwell"]),
            "steps": int(data["steps"]),
        }
    )

ratios = np.array(sorted({record["G_ratio"] for record in records}))
taus = np.array(sorted({record["tau"] for record in records}))
rho_gas = np.zeros((len(ratios), len(taus)))
rho_liquid = np.zeros_like(rho_gas)
rho_gas_maxwell = np.zeros(len(ratios))
rho_liquid_maxwell = np.zeros(len(ratios))

for record in records:
    i = np.where(np.isclose(ratios, record["G_ratio"]))[0][0]
    j = np.where(np.isclose(taus, record["tau"]))[0][0]
    rho_gas[i, j] = record["rho_gas"]
    rho_liquid[i, j] = record["rho_liquid"]
    rho_gas_maxwell[i] = record["rho_gas_maxwell"]
    rho_liquid_maxwell[i] = record["rho_liquid_maxwell"]

with (DATA_ROOT / "coexistence_density.csv").open(
    "w", newline="", encoding="utf-8"
) as csv_file:
    writer = csv.writer(csv_file)
    writer.writerow(
        [
            "G_over_Gc",
            "tau",
            "rho_g_Maxwell",
            "rho_l_Maxwell",
            "rho_g_LBM",
            "rho_l_LBM",
            "steps",
        ]
    )
    for record in records:
        writer.writerow(
            [
                record["G_ratio"],
                record["tau"],
                record["rho_gas_maxwell"],
                record["rho_liquid_maxwell"],
                record["rho_gas"],
                record["rho_liquid"],
                record["steps"],
            ]
        )

curve = loadmat(CASE_DIR / "maxwell_curve.mat", squeeze_me=True)
curve_ratio = np.atleast_1d(curve["G_ratio_curve"])
curve_gas = np.atleast_1d(curve["rho_gas_curve"])
curve_liquid = np.atleast_1d(curve["rho_liquid_curve"])

colors = ["b", "r", "g"]
markers = ["o", "s", "^"]
figure, axes = plt.subplots(1, 2, figsize=(8.3, 3.5), dpi=150)

axes[0].plot(curve_ratio, curve_gas, "k-", lw=1.5, label="Maxwell")
axes[0].plot(curve_ratio, curve_liquid, "k-", lw=1.5)
for index, (tau, color, marker) in enumerate(zip(taus, colors, markers)):
    axes[0].plot(
        ratios,
        rho_gas[:, index],
        linestyle="none",
        marker=marker,
        mfc="none",
        mec=color,
        ms=6,
        label=rf"LBM, $\tau={tau:g}$",
    )
    axes[0].plot(
        ratios,
        rho_liquid[:, index],
        linestyle="none",
        marker=marker,
        mfc="none",
        mec=color,
        ms=6,
    )
axes[0].set_xlabel(r"$G/G_c$")
axes[0].set_ylabel(r"$\rho$")
axes[0].set_title("(a) Coexistence curve")
axes[0].legend(fontsize=8, frameon=True)

for index, (tau, color, marker) in enumerate(zip(taus, colors, markers)):
    gas_deviation = 100 * (
        rho_gas[:, index] - rho_gas_maxwell
    ) / rho_gas_maxwell
    liquid_deviation = 100 * (
        rho_liquid[:, index] - rho_liquid_maxwell
    ) / rho_liquid_maxwell
    axes[1].plot(
        ratios,
        gas_deviation,
        color=color,
        marker=marker,
        mfc="none",
        ms=6,
        label=rf"Gas, $\tau={tau:g}$",
    )
    axes[1].plot(
        ratios,
        liquid_deviation,
        color=color,
        linestyle="--",
        marker=marker,
        mfc="none",
        ms=6,
        label=rf"Liquid, $\tau={tau:g}$",
    )
axes[1].axhline(0, color="k", lw=1)
axes[1].set_xlabel(r"$G/G_c$")
axes[1].set_ylabel(r"Relative deviation $(\%)$")
axes[1].set_title("(b) Deviation from Maxwell")
axes[1].legend(fontsize=7, ncol=2, frameon=True)

for axis in axes:
    axis.tick_params(direction="in")
figure.tight_layout()
figure.savefig(FIG_DIR / "sc_thermodynamic_consistency.png", dpi=300)
plt.close(figure)
