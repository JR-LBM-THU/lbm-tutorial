"""绘制固定温度下epsilon对共存密度的调节结果。"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib import rcParams
from scipy.io import loadmat


DATA_ROOT = Path(__file__).resolve().parent
MODEL_DIR = DATA_ROOT.parent
DOC_DIR = MODEL_DIR.parent.parent
FIG_DIR = DOC_DIR / "fig" / MODEL_DIR.name
THEORY_DIR = DATA_ROOT / "theory"
PLANAR_DIR = DATA_ROOT / "planar_interface"

rcParams["font.family"] = "serif"
rcParams["font.serif"] = "DejaVu Serif"
rcParams["mathtext.fontset"] = "stix"

theory = loadmat(THEORY_DIR / "epsilon_scan.mat", squeeze_me=True)
epsilon_values = np.asarray(theory["epsilon_values"])
rows = []
for epsilon in epsilon_values:
    case = loadmat(
        PLANAR_DIR / f"Tr0.80_eps{epsilon:.2f}_Cs1.00.mat",
        squeeze_me=True,
    )
    rows.append(
        [
            epsilon,
            float(case["rho_vapor"]),
            float(case["rho_liquid"]),
            float(case["rho_vapor_theory"]),
            float(case["rho_liquid_theory"]),
            float(case["beta_force"]),
            float(case["gamma_force"]),
            int(case["steps"]),
        ]
    )
rows = np.asarray(rows)
header = "epsilon,rho_vapor_LBM,rho_liquid_LBM,rho_vapor_theory,rho_liquid_theory,beta,gamma,steps"
np.savetxt(
    DATA_ROOT / "coexistence_epsilon.csv",
    rows,
    delimiter=",",
    header=header,
    comments="",
)

figure, axes = plt.subplots(1, 2, figsize=(7.2, 3.2), dpi=150)

axis = axes[0]
axis.plot(
    epsilon_values,
    theory["rho_vapor_epsilon"],
    "b-",
    lw=1.2,
    label="Vapor theory",
)
axis.plot(
    epsilon_values,
    theory["rho_liquid_epsilon"],
    "r-",
    lw=1.2,
    label="Liquid theory",
)
axis.plot(
    rows[:, 0],
    rows[:, 1],
    "bo",
    ms=6,
    mfc="none",
    label="Vapor LBM",
)
axis.plot(
    rows[:, 0],
    rows[:, 2],
    "rs",
    ms=6,
    mfc="none",
    label="Liquid LBM",
)
axis.axhline(
    float(theory["rho_vapor_maxwell_T08"]),
    color="k",
    ls="--",
    lw=1.0,
)
axis.axhline(
    float(theory["rho_liquid_maxwell_T08"]),
    color="k",
    ls="--",
    lw=1.0,
    label="Maxwell",
)
axis.set_yscale("log")
axis.set_xlabel(r"$\epsilon$")
axis.set_ylabel(r"$\rho$")
axis.set_title(r"(a) Coexistence-density control")
axis.legend(frameon=True, fontsize=8, ncol=2)
axis.tick_params(direction="in")

axis = axes[1]
axis.plot(
    rows[:, 0],
    rows[:, 5],
    "bo-",
    lw=1.0,
    ms=6,
    mfc="none",
    label=r"$\beta$",
)
axis.plot(
    rows[:, 0],
    rows[:, 6],
    "rs-",
    lw=1.0,
    ms=6,
    mfc="none",
    label=r"$\gamma$",
)
axis.set_xlabel(r"$\epsilon$")
axis.set_ylabel(r"Force parameter")
axis.set_title(r"(b) $C_\sigma=1$")
axis.legend(frameon=True, fontsize=9)
axis.tick_params(direction="in")

FIG_DIR.mkdir(parents=True, exist_ok=True)
figure.tight_layout()
figure.savefig(FIG_DIR / "improved_epsilon_control.png", dpi=300)
plt.close(figure)
