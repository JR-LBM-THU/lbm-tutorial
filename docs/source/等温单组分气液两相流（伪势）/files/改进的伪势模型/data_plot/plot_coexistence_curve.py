"""绘制温度扫描下的Maxwell、机械稳定性与LBM共存曲线。"""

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

theory = loadmat(THEORY_DIR / "coexistence_curve.mat", squeeze_me=True)
temperature_lbm = np.array([0.65, 0.70, 0.75, 0.80, 0.85, 0.90])
rows = []
for temperature in temperature_lbm:
    case = loadmat(
        PLANAR_DIR / f"Tr{temperature:.2f}_eps2.00_Cs1.00.mat",
        squeeze_me=True,
    )
    rows.append(
        [
            temperature,
            float(case["rho_vapor"]),
            float(case["rho_liquid"]),
            float(case["rho_vapor_theory"]),
            float(case["rho_liquid_theory"]),
            int(case["steps"]),
        ]
    )
rows = np.asarray(rows)
header = "T_over_Tc,rho_vapor_LBM,rho_liquid_LBM,rho_vapor_theory,rho_liquid_theory,steps"
np.savetxt(
    DATA_ROOT / "coexistence_temperature.csv",
    rows,
    delimiter=",",
    header=header,
    comments="",
)

temperature = np.asarray(theory["temperature_curve"])
figure, axes = plt.subplots(1, 2, figsize=(7.2, 3.2), dpi=150)

axis = axes[0]
axis.plot(
    temperature,
    theory["rho_vapor_maxwell"],
    "k-",
    lw=1.5,
    label="Maxwell",
)
axis.plot(temperature, theory["rho_liquid_maxwell"], "k-", lw=1.5)
axis.plot(
    temperature,
    theory["rho_vapor_mechanical"],
    "r--",
    lw=1.2,
    label=r"Mechanical, $\epsilon=2$",
)
axis.plot(temperature, theory["rho_liquid_mechanical"], "r--", lw=1.2)
axis.plot(
    rows[:, 0],
    rows[:, 1],
    "bo",
    ms=6,
    mfc="none",
    label="LBM",
)
axis.plot(rows[:, 0], rows[:, 2], "bo", ms=6, mfc="none")
axis.set_yscale("log")
axis.set_xlabel(r"$T/T_c$")
axis.set_ylabel(r"$\rho$")
axis.set_title("(a) Coexistence curve")
axis.legend(frameon=True, fontsize=9)
axis.tick_params(direction="in")

vapor_error = np.abs(rows[:, 1] - rows[:, 3]) / rows[:, 3] * 100
liquid_error = np.abs(rows[:, 2] - rows[:, 4]) / rows[:, 4] * 100
axis = axes[1]
axis.plot(
    rows[:, 0],
    vapor_error,
    "bo-",
    lw=1.0,
    ms=6,
    mfc="none",
    label="Vapor",
)
axis.plot(
    rows[:, 0],
    liquid_error,
    "rs-",
    lw=1.0,
    ms=6,
    mfc="none",
    label="Liquid",
)
axis.set_xlabel(r"$T/T_c$")
axis.set_ylabel(r"Relative error ($\%$)")
axis.set_title("(b) LBM versus mechanical theory")
axis.legend(frameon=True, fontsize=9)
axis.tick_params(direction="in")

FIG_DIR.mkdir(parents=True, exist_ok=True)
figure.tight_layout()
figure.savefig(FIG_DIR / "improved_coexistence_curve.png", dpi=300)
plt.close(figure)
