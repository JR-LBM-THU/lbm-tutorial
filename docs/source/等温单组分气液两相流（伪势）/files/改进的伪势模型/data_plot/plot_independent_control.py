"""验证C_sigma线性调节表面张力且基本不改变共存密度。"""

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
DROPLET_DIR = DATA_ROOT / "droplet"

rcParams["font.family"] = "serif"
rcParams["font.serif"] = "DejaVu Serif"
rcParams["mathtext.fontset"] = "stix"

C_sigma_values = np.array([0.5, 1.0, 2.0])
sigma_fit = np.loadtxt(
    DATA_ROOT / "laplace_fit.csv", delimiter=",", skiprows=1
)[:, 1]
theory = loadmat(THEORY_DIR / "density_profile.mat", squeeze_me=True)
sigma_1 = float(theory["sigma_1"])

rho_vapor_planar = []
rho_liquid_planar = []
rho_vapor_droplet = []
rho_liquid_droplet = []
for C_sigma in C_sigma_values:
    planar = loadmat(
        PLANAR_DIR / f"Tr0.80_eps2.00_Cs{C_sigma:.2f}.mat",
        squeeze_me=True,
    )
    rho_vapor_planar.append(float(planar["rho_vapor"]))
    rho_liquid_planar.append(float(planar["rho_liquid"]))

    droplet_cases = [
        loadmat(
            DROPLET_DIR
            / f"Tr0.80_eps2.00_Cs{C_sigma:.2f}_R{radius}.mat",
            squeeze_me=True,
        )
        for radius in [18, 21, 24, 27, 30]
    ]
    rho_vapor_droplet.append(
        np.median([float(case["rho_outside"]) for case in droplet_cases])
    )
    rho_liquid_droplet.append(
        np.median([float(case["rho_inside"]) for case in droplet_cases])
    )

rho_vapor_planar = np.asarray(rho_vapor_planar)
rho_liquid_planar = np.asarray(rho_liquid_planar)
rho_vapor_droplet = np.asarray(rho_vapor_droplet)
rho_liquid_droplet = np.asarray(rho_liquid_droplet)

rows = np.column_stack(
    [
        C_sigma_values,
        sigma_fit,
        C_sigma_values * sigma_1,
        rho_vapor_planar,
        rho_liquid_planar,
        rho_vapor_droplet,
        rho_liquid_droplet,
    ]
)
np.savetxt(
    DATA_ROOT / "parameter_decoupling.csv",
    rows,
    delimiter=",",
    header=(
        "C_sigma,sigma_LBM,sigma_theory,rho_vapor_planar,"
        "rho_liquid_planar,rho_vapor_droplet,rho_liquid_droplet"
    ),
    comments="",
)

figure, axes = plt.subplots(1, 2, figsize=(7.2, 3.2), dpi=150)

axes[0].plot(
    C_sigma_values,
    C_sigma_values * sigma_1,
    "k-",
    lw=1.5,
    label=r"$C_\sigma\sigma_1$",
)
axes[0].plot(
    C_sigma_values,
    sigma_fit,
    "bo",
    ms=7,
    mfc="none",
    label="LBM",
)
axes[0].set_xlabel(r"$C_\sigma$")
axes[0].set_ylabel(r"$\sigma$")
axes[0].set_title("(a) Surface-tension control")
axes[0].legend(frameon=True, fontsize=9)
axes[0].tick_params(direction="in")

vapor_reference = rho_vapor_planar[1]
liquid_reference = rho_liquid_planar[1]
axes[1].plot(
    C_sigma_values,
    rho_vapor_planar / vapor_reference,
    "bo-",
    lw=1.0,
    ms=6,
    mfc="none",
    label="Planar vapor",
)
axes[1].plot(
    C_sigma_values,
    rho_liquid_planar / liquid_reference,
    "rs-",
    lw=1.0,
    ms=6,
    mfc="none",
    label="Planar liquid",
)
axes[1].plot(
    C_sigma_values,
    rho_vapor_droplet / rho_vapor_droplet[1],
    "b^--",
    lw=1.0,
    ms=6,
    mfc="none",
    label="Droplet vapor",
)
axes[1].plot(
    C_sigma_values,
    rho_liquid_droplet / rho_liquid_droplet[1],
    "rv--",
    lw=1.0,
    ms=6,
    mfc="none",
    label="Droplet liquid",
)
axes[1].axhline(1, color="k", lw=1.0)
axes[1].set_xlabel(r"$C_\sigma$")
axes[1].set_ylabel(r"Normalized bulk density")
axes[1].set_title("(b) Bulk-density response")
axes[1].legend(frameon=True, fontsize=8)
axes[1].tick_params(direction="in")

FIG_DIR.mkdir(parents=True, exist_ok=True)
figure.tight_layout()
figure.savefig(FIG_DIR / "improved_independent_control.png", dpi=300)
plt.close(figure)
