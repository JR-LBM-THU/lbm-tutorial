"""比较平面界面LBM密度剖面与压力张量理论解。"""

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

theory = loadmat(THEORY_DIR / "density_profile.mat", squeeze_me=True)
x_theory = np.asarray(theory["x_profile"])
rho_theory = np.asarray(theory["rho_profile"])
rho_vapor = float(theory["rho_vapor"])
rho_liquid = float(theory["rho_liquid"])
middle_density = 0.5 * (rho_vapor + rho_liquid)
C_sigma_values = [0.5, 1.0, 2.0]
colors = ["b", "r", "g"]
markers = ["o", "s", "^"]
line_styles = ["-", "--", ":"]

figure, axes = plt.subplots(1, 2, figsize=(7.2, 3.2), dpi=150)
axes[0].plot(x_theory, rho_theory, "k-", lw=1.5, label="Theory")
rows = []

for C_sigma, color, marker, line_style in zip(
    C_sigma_values, colors, markers, line_styles
):
    case = loadmat(
        PLANAR_DIR / f"Tr0.80_eps2.00_Cs{C_sigma:.2f}.mat",
        squeeze_me=True,
    )
    density_line = np.asarray(case["rho"]).mean(axis=1)
    x = np.arange(1, density_line.size + 1, dtype=float)
    first_half = x <= density_line.size / 2
    x_half = x[first_half]
    rho_half = density_line[first_half]
    crossing_index = np.flatnonzero(rho_half >= middle_density)[0]
    x_crossing = np.interp(
        middle_density,
        rho_half[crossing_index - 1 : crossing_index + 1],
        x_half[crossing_index - 1 : crossing_index + 1],
    )
    x_aligned = x_half - x_crossing
    theory_on_lattice = np.interp(
        x_aligned,
        x_theory,
        rho_theory,
        left=rho_vapor,
        right=rho_liquid,
    )
    normalized_l2 = (
        np.sqrt(np.mean((rho_half - theory_on_lattice) ** 2))
        / (rho_liquid - rho_vapor)
    )
    maximum_error = (
        np.max(np.abs(rho_half - theory_on_lattice))
        / (rho_liquid - rho_vapor)
    )
    rows.append([C_sigma, normalized_l2, maximum_error, int(case["steps"])])
    axes[0].plot(
        x_aligned[::2],
        rho_half[::2],
        color=color,
        marker=marker,
        ls="none",
        ms=5,
        mfc="none",
        label=rf"$C_\sigma={C_sigma:g}$",
    )
    axes[1].plot(
        x_aligned,
        (rho_half - theory_on_lattice) / (rho_liquid - rho_vapor),
        color=color,
        ls=line_style,
        lw=1.0,
        label=rf"$C_\sigma={C_sigma:g}$",
    )

rows = np.asarray(rows)
np.savetxt(
    DATA_ROOT / "density_profile_error.csv",
    rows,
    delimiter=",",
    header="C_sigma,normalized_L2,normalized_maximum_error,steps",
    comments="",
)

axes[0].set_xlabel(r"$x-x_0$")
axes[0].set_ylabel(r"$\rho$")
axes[0].set_title("(a) Density profile")
axes[0].legend(frameon=True, fontsize=9)
axes[0].tick_params(direction="in")
axes[0].set_xlim(-22, 12)

axes[1].axhline(0, color="k", lw=1.0)
axes[1].set_xlabel(r"$x-x_0$")
axes[1].set_ylabel(r"$(\rho_{\rm LBM}-\rho_{\rm th})/(\rho_l-\rho_v)$")
axes[1].set_title("(b) Profile difference")
axes[1].legend(frameon=True, fontsize=9)
axes[1].tick_params(direction="in")
axes[1].set_xlim(-22, 12)

FIG_DIR.mkdir(parents=True, exist_ok=True)
figure.tight_layout()
figure.savefig(FIG_DIR / "improved_density_profile.png", dpi=300)
plt.close(figure)
