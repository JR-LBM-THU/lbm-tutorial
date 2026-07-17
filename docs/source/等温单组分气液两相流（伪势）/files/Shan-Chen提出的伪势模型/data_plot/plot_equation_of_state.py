"""绘制原始Shan-Chen伪势对应的状态方程曲线。"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib import rcParams


DATA_ROOT = Path(__file__).resolve().parent
MODEL_DIR = DATA_ROOT.parent
DOC_DIR = MODEL_DIR.parent.parent
FIG_DIR = DOC_DIR / "fig" / MODEL_DIR.name

rcParams["font.family"] = "serif"
rcParams["font.serif"] = "DejaVu Serif"
rcParams["mathtext.fontset"] = "stix"

rho = np.linspace(0.1, 10.0, 600)
rho_c = np.log(2)
G_c = -4 / 3
p_c = rho_c / 3 + 0.5 * G_c * (1 - np.exp(-rho_c)) ** 2
ratios = np.array([0.80, 0.95, 1.00, 1.10, 1.20])
colors = plt.get_cmap("coolwarm")(np.linspace(0, 1, len(ratios)))

figure, axis = plt.subplots(figsize=(4.0, 3.5), dpi=150)
for ratio, color in zip(ratios, colors):
    pressure = rho / 3 + 0.5 * ratio * G_c * (1 - np.exp(-rho)) ** 2
    axis.plot(1 / rho, pressure, color=color, lw=1.5,
              label=rf"$G/G_c={ratio:.2f}$")

axis.plot(1 / rho_c, p_c, "ko", ms=5,
          label=r"Critical point $(\rho_c,p_c)$")
axis.set_xscale("log")
axis.set_xlim(0.1, 10)
axis.set_ylim(0, 0.2)
axis.set_xlabel(r"$1/\rho$")
axis.set_ylabel(r"$p_{\mathrm{EOS}}$")
axis.legend(fontsize=8, frameon=True)
figure.tight_layout()
figure.savefig(FIG_DIR / "sc_equation_of_state.png", dpi=300)
plt.close(figure)
