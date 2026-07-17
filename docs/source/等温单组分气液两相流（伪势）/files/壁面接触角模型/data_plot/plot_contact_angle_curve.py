"""绘制改进虚拟密度模型的接触角标定曲线。"""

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

rows = []
Gw_values = np.arange(-0.3, 0.8, 0.1)
for Gw in Gw_values:
    case_path = CASE_DIR / f"Gw{Gw:+.2f}.mat"
    result = measure_contact_angle(case_path)
    case = result["case"]
    rows.append(
        [
            float(case["Gw"]),
            result["angle"],
            result["center_x"],
            result["center_y"],
            result["radius"],
            result["rms_error"],
            result["boundary_clearance"],
            int(case["steps"]),
            float(case["mass_drift"]),
        ]
    )
rows = np.asarray(sorted(rows, key=lambda row: row[0]))
np.savetxt(
    DATA_ROOT / "contact_angle.csv",
    rows,
    delimiter=",",
    header=(
        "Gw,contact_angle_deg,center_x,center_y,fitted_radius,"
        "fit_rms,boundary_clearance,steps,mass_drift"
    ),
    comments="",
)

figure, axis = plt.subplots(figsize=(4, 3.5), dpi=150)
axis.plot(rows[:, 0], rows[:, 1], "bo-", lw=1.2, ms=6, mfc="none")
axis.axhline(90, color="k", ls="--", lw=1.0)
axis.set_xlabel(r"$G_w$")
axis.set_ylabel(r"$\theta\ (^{\circ})$")
axis.set_xlim(rows[:, 0].min() - 0.04, rows[:, 0].max() + 0.04)
axis.tick_params(direction="in")
FIG_DIR.mkdir(parents=True, exist_ok=True)
figure.tight_layout()
figure.savefig(FIG_DIR / "contact_angle_curve.png", dpi=300)
plt.close(figure)
