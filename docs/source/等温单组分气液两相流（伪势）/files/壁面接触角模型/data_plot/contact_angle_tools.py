"""接触角等值线提取与圆拟合公共函数。"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.io import loadmat


def measure_contact_angle(case_path: Path):
    """返回接触角、圆参数、拟合误差和中值密度等值线。"""
    case = loadmat(case_path, squeeze_me=True)
    rho = np.asarray(case["rho"], dtype=float)
    rho_vapor = float(case["rho_vapor"])
    rho_liquid = float(case["rho_liquid"])
    middle_density = 0.5 * (rho_vapor + rho_liquid)

    figure, axis = plt.subplots()
    contour = axis.contour(
        np.arange(1, rho.shape[0] + 1),
        np.arange(1, rho.shape[1] + 1),
        rho.T,
        levels=[middle_density],
    )
    segments = contour.allsegs[0]
    plt.close(figure)
    points = max(segments, key=lambda segment: segment.shape[0])
    boundary_clearance = min(
        points[:, 0].min() - 0.5,
        rho.shape[0] + 0.5 - points[:, 0].max(),
        rho.shape[1] + 0.5 - points[:, 1].max(),
    )
    Gw = float(case["Gw"])
    complete_wetting = Gw > 0.0 and boundary_clearance <= 1.0
    if complete_wetting:
        return {
            "case": case,
            "rho": rho,
            "contour": points,
            "angle": 0.0,
            "center_x": np.nan,
            "center_y": np.nan,
            "radius": np.nan,
            "rms_error": np.nan,
            "boundary_clearance": boundary_clearance,
            "middle_density": middle_density,
            "complete_wetting": True,
        }

    fit_points = points[points[:, 1] > 2.5]

    matrix = np.column_stack(
        (2 * fit_points[:, 0], 2 * fit_points[:, 1], np.ones(len(fit_points)))
    )
    right_hand_side = np.sum(fit_points**2, axis=1)
    center_x, center_y, constant = np.linalg.lstsq(
        matrix, right_hand_side, rcond=None
    )[0]
    radius = np.sqrt(constant + center_x**2 + center_y**2)
    wall_y = 0.5
    cosine = np.clip((wall_y - center_y) / radius, -1.0, 1.0)
    angle = np.degrees(np.arccos(cosine))
    radial_distance = np.sqrt(
        (fit_points[:, 0] - center_x) ** 2
        + (fit_points[:, 1] - center_y) ** 2
    )
    rms_error = np.sqrt(np.mean((radial_distance - radius) ** 2))
    return {
        "case": case,
        "rho": rho,
        "contour": points,
        "angle": angle,
        "center_x": center_x,
        "center_y": center_y,
        "radius": radius,
        "rms_error": rms_error,
        "boundary_clearance": boundary_clearance,
        "middle_density": middle_density,
        "complete_wetting": False,
    }
