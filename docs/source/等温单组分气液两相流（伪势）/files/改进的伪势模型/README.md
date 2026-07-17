# 改进伪势模型D2Q9-MRT教学代码

代码采用二维D2Q9正交MRT、Guo型矩空间作用力格式、Peng--Robinson状态方程和可独立调节共存密度与表面张力的新伪势力。

MATLAB依次运行：

```matlab
theoretical_solution
planar_interface_validation
surface_tension_validation
```

其中：

- `theoretical_solution.m`生成Maxwell、机械稳定性和密度剖面理论数据。
- `planar_interface_validation.m`计算11个独立平面界面案例。
- `surface_tension_validation.m`读取平面界面共存密度并计算15个液滴案例，初始半径为 $18,21,24,27,30$。

数据目录：

```text
data_plot/
├─ theory/
├─ planar_interface/
└─ droplet/
```

MATLAB计算完成后运行：

```powershell
python data_plot/plot_coexistence_curve.py
python data_plot/plot_epsilon_control.py
python data_plot/plot_density_profile.py
python data_plot/plot_laplace_validation.py
python data_plot/plot_independent_control.py
```

五个脚本分别生成五张300 dpi PNG，并在 `data_plot` 根目录生成相应CSV汇总表。图片输出到：

```text
等温单组分气液两相流（伪势）/fig/改进的伪势模型
```

平面界面采用 $100\times10$ 计算域，收敛阈值为 $10^{-6}$；液滴采用 $100\times100$，收敛阈值为 $10^{-4}$。两类算例均每200步检查一次，最多运行12000步。
