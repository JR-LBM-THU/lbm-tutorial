# 壁面接触角模型教学代码

本目录复用相邻 `改进的伪势模型` 中的D2Q9正交MRT公共组件，新增界面选择性虚拟密度、壁面伪势力和上下半格反弹。

入口会根据当前 `reduced_temperature` 和 `epsilon_ms` 直接求解机械稳定性共存密度及理论界面剖面，不需要预先读取 `density_profile.mat`。

MATLAB运行顺序：

```matlab
contact_angle_calibration
poiseuille_wettability
```

接触角脚本默认只计算 $G_w=-0.2,0,0.6$。如需密集标定，将入口中的 `Gw_values` 改为 `-0.2:0.05:0.6`。泊肃叶脚本计算 $G_w=-0.5,0,0.5$。

数据结构：

```text
data_plot/
├─ contact_angle/Gw±*.mat
├─ poiseuille/Gw±*.mat
├─ contact_angle.csv
└─ poiseuille_error.csv
```

绘图命令：

```powershell
cd data_plot
python plot_contact_angle_curve.py
python plot_contact_angle_morphology.py
python plot_poiseuille_wettability.py
```

图片输出到 `fig/壁面接触角模型`。MATLAB只计算并保存数据，Python只测量和绘图。
