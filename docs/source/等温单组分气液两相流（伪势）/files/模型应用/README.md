# 模型应用教学代码

三个入口分别演示两液滴碰撞、液滴撞击不同润湿性壁面和液滴撞击液膜：

```matlab
droplet_collision
wall_impact
droplet_film_impact
```

入口脚本直接复用 `改进的伪势模型` 中的状态方程、伪势、MRT碰撞和宏观量组件。含壁面的案例另外复用 `壁面接触角模型` 中的虚拟密度、壁面力和半格反弹组件。

各入口根据当前 `reduced_temperature` 和 `epsilon_ms` 现场求解机械稳定性共存密度及理论界面剖面，因此改变温度后不必重新生成或手动更换 `density_profile.mat`。

数据结构：

```text
data_plot/
├─ droplet_collision/head_on.mat
├─ droplet_collision/off_center.mat
├─ wall_impact/Gw+0.60.mat
├─ wall_impact/Gw-0.20.mat
└─ film_impact/film_impact.mat
```

绘图命令：

```powershell
cd data_plot
python plot_droplet_collision.py
python plot_wall_impact.py
python plot_droplet_film_impact.py
```

图片输出到 `fig/模型应用`。每个MAT只保存指定时刻的密度场、参数和质量漂移，不保存分布函数。
