# 原始Shan-Chen伪势模型代码

三个MATLAB入口脚本只负责计算并保存MAT数据，请依次运行：

```matlab
phase_separation
thermodynamic_consistency
laplace_validation
```

`laplace_validation.m` 使用平面界面算例得到的数值共存密度，因此必须在
`thermodynamic_consistency.m` 之后运行。相分离和液滴采用 $100\times100$
计算域，平面界面采用 $100\times10$ 计算域。

每个参数组合单独保存一个MAT，按算例类型存放：

```text
data_plot/
├─ phase_separation/
├─ thermodynamic_consistency/
└─ laplace_validation/
```

完成MATLAB计算后，分别运行五个Python脚本：

```powershell
python data_plot/plot_equation_of_state.py
python data_plot/plot_phase_separation.py
python data_plot/plot_planar_interface.py
python data_plot/plot_thermodynamic_consistency.py
python data_plot/plot_laplace_validation.py
```

图片保存到文档当前使用的 `fig/Shan-Chen提出的伪势模型`。热力学和
Yang-Laplace绘图脚本还会分别生成 `coexistence_density.csv` 和
`laplace_fit.csv`。
