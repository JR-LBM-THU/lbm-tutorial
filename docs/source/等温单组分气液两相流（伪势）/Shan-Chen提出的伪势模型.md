# Shan-Chen提出的伪势模型

## 模型背景

前面的格子Boltzmann方法主要用于单相流动。若要描述气液两相系统，还需要让流体在不同位置之间产生吸引作用，使均匀状态能够自发形成低密度气相和高密度液相。Shan和Chen提出的伪势模型通过局部密度构造一个有效质量，并用近邻格点之间的相互作用产生非理想流体行为。

这一方法不需要显式追踪气液界面。密度场、界面位置和液滴形状都由同一套分布函数随时间演化得到，因此特别适合用作多相格子Boltzmann方法的入门模型。

本章只讨论原始伪势函数和Shan-Chen单松弛作用力格式，重点回答三个问题：

1. 均匀流体怎样发生自发相分离；
2. 数值共存密度是否符合Maxwell等面积条件；
3. 稳定液滴是否满足Yang-Laplace关系。

## 伪势力

Shan-Chen模型用密度的局部函数 $\psi(\rho)$ 表示流体单元的有效质量。相邻格点之间的吸引作用离散为

$$
\boldsymbol F(\boldsymbol x)
=-G\psi(\boldsymbol x)
\sum_{i=1}^{8}w_i^{SC}
\psi(\boldsymbol x+\boldsymbol e_i)\boldsymbol e_i
$$

其中，轴向和对角方向的作用力权重分别为

$$
w_{1\sim4}^{SC}=\frac{1}{3},\qquad
w_{5\sim8}^{SC}=\frac{1}{12}
$$

$G<0$ 表示吸引作用。某一格点的伪势越大，它与周围格点之间的吸引作用越强。对于完全均匀的密度场，各个方向的贡献两两抵消，合力应为零，这也是检查周期索引和离散速度方向是否正确的简单方法。

## Shan-Chen单松弛作用力模型

本章采用D2Q9模型，离散速度依次排列为

$$
\boldsymbol e_i=
\left[
(0,0),(1,0),(0,1),(-1,0),(0,-1),
(1,1),(-1,1),(-1,-1),(1,-1)
\right]c
$$

静止速度放在第一位。这一顺序同时用于分布函数、平衡态、碰撞和迁移，避免不同组件之间发生方向错配。

平衡分布函数采用标准D2Q9权重

$$
w_0=\frac{4}{9},\qquad
w_{1\sim4}=\frac{1}{9},\qquad
w_{5\sim8}=\frac{1}{36}
$$

宏观密度和原始矩速度由

$$
\rho=\sum_i f_i,\qquad
\rho\boldsymbol u=\sum_i f_i\boldsymbol e_i
$$

给出。Shan-Chen格式不显式添加离散源项，而是通过平移平衡态速度引入相互作用力：

$$
\boldsymbol u^{eq}
=\boldsymbol u+\frac{\tau\boldsymbol F}{\rho}
$$

随后使用单松弛碰撞

$$
f_i^*(\boldsymbol x,t)
=f_i(\boldsymbol x,t)
-\frac{1}{\tau}
\left[
f_i(\boldsymbol x,t)
-f_i^{eq}(\rho,\boldsymbol u^{eq})
\right]
$$

以及周期迁移

$$
f_i(\boldsymbol x+\boldsymbol e_i,t+1)
=f_i^*(\boldsymbol x,t)
$$

配套代码把伪势力、碰撞、迁移和宏观量分别写成短脚本，入口脚本仍完整展示“计算力—碰撞—迁移—更新宏观量”的时间循环，便于课堂逐行讲解。

## 原始伪势函数、状态方程与相分离模拟

原始Shan-Chen模型采用

$$
\psi(\rho)=1-\exp(-\rho)
$$

均匀体相中对应的状态方程为

$$
p_{\mathrm{EOS}}
=\rho c_s^2+\frac{Gc^2}{2}\psi^2,
\qquad c_s^2=\frac{c^2}{3}
$$

第一项是理想气体贡献，第二项来自格点之间的吸引作用。由于 $G<0$，相互作用会降低压力。下图给出了不同 $G/G_c$ 下的状态方程曲线。当 $G/G_c<1$ 时，压力随密度单调增加；达到临界相互作用强度后，曲线出现水平拐点；继续增强吸引作用，曲线中出现压力随密度下降的区间。

```{figure} fig/Shan-Chen提出的伪势模型/sc_equation_of_state.png
:width: 55%
:alt: 原始Shan-Chen伪势对应的状态方程曲线
:align: center
原始伪势函数对应的状态方程曲线。黑色圆点表示临界点，不同曲线对应不同的相互作用强度。
```

临界点满足

$$
\left.\frac{\mathrm d p_{\mathrm{EOS}}}{\mathrm d\rho}\right|_{\rho_c}=0,
\qquad
\left.\frac{\mathrm d^2p_{\mathrm{EOS}}}{\mathrm d\rho^2}\right|_{\rho_c}=0
$$

将 $\psi=1-\exp(-\rho)$ 代入可得

$$
\rho_c=\ln 2,\qquad G_c=-\frac{4}{3}
$$

本章用 $G/G_c$ 表示相互作用强度。因为 $G_c<0$，当

$$
\frac{G}{G_c}>1
$$

时，实际的 $G$ 比 $G_c$ 更负，吸引作用更强，系统进入可发生气液相分离的参数区间。

这里我们进一步模拟相分离，计算域为 $100\times100$，两个方向均采用周期边界。参数取

$$
\tau=1.0,\qquad \frac{G}{G_c}=1.15
$$

初始密度为临界密度附近的微小随机扰动：

$$
\rho(\boldsymbol x,0)
=\rho_c\left[1+0.01\eta(\boldsymbol x)\right],
\qquad \eta\in[-1,1]
$$

初速度为零，并固定随机种子。模拟初期只能看到弱小的密度起伏；约1000步后气液体密度已基本形成，随后演化主要表现为相区粗化，因此本算例运行至6000步。最终形成清晰的气液区域，密度直方图出现两个峰，分别对应气相和液相体密度。

```{figure} fig/Shan-Chen提出的伪势模型/sc_phase_separation.png
:width: 90%
:alt: 原始SC伪势模型的自发相分离过程
:align: center
原始SC伪势模型的自发相分离过程及最终密度直方图。
```

相分离并不是人为指定界面位置得到的结果，而是非理想相互作用放大初始随机扰动后的自发演化。

## Maxwell等面积条件与热力学一致性

在给定状态方程参数下，热力学平衡的气液体相密度记为 $\rho_g$ 和 $\rho_l$，两相具有相同的体相压力：

$$
p_{\mathrm{EOS}}(\rho_l)
=p_{\mathrm{EOS}}(\rho_g)=p_b
$$

Maxwell等面积条件为

$$
\int_{\rho_l}^{\rho_g}
\frac{p_{\mathrm{EOS}}(\rho)-p_b}{\rho^2}
\,\mathrm d\rho=0
$$

数值求解时，先确定状态方程的两个极值点，再在允许出现三个密度根的压力区间内搜索 $p_b$。对于每一个试探压力，分别求最低密度根和最高密度根，并计算上式积分，直到等压条件和等面积条件同时满足。理论共存曲线由201个点组成：临界点 $G/G_c=1$ 单独加入，其余200个点均匀覆盖 $G/G_c=1.002\sim1.25$，因此图中的黑色曲线不是由五个LBM参数点直接连成的折线。

为了测量数值共存密度，初始场采用沿 $x$ 方向的液—气—液双平面界面，$y$ 方向保持均匀。这个问题本质上是一维问题，因此采用 $100\times10$ 计算域，扫描

$$
\frac{G}{G_c}
=1.05,\ 1.10,\ 1.15,\ 1.20,\ 1.25
$$

以及

$$
\tau=0.7,\ 1.0,\ 1.5
$$

下面给出 $G/G_c=1.15$、$\tau=1$ 时稳定双平面界面的密度云图。高密度液相位于计算域中部，低密度气相分布在两侧；由于采用周期边界，左右气相区域彼此相连。为了便于观察，绘图时仅将 $y$ 方向拉伸显示，数值计算域仍为 $100\times10$。

```{figure} fig/Shan-Chen提出的伪势模型/sc_planar_interface.png
:width: 55%
:alt: 液气液双平面界面的稳定密度云图
:align: center
热力学一致性算例中的液—气—液双平面界面密度场。
```

每200步检查一次最大密度变化；一次小于 $10^{-8}$ 时认为达到稳定，否则最多运行12000步。最终从远离界面的平台区域取密度中位数，得到数值气相和液相共存密度。

```{figure} fig/Shan-Chen提出的伪势模型/sc_thermodynamic_consistency.png
:width: 90%
:alt: 原始SC模型的数值共存密度与Maxwell结果比较
:align: center
原始SC模型的数值共存密度与Maxwell等面积结果比较，以及数值结果相对Maxwell结果的偏差。
```

比较可以得到三个直接结论：

1. 原始SC模型的数值共存密度不等于Maxwell等面积条件的预测；
2. 数值共存密度会随松弛时间 $\tau$ 改变；
3. 这些稳定且可重复的偏差说明原始模型不满足热力学一致性。

本节只展示Maxwell热力学基准与数值结果之间的差异，更深入的成因将在后续改进模型章节中讨论。

## Yang-Laplace验证

对于二维圆形液滴，Yang-Laplace关系为

$$
\Delta p=p_{\mathrm{in}}-p_{\mathrm{out}}
=\frac{\sigma}{R}
$$

其中 $R$ 为液滴半径，$\sigma$ 为表面张力。

本算例取

$$
\tau=1.0,\qquad
\frac{G}{G_c}=1.10,\ 1.15,\ 1.20
$$

每组参数分别初始化

$$
R_0=12,\ 15,\ 18,\ 21,\ 24
$$

五个液滴。初始液气密度来自相同 $G$ 和 $\tau$ 下的平面界面模拟，并用双曲正切函数平滑连接。

液滴计算每200步检查一次最大密度变化，默认收敛阈值为 $10^{-4}$，最多运行12000步。若某组参数需要更严格的平衡状态，可以在入口脚本中降低该阈值后重新计算。

稳定后，以气液密度中值等值线包围的面积 $A$ 定义有效半径：

$$
R_{\mathrm{eff}}=\sqrt{\frac{A}{\pi}}
$$

体相压力由状态方程计算。液滴内部选取

$$
r<R_{\mathrm{eff}}-6
$$

外部选取

$$
r>R_{\mathrm{eff}}+6
$$

从而避开弥散界面。令 $x_j=1/R_{\mathrm{eff},j}$、$y_j=\Delta p_j$，按照Yang-Laplace关系采用严格经过原点的 $y=ax$ 拟合，不引入截距：

$$
\sigma=a
=\frac{\sum_j x_jy_j}{\sum_j x_j^2}
$$

图中的拟合直线从 $(0,0)$ 开始，图例同时标出每组相互作用强度对应的 $\sigma$。过原点拟合优度定义为

$$
R_0^2
=1-\frac{\sum_j(y_j-\sigma x_j)^2}{\sum_jy_j^2}
$$

```{figure} fig/Shan-Chen提出的伪势模型/sc_laplace_validation.png
:width: 90%
:alt: 原始SC模型的稳定液滴与Yang-Laplace验证
:align: center
代表性稳定液滴的密度云图，以及三组相互作用强度下严格经过原点的二维Yang-Laplace拟合。
```

拟合结果如下表所示。完整精度的数据保存在 `data_plot/laplace_fit.csv`。

| $G/G_c$ | $\rho_g$ | $\rho_l$ | $\sigma$ | $R_0^2$ |
| ---: | ---: | ---: | ---: | ---: |
| 1.10 | 0.285111 | 1.391598 | 0.014670 | 0.998137 |
| 1.15 | 0.227269 | 1.589203 | 0.027363 | 0.999856 |
| 1.20 | 0.186296 | 1.766883 | 0.041028 | 0.999912 |

若最小液滴偏离直线，通常是因为其半径与弥散界面厚度已经处于相近尺度。代码保留所有五个点，不因偏差而删除数据。


三组 $G/G_c$ 得到的拟合斜率并不相同，即表面张力随相互作用强度改变。同时，改变 $G$ 也会改变状态方程、密度比和共存密度。因此，在原始模型中不能只改变表面张力而保持体相性质不变。这种参数耦合是原始伪势模型的重要局限：同一个参数既控制气液分离的体相行为，也影响界面性质。后续模型需要在保持目标共存性质的同时，为界面性质提供更独立的调节方式。

## 本章小结

本章从最简单的原始伪势函数出发，完成了三项验证：

1. 临界点附近的随机扰动能够演化成清晰的气液两相区域；
2. 数值共存密度与Maxwell等面积结果存在偏差，并随 $\tau$ 改变；
3. 稳定液滴的压差总体服从二维Yang-Laplace关系，但表面张力与状态方程参数相互耦合。

原始Shan-Chen模型结构直观、代码紧凑，适合用来理解伪势相互作用和自发界面形成。不过，它在热力学一致性和参数独立调节方面存在明显限制，这些问题正是后续改进伪势模型的出发点。

## 代码与数据

代码位于 [原始伪势模型.zip](https://raw.githubusercontent.com/JR-LBM-THU/JRLBM-tutorial/main/docs/source/等温单组分气液两相流（伪势）/files/Shan-Chen提出的伪势模型)。三个入口脚本依次为：

```matlab
phase_separation
thermodynamic_consistency
laplace_validation
```

MATLAB只负责计算并保存MAT数据。每个参数组合单独保存一个文件，并按相分离、热力学一致性和Laplace验证分别存入 `data_plot` 下的三个子目录。完成计算后分别运行

```powershell
python data_plot/plot_equation_of_state.py
python data_plot/plot_phase_separation.py
python data_plot/plot_planar_interface.py
python data_plot/plot_thermodynamic_consistency.py
python data_plot/plot_laplace_validation.py
```

即可从已有数据独立重建本章五张PNG图片。热力学和Laplace绘图脚本还会分别汇总生成CSV表。
