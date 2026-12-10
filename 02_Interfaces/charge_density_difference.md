# 水/金属界面的差分电荷密度（charge-density difference）

## 0. 请先阅读

本文讨论水与金属接触时电子如何移动。Bader 电荷有用，但不足以单独作为电荷转移（charge transfer）的证据：它是对选定区域的一次积分，也会因电荷密度分区或 PAW 重构方式改变而变化。如果缺少这些说明，彩色差分电荷密度图或小数形式的 Bader 数值就可能被当作机理结论，却没有说明参照态（reference state）、网格或符号约定。

令 $\rho_{\text{total}}(\mathbf r)$ 为界面整体的电子数密度（electron number density），$\rho_A(\mathbf r)$ 和 $\rho_B(\mathbf r)$ 为两个指定参照片段的密度，二者采用相同的晶胞和几何约定。差分电荷密度定义为

$$
\boxed{\Delta\rho(\mathbf r)=\rho_{\text{total}}(\mathbf r)-\rho_A(\mathbf r)-\rho_B(\mathbf r)}
$$

$\Delta\rho$ 为正表示按此电子密度约定发生电子积累（electron accumulation）；为负表示电子耗尽（electron depletion）。指定三种密度及其坐标后，这一定义就是确定的。参照态不同，物理解释也不同。

要得到界面剖面，先对差分电荷密度作平面平均（plane average），再从指定的原点 $z_0$ 积分：

$$
\Delta Q(z)=\int^{z}_{z_0}\bar{\rho}(z')\,dz'.
$$

这里的 $\bar{\rho}(z)$ 是电子数密度差的平面平均，因此 $\Delta Q$ 的单位是每单位面积的电子数；若显式乘入面内面积因子，则单位不同。必须注明符号和单位。`interface_electrostatics_work_function.md` 说明如何由匹配的密度得到偶极对电势阶跃的贡献；`bader_charge.md` 说明为什么盆区电荷仍依赖分区方式。

## 1. 符号约定

| 符号 | 含义 |
|---|---|
| $\mathbf r=(x,y,z)$ | 公共周期性晶胞中的位置 |
| $\rho_{\text{total}}$ | 界面整体的电子数密度 |
| $\rho_A,\rho_B$ | 指定参照片段的电子密度 |
| $\Delta\rho$ | 差分电荷密度 $\rho_{\text{total}}-\rho_A-\rho_B$ |
| $A$ | 面内晶胞面积 |
| $\bar\rho(z)$ | $z$ 坐标处 $\Delta\rho$ 的平面平均 |
| $z_0$ | 层积分指定的下限 |
| $\Delta Q(z)$ | 从 $z_0$ 起累积的平面积分差值 |
| $\Omega_I$ | 指定的电荷积累空间积分区域 |
| $Q_I$ | $\Delta\rho$ 在 $\Omega_I$ 内的积分 |
| $\mathbf R^{*}$ | 界面计算的几何构型 |
| $\mathbf R_A^{0},\mathbf R_B^{0}$ | 孤立片段的参照几何构型 |
| $N_e$ | 按所选密度约定计算的总电子数 |
| $\Delta V$ | 由另行定义的静电分析得到的电势变化 |

这里的 $\rho$ 表示电子数密度，不是带符号的电荷密度。如果 Poisson 计算使用单位体积的电荷量（库仑），应记作 $\rho_q$，并乘上将电子数转换为电荷的因子 $-e$。

## 2. 定义及其直接推论

差分电荷密度是在同一坐标域上逐点相减得到的。令 $N_{e,\text{total}}$、$N_{e,A}$ 和 $N_{e,B}$ 分别表示界面整体及两个参照密度中的电子数。若三种密度的总电子数相等，则对整个晶胞积分可得恒等式

$$
\int_{\text{cell}}\Delta\rho(\mathbf r)\,d\mathbf r=N_{e,\text{total}}-N_{e,A}-N_{e,B}=0.
$$

最后一个等号是成立条件，不是任意参照态都满足的定理。片段带电、补偿背景不同或比较的密度电子数不同时，该等式不成立。将正值区域称为电荷转移前，必须报告并诊断非零的晶胞积分。

对任意区域 $\Omega_I$，积累的电子数定义为

$$
Q_I=\int_{\Omega_I}\Delta\rho(\mathbf r)\,d\mathbf r.
$$

只有当全晶胞积分为零且这些区域构成互不重叠的分区时，才有 $Q_I+Q_{\text{cell}\setminus I}=0$。带颜色的等值面显示的是正负分布，不是电荷量；电荷量需要通过积分得到，并注明阈值或区域。

平面平均为

$$
\bar\rho(z)=\frac{1}{A}\int_A\Delta\rho(x,y,z)\,dx\,dy.
$$

将该定义代入层积分，并对可积密度应用 Fubini 定理，可得

$$
\Delta Q(z)=\frac{1}{A}\int_{z_0}^{z}\int_A\Delta\rho(x,y,z')\,dx\,dy\,dz'.
$$

因此，$A\Delta Q(z)$ 是 $z_0$ 到 $z$ 之间 slab 中累积的电子数。如果界面电中性且积分覆盖整个周期性晶胞，累积曲线会在数值误差范围内回到初始值。

## 3. 参照态是关键选择

最直接的吸附参照使用相同的冻结几何（frozen geometry）$\mathbf R^{*}$ 完成三次计算。计算界面整体密度 $\rho_{\text{total}}(\mathbf r;\mathbf R^{*})$、移除水后的金属密度 $\rho_A(\mathbf r;\mathbf R^{*})$，以及移除金属后的水密度 $\rho_B(\mathbf r;\mathbf R^{*})$。于是

$$
\Delta\rho_{\text{int}}(\mathbf r)=\rho_{\text{total}}(\mathbf r;\mathbf R^{*})-\rho_A(\mathbf r;\mathbf R^{*})-\rho_B(\mathbf r;\mathbf R^{*}).
$$

这会单独给出片段在界面几何下相互作用所引起的密度变化。其中仍包括固定原子位置下的极化和共价重排；这不代表实际界面中的原子未经弛豫。

另一种做法是减去分别弛豫后的片段密度 $\rho_A(\mathbf r;\mathbf R_A^{0})$ 和 $\rho_B(\mathbf r;\mathbf R_B^{0})$。如果要相对于平衡态孤立水分子和平衡态洁净表面进行比较，这种做法很有用；但它会把相互作用引起的重分布与从 $\mathbf R_A^{0},\mathbf R_B^{0}$ 变形到 $\mathbf R^{*}$ 的贡献混在一起。只有将弛豫后的片段放入同一晶胞，并通过明确的映射对齐后，逐点相减才有意义。

这两种选择可能得出相反的定性结论。考虑一个吸附后 O-H 键发生弯曲的水分子。冻结参照可能显示金属—水键中电子积累、原先氧孤对电子区域电子耗尽。弛豫片段参照还可能显示孤立分子弯曲和表面起伏引起的密度耗尽。如果选定层中的变形项大于相互作用项，积分 $Q_I$ 的符号就可能反转。两种结果在代数上并不矛盾；它们回答的是不同的参照问题。

通过加上再减去冻结片段密度，可以得到精确分解：

$$
\begin{aligned}
\rho_{\text{total}}(\mathbf r;\mathbf R^{*})-\rho_A(\mathbf r;\mathbf R_A^{0})-\rho_B(\mathbf r;\mathbf R_B^{0})
={}&\underbrace{\rho_{\text{total}}(\mathbf r;\mathbf R^{*})-\rho_A(\mathbf r;\mathbf R^{*})-\rho_B(\mathbf r;\mathbf R^{*})}_{\text{interaction redistribution}}\\
&+\underbrace{\rho_A(\mathbf r;\mathbf R^{*})-\rho_A(\mathbf r;\mathbf R_A^{0})}_{\text{fragment A deformation}}\\
&+\underbrace{\rho_B(\mathbf r;\mathbf R^{*})-\rho_B(\mathbf r;\mathbf R_B^{0})}_{\text{fragment B deformation}}.
\end{aligned}
$$

只要对齐后在同一坐标网格上计算密度，这就是一个恒等式。参照态标签属于结果本身，不是绘图后再补充的元数据。

## 4. 网格、晶胞和坐标匹配

逐点相减要求周期性晶胞、晶格矢量、FFT 维度、网格顺序和 $z$ 原点都相同。如果某个密度是从不同网格插值得到的，相减后可能出现正负交替的壳层；这属于数值插值误差，不是密度重分布。

冻结片段计算应使用相同的 `POSCAR` 晶胞矢量和原子坐标；移除不需要的原子种类时不要改变晶胞。`ENCUT`、FFT 精度、PAW 数据集、k-point 网格、smearing、spin 设置和电荷态也应相同。收敛后的密度应写在相同的细 FFT 网格上。数值密度表示和 PAW 重构规则见 `vasp_scf_paw.md`。

$z$ 原点也必须一致。偏移一个网格平面就会改变表观界面偶极；即使物理密度未变，也会产生非零差值。平移参照片段时，应在相减前对原子坐标和密度网格施加相同平移；不要在计算完成后凭目测对齐。

对于间距为 $h_x,h_y,h_z$ 的均匀网格，离散密度积分为

$$
Q_I\approx\sum_{(i,j,k)\in I}\Delta\rho_{ijk}h_xh_yh_z.
$$

累积层积分也可写为

$$
\Delta Q(z_m)\approx h_z\sum_{k=k_0}^{m}\left[\frac{h_xh_y}{A}\sum_{i,j}\Delta\rho_{ijk}\right].
$$

改变 $h_z$、$k_0$ 或面内权重都会改变报告的数值积分。应报告网格维度，以及 $z_0$ 所用的索引或坐标。

## 5. 虚假电荷转移的常见来源

**基组不完备和有限表示。**有限的 plane wave 截断能和 FFT 网格会使三种密度在分别进行 SCF 计算后带有不同的残余误差。相减会放大这些误差，尤其是在 PAW 重构变化很快的原子核附近。应通过 `ENCUT` 和细网格设置收敛差分电荷密度，而不只看总能量。

**PAW 投影和芯区处理。**价电子密度和重构的全电子密度不能混用。投影子完备性和增广球重构会改变原子核附近的密度瓣以及 Bader 盆区布居。三次计算应使用相同的 PAW 数据集，并注明使用的是 `CHGCAR` 还是重构密度；相关注意事项见 `bader_charge.md`。

**几何不匹配。**将弛豫后的界面与坐标不同的片段比较，会把键伸缩、表面起伏和刚性平移都计入 $\Delta\rho$。这些是物理变形贡献，但除非参照态定义明确包含它们，否则不能视为相互作用引起的电荷转移。

**电荷态不匹配。**周期性晶胞中的带电片段可能带有补偿背景。将它从电中性界面中相减，会产生平滑的人工密度分量和虚假偶极。应匹配电子数，或明确区分电荷转移计算与电中性重分布计算。

**电子态不匹配。**不同的 k-point 网格、smearing、spin 排列或 SCF 阈值可能改变金属费米面附近的占据。这些变化会表现为大范围的密度差，并可能盖过较小的界面信号。`vasp_scf_paw.md` 中针对金属的收敛检查适用于每个参照态。

## 6. 层积分与偶极解释

累积曲线 $\Delta Q(z)$ 表示到某个平面为止积累了多少密度差。平台表示之前区域的净差值已收敛；曲线回到零附近则表示后续出现了补偿性耗尽或积累。应依据密度极小值或化学定义的平面选择层边界，并予以报告。

要从电中性的差分电荷密度得到偶极，需定义原点并明确进行电荷换算。电子数密度对应的电子电荷密度为 $\rho_q(\mathbf r)=-e\Delta\rho(\mathbf r)$。偶极贡献为

$$
p_z^{\Delta}=\int z\rho_q(\mathbf r)\,d\mathbf r=-e\int z\Delta\rho(\mathbf r)\,d\mathbf r.
$$

对于电中性晶胞，平移原点会使积分改变“原点位移乘以总电荷”，而总电荷为零。若差分密度不电中性，偶极就依赖原点；没有电荷补偿约定时无法解释。$p_z^{\Delta}$ 与静电势阶跃的关系取决于边界条件和符号约定，详见 `interface_electrostatics_work_function.md`。

由 $\Delta\rho$ 估算的偶极解释的是相对于所选参照态的电势变化。它本身不能给出 work function，因为 work function 还需要 $E_{\text{F}}$ 和真空能级。这与电荷推得的电势和 $W$ 之间的参照能级区别相同。

## 7. Bader 电荷与差分电荷密度

Bader 分析将一种密度中的每个点归入由零通量面围成的盆区，再对该密度积分。输出是一组盆区布居或依赖约定的电荷。差分电荷密度分析则在每个点减去指定的参照密度，并显示或积分空间重分布。

因此，两者在数学操作和实际用途上都有区别：

| 分析方法 | 数学操作 | 主要结果 | 主要依赖因素 |
|---|---|---|---|
| Bader | 将一种密度划分为盆区，再积分 | 每个盆区的布居 | 盆区定义、网格、PAW 重构、价电子约定 |
| 差分电荷密度 | 对齐密度后逐点相减 | 带符号的三维场及区域积分 | 参照态、网格对齐、电荷态、几何 |

Bader 电荷变化与盆区内差分电荷密度积分相符，只有在使用相同密度、网格和参照态时才算一致性检查。结果不同并不一定是错误：总密度和参照密度的盆区边界可能移动，而固定几何层的积分区域不会移动。

没有说明初态、末态密度和分区约定时，不要写“Bader 证明了电子转移”。完整报告应同时给出差分电荷密度场、区域或层积分、Bader 布居和参照态定义。

## 8. 报告规范与可复现流程

吸附或界面研究按以下流程进行：

1. 按 `surface_slab_model.md` 记录 slab、真空层、面内晶胞和水分子的设置，并优化界面整体。
2. 保存精确收敛的几何和晶胞，作为冻结参照几何。
3. 在完全相同的晶胞、FFT 网格、PAW 设置、k-point 网格、smearing、spin 状态和电子数约定下，重新计算整体、片段 A 和片段 B 的密度。
4. 确认 $\Delta\rho$ 在全晶胞内的积分在数值容差范围内为零。
5. 报告原始和平滑后的平面平均、$z_0$、层边界、$\Delta Q(z)$ 及所有区域积分。
6. 若使用弛豫片段参照，应给出坐标对齐方式，并分解相互作用项和变形项。
7. 解释较小信号前，先进行网格/截断能测试和 PAW 密度一致性测试。
8. 单独比较 Bader 盆区布居，并注明密度是仅含价电子还是重构密度。

## 9. 模型结构

| 项目 | 内容 |
|---|---|
| 状态空间 | 同一周期性晶胞和 FFT 网格上的三种电子密度，以及明确指定的界面和片段几何、电荷态参照和空间积分区域。 |
| 观测量 | 分别报告 $\Delta\rho(\mathbf r)$、平面平均 $\bar\rho(z)$、累积层积分 $\Delta Q(z)$、区域电子积累、偶极贡献和 Bader 盆区布居。 |
| 控制参数 | 参照态几何、晶胞和 $z$ 原点、FFT 维度、plane wave 截断能、PAW 数据集、k-point 网格、smearing、spin/电荷态、平滑方式、层边界和 Bader 网格算法。 |
| 近似链 | DFT 密度和 PAW 表示；有限的 plane wave/FFT 网格；逐点相减；平面平均；有限层积分；可选的平滑和盆区划分。每一步都会损失基组、空间或分区分辨率。 |
| 误差项 | 参照态不确定性是独立的系统误差；用指定的冻结/弛豫参照间 $Q_I$ 或 $\Delta Q(z)$ 的半极差量化。网格和截断能误差取 FFT 加密后的变化；PAW 重构误差取数据集或重构结果的差异范围；几何对齐误差取所述对齐容差下的变化；盆区和层边界不确定性取边界在其分辨率范围内移动时的变化。 |
| 失败判据 | 全晶胞积分超出容差而非零；结果随网格或截断能加密而改变；参照几何未对齐；混淆 Bader 与差分密度场；或未测试参照态敏感性便声称区域积分的符号。 |

## 10. 常见失效模式（failure modes）

| 现象 | 可能原因 | 诊断与处理 |
|---|---|---|
| 每个原子附近都有网格尺度的正负交替密度瓣 | FFT 网格或 PAW 表示不同 | 用相同网格、截断能和数据集重新计算所有密度 |
| $\Delta\rho$ 的总积分不为零 | 电子数或补偿背景不同 | 匹配电荷态，并在绘图前检查全晶胞积分 |
| 不同研究的转移符号相反 | 冻结和弛豫片段参照不同 | 展示相互作用/变形分解，并说明回答的问题 |
| 平移晶胞原点后偶极改变 | 差分密度不电中性 | 固定电子数或定义电荷补偿约定 |
| Bader 电荷变化但层积分不变 | 盆区边界移动或区域不同 | 用相同密度、网格和空间分区比较，并同时报告两者 |
| 结果强烈依赖 `NGXF` 或截断能 | 密度差分辨率不足 | 加密细网格并提高 `ENCUT`，再将变化范围作为数值不确定性报告 |
| 电荷推得的电势与 work function 不一致 | 缺少费米能级或真空参照 | 参见 `interface_electrostatics_work_function.md`，并单独处理 $W$ |
| 相减后水和金属被分配到不同晶胞 | 坐标或周期性映射不匹配 | 写出片段密度前对齐原子和晶格矢量 |

## 11. 检查清单（checklist）

- [ ] 说明 $\rho$ 是仅含价电子还是重构密度，并给出 PAW 数据集标签
- [ ] 定义整体、片段 A 和片段 B 的几何及电子数
- [ ] 记录所有计算的晶格矢量、FFT 网格维度、plane wave 截断能、k-point 网格、smearing、spin 和 SCF 容差
- [ ] 确认网格顺序、$z$ 原点、周期性映射和原子对齐一致
- [ ] 报告 $\Delta\rho$ 的全晶胞积分及其数值容差
- [ ] 定义 $z_0$、层边界、平面平均的分箱宽度和 $\Delta Q(z)$ 的符号
- [ ] 将区域积分和/或 $\Delta Q(z)$ 与所绘等值面级别一同给出
- [ ] 若片段经过弛豫，展示相互作用项和变形项的分解
- [ ] 对差分电荷密度收敛截断能、FFT 网格和 PAW 重构
- [ ] 按 `bader_charge.md` 中的盆区和电荷约定，单独报告 Bader 布居
- [ ] 没有 $E_{\text{vac}}$ 和 $E_{\text{F}}$ 时，不要把 $\Delta Q$、$p_z^{\Delta}$ 或 Bader 电荷称为 work function


## 12. 工具链：chgsum.pl、chgdiff.pl、VESTA

### 12.1 命令

```bash
chgsum.pl A/CHGCAR B/CHGCAR        # → CHGCAR_sum  (= ρ_A + ρ_B)
chgdiff.pl AB/CHGCAR AB_reference  # → CHGCAR_diff or CHGDIFF.vasp
```

`chgdiff.pl` 计算 file1 - file2。先放完整体系。顺序反过来不会报错，但所有符号都会反转。

### 12.2 输出文件名

不同版本的 VTST 脚本会使用不同的输出文件名：`CHGDIFF.vasp` 或 `CHGCAR_diff`。脚本必须兼容这两种名称，否则 `mv CHGDIFF.vasp ...` 可能报错："No such file"。

### 12.3 必要检查

**(a) 网格匹配**

```bash
for d in AB A B; do
  echo -n "$d: "
  grep -a -m1 -E '^[[:space:]]*[0-9]+[[:space:]]+[0-9]+[[:space:]]+[0-9]+[[:space:]]*$' $d/CHGCAR
done
```

三个维度必须相同（例如 `120 96 360` = 4,147,200 个网格点），否则相减没有意义。

**(b) 电子数守恒**

$$
\mathrm{NELECT}(AB)=\mathrm{NELECT}(A)+\mathrm{NELECT}(B)
$$

检查 `OUTCAR` 文件中的 `NELECT`。如果数值不一致，$\Delta\rho$ 的积分就不为零，整张图都会偏移。

**(c) 零积分**

对于完整晶胞，如果电子数匹配且只有电荷重分布，则 $\int \Delta\rho\,dV \approx 0$。若其不接近零，(a) 或 (b) 可能有误，或者片段并非来自同一构型。

### 12.4 CHGCAR 存储约定

VASP 在 `CHGCAR` 中存储的是 $\rho(\mathbf r) \times V_{\text{cell}}$，不是 $\rho(\mathbf r)$ 本身。后处理转换为 e/Å³ 时要除以晶胞体积：

$$
\rho(\mathbf r)=\frac{\text{CHGCAR value}}{V_{\text{cell}}}
$$

若忘记这一步，数值会放大 $V_{\text{cell}}$ 倍，等值面级别也会偏差几个数量级。

### 12.5 VESTA 等值面

创建两个等值面：`+level` 表示电子积累，`-level` 表示电子耗尽。只显示一个等值面会丢失一半信息，可能让人以为没有电子离开体系。

明确设置颜色。默认配色未必会将正值映射为暖色、负值映射为冷色；应在图例中注明正负号与颜色的对应关系。

| 等值面级别 (e/Å³) | 用途 |
|---|---|
| 0.001 | 整体形状；对界面体系来说偏低，可能连成宽广区域 |
| 0.003 | 界面极化常用的起始值 |
| 0.005–0.01 | 成键核心和局域特征 |

支持同一结论的所有图应使用相同级别，并在图注中注明。

### 12.6 必须报告的信息

```text
1  Isosurface level and unit
2  Definition of positive and negative (which density is subtracted from which)
3  Configuration source (frame and calculation)
4  Whether the reference state uses frozen or relaxed fragment geometries
```

缺少其中任何一项，图就无法复现。

工具本身很简单。以上失效都源于数据不一致，而不是命令出错；它们会生成看似合理、但符号或量级错误的图。

---

## 关联

- **[fft_in_vasp.md](../01_DFT/fft_in_vasp.md)** —— **前置必读**。三份密度必须落在同一网格上，
  否则相减产生网格尺度的交替正负壳，容易被误读成电荷转移。
- **[bader_charge.md](bader_charge.md)** —— 差分给出空间分布，Bader 给出原子归属；
  两者结论方向应当一致，不一致说明有系统误差。
- **[surface_slab_model.md](surface_slab_model.md)** —— 冻结几何的参照态定义属于模型，
  不是事后处理。
- **[dft_model_validation.md](../05_Validation/dft_model_validation.md)** —— $\Delta\rho$ 的积分量要和
  网格误差比一比，才能说它是物理的。

## 参考文献

> 本篇正文没有给出外部文献。补的时候只写能查到的，**不要凭记忆写 DOI**。
