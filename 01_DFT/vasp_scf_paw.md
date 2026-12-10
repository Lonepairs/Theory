# VASP SCF、PAW 与数值收敛

## 0. 请先阅读：一页看懂整体思路

Kohn-Sham DFT 是非线性的，因为轨道决定密度，而密度又决定轨道所处的势。VASP 把它作为一个不动点问题来求解：

这里 $n_{\mathrm{in}}$ 是试探电子密度，$V_{\mathrm{eff}}$ 是它产生的有效势，$\hat H_{\mathrm{KS}}$ 是得到的 Kohn-Sham 哈密顿量，$n_{\mathrm{out}}$ 是由其占据轨道形成的密度。

$$
\boxed{\rho_{\mathrm{in}}\;\longrightarrow\;V_{\mathrm{eff}}[\rho_{\mathrm{in}}]\;\longrightarrow\;\hat H_{\mathrm{KS}}\;\longrightarrow\;\{\psi_{n\mathbf k}\}\;\longrightarrow\;\rho_{\mathrm{out}}\;\longrightarrow\;\text{mixing}\;\longrightarrow\;\rho_{\mathrm{in}}^{\mathrm{next}}}
$$

轨道在有限的 plane wave 基组中展开，并在有限的 k-point 集合上积分。PAW 让这个基组变得可用：原子之间使用平滑的辅助波函数，而在 augmentation 区域内用以原子为中心的修正恢复全电子价层行为；这里采用 frozen-core 近似。

因此，数值结果有几组彼此独立的控制量。`EDIFF` 控制电子迭代何时停止；它不能证明 `ENCUT`、k-point、smearing、晶胞大小或 PAW 数据集已经收敛。Mixing 会稳定非线性不动点迭代，但一个已经收敛的混合密度，不等于物理模型就是合适的。对于金属，费米能级附近的占据需要为金属设计的积分方案和 k 网格。对于 slab，如果真空层和 dipole treatment 不足，周期镜像会通过静电相互作用。

整篇笔记中要把下面四类表述分开：

- **定义（Definition）：** 指定一个量或一种约定。
- **恒等式（Identity）：** 从给定定义严格推出。
- **近似（Approximation）：** 舍弃或截断某个贡献，并说明条件。
- **定理（Theorem）：** 在明确数学或物理假设下成立的结果。

## 1. 符号约定

| 符号 | 含义 |
|---|---|
| $n(\mathbf r)$ | 电子数密度，单位为每体积的电子数 |
| $n_{\mathrm{in}},n_{\mathrm{out}}$ | 输入密度，以及由当前轨道形成的密度 |
| $R[n]=n_{\mathrm{out}}[n]-n$ | 给定输入密度时的 SCF 残差 |
| $V_{\mathrm{eff}}[n]$ | 外势、Hartree 势和交换-关联势（以及实现中的其他项） |
| $\psi_{n\mathbf k},\epsilon_{n\mathbf k}$ | Kohn-Sham 轨道和本征值；$n$ 是能带指标 |
| $f_{n\mathbf k}$ | 一个状态的占据数；k-point 权重单独施加 |
| $w_{\mathbf k}$ | Brillouin zone 积分权重，归一化后总和为一 |
| $E_{\mathrm{cut}}$ | plane wave 动能截断（`ENCUT`） |
| $\Omega$ | 周期晶胞体积 |
| $a$ | PAW augmentation sphere/site 指标 |
| $i,j$ | site $a$ 上的 PAW partial-wave 或 projector 通道指标 |
| $\tilde\psi,\psi$ | 平滑辅助波函数和重构的全电子价层波函数 |
| $\tilde n,n$ | 平滑辅助密度和重构密度 |
| $\eta$ | smearing 宽度（`SIGMA`），单位为能量 |
| $\mathbf G,q$ | 倒易矢量和倒易空间中的模长 |
| $L_z,A$ | slab 沿表面法向的重复长度和面内面积 |
| $p_z$ | slab 沿法向的晶胞偶极矩，电荷约定需明确 |

## 2. 模型结构

| 项目 | 内容 |
|---|---|
| 状态空间 | 在采样的 $\mathbf k$ 点上的 cell-periodic 轨道、占据数，以及 FFT 网格上的密度；轨道满足正交归一、电子数、周期晶胞和自旋约束。 |
| 观测量 | 在收敛的电子态上计算的总能量/自由能、力、应力、密度和派生量。 |
| 控制参数 | XC functional、PAW 数据集、`ENCUT`、FFT 网格、k 网格/shift、smearing 和 `SIGMA`、`EDIFF`、mixing、真空层，以及 dipole 设置。 |
| 近似链 | Kohn-Sham density functional 近似；frozen core 和有限 PAW 数据集；有限 plane wave 与 augmentation 网格；有限 k-point 求积；有限电子 smearing；有限 SCF 容差；周期 slab 镜像。 |
| 误差项 | functional 误差；数据集/core 误差；基组和 FFT 误差；k-point 求积误差；smearing/free-energy 误差；SCF 残差误差；镜像静电误差。这些误差彼此独立，没有通用的共同尺度。 |
| 失效判据 | 在更紧的基组/k 网格/网格/smearing 测试下，目标观测量发生明显变化；SCF 残差停滞或振荡；或者 slab 观测量依赖真空层/dipole 设置。 |

这张表是一次模型审计：一个计算的收敛程度，只能达到与所报告观测量相关、且测试最少的那个近似的程度。

## 3. SCF 循环是非线性不动点迭代

### 3.1 从密度到单电子问题

**定义。**在 spin-unpolarized Kohn-Sham DFT 中，有效势为

$$
V_{\mathrm{eff}}[n](\mathbf r)=V_{\mathrm{ext}}(\mathbf r)+V_{\mathrm H}[n](\mathbf r)+V_{\mathrm{xc}}[n](\mathbf r).
$$

Hartree 势在选定的周期边界条件下，满足由电子密度和离子电荷共同给出的 Poisson 方程。交换-关联项是泛函导数 $V_{\mathrm{xc}}=\delta E_{\mathrm{xc}}/\delta n$。对于 spin DFT，要把 $n$ 换成自旋密度，势也依赖自旋。

在每个采样波矢处，Kohn-Sham 方程为

$$
\hat H_{\mathrm{KS}}[n]\psi_{n\mathbf k}=\epsilon_{n\mathbf k}\psi_{n\mathbf k},\qquad
\hat H_{\mathrm{KS}}=-\frac{\hbar^2}{2m_e}\nabla^2+V_{\mathrm{eff}}[n],
$$

实际的广义本征值问题中还包含非局域 PAW 项。周期轨道在晶胞内归一化。

### 3.2 轨道产生新密度

**恒等式（给定正交归一的 Kohn-Sham 轨道和选定的占据数）：**

$$
n_{\mathrm{out}}(\mathbf r)=\sum_{n\mathbf k}w_{\mathbf k}f_{n\mathbf k}|\psi_{n\mathbf k}(\mathbf r)|^2.
$$

对于 collinear spin，对自旋通道的求和可以隐含表示，也可以分别写出。按代码采用的约定，占据数满足电子数约束 $\sum_{n\mathbf k}w_{\mathbf k}f_{n\mathbf k}=N_e$。

映射 $F[n]=n_{\mathrm{out}}[n]$ 定义了不动点方程

$$
n^*=F[n^*],\qquad R[n^*]=F[n^*]-n^*=0.
$$

这个方程同时解释了迭代及其失败：每次更新都会改变势，势又会改变轨道，因此密度再次改变。

### 3.3 密度 mixing 以及它为什么会振荡

最简单的线性 mixing 更新为

$$
n_{m+1}=n_m+\alpha R[n_m]=(1-\alpha)n_m+\alpha F[n_m],\qquad 0<\alpha\leq 1.
$$

**局部稳定条件的推导。**在不动点附近，写成 $n_m=n^*+\delta n_m$，并将 $F[n^*+\delta n]\simeq n^*+J\delta n$ 线性化，其中 $J$ 是密度映射的 Jacobian。代入后得到

$$
\delta n_{m+1}\simeq[(1-\alpha)I+\alpha J]\delta n_m.
$$

对于 $J$ 的本征值为 $\lambda$ 的本征模，其放大因子为 $g=1-\alpha+\alpha\lambda$。该模收敛需要 $|g|<1$。如果 $\lambda$ 很大或为负，过于激进的 $\alpha$ 会让残差交替振荡或增长。因此 mixing 是迭代稳定器，并没有改变目标 DFT 方程。

在金属和大晶胞中，长波长电荷涨落可能无法被朴素 mixing 良好屏蔽。电荷扰动会产生 Hartree 响应，在三维中其 Fourier kernel 按 $4\pi/q^2$ 缩放。当 $q\to0$ 时，这个响应会让密度映射变得僵硬；由此产生的低-$q$ 模通常称为 charge sloshing。slab 和细长晶胞在表面法向往往有特别小的倒易矢量。

Kerker-style 预条件会阻尼小-$q$ 残差，形式上写成

$$
R_{\mathrm{pre}}(\mathbf q)=\frac{q^2}{q^2+q_0^2}R(\mathbf q),
$$

其中 $q_0$ 是可调的屏蔽尺度。这是一个**预条件近似**，动机来自简单的金属屏蔽模型；它不是每种材料的精确介电响应。

Pulay/DIIS mixing 使用残差历史。给定残差向量 $R_i$ 和候选密度 $n_i$，选择系数 $c_i$，在满足 $\sum_i c_i=1$ 的条件下最小化 $\sum_i c_iR_i$ 的残差范数，然后构造 $n_{m+1}=\sum_i c_i n_i$（通常还会有单独的线性步骤）。Broyden 方法则利用连续的密度/残差差分更新近似逆 Jacobian。两者都使用局部割线信息；如果历史矩阵病态、残差有噪声，或者体系远离局部区域，都可能变得不稳定。减少历史长度或 mixing 强度可以用来诊断。

### 3.4 `EDIFF` 能做什么，不能证明什么

**定义（VASP 停止判据）：**`EDIFF` 是电子停止容差。当连续两次迭代之间总能量（自由能）的变化和能带结构能量的变化都低于 `EDIFF` 时，SCF 循环停止。应查看特定版本的 OUTCAR 信息，把它作为实际运行记录。

如果能量变化低于容差，说明迭代按这个判据停止。这不是一个恒等式，不能说明每个密度分量、力、应力或派生电荷都已经精确。对于某些轨道误差，能量可能在一阶上已经是驻值，但密度或敏感的力仍未充分收敛。

不要把电子 `EDIFF` 与离子 `EDIFFG` 混淆。对于 AIMD，离子步不会按 `EDIFFG` 力判据弛豫；每一步只需要足够收敛的电子态和力。在代表性构型上收紧 `EDIFF` 时，应检查 SCF 迭代次数、残差/能量历史和力的稳定性。

## 4. PAW：平滑传播与近核重构

### 4.1 与全电子和赝势方法的关系

全电子计算显式保留 core 和 valence 电子，包括核区内快速变化的轨道。norm-conserving 或 ultrasoft pseudopotential 用有效的价层问题替代 nucleus-plus-core 的作用；pseudized 轨道更平滑、成本更低，但 transferability 取决于构造方式和数据集。

PAW 同样求解平滑的辅助价层轨道，但提供一个显式的线性变换，在每个原子附近重构全电子价层行为。因此，在普通应用中，它是带 frozen core 的全电子重构框架，而不是对所有 core 电子进行完全自洽处理。

### 4.2 变换与 augmentation

对于原子/site $a$，令 $|\phi_i^a\rangle$ 为全电子 partial waves，$|\tilde\phi_i^a\rangle$ 为平滑 partial waves，$\langle\tilde p_i^a|$ 为满足数据集 duality 条件的 projector，条件在 augmentation 区域内成立。PAW 变换为

$$
\mathcal T=1+\sum_{a,i}\left(|\phi_i^a\rangle-|\tilde\phi_i^a\rangle\right)\langle\tilde p_i^a|,
\qquad |\psi\rangle=\mathcal T|\tilde\psi\rangle.
$$

这个变换用对应的全电子内容替换原子周围的平滑 partial-wave 内容。在 interstitial 区域，修正被设计为消失或很小；靠近原子核时，它恢复有限 partial-wave 集合所表示的节点和 core-valence 行为。

对于单粒子密度算符 $\hat\rho$，密度可以形式上写成

$$
n(\mathbf r)=\tilde n(\mathbf r)+\sum_a\left[n^a(\mathbf r)-\tilde n^a(\mathbf r)\right].
$$

这里 $n^a$ 和 $\tilde n^a$ 是用同一个 on-site density matrix 构造的、以原子为中心的全电子和平滑贡献。它们的差就是 augmentation charge。使用 compensation charges 后，可以高效计算长程静电，同时保留 augmentation 区域之外所需的多极矩。

**近似。**上面的等式是示意性的：实际 PAW 数据集会截断角动量、径向通道和 core relaxation。frozen-core 近似忽略 core 轨道的变化；遇到不寻常的氧化态、高压，或涉及 semicore 态的化学过程时，必须检查 transferability。

### 4.3 为什么密度网格会影响 PAW 观测量

平滑密度由 FFT 网格表示，而 augmentation 项需要足够精细的实空间或倒易空间处理。粗网格会混叠尖锐的近核特征，即使 plane wave 轨道看起来已经收敛，也可能扰动积分电荷、力或应力。`ENCUT` 和 fine FFT grid 有关，但不是可以互换的控制量；做电荷分析时，应记录实际网格（包括设定了 `NGXF`、`NGYF`、`NGZF` 时的值），以及是否使用了重构的全电子密度文件。

## 5. Brillouin zone 积分与占据

### 5.1 k points 是求积点

对于周期固体，一个包含占据能带的观测量会包含 Brillouin zone 积分。有限网格将其近似为

$$
\frac{1}{\Omega_{\mathrm{BZ}}}\int_{\mathrm{BZ}}A(\mathbf k)\,d\mathbf k
\;\approx\;\sum_{\mathbf k}w_{\mathbf k}A(\mathbf k),\qquad \sum_{\mathbf k}w_{\mathbf k}=1.
$$

这是一个求积近似；误差取决于光滑性、费米面几何、对称性和网格密度。Gamma-centered 和 Monkhorst-Pack 网格是规则倒易网格的不同偏移。两者没有谁普遍更好。是否可以只用 Gamma 点，要由收敛测试证明，而不能只因为实空间晶胞看起来很大。

方向 $i$ 上的倒易间距大致为 $|\mathbf b_i|/N_i$。增大实空间超胞会收缩对应的倒易矢量，因此在相近的倒易间距下，可能只需要更少的点。这就是超胞大小与 k-point 密度之间的互补关系。表面晶胞通常在面内采样，而沿长真空方向常常只取 Gamma 点；但金属的面内收敛仍可能很难。

### 5.2 Smearing 近似占据积分

在零电子温度下，理想占据在费米能级处是阶跃函数。在有限网格上，这个不连续性会让金属积分收敛很慢。Smearing 用宽度为 $\eta$ 的平滑占据或积分 kernel 替代阶跃。

对于 Fermi-Dirac 占据，

$$
f(\epsilon)=\frac{1}{1+\exp[(\epsilon-\mu)/(k_BT_e)]},
$$

其中 $T_e$ 是电子温度，$\mu$ 的取值保证电子数守恒。在 Mermin finite-temperature DFT 中，变分量是电子自由能 $F=E-T_e S_e$，而不只是零温内能。当确实要模拟有限电子温度时，这个处理有物理动机；否则 $\eta$ 是数值积分参数，必须外推，或证明它没有影响。

Methfessel-Paxton 使用展宽 delta/step 函数的展开，设计目标是抵消光滑金属态密度中的低阶积分误差。高阶形式可能产生非单调甚至为负的近似占据；它是求积工具，不是物理热占据。使用时要清楚目标能量约定，不要把占据解释成概率。

Tetrahedron method 在由 k 网格形成的四面体内，对能带能量的分段线性插值进行积分。带 Blochl 修正时，它通常适合静态总能量和态密度，尤其适用于绝缘体和已经充分收敛的网格。金属仍然需要足够分辨率的费米面；力和分子动力学可能更适合平滑的 smearing 方案。不同计算之间要比较同一种热力学能量约定。

**实际区别：**金属通常需要在 SCF 中使用有限积分宽度，并做 k 网格收敛测试；绝缘体在能隙已经分辨出来后，往往可以使用 tetrahedron 积分或小 smearing。大的 `SIGMA` 会洗掉窄能隙，或改变表面占据。应报告 `ISMEAR`、`SIGMA`、k 网格，以及能量指自由能还是零 smearing 外推值。

## 6. `ENCUT`、基组不完备与 Pulay 应力

plane wave 基组保留满足 $\hbar^2|\mathbf k+\mathbf G|^2/(2m_e)\leq E_{\mathrm{cut}}$ 的矢量。提高 `ENCUT` 会扩大基组，并在固定 PAW 数据集下减少变分基组误差。POTCAR 中推荐的 cutoff 只是起点，不是收敛证明，尤其对于涉及不同局部环境的能量差。

**变分定理（适用范围有限）：**对于固定哈密顿量和嵌套的试探子空间，Rayleigh-Ritz 基态本征值估计不会随着子空间扩大而升高。这个表述只对满足假设的本征值问题适用；当网格、占据和自洽过程也发生变化时，它不意味着每个 DFT 总能量差、力、应力或分子动力学观测量都会单调收敛。

应力是能量对晶胞应变的导数。在有限 cutoff 下，晶胞变化会改变哪些 plane wave 位于 cutoff 内；基组本身随应变变化。由此产生的基组不完备会贡献 Pulay 应力，类似于几何依赖局域基组中的 Pulay 力。它通常会随 cutoff 提高而减小，但可能具有各向异性并发生振荡。

要收敛你实际要使用的性质：相对能量、力、应力或平衡晶格参数。对于 AIMD 和变胞工作，应在具有代表性的受应变构型和化学环境不同的构型上测试力/应力收敛，而不只是测试一个弛豫结构。

## 7. Slab 静电与 dipole correction

### 7.1 周期镜像与 slab 偶极

Slab 计算在三个方向上都是周期的。真空层把重复 slab 分开，但极性 slab 或不对称 water/metal interface 可能沿表面法向带有净偶极。周期静电会因此耦合重复偶极，并在真空中产生人工电场，以及对 $L_z$ 产生虚假的能量依赖。

对于三维周期晶胞中偶极矩为 $p_z$ 的中性 slab，在简单的偶极晶格图像下，领先的镜像相互作用按

$$
E_{\mathrm{image}}\propto \frac{p_z^2}{A L_z},
$$

缩放，前因子和符号取决于边界条件和几何。这一缩放是**渐近模型**，不是结构化 interface 的通用修正公式。增大真空层会减小相互作用，但可能成本很高，也不能自行消除所有有限尺寸效应。

### 7.2 Dipole correction 改变什么

Slab dipole correction 会沿选定方向加入补偿势不连续或等效的电场处理，从而减少周期 slab 镜像之间的相互作用。在 VASP 中，相关设置包括 `LDIPOL`、`IDIPOL`，通常还包括 `DIPOL`；应查看特定版本文档并检查生成的势/电场。这个修正假设体系具有 slab 结构、存在有意义的真空区域，并且修正方向明确。

它不会消除面内镜像相互作用、有限电极厚度、水层有限尺寸，或所选静电边界条件带来的误差。对于 water/metal interface，要区分水诱导的偶极、金属表面固有偶极（包括 spill-out 和表面电荷重排），以及在所选电荷原点下的晶胞净偶极。表面偶极是 termination 的物理特征，但它的周期镜像电场仍可能是伪影。

要为 work function、势降、吸附能和界面电荷等目标量，同时收敛真空厚度和面内面积。把修正和未修正的势剖面对比，作为诊断手段；不要把它自动当作收敛证明。

## 8. 失效模式

| 失效情况 | 症状 | 诊断 |
|---|---|---|
| Charge sloshing | 密度交替变化，SCF 迭代增加，低-$q$ 残差振荡 | 减小 mixing，检查预条件和历史，测试更好的初始密度 |
| 只看能量导致的假收敛 | 能量变化很小，但收紧 `EDIFF` 后力/电荷仍在变化 | 在代表性构型上收紧电子容差，并比较观测量 |
| k 网格不足 | 金属能量、力或 work function 随网格/shift 变化 | 收敛倒易间距，并检查费米能级采样 |
| Smearing 偏差 | 吸附/能量差随 `SIGMA` 变化；表观能隙闭合 | 用更小宽度或 tetrahedron 重算，并保持能量约定一致 |
| PAW transferability 问题 | 不寻常化学或 semicore 响应在不同数据集之间不一致 | 测试更硬的/含 semicore 的数据集，并记录数据集版本 |
| 基组/网格误差 | 应力、力或 Bader 电荷随 cutoff/fine grid 变化 | 分别收敛 `ENCUT` 和 FFT 网格 |
| Slab dipole 伪影 | 真空势有斜率，work function 依赖 $L_z$ | 检查净偶极、修正方向、真空厚度和势剖面 |
| 金属表面采样不足 | 表面能带/电荷随 k 网格振荡 | 使用更密的面内采样，并测试 slab 厚度 |

## 9. 检查清单

- [ ] VASP 版本、XC functional、POTCAR 数据集标签/版本、价层构型和自旋处理
- [ ] `ENCUT`、`PREC`、包括 fine grid 在内的 FFT 网格，以及针对所报告观测量的 cutoff 收敛
- [ ] k-point 网格、中心/shift、权重、对称性设置和倒易间距
- [ ] `ISMEAR`、`SIGMA`、报告的能量量，以及 smearing 收敛或外推
- [ ] `EDIFF`、SCF 算法/mixing 设置、最终收敛信息和迭代历史
- [ ] 对于 AIMD：代表性帧上相对于更紧 SCF 容差的力稳定性
- [ ] Slab：$A$、$L_z$、真空厚度、金属层数、水层厚度，以及不对称/对称 termination
- [ ] Dipole 设置（`LDIPOL`、`IDIPOL`、`DIPOL`），以及检查过的面平均静电势
- [ ] work function、势降和界面能量/电荷的真空与面内尺寸收敛

---

## Relation

- **[plane_wave_expansion_vasp.md](plane_wave_expansion_vasp.md)** —— 基组的来源。
- **[fft_in_vasp.md](fft_in_vasp.md)** —— SCF 每轮至少两次 FFT 往返；`PREC` 与 `LREAL`
  的选择决定收敛的是能量还是密度。
- **[dft_model_validation.md](../05_Validation/dft_model_validation.md)** —— 本篇给的是*数值*误差预算，
  那篇区分*物理模型*误差。两者不能互相替代。

## References

> 本篇正文没有给出外部文献。补的时候只写能查到的，**不要凭记忆写 DOI**。
