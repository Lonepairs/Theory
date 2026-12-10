# 从头算分子动力学（AIMD）

## 0. 请先阅读：一页看懂核心

在 Born-Oppenheimer AIMD 中，原子核在电子基态收敛后计算出的力作用下运动。有限步长的积分器近似连续运动方程；恒温器或恒压器会改变采样的系综，也常会改变动力学。这里 $mathbf R_i$ 和 $M_i$ 分别是原子核 $i$ 的位置和质量，$U_{\mathrm{BO}}$ 是 Born-Oppenheimer 能量，$\mathbf F_i$ 是作用在该原子核上的力。

$$
\boxed{M_i\ddot{\mathbf R}_i=\mathbf F_i(\mathbf R)=-\nabla_i U_{\mathrm{BO}}(\mathbf R),\qquad
\text{trajectory} = \text{electronic forces} + \text{time integrator} + \text{ensemble control}}
$$

算法在 NVE 下可能守恒离散时间的影子能量，而我们想要的物理轨迹遵循连续时间动力学。恒温器在其假设成立时可以产生正确的稳态分布，同时改变时间相关性。因此，“温度稳定”不等于“系综正确”，“系综正确”也不等于“动力学未受扰动”。

对水而言，最快的不受约束运动是 O-H 伸缩振动。因此，时间步长由振动分辨率和数值稳定性决定，而不是由我们关注的较慢界面重排决定。短轨迹的统计不确定性也较大，因为相邻帧彼此相关。分块长度必须显著大于观测量的自相关时间；与其保存更多高度相关的帧，通常不如运行独立副本更有信息量。

本文会明确标出**定义**、**恒等式**、**近似**以及**带有假设条件的定理**。报告 AIMD 观测量时，应说明它估计的是哪个系综；如果对时间相关函数作出解释，也应说明依据是否充分。

## 1. 符号约定

| 符号 | 含义 |
|---|---|
| $\mathbf R_i,\mathbf P_i,M_i$ | 原子核 $i$ 的位置、动量和质量 |
| $U_{\mathrm{BO}}(\mathbf R)$ | 固定晶胞和电子计算方法下的 Born-Oppenheimer 势能面 |
| $\mathbf F_i$ | 力 $-\nabla_i U_{\mathrm{BO}}$ |
| $K=\sum_i\mathbf P_i^2/(2M_i)$ | 原子核动能 |
| $H=K+U_{\mathrm{BO}}$ | 固定晶胞下的原子核哈密顿量 |
| $\Delta t$ | 积分时间步长 |
| $\omega_{\max}$ | 不受约束系统中的最高相关角频率 |
| $T, k_B$ | 目标热力学温度和 Boltzmann 常数 |
| $Q,\zeta$ | Nose-Hoover 恒温器质量和摩擦变量（具体记号随实现而异） |
| $\gamma,\boldsymbol\xi(t)$ | Langevin 摩擦系数和零均值随机力 |
| $\tau$ | 指定观测量的自相关时间 |
| $N_{\mathrm{eff}}$ | 统计独立样本数的近似值 |
| $\rho(z)$ | 垂直于界面方向的一维数密度分布 |

## 2. 模型结构

| 项目 | 内容 |
|---|---|
| 状态空间 | 原子核的位置和动量；对不受约束的原子，维数为 $6N$；约束会减少自由度。在 Born-Oppenheimer MD 中，电子轨道在每个原子核构型下条件求解。 |
| 观测量 | 能量、结构、密度和相关函数的时间平均；力和轨迹由所选电子势能面与积分器生成。 |
| 控制参数 | 泛函/PAW 模型、晶胞、质量、$\Delta t$、系综、恒温器/恒压器参数、约束、平衡时长和采样间隔。 |
| 近似链 | Born-Oppenheimer 分离；近似电子结构；有限 SCF 容差；有限时间步长；恒温器/恒压器分裂；有限轨迹；可选的完整约束。 |
| 误差项 | 电子力误差；时间步长/相位误差；恒温器引入的偏差；晶胞/有限尺寸误差；约束模型误差；有限采样误差。误差大小取决于观测量。 |
| 失效判据 | 能量/力积分不稳定、系综诊断结果不一致、观测量漂移、约束扭曲相关模式，或独立分块/副本之间的不确定性没有减小。 |

## 3. 运动方程与积分

### 3.1 连续原子核动力学

对固定晶胞和经典原子核，Hamilton 方程为

$$
\dot{\mathbf R}_i=\frac{\mathbf P_i}{M_i},\qquad
\dot{\mathbf P}_i=-\nabla_i U_{\mathrm{BO}}(\mathbf R).
$$

**恒等式：**如果 $U_{\mathrm{BO}}$ 不显含时间，且方程被精确求解，那么 $dH/dt=0$。具体来说，

$$
\frac{dH}{dt}=\sum_i\left(\frac{\partial H}{\partial\mathbf R_i}\cdot\dot{\mathbf R}_i+
\frac{\partial H}{\partial\mathbf P_i}\cdot\dot{\mathbf P}_i\right)
=\sum_i\left(\nabla_iU\cdot\frac{\mathbf P_i}{M_i}+\frac{\mathbf P_i}{M_i}\cdot[-\nabla_iU]\right)=0.
$$

这一守恒结论假设力和积分都精确。AIMD 的电子收敛是近似的，时间步长也有限，因此观测到的漂移是诊断信号，并不与该结论矛盾。

### 3.2 Verlet 和速度 Verlet

位置 Verlet 公式可以通过在时刻 $t$ 附近作 Taylor 展开得到：

$$
\mathbf R(t+\Delta t)=\mathbf R(t)+\Delta t\,\dot{\mathbf R}(t)+\tfrac12\Delta t^2\ddot{\mathbf R}(t)+O(\Delta t^3),
$$

在 $t-\Delta t$ 处也作相应展开。将两式相加会消去奇数阶导数，得到

$$
\mathbf R_{n+1}=2\mathbf R_n-\mathbf R_{n-1}+\Delta t^2\mathbf a_n+O(\Delta t^4),\qquad \mathbf a_n=\mathbf F_n/M.
$$

对保守力，这一形式具有时间可逆性，但不能直接给出整数时间步上的速度。速度 Verlet 使用半步动量更新：

$$
\mathbf R_{n+1}=\mathbf R_n+\Delta t\,\mathbf v_n+\frac{\Delta t^2}{2}\mathbf a_n,
$$
$$
\mathbf a_{n+1}=\mathbf F(\mathbf R_{n+1})/M,\qquad
\mathbf v_{n+1}=\mathbf v_n+\frac{\Delta t}{2}(\mathbf a_n+\mathbf a_{n+1}).
$$

对光滑的力，位置更新的局部截断误差为 $O(\Delta t^3)$，轨迹的全局误差为 $O(\Delta t^2)$。“全局二阶”描述的是固定时间范围内的数值精度，并不表示对任意长时间的轨迹偏差设定了上界。

### 3.3 时间步长与最快振动

对一维谐振模式，$\ddot x=-\omega^2x$。应用位置 Verlet 得到

$$
x_{n+1}-2x_n+x_{n-1}=-(\omega\Delta t)^2x_n.
$$

设离散振动为 $x_n=e^{in\theta}$。由于 $e^{i\theta}-2+e^{-i\theta}=-4\sin^2(\theta/2)$，

$$
4\sin^2(\theta/2)=(\omega\Delta t)^2.
$$

只有当 $\omega\Delta t\leq2$ 时才存在实数离散频率；这是孤立谐振子的线性稳定边界。精度要求 $\omega\Delta t$ 显著小于这个值，因为步长有限时 $\theta/\Delta t$ 与 $\omega$ 不同。这个推导不能保证非谐、耦合或受噪声力作用时也稳定。

频率约为 $3600\ \mathrm{cm}^{-1}$ 的 O-H 伸缩振动周期约为 $9\ \mathrm{fs}$，因此 $0.5\ \mathrm{fs}$ 的步长每个周期约有 18 步。这是无约束经典原子核水体系 AIMD 的常见起点，不是普适的收敛结论。应使用更小的步长测试能量漂移和结构观测量。质子转移、强电场或短/高温 O-H 键可能需要更小的步长。

## 4. 系综与恒温器假设

### 4.1 NVE、NVT 和 NPT

**NVE 定义：**粒子数、体积和总能量固定；目标是在所选势能面上的微正则轨迹。

**NVT 定义：**粒子数和体积固定，目标分布为正则分布 $\pi(\mathbf R,\mathbf P)\propto e^{-\beta H}$，其中 $\beta=(k_BT)^{-1}$。

**NPT 定义：**粒子数、压力和温度固定；晶胞自由度根据指定的恒压器和测度进行采样。不同的恒压器方程可能对应不同的有限步长测度。

对液态金属 slab，NPT 需要格外小心：允许垂直于真空方向的晶胞尺寸波动，改变的是真空层，而不是有意义的体相体积。通常会单独平衡面内尺寸，或固定 slab 晶胞；正确做法取决于目标是表面应力还是体相压力。

### 4.2 Nose-Hoover 确定性恒温器

对不受约束的笛卡尔原子核，一种简单的 Nose-Hoover 形式是在原子核运动方程中加入摩擦变量：

$$
\dot{\mathbf R}_i=\mathbf P_i/M_i,\quad
\dot{\mathbf P}_i=\mathbf F_i-\zeta\mathbf P_i,\quad
\dot\zeta=\frac{2K-gk_BT}{Q},
$$

其中 $g$ 是不受约束的动能自由度数，$Q$ 控制恒温器响应时间。扩展 Hamilton 形式还会包含恒温器坐标和 $gk_BT\ln s$ 项；具体记号取决于实现。

为说明稳态测度，定义扩展能量 $H_{\mathrm{ext}}=K+U_{\mathrm{BO}}+Q\zeta^2/2$。原子核力和恒温器摩擦给出 $\dot K+\dot U_{\mathrm{BO}}=-2\zeta K$，而恒温器方程给出

$$
\frac{d}{dt}\frac{Q\zeta^2}{2}=Q\zeta\dot\zeta=\zeta(2K-gk_BT),\qquad
\dot H_{\mathrm{ext}}=-gk_BT\zeta.
$$

该流的相空间散度为 $\nabla_\Gamma\cdot\dot\Gamma=-g\zeta$，因为 $g$ 个动量分量各自的导数都是 $-\zeta$。因此，对概率密度 $P(\Gamma)$，Liouville 稳态条件

$$
\frac{d}{dt}\ln P(\Gamma(t))=-\nabla_\Gamma\cdot\dot\Gamma,
$$

由 $P\propto e^{-\beta H_{\mathrm{ext}}}$ 满足：其左侧为 $-\beta\dot H_{\mathrm{ext}}=g\zeta$。对 $\zeta$ 积分消去后，剩下正则原子核密度 $e^{-\beta(K+U_{\mathrm{BO}})}$。这证明了所述连续方程的不变性，但没有证明单条轨迹会采到该不变分布。推导假设相空间为不受约束的笛卡尔空间；完整约束会改变相空间测度，因此需要使用实现中的受约束恒温器方程和自由度约定。若要让时间平均等于系综平均，仍需要遍历性（或对该观测量成立的较弱混合条件）。有限步长积分也会引入采样误差。

单个恒温器变量与小系统或近似谐振系统耦合时，可能无法遍历整个能量面（非遍历）。恒温器链或随机扩展可以改善采样，但会引入额外的时间尺度和参数。看起来合理的温度涨落并不能证明系统具有遍历性。

### 4.3 Langevin 恒温器

对不受约束的笛卡尔原子核，Langevin 动力学加入摩擦和随机力：

$$
M_i\ddot{\mathbf R}_i=\mathbf F_i-\gamma M_i\dot{\mathbf R}_i+\boldsymbol\xi_i(t).
$$

对笛卡尔分量彼此独立的白噪声恒温器，涨落耗散关系要求

$$
\langle\xi_{i\alpha}(t)\rangle=0,\qquad
\langle\xi_{i\alpha}(t)\xi_{j\beta}(t')\rangle
=2\gamma M_i k_BT\,\delta_{ij}\delta_{\alpha\beta}\delta(t-t').
$$

在满足该条件且边界假设适当时，正则分布是稳态分布。同一摩擦也会改变速度相关性和扩散；较大的 $\gamma$ 会抑制物理运动。因此，Langevin 适用于稳健地控制恒温或进行采样，但若要解释原始动力学观测量，需要检查其对摩擦系数的敏感性，或使用专门用于恢复动力学的方法。

稳态机制可由 Kramers 方程看出：Hamilton 流保持 $H$ 的任意函数不变；当噪声协方差为 $2\gamma M_i k_BT$ 且 $\beta=(k_BT)^{-1}$ 时，动量空间中的摩擦项与扩散项会在 $P_{\mathrm{can}}\propto e^{-\beta H}$ 上相互抵消。如果摩擦与噪声不满足这一涨落耗散关系，目标分布就会改变。

### 4.4 Bussi 随机速度重标定

Bussi 随机速度重标定恒温器通过一个随机过程演化全局动能，并将该过程构造成具有正则动能分布。对 $g$ 个二次动量自由度，目标分布为 $p(K)\propto K^{g/2-1}e^{-\beta K}$；这是对 $g$ 维动能壳上的高斯正则动量密度积分得到的。恒温器会对速度应用一个共同的重标定因子，并选择噪声以保持该分布，同时提供可调的弛豫时间。

与 Nose-Hoover 相比，它不完全依赖单个确定性恒温器变量的遍历性。与逐粒子的 Langevin 相比，它通过全局动能变量扰动速度；在合适的耦合时间下，可能更好地保留短时动力学。它仍会改变动力学，有限步长实现的细节也很重要。这并不意味着所有时间相关函数都没有偏差。

| 恒温器 | 采样机制 | 主要假设或风险 |
|---|---|---|
| Nose-Hoover | 确定性扩展动力学 | 需要遍历性；恒温器链/时间常数需适合系统模式 |
| Langevin | 摩擦加涨落耗散噪声 | 噪声幅度正确；阻尼会改变动力学 |
| Bussi 重标定 | 全局动能随机重标定 | 耦合时间和实现方式；动力学仍会受扰动 |

## 5. 约束与水体系的时间步长

SHAKE/RATTLE 用于施加完整约束 $g_a(\mathbf R)=0$，例如固定键长。引入 Lagrange 乘子后，受约束方程为

$$
M_i\ddot{\mathbf R}_i=\mathbf F_i+\sum_a\lambda_a\nabla_i g_a(\mathbf R),\qquad g_a(\mathbf R)=0.
$$

RATTLE 还会施加速度的切向条件 $\sum_i\nabla_i g_a\cdot\mathbf v_i=0$。每一步都会选择合适的乘子，使位置和速度保持在约束流形上。

约束 O-H 键会移除最快的伸缩振动，因此在经典力场中可以使用更大的步长。在 AIMD 中，每次更新力时都需要求解约束；与一次 DFT 力计算相比，额外成本通常较小，但实现和收敛仍需注意。更重要的是，模型发生了变化：键伸缩涨落及相关的量子/经典构型贡献被移除。如果观测量涉及断键、质子转移或伸缩热力学，就不适合使用这些约束。

不能用无约束体系的稳定性论证来证明更大的时间步长合理；只有在受约束方程求解准确且其余模式仍得到充分分辨时，较大步长才有依据。报告中应说明施加了哪些坐标约束；如果约束改变了化学相关运动，还应比较结构结果。

## 6. 平衡、稳态与误差条

### 6.1 平衡状态取决于观测量

检查势能、动能温度、适用时的压力/晶胞变量，以及缓慢变化的结构观测量。运行平均平坦是必要条件，但不充分：轨迹可能困在一个界面状态中，却看起来已经稳态。对水/金属界面，除了标量能量，还应监测密度分布、取向分布、氢键统计和 RDF。

温度由动能和自由度计算。对不受约束的经典原子核，

$$
\langle K\rangle=\frac{g}{2}k_BT,
$$

在正则分布下成立；这一能量均分关系假设动量是二次型且 $g$ 取值正确。约束和移除质心运动都会改变 $g$。瞬时温度本来就会涨落，不应要求每一帧都等于设定值。

只有当采样体积允许波动，或局部密度可以弛豫时，密度才是有意义的平衡诊断量。在固定体积 slab 中，密度部分由构造方式决定。检查 RDF 收敛时，应结合不确定性比较相邻时间块，而不能只凭曲线是否平滑判断。

### 6.2 自相关与有效样本量

对平稳标量观测量 $A_t$，定义其归一化自相关

$$
C_A(t)=\frac{\langle(A(0)-\bar A)(A(t)-\bar A)\rangle}{\langle(A-\bar A)^2\rangle}.
$$

采用约定 $\tau_{\mathrm{int}}=\Delta t[\tfrac12+\sum_{k=1}^{\infty}C_A(k\Delta t)]$ 时，均值的大样本方差近似为

$$
\operatorname{Var}(\bar A)\simeq\frac{2\tau_{\mathrm{int}}}{T_{\mathrm{prod}}}\operatorname{Var}(A),\qquad
N_{\mathrm{eff}}\simeq\frac{T_{\mathrm{prod}}}{2\tau_{\mathrm{int}}}.
$$

这是针对平稳且足够长的轨迹、并且积分相关时间估计充分时的**渐近近似**。它说明了为什么每隔一飞秒保存一帧并不会产生独立样本：当 $\tau_{\mathrm{int}}$ 很长时，很多帧都没有带来多少新信息。

### 6.3 分块平均

将生产阶段数据分成 $B$ 个互不重叠的分块，块长应大于主要相关时间。每块计算一个均值，再根据各块均值的离散程度估计标准误差。如果块均值仍相关，不确定性就会被低估；应增加块长，并检查估计误差是否进入平台。分块太少时，误差估计本身也会很不稳定。不同初始条件或独立副本能更有力地检查亚稳态问题。

短时 AIMD 对界面观测量尤其有风险：水取向、离子吸附、表面重构和质子转移事件的相关时间可能远长于局部振动。应报告轨迹时长和不确定性，而不只是保存的帧数。

## 7. 失效模式（failure mode）

| 失效 | 症状 | 诊断 |
|---|---|---|
| 时间步长过大 | NVE 能量漂移、O-H 模式不稳定、RDF 有偏 | 用更小的 $\Delta t$ 重算；检查最快模式的分辨率 |
| 电子力噪声 | 能量漂移不规则或力出现尖峰 | 收紧 SCF 容差，并比较选定帧上的力 |
| 恒温器掩盖采样不足 | 温度稳定，但结构漂移或间歇变化 | 比较独立副本和缓慢观测量 |
| Nose-Hoover 非遍历 | 特定模式能量持续异常或正则涨落不佳 | 测试恒温器链/其他恒温器以及模式耦合 |
| Langevin 动力学阻尼过强 | 扩散或停留时间强烈依赖 $\gamma$ | 降低摩擦，或避免直接解释原始动力学 |
| 约束改变了化学行为 | 质子转移/伸缩行为消失 | 移除约束，或将结论限定在受约束模型内 |
| 误判为已平衡 | 分块均值不同，或界面处于不同状态 | 延长轨迹、运行副本并报告亚稳态 |
| 不确定性被低估 | 保存更多帧，但分块估计仍不稳定 | 估计 $\tau_{\mathrm{int}}$，加长分块和生产阶段 |
| NPT slab 伪影 | 真空层厚度波动或 slab 密度异常变化 | 固定法向晶胞，或使用适用于 slab 的恒压器流程 |

## 8. 检查清单（checklist）

- [ ] 电子计算方法、晶胞、原子数、质量和 SCF 力容差
- [ ] 积分器和时间步长；更小步长下的能量/结构比较
- [ ] 系综与恒温器/恒压器算法、参数和自由度
- [ ] 约束及被移除的运动（键长、质心等）
- [ ] 平衡时长，以及能量、温度、密度和结构观测量的判据
- [ ] 生产阶段长度、采样间隔、独立副本和轨迹保存频率
- [ ] 代表性区段上的 NVE 能量漂移或恒温器诊断
- [ ] 针对观测量的自相关时间、分块长度、块数和不确定性估计方法
- [ ] 对 slab：固定/波动的晶胞方向、真空维度处理，以及界面观测量是否达到稳态

---

## Relation

- **[rdf_structural_analysis.md](../02_Interfaces/rdf_structural_analysis.md)** —— AIMD 最直接的结构输出。
- **[remd.md](remd.md)** —— AIMD 单副本会卡在亚稳态，副本交换是解法之一。
- **[reaction_coordinate_umbrella_wham.md](reaction_coordinate_umbrella_wham.md)** —— 需要
  自由能而不是动力学时，从这里转向增强采样。
- **[interface_profiles.md](../02_Interfaces/interface_profiles.md)** —— 界面结构的时间平均。

## 参考文献

> 本篇正文没有给出外部文献。补的时候只写能查到的，**不要凭记忆写 DOI**。
