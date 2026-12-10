# plane-wave DFT 中的 FFT

基组和密度之间的傅里叶变换层。
本文只讲这一层；基组本身见
[plane_wave_expansion_vasp.md](plane_wave_expansion_vasp.md)。

---

## 0. 请先阅读

plane-wave 计算对同一个状态有**两种表示**：

- **倒空间**：波函数系数 $c_{n\mathbf k}(\mathbf G)$、
  密度 $\rho(\mathbf G)$、势 $V(\mathbf G)$
- **实空间**：$\psi_{n\mathbf k}(\mathbf r)$、$\rho(\mathbf r)$、$V(\mathbf r)$

每个算符在一种表示中计算便宜，在另一种表示中计算昂贵。
**FFT 是两者之间的桥，SCF 循环每次迭代至少要跨过它两次。**

这个桥接所用的网格不是细节：它决定近核结构有多少能保留下来，
也就决定差分电荷图或 Bader 电荷是否有意义。

---

## 1. 符号约定

| 符号 | 含义 |
|---|---|
| $\mathbf G$ | 倒格矢 |
| $G_{\max}$ | 倒空间截断，由 `ENCUT` 设定 |
| $\text{NGX}, \text{NGY}, \text{NGZ}$ | FFT 网格尺寸（粗网格，用于势） |
| $\text{NGXF}, \text{NGYF}, \text{NGZF}$ | 细网格尺寸（用于密度和 augmentation） |
| $\Delta x$ | 实空间网格间距，$|\mathbf a_1|/\text{NGX}$ |
| $k_{\text{Ny}}$ | 奈奎斯特波矢，$\pi/\Delta x$ |

---

## 2. 为什么循环必须交替

哈密顿量的每一项都处在不同的位置：

| 项 | 自然空间 | 在该空间中的代价 | 在另一空间中的代价 |
|---|---|---|---|
| 动能 $-\frac{\hbar^2}{2m}\nabla^2$ | 倒空间 | **对角的** | 微分模板 |
| Hartree $V_H$ | 倒空间 | **代数形式**，$4\pi e^2\rho(\mathbf G)/G^2$ | 需要求解 Poisson 方程 |
| XC $v_{\text{xc}}[\rho]$ | 实空间 | **逐点**非线性函数 | 在 $\mathbf G$ 中是非局域的 |
| 非局域 PAW projector | 倒空间 | 紧凑 | — |

**不存在一个表示能让这四项都计算便宜。**所以循环使用变换，而不是重新推导算符。

### 2.1 每次 SCF 迭代中的两次跨越

$$
\rho(\mathbf G)\;\xrightarrow{\text{IFFT}}\;\rho(\mathbf r)\;\to\;v_{\text{xc}}(\mathbf r)\;\xrightarrow{\text{FFT}}\;v_{\text{xc}}(\mathbf G)
$$

$$
V_{\text{eff}}(\mathbf r)\;\xrightarrow{\text{FFT}}\;V_{\text{eff}}(\mathbf G)\;\to\;H_{\mathbf k}(\mathbf G,\mathbf G')
$$

**XC 项是第一次跨越存在的原因。**LDA 和 GGA 是 $\rho(\mathbf r)$ 的局域函数；
它们在 $\mathbf G$ 中没有闭式表达。

**Hartree 项从不离开倒空间。**它的傅里叶变换是解析的，所以只需逐点相除。

### 2.2 不构造矩阵也能应用哈密顿量

显式构造 $H_{\mathbf k}$ 需要 $O(N_{\text{PW}}^2)$ 的存储。VASP 改为按下面的方式应用它：

```text
1. c(G) × diagonal kinetic energy
2. c(G) → FFT → ψ(r)
3. ψ(r) × V_eff(r)                      ← the only step that needs a grid
4. ψ(r) → FFT → c'(G)
5. add nonlocal PAW projector terms
```

**第 3 步是在实空间中的逐点相乘。**在倒空间中同一个操作会变成卷积，
这正是 $H_{\mathbf k}(m,m')$ 的 Toeplitz 结构以及 $O(N\log N)$ 代价能够实现的原因。

---

## 3. 网格大小：奈奎斯特论证

间距为 $\Delta x$ 的网格只能表示不超过

$$
k_{\text{Ny}} = \frac{\pi}{\Delta x}.
$$

的波矢。

基组包含直到 $G_{\max}$ 的分量，$G_{\max}$ 由下式决定：

$$
E_{\text{cut}} = \frac{\hbar^2 G_{\max}^2}{2m}.
$$

对带宽限制在 $G_{\max}$ 内的函数进行采样，每个方向至少需要

$$
\text{NGX} > \frac{L_x\,G_{\max}}{\pi}
$$

个点。VASP 会向上取整到“合适”的 FFT 尺寸（2、3、5、7 的乘积），让变换保持快速。

**结论：**网格由晶胞和 `ENCUT` 决定，不是自由参数。改变 `ENCUT` 会改变网格。
因此，两个 `ENCUT` 不同的运行会有**不兼容的网格**，这在第 5 节很重要。

---

## 4. 混叠：为什么网格必须比你想的更细

乘积 $\rho(\mathbf r)\,v_{\text{xc}}(\mathbf r)$ **不是**带宽限制在 $G_{\max}$ 内的函数：
实空间中的乘积在倒空间中是卷积，所以它的带宽大致等于两个带宽之和。

超过 $k_{\text{Ny}}$ 的分量不会消失——它们会**折返**到可分辨范围内：

$$
G_{\text{alias}} = 2k_{\text{Ny}} - G.
$$

**这叫回绕或混叠误差（aliasing error）。**它不会在边缘表现为噪声；
它会用网格尺度的波纹污染晶胞内部。

### 4.1 `PREC` 实际控制什么

| `PREC` | 网格 | 混叠 |
|---|---|---|
| `Normal` | 默认 `ENCUT` 所需的最小网格 | 小但存在 |
| `Accurate` | 更密约 30 %（“prescale”因子） | 压到 $\sim 10^{-4}$ eV/atom |

**这 30 % 不是装饰。**它把 $k_{\text{Ny}}$ 推到远高于 $2G_{\max}$ 的位置，
这样混叠副本就会落在保留范围之外。

**实际检查：**从 `OUTCAR` 读取实际网格。不要假设 VASP 采用的就是上面的公式——
确切尺寸取决于晶胞、截断能和并行布局。

---

## 5. 为什么这决定电荷分析

本节所有内容都来自同一个说法：

$$
\text{pointwise subtraction requires an identical grid.}
$$

### 5.1 电荷密度差

如果 $\rho_{AB}$ 和 $\rho_A+\rho_B$ 在不同网格上计算，相减时就必须插值。
**插值误差会在网格尺度上表现为交替的正负壳层**，很容易被误认为真实的电荷重排。

修复方法不是把它平滑掉，而是使用相同的 `ENCUT`、相同的 `PREC`、相同的 PAW 数据集、
相同的 k-point 网格、相同的 smearing 和相同的电荷态，从而完全不发生插值。

> 完整流程见：[charge_density_difference.md](../02_Interfaces/charge_density_difference.md) §4。

### 5.2 Bader 电荷

Bader 分区通过在实空间网格上沿梯度移动来完成。因此结果取决于

- 细网格分辨率；
- 密度是只含价电子，还是经过 PAW 重构；
- 以及 `LREAL`。

### 5.3 `LREAL` 陷阱

`LREAL = Auto` 会把 PAW augmentation 电荷投影到实空间网格。对于 100 个原子以上的体系它更快，
但投影引入的插值误差会让**积分电荷大约改变 0.005–0.01 $e$**。

**这与正在解释的差异处于同一数量级。**

做任何电荷分析时，都使用 `LREAL = .FALSE.`，让全电子密度在倒空间中构造，
然后一次性变换到细网格上。

> 约定和诊断见：[bader_charge.md](../02_Interfaces/bader_charge.md)。

### 5.4 总能量收敛不代表密度良好

$$
\text{total energy} \leftarrow \text{electronic basis} + \text{SCF tolerance}
$$

$$
\text{charge density} \leftarrow \text{FFT grid} + \text{PAW reconstruction} + \text{analysis settings}
$$

**这两组是彼此独立的误差预算（error budget）。**计算可以轻松达到 `EDIFF`，
但密度仍可能分辨得很差，因为能量泛函具有变分性，对误差的宽容方式正好不适用于逐点密度。

---

## 6. 与这些笔记其余部分的连接

| 笔记 | 关联 |
|---|---|
| [plane_wave_expansion_vasp.md](plane_wave_expansion_vasp.md) | 定义基组；**本篇从那篇结束处开始**——那篇中的所有东西都在 $\mathbf G$ 中，本篇讲这次跨越 |
| [vasp_scf_paw.md](vasp_scf_paw.md) | 把 FFT 放进 SCF 循环（本文 §2），并在其误差预算中列出网格误差 |
| [surface_slab_model.md](../02_Interfaces/surface_slab_model.md) | `slab dipole correction` 会在倒空间中求解 Poisson 方程，也就是使用同一套 $\rho(\mathbf G)\to V(\mathbf G)$ 机制 |
| [interface_electrostatics_work_function.md](../02_Interfaces/interface_electrostatics_work_function.md) | `LOCPOT` 写在 FFT 网格上；沿 $z$ 平均会继承网格分辨率 |
| [charge_density_difference.md](../02_Interfaces/charge_density_difference.md) | **要求网格完全相同**；网格不匹配是第 1 号失效模式（failure mode） |
| [bader_charge.md](../02_Interfaces/bader_charge.md) | Bader 在实空间网格上运行；`LREAL` 和细网格选择会改变答案 |
| [dft_model_validation.md](../05_Validation/dft_model_validation.md) | 区分*数值*控制（本篇）和*物理*模型误差——网格收敛无法说明泛函是否正确 |
| [cross_method_validation.md](../05_Validation/cross_method_validation.md) | 两种方法在同一网格上吻合，仍可能存在系统性错误 |

### 6.1 一张图看完整链条

```text
plane wave basis (G)                    ← plane_wave_expansion_vasp
        │
        │  encut, k mesh, smearing
        ▼
SCF loop  ─ FFT round trip ────────────  ← this note
        │
        ▼
ρ(r) on the fine grid
        │
        ├── → LOCPOT / work function  → interface_electrostatics
        ├── → Bader partition         → bader_charge
        └── → Δρ = ρ_AB − ρ_A − ρ_B   → charge_density_difference
                    │
                    ▼
            "the interface transfers 0.03 e"
                    │
                    ▼
            is that bigger than the grid error?   ← dft_model_validation
```

**最后一支箭头才是重点。**后续每个数值都继承了生成它的密度所用的网格分辨率。

---

## 7. 失效模式

| 症状 | 原因 | 检查 |
|---|---|---|
| Δρ 在网格尺度上出现交替的 ± 波瓣 | 各次运行的网格不同 | 比较 `OUTCAR` 中的 `NGX/NGY/NGZ` |
| 不同设置下 Bader 电荷变化约 0.01 e | `LREAL=Auto` 或网格改变 | 用 `LREAL=.FALSE.`、相同 `PREC` 重跑 |
| 能量收敛但密度看起来有噪声 | 使用硬泛函时 `PREC=Normal` | 切换到 `Accurate`，重新检查 |
| work function 随晶胞高度变化 | dipole/vacuum，**不是** FFT | 先检查 `surface_slab_model.md` |
| `EDIFF` 很紧但力有噪声 | 网格不足造成的 Pulay 应力 | 先收敛 `ENCUT`，再单独收敛细网格 |

---

## 8. 检查清单

- [ ] `ENCUT` 针对**观测量**收敛，而不只是总能量
- [ ] 从 `OUTCAR` 记录实际的 `NGX/NGY/NGZ` 和 `NGXF/NGYF/NGZF`
- [ ] 所有参与相减的密度都使用**相同**网格和 `PREC`
- [ ] 明确写出 `LREAL`；电荷分析使用 `.FALSE.`
- [ ] 说明 PAW 重构约定（只含价电子还是全电子）
- [ ] `AECCAR0`/`AECCAR2` 网格与 `CHGCAR` 兼容
- [ ] 通过加密网格并展示观测量停止变化，证明网格收敛

---

## 9. 一句话

**FFT 是 plane-wave 计算重新进入实空间的地方，而你之后报告的每个电荷量，分辨率都不会超过它落到的网格。**

---

## Relation

- **[plane_wave_expansion_vasp.md](plane_wave_expansion_vasp.md)** —— 基组的定义。
  本篇从那里接手：所有东西在 $\mathbf G$ 里定义，本篇讲怎么回到实空间。
- **[vasp_scf_paw.md](vasp_scf_paw.md)** —— FFT 在 SCF 循环里的位置。
- **[charge_density_difference.md](../02_Interfaces/charge_density_difference.md)** —— 网格不一致是差分电荷的
  头号失效模式；点对点相减要求完全相同网格。
- **[bader_charge.md](../02_Interfaces/bader_charge.md)** —— Bader 在实空间网格上走梯度，`LREAL` 能改变
  积分电荷约 0.005–0.01 e。
- **[interface_electrostatics_work_function.md](../02_Interfaces/interface_electrostatics_work_function.md)** ——
  `LOCPOT` 写在 FFT 网格上，沿 z 平均继承同一分辨率。

## References

> 本篇正文没有给出外部文献。补的时候只写能查到的，**不要凭记忆写 DOI**。
