# 第 2 课：连续介质力学基础——变形、应变与应力

> **所属部分**：第一部分 · 问题定义与连续介质力学基础
> **关键文件**：`src/Energy/Energy.hpp`, `src/Energy/IsotropicEnergy.hpp`, `src/Energy/IsotropicEnergy.cpp`, `src/Utils/AutoFlipSVD.hpp`
> **论文对应**：Section 2 (Contact Model) 的前置力学背景
> **补充阅读**：Sifakis & Barbic, "FEM Simulation of 3D Deformable Solids" (SIGGRAPH Course Notes)

---

## 零、数学前置：矩阵微积分速成

> **故事线**：我们的目标是理解 IPC 中弹性力的计算链路 $\Psi(\mathbf{F}) \to \mathbf{P} \to \partial E/\partial\mathbf{x} \to \partial^2 E/\partial\mathbf{x}^2$。这条链路的每一步都需要对**矩阵**求导。本节从你已熟悉的向量微积分出发，逐步推广到矩阵情形，最终覆盖链式法则和 Hessian——恰好是后面 §1.6 所需的全部数学工具。

### 0.1 记号约定

先把本课会反复出现的四种记号一次性理清。

| 记号 | 名称 | 类型 | 含义 |
|------|------|------|------|
| $\partial f / \partial x_i$ | 偏导数 | 标量 | 固定其他变量，对 $x_i$ 求导——函数在某个方向的斜率 |
| $\nabla f$ | 梯度 | **向量** | 所有偏导数排成的列向量 $(\partial f/\partial x_1, \ldots)^T$，指向最速上升方向 |
| $d f$，$d\mathbf{x}$ | 微分 | 与原函数输出同类型 | 无穷小增量——"变量动了一丁点" |
| $\delta f$，$\delta\mathbf{F}$ | 变分 | 同 $d$ | 和 $d$ **完全相同**，变分法中的习惯记号 |

**$\nabla f$ vs $df$**：$\nabla f$ 是"斜率"（向量，函数本身的性质），$df$ 是"斜率 $\times$ 位移 $=$ 变化量"（标量，依赖于你选择的位移方向）。

**$d$ vs $\delta$**：在本课中**没有区别**。$\delta$ 出现在变分法传统中（如 $\delta\Psi = \text{tr}(\mathbf{P}^T\delta\mathbf{F})$），或者当 $d$ 已用于距离（$d_{ij}$）时避免混淆。读到 $\delta$ 时直接替换成 $d$ 即可。

**微分的类型规则**：$d(\text{啥})$ 的类型和原函数输出一致。

| 函数 | 微分 | 公式 |
|------|------|------|
| $f(\mathbf{x})$：标量函数 | $df$：**标量** | $df = \nabla f \cdot d\mathbf{x}$ |
| $\mathbf{y}(\mathbf{x})$：向量函数 | $d\mathbf{y}$：**向量** | $d\mathbf{y} = \mathbf{J}\,d\mathbf{x}$（$\mathbf{J}$ 是 Jacobian） |
| $\mathbf{Y}(\mathbf{x})$：矩阵函数 | $d\mathbf{Y}$：**矩阵** | 逐分量：$(d\mathbf{Y})_{ij} = \sum_k \frac{\partial Y_{ij}}{\partial x_k}dx_k$ |

其中 $d\mathbf{x} \in \mathbb{R}^n$ 是一个**任意方向的无穷小向量**（微小位移）。

### 0.2 从向量求导到矩阵求导

#### 起点：标量对向量（你已经会的）

$f(\mathbf{x}): \mathbb{R}^n \to \mathbb{R}$，梯度和全微分：

$$\nabla f = \begin{pmatrix} \partial f/\partial x_1 \\ \vdots \\ \partial f/\partial x_n \end{pmatrix}, \qquad df = \nabla f \cdot d\mathbf{x} = \sum_i \frac{\partial f}{\partial x_i}dx_i$$

核心结构：**导数（向量） $\cdot$ 增量（向量） $=$ 变化量（标量）**。

#### 推广：标量对矩阵

现在自变量从向量 $\mathbf{x} \in \mathbb{R}^n$ 变成了矩阵 $\mathbf{X} \in \mathbb{R}^{m \times n}$（比如变形梯度 $\mathbf{F} \in \mathbb{R}^{3\times 3}$，有 9 个分量）。

**导数的定义**——每个位置放对应分量的偏导，得到一个**同形状**的矩阵：

$$\frac{\partial f}{\partial \mathbf{X}} \equiv \begin{pmatrix} \partial f/\partial X_{11} & \cdots & \partial f/\partial X_{1n} \\ \vdots & \ddots & \vdots \\ \partial f/\partial X_{m1} & \cdots & \partial f/\partial X_{mn} \end{pmatrix}$$

> **关于记号 $\partial$ vs $d$：** 这里用 $\partial$ 是因为每个分量 $\partial f/\partial X_{ij}$ 确实是偏导——固定矩阵其他分量，只对 $X_{ij}$ 求导。整体记号 $\frac{\partial f}{\partial \mathbf{X}}$ 沿用了这个偏导符号，这是 FEM/力学文献的惯例。写成 $\frac{df}{d\mathbf{X}}$ 也完全正确（Magnus & Neudecker 的经典教材就用 $d$），两种写法等价。

**全微分**——类比 $df = \sum_i (\nabla f)_i \, dx_i$，现在变成双重求和：

$$df = \sum_{i,j} \frac{\partial f}{\partial X_{ij}} \, dX_{ij}$$

这个双重求和就是两个矩阵的 **Frobenius 内积**——把矩阵拉平成向量后做点积。它有一个紧凑的 trace 写法：

$$\sum_{i,j} A_{ij} B_{ij} = \text{tr}(\mathbf{A}^T \mathbf{B})$$

> **为什么等于 trace？** $(\mathbf{A}^T\mathbf{B})_{jj} = \sum_i A_{ij} B_{ij}$，沿对角线求和：$\text{tr}(\mathbf{A}^T\mathbf{B}) = \sum_j \sum_i A_{ij} B_{ij}$，恰好就是所有分量乘积之和。

因此全微分写成：

$$\boxed{df = \text{tr}\!\left(\frac{\partial f}{\partial \mathbf{X}}^T d\mathbf{X}\right)}$$

**类比记忆**——向量和矩阵情形的完美对称：

| 向量情形 | 矩阵情形 |
|----------|----------|
| $\mathbf{x} \in \mathbb{R}^n$ | $\mathbf{X} \in \mathbb{R}^{m\times n}$ |
| 梯度 $\nabla f \in \mathbb{R}^n$ | 导数 $\frac{\partial f}{\partial \mathbf{X}} \in \mathbb{R}^{m\times n}$（同形） |
| $df = \nabla f \cdot d\mathbf{x}$（点积） | $df = \text{tr}\!\left(\frac{\partial f}{\partial \mathbf{X}}^T d\mathbf{X}\right)$（Frobenius 内积） |
| 含义相同：导数 × 增量 = 变化量 ||

**三个练手例题**：

**例 1**：$f(\mathbf{X}) = \text{tr}(\mathbf{X})$

$$df = \text{tr}(d\mathbf{X}) = \text{tr}(\mathbf{I}^T d\mathbf{X}) \implies \frac{\partial \text{tr}(\mathbf{X})}{\partial \mathbf{X}} = \mathbf{I}$$

**例 2**：$f(\mathbf{X}) = \text{tr}(\mathbf{A}^T\mathbf{X})$（$\mathbf{A}$ 为常矩阵）

$$df = \text{tr}(\mathbf{A}^T d\mathbf{X}) \implies \frac{\partial f}{\partial \mathbf{X}} = \mathbf{A}$$

**例 3**：$f(\mathbf{F}) = \|\mathbf{F}\|_F^2 = \text{tr}(\mathbf{F}^T\mathbf{F})$（弹性能量中常见）

$$df = \text{tr}(d\mathbf{F}^T \mathbf{F} + \mathbf{F}^T d\mathbf{F})$$

其中 $\text{tr}(d\mathbf{F}^T \mathbf{F}) = \text{tr}\!\big((\mathbf{F}^T d\mathbf{F})^T\big) = \text{tr}(\mathbf{F}^T d\mathbf{F})$（因为 $\text{tr}(\mathbf{A}) = \text{tr}(\mathbf{A}^T)$，转置不改变对角元素），所以两项相同：

$$= 2\,\text{tr}(\mathbf{F}^T d\mathbf{F}) \implies \frac{\partial f}{\partial \mathbf{F}} = 2\mathbf{F}$$

这和向量情形 $\partial\|\mathbf{x}\|^2/\partial\mathbf{x} = 2\mathbf{x}$ 完全对称。

### 0.3 矩阵微分法则

矩阵微分和标量微分遵循**相同的法则**，唯一区别是**矩阵乘法不能交换顺序**。

| 法则 | 公式 | 注意事项 |
|------|------|----------|
| 线性性 | $d(\alpha\mathbf{A} + \beta\mathbf{B}) = \alpha\,d\mathbf{A} + \beta\,d\mathbf{B}$ | |
| 乘积法则 | $d(\mathbf{AB}) = d\mathbf{A}\cdot\mathbf{B} + \mathbf{A}\cdot d\mathbf{B}$ | ⚠️ 顺序不能换 |
| 转置 | $d(\mathbf{A}^T) = (d\mathbf{A})^T$ | |
| 逆矩阵 | $d(\mathbf{A}^{-1}) = -\mathbf{A}^{-1}\,d\mathbf{A}\,\mathbf{A}^{-1}$ | 由 $d(\mathbf{A}\mathbf{A}^{-1}) = d\mathbf{I} = 0$ 推出 |
| 行列式 | $d(\det\mathbf{A}) = \det(\mathbf{A})\,\text{tr}(\mathbf{A}^{-1}d\mathbf{A})$ | 推导见下文 §0.3.1 |
| trace 循环性 | $\text{tr}(\mathbf{ABC}) = \text{tr}(\mathbf{CAB}) = \text{tr}(\mathbf{BCA})$ | 化简时极常用 |

乘积法则推广到三个矩阵：$d(\mathbf{ABC}) = d\mathbf{A}\cdot\mathbf{BC} + \mathbf{A}\cdot d\mathbf{B}\cdot\mathbf{C} + \mathbf{AB}\cdot d\mathbf{C}$

#### 0.3.1 行列式微分的推导

这个法则在 Neo-Hookean 能量（含 $\log J = \log\det\mathbf{F}$）的求导中会用到，值得展开。

**结论**：$\frac{\partial \det\mathbf{A}}{\partial \mathbf{A}} = \det(\mathbf{A})\,\mathbf{A}^{-T}$

**预备知识——余子矩阵 $\mathbf{C}$**：

$\mathbf{C}$ 是一个与 $\mathbf{A}$ 同形的矩阵，每个元素 $C_{ij}$ 定义为：
1. **余子式** $M_{ij}$：从 $\mathbf{A}$ 划去第 $i$ 行第 $j$ 列，剩下的 $(n{-}1)\times(n{-}1)$ 子矩阵的行列式
2. **代数余子式** $C_{ij} = (-1)^{i+j}M_{ij}$（棋盘格符号：$\begin{pmatrix}+&-&+\\-&+&-\\+&-&+\end{pmatrix}$）

余子矩阵的三个核心用途：
- 行列式展开：$\det\mathbf{A} = \sum_j A_{ij}\,C_{ij}$
- 逆矩阵公式：$\mathbf{A}^{-1} = \frac{1}{\det\mathbf{A}}\,\mathbf{C}^T$
- 行列式求导：$\frac{\partial\det\mathbf{A}}{\partial\mathbf{A}} = \mathbf{C}$（本节要证的）

**$2\times 2$ 数值例子**：$\mathbf{A} = \begin{pmatrix}1&2\\3&4\end{pmatrix}$，$\det\mathbf{A} = 1\cdot4 - 2\cdot3 = -2$。

沿第 1 行展开：$\det\mathbf{A} = A_{11}\cdot C_{11} + A_{12}\cdot C_{12} = 1\cdot 4 + 2\cdot(-3) = -2$ ✓

验证偏导：$\frac{\partial\det}{\partial A_{11}} = A_{22} = 4 = C_{11}$ ✓，$\frac{\partial\det}{\partial A_{12}} = -A_{21} = -3 = C_{12}$ ✓

**$3\times 3$ 数值例子**：$\mathbf{A} = \begin{pmatrix}2&1&3\\0&-1&2\\1&4&-1\end{pmatrix}$

沿第 1 行展开（每个元素 × 划去对应行列后的 $2\times 2$ 行列式 × 符号）：

- $C_{11} = (+1)\det\begin{pmatrix}-1&2\\4&-1\end{pmatrix} = 1 - 8 = -7$
- $C_{12} = (-1)\det\begin{pmatrix}0&2\\1&-1\end{pmatrix} = -(-2) = 2$
- $C_{13} = (+1)\det\begin{pmatrix}0&-1\\1&4\end{pmatrix} = 0+1 = 1$

$\det\mathbf{A} = 2(-7) + 1(2) + 3(1) = -9$。验证：$\frac{\partial\det}{\partial A_{11}} = C_{11} = -7$（把左上角改成 $2+\epsilon$ → 行列式变化 $\approx -7\epsilon$）。

**推导（三步）**：

**第一步**：$\frac{\partial\det\mathbf{A}}{\partial A_{ij}} = C_{ij}$

因为 $\det\mathbf{A} = \sum_j A_{ij}C_{ij}$，而 $C_{ij}$ 不含 $A_{ij}$（划去了该行该列），所以行列式对 $A_{ij}$ 是**线性**的，求导后系数就是 $C_{ij}$。

**第二步**：$\mathbf{C} = \det(\mathbf{A})\,\mathbf{A}^{-T}$

由逆矩阵经典公式 $\mathbf{A}^{-1} = \frac{1}{\det\mathbf{A}}\mathbf{C}^T$，两边乘以 $\det\mathbf{A}$ 再转置即得。

**合并**：$\frac{\partial\det\mathbf{A}}{\partial\mathbf{A}} \underset{\text{第一步}}{=} \mathbf{C} \underset{\text{第二步}}{=} \det(\mathbf{A})\,\mathbf{A}^{-T}$

（第一个等号：逐分量偏导 $= C_{ij}$，排成矩阵就是 $\mathbf{C}$；第二个等号：逆矩阵公式。）

**第三步——写成微分形式**：利用 §0.2 的 trace 公式：

$$d(\det\mathbf{A}) = \text{tr}\!\left(\frac{\partial\det\mathbf{A}}{\partial\mathbf{A}}^T d\mathbf{A}\right) = \text{tr}\!\big(\det(\mathbf{A})\,\mathbf{A}^{-1}d\mathbf{A}\big) = \det(\mathbf{A})\,\text{tr}(\mathbf{A}^{-1}d\mathbf{A})$$

### 0.4 正交矩阵的微分

**问题**：旋转矩阵"动一下"受什么约束？

正交矩阵满足 $\mathbf{V}^T\mathbf{V} = \mathbf{I}$。对恒等式两边取微分（乘积法则）：

$$d\mathbf{V}^T \cdot \mathbf{V} + \mathbf{V}^T \cdot d\mathbf{V} = \mathbf{0}$$

令 $\boldsymbol{\Omega} = \mathbf{V}^T d\mathbf{V}$，代入得 $\boldsymbol{\Omega}^T + \boldsymbol{\Omega} = \mathbf{0}$——$\boldsymbol{\Omega}$ 是**反对称矩阵**。

一个 $3\times 3$ 反对称矩阵的形式：

$$\boldsymbol{\Omega} = \begin{pmatrix} 0 & -\omega_3 & \omega_2 \\ \omega_3 & 0 & -\omega_1 \\ -\omega_2 & \omega_1 & 0 \end{pmatrix}$$

**物理直觉**：
- **对角元素 $= 0$**：列向量长度不变（不能拉伸，只能转动）
- **非对角元素成对相反**：只能"互相转动"，不能破坏正交性
- $3\times 3$ 反对称矩阵只有 **3 个独立参数** $\leftrightarrow$ 三维旋转的 3 个自由度

> 后面 §1.6 推导 $\delta\sigma_i = \mathbf{u}_i^T\delta\mathbf{F}\,\mathbf{v}_i$ 时，正是因为 $\Omega_{ii} = 0$，含 $\boldsymbol{\Omega}$ 的项在对角元素等式中消失。

### 0.5 向量链式法则（一阶和二阶）

有了微分工具后，我们来处理**复合函数**求导——这是后面 §1.6 弹性力链式法则的数学基础。

#### 一阶链式法则

设 $f(\mathbf{x}) = g(\mathbf{y}(\mathbf{x}))$，Jacobian $\mathbf{J} = \partial\mathbf{y}/\partial\mathbf{x}$（$m\times n$ 矩阵）。

$$\boxed{\frac{\partial f}{\partial\mathbf{x}} = \mathbf{J}^T \frac{\partial g}{\partial\mathbf{y}}}$$

> **为什么是 $\mathbf{J}^T$ 而不是 $\frac{\partial g}{\partial\mathbf{y}} \cdot \mathbf{J}$？**
>
> 梯度 $\frac{\partial g}{\partial\mathbf{y}}$ 是列向量（$m\times 1$），$\mathbf{J}$ 是 $m\times n$，直接乘维度不匹配。
>
> 从全微分推导（最不会出错的方式）：
>
> 1. $g(\mathbf{y})$ 的全微分：$dg = \frac{\partial g}{\partial\mathbf{y}}^T d\mathbf{y}$
> 2. $\mathbf{y}(\mathbf{x})$ 的全微分：$d\mathbf{y} = \mathbf{J}\,d\mathbf{x}$
> 3. 代入：$df = \frac{\partial g}{\partial\mathbf{y}}^T \mathbf{J}\,d\mathbf{x}$
> 4. 与 $df = \frac{\partial f}{\partial\mathbf{x}}^T d\mathbf{x}$ 比较系数：$\frac{\partial f}{\partial\mathbf{x}}^T = \frac{\partial g}{\partial\mathbf{y}}^T \mathbf{J}$，转置得 $\frac{\partial f}{\partial\mathbf{x}} = \mathbf{J}^T \frac{\partial g}{\partial\mathbf{y}}$
>
> **实用口诀**：拿不准转置时，回到 $df = (\ldots)^T d\mathbf{x}$，维度自动告诉你怎么排。

#### 二阶链式法则（Hessian）

**预备——什么是 Hessian？** $\frac{\partial^2 f}{\partial x_j\partial x_i} = \frac{\partial}{\partial x_j}\!\left(\frac{\partial f}{\partial x_i}\right)$（从右往左，求两次偏导）。

把所有 $(i,j)$ 组合排成矩阵就是 Hessian：$\mathbf{H} = \frac{\partial^2 f}{\partial\mathbf{x}^2}$，其中 $H_{ji} = \frac{\partial^2 f}{\partial x_j\partial x_i}$。

> 例如 $f = x_1^2 x_2$：$\frac{\partial f}{\partial x_1} = 2x_1x_2$，$\frac{\partial^2 f}{\partial x_2\partial x_1} = 2x_1$，$\mathbf{H} = \begin{pmatrix}2x_2 & 2x_1 \\ 2x_1 & 0\end{pmatrix}$。光滑函数的 Hessian 是**对称矩阵**（求导顺序可交换）。

**Hessian 链式法则**：

$$\boxed{\frac{\partial^2 f}{\partial\mathbf{x}^2} = \mathbf{J}^T \frac{\partial^2 g}{\partial\mathbf{y}^2} \mathbf{J} + \sum_k \frac{\partial g}{\partial y_k}\frac{\partial^2 y_k}{\partial\mathbf{x}^2}}$$

> **直觉——两种"弯曲"的来源**：$f$ 的曲率（Hessian）来自两个独立的原因：
>
> | | 来源 | 对应项 | 类比 |
> |---|------|--------|------|
> | 1 | $g$ 本身是弯的 | $\mathbf{J}^T \mathbf{H}_g \mathbf{J}$ | 沿直路走，但地形凹凸 |
> | 2 | 路径 $\mathbf{y}(\mathbf{x})$ 是弯的 | $\sum_k (\nabla g)_k \mathbf{H}_{y_k}$ | 地形平坦，但走弯路 |
>
> **为什么可以这样理解？** 分别令一项为线性，另一项的效果就完全隔离出来：
>
> **验证第 1 项**——令路径为直线 $\mathbf{y}(\mathbf{x}) = \mathbf{J}\mathbf{x}$（$\mathbf{J}$ 为常数），则 $\partial^2 y_k/\partial\mathbf{x}^2 = \mathbf{0}$，第二项消失，Hessian $= \mathbf{J}^T\mathbf{H}_g\mathbf{J}$。曲率**纯粹来自 $g$**，$\mathbf{J}$ 只做坐标变换。
>
> **验证第 2 项**——令地形为平面 $g(\mathbf{y}) = \mathbf{a}^T\mathbf{y}$（$\mathbf{H}_g = \mathbf{0}$），则第一项消失，Hessian $= \sum_k a_k \frac{\partial^2 y_k}{\partial\mathbf{x}^2}$。曲率**纯粹来自路径的弯曲**。
>
> 如何理解 $\sum_k a_k \frac{\partial^2 y_k}{\partial\mathbf{x}^2}$？注意 $\frac{\partial^2 y_k}{\partial\mathbf{x}^2}$ 是标量函数 $y_k(\mathbf{x})$ 的 Hessian（$n\times n$ 矩阵），$a_k$ 是标量权重。整个式子就是 **Hessian 矩阵的加权求和**——求导的线性性使得"线性组合的 Hessian = Hessian 的线性组合"。
>
> 数值例子：$y_1=x_1^2,\;y_2=x_1x_2,\;g=3y_1+2y_2$，则 $\mathbf{H}_f = 3\begin{pmatrix}2&0\\0&0\end{pmatrix}+2\begin{pmatrix}0&1\\1&0\end{pmatrix}=\begin{pmatrix}6&2\\2&0\end{pmatrix}$。
>
> 具体例子：$g(y)=y$（平坦），$y(x)=x^2$（弯路）→ $f(x)=x^2$，$f''=2$。曲率完全来自路径，与 $g$ 无关。
>
> **快速推导**：对一阶链式法则 $\nabla_\mathbf{x} f = \mathbf{J}^T \nabla_\mathbf{y} g$ 再求一次导，用乘积法则拆成"$\mathbf{J}^T$ 变化"和"$\nabla g$ 变化"两项即可。
>
> **在 IPC 中**：$\mathbf{F}(\mathbf{x})$ 是线性的 → 路径是"直的" → 第二项为零 → 只需 $\mathbf{J}^T \mathbf{H}_g \mathbf{J}$（"三明治"公式）。

> **推导**（用分量形式，避免矩阵记号的转置混乱）：
>
> 起点——一阶链式法则的分量形式：$\frac{\partial f}{\partial x_i} = \sum_k \frac{\partial g}{\partial y_k}\frac{\partial y_k}{\partial x_i}$
>
> 对 $x_j$ 再求导，对 $\sum$ 内每项用**乘积法则**：
>
> $$\frac{\partial^2 f}{\partial x_j\partial x_i} = \sum_k\left[\frac{\partial}{\partial x_j}\!\left(\frac{\partial g}{\partial y_k}\right)\cdot\frac{\partial y_k}{\partial x_i} + \frac{\partial g}{\partial y_k}\cdot\frac{\partial^2 y_k}{\partial x_j\partial x_i}\right]$$
>
> 第一项中 $\frac{\partial}{\partial x_j}\!\left(\frac{\partial g}{\partial y_k}\right)$，由于 $g$ 是 $\mathbf{y}$ 的函数，再用一次链式法则：
>
> $$\frac{\partial}{\partial x_j}\!\left(\frac{\partial g}{\partial y_k}\right) = \sum_l \frac{\partial^2 g}{\partial y_l\partial y_k}\cdot\frac{\partial y_l}{\partial x_j}$$
>
> 代回去，翻译为矩阵记号：
>
> $$\frac{\partial^2 f}{\partial x_j\partial x_i} = \underbrace{\sum_k\sum_l \frac{\partial^2 g}{\partial y_l\partial y_k}\cdot\frac{\partial y_l}{\partial x_j}\cdot\frac{\partial y_k}{\partial x_i}}_{= (\mathbf{J}^T \mathbf{H}_g \mathbf{J})_{ji}} + \underbrace{\sum_k \frac{\partial g}{\partial y_k}\cdot\frac{\partial^2 y_k}{\partial x_j\partial x_i}}_{= \sum_k(\nabla g)_k(\mathbf{H}_{y_k})_{ji}}$$

第一项是"内层 Hessian 通过 Jacobian 旋转"，第二项来自 $\mathbf{y}(\mathbf{x})$ 本身的二阶导。

### 0.6 矩阵对矩阵的求导（四阶张量）

前面我们处理了标量对矩阵求导（$\Psi \to \partial\Psi/\partial\mathbf{F}$，结果是矩阵）。但 Hessian 需要**矩阵对矩阵**求导（$\mathbf{P} \to \partial\mathbf{P}/\partial\mathbf{F}$），结果是什么？

**求导类型的维度规律**：

| 求导类型 | 结果 | 维度 |
|----------|------|------|
| 标量 $\to$ 向量 | 梯度 | $n$ |
| 向量 $\to$ 向量 | Jacobian | $m \times n$ |
| 标量 $\to$ 矩阵 | 同形矩阵 | $m \times n$ |
| **矩阵 $\to$ 矩阵** | **四阶张量** | $9 \times 9$（3D） |

**实际处理**：不操作四阶张量。把矩阵用 $\text{vec}$ 算子**拉平**成向量，四阶张量就变成普通的 Jacobian：

$$\text{vec}(\mathbf{P}) \in \mathbb{R}^9, \quad \frac{\partial\,\text{vec}(\mathbf{P})}{\partial\,\text{vec}(\mathbf{F})} \in \mathbb{R}^{9\times 9}$$

**数值例子**：$\mathbf{P}(\mathbf{F}) = 2\mathbf{F}$（最简线性材料，$2\times 2$）

$\text{vec}(\mathbf{F}) = (F_{11},F_{21},F_{12},F_{22})^T$，$\text{vec}(\mathbf{P}) = 2\,\text{vec}(\mathbf{F})$。

$$\frac{\partial\,\text{vec}(\mathbf{P})}{\partial\,\text{vec}(\mathbf{F})} = 2\mathbf{I}_4$$

对非线性材料（如 Neo-Hookean），这个矩阵是满的且依赖于 $\mathbf{F}$，但计算方式相同。

#### 在 IPC 中的应用：Hessian 的"三明治"公式

将 §0.5 的 Hessian 链式法则应用到弹性能量 $E_e(\mathbf{x}) = V_e \cdot \Psi(\mathbf{F}(\mathbf{x}))$：

$$\frac{\partial^2 E_e}{\partial\mathbf{x}^2} = V_e \cdot \mathbf{J}^T \underbrace{\frac{\partial\mathbf{P}}{\partial\mathbf{F}}}_{9\times 9} \mathbf{J} + V_e\sum_k \frac{\partial\Psi}{\partial F_k}\frac{\partial^2 F_k}{\partial\mathbf{x}^2}$$

**关键简化**：$\mathbf{F} = \mathbf{D}_s\cdot\mathbf{D}_m^{-1}$ 是 $\mathbf{x}$ 的**线性函数**（$\mathbf{D}_s$ 的每个元素是 $x_j - x_0$，$\mathbf{D}_m^{-1}$ 是常数），所以 $\partial^2\mathbf{F}/\partial\mathbf{x}^2 = \mathbf{0}$，第二项消失：

$$\boxed{\frac{\partial^2 E_e}{\partial\mathbf{x}^2} = V_e \cdot \mathbf{J}^T \frac{\partial\mathbf{P}}{\partial\mathbf{F}} \mathbf{J}}$$

> 这就是代码中调用**两次** `dF_div_dx_mult`（左乘 $\mathbf{J}^T$、右乘 $\mathbf{J}$）的数学原因。如果 $\mathbf{F}$ 对 $\mathbf{x}$ 是非线性的，还需要处理三阶张量 $\partial^2\mathbf{F}/\partial\mathbf{x}^2$——线性性让一切变得干净。

### 0.7 公式速查表

| 公式 | 本课出现位置 |
|------|-------------|
| $df = \text{tr}\!\left(\frac{\partial f}{\partial\mathbf{X}}^T d\mathbf{X}\right)$ | §1.6 Step 2：$\delta\Psi = \text{tr}(\mathbf{P}^T\delta\mathbf{F})$ |
| $d(\mathbf{AB}) = d\mathbf{A}\cdot\mathbf{B} + \mathbf{A}\cdot d\mathbf{B}$ | §1.6 SVD 微分推导 |
| $\mathbf{V}^Td\mathbf{V}$ 反对称 $\Rightarrow$ 对角 $= 0$ | §1.6 推导 $\delta\sigma_i$ 时消去 $\Omega$ |
| $d(\det\mathbf{A}) = \det\mathbf{A}\,\text{tr}(\mathbf{A}^{-1}d\mathbf{A})$ | §1.4 Neo-Hookean 求导（含 $\log J$） |
| $\partial f/\partial\mathbf{x} = \mathbf{J}^T\,\partial g/\partial\mathbf{y}$ | §1.6 Step 3：$\mathbf{P} \to \partial E/\partial\mathbf{x}$ |
| $\partial^2 f/\partial\mathbf{x}^2 = \mathbf{J}^T\mathbf{H}_g\mathbf{J}$（$\mathbf{y}$ 线性时） | §1.6 Step 4：Hessian 链式法则 |

---

## 一、理论讲解

> **故事线**：我们的最终目标是计算弹性力和刚度矩阵。弹性力 = 弹性势能对位移的导数，刚度矩阵 = 弹性力对位移的导数。所以核心问题是：**如何从顶点位置 $\mathbf{x}$ 计算弹性势能 $E(\mathbf{x})$ 及其导数？** 本节沿以下路径展开：
>
> 1. **如何描述变形**（§1.1–1.2）：两种构型 → 变形映射 → 变形梯度 $\mathbf{F}$
> 2. **如何度量变形程度**（§1.3）：剔除旋转 → 应变度量 $\mathbf{C}$、$\mathbf{E}$
> 3. **如何从变形得到力**（§1.4）：能量密度 $\Psi(\mathbf{F})$ → PK1 应力 $\mathbf{P} = \partial\Psi/\partial\mathbf{F}$
> 4. **如何利用对称性简化**（§1.5）：SVD 分解 → 各向同性材料只依赖奇异值 $\sigma_i$
> 5. **完整计算链**（§1.6）：$\Psi(\sigma) \to \partial\Psi/\partial\sigma \to \mathbf{P} \to \partial E/\partial\mathbf{x} \to \partial^2 E/\partial\mathbf{x}^2$

### 1.1 两种构型：参考构型与当前构型

连续介质力学的出发点是描述物体的**变形**。我们需要两个"快照"：

- **参考构型**（Reference / Material Configuration）$\Omega_0$：物体未变形时的初始状态。用坐标 $\mathbf{X}$ 表示。
- **当前构型**（Deformed / Current Configuration）$\Omega$：物体变形后的状态。用坐标 $\mathbf{x}$ 表示。

```
参考构型 Ω₀                     当前构型 Ω
┌──────────┐                   ╱╲
│          │    变形映射 φ     ╱  ╲
│    X     │  ─────────→    ╱ x  ╲
│          │               ╱      ╲
└──────────┘              ╱────────╲

规则的方块                  被拉伸/扭曲的形状
```

**变形映射**（deformation map）将参考构型中的每个点映射到当前构型：

$$\phi: \Omega_0 \to \Omega, \quad \mathbf{x} = \phi(\mathbf{X})$$

在离散化后，参考构型对应初始网格顶点 $\mathbf{X}$，当前构型对应模拟过程中随时间变化的顶点 $\mathbf{x}$。

### 1.2 变形梯度 F

**变形梯度**（Deformation Gradient）是连续介质力学中最核心的量。它描述了变形映射 $\phi$ 在每个点处的**局部线性近似**：

$$\mathbf{F} = \frac{\partial \phi}{\partial \mathbf{X}} = \frac{\partial \mathbf{x}}{\partial \mathbf{X}} = \nabla_{\mathbf{X}} \phi$$

它是一个 $3 \times 3$ 矩阵（3D 情况），每一列描述参考空间中一个坐标方向在变形后变成了什么方向和长度。

**直觉理解**：

```
参考空间的一个微小立方体          变形后

    ↑ e₂                      ↗ F·e₂
    │                        ╱
    │                       ╱
    └──→ e₁               └────→ F·e₁

F 把参考空间的正交基          映射为变形后的（一般非正交）基
```

**F 的物理含义**：
- $\det(\mathbf{F}) > 0$：局部体积保持正方向（未反转）
- $\det(\mathbf{F}) = 1$：局部体积不变（不可压缩）
- $\det(\mathbf{F}) < 0$：**单元反转**——IPC 要杜绝的情况！
- $\mathbf{F} = \mathbf{I}$（单位矩阵）：无变形

#### 离散情况下 F 的计算

在有限元中，四面体单元内的变形梯度是常量（线性基函数）。

设四面体的 4 个顶点为 $\mathbf{x}_0, \mathbf{x}_1, \mathbf{x}_2, \mathbf{x}_3$（当前构型），以及 $\mathbf{X}_0, \mathbf{X}_1, \mathbf{X}_2, \mathbf{X}_3$（参考构型）。

定义**边矩阵**：

$$\mathbf{D}_s = \begin{bmatrix} \mathbf{x}_1 - \mathbf{x}_0 & \mathbf{x}_2 - \mathbf{x}_0 & \mathbf{x}_3 - \mathbf{x}_0 \end{bmatrix}_{3 \times 3}$$

$$\mathbf{D}_m = \begin{bmatrix} \mathbf{X}_1 - \mathbf{X}_0 & \mathbf{X}_2 - \mathbf{X}_0 & \mathbf{X}_3 - \mathbf{X}_0 \end{bmatrix}_{3 \times 3}$$

则变形梯度为：

$$\mathbf{F} = \mathbf{D}_s \cdot \mathbf{D}_m^{-1}$$

**理解**：$\mathbf{D}_m^{-1}$ 将参考空间的边向量映射到标准坐标，$\mathbf{D}_s$ 再映射到当前空间。两步合起来就是从参考空间到当前空间的映射。

### 1.3 应变度量

变形梯度 $\mathbf{F}$ 包含了刚体旋转的信息。但物理上，纯旋转不产生应力（旋转一个橡皮球不会产生内力）。因此我们需要**应变**——一种只度量"真正的变形"、剔除了旋转成分的量。

#### 右 Cauchy-Green 张量

$$\mathbf{C} = \mathbf{F}^T \mathbf{F}$$

$\mathbf{C}$ 的物理意义：它度量了变形后两个微小向量之间的内积（长度和夹角）如何变化。下面用公式展开理解。

**推导过程**：

在参考构型中，取两个微小向量 $d\mathbf{X}_1$ 和 $d\mathbf{X}_2$（可以理解为从同一个点出发的两小段"纤维"）。变形后，它们分别变成：

$$d\mathbf{x}_1 = \mathbf{F} \, d\mathbf{X}_1, \quad d\mathbf{x}_2 = \mathbf{F} \, d\mathbf{X}_2$$

这一步正是变形梯度的定义——$\mathbf{F}$ 把参考空间的微小向量线性映射到当前空间。

现在计算变形后这两个向量的**内积**（点积）：

$$d\mathbf{x}_1 \cdot d\mathbf{x}_2 = (\mathbf{F} \, d\mathbf{X}_1)^T (\mathbf{F} \, d\mathbf{X}_2) = d\mathbf{X}_1^T \underbrace{\mathbf{F}^T \mathbf{F}}_{\mathbf{C}} \, d\mathbf{X}_2 = d\mathbf{X}_1^T \mathbf{C} \, d\mathbf{X}_2$$

这就是 $\mathbf{C}$ 的核心含义：**要计算变形后两个向量的内积，不需要真正去算变形后的向量，只需要用参考空间的向量通过 $\mathbf{C}$ 来算就行了**。

对比变形前的内积：

$$d\mathbf{X}_1 \cdot d\mathbf{X}_2 = d\mathbf{X}_1^T \mathbf{I} \, d\mathbf{X}_2$$

所以内积的**变化量**为：

$$d\mathbf{x}_1 \cdot d\mathbf{x}_2 - d\mathbf{X}_1 \cdot d\mathbf{X}_2 = d\mathbf{X}_1^T (\mathbf{C} - \mathbf{I}) \, d\mathbf{X}_2$$

这就自然引出了 Green-Lagrange 应变 $\mathbf{E} = \frac{1}{2}(\mathbf{C} - \mathbf{I})$。

**三个特殊情况帮助理解**：

**情况 1：取 $d\mathbf{X}_1 = d\mathbf{X}_2 = d\mathbf{X}$（同一个向量）**

$$|d\mathbf{x}|^2 = d\mathbf{X}^T \mathbf{C} \, d\mathbf{X}$$

内积退化为长度的平方。所以 $\mathbf{C}$ 告诉你：参考空间中长度为 $|d\mathbf{X}|$ 的一段纤维，变形后长度变成了多少。

例如取 $d\mathbf{X} = \mathbf{e}_1$（参考空间 x 方向的单位向量），则 $|d\mathbf{x}|^2 = C_{11}$。如果 $C_{11} > 1$ 说明 x 方向被拉伸了；$C_{11} < 1$ 说明被压缩了。

**情况 2：取两个正交方向 $d\mathbf{X}_1 = \mathbf{e}_1$，$d\mathbf{X}_2 = \mathbf{e}_2$**

$$d\mathbf{x}_1 \cdot d\mathbf{x}_2 = C_{12}$$

如果 $C_{12} \neq 0$，说明原本正交的两个方向变形后不再正交——这就是**剪切**。$C_{12}$ 的大小反映了剪切的程度。

**情况 3：无变形时 $\mathbf{F} = \mathbf{I}$**

$$\mathbf{C} = \mathbf{I}^T \mathbf{I} = \mathbf{I}$$

$\mathbf{C}$ 退化为单位矩阵——长度和角度都没变，符合预期。

**总结**：$\mathbf{C}$ 是一个"度量张量"——它完整编码了变形对长度和角度的影响，而且天然地剔除了旋转（因为 $\mathbf{R}^T\mathbf{R} = \mathbf{I}$）。

关键性质：**$\mathbf{C}$ 对旋转不变**。若 $\mathbf{F}' = \mathbf{R}\mathbf{F}$（加了一个旋转 $\mathbf{R}$），则 $\mathbf{C}' = \mathbf{F}'^T\mathbf{F}' = \mathbf{F}^T\mathbf{R}^T\mathbf{R}\mathbf{F} = \mathbf{F}^T\mathbf{F} = \mathbf{C}$。这从上面的推导也可以理解：旋转不改变向量的长度和夹角，所以不改变 $\mathbf{C}$。

#### Green-Lagrange 应变

从上面的推导，内积变化量为 $d\mathbf{X}^T (\mathbf{C} - \mathbf{I}) d\mathbf{X}$，除以 2 得到 Green-Lagrange 应变：

$$\mathbf{E} = \frac{1}{2}(\mathbf{C} - \mathbf{I}) = \frac{1}{2}(\mathbf{F}^T\mathbf{F} - \mathbf{I})$$

除以 2 是为了与小变形下的工程应变定义一致（当 $\mathbf{F} = \mathbf{I} + \epsilon \mathbf{H}$ 时，$\mathbf{E} \approx \frac{1}{2}(\mathbf{H} + \mathbf{H}^T)$，恰好是小应变张量）。

- $\mathbf{E} = \mathbf{0}$：无变形（$\mathbf{C} = \mathbf{I}$）
- $E_{11} > 0$：x 方向被拉伸；$E_{11} < 0$：x 方向被压缩
- $E_{12} \neq 0$：存在 xy 面内的剪切

**概念辨析：应变 $\mathbf{E}$ 与材料模型 $\Psi(\mathbf{F})$ 的区别**

初学者容易混淆：Green-Lagrange 应变 $\mathbf{E}$ 是一种材料模型吗？**不是**。它们处于不同的层次：

| | 应变 $\mathbf{E}$（或 $\mathbf{C}$, $\mathbf{F}$, $\sigma_i$） | 材料模型 $\Psi(\mathbf{F})$ |
|---|---|---|
| **是什么** | **度量工具**——描述"变形了多少" | **本构关系**——描述"这个变形产生多少能量" |
| **类比** | 温度计（测量温度） | 热胀冷缩系数（温度 → 膨胀量的关系） |
| **与材料无关？** | 是——纯几何量，橡皮和钢铁的 $\mathbf{E}$ 可以一样 | 否——橡皮和钢铁有完全不同的 $\Psi$ |

它们的关系是：**$\Psi$ 是定义在应变度量之上的函数**。不同的材料模型可以选择用不同的应变度量作为自变量：

```
应变度量（自变量）              材料模型 Ψ（函数）                    示例
──────────────              ──────────────                    ──────
F  (变形梯度)           →   Ψ(F)                           →  Neo-Hookean, Fixed Co-rotational
σ₁,σ₂,σ₃ (奇异值)      →   Ψ(σ₁,σ₂,σ₃)                   →  IPC 代码中的实际实现方式
E  (Green-Lagrange)     →   Ψ(E) = μ tr(E²) + λ/2 (trE)²  →  St.Venant-Kirchhoff (StVK)
```

**St. Venant-Kirchhoff（StVK）** 材料就是直接用 $\mathbf{E}$ 定义的最简单的非线性材料模型：$\Psi_{StVK} = \mu \, \text{tr}(\mathbf{E}^2) + \frac{\lambda}{2} (\text{tr}(\mathbf{E}))^2$。但 IPC **没有使用 StVK**，因为它在大压缩下能量会下降（无法阻止单元反转）。

IPC 使用的是 **Neo-Hookean** 和 **Fixed Co-rotational**，它们直接用 $\mathbf{F}$ 的奇异值 $\sigma_i$ 定义 $\Psi$，在大变形和大压缩下表现更好——这正是第 3 课的内容。

> **一句话总结**：$\mathbf{E}$ 是"尺子"，$\Psi$ 是"弹簧的力-位移曲线"。$\mathbf{E}$ 告诉你变了多少，$\Psi$ 告诉你这个变形花了多少能量。

### 1.4 应力与第一类 Piola-Kirchhoff 应力

应力描述了材料内部的力。在连续介质力学中有多种应力度量，IPC 代码中主要使用 **第一类 Piola-Kirchhoff 应力**（First Piola-Kirchhoff Stress），记为 $\mathbf{P}$。

对于超弹性材料（hyperelastic material），存在一个能量密度函数 $\Psi(\mathbf{F})$，使得：

$$\mathbf{P} = \frac{\partial \Psi}{\partial \mathbf{F}}$$

这个公式的含义：**应力是能量密度对变形梯度的导数**。

为什么用 $\mathbf{P}$ 而不是 Cauchy 应力 $\sigma$？因为 $\mathbf{P}$ 直接将力和参考构型联系起来，在有限元的 Lagrangian 框架中最自然。

### 1.5 SVD 分解与极分解

变形梯度 $\mathbf{F}$ 可以用两种方式分解为旋转和变形：

#### 极分解（Polar Decomposition）

$$\mathbf{F} = \mathbf{R} \mathbf{S}$$

- $\mathbf{R}$：正交矩阵（旋转 + 可能的反射）
- $\mathbf{S}$：对称正定矩阵（纯拉伸）

物理意义：先沿主方向拉伸（$\mathbf{S}$），再旋转（$\mathbf{R}$）。

#### 奇异值分解（SVD）

$$\mathbf{F} = \mathbf{U} \boldsymbol{\Sigma} \mathbf{V}^T$$

- $\mathbf{U}, \mathbf{V}$：正交矩阵（旋转）
- $\boldsymbol{\Sigma} = \text{diag}(\sigma_1, \sigma_2, \sigma_3)$：奇异值（主拉伸量）

物理意义：

```
参考空间        V^T: 旋转到       Σ: 沿主轴       U: 旋转到
 的物体    →    主方向对齐    →    拉伸/压缩   →   最终朝向

 ┌───┐          ┌───┐           ┌─────┐         ╱─────╲
 │   │    →     │   │     →     │     │   →    ╱       ╲
 └───┘          └───┘           └─────┘       ╱─────────╲
```

**为什么 IPC 使用 SVD？**

1. **旋转不变的能量表达**：各向同性材料的能量密度可以写成 $\Psi(\sigma_1, \sigma_2, \sigma_3)$——只依赖奇异值。这大大简化了公式。
2. **检测反转**：$\det(\mathbf{F}) = \sigma_1 \cdot \sigma_2 \cdot \sigma_3$。当某个 $\sigma_i < 0$ 时，单元反转。
3. **Hessian 的半正定投影**：在奇异值空间中更容易将 Hessian 投影到半正定锥。

#### "Auto-Flip" 的含义

标准 SVD 保证 $\sigma_i \geq 0$，但会将负的 $\det(\mathbf{F})$ 信息编码到 $\mathbf{U}$ 或 $\mathbf{V}$ 的行列式中。IPC 的 `AutoFlipSVD` 做了一个**约定**：

- 保证 $\mathbf{U}$ 和 $\mathbf{V}$ 都是旋转矩阵（$\det = +1$）
- 允许 $\sigma_3$（最小奇异值）为负——用来表示反转

这样 $\det(\mathbf{F}) = \sigma_1 \cdot \sigma_2 \cdot \sigma_3$ 的符号直接由 $\sigma_3$ 的符号决定。

### 1.6 弹性势能与力的计算框架

将上述概念串联起来：

```
顶点位置 x
    │
    ↓ 构建边矩阵 Ds
变形梯度 F = Ds · Dm⁻¹
    │
    ↓ SVD 分解
奇异值 σ₁, σ₂, σ₃
    │
    ↓ 能量密度函数 Ψ(σ₁, σ₂, σ₃)
弹性势能 E = Σᵢ Ψᵢ · Vᵢ  (Vᵢ = 参考体积)
    │
    ├─→ ∂Ψ/∂σ  →  ∂Ψ/∂F = P (Piola-Kirchhoff 应力)  →  ∂E/∂x = 内力
    │
    └─→ ∂²Ψ/∂σ²  →  ∂P/∂F  →  ∂²E/∂x² = 刚度矩阵 (Hessian)
```

下面逐步推导这条计算链中每一步的数学细节（代码实现见 §二）。

#### 详细推导：从 ∂Ψ/∂σ 到 ∂E/∂x 的链式法则

下面我们逐步推导这条从奇异值空间到顶点空间的链式法则。这是理解 IPC 弹性力计算的核心。

**Step 1：从 $\Psi(\sigma)$ 到 $\partial\Psi/\partial\sigma$**

对于各向同性超弹性材料，能量密度可以写为奇异值的函数 $\Psi(\sigma_1, \sigma_2, \sigma_3)$。直接对每个奇异值求偏导即可：

$$\frac{\partial\Psi}{\partial\sigma_i}, \quad i = 1, 2, 3$$

以 **Fixed Corotational** 模型为例：

$$\Psi(\sigma_1, \sigma_2, \sigma_3) = \mu \sum_{i=1}^{3}(\sigma_i - 1)^2 + \frac{\lambda}{2}(\sigma_1\sigma_2\sigma_3 - 1)^2$$

对 $\sigma_i$ 求导：

$$\frac{\partial\Psi}{\partial\sigma_i} = 2\mu(\sigma_i - 1) + \lambda(\sigma_1\sigma_2\sigma_3 - 1)\prod_{j \neq i}\sigma_j$$

**Step 2：从 $\partial\Psi/\partial\sigma$ 到 $\mathbf{P} = \partial\Psi/\partial\mathbf{F}$（PK1 应力）**

这一步是最关键的。我们需要利用 SVD $\mathbf{F} = \mathbf{U}\boldsymbol{\Sigma}\mathbf{V}^T$ 建立 $\sigma$ 和 $\mathbf{F}$ 之间的链式法则。

对于各向同性材料，有一个优美的结论：

$$\boxed{\mathbf{P} = \frac{\partial\Psi}{\partial\mathbf{F}} = \mathbf{U} \, \text{diag}\!\left(\frac{\partial\Psi}{\partial\sigma_1}, \frac{\partial\Psi}{\partial\sigma_2}, \frac{\partial\Psi}{\partial\sigma_3}\right) \mathbf{V}^T}$$

**推导过程**：

考虑 $\mathbf{F}$ 的一个微小扰动 $\delta\mathbf{F}$，能量变化为：

$$\delta\Psi = \text{tr}(\mathbf{P}^T \, \delta\mathbf{F})$$

> **为什么是 trace 的形式？** 这是标量对矩阵求导的定义式，和向量情形的 $df = \nabla f \cdot d\mathbf{x}$ 完全类比。$\Psi(\mathbf{F})$ 是一个 $\mathbb{R}^{3\times 3} \to \mathbb{R}$ 的标量函数，$\mathbf{F}$ 有 9 个分量，所以：
>
> $$\delta\Psi = \sum_{i,j} \frac{\partial \Psi}{\partial F_{ij}} \delta F_{ij} = \sum_{i,j} P_{ij} \, \delta F_{ij}$$
>
> 这个双重求和恰好是矩阵的 **Frobenius 内积**（把矩阵拉平成向量做点积），而 Frobenius 内积有等价的 trace 写法：$\sum_{i,j} A_{ij} B_{ij} = \text{tr}(\mathbf{A}^T \mathbf{B})$。因此 $\delta\Psi = \text{tr}(\mathbf{P}^T \delta\mathbf{F})$ 并非物理定律，而只是**"标量对矩阵求导"的紧凑记号**。

利用 SVD，$\mathbf{F} = \mathbf{U}\boldsymbol{\Sigma}\mathbf{V}^T$。由于 $\Psi$ 只依赖于奇异值，我们也可以写：

$$\delta\Psi = \sum_i \frac{\partial\Psi}{\partial\sigma_i} \delta\sigma_i$$

现在的问题是：$\delta\sigma_i$ 和 $\delta\mathbf{F}$ 是什么关系？

从 $\mathbf{F}^T\mathbf{F} = \mathbf{V}\boldsymbol{\Sigma}^2\mathbf{V}^T$ 出发，两边取微分。

**左边**的微分——用乘积法则 $\delta(\mathbf{A}^T\mathbf{B}) = \delta\mathbf{A}^T\mathbf{B} + \mathbf{A}^T\delta\mathbf{B}$：

$$\text{左边} = \delta(\mathbf{F}^T\mathbf{F}) = \delta\mathbf{F}^T \mathbf{F} + \mathbf{F}^T \delta\mathbf{F}$$

代入 $\mathbf{F} = \mathbf{U}\boldsymbol{\Sigma}\mathbf{V}^T$：

$$= \delta\mathbf{F}^T \cdot \mathbf{U}\boldsymbol{\Sigma}\mathbf{V}^T + (\mathbf{U}\boldsymbol{\Sigma}\mathbf{V}^T)^T \cdot \delta\mathbf{F} = \delta\mathbf{F}^T \mathbf{U}\boldsymbol{\Sigma}\mathbf{V}^T + \mathbf{V}\boldsymbol{\Sigma}\mathbf{U}^T \delta\mathbf{F}$$

定义 $\mathbf{M} \equiv \mathbf{U}^T \delta\mathbf{F}\, \mathbf{V}$（把 $\delta\mathbf{F}$ 旋转到 SVD 坐标系下），则 $\delta\mathbf{F} = \mathbf{U}\mathbf{M}\mathbf{V}^T$，$\delta\mathbf{F}^T = \mathbf{V}\mathbf{M}^T\mathbf{U}^T$。代入：

$$\text{左边} = \mathbf{V}\mathbf{M}^T\underbrace{\mathbf{U}^T\mathbf{U}}_{\mathbf{I}}\boldsymbol{\Sigma}\mathbf{V}^T + \mathbf{V}\boldsymbol{\Sigma}\underbrace{\mathbf{U}^T\mathbf{U}}_{\mathbf{I}}\mathbf{M}\mathbf{V}^T = \mathbf{V}\!\left(\mathbf{M}^T\boldsymbol{\Sigma} + \boldsymbol{\Sigma}\mathbf{M}\right)\!\mathbf{V}^T$$

---

**右边**的微分——用乘积法则展开 $\delta(\mathbf{V}\boldsymbol{\Sigma}^2\mathbf{V}^T)$（三个因子）：

$$\text{右边} = \delta\mathbf{V}\cdot\boldsymbol{\Sigma}^2\mathbf{V}^T + \mathbf{V}\cdot\delta(\boldsymbol{\Sigma}^2)\cdot\mathbf{V}^T + \mathbf{V}\boldsymbol{\Sigma}^2\cdot\delta\mathbf{V}^T$$

**处理 $\delta\mathbf{V}$**：$\mathbf{V}$ 是正交矩阵（$\mathbf{V}^T\mathbf{V} = \mathbf{I}$），对恒等式两边取微分：

$$\delta(\mathbf{V}^T\mathbf{V}) = \delta\mathbf{V}^T\cdot\mathbf{V} + \mathbf{V}^T\cdot\delta\mathbf{V} = \delta\mathbf{I} = \mathbf{0}$$

$$\implies \mathbf{V}^T\delta\mathbf{V} = -(\mathbf{V}^T\delta\mathbf{V})^T$$

即 $\boldsymbol{\Omega} \equiv \mathbf{V}^T\delta\mathbf{V}$ 是**反对称矩阵**：$\Omega_{ij} = -\Omega_{ji}$，特别地 $\Omega_{ii} = 0$。

由 $\boldsymbol{\Omega} = \mathbf{V}^T\delta\mathbf{V}$，左乘 $\mathbf{V}$ 得 $\delta\mathbf{V} = \mathbf{V}\boldsymbol{\Omega}$，$\delta\mathbf{V}^T = \boldsymbol{\Omega}^T\mathbf{V}^T = -\boldsymbol{\Omega}\mathbf{V}^T$。代入右边：

$$\text{右边} = \mathbf{V}\boldsymbol{\Omega}\cdot\boldsymbol{\Sigma}^2\mathbf{V}^T + \mathbf{V}\cdot\delta(\boldsymbol{\Sigma}^2)\cdot\mathbf{V}^T + \mathbf{V}\boldsymbol{\Sigma}^2\cdot(-\boldsymbol{\Omega})\mathbf{V}^T$$

$$= \mathbf{V}\!\left(\boldsymbol{\Omega}\boldsymbol{\Sigma}^2 + \delta(\boldsymbol{\Sigma}^2) - \boldsymbol{\Sigma}^2\boldsymbol{\Omega}\right)\!\mathbf{V}^T$$

---

**左右两边令等**，左乘 $\mathbf{V}^T$、右乘 $\mathbf{V}$（正交矩阵消去）：

$$\mathbf{M}^T\boldsymbol{\Sigma} + \boldsymbol{\Sigma}\mathbf{M} = \boldsymbol{\Omega}\boldsymbol{\Sigma}^2 + \delta(\boldsymbol{\Sigma}^2) - \boldsymbol{\Sigma}^2\boldsymbol{\Omega}$$

**取对角元素** $(i,i)$。注意：
- $\boldsymbol{\Sigma} = \text{diag}(\sigma_1,\sigma_2,\sigma_3)$ 是对角矩阵
- $(\mathbf{M}^T\boldsymbol{\Sigma})_{ii} = M_{ii}\sigma_i$，$(\boldsymbol{\Sigma}\mathbf{M})_{ii} = \sigma_i M_{ii}$，所以左边第 $(i,i)$ 元素 $= 2\sigma_i M_{ii}$
- $(\boldsymbol{\Omega}\boldsymbol{\Sigma}^2)_{ii} = \Omega_{ii}\sigma_i^2 = 0$（因为 $\Omega_{ii}=0$），同理 $(\boldsymbol{\Sigma}^2\boldsymbol{\Omega})_{ii} = 0$
- $\delta(\boldsymbol{\Sigma}^2)_{ii} = \delta(\sigma_i^2) = 2\sigma_i\,\delta\sigma_i$

所以：

$$2\sigma_i M_{ii} = 2\sigma_i\,\delta\sigma_i$$

$$\implies \delta\sigma_i = M_{ii} = (\mathbf{U}^T \delta\mathbf{F}\, \mathbf{V})_{ii} = \mathbf{u}_i^T \, \delta\mathbf{F} \, \mathbf{v}_i$$

其中 $\mathbf{u}_i, \mathbf{v}_i$ 分别是 $\mathbf{U}, \mathbf{V}$ 的第 $i$ 列。将此代入：

$$\delta\Psi = \sum_i \frac{\partial\Psi}{\partial\sigma_i} \, \underbrace{\mathbf{u}_i^T \, \delta\mathbf{F} \, \mathbf{v}_i}_{\text{标量}}$$

每一项 $\mathbf{u}_i^T \delta\mathbf{F}\,\mathbf{v}_i$ 是标量。标量等于自身的 trace，再利用 trace 的循环性质 $\text{tr}(\mathbf{a}^T\mathbf{B}\mathbf{c}) = \text{tr}(\mathbf{c}\mathbf{a}^T\mathbf{B})$：

$$\mathbf{u}_i^T \delta\mathbf{F}\,\mathbf{v}_i = \text{tr}(\mathbf{v}_i\mathbf{u}_i^T \delta\mathbf{F}) = \text{tr}\!\left[(\mathbf{u}_i\mathbf{v}_i^T)^T \delta\mathbf{F}\right]$$

> 最后一步：$\mathbf{v}_i\mathbf{u}_i^T = (\mathbf{u}_i\mathbf{v}_i^T)^T$。

求和后：

$$\delta\Psi = \text{tr}\!\left[\left(\sum_i \frac{\partial\Psi}{\partial\sigma_i} \, \mathbf{u}_i \mathbf{v}_i^T\right)^T \delta\mathbf{F}\right]$$

**比较两种表达式提取 $\mathbf{P}$**：回顾 PK1 应力的定义（§1.5 开头）：

$$\delta\Psi = \text{tr}(\mathbf{P}^T\,\delta\mathbf{F})$$

上面的 SVD 推导给出了：

$$\delta\Psi = \text{tr}\!\left[\left(\sum_i \frac{\partial\Psi}{\partial\sigma_i}\,\mathbf{u}_i\mathbf{v}_i^T\right)^T \delta\mathbf{F}\right]$$

两式对**任意** $\delta\mathbf{F}$ 都成立 → $\text{tr}$ 内被转置的矩阵必须相等（这就像 $\mathbf{a}^T\mathbf{v} = \mathbf{b}^T\mathbf{v}$ 对任意 $\mathbf{v}$ 成立则 $\mathbf{a}=\mathbf{b}$，只是从向量推广到了矩阵的 Frobenius 内积）：

$$\mathbf{P} = \sum_i \frac{\partial\Psi}{\partial\sigma_i} \, \mathbf{u}_i \mathbf{v}_i^T$$

**写成矩阵形式**：$\mathbf{U} = [\mathbf{u}_1,\mathbf{u}_2,\mathbf{u}_3]$，$\mathbf{V} = [\mathbf{v}_1,\mathbf{v}_2,\mathbf{v}_3]$，设 $d_i = \frac{\partial\Psi}{\partial\sigma_i}$。

$$\mathbf{U}\,\text{diag}(d_1,d_2,d_3)\,\mathbf{V}^T = [d_1\mathbf{u}_1,\;d_2\mathbf{u}_2,\;d_3\mathbf{u}_3]\begin{pmatrix}\mathbf{v}_1^T\\\mathbf{v}_2^T\\\mathbf{v}_3^T\end{pmatrix} = \sum_i d_i\,\mathbf{u}_i\mathbf{v}_i^T$$

因此：

$$\boxed{\mathbf{P} = \mathbf{U} \, \text{diag}\!\left(\frac{\partial\Psi}{\partial\sigma}\right) \mathbf{V}^T}$$

> **两种计算路径**：有些材料模型（如 Neo-Hookean）的 $\mathbf{P}$ 有简洁的 $\mathbf{F}$ 闭式表达 $\mathbf{P} = \mu(\mathbf{F} - \mathbf{F}^{-T}) + \lambda\ln J\cdot\mathbf{F}^{-T}$，可以直接计算而不经过 $\sigma$。而 Fixed Corotational 等模型则更适合通过 $\sigma \to \mathbf{U}\,\text{diag}(\partial\Psi/\partial\sigma)\,\mathbf{V}^T$ 来计算。

**Step 3：从 $\mathbf{P}$ 到 $\partial E / \partial\mathbf{x}$（内力向量）**

单个单元的弹性势能为 $E_e = \Psi_e \cdot V_e$（能量密度 × 参考体积）。我们需要将 PK1 应力 $\mathbf{P}$ 转化为对顶点坐标 $\mathbf{x}$ 的导数。

回顾变形梯度的构造：

$$\mathbf{F} = \mathbf{D}_s \cdot \mathbf{D}_m^{-1}$$

其中 $\mathbf{D}_s$ 是当前构型的边矩阵。对于 3D 四面体，设四个顶点为 $\mathbf{x}_0, \mathbf{x}_1, \mathbf{x}_2, \mathbf{x}_3$：

$$\mathbf{D}_s = [\mathbf{x}_1 - \mathbf{x}_0 \;\;|\;\; \mathbf{x}_2 - \mathbf{x}_0 \;\;|\;\; \mathbf{x}_3 - \mathbf{x}_0]$$

记 $\mathbf{A} = \mathbf{D}_m^{-1}$（代码中的 `restTriInv`，是 $3\times 3$ 常数矩阵），则：

$$\mathbf{F} = \mathbf{D}_s \cdot \mathbf{A}$$

**展开 $\mathbf{F}$ 的分量表达式**。$\mathbf{D}_s$ 是 $3\times 3$ 矩阵，第 $j$ 列是 $\mathbf{x}_j - \mathbf{x}_0$（$j=1,2,3$），所以：

$$(D_s)_{ik} = (x_k)_i - (x_0)_i$$

其中 $i$ 是空间分量（$x,y,z$），$k$ 是列索引。矩阵乘法 $\mathbf{F} = \mathbf{D}_s \mathbf{A}$ 的分量为：

$$F_{il} = \sum_{k=1}^{3} (D_s)_{ik} \cdot A_{kl} = \sum_{k=1}^{3} \left[(x_k)_i - (x_0)_i\right] A_{kl}$$

**对顶点 $\mathbf{x}_j$（$j=1,2,3$）求导**。$(x_j)_i$ 只出现在 $(D_s)_{ij} = (x_j)_i - (x_0)_i$ 中（$k=j$ 那一项），所以：

$$\frac{\partial F_{il}}{\partial (x_j)_i} = A_{jl}$$

注意：只有**同一行** $i$ 有贡献。$(x_j)_i$ 是 $\mathbf{x}_j$ 的第 $i$ 个空间分量（如 $x,y,z$），它只影响 $\mathbf{F}$ 的第 $i$ 行。

**用链式法则求梯度**。$E_e = V_e \cdot \Psi(\mathbf{F})$，对 $(x_j)_i$ 求导：

$$\frac{\partial E_e}{\partial (x_j)_i} = V_e \sum_{l,m} \underbrace{\frac{\partial \Psi}{\partial F_{lm}}}_{= P_{lm}} \cdot \frac{\partial F_{lm}}{\partial (x_j)_i}$$

由于 $\frac{\partial F_{lm}}{\partial (x_j)_i}$ 仅当 $l = i$ 时非零（等于 $A_{jm}$），求和中 $l$ 只取 $i$：

$$\frac{\partial E_e}{\partial (x_j)_i} = V_e \sum_{m} P_{im} \cdot A_{jm} = V_e \cdot (\mathbf{P} \text{ 的第 } i \text{ 行}) \cdot (\mathbf{A} \text{ 的第 } j \text{ 行})^T$$

> 这里 $\sum_m P_{im} A_{jm}$ 就是两个行向量的**点积**。

把三个空间分量 $i = 1,2,3$ 组装成一个向量：

$$\frac{\partial E_e}{\partial \mathbf{x}_j} = \begin{pmatrix} \sum_m P_{1m} A_{jm} \\ \sum_m P_{2m} A_{jm} \\ \sum_m P_{3m} A_{jm} \end{pmatrix} \cdot V_e$$

这恰好就是矩阵乘法 $\mathbf{P} \cdot \mathbf{a}_j$，其中 $\mathbf{a}_j = (A_{j1}, A_{j2}, A_{j3})^T$ 是 $\mathbf{A}$ 的第 $j$ 行转置为列向量：

$$\boxed{\frac{\partial E_e}{\partial \mathbf{x}_j} = V_e \cdot \mathbf{P} \cdot \mathbf{a}_j} \quad (j = 1,2,3)$$

> **验证维度**：$\mathbf{P}$ 是 $3\times 3$，$\mathbf{a}_j$ 是 $3\times 1$，结果是 $3\times 1$（三维力向量）。✓

**对于顶点 $\mathbf{x}_0$（基准点）**。$\mathbf{x}_0$ 出现在 $\mathbf{D}_s$ 的**每一列**中（$(D_s)_{ik} = (x_k)_i - (x_0)_i$），因此：

$$\frac{\partial F_{il}}{\partial (x_0)_i} = \frac{\partial}{\partial (x_0)_i}\sum_k \left[(x_k)_i - (x_0)_i\right]A_{kl} = -\sum_{k=1}^{3} A_{kl}$$

与上面相同的链式法则推导，得到：

$$\frac{\partial E_e}{\partial (x_0)_i} = V_e \sum_m P_{im}\!\left(-\sum_k A_{km}\right) = -V_e \sum_m P_{im}\sum_k A_{km}$$

即：

$$\frac{\partial E_e}{\partial \mathbf{x}_0} = -V_e \cdot \mathbf{P} \cdot \left(\sum_{j=1}^{3}\mathbf{a}_j\right) = -\sum_{j=1}^{3}\frac{\partial E_e}{\partial \mathbf{x}_j}$$

> **物理意义**：这就是牛顿第三定律——作用在基准点上的力等于其余三个顶点所受力之和的**反向**，保证合力为零（平动不变性）。


最终，全局梯度通过**装配**（assembly）得到。

**问题**：每个单元独立计算出一个 $12\times 1$ 的局部梯度向量（4 个顶点 × 3 个空间分量）。但全局梯度是一个 $3N\times 1$ 的向量（$N$ 个顶点）。如何把所有单元的贡献合并？

**核心思想**：一个顶点可能被多个单元共享。该顶点的全局梯度 = 所有包含它的单元对它的梯度贡献之**和**：

$$\frac{\partial E}{\partial \mathbf{x}_i} = \sum_{e \ni i} \frac{\partial E_e}{\partial \mathbf{x}_i}$$

其中 $e \ni i$ 表示"遍历所有包含顶点 $i$ 的单元 $e$"。

**具体例子**：假设顶点 5 被单元 A、B、C 三个四面体共享。

- 在单元 A 中，顶点 5 是局部编号 2（即 $\mathbf{x}_2$），对应局部梯度的 `[6,7,8]` 位置
- 在单元 B 中，顶点 5 是局部编号 0（即 $\mathbf{x}_0$），对应局部梯度的 `[0,1,2]` 位置
- 在单元 C 中，顶点 5 是局部编号 1（即 $\mathbf{x}_1$），对应局部梯度的 `[3,4,5]` 位置

全局梯度的 `[15,16,17]`（即 $5\times 3$ 起始）= 这三份贡献相加。

这就是有限元中经典的**局部→全局装配**（local-to-global assembly）。

**Step 4：Hessian 的链式法则 $\partial^2\Psi/\partial\sigma^2 \to \partial\mathbf{P}/\partial\mathbf{F} \to \partial^2 E/\partial\mathbf{x}^2$**

Hessian 的推导遵循相同的链式法则结构，但多了一层：

1. **$\sigma$ 空间的 Hessian**：$\partial^2\Psi/\partial\sigma_i\partial\sigma_j$（一个 $3\times 3$ 矩阵），对奇异值直接求二阶偏导。

2. **转换到 $\mathbf{F}$ 空间**：$\partial\mathbf{P}/\partial\mathbf{F}$（一个 $9\times 9$ 的四阶张量，参见 §0.6）

   这一步比梯度复杂得多。利用 SVD 的微分理论，$\partial\mathbf{P}/\partial\mathbf{F}$ 可以分解为两部分：
   - **A 项**（对角部分）：来自 $\partial^2\Psi/\partial\sigma^2$，通过 $\mathbf{U}, \mathbf{V}$ 旋转到 $\mathbf{F}$ 空间
   - **B 项**（非对角部分）：来自 $\partial\Psi/\partial\sigma$ 和奇异值的耦合项，涉及 $(\sigma_i \pm \sigma_j)$ 的组合

3. **转换到 $\mathbf{x}$ 空间**：利用 §0.6 的"三明治"公式，对 $\partial\mathbf{P}/\partial\mathbf{F}$ 施加**两次** $\partial\mathbf{F}/\partial\mathbf{x}$ 的链式法则：

   $$\frac{\partial^2 E_e}{\partial\mathbf{x}^2} = V_e \cdot \left(\frac{\partial\mathbf{F}}{\partial\mathbf{x}}\right)^T \frac{\partial\mathbf{P}}{\partial\mathbf{F}} \left(\frac{\partial\mathbf{F}}{\partial\mathbf{x}}\right)$$

   这里两次施加 $\partial\mathbf{F}/\partial\mathbf{x}$（即 $\mathbf{A} = \mathbf{D}_m^{-1}$ 的线性映射），将 $9\times 9$ 的 $\partial\mathbf{P}/\partial\mathbf{F}$ 变换为 $12\times 12$ 的单元 Hessian。

#### Step 4 前先分清 4 件事

如果你读到这里已经开始觉得“符号太多，层次混在一起了”，这是正常的。A+B 分解真正难的地方不是某一步计算，而是**同时有三个空间、三种基、三类矩阵在切换**。先把下面四件事钉死，再看 Step 4a–4f 会顺很多。

**第 1 件事：我们到底在对什么求导？**

这一段目标不是直接求顶点 Hessian，而是先求

$$
\frac{\partial \operatorname{vec}(\mathbf{P})}{\partial \operatorname{vec}(\mathbf{F})}.
$$

所以当前研究对象在 **$\mathbf{F}$ 空间**，不是顶点空间，也不是奇异值空间。

可以把整条链分成三层：

$$
\boldsymbol{\sigma}
\quad\longrightarrow\quad
\mathbf{F}
\quad\longrightarrow\quad
\mathbf{x}.
$$

其中：

- 材料模型子类提供的是
  $$
  \frac{\partial\Psi}{\partial\boldsymbol{\sigma}},
  \qquad
  \frac{\partial^2\Psi}{\partial\boldsymbol{\sigma}^2}
  $$
- A+B 分解负责把它们变成
  $$
  \frac{\partial \operatorname{vec}(\mathbf{P})}{\partial \operatorname{vec}(\mathbf{F})}
  $$
- 最后一次链式法则才把它变成
  $$
  \frac{\partial^2 E}{\partial \mathbf{x}^2}.
  $$

如果这三层没分开，后面会一直觉得“怎么突然又冒出一个 9x9 矩阵”。

**第 2 件事：A+B 分解不是把一个 9x9 矩阵随便拆成两块，而是在 SVD 坐标系里选了一组特别自然的基。**

对 $3\times 3$ 的扰动矩阵，一共有 9 个自由度。A+B 分解其实是在这 9 维空间里选了下面这组基：

1. 3 个**对角方向**
   $$
   \mathbf{e}_1\mathbf{e}_1^T,\quad
   \mathbf{e}_2\mathbf{e}_2^T,\quad
   \mathbf{e}_3\mathbf{e}_3^T
   $$
   它们对应“单独改变某个奇异值”。

2. 3 对**非对角方向**，每对张成一个二维子空间：
   $$
   (\mathbf{e}_i\mathbf{e}_j^T,\ \mathbf{e}_j\mathbf{e}_i^T), \qquad i<j.
   $$

所以：

- A 是作用在“3 个对角方向”上的 $3\times 3$ Hessian；
- B 是每个非对角二维子空间上的一个 $2\times 2$ 小块；
- 全部拼起来刚好是一个 `9x9` 的矩阵 $M$。

换句话说，A+B 分解的“块”不是按代码拍脑袋分出来的，而是按 **SVD 主轴坐标系下最自然的 9 个扰动方向** 分出来的。

**第 3 件事：为什么会有 B 块？**

很多人卡在这里，是因为直觉里默认“既然 $\Psi=\Psi(\sigma)$，那二阶导不就是 $\partial^2\Psi/\partial\sigma^2$ 吗？” 这只对**对角扰动**成立。

真正的问题是：当你给 $\mathbf{F}$ 一个非对角扰动时，它不一定是在“直接改单个奇异值”，更常见的是它会诱发 $\mathbf{U},\mathbf{V}$ 的旋转变化。也就是说：

- 对角扰动主要改变 $\sigma_i$，所以落到 A 块；
- 非对角扰动主要体现为奇异向量的耦合旋转，所以必须额外产生 B 块。

所以 B 块不是“修补项”，而是**奇异向量旋转自由度对应的真正 Hessian**。

**第 4 件事：最后的 `M` 还不是世界坐标里的 Hessian。**

Step 4c / 4d 得到的 A 块、B 块，其实都在 **SVD 坐标系**里，也就是在

$$
\widehat{\mathbf{H}} = \mathbf{U}^T d\mathbf{F}\,\mathbf{V}
$$

这个坐标系下描述扰动。

因此拼出来的 `M` 只是“主拉伸基底下的 Hessian 表示”。真正代码里要用的

$$
\frac{\partial \operatorname{vec}(\mathbf{P})}{\partial \operatorname{vec}(\mathbf{F})}
$$

还要经过一次基变换：

$$
(\mathbf{U}\otimes\mathbf{V})\,\mathbf{M}\,(\mathbf{U}\otimes\mathbf{V})^T.
$$

也就是说：

- `M` 是“谱空间 / SVD 坐标系里的 Hessian”
- `wdP_div_dF` 才是“世界坐标 / $\mathbf{F}$ 空间里的 Hessian”

如果你把这两个对象混成一个，也会一直觉得推导在跳步。

> 一个很实用的阅读策略：
>
> 1. 先只接受“`M` 是在 SVD 坐标系下写出的 Hessian”
> 2. 再接受“它由 3 个对角方向 + 3 个二维非对角子空间组成”
> 3. 然后再看 A 块从哪来、B 块从哪来
> 4. 最后才去看为什么要乘 $(\mathbf{U}\otimes\mathbf{V})$
>
> 这样比一口气盯着最终公式更容易理解。

#### Step 4a：为什么单有 $\partial^2\Psi/\partial\sigma^2$ 还不够？

梯度阶段我们已经得到

$$\mathbf{P} = \mathbf{U}\,\text{diag}\!\left(\frac{\partial\Psi}{\partial\boldsymbol{\sigma}}\right)\mathbf{V}^T.$$

如果只看这个式子，很容易误以为"再求一次导数"只需要对 $\partial\Psi/\partial\sigma_i$ 再求导即可。但这里有一个关键区别：

- $\frac{\partial\Psi}{\partial\boldsymbol{\sigma}}$ 会随 $\mathbf{F}$ 改变
- $\mathbf{U}, \mathbf{V}$ 也会随 $\mathbf{F}$ 改变

所以对 $\mathbf{P}$ 求微分时，必须同时对这三部分求导。这正是 A+B 分解要解决的问题：把

$$
\frac{\partial^2\Psi}{\partial\boldsymbol{\sigma}^2}
\quad\Longrightarrow\quad
\frac{\partial\mathbf{P}}{\partial\mathbf{F}}
$$

中"奇异值本身的变化"和"奇异向量旋转的变化"分开整理。

#### Step 4b：先把扰动搬到 SVD 坐标系

设

$$
\mathbf{F} = \mathbf{U}\boldsymbol{\Sigma}\mathbf{V}^T,
\qquad
\boldsymbol{\Sigma} = \text{diag}(\sigma_1,\sigma_2,\sigma_3).
$$

对它取微分，使用 §0.7 里的**乘积法则** $d(\mathbf{AB}) = d\mathbf{A}\cdot\mathbf{B} + \mathbf{A}\cdot d\mathbf{B}$：

$$
d\mathbf{F}
= d\mathbf{U}\,\boldsymbol{\Sigma}\mathbf{V}^T
+ \mathbf{U}\,d\boldsymbol{\Sigma}\,\mathbf{V}^T
+ \mathbf{U}\,\boldsymbol{\Sigma}\,d\mathbf{V}^T.
$$

左乘 $\mathbf{U}^T$、右乘 $\mathbf{V}$，得

$$
\mathbf{U}^T d\mathbf{F}\,\mathbf{V}
= \mathbf{U}^T d\mathbf{U}\,\boldsymbol{\Sigma}
+ d\boldsymbol{\Sigma}
+ \boldsymbol{\Sigma}\,d\mathbf{V}^T\mathbf{V}.
$$

现在用到 §0.4 的**正交矩阵微分公式**：

$$
\boldsymbol{\Omega}_U = \mathbf{U}^T d\mathbf{U},
\qquad
\boldsymbol{\Omega}_V = \mathbf{V}^T d\mathbf{V},
$$

它们都是反对称矩阵，因此

$$
d\mathbf{V}^T\mathbf{V} = -\mathbf{V}^T d\mathbf{V} = -\boldsymbol{\Omega}_V.
$$

于是得到 SVD 微分的核心关系：

$$
\boxed{
\widehat{\mathbf{H}}
:= \mathbf{U}^T d\mathbf{F}\,\mathbf{V}
= \boldsymbol{\Omega}_U \boldsymbol{\Sigma}
+ d\boldsymbol{\Sigma}
- \boldsymbol{\Sigma}\boldsymbol{\Omega}_V
}
$$

这个式子很重要，因为它把任意的 $\mathbf{F}$ 扰动搬到了**主拉伸坐标系**里。后面所有 A+B 分解，都是在分析 $\widehat{\mathbf{H}}$ 的不同分量。

#### Step 4c：对角分量给出 A 块

看上式的对角元素。由于 §0.4 已经说明反对称矩阵的对角线恒为 0，所以

$$
(\boldsymbol{\Omega}_U \boldsymbol{\Sigma})_{ii}
= (\boldsymbol{\Sigma}\boldsymbol{\Omega}_V)_{ii}
= 0.
$$

因此

$$
d\sigma_i = (d\boldsymbol{\Sigma})_{ii} = \big(\mathbf{u}_i^T d\mathbf{F}\,\mathbf{v}_i\big).
$$

这一步直接用了：

- §0.4：$\mathbf{U}^T d\mathbf{U}$、$\mathbf{V}^T d\mathbf{V}$ 反对称
- §0.7：乘积法则

于是对于一个各向同性材料 $\Psi(\mathbf{F}) = \hat{\Psi}(\boldsymbol{\sigma})$，其二阶变分中由奇异值本身引起的部分是

$$
\sum_{i,j}
\frac{\partial^2\Psi}{\partial\sigma_i\partial\sigma_j}
d\sigma_i\,d\sigma_j.
$$

这就是 A 块：

$$
\mathbf{A} = \frac{\partial^2\Psi}{\partial\boldsymbol{\sigma}^2}
\in \mathbb{R}^{3\times 3}.
$$

物理上它描述的是：**主拉伸量 $\sigma_i$ 自己变大或变小时，材料能量曲率有多大**。这和普通标量 Hessian 最接近，是最容易理解的一部分。

#### Step 4d：非对角分量给出 B 块

真正困难的是 $\widehat{\mathbf{H}}$ 的非对角元素。对 $i\neq j$，由

$$
\widehat{\mathbf{H}}
= \boldsymbol{\Omega}_U \boldsymbol{\Sigma}
+ d\boldsymbol{\Sigma}
- \boldsymbol{\Sigma}\boldsymbol{\Omega}_V
$$

并注意 $d\boldsymbol{\Sigma}$ 只有对角元非零，可得

$$
\widehat{H}_{ij}
= (\Omega_U)_{ij}\sigma_j - \sigma_i(\Omega_V)_{ij},
$$

$$
\widehat{H}_{ji}
= -(\Omega_U)_{ij}\sigma_i + \sigma_j(\Omega_V)_{ij}.
$$

这说明：一个非对角扰动并不会直接改变某个单独的 $\sigma_i$，而是会诱发 $\mathbf{U},\mathbf{V}$ 的**耦合旋转**。所以在 Hessian 里，非对角方向不再由 $3\times 3$ 的 $\partial^2\Psi/\partial\sigma^2$ 控制，而是形成每对 $(i,j)$ 对应的一个 $2\times 2$ 小块。

更方便的看法是，把这对非对角基向量改写成对称/反对称组合：

$$
\mathbf{E}_{ij}^{+} = \frac{1}{\sqrt{2}}(\mathbf{e}_i\mathbf{e}_j^T + \mathbf{e}_j\mathbf{e}_i^T),
\qquad
\mathbf{E}_{ij}^{-} = \frac{1}{\sqrt{2}}(\mathbf{e}_i\mathbf{e}_j^T - \mathbf{e}_j\mathbf{e}_i^T).
$$

在这个二维子空间里，Hessian 的作用可以写成一个 $2\times 2$ 矩阵

$$
\mathbf{B}_{ij}
= \begin{pmatrix}
\alpha_{ij} + \beta_{ij} & \alpha_{ij} - \beta_{ij} \\
\alpha_{ij} - \beta_{ij} & \alpha_{ij} + \beta_{ij}
\end{pmatrix}.
$$

其中：

- $\alpha_{ij}$ 是材料相关项，由具体模型决定
- $\beta_{ij}$ 是通用的谱几何项，来自奇异向量旋转的贡献

在 IPC 这份实现里，$\beta_{ij}$ 采用

$$
\beta_{ij}
= \frac{\partial\Psi/\partial\sigma_i + \partial\Psi/\partial\sigma_j}{2(\sigma_i + \sigma_j)}.
$$

如果 $\sigma_i + \sigma_j$ 很小，代码会做 $\epsilon$ 截断，避免数值发散。

这一步背后的数学预备是：

- §0.4：正交矩阵微分，把 $d\mathbf{U},d\mathbf{V}$ 变成反对称自由度
- §0.6：把 $\partial\mathbf{P}/\partial\mathbf{F}$ 看成 $9\times 9$ 的矩阵，而不是抽象四阶张量
- §0.5：二阶链式法则，告诉我们 Hessian 的来源既有"内层标量函数的曲率"，也有"坐标变换本身的变化"

这里 A 对应前者，B 则对应后者在谱坐标中的具体展开。

#### Step 4e：A+B 组合成 $\partial\mathbf{P}/\partial\mathbf{F}$

将对角方向的 A 块和每对 $(i,j)$ 的 B 块放在一起，就得到旋转坐标系中的分块矩阵 $\mathbf{M}$：

$$
\frac{\partial\mathbf{P}}{\partial\mathbf{F}}
= (\mathbf{U}\otimes\mathbf{V})\,\mathbf{M}\,(\mathbf{U}\otimes\mathbf{V})^T.
$$

3D 时，$\mathbf{M}$ 是一个 $9\times 9$ 的稀疏分块矩阵：

$$
\mathbf{M} = \begin{pmatrix}
A_{11} & 0 & 0 & A_{12} & 0 & 0 & A_{13} & 0 & 0 \\
0 & B^{01}_+ & 0 & B^{01}_- & 0 & 0 & 0 & 0 & 0 \\
0 & 0 & B^{20}_+ & 0 & 0 & 0 & B^{20}_- & 0 & 0 \\
0 & B^{01}_- & 0 & B^{01}_+ & 0 & 0 & 0 & 0 & 0 \\
A_{21} & 0 & 0 & A_{22} & 0 & 0 & A_{23} & 0 & 0 \\
0 & 0 & 0 & 0 & B^{12}_+ & 0 & B^{12}_- & 0 & 0 \\
0 & 0 & B^{20}_- & 0 & 0 & 0 & B^{20}_+ & 0 & 0 \\
0 & 0 & 0 & 0 & B^{12}_- & 0 & B^{12}_+ & 0 & 0 \\
A_{31} & 0 & 0 & A_{32} & 0 & 0 & A_{33} & 0 & 0
\end{pmatrix},
$$

其中

$$
A_{ij} = \frac{\partial^2\Psi}{\partial\sigma_i\partial\sigma_j},
\qquad
B^{ij}_{\pm} = \alpha_{ij} \pm \beta_{ij}.
$$

**怎么读这个结构？**

- 3 个主伸缩方向 $\mathbf{u}_i\mathbf{v}_i^T$ 组成一个 $3\times 3$ 的 A 块
- 每对非对角方向 $(i,j)$ 组成一个 $2\times 2$ 的 B 块
- 因此整个 $9\times 9$ Hessian 在谱坐标里是**块对角的**

这正是代码能分别对 A 块和每个 B 块做 SPD 投影的原因。

#### Step 4f：最后再用一次线性链式法则回到顶点空间

一旦得到了 $\partial\mathbf{P}/\partial\mathbf{F}$，剩下的步骤反而又变简单了。因为 $\mathbf{F}(\mathbf{x})$ 对顶点坐标是线性的，所以 §0.5、§0.6 中的 Hessian 链式法则退化成纯粹的"三明治"形式：

$$
\boxed{
\frac{\partial^2 E_e}{\partial\mathbf{x}^2}
= V_e
\left(\frac{\partial\mathbf{F}}{\partial\mathbf{x}}\right)^T
\frac{\partial\mathbf{P}}{\partial\mathbf{F}}
\left(\frac{\partial\mathbf{F}}{\partial\mathbf{x}}\right)
}
$$

所以整个 Step 4 的逻辑可以概括为：

$$
\frac{\partial^2\Psi}{\partial\boldsymbol{\sigma}^2}
\xrightarrow[\text{SVD 微分，§0.4 + §0.7}]{}\;
\frac{\partial\mathbf{P}}{\partial\mathbf{F}}
\xrightarrow[\text{线性链式法则，§0.5 + §0.6}]{}\;
\frac{\partial^2 E_e}{\partial\mathbf{x}^2}.
$$

#### 用 $\mathbf{F} = \mathbf{X}\mathbf{G}$ 重写 Step 3 和 Step 4

上面的推导已经足够正确，但还有一种更紧凑、也更适合 Hessian 推导的写法。

把单元四个顶点按列排成矩阵

$$
\mathbf{X}
=
\begin{bmatrix}
\mathbf{x}_0 & \mathbf{x}_1 & \mathbf{x}_2 & \mathbf{x}_3
\end{bmatrix}
\in \mathbb{R}^{3\times 4}.
$$

再定义差分矩阵

$$
\mathbf{M}
=
\begin{bmatrix}
-1 & -1 & -1 \\
1 & 0 & 0 \\
0 & 1 & 0 \\
0 & 0 & 1
\end{bmatrix}
\in \mathbb{R}^{4\times 3},
$$

那么

$$
\mathbf{X}\mathbf{M}
=
\begin{bmatrix}
\mathbf{x}_1-\mathbf{x}_0 &
\mathbf{x}_2-\mathbf{x}_0 &
\mathbf{x}_3-\mathbf{x}_0
\end{bmatrix}
=
\mathbf{D}_s.
$$

因此变形梯度可以写成

$$
\mathbf{F}
=
\mathbf{X}\mathbf{M}\mathbf{A}.
$$

因为 $\mathbf{M}$ 和 $\mathbf{A}=\mathbf{D}_m^{-1}$ 都是常数矩阵，我们把它们合并成一个 $4\times 3$ 的**离散梯度算子**

$$
\boxed{
\mathbf{G} = \mathbf{M}\mathbf{A}
}
$$

于是

$$
\boxed{
\mathbf{F} = \mathbf{X}\mathbf{G}.
}
$$

这个写法和 Step 3 完全一致，但把“哪个顶点以什么权重进入 $\mathbf{F}$”压缩成了一张矩阵。特别地：

1. $\mathbf{G}$ 的第 1 到 3 行分别就是前面出现过的 $\mathbf{a}_1^T,\mathbf{a}_2^T,\mathbf{a}_3^T$
2. $\mathbf{G}$ 的第 0 行恰好是 $-(\mathbf{a}_1^T+\mathbf{a}_2^T+\mathbf{a}_3^T)$

这正是 Step 3 中“$\mathbf{x}_0$ 的贡献等于另外三个顶点贡献之和的相反数”的矩阵化写法。

对 $\mathbf{F}=\mathbf{X}\mathbf{G}$ 取全微分：

$$
d\mathbf{F} = (d\mathbf{X})\mathbf{G}.
$$

如果继续用矩阵微分与迹，梯度推导已经足够；但当我们要写 Hessian 时，向量化会更干净。利用恒等式

$$
\operatorname{vec}(\mathbf{A}\mathbf{B}\mathbf{C})
=
(\mathbf{C}^T\otimes \mathbf{A})\operatorname{vec}(\mathbf{B}),
$$

令 $\mathbf{A}=\mathbf{I}_3,\ \mathbf{B}=d\mathbf{X},\ \mathbf{C}=\mathbf{G}$，就得到

$$
\operatorname{vec}(d\mathbf{F})
=
(\mathbf{G}^T\otimes \mathbf{I}_3)\operatorname{vec}(d\mathbf{X}).
$$

记

$$
\mathbf{f}=\operatorname{vec}(\mathbf{F})\in\mathbb{R}^9,
\qquad
\mathbf{x}=\operatorname{vec}(\mathbf{X})\in\mathbb{R}^{12},
$$

则几何 Jacobian 可以直接写成

$$
\boxed{
\frac{\partial \mathbf{f}}{\partial \mathbf{x}}
=
\mathbf{G}^T\otimes \mathbf{I}_3
}
\in \mathbb{R}^{9\times 12}.
$$

于是单元 Hessian 的三明治公式变成

$$
\boxed{
\mathbf{K}_e
=
V_e
\left(\frac{\partial \mathbf{f}}{\partial \mathbf{x}}\right)^T
\frac{\partial \operatorname{vec}(\mathbf{P})}{\partial \operatorname{vec}(\mathbf{F})}
\left(\frac{\partial \mathbf{f}}{\partial \mathbf{x}}\right)
}
$$

也就是

$$
\boxed{
\mathbf{K}_e
=
V_e
\left(\mathbf{G}\otimes \mathbf{I}_3\right)
\mathcal{H}_{\mathbf{F}}
\left(\mathbf{G}^T\otimes \mathbf{I}_3\right),
\qquad
\mathcal{H}_{\mathbf{F}}
=
\frac{\partial \operatorname{vec}(\mathbf{P})}{\partial \operatorname{vec}(\mathbf{F})}.
}
$$

这就是 Step 4 的另一种现代写法。它把刚度矩阵拆成了两部分：

1. 中间的 $\mathcal{H}_{\mathbf{F}}$ 只描述**材料非线性**
2. 两边的 $\mathbf{G}\otimes \mathbf{I}_3$ 只描述**单元几何映射**

如果以后进入时间积分或增量势能，只需把 $V_e$ 换成统一权重 $w = \text{coef}\cdot V_e$，公式结构完全不变。

> **重要注记**：这个写法在理论上极其优雅，但工程实现时通常不会显式构造整个 Kronecker 积矩阵，而是按 $3\times 3$ block 或算子形式去做乘法。这样和当前代码里的两次几何映射完全等价，但内存和常数更小。

**总结：完整链式法则图**

```
  Ψ(σ₁,σ₂,σ₃)         ← 各向同性材料模型，只依赖奇异值
       │
  ∂Ψ/∂σᵢ               ← Step 1: 对奇异值直接求导
       │
       │  σᵢ = SVD(F)ᵢ  → 利用 δσᵢ = uᵢᵀ·δF·vᵢ
       ↓
  P = U·diag(∂Ψ/∂σ)·Vᵀ ← Step 2: SVD 旋转回 F 空间
       │
       │  F = Ds·A       → 利用 ∂F/∂xⱼ 的线性关系
       ↓
  ∂E/∂xⱼ = Vₑ·P·aⱼ     ← Step 3: 通过 Dm⁻¹ 映射到顶点
       │
       │  装配：Σ_{e∋i}
       ↓
  全局梯度 ∂E/∂x         ← 所有单元贡献的叠加
```

---

## 二、代码架构与公式对应

> **阅读指南**：本节对应 §一 的全部理论。先从系统架构理解代码的整体设计，然后沿着计算链路 $\mathbf{x} \to \mathbf{F} \to \text{SVD} \to \Psi \to \mathbf{P} \to \partial E/\partial\mathbf{x} \to \partial^2 E/\partial\mathbf{x}^2$ 逐段解读代码，并映射回 §一 的公式。

### 2.1 系统架构总览

#### 类层次结构

```
Energy<dim>  (通用抽象基类，Energy.hpp)
 │
 │  定义真正通用的顶层接口：
 │  ├── computeEnergyVal()   →  全局能量
 │  ├── computeGradient()    →  全局梯度
 │  ├── computeHessian()     →  全局 Hessian
 │  └── checkGradient()/checkHessian() → 通用有限差分验证
 │
 └── IsotropicEnergy<dim>  (各向同性谱材料基类，IsotropicEnergy.hpp)
    │
    │  定义完整的谱材料计算框架（Template Method 模式）：
    │  ├── computeEnergyValBySVD()  →  计算 E = Σ Ψᵢ · Vᵢ
    │  ├── computeGradientByPK()    →  计算 ∂E/∂x（内力）
    │  ├── computeHessianByPK()     →  计算 ∂²E/∂x²（刚度矩阵）
    │  ├── compute_dE_div_dF()      →  默认用 U diag(dE/dσ) Vᵀ 得到 P
    │  └── compute_dP_div_dF()      →  统一 A+B 分解
    │
    │  具体材料子类只需实现 4 个"小"函数：
    │  ├── compute_E()              →  Ψ(σ₁,σ₂,σ₃)
    │  ├── compute_dE_div_dsigma()  →  ∂Ψ/∂σ              (§1.6 Step 1)
    │  ├── compute_d2E_div_dsigma2()→  ∂²Ψ/∂σ²             (§1.6 Step 4)
    │  └── compute_BLeftCoef()      →  B 块材料系数
    │
    ├── NeoHookeanEnergy<dim>       (NeoHookeanEnergy.cpp)
    └── FixedCoRotEnergy<dim>       (FixedCoRotEnergy.cpp)
```

**设计要点**：现在是 `Energy` 负责“通用能量接口”，`IsotropicEnergy` 负责“各向同性谱材料的 SVD 链路”。因此子类真正只在**奇异值空间**中工作；$\mathbf{P}=\partial\Psi/\partial\mathbf{F}$ 已经不再需要每个材料自己重复实现。

#### 计算管线与代码函数对应

```
顶点位置 x
    │
    ↓  构建 Ds，计算 F = Ds·Dm⁻¹    ──→  IglUtils::computeDeformationGradient()
    │
变形梯度 F
    │
    ↓  SVD: F = UΣVᵀ                ──→  AutoFlipSVD.hpp
    │
奇异值 σ₁,σ₂,σ₃
    │
    ├─→ Ψ(σ)                        ──→  子类::compute_E()
    │
    ├─→ ∂Ψ/∂σ → P → ∂E/∂x          ──→  子类::compute_dE_div_dsigma()
    │                                      IsotropicEnergy::compute_dE_div_dF()
    │                                      IglUtils::dF_div_dx_mult()
    │                                      IsotropicEnergy::computeGradientByPK() [装配]
    │
    └─→ ∂²Ψ/∂σ² → ∂P/∂F → ∂²E/∂x² ──→  子类::compute_d2E_div_dsigma2()
                                           IsotropicEnergy::compute_dP_div_dF()
                                           IglUtils::dF_div_dx_mult() ×2
                                           IsotropicEnergy::computeHessianByPK() [装配]
```

#### 关键数据结构（`Mesh<dim>`）

| 成员 | 类型 | 含义 | 对应公式 |
|------|------|------|----------|
| `V_rest` | $N \times 3$ 矩阵 | 参考构型顶点坐标 | $\mathbf{X}$（§1.1） |
| `V` | $N \times 3$ 矩阵 | 当前构型顶点坐标 | $\mathbf{x}$（§1.1） |
| `F` | $M \times 4$ 整数矩阵 | 四面体单元的顶点索引 | 连接性 |
| `restTriInv` | `vector<Matrix3d>` | 每个单元的 $\mathbf{D}_m^{-1}$（预计算） | $\mathbf{A}$（§1.2） |
| `triArea` | `vector<double>` | 每个单元的参考体积 | $V_e$（§1.6） |
| `u`, `lambda` | `vector<double>` | 每个单元的 Lamé 参数 | $\mu, \lambda$（第 3 课） |
| `vFLoc` | `vector<set<pair<int,int>>>` | 每个顶点属于哪些单元及局部编号 | 装配用连接性 |

#### 基类提供的接口

```cpp
// 三件套：能量值、梯度、Hessian
virtual void computeEnergyVal(const Mesh<dim>& data, int redoSVD,
    std::vector<AutoFlipSVD<...>>& svd,    // SVD 分解结果（缓存）
    std::vector<Matrix<double,dim,dim>>& F,  // 变形梯度（缓存）
    double coef,                             // 系数（如 h² for 时间积分）
    double& energyVal) const;

virtual void computeGradient(..., Eigen::VectorXd& gradient, ...) const;
virtual void computeHessian(..., LinSysSolver<...>* linSysSolver, ...) const;
```

- `redoSVD`：是否重新计算 SVD——多次查询同一构型时可以复用
- `svd` 和 `F`：外部传入的缓存数组，避免重复分配内存
- `coef`：乘在能量前的系数（时间积分中为 $h^2$）

这里再强调一次：`coef` 一般不是材料模型内部“自然长出来”的量，而是**上层总势能记账方式**传下来的公共权重。单独看弹性能密度 $\Psi(\mathbf{F})$ 时，常可理解为 `coef = 1`；放进隐式时间积分的增量势能里时，Backward Euler 通常取 `coef = h^2`，Newmark 通常取 `coef = \beta h^2`。

#### 这些基类接口在数学上到底对应什么？

先把整条能量链写成最紧凑的形式。对第 $e$ 个四面体单元，

$$
\mathbf{F}_e(\mathbf{x}) = \mathbf{D}_{s,e}(\mathbf{x})\,\mathbf{D}_{m,e}^{-1},
\qquad
\mathbf{F}_e = \mathbf{U}_e \boldsymbol{\Sigma}_e \mathbf{V}_e^T,
\qquad
\boldsymbol{\sigma}_e = (\sigma_{e1}, \sigma_{e2}, \sigma_{e3})^T.
$$

如果材料是各向同性的，那么单元能量密度可以写成

$$
\Psi_e(\mathbf{F}_e) = \hat{\Psi}_e(\boldsymbol{\sigma}_e).
$$

于是单元总能量与全局总能量分别是

$$
E_e(\mathbf{x}) = \text{coef}\cdot V_e \cdot \Psi_e(\mathbf{F}_e(\mathbf{x})),
\qquad
E(\mathbf{x}) = \sum_{e=1}^{m} E_e(\mathbf{x}).
$$

那么三个基类接口就分别对应：

| 接口 | 数学对象 | 对应公式 |
|------|----------|----------|
| `computeEnergyVal(...)` | 标量总能量 | $E(\mathbf{x}) = \sum_e \text{coef}\,V_e\,\Psi_e(\mathbf{F}_e(\mathbf{x}))$ |
| `computeGradient(...)` | 全局梯度 / 内力的负号来源 | $\nabla_{\mathbf{x}} E(\mathbf{x})$ |
| `computeHessian(...)` | 全局刚度矩阵（或其能量 Hessian 形式） | $\nabla_{\mathbf{x}}^2 E(\mathbf{x})$ |

更具体地说：

1. `computeEnergyVal` 做的是“把所有单元的标量能量加起来”
2. `computeGradient` 做的是“对每个单元先求 $\partial E_e/\partial \mathbf{x}_e$，再装配到全局自由度”
3. `computeHessian` 做的是“对每个单元先求 $\partial^2 E_e/\partial \mathbf{x}_e^2$，再装配到全局稀疏矩阵”

几个参数也可以直接和公式对上：

| 参数 | 数学含义 | 为什么需要它 |
|------|----------|--------------|
| `F[e]` | 第 $e$ 个单元的 $\mathbf{F}_e$ | 后续 $\Psi(\mathbf{F})$、$\mathbf{P}=\partial\Psi/\partial\mathbf{F}$、Hessian 都要用 |
| `svd[e]` | 第 $e$ 个单元的 $\mathbf{U}_e,\boldsymbol{\Sigma}_e,\mathbf{V}_e$ | 各向同性材料通常先在奇异值空间计算，再映回 $\mathbf{F}$ 空间 |
| `redoSVD` | “当前这次查询是否需要重新算 $\mathbf{F}_e$ 和 SVD” | 同一构型上连续查能量/梯度/Hessian 时可以复用谱分解 |
| `coef` | 整个弹性能前面的统一权重 | 裸弹性能时常取 $1$，时间积分里常取 $h^2$ |

因此，基类三件套其实就是把

$$
\Psi(\mathbf{F})
\;\longrightarrow\;
E(\mathbf{x})
\;\longrightarrow\;
\nabla_{\mathbf{x}}E
\;\longrightarrow\;
\nabla_{\mathbf{x}}^2 E
$$

这条链路封装成了统一接口。

#### `IsotropicEnergy` 要求子类提供的谱接口

```cpp
virtual void compute_E(const Vector<dim>& singularValues,
    double u, double lambda, double& E) const;
    // Ψ(σ₁, σ₂, σ₃) — 能量密度

virtual void compute_dE_div_dsigma(const Vector<dim>& singularValues,
    double u, double lambda, Vector<dim>& dE_div_dsigma) const;
    // ∂Ψ/∂σ — 一阶导

virtual void compute_d2E_div_dsigma2(const Vector<dim>& singularValues,
    double u, double lambda, Matrix<dim,dim>& d2E_div_dsigma2) const;
    // ∂²Ψ/∂σ² — 二阶导

virtual void compute_BLeftCoef(const Vector<dim>& singularValues,
    double u, double lambda, Vector<dim*(dim - 1)/2>& BLeftCoef) const;
    // B 块材料系数
```

#### 子类接口和公式的逐项对应

子类真正负责的是“材料模型本身”，也就是回答：给定一个单元的变形状态，能量密度和它的导数到底是多少。

| 子类接口 | 数学层级 | 返回的对象 | 对应公式 |
|----------|----------|------------|----------|
| `compute_E(singularValues, u, lambda, E)` | 能量密度 | 标量 | $\Psi(\mathbf{F}) = \hat{\Psi}(\boldsymbol{\sigma})$ |
| `compute_dE_div_dsigma(...)` | 奇异值空间一阶导 | 3 维向量 | $\frac{\partial \hat{\Psi}}{\partial \boldsymbol{\sigma}} = \left(\frac{\partial \hat{\Psi}}{\partial \sigma_1}, \frac{\partial \hat{\Psi}}{\partial \sigma_2}, \frac{\partial \hat{\Psi}}{\partial \sigma_3}\right)^T$ |
| `compute_d2E_div_dsigma2(...)` | 奇异值空间二阶导 | $3\times 3$ 矩阵 | $\frac{\partial^2 \hat{\Psi}}{\partial \boldsymbol{\sigma}^2}$ |
| `IsotropicEnergy::compute_dE_div_dF(F, svd, ...)` | 变形梯度空间一阶导 | $3\times 3$ 矩阵 | $\mathbf{P} = \frac{\partial \Psi}{\partial \mathbf{F}}$ |

这里最容易混淆的是：`compute_E` 和基类的 `computeEnergyVal` 并不是一回事。

它们的关系是：

$$
\texttt{compute\_E}
\quad\Rightarrow\quad
\Psi_e(\mathbf{F}_e)
$$

只负责**单元能量密度**；

而

$$
\texttt{computeEnergyVal}
\quad\Rightarrow\quad
E(\mathbf{x})
=
\sum_e \text{coef}\,V_e\,\Psi_e(\mathbf{F}_e(\mathbf{x}))
$$

负责把所有单元密度乘上参考体积 $V_e$、乘上统一系数 `coef`，再求和成**全局总能量**。

同理，`IsotropicEnergy::compute_dE_div_dF` 里的 `E` 也不是“总能量”的意思，而是历史命名里的 energy density；它返回的是

$$
\mathbf{P}
=
\frac{\partial \Psi}{\partial \mathbf{F}},
$$

也就是 PK1 应力，不是 $\partial E/\partial \mathbf{x}$。

把这几个接口串起来，完整的数学计算链就是：

$$
\hat{\Psi}(\boldsymbol{\sigma})
\xrightarrow{\ \partial/\partial \boldsymbol{\sigma}\ }
\frac{\partial \hat{\Psi}}{\partial \boldsymbol{\sigma}}
\xrightarrow{\ \text{谱链式法则}\ }
\mathbf{P}=\frac{\partial \Psi}{\partial \mathbf{F}}
\xrightarrow{\ \partial \mathbf{F}/\partial \mathbf{x}\ }
\frac{\partial E_e}{\partial \mathbf{x}_e}
\xrightarrow{\ \text{装配}\ }
\nabla_{\mathbf{x}} E.
$$

如果再往后走一步，就是

$$
\frac{\partial^2 \hat{\Psi}}{\partial \boldsymbol{\sigma}^2}
\xrightarrow{\ \text{谱 Hessian 映射}\ }
\frac{\partial \mathbf{P}}{\partial \mathbf{F}}
\xrightarrow{\ \partial \mathbf{F}/\partial \mathbf{x}\ }
\frac{\partial^2 E_e}{\partial \mathbf{x}_e^2}
\xrightarrow{\ \text{装配}\ }
\nabla_{\mathbf{x}}^2 E.
$$

所以这段接口的职责分工可以一句话概括：

- 子类负责“材料定律”本身：$\Psi$、$\partial\Psi/\partial\boldsymbol{\sigma}$、$\partial^2\Psi/\partial\boldsymbol{\sigma}^2$、B 块材料系数
- `IsotropicEnergy` 负责把这些谱导数旋回到 $\mathbf{F}$ 空间，再嵌回有限元和全局自由度：乘体积、乘系数、做链式法则、做装配

### 2.2 变形梯度的计算（对应 §1.2）

**代码位置**：`IglUtils::computeDeformationGradient()`

```cpp
const Matrix<double, dim, dim>& A = data.restTriInv[elemI];  // A = D_m^{-1}

const Matrix<int, 1, dim + 1>& triVInd = data.F.row(triI);   // 单元的4个顶点索引

// 构建当前构型的边矩阵 Ds
Matrix<double, dim, dim> Xt;
Xt.col(0) = (data.V.row(triVInd[1]) - data.V.row(triVInd[0])).transpose(); // x₁ - x₀
Xt.col(1) = (data.V.row(triVInd[2]) - data.V.row(triVInd[0])).transpose(); // x₂ - x₀
Xt.col(2) = (data.V.row(triVInd[3]) - data.V.row(triVInd[0])).transpose(); // x₃ - x₀

F = Xt * A;                              // F = D_s · D_m^{-1}

svd.compute(F, Eigen::ComputeFullU | Eigen::ComputeFullV);   // SVD 分解
```

**公式→代码映射**：

| §1.2 公式 | 代码 | 说明 |
|-----------|------|------|
| $\mathbf{D}_s = [\mathbf{x}_1{-}\mathbf{x}_0 \;\|\; \mathbf{x}_2{-}\mathbf{x}_0 \;\|\; \mathbf{x}_3{-}\mathbf{x}_0]$ | `Xt` | 每列是一条边向量 |
| $\mathbf{D}_m^{-1}$ | `data.restTriInv[elemI]` | **预计算并缓存**（参考构型不变） |
| $\mathbf{F} = \mathbf{D}_s \cdot \mathbf{D}_m^{-1}$ | `F = Xt * A` | 每个时间步只需更新 `Xt` |
| $\mathbf{F} = \mathbf{U}\boldsymbol{\Sigma}\mathbf{V}^T$ | `svd.compute(F)` | 使用 AutoFlipSVD |

### 2.3 AutoFlipSVD：为什么需要 "Auto-Flip"（对应 §1.5）

**核心问题**：标准 SVD 约定 $\sigma_i \geq 0$，如果 $\det(\mathbf{F}) < 0$（单元反转），负号会"藏"到 $\mathbf{U}$ 或 $\mathbf{V}$ 中。但 IPC 的能量公式需要通过 $\sigma_i$ 的符号判断反转。

**代码位置**：`AutoFlipSVD.hpp`

**3D 实现**（第 263–304 行）——不使用 Eigen 的通用迭代 SVD，而是用解析公式：

```cpp
// 1. 通过 F^T F 的特征分解得到 V 和 σ²
fastSolveEigenproblem(A.transpose() * A, lambda, V);  // Cardano 公式求三次方程根

// 2. σ = √λ
singular_values = lambda.array().sqrt();

// 3. ★ 关键 flip：如果 det(F) < 0，让最小奇异值取负
if (A.determinant() < 0)
    singular_values(2) = -singular_values(2);

// 4. U = F·V·Σ⁻¹
```

#### 这句 `fastSolveEigenproblem(F^T F, lambda, V)` 数学上在做什么？

这一步本质上利用了 SVD 的一个标准恒等式。若

$$
\mathbf{F} = \mathbf{U}\boldsymbol{\Sigma}\mathbf{V}^T,
$$

那么

$$
\mathbf{F}^T\mathbf{F}
=
(\mathbf{U}\boldsymbol{\Sigma}\mathbf{V}^T)^T
(\mathbf{U}\boldsymbol{\Sigma}\mathbf{V}^T)
=
\mathbf{V}\boldsymbol{\Sigma}^T\mathbf{U}^T\mathbf{U}\boldsymbol{\Sigma}\mathbf{V}^T
=
\mathbf{V}\boldsymbol{\Sigma}^2\mathbf{V}^T.
$$

因为 $\mathbf{U}^T\mathbf{U}=\mathbf{I}$，所以 $\mathbf{F}^T\mathbf{F}$ 的特征分解已经直接告诉我们两件事：

1. 它的特征向量就是右奇异向量 $\mathbf{V}$
2. 它的特征值就是奇异值平方 $\sigma_1^2,\sigma_2^2,\sigma_3^2$

也就是说，代码里的

```cpp
fastSolveEigenproblem(F.transpose() * F, lambda, V);
```

在数学上等价于先求

$$
\mathbf{F}^T\mathbf{F}\,\mathbf{v}_i = \lambda_i \mathbf{v}_i,
$$

然后识别出

$$
\lambda_i = \sigma_i^2,\qquad \mathbf{v}_i = \mathbf{V}_{(:,i)}.
$$

于是下一步自然就是

$$
\sigma_i = \sqrt{\lambda_i}.
$$

这也解释了为什么源码里紧接着就是：

```cpp
singular_values = lambda.array().sqrt();
```

#### Cardano 公式在这里具体解的是什么？

因为 $\mathbf{F}^T\mathbf{F}$ 是一个 $3\times 3$ **实对称矩阵**，它的特征值满足三次特征方程

$$
\det(\mathbf{F}^T\mathbf{F} - \lambda \mathbf{I}) = 0.
$$

把它展开后，会得到一个三次多项式：

$$
\lambda^3 + a\lambda^2 + b\lambda + c = 0.
$$

Cardano 公式干的事情，就是给这个三次方程写出闭式解，而不是像通用数值线性代数库那样再做一次迭代求解。

`AutoFlipSVD.hpp` 里的 `fastEigenvalues()` 用的是等价的“三角函数形式”闭式解。它先把矩阵平移成零迹形式，再构造两个标量不变量：

$$
m = \frac{\operatorname{tr}(\mathbf{A})}{3},
$$

以及与偏离球对称程度相关的 $p,q$，然后通过

$$
\phi = \frac{1}{3}\operatorname{atan2}\big(\sqrt{\max(0,p^3-q^2)},\, q\big)
$$

恢复三个实根。这就是代码里这些量的来源，见 [AutoFlipSVD.hpp](/Users/jinceyang/Desktop/codebase/IPC/src/Utils/AutoFlipSVD.hpp):166-183：

```cpp
T m = ((T)1 / 3) * (A_Sym(0, 0) + A_Sym(1, 1) + A_Sym(2, 2));
...
T p = ...
T q = ...
T phi = ((T)1 / 3) * atan2(sqrt(max((T)0, disc)), q);
...
lambda(0) = m + 2 * sqrt_p_cos;
lambda(1) = m - sqrt_p_cos - root_three_sqrt_p_sin;
lambda(2) = m - sqrt_p_cos + root_three_sqrt_p_sin;
```

所以更准确地说，注释里的“Cardano 公式求三次方程根”并不是在直接对 $\mathbf{F}$ 做 SVD，而是在对

$$
\det(\mathbf{F}^T\mathbf{F}-\lambda \mathbf{I})=0
$$

这个三次特征方程求闭式根。

#### 求出特征值后，特征向量怎么来？

`fastSolveEigenproblem()` 分两步：

1. `fastEigenvalues(A_Sym, lambda)`：先求特征值
2. `fastEigenvectors(A_Sym, lambda, V)`：再求特征向量

第二步的思路不是黑盒迭代，而是：

1. 对每个特征值 $\lambda_i$，构造
   $$
   \mathbf{A}_{\text{sym}} - \lambda_i \mathbf{I}
   $$
2. 用它的余子式矩阵（cofactor matrix）抽出一个零空间方向，作为对应特征向量
3. 再用正交补和叉积把剩余两个方向补齐成正交基

这也是为什么源码里会先 `computeCofactorMtr(...)`，再 `unitOrthogonal()`，最后用 `cross(...)` 组装出完整的 `V`，见 [AutoFlipSVD.hpp](/Users/jinceyang/Desktop/codebase/IPC/src/Utils/AutoFlipSVD.hpp):207-252。

#### 最后怎么回到完整 SVD？

拿到 $\mathbf{V}$ 和 $\sigma_i$ 之后，就可以利用

$$
\mathbf{F}\mathbf{v}_i = \sigma_i \mathbf{u}_i
$$

恢复左奇异向量：

$$
\mathbf{u}_i = \frac{\mathbf{F}\mathbf{v}_i}{\sigma_i}.
$$

代码里对应的是先算第一列

```cpp
U.col(0) = A * V.col(0);
U.col(0).normalize();
```

然后在其正交补空间里恢复第二列，最后第三列用叉积补齐，见 [AutoFlipSVD.hpp](/Users/jinceyang/Desktop/codebase/IPC/src/Utils/AutoFlipSVD.hpp):281-303。

所以这一整段 3D `AutoFlipSVD` 的逻辑，可以压成一句话：

$$
\mathbf{F}
\xrightarrow{\ \mathbf{F}^T\mathbf{F}\ }
(\lambda_i,\mathbf{V})
\xrightarrow{\ \sigma_i=\sqrt{\lambda_i}\ }
\boldsymbol{\Sigma}
\xrightarrow{\ \mathbf{u}_i = \mathbf{F}\mathbf{v}_i/\sigma_i\ }
\mathbf{U},
$$

最后再额外做一次 sign flip，把“反转信息”从 $\mathbf{U}$、$\mathbf{V}$ 里显式搬到某个奇异值上。

**效果**：$\mathbf{U}, \mathbf{V}$ 始终是旋转矩阵（$\det = +1$），$\sigma_3 < 0$ 表示反转。

**2D 实现**（第 82–127 行）——先用 Eigen 的 JacobiSVD，再检查行列式：

```cpp
if (U.determinant() < 0) { U.col(1) *= -1; sigma[1] *= -1; }
if (V.determinant() < 0) { V.col(1) *= -1; sigma[1] *= -1; }
```

**性能**：3D 解析 SVD 约 182 次乘法 + 112 次加法，远快于迭代 SVD。这在每个 Newton 迭代中对每个四面体都要调用 SVD 时至关重要。

### 2.4 梯度计算链路（对应 §1.6 Steps 1–3）

梯度计算分为三步：$\partial\Psi/\partial\sigma \to \mathbf{P} \to \partial E/\partial\mathbf{x}$，再加上全局装配。

#### Step 1: $\partial\Psi/\partial\sigma$（子类实现）

以 Fixed Corotational 为例（`FixedCoRotEnergy.cpp`）：

先写材料能量本身：

$$
\Psi(\sigma_1,\sigma_2,\sigma_3)
=
\mu \sum_{i=1}^3 (\sigma_i - 1)^2
+ \frac{\lambda}{2}(\sigma_1\sigma_2\sigma_3 - 1)^2.
$$

对每个奇异值分别求导，得到紧凑写法

$$
\frac{\partial \Psi}{\partial \sigma_i}
=
2\mu(\sigma_i - 1)
+ \lambda(\sigma_1\sigma_2\sigma_3 - 1)\prod_{j\neq i}\sigma_j.
$$

但代码里真正实现时，通常不会一直保留 $\prod_{j\neq i}\sigma_j$ 这种抽象记号，而会直接展开成“第 0、1、2 项各自是什么”。

在 3D 里，展开后就是：

$$
\frac{\partial \Psi}{\partial \sigma_1}
=
2\mu(\sigma_1 - 1)
+ \lambda(\sigma_1\sigma_2\sigma_3 - 1)\sigma_2\sigma_3,
$$

$$
\frac{\partial \Psi}{\partial \sigma_2}
=
2\mu(\sigma_2 - 1)
+ \lambda(\sigma_1\sigma_2\sigma_3 - 1)\sigma_3\sigma_1,
$$

$$
\frac{\partial \Psi}{\partial \sigma_3}
=
2\mu(\sigma_3 - 1)
+ \lambda(\sigma_1\sigma_2\sigma_3 - 1)\sigma_1\sigma_2.
$$

这时你再看代码，就会发现它基本是在逐项照抄这三条式子，只是把公共子式提前缓存了：

```cpp
// §1.6 公式：∂Ψ/∂σᵢ = 2μ(σᵢ-1) + λ(σ₁σ₂σ₃-1)·∏_{j≠i}σⱼ
dE_div_dsigma[0] = (_2u * (singularValues[0] - 1.0)
                    + sigmaProd_noI[0] * sigmaProdm1lambda);
```

| 代码变量 | 公式符号 |
|----------|----------|
| `_2u` | $2\mu$ |
| `sigmaProdm1lambda` | $\lambda(\sigma_1\sigma_2\sigma_3 - 1)$ |
| `sigmaProd_noI[i]` | $\prod_{j \neq i}\sigma_j$ |

也就是：

$$
\texttt{dE\_div\_dsigma[0]}
=
2\mu(\sigma_1-1)
+ \big(\sigma_2\sigma_3\big)\,\lambda(\sigma_1\sigma_2\sigma_3-1),
$$

$$
\texttt{dE\_div\_dsigma[1]}
=
2\mu(\sigma_2-1)
+ \big(\sigma_3\sigma_1\big)\,\lambda(\sigma_1\sigma_2\sigma_3-1),
$$

$$
\texttt{dE\_div\_dsigma[2]}
=
2\mu(\sigma_3-1)
+ \big(\sigma_1\sigma_2\big)\,\lambda(\sigma_1\sigma_2\sigma_3-1).
$$

如果按代码缓存变量重写，就是

$$
\texttt{sigmaProdm1lambda} = \lambda(\sigma_1\sigma_2\sigma_3 - 1),
$$

$$
\texttt{sigmaProd\_noI[0]} = \sigma_2\sigma_3,\quad
\texttt{sigmaProd\_noI[1]} = \sigma_3\sigma_1,\quad
\texttt{sigmaProd\_noI[2]} = \sigma_1\sigma_2,
$$

然后统一套模板

$$
\texttt{dE\_div\_dsigma[i]}
=
2\mu(\sigma_i - 1)
+ \texttt{sigmaProd\_noI[i]}\cdot \texttt{sigmaProdm1lambda}.
$$

#### Step 2: $\mathbf{P} = \partial\Psi/\partial\mathbf{F}$（子类实现）

**代码位置**：[`IsotropicEnergy.cpp`](/Users/jinceyang/Desktop/codebase/IPC/src/Energy/IsotropicEnergy.cpp#L349) 的默认实现

当前代码统一采用谱函数公式

$$
\boxed{
\mathbf{P}
=
\frac{\partial \Psi}{\partial \mathbf{F}}
=
\mathbf{U}\,\operatorname{diag}\!\left(\frac{\partial \Psi}{\partial \boldsymbol{\sigma}}\right)\mathbf{V}^T
}
$$

也就是说，子类只给出

$$
\frac{\partial \Psi}{\partial \boldsymbol{\sigma}},
$$

`IsotropicEnergy` 就负责把它旋回到 $\mathbf{F}$ 空间。

以 Neo-Hookean 为例，先回忆能量密度：

$$
\Psi(\mathbf{F})
=
\frac{\mu}{2}\big(\operatorname{tr}(\mathbf{F}^T\mathbf{F}) - 3\big)
- \mu \ln J
+ \frac{\lambda}{2}(\ln J)^2,
\qquad
J = \det \mathbf{F}.
$$

对 $\mathbf{F}$ 求导后，得到

$$
\mathbf{P}
=
\frac{\partial \Psi}{\partial \mathbf{F}}
=
\mu \mathbf{F}
- \mu \mathbf{F}^{-T}
+ \lambda \ln J \,\mathbf{F}^{-T}.
$$

把前两项合并一下，就是代码里更常见的写法：

$$
\boxed{
\mathbf{P}
=
\mu(\mathbf{F} - \mathbf{F}^{-T})
+ \lambda \ln J \,\mathbf{F}^{-T}
}
$$

于是逐个变量对应就是：

$$
\texttt{u} = \mu,\qquad
\texttt{lambda} = \lambda,\qquad
\texttt{FInvT} = \mathbf{F}^{-T},\qquad
\texttt{J} = \det \mathbf{F}.
$$

现在代码虽然不再直接手写这个闭式，但把

$$
\frac{\partial \Psi}{\partial \sigma_i}
=
\mu\left(\sigma_i - \frac{1}{\sigma_i}\right)
+ \lambda \frac{\ln J}{\sigma_i}
$$

代回

$$
\mathbf{P}=\mathbf{U}\,\operatorname{diag}\!\left(\frac{\partial\Psi}{\partial \boldsymbol{\sigma}}\right)\mathbf{V}^T
$$

之后，仍然会恢复成同一个结果：

$$
\mathbf{P}
=
\mu(\mathbf{F} - \mathbf{F}^{-T})
+ \lambda \ln(\det \mathbf{F})\,\mathbf{F}^{-T}.
$$

#### Step 3: $\mathbf{P} \to \partial E/\partial\mathbf{x}$

**调用方**（`IsotropicEnergy::computeGradientByPK()`）：

```cpp
const Matrix<double, dim, dim>& A = data.restTriInv[elemI];  // A = D_m^{-1}

Matrix<double, dim, dim> P;
compute_dE_div_dF(F, svd, data.u[elemI], data.lambda[elemI], P);

const double w = coef * data.triArea[elemI];
P *= w;

IglUtils::dF_div_dx_mult(P, A, gradient);
```

这一步背后的单元能量写法是

$$
E_e(\mathbf{x}_e)
=
w\,\Psi(\mathbf{F}_e),
\qquad
w = \text{coef}\cdot V_e,
\qquad
\mathbf{F}_e = \mathbf{D}_{s,e}\mathbf{A},
\qquad
\mathbf{A} = \mathbf{D}_{m,e}^{-1}.
$$

其中

$$
\mathbf{D}_{s,e}
=
\begin{bmatrix}
\mathbf{x}_1 - \mathbf{x}_0 &
\mathbf{x}_2 - \mathbf{x}_0 &
\mathbf{x}_3 - \mathbf{x}_0
\end{bmatrix}.
$$

又因为

$$
\mathbf{P}
=
\frac{\partial \Psi}{\partial \mathbf{F}},
$$

所以按矩阵微分公式，

$$
\delta E_e
=
w\,\operatorname{tr}\!\left(\mathbf{P}^T \delta \mathbf{F}\right).
$$

而 $\mathbf{F}$ 对四个顶点的依赖可以直接展开：

$$
\mathbf{F}
=
\big[
\mathbf{x}_1-\mathbf{x}_0\;\big|\;
\mathbf{x}_2-\mathbf{x}_0\;\big|\;
\mathbf{x}_3-\mathbf{x}_0
\big]\mathbf{A}.
$$

因此对四个顶点分别求导，就得到

$$
\boxed{
\frac{\partial E_e}{\partial \mathbf{x}_1}
=
w\,\mathbf{P}\,\mathbf{A}_{0,:}^T
}
$$

$$
\boxed{
\frac{\partial E_e}{\partial \mathbf{x}_2}
=
w\,\mathbf{P}\,\mathbf{A}_{1,:}^T
}
$$

$$
\boxed{
\frac{\partial E_e}{\partial \mathbf{x}_3}
=
w\,\mathbf{P}\,\mathbf{A}_{2,:}^T
}
$$

以及

$$
\boxed{
\frac{\partial E_e}{\partial \mathbf{x}_0}
=
-
\left(
\frac{\partial E_e}{\partial \mathbf{x}_1}
+
\frac{\partial E_e}{\partial \mathbf{x}_2}
+
\frac{\partial E_e}{\partial \mathbf{x}_3}
\right)
}
$$

这里 $\mathbf{A}_{r,:}$ 表示 $\mathbf{A}$ 的第 $r$ 行。最后这一条并不是额外假设，而是因为 $\mathbf{x}_0$ 以负号同时出现在三列边向量里。

如果把上面的向量公式写成分量形式，那么对 $j=1,2,3$ 和坐标分量 $i\in\{x,y,z\}$，有

$$
\boxed{
\left(\frac{\partial E_e}{\partial \mathbf{x}_j}\right)_i
=
w\sum_{m=1}^{3} P_{im} A_{j-1,m}
}
$$

这正是 `A.row(j-1).dot(right.row(i))` 的数学来源：`right = wP`，于是“`right` 的第 $i$ 行”和“`A` 的第 $j-1$ 行”做点积，就是上面这个求和。

**被调方**（`IglUtils.cpp:635-668`）——`dF_div_dx_mult` 的完整 3D 实现：

```cpp
void dF_div_dx_mult(const Matrix<double, DIM, DIM>& right,  // right = V_e · P (3×3)
                    const Matrix<double, DIM, DIM>& A,       // A = D_m^{-1}  (3×3)
                    Matrix<double, DIM*(DIM+1), 1>& result)  // result = 12×1
{
    // 顶点 x₁：(∂E/∂x₁)_i = Σ_m P_{im}·A_{0m}  → P的第i行 · A的第0行
    result[3] = A.row(0).dot(right.row(0));   // (∂E/∂x₁)_x
    result[4] = A.row(0).dot(right.row(1));   // (∂E/∂x₁)_y
    result[5] = A.row(0).dot(right.row(2));   // (∂E/∂x₁)_z

    // 顶点 x₂：(∂E/∂x₂)_i = Σ_m P_{im}·A_{1m}
    result[6]  = A.row(1).dot(right.row(0));
    result[7]  = A.row(1).dot(right.row(1));
    result[8]  = A.row(1).dot(right.row(2));

    // 顶点 x₃：(∂E/∂x₃)_i = Σ_m P_{im}·A_{2m}
    result[9]  = A.row(2).dot(right.row(0));
    result[10] = A.row(2).dot(right.row(1));
    result[11] = A.row(2).dot(right.row(2));

    // 顶点 x₀：∂E/∂x₀ = -(∂E/∂x₁ + ∂E/∂x₂ + ∂E/∂x₃)   (牛顿第三定律)
    result[0] = -result[3] - result[6] - result[9];
    result[1] = -result[4] - result[7] - result[10];
    result[2] = -result[5] - result[8] - result[11];
}
```

**公式→代码映射**（对应 §1.6 Step 3）：

| §1.6 公式 | 代码 |
|-----------|------|
| $\mathbf{A} = \mathbf{D}_m^{-1}$ | `A = data.restTriInv[elemI]` |
| $w \cdot \mathbf{P}$，其中 $w = \text{coef}\cdot V_e$ | `right`（调用前已 `P *= w`） |
| $\left(\frac{\partial E_e}{\partial \mathbf{x}_j}\right)_i = w \sum_m P_{im} A_{(j-1),m}$ | `A.row(j-1).dot(right.row(i))` |
| $\frac{\partial E_e}{\partial \mathbf{x}_0} = -\sum_{j=1}^3 \frac{\partial E_e}{\partial \mathbf{x}_j}$ | `result[0..2] = -(result[3..5] + ...)` |

把四个顶点的梯度堆起来，单元局部梯度就是

$$
\boxed{
\frac{\partial E_e}{\partial \mathbf{x}_e}
=
\begin{bmatrix}
\frac{\partial E_e}{\partial \mathbf{x}_0} \\
\frac{\partial E_e}{\partial \mathbf{x}_1} \\
\frac{\partial E_e}{\partial \mathbf{x}_2} \\
\frac{\partial E_e}{\partial \mathbf{x}_3}
\end{bmatrix}
\in \mathbb{R}^{12}
}
$$

代码里的 `result` 就是按这个块顺序存储的，即 `[x₀(xyz), x₁(xyz), x₂(xyz), x₃(xyz)]`。

#### 全局装配（对应 §1.6 Step 3 末尾）

**代码位置**：`IsotropicEnergy::computeGradientByPK()`（[IsotropicEnergy.cpp](/Users/jinceyang/Desktop/codebase/IPC/src/Energy/IsotropicEnergy.cpp#L130)）

分两个阶段：

**阶段 1：并行计算每个单元的局部梯度**（第 252–262 行）

```cpp
// gradient_cont[triI] = 单元 triI 的 12×1 局部梯度
std::vector<Matrix<double, dim*(dim+1), 1>> gradient_cont(data.F.rows());

parallel_for(0, (int)data.F.rows(), 1, [&](int triI) {
    computeGradientByPK(data, triI, ..., gradient_cont[triI]);
    // 内部调用 dF_div_dx_mult()
});
```

**阶段 2：按顶点累加到全局向量**（第 267–279 行）

```cpp
gradient.conservativeResize(data.V.rows() * dim);  // 全局梯度，3N×1
gradient.setZero();

parallel_for(0, (int)data.V.rows(), 1, [&](int vI) {
    int _dimVI = vI * dim;  // 顶点 vI 在全局向量中的起始位置

    for (const auto FLocI : data.vFLoc[vI]) {
        //  FLocI.first  = 单元编号 e
        //  FLocI.second = 顶点 vI 在单元 e 中的局部编号 (0,1,2,3)
        gradient.segment<dim>(_dimVI)
            += gradient_cont[FLocI.first]
               .segment(FLocI.second * dim, dim);
        //  从单元 e 的 12×1 局部梯度中，取第 (局部编号×3) 开始的 3 个分量
    }
});
```

**关键数据结构 `vFLoc`**（`Mesh.hpp:97`，`Mesh.cpp:427-438`）：

```cpp
// 类型：vector<set<pair<int,int>>>，大小 = 顶点数
// vFLoc[vI] = { (单元编号, 局部编号), ... }
std::vector<std::set<std::pair<int, int>>> vFLoc;

// 构建（遍历所有单元，登记每个顶点属于哪些单元）：
for (int triI = 0; triI < F.rows(); triI++) {
    const auto& triVInd = F.row(triI);
    vFLoc[triVInd[0]].insert({triI, 0});
    vFLoc[triVInd[1]].insert({triI, 1});
    vFLoc[triVInd[2]].insert({triI, 2});
    vFLoc[triVInd[3]].insert({triI, 3});
}
```

`vFLoc` 是连接性矩阵 `F` 的**反向索引**——`F` 是正向的"单元 → 它的 4 个顶点"，`vFLoc` 是反向的"顶点 → 它参与的所有单元及局部位置"。

**具体例子**：假设有 5 个顶点、2 个四面体：

```
四面体 0 的顶点：[v0, v1, v2, v3]    （局部编号 0,1,2,3）
四面体 1 的顶点：[v1, v2, v3, v4]    （局部编号 0,1,2,3）
```

构建 `vFLoc` 后：

| 顶点 | `vFLoc[v]` | 含义 |
|------|------------|------|
| `v0` | `{(0, 0)}` | v0 只在四面体 0 中，局部编号 0 |
| `v1` | `{(0, 1), (1, 0)}` | v1 在四面体 0 中是局部 1 号，在四面体 1 中是局部 0 号 |
| `v2` | `{(0, 2), (1, 1)}` | v2 在四面体 0 中是局部 2 号，在四面体 1 中是局部 1 号 |
| `v3` | `{(0, 3), (1, 2)}` | v3 在四面体 0 中是局部 3 号，在四面体 1 中是局部 2 号 |
| `v4` | `{(1, 3)}` | v4 只在四面体 1 中，局部编号 3 |

pair 中两个 int：`(triI, localIdx)` = **(哪个四面体, 在那个四面体里排第几)**。

**为什么需要局部编号？** 因为每个四面体的局部梯度是一个 $12\times 1$ 向量（4 个顶点 × 3 个坐标分量）。`localIdx` 告诉你当前顶点对应其中的第 `localIdx * 3` 到 `localIdx * 3 + 2` 这三个分量。上面装配代码中的 `FLocI.second * dim` 就是在做这件事。

没有 `vFLoc`，装配时就得遍历所有四面体去搜索哪些包含当前顶点，复杂度从 $O(k)$（$k$ = 顶点平均邻接单元数，通常 $\sim 20$）退化为 $O(M)$（$M$ = 总单元数，可能几十万）。

### 2.5 Hessian 计算链路（对应 §1.6 Step 4）

#### $\partial\mathbf{P}/\partial\mathbf{F}$：A+B 分解到底算的是什么

这一段对应的是 `IsotropicEnergy<dim>::compute_dP_div_dF()`。它输出的不是单元对顶点的 Hessian，而是先构造 **$\mathbf{F}$ 空间里的材料 Hessian**：

$$
\mathbf{K}_F
=
\frac{\partial \operatorname{vec}(w\mathbf{P})}{\partial \operatorname{vec}(\mathbf{F})}
\in \mathbb{R}^{9\times 9}.
$$

这里多出来的 $w$ 是单元权重（参考体积 / 面积乘上外部系数），代码变量名正是 `wdP_div_dF`。

也就是说，Lecture 2 §1.6 Step 4 的 A+B 分解，最后算出来的就是：

$$
\boxed{
\frac{\partial \operatorname{vec}(\mathbf{P})}{\partial \operatorname{vec}(\mathbf{F})}
\quad\text{或代码中的}\quad
\frac{\partial \operatorname{vec}(w\mathbf{P})}{\partial \operatorname{vec}(\mathbf{F})}
}
$$

而不是还没装配到顶点空间的单元 Hessian。

#### A+B 分解的代码实现

**关键代码**（[`IsotropicEnergy.cpp`](/Users/jinceyang/Desktop/codebase/IPC/src/Energy/IsotropicEnergy.cpp#L362) `compute_dP_div_dF()` 方法）：

**Step 1：计算 A 部分并做 SPD 投影**：

```cpp
// 从子类获取 σ 空间的一阶和二阶导数
compute_dE_div_dsigma(sigma, u, lambda, dE_div_dsigma);      // ∂Ψ/∂σ
compute_d2E_div_dsigma2(sigma, u, lambda, d2E_div_dsigma2);  // ∂²Ψ/∂σ² (= A)
if (projectSPD) {
    IglUtils::makePD(d2E_div_dsigma2);  // 将 A 投影到半正定锥
}
```

**Step 2：计算 B 部分**（3D 时三对奇异值各对应一个 $2\times 2$ 矩阵）：

```cpp
for (int cI = 0; cI < Cdim2; cI++) {
    int cI_post = (cI + 1) % dim;

    // β = (∂Ψ/∂σᵢ + ∂Ψ/∂σⱼ) / (2(σᵢ + σⱼ))
    double rightCoef = dE_div_dsigma[cI] + dE_div_dsigma[cI_post];
    double sum_sigma = sigma[cI] + sigma[cI_post];
    if (sum_sigma < 1e-6) {
        rightCoef /= 2.0 * 1e-6;
    } else {
        rightCoef /= 2.0 * sum_sigma;
    }

    const double& leftCoef = BLeftCoef[cI];  // α（由子类提供）
    B[cI](0, 0) = B[cI](1, 1) = leftCoef + rightCoef;  // α + β
    B[cI](0, 1) = B[cI](1, 0) = leftCoef - rightCoef;  // α - β
    if (projectSPD) {
        IglUtils::makePD2d(B[cI]);
    }
}
```

**Step 3：将 A、B 填入 $9\times 9$ 的谱空间矩阵 $\mathbf{M}$**：

```cpp
Eigen::Matrix<double, 9, 9> M;
M.setZero();

// A 部分：占据位置 (0,0),(0,4),(0,8),(4,0),(4,4),(4,8),(8,0),(8,4),(8,8)
M(0, 0) = w * d2E_div_dsigma2(0, 0);
M(0, 4) = w * d2E_div_dsigma2(0, 1);
// ...

// B01：占据 (1,1),(1,3),(3,1),(3,3)
M(1, 1) = w * B[0](0, 0);  M(1, 3) = w * B[0](0, 1);
M(3, 1) = w * B[0](1, 0);  M(3, 3) = w * B[0](1, 1);
// B12, B20 类似
```

**Step 4：通过 $\mathbf{U},\mathbf{V}$ 旋回世界坐标系**：

$$
\frac{\partial\mathbf{P}}{\partial\mathbf{F}}
=
(\mathbf{U}\otimes\mathbf{V})\,\mathbf{M}\,(\mathbf{U}\otimes\mathbf{V})^T.
$$

代码写成了四重循环：

```cpp
for (int i = 0; i < dim; i++)
    for (int j = 0; j < dim; j++)
        for (int r = 0; r < dim; r++)
            for (int s = 0; s < dim; s++) {
                // wdP_div_dF(ij, rs) = Σ_{ab} M(a,b) · U(i,a/dim)V(j,a%dim) · U(r,b/dim)V(s,b%dim)
                // 只计算上三角，下三角通过对称性填充
            }
```

> 这段循环本质上是在算矩阵乘法 $(\mathbf{U}\otimes\mathbf{V})\,\mathbf{M}\,(\mathbf{U}\otimes\mathbf{V})^T$，但因为 $\mathbf{M}$ 是稀疏的，代码直接展开非零项求和，避免显式构造 Kronecker 乘积。

#### 从 $\partial\mathbf{P}/\partial\mathbf{F}$ 到单元 Hessian

上面得到的是 $\mathbf{F}$ 空间里的 `9x9` 矩阵。牛顿法真正需要的是单元自由度

$$
\mathbf{x}_e = [x_0^T, x_1^T, x_2^T, x_3^T]^T \in \mathbb{R}^{12}
$$

上的 Hessian：

$$
\mathbf{H}_e
=
\frac{\partial^2 E_e}{\partial \mathbf{x}_e^2}
\in \mathbb{R}^{12\times 12}.
$$

对应的链式法则就是 §0.6 的“三明治”公式：

$$
\mathbf{H}_e
=
\left(\frac{\partial \operatorname{vec}(\mathbf{F})}{\partial \mathbf{x}_e}\right)^T
\left(\frac{\partial \operatorname{vec}(w\mathbf{P})}{\partial \operatorname{vec}(\mathbf{F})}\right)
\left(\frac{\partial \operatorname{vec}(\mathbf{F})}{\partial \mathbf{x}_e}\right).
$$

记

$$
\mathbf{J}
=
\frac{\partial \operatorname{vec}(\mathbf{F})}{\partial \mathbf{x}_e},
\qquad
\mathbf{K}_F
=
\frac{\partial \operatorname{vec}(w\mathbf{P})}{\partial \operatorname{vec}(\mathbf{F})},
$$

则

$$
\boxed{\mathbf{H}_e = \mathbf{J}^T \mathbf{K}_F \mathbf{J}}.
$$

#### `legacy` 路径：手写的 $\mathbf{J}^T \mathbf{K}_F \mathbf{J}$

最早的实现并不显式构造 $\mathbf{J}`，而是用两次 `dF_div_dx_mult(...)` 完成这个“三明治”：

```cpp
IglUtils::dF_div_dx_mult<dim*dim>(wdP_div_dF.transpose(), A, wdP_div_dx, false);
IglUtils::dF_div_dx_mult<dim*(dim+1)>(wdP_div_dx.transpose(), A, hessian, true);
```

这两次调用分别对应：

$$
\mathbf{K}_F \mathbf{J},
\qquad
\mathbf{J}^T(\mathbf{K}_F \mathbf{J}).
$$

所以 `legacy` 数学上仍然是在算

$$
\mathbf{H}_e = \mathbf{J}^T \mathbf{K}_F \mathbf{J},
$$

只是实现方式是“手写展开”的乘法核。

#### 用 $\mathbf{F} = \mathbf{X}\mathbf{G}$ 重写：`gop` 与 `kron`

Lecture 2 前面已经说明过，如果把四面体四个顶点排成

$$
\mathbf{X} = [x_0,\ x_1,\ x_2,\ x_3] \in \mathbb{R}^{3\times 4},
$$

并定义

$$
\mathbf{G}
=
\begin{bmatrix}
-\mathbf{1}^T\mathbf{A} \\
\mathbf{A}
\end{bmatrix},
$$

那么

$$
\mathbf{F} = \mathbf{X}\mathbf{G}.
$$

这时就可以显式构造

$$
\mathbf{J}
=
\frac{\partial \operatorname{vec}(\mathbf{F})}{\partial \mathbf{x}_e}
$$

或者利用 `G` 的块结构直接收缩。

代码里对应两条等价路径：

```cpp
IglUtils::computeDeformationGradientOperator<dim>(A, G);
IglUtils::assembleElasticityHessianGOperator<dim>(wdP_div_dF, G, hessian);
IglUtils::assembleElasticityHessianKronecker<dim>(wdP_div_dF, G, hessian);
```

- `kron`：显式构造 `\mathbf{J}`，直接做
  $$
  \mathbf{H}_e = \mathbf{J}^T \mathbf{K}_F \mathbf{J}
  $$
- `gop`：不显式构造 `\mathbf{J}`，而是利用 `\mathbf{G}` 的行向量 `g_i^T` 做块收缩

更具体地，`gop` 的单个条目可写成

$$
H_{(i,a),(j,c)}
=
g_i^T
\left[
\frac{\partial (wP_{ab})}{\partial F_{cd}}
\right]_{b,d}
g_j,
$$

它和显式的

$$
\mathbf{H}_e = \mathbf{J}^T \mathbf{K}_F \mathbf{J}
$$

严格等价，只是把整体矩阵乘法改写成了小块收缩。

#### 一句话总结这三层对象

这一段最容易混淆的是三个矩阵在不同空间里：

| 数学对象 | 含义 | 代码变量 / 实现 |
|---|---|---|
| $$\frac{\partial^2\Psi}{\partial\boldsymbol{\sigma}^2}$$ | 奇异值空间 Hessian | `d2E_div_dsigma2` |
| $$\frac{\partial \operatorname{vec}(w\mathbf{P})}{\partial \operatorname{vec}(\mathbf{F})}$$ | $\mathbf{F}$ 空间材料 Hessian | `wdP_div_dF` |
| $$\frac{\partial^2 E_e}{\partial \mathbf{x}_e^2}$$ | 单元顶点空间 Hessian | `hessian` |

`A+B` 分解负责从第一层走到第二层；`legacy` / `gop` / `kron` 负责从第二层走到第三层。

### 2.6 有限差分验证

**代码位置**：`Energy::checkGradient()`

```cpp
for (int vI = 0; vI < data.V.rows(); vI++) {
    for (int dimI = 0; dimI < dim; dimI++) {
        perturbed.V(vI, dimI) += h;  // 微扰
        computeEnergyVal(perturbed, ..., energyVal_perturbed);
        gradient_finiteDiff[vI * dim + dimI] =
            (energyVal_perturbed - energyVal0) / h;  // 前向差分
    }
}
// 对比：‖g_symbolic - g_finiteDiff‖ / ‖g_finiteDiff‖
```

原理：$\frac{\partial E}{\partial x_i} \approx \frac{E(x + h\mathbf{e}_i) - E(x)}{h}$，步长 $h$ 取为平均边长的 $10^{-6}$ 倍。

**实践建议**：实现新的能量函数时，**一定要先用有限差分验证梯度和 Hessian 的正确性**，再进行仿真。一个梯度计算的 bug 可能导致 Newton 法看似收敛但结果完全错误。

---

## 三、论文精读

### 3.1 论文翻译：Section 2 Contact Model

> **译注**：Section 2 介绍了 IPC 的接触模型。虽然这一节的重点是接触而非弹性力学，但它使用了本课学到的力学语言（能量密度 $\Psi$、变形映射、有限元离散化等）。理解这些术语是读懂本节的前提。

---

#### Section 2: 接触模型

我们聚焦于求解带接触的非线性体积弹性动力学的数值时间积分。这些模型可以与任意维度的固定和移动障碍物交互（曲面、曲线和点）。仿真域用有限元离散化。给定 $n$ 个节点位置 $x$、有限元质量矩阵 $M$、以及超弹性变形能量 $\Psi(x)$，接触问题极值化扩展值作用量（extended-value action）：

$$S(x) = \int_0^T \left(\frac{1}{2} \dot{x}^T M \dot{x} - \Psi(x) + x^T (f_e + f_d)\right) dt$$

在**容许轨迹集** $\mathcal{A}$ 上求极值，下面我们将讨论这个集合。这里 $f_e$ 是外力，$f_d$ 是耗散力（摩擦力）。为简化起见，我们假设所有物体的几何由 $n$ 维分片线性元素离散化，$n = 1, 2, 3$。

**容许轨迹**。我们构造了一个基于无符号距离函数的容许性新定义，它具有多项优势。最重要的是，在我们的工作背景下，它自然允许我们将精确的接触约束表述为基元对（三角形、顶点和边）之间碰撞的约束，并且可以对任意维度的物体（点、曲线、曲面和体积）以完全相同的方式定义。

具体地，我们定义轨迹 $x(t)$，其中 $x \in \mathbb{R}^{3n}$，为**无穿透**的（intersection-free），如果对所有时刻 $t$，$x(t)$ 确保物体边界上任意两个不同点 $p$ 和 $q$ 之间的距离 $d(p,q)$ 为正。在轨迹空间中，无穿透轨迹的集合形成一个开集 $\mathcal{A}_I$，因为它由严格不等式定义。优化问题在这个集合中可能没有解；因此，我们加入涉及接触的极限轨迹。具体地，我们定义**容许轨迹集** $\mathcal{A}$ 为 $\mathcal{A}_I$ 的闭包。换言之，一个轨迹是容许的，如果它要么是无穿透的，要么存在一条无穿透轨迹可以任意接近它。

注意，这种闭包并不等价于将约束 $d(p,q) > 0$ 替换为 $d(p,q) \geq 0$；后者使用无符号距离时所有轨迹都满足，因此所有轨迹都是容许的。这并非我们定义的情况。例如，考虑一个点朝平面运动然后返回。如果它的轨迹触碰平面，一个任意小的扰动就能使其无穿透，所以该轨迹在 $\mathcal{A}$ 中。但如果轨迹穿过了平面，小扰动并不能使其无穿透。这突出了我们处理方式的必要性——即使在体积元设定下，我们施加约束的边界恰好是网格的表面，其潜在碰撞包括上述的点-面情况。

我们可以直接用表面网格基元（顶点、边和面）之间无符号距离 $d$ 的约束来描述 $\mathcal{A}_I$。我们将这些基元的集合记为 $\mathcal{T}$。等价于上面更一般的定义，从无穿透初始状态 $x_0$ 出发的分片线性轨迹是容许的，如果对所有时刻 $t$，构型 $x(t)$ 满足正距离约束 $d_{ij}(x(t)) > 0$，对所有 $\{i,j\} \in \mathcal{B}$，其中 $\mathcal{B} \subset \mathcal{T} \times \mathcal{T}$ 是所有非相邻且非共面的表面网格基元对的集合。

然后我们观察到，任何基元对之间的距离被三角形-顶点和边-边对的距离从下方界定，**如果**不存在穿透的话。因此，只需在时间上**连续地**执行约束 $d_k(x(t)) > 0$ 即可，其中 $k \in C \subset \mathcal{B}$，$C$ 包含所有**非共面的点-三角形对和所有非相邻的边-边对**。

**时间离散化**。在时间上离散化，我们可以直接构造离散的能量，其驻点给出无约束的时间步更新 [Ortiz and Stainier 1999]。具体地，给定时间步 $t$ 的节点位置 $x^t$ 和速度 $v^t$，我们将新位置 $x^{t+1}$ 的时间步更新公式化为最小化增量势能（Incremental Potential, IP）[Kane et al. 2000]，$E(x, x^t, v^t)$，对所有有效的 $x \in \mathbb{R}^{3n}$。例如，隐式 Euler 的 IP 简单地为：

$$E(x, x^t, v^t) = \frac{1}{2}(x - \hat{x})^T M (x - \hat{x}) - h^2 x^T f_d + h^2 \Psi(x) \quad \text{(Eq. 1)}$$

其中 $h$ 是时间步长，$\hat{x} = x^t + hv^t + h^2 M^{-1} f_e$。隐式 Newmark 的 IP（见 Section 7）和许多其他积分器类似地推导，只需将其更新规则视为某个势能关于 $x^{t+1}$ 变化的驻点条件即可。

将接触约束加入容许轨迹的 IP 最小化 [Kane et al. 1999; Kaufman and Pai 2012]，给出我们模型的如下时间步问题：

$$x^{t+1} = \arg\min_x E(x, x^t, v^t), \quad x^\tau \in \mathcal{A} \quad \text{(Eq. 2)}$$

其中 $x^\tau$，$\tau \in [t, t+1]$，是 $x^t$ 和 $x^{t+1}$ 之间的线性轨迹。

我们的目标是定义一种数值方法来近似求解问题 (2)。由于容许性约束的复杂非线性，这在大变形背景下极具挑战性。

---

**阅读要点**：
1. **$\Psi(x)$** 就是本课学的超弹性能量密度（第 3 课将具体学 Neo-Hookean 和 Co-rotational 的 $\Psi$ 表达式）
2. **Eq. 1** 的三项分别是：惯性项 + 耗散项 + 弹性势能——这是整个 IPC 的优化目标的基础（第 5 课展开）
3. **Eq. 2** 的约束 $x^\tau \in \mathcal{A}$ 意味着不仅终态无穿透，**整条轨迹**都要无穿透——这就是 CCD 的必要性

### 3.2 结构化提取补充：Eq. (1) 与 Eq. (2) 的干净版

从 `paper.extract/document.md` 清理后，第 2 节真正想给出的时间步母问题可以压成下面两条式子：

$$
E(x,x^t,v^t)
=
\frac{1}{2}(x-\hat{x})^T M (x-\hat{x})
- h^2 x^T f_d
+ h^2 \Psi(x),
$$

其中

$$
\hat{x}=x^t+h v^t+h^2 M^{-1} f_e.
$$

再把接触 admissibility 加进去，就得到

$$
x^{t+1}
=
\arg\min_x E(x,x^t,v^t),
\qquad
x^\tau \in \mathcal{A},
\quad \tau\in[t,t+1].
$$

这两条式子正好把本讲学的对象按角色重新排了一次序：

1. $x \in \mathbb{R}^{3n}$ 是有限元离散后的节点自由度，不再是连续位移场。
2. $M$ 是质量矩阵，负责把动力学惯性写成一个质量加权二次型。
3. $\Psi(x)$ 是由单元变形梯度 $F$ 聚合出来的总弹性能。
4. $\mathcal{A}$ 不是“终点合法集合”，而是“整条线性轨迹合法”的集合。

---

## 四、课后练习

1. **手算变形梯度**：考虑一个 2D 三角形（简化），参考构型顶点为 $(0,0), (1,0), (0,1)$，当前构型为 $(0,0), (2,0), (0,1)$。计算 $\mathbf{F}$ 和 $\det(\mathbf{F})$。这个变形的物理意义是什么？

2. **验证旋转不变性**：如果对上题的当前构型施加一个 90° 旋转，$\mathbf{F}$ 如何变化？$\mathbf{C} = \mathbf{F}^T\mathbf{F}$ 如何变化？验证 $\mathbf{C}$ 是旋转不变的。

3. **阅读代码**：在 [`IsotropicEnergy.cpp`](/Users/jinceyang/Desktop/codebase/IPC/src/Energy/IsotropicEnergy.cpp#L82) 的 `getEnergyValPerElemBySVD` 中，找到以下对应关系：
   - 哪行代码构建了 $\mathbf{D}_s$？
   - 哪行代码计算了 $\mathbf{F} = \mathbf{D}_s \cdot \mathbf{D}_m^{-1}$？
   - `data.triArea[triI]` 对应公式中的什么量？
   - `data.u[triI]` 和 `data.lambda[triI]` 对应什么材料参数？

4. **思考 Auto-Flip**：为什么不能让所有 $\sigma_i$ 都非负？如果一个四面体被压扁成"翻面"状态（$\det(\mathbf{F}) < 0$），标准 SVD 和 AutoFlipSVD 分别会给出怎样的 $\sigma$ 值？

---

## 五、术语表

| 术语 | 英文 | 定义 |
|------|------|------|
| 参考构型 | Reference Configuration | 物体未变形时的初始状态，坐标记为 $\mathbf{X}$ |
| 当前构型 | Current/Deformed Configuration | 物体变形后的状态，坐标记为 $\mathbf{x}$ |
| 变形梯度 | Deformation Gradient $\mathbf{F}$ | 变形映射的雅可比矩阵，$\mathbf{F} = \partial\mathbf{x}/\partial\mathbf{X}$ |
| 奇异值 | Singular Values $\sigma_i$ | $\mathbf{F}$ 的 SVD 分解中的对角元素，表示主拉伸量 |
| 超弹性 | Hyperelastic | 应力可以表示为能量密度对变形梯度的导数的材料 |
| 能量密度 | Strain Energy Density $\Psi$ | 单位参考体积的弹性势能 |
| Piola-Kirchhoff 应力 | First Piola-Kirchhoff Stress $\mathbf{P}$ | $\mathbf{P} = \partial\Psi/\partial\mathbf{F}$，将力关联到参考构型 |
| Lamé 参数 | Lamé Parameters $\mu, \lambda$ | 各向同性材料的两个弹性常数 |
| 边矩阵 | Edge Matrix $\mathbf{D}_s, \mathbf{D}_m$ | 由单元顶点构成的矩阵，用于计算 $\mathbf{F}$ |
| 增量势能 | Incremental Potential | 将时间步问题转化为最小化问题的能量函数（Eq. 1） |

---

## 六、下节预告

**第 3 课：超弹性材料模型——Neo-Hookean 与 Co-rotational**

本课建立了通用的 $\Psi(\mathbf{F})$ 框架，下一课将具体学习两种材料模型的 $\Psi(\sigma_1, \sigma_2, \sigma_3)$ 表达式、梯度和 Hessian 的推导，以及它们在 `NeoHookeanEnergy.cpp` 和 `FixedCoRotEnergy.cpp` 中的实现。
