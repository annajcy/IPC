# 第 3 课：超弹性材料模型——Neo-Hookean 与 Fixed Co-rotational

> **所属部分**：第一部分 · 问题定义与连续介质力学基础
> **关键文件**：`src/Energy/Physics_Elasticity/NeoHookeanEnergy.hpp/cpp`, `src/Energy/Physics_Elasticity/FixedCoRotEnergy.hpp/cpp`
> **论文对应**：Section 7 (Evaluation) 中材料参数的使用
> **补充阅读**：Ogden, "Non-Linear Elastic Deformations"；Sifakis & Barbic, "FEM Simulation of 3D Deformable Solids" 第 5 章

---

## 一、理论讲解

> **本节故事线**：
> 1. **超弹性框架**——建立"能量密度 $\Psi$ 决定一切"的统一视角
> 2. **工程参数**——将 Lamé 参数 $\mu,\lambda$ 与直觉量（硬度、可压缩性）关联
> 3. **Neo-Hookean 模型**——IPC 的默认材料，逐项拆解其能量密度、PK1 应力和 Hessian
> 4. **Fixed Co-rotational 模型**——一种更简单的替代方案，理解其优劣
> 5. **模型对比**——为什么 IPC 默认选择 Neo-Hookean？关键在于体积保护
> 6. **与 Hessian 通用框架的衔接**——材料模型提供哪些导数，Lecture 2 的谱 Hessian 映射又如何消费它们

### 1.1 超弹性材料的统一框架

Lecture 2 建立了从变形梯度 $\mathbf{F}$ 到弹性力的完整链路：$\Psi(\mathbf{F}) \to \mathbf{P} \to \partial E/\partial\mathbf{x} \to \partial^2 E/\partial\mathbf{x}^2$。但这条链路有一个关键的"插口"没有填：**具体的 $\Psi(\mathbf{F})$ 长什么样？** 不同的 $\Psi$ 对应不同的材料，就像不同的弹簧有不同的力-位移曲线。本课就来填上这个插口。

**超弹性**（hyperelastic）材料的定义：存在一个能量密度函数 $\Psi(\mathbf{F})$，使得应力完全由当前变形状态决定，与变形的历史路径无关（path-independent）。数学上：

$$\mathbf{P} = \frac{\partial\Psi}{\partial\mathbf{F}}$$

**物理直觉**：想象拉伸一根橡皮筋——无论你是先拉后松再拉，还是一直拉到目标长度，最终的弹力只取决于当前的拉伸量，与你怎么拉到这里无关。这就是"路径无关"。相反，如果橡皮筋有塑性变形（如金属丝被拉弯），回力就取决于历史——这不是超弹性。

**各向同性**（isotropic）的进一步简化：如果材料性质不随方向改变（橡胶、果冻），那么 $\Psi$ 只依赖于 $\mathbf{F}$ 的奇异值（Lecture 2 §1.5 中的主拉伸量）：

$$\Psi(\mathbf{F}) = \hat{\Psi}(\sigma_1, \sigma_2, \sigma_3)$$

这意味着我们只需在**奇异值空间**中定义材料行为（一个 3 变量的标量函数），然后通过 Lecture 2 §1.6 的链式法则自动转换到顶点空间。这是 IPC 代码架构的核心设计思想——基类处理链式法则，子类只需实现 $\hat{\Psi}(\sigma)$ 及其导数。

### 1.2 Lamé 参数与工程量

两种材料模型都使用 **Lamé 参数** $\mu$（剪切模量）和 $\lambda$（第一 Lamé 参数），它们由工程中更常用的**杨氏模量** $E$（Young's modulus）和**泊松比** $\nu$（Poisson's ratio）换算：

$$\boxed{\mu = \frac{E}{2(1+\nu)}, \quad \lambda = \frac{E\nu}{(1+\nu)(1-2\nu)}}$$

**物理含义**：

| 参数 | 物理含义 | 典型效果 |
|------|----------|----------|
| $E$（杨氏模量） | 材料的"硬度"——拉伸时抵抗变形的能力 | $E$ 大 → 材料刚硬（如钢铁 $\sim 10^{11}$ Pa） |
| $\nu$（泊松比） | 拉伸时横向收缩的程度，范围 $[0, 0.5)$ | $\nu \to 0.5$ → 近似不可压缩（如橡胶） |
| $\mu$（剪切模量） | 抵抗**形状变化**的能力 | 控制剪切刚度 |
| $\lambda$ | 抵抗**体积变化**的能力 | 控制体积保持 |

> **数值例子**：取 $E = 10^5,\, \nu = 0.4$（IPC 默认值）：
> - $\mu = 10^5 / (2 \times 1.4) \approx 35714$
> - $\lambda = 10^5 \times 0.4 / (1.4 \times 0.2) \approx 142857$
>
> $\lambda \gg \mu$ 说明体积保持远比形状保持重要——这对橡胶类材料是合理的。

> **注意**：$\nu = 0.5$ 时 $\lambda \to \infty$（完全不可压缩），这会导致严重的数值病态。实践中通常取 $\nu \in [0.3, 0.49]$。

### 1.3 Neo-Hookean 模型

Neo-Hookean 是 IPC 的**默认材料模型**，也是非线性弹性力学中最重要的模型之一。

#### 1.3.1 能量密度函数

$$\boxed{\Psi_{\text{NH}}(\mathbf{F}) = \frac{\mu}{2}\big(\text{tr}(\mathbf{F}^T\mathbf{F}) - 3\big) - \mu\ln J + \frac{\lambda}{2}(\ln J)^2}$$

其中 $J = \det(\mathbf{F}) = \sigma_1\sigma_2\sigma_3$。

**用奇异值重写**——利用 $\text{tr}(\mathbf{F}^T\mathbf{F}) = \sigma_1^2 + \sigma_2^2 + \sigma_3^2$（Lecture 2 §1.3）：

$$\Psi_{\text{NH}}(\sigma_1, \sigma_2, \sigma_3) = \frac{\mu}{2}(\sigma_1^2 + \sigma_2^2 + \sigma_3^2 - 3) - \mu\ln(\sigma_1\sigma_2\sigma_3) + \frac{\lambda}{2}[\ln(\sigma_1\sigma_2\sigma_3)]^2$$

**逐项物理含义**：

| 项 | 公式 | 物理含义 | 无变形时 ($\sigma_i=1$) |
|----|------|----------|----------------------|
| 第一项 | $\frac{\mu}{2}(\sum\sigma_i^2 - 3)$ | **剪切能**：惩罚偏离恒等变形 | $= 0$ ✓ |
| 第二项 | $-\mu\ln J$ | **体积修正**：保证无变形时总能量为零 | $= 0$ ✓ |
| 第三项 | $\frac{\lambda}{2}(\ln J)^2$ | **体积惩罚**：惩罚体积变化 | $= 0$ ✓ |

**为什么需要第二项？** 如果只有第一项 $\frac{\mu}{2}(\sum\sigma_i^2 - 3)$，那么 $\sigma = (2, 1/\sqrt{2}, 1/\sqrt{2})$ 给出 $\sum\sigma_i^2 = 4 + 0.5 + 0.5 = 5$，能量为 $\mu$；但 $\sigma = (1, 1, 1)$（无变形）给出 $\sum\sigma_i^2 = 3$，能量为 $0$。看似合理？但考虑 $\sigma = (\sqrt{3}, 0^+, 0^+)$——体积趋于零，但 $\sum\sigma_i^2 \approx 3$，能量接近零！第二项 $-\mu\ln J$ 在 $J \to 0^+$ 时趋向 $+\infty$，修补了这个漏洞。

**体积保护行为**——这是 Neo-Hookean 最重要的性质：

$$J \to 0^+ \implies \ln J \to -\infty \implies \Psi \to +\infty$$

能量趋于无穷形成了一个天然的**势垒**（barrier），从能量角度阻止单元退化到零体积或负体积。这与 IPC 的障碍函数哲学完全一致——通过能量趋于无穷来禁止不可接受的构型。

#### 1.3.2 PK1 应力 $\mathbf{P}$（$\sigma$ 空间）

对每个奇异值求偏导：

$$\frac{\partial\Psi}{\partial\sigma_i} = \mu\sigma_i - \frac{\mu}{\sigma_i} + \frac{\lambda\ln J}{\sigma_i}$$

> **推导**：
> - $\frac{\partial}{\partial\sigma_i}\frac{\mu}{2}\sigma_i^2 = \mu\sigma_i$
> - $\frac{\partial}{\partial\sigma_i}(-\mu\ln J) = -\mu \cdot \frac{1}{\sigma_i}$（因为 $\ln J = \ln\sigma_1 + \ln\sigma_2 + \ln\sigma_3$，对 $\sigma_i$ 求导得 $1/\sigma_i$）
> - $\frac{\partial}{\partial\sigma_i}\frac{\lambda}{2}(\ln J)^2 = \lambda\ln J \cdot \frac{1}{\sigma_i}$（链式法则）

整理：

$$\boxed{\frac{\partial\Psi_{\text{NH}}}{\partial\sigma_i} = \mu\left(\sigma_i - \frac{1}{\sigma_i}\right) + \frac{\lambda\ln J}{\sigma_i}}$$

通过 Lecture 2 §1.6 Step 2 的公式 $\mathbf{P} = \mathbf{U}\,\text{diag}(\partial\Psi/\partial\sigma)\,\mathbf{V}^T$，可以将此转化为 $\mathbf{F}$ 空间的 PK1 应力。

#### 1.3.3 PK1 应力 $\mathbf{P}$（$\mathbf{F}$ 空间闭式）

Neo-Hookean 的特殊之处在于：它的 PK1 应力有一个**不需要 SVD 的闭式表达**。

$$\boxed{\mathbf{P}_{\text{NH}} = \mu(\mathbf{F} - \mathbf{F}^{-T}) + \lambda\ln J \cdot \mathbf{F}^{-T}}$$

**逐项推导**（使用 Lecture 2 §零 的矩阵微积分法则）：

**预备公式**：
- $\frac{\partial}{\partial\mathbf{F}}\text{tr}(\mathbf{F}^T\mathbf{F}) = 2\mathbf{F}$（Lecture 2 §0.2 例 3）
- $\frac{\partial\det\mathbf{F}}{\partial\mathbf{F}} = \det(\mathbf{F})\,\mathbf{F}^{-T}$（Lecture 2 §0.3.1）
- $\frac{\partial\ln J}{\partial\mathbf{F}} = \frac{1}{J} \cdot J\mathbf{F}^{-T} = \mathbf{F}^{-T}$（链式法则：$\frac{\partial\ln J}{\partial J} \cdot \frac{\partial J}{\partial\mathbf{F}}$）

**第一项**：

$$\frac{\partial}{\partial\mathbf{F}}\left[\frac{\mu}{2}\big(\text{tr}(\mathbf{F}^T\mathbf{F}) - 3\big)\right] = \frac{\mu}{2} \cdot 2\mathbf{F} = \mu\mathbf{F}$$

**第二项**：

$$\frac{\partial}{\partial\mathbf{F}}\left[-\mu\ln J\right] = -\mu\,\mathbf{F}^{-T}$$

**第三项**（链式法则——设 $g = \ln J$，求 $\frac{\lambda}{2}g^2$ 对 $\mathbf{F}$ 的导数）：

$$\frac{\partial}{\partial\mathbf{F}}\left[\frac{\lambda}{2}(\ln J)^2\right] = \lambda\ln J \cdot \frac{\partial\ln J}{\partial\mathbf{F}} = \lambda\ln J \cdot \mathbf{F}^{-T}$$

**合并三项**：

$$\mathbf{P} = \mu\mathbf{F} - \mu\mathbf{F}^{-T} + \lambda\ln J \cdot \mathbf{F}^{-T} = \mu(\mathbf{F} - \mathbf{F}^{-T}) + \lambda\ln J \cdot \mathbf{F}^{-T} \quad\square$$

> **验证（无变形情形）**：$\mathbf{F} = \mathbf{I}$ 时，$J = 1$，$\ln J = 0$，$\mathbf{F}^{-T} = \mathbf{I}$，所以 $\mathbf{P} = \mu(\mathbf{I} - \mathbf{I}) + 0 = \mathbf{0}$。✓ 无变形时应力为零。

#### 1.3.4 $\sigma$ 空间的 Hessian

二阶导数矩阵 $\partial^2\Psi/\partial\sigma^2$ 是 Lecture 2 §1.6 Step 4 中 A+B 分解的核心输入。

**对角元素**（$i = j$）：

$$\frac{\partial^2\Psi}{\partial\sigma_i^2} = \mu\left(1 + \frac{1}{\sigma_i^2}\right) - \frac{\lambda}{\sigma_i^2}(\ln J - 1)$$

> **推导**：对 $\frac{\partial\Psi}{\partial\sigma_i} = \mu\sigma_i - \mu/\sigma_i + \lambda\ln J/\sigma_i$ 再对 $\sigma_i$ 求导：
> - $\frac{\partial}{\partial\sigma_i}(\mu\sigma_i) = \mu$
> - $\frac{\partial}{\partial\sigma_i}(-\mu/\sigma_i) = \mu/\sigma_i^2$
> - $\frac{\partial}{\partial\sigma_i}(\lambda\ln J/\sigma_i)$：用商法则，$\frac{\sigma_i \cdot \lambda/\sigma_i - \lambda\ln J \cdot 1}{\sigma_i^2} = \frac{\lambda(1 - \ln J)}{\sigma_i^2}$
>
> 合并：$\mu + \mu/\sigma_i^2 + \lambda(1 - \ln J)/\sigma_i^2 = \mu(1 + 1/\sigma_i^2) - \lambda(\ln J - 1)/\sigma_i^2$

**非对角元素**（$i \neq j$）：

$$\frac{\partial^2\Psi}{\partial\sigma_i\partial\sigma_j} = \frac{\lambda}{\sigma_i\sigma_j}$$

> **推导**：$\frac{\partial\Psi}{\partial\sigma_i}$ 中只有 $\lambda\ln J/\sigma_i$ 包含 $\sigma_j$（通过 $\ln J = \sum_k \ln\sigma_k$），对 $\sigma_j$ 求导得 $\lambda/(\sigma_i\sigma_j)$。

### 1.4 Fixed Co-rotational 模型

Fixed Co-rotational（简称 FCR）是一种**计算更简单的替代模型**，特别适用于中小变形场景。

#### 1.4.1 能量密度函数

$$\boxed{\Psi_{\text{FCR}}(\sigma_1, \sigma_2, \sigma_3) = \mu\sum_{i=1}^{3}(\sigma_i - 1)^2 + \frac{\lambda}{2}(\sigma_1\sigma_2\sigma_3 - 1)^2}$$

等价的矩阵形式——利用 SVD $\mathbf{F} = \mathbf{U}\boldsymbol{\Sigma}\mathbf{V}^T$：

$$\Psi_{\text{FCR}} = \mu\|\mathbf{F} - \mathbf{R}\|_F^2 + \frac{\lambda}{2}(J - 1)^2$$

其中 $\mathbf{R} = \mathbf{U}\mathbf{V}^T$ 是 $\mathbf{F}$ 的**最近旋转矩阵**（来自极分解，Lecture 2 §1.5）。

> **两种形式为什么等价？**
> $\|\mathbf{F} - \mathbf{R}\|_F^2 = \|\mathbf{U}\boldsymbol{\Sigma}\mathbf{V}^T - \mathbf{U}\mathbf{V}^T\|_F^2 = \|\mathbf{U}(\boldsymbol{\Sigma} - \mathbf{I})\mathbf{V}^T\|_F^2$
> 正交矩阵不改变 Frobenius 范数（$\|QA\|_F = \|A\|_F$），所以 $= \|\boldsymbol{\Sigma} - \mathbf{I}\|_F^2 = \sum_i (\sigma_i - 1)^2$。

**各项的物理含义**：

| 项 | 公式 | 物理含义 |
|----|------|----------|
| 第一项 | $\mu\sum(\sigma_i - 1)^2$ | **形变能**：惩罚每个主拉伸偏离 1（纯旋转时 $\sigma_i = 1$，能量为零） |
| 第二项 | $\frac{\lambda}{2}(J-1)^2$ | **体积惩罚**：惩罚体积变化（$J = 1$ 时为零） |

**"Fixed" 的含义**：原始 Co-rotational 模型的体积项是 $\frac{\lambda}{2}(\sum\sigma_i - 3)^2$，用迹（trace）衡量体积。但 $\sum\sigma_i = 3$ 并不等价于 $J = \prod\sigma_i = 1$——例如 $\sigma = (2, 0.5, 1)$ 时 $\sum = 3.5$，$J = 1$。"Fixed" 版本用 $(J - 1)^2$ 替代 $(\sum\sigma_i - 3)^2$，更准确地衡量真正的体积变化。

#### 1.4.2 PK1 应力 $\mathbf{P}$

**$\sigma$ 空间的导数**：

$$\frac{\partial\Psi}{\partial\sigma_i} = 2\mu(\sigma_i - 1) + \lambda(J - 1)\prod_{j\neq i}\sigma_j$$

> **推导**：
> - 第一项：$\frac{\partial}{\partial\sigma_i}\mu(\sigma_i - 1)^2 = 2\mu(\sigma_i - 1)$
> - 第二项：$\frac{\partial}{\partial\sigma_i}\frac{\lambda}{2}(J - 1)^2 = \lambda(J - 1) \cdot \frac{\partial J}{\partial\sigma_i} = \lambda(J - 1)\prod_{j\neq i}\sigma_j$
>
> 其中 $\frac{\partial J}{\partial\sigma_i} = \frac{\partial(\sigma_1\sigma_2\sigma_3)}{\partial\sigma_i} = \prod_{j\neq i}\sigma_j$。

**$\mathbf{F}$ 空间的 PK1 应力**：

$$\boxed{\mathbf{P}_{\text{FCR}} = 2\mu(\mathbf{F} - \mathbf{U}\mathbf{V}^T) + \lambda(J-1) \cdot J\mathbf{F}^{-T}}$$

> **说明**：$J\mathbf{F}^{-T}$ 就是 $\mathbf{F}$ 的**余子矩阵**（cofactor matrix），记为 $\text{cof}(\mathbf{F})$。它等于 $\det(\mathbf{F}) \cdot \mathbf{F}^{-T}$。在代码中用余子矩阵而非显式求逆，避免了 $J \to 0$ 时的数值问题。

> **验证（无变形情形）**：$\mathbf{F} = \mathbf{I}$，$\mathbf{U} = \mathbf{V} = \mathbf{I}$，$J = 1$，所以 $\mathbf{P} = 2\mu(\mathbf{I} - \mathbf{I}) + 0 = \mathbf{0}$。✓

#### 1.4.3 $\sigma$ 空间的 Hessian

**对角元素**：

$$\frac{\partial^2\Psi}{\partial\sigma_i^2} = 2\mu + \lambda\left(\prod_{j\neq i}\sigma_j\right)^2$$

> **推导**：对 $\frac{\partial\Psi}{\partial\sigma_i} = 2\mu(\sigma_i - 1) + \lambda(J - 1)\prod_{j\neq i}\sigma_j$ 再对 $\sigma_i$ 求导：
> - $\frac{\partial}{\partial\sigma_i}2\mu(\sigma_i - 1) = 2\mu$
> - $\frac{\partial}{\partial\sigma_i}\lambda(J - 1)\prod_{j\neq i}\sigma_j$：注意 $\prod_{j\neq i}\sigma_j$ 不含 $\sigma_i$，但 $(J-1)$ 包含 $\sigma_i$，所以 $= \lambda \cdot \frac{\partial J}{\partial\sigma_i} \cdot \prod_{j\neq i}\sigma_j = \lambda(\prod_{j\neq i}\sigma_j)^2$

**非对角元素**（$i \neq j$，以 3D 为例）：

$$\frac{\partial^2\Psi}{\partial\sigma_i\partial\sigma_j} = \lambda\left[\sigma_k(J - 1) + \prod_{l\neq i}\sigma_l \cdot \prod_{l\neq j}\sigma_l\right], \quad k \neq i, k \neq j$$

> **推导**：对 $\frac{\partial\Psi}{\partial\sigma_i} = 2\mu(\sigma_i - 1) + \lambda(J - 1)\prod_{l\neq i}\sigma_l$ 对 $\sigma_j$ 求导（$j \neq i$）：
> - 第一项 $2\mu(\sigma_i - 1)$ 不含 $\sigma_j$，导数为 0
> - 第二项用乘积法则：$\lambda\left[\frac{\partial(J-1)}{\partial\sigma_j}\prod_{l\neq i}\sigma_l + (J-1)\frac{\partial\prod_{l\neq i}\sigma_l}{\partial\sigma_j}\right]$
>   - $\frac{\partial(J-1)}{\partial\sigma_j} = \prod_{l\neq j}\sigma_l$
>   - $\frac{\partial\prod_{l\neq i}\sigma_l}{\partial\sigma_j} = \sigma_k$（$k$ 是既不等于 $i$ 也不等于 $j$ 的那个索引）
>   - 所以 $= \lambda\left[\prod_{l\neq j}\sigma_l \cdot \prod_{l\neq i}\sigma_l + (J-1)\sigma_k\right]$

### 1.5 两种模型的对比

| 特性 | Neo-Hookean | Fixed Co-rotational |
|------|-------------|---------------------|
| 能量形式 | 含 $\ln J$（对数） | 含 $(J-1)^2$（多项式） |
| 体积保护 | $J\to 0^+$ 时 $\Psi\to +\infty$（天然 barrier） | $J = 0$ 时 $\Psi$ 有限（**不能阻止反转**） |
| 计算复杂度 | 需要 $\ln$、$1/\sigma$ 运算 | 纯多项式运算，更快 |
| 适用场景 | 大变形、需要体积保护 | 小到中等变形、追求速度 |
| PK1 闭式 | $\mu(\mathbf{F} - \mathbf{F}^{-T}) + \lambda\ln J \cdot \mathbf{F}^{-T}$（不需要 SVD） | $2\mu(\mathbf{F} - \mathbf{UV}^T) + \lambda(J-1)J\mathbf{F}^{-T}$（需要 SVD 得到 $\mathbf{R}$） |

**关键区别——体积保护**（为什么 IPC 默认选择 Neo-Hookean）：

考虑一个正在被压扁的四面体（$J \to 0^+$）：

- **Neo-Hookean**：$\Psi \supset -\mu\ln J \to +\infty$。能量无穷大形成势垒，从能量角度阻止退化。
- **Fixed Co-rotational**：$\Psi = \mu\sum(\sigma_i-1)^2 + \frac{\lambda}{2}(0-1)^2$。能量有限！对 $J < 0$（反转）甚至没有惩罚。

这与 IPC 的整体哲学一致——通过能量趋于无穷来禁止不可接受的构型。Neo-Hookean 的对数项提供了**材料层面**的体积保护，与 IPC 的**接触层面**barrier 函数双重保障。

> **数值例子**：取 $\sigma = (0.01, 0.01, 0.01)$（体积被压到原来的百万分之一），$\mu = 35714$，$\lambda = 142857$：
> - Neo-Hookean：$-\mu\ln J = -35714\ln(10^{-6}) \approx 35714 \times 13.8 \approx 493,000$。巨大！
> - Fixed Co-rotational：$\mu\sum(0.01-1)^2 \approx 35714 \times 2.94 \approx 105,000$，$\frac{\lambda}{2}(10^{-6}-1)^2 \approx 71,428$。总和有限。

### 1.6 Hessian 的 A+B 分解

这部分理论已经移到 Lecture 2 §1.6 Step 4，因为它本质上不是某个具体材料模型的专属推导，而是一个**通用的谱 Hessian 映射问题**：如何把

$$
\frac{\partial^2\Psi}{\partial\boldsymbol{\sigma}^2}
\quad\text{和}\quad
\frac{\partial\Psi}{\partial\boldsymbol{\sigma}}
$$

组织成完整的

$$
\frac{\partial\mathbf{P}}{\partial\mathbf{F}}.
$$

Lecture 2 现在已经把这一层的数学细节展开，包括：

- 如何对 $\mathbf{F} = \mathbf{U}\boldsymbol{\Sigma}\mathbf{V}^T$ 使用乘积法则取微分
- 为什么 $\mathbf{U}^T d\mathbf{U}$、$\mathbf{V}^T d\mathbf{V}$ 是反对称矩阵
- 为什么对角扰动给出 A 块，而非对角扰动会形成每对 $(i,j)$ 的 $2\times 2$ B 块
- 为什么最后能写成 $(\mathbf{U}\otimes\mathbf{V})\,\mathbf{M}\,(\mathbf{U}\otimes\mathbf{V})^T$

本课只保留和材料模型直接相关的部分：

- §1.3.4 / §1.4.3 给出材料特定的 $\partial^2\Psi/\partial\sigma^2$
- 子类还需要提供 B 块里的材料相关系数 $\alpha_{ij}$（代码中是 `compute_BLeftCoef()`）
- 基类 `Energy<dim>` 再把这些量组装成完整的 `dP/dF`

也就是说，Lecture 2 负责解释**为什么 A+B 分解成立**，本课负责解释**不同材料往 A 和 B 里填什么数**。

---

## 二、代码架构与公式对应

> 本节将 §一 的数学框架落地到代码。先看系统架构，再逐个模块展开。

### 2.1 系统架构总览

**类层次结构**（Template Method 设计模式）：

```
Energy<dim>（基类）
├── compute_E(σ)                     [纯虚函数：子类实现]
├── compute_dE_div_dsigma(σ)         [纯虚函数：子类实现]
├── compute_d2E_div_dsigma2(σ)       [纯虚函数：子类实现]
├── compute_BLeftCoef(σ)             [纯虚函数：子类实现，提供 B 块材料系数]
├── compute_dE_div_dF(F, svd)        [纯虚函数：子类可选实现]
├── compute_dP_div_dF(svd)           [基类统一实现：Lecture 2 §1.6 Step 4 的 A+B 分解]
├── computeEnergyValBySVD()          [基类模板方法：遍历单元 → 调用 compute_E]
├── computeGradientByPK()            [基类模板方法：遍历单元 → 调用 compute_dE_div_dF → 装配]
└── computeHessianByPK()             [基类模板方法：遍历单元 → 调用 compute_dP_div_dF → 装配]

NeoHookeanEnergy<dim>（子类）          FixedCoRotEnergy<dim>（子类）
├── compute_E(σ): §1.3.1              ├── compute_E(σ): §1.4.1
├── compute_dE_div_dsigma(σ): §1.3.2  ├── compute_dE_div_dsigma(σ): §1.4.2
├── compute_d2E_div_dsigma2(σ): §1.3.4├── compute_d2E_div_dsigma2(σ): §1.4.3
├── compute_BLeftCoef(σ): 见 Lecture 2 §1.6 Step 4  ├── compute_BLeftCoef(σ): 见 Lecture 2 §1.6 Step 4
├── compute_dE_div_dF(F): §1.3.3 ✓   ├── compute_dE_div_dF(F): §1.4.2 ✓
└── 构造函数: Energy(true)             └── 构造函数: Energy(false)
```

**关键设计决策**：
- 基类 `Energy<dim>` 实现了**通用的计算框架**（遍历单元、SVD 分解、A+B 组装、装配到全局），子类只需提供**材料特定的公式**（$\Psi$ 及其导数）。
- 构造函数参数 `needElemInvSafeGuard`：Neo-Hookean 传 `true`（因为 $\ln J$ 要求 $J > 0$，需要在线搜索中保证不反转），Fixed Co-rotational 传 `false`。

**调用链**（以梯度计算为例）：

```
NeoHookeanEnergy::computeGradient()
  → Base::computeGradientByPK(data, svd, F, coef, gradient)
    → [并行遍历每个单元 e]
       → IglUtils::computeDeformationGradient(data, e, F[e])     // 计算 F
       → AutoFlipSVD(F[e])                                        // SVD 分解
       → this->compute_dE_div_dF(F[e], svd[e], u[e], λ[e], P)   // 子类：P = ∂Ψ/∂F
       → IglUtils::dF_div_dx_mult(P, data, e, gradient_e)        // P → ∂E/∂x（Lecture 2 §1.6 Step 3）
    → [装配到全局梯度向量]
```

### 2.2 Neo-Hookean 能量计算（对应 §1.3.1）

**关键代码**（`NeoHookeanEnergy.cpp` lines 63-74）：

```cpp
void NeoHookeanEnergy<dim>::compute_E(
    const Eigen::Matrix<double, dim, 1>& singularValues,  // σ = (σ₁, σ₂, σ₃)
    double u, double lambda,                                // μ, λ（Lamé 参数）
    double& E) const
{
    const double sigma2Sum = singularValues.squaredNorm();  // σ₁² + σ₂² + σ₃²
    const double sigmaProd = singularValues.prod();          // J = σ₁σ₂σ₃
    const double log_sigmaProd = std::log(sigmaProd);        // ln J

    E = u / 2.0 * (sigma2Sum - dim)                         // μ/2(Σσᵢ² - 3)
        - (u - lambda / 2.0 * log_sigmaProd)                // -(μ - λ/2·lnJ)
        * log_sigmaProd;                                     //  · lnJ
}
```

**公式对应**：代码写法 $-(\mu - \frac{\lambda}{2}\ln J)\ln J$ 等价于 §1.3.1 中的 $-\mu\ln J + \frac{\lambda}{2}(\ln J)^2$：

$$-\left(\mu - \frac{\lambda}{2}\ln J\right)\ln J = -\mu\ln J + \frac{\lambda}{2}(\ln J)^2 \quad\checkmark$$

这是一个纯代数化简，减少了一次乘法运算。

### 2.3 Neo-Hookean 梯度计算（对应 §1.3.2 和 §1.3.3）

**$\sigma$ 空间梯度**（`NeoHookeanEnergy.cpp` lines 79-96）：

```cpp
void NeoHookeanEnergy<dim>::compute_dE_div_dsigma(
    const Eigen::Matrix<double, dim, 1>& singularValues,
    double u, double lambda,
    Eigen::Matrix<double, dim, 1>& dE_div_dsigma) const
{
    const double log_sigmaProd = std::log(singularValues.prod());  // ln J

    const double inv0 = 1.0 / singularValues[0];                   // 1/σ₁
    dE_div_dsigma[0] = u * (singularValues[0] - inv0)              // μ(σ₁ - 1/σ₁)
                        + lambda * inv0 * log_sigmaProd;            // + λ·lnJ/σ₁
    // 对应 §1.3.2: ∂Ψ/∂σᵢ = μ(σᵢ - 1/σᵢ) + λ·lnJ/σᵢ
    // ... σ₂, σ₃ 同理
}
```

**$\mathbf{F}$ 空间 PK1 应力**（`NeoHookeanEnergy.cpp` lines 139-153）：

```cpp
void NeoHookeanEnergy<dim>::compute_dE_div_dF(
    const Eigen::Matrix<double, dim, dim>& F,
    const AutoFlipSVD<Eigen::Matrix<double, dim, dim>>& svd,
    double u, double lambda,
    Eigen::Matrix<double, dim, dim>& dE_div_dF) const
{
    const double J = svd.singularValues().prod();                    // J = det(F)
    Eigen::Matrix<double, dim, dim> FInvT;
    IglUtils::computeCofactorMtr(F, FInvT);                         // FInvT = cof(F) = J·F⁻ᵀ
    FInvT /= J;                                                      // FInvT = F⁻ᵀ
    dE_div_dF = u * (F - FInvT) + lambda * std::log(J) * FInvT;    // §1.3.3: P = μ(F - F⁻ᵀ) + λlnJ·F⁻ᵀ
}
```

**实现细节**：
- `computeCofactorMtr(F, A)` 计算的是余子矩阵 $\text{cof}(\mathbf{F}) = J\mathbf{F}^{-T}$，**不需要矩阵求逆**——直接用叉积公式（3D）或换位公式（2D）计算。除以 $J$ 后得到 $\mathbf{F}^{-T}$。
- 为什么不直接 `F.inverse().transpose()`？余子矩阵公式在 $J$ 接近零时数值更稳定。

### 2.4 Fixed Co-rotational 能量与梯度（对应 §1.4）

**能量**（`FixedCoRotEnergy.cpp` lines 68-74）：

```cpp
void FixedCoRotEnergy<dim>::compute_E(
    const Eigen::Matrix<double, dim, 1>& singularValues,
    double u, double lambda, double& E) const
{
    const double sigmam12Sum = (singularValues
        - Eigen::Matrix<double, dim, 1>::Ones()).squaredNorm();  // Σ(σᵢ - 1)²
    const double sigmaProdm1 = singularValues.prod() - 1.0;      // J - 1

    E = u * sigmam12Sum                                           // μ·Σ(σᵢ-1)²  (§1.4.1 第一项)
        + lambda / 2.0 * sigmaProdm1 * sigmaProdm1;              // λ/2·(J-1)²   (§1.4.1 第二项)
}
```

**$\sigma$ 空间梯度**（`FixedCoRotEnergy.cpp` lines 78-99）：

```cpp
void FixedCoRotEnergy<dim>::compute_dE_div_dsigma(...) const
{
    const double sigmaProdm1lambda = lambda * (singularValues.prod() - 1.0);  // λ(J-1)
    Eigen::Matrix<double, dim, 1> sigmaProd_noI;
    // sigmaProd_noI[i] = ∏_{j≠i} σⱼ
    sigmaProd_noI[0] = singularValues[1] * singularValues[2];  // σ₂σ₃
    sigmaProd_noI[1] = singularValues[2] * singularValues[0];  // σ₃σ₁
    sigmaProd_noI[2] = singularValues[0] * singularValues[1];  // σ₁σ₂

    double _2u = u * 2;
    dE_div_dsigma[0] = _2u * (singularValues[0] - 1.0)        // 2μ(σ₁ - 1)
                        + sigmaProd_noI[0] * sigmaProdm1lambda; // + λ(J-1)·σ₂σ₃
    // 对应 §1.4.2: ∂Ψ/∂σᵢ = 2μ(σᵢ - 1) + λ(J-1)∏_{j≠i}σⱼ
}
```

**PK1 应力**（`FixedCoRotEnergy.cpp` lines 145-153）：

```cpp
void FixedCoRotEnergy<dim>::compute_dE_div_dF(...) const
{
    Eigen::Matrix<double, dim, dim> JFInvT;
    IglUtils::computeCofactorMtr(F, JFInvT);                    // cof(F) = J·F⁻ᵀ（不除以 J！）
    dE_div_dF = u * 2 * (F - svd.matrixU() * svd.matrixV().transpose())  // 2μ(F - R)
                + lambda * (svd.singularValues().prod() - 1) * JFInvT;    // + λ(J-1)·J·F⁻ᵀ
    // 对应 §1.4.2 F 空间公式
}
```

**关键差异**：注意 Neo-Hookean 用 `FInvT /= J` 得到 $\mathbf{F}^{-T}$，而 Fixed Co-rotational **直接用余子矩阵** $J\mathbf{F}^{-T}$（因为公式本身就含 $J$）。

### 2.5 A+B 分解的代码实现（对应 Lecture 2 §1.6 Step 4）

**关键代码**（`Energy.cpp` `compute_dP_div_dF()` 方法）：

**Step 1：计算 A 部分并做 SPD 投影**：

```cpp
// 从子类获取 σ 空间的一阶和二阶导数
compute_dE_div_dsigma(sigma, u, lambda, dE_div_dsigma);    // ∂Ψ/∂σ
compute_d2E_div_dsigma2(sigma, u, lambda, d2E_div_dsigma2); // ∂²Ψ/∂σ²  (= A)
if (projectSPD) {
    IglUtils::makePD(d2E_div_dsigma2);  // 将 A 投影到半正定锥
}
```

**Step 2：计算 B 部分**（三对奇异值各一个 $2\times 2$ 矩阵）：

```cpp
for (int cI = 0; cI < Cdim2; cI++) {  // Cdim2 = 3（3D 时有 3 对）
    int cI_post = (cI + 1) % dim;

    // β = (∂Ψ/∂σᵢ + ∂Ψ/∂σⱼ) / (2(σᵢ + σⱼ))   (Lecture 2 §1.6 Step 4 通用公式)
    double rightCoef = dE_div_dsigma[cI] + dE_div_dsigma[cI_post];
    double sum_sigma = sigma[cI] + sigma[cI_post];
    if (sum_sigma < 1e-6) {
        rightCoef /= 2.0 * 1e-6;       // 安全截断，防止除零
    } else {
        rightCoef /= 2.0 * sum_sigma;
    }

    const double& leftCoef = BLeftCoef[cI];  // α（由子类提供）
    B[cI](0, 0) = B[cI](1, 1) = leftCoef + rightCoef;  // α + β
    B[cI](0, 1) = B[cI](1, 0) = leftCoef - rightCoef;  // α - β
    if (projectSPD) {
        IglUtils::makePD2d(B[cI]);    // 每个 2×2 块单独做 SPD 投影
    }
}
```

**Step 3：将 A、B 填入 $9\times 9$ 矩阵 M**：

```cpp
Eigen::Matrix<double, 9, 9> M;
M.setZero();
// A 部分：占据位置 (0,0),(0,4),(0,8),(4,0),(4,4),(4,8),(8,0),(8,4),(8,8)
M(0, 0) = w * d2E_div_dsigma2(0, 0);
M(0, 4) = w * d2E_div_dsigma2(0, 1);
// ... 共 9 个位置

// B01：占据 (1,1),(1,3),(3,1),(3,3)
M(1, 1) = w * B[0](0, 0);  M(1, 3) = w * B[0](0, 1);
M(3, 1) = w * B[0](1, 0);  M(3, 3) = w * B[0](1, 1);
// B12, B20 类似
```

**Step 4：旋转回全局坐标系** $\frac{\partial\mathbf{P}}{\partial\mathbf{F}} = (\mathbf{U}\otimes\mathbf{V})\mathbf{M}(\mathbf{U}\otimes\mathbf{V})^T$：

```cpp
for (int i = 0; i < dim; i++)
    for (int j = 0; j < dim; j++)
        for (int r = 0; r < dim; r++)
            for (int s = 0; s < dim; s++) {
                // wdP_div_dF(ij, rs) = Σ_{ab} M(a,b) · U(i,a/dim)V(j,a%dim) · U(r,b/dim)V(s,b%dim)
                // 只计算上三角，下三角通过对称性填充
            }
```

> 这个四重循环实质上是在计算矩阵乘法 $(\mathbf{U}\otimes\mathbf{V})\mathbf{M}(\mathbf{U}\otimes\mathbf{V})^T$，但由于 $\mathbf{M}$ 是稀疏的（只有 A 的 9 个位置和 B 的 12 个位置非零），代码直接枚举非零项进行求和，避免了完整的 $9\times 9 \times 9\times 9$ 乘法。

### 2.6 材料配置与选择

**配置定义**（`Config.hpp` lines 23-25, 92-93）：

```cpp
enum EnergyType { ET_NH, ET_FCR };   // 两种可选模型
double YM = 1e5, PR = 0.4;           // 默认：杨氏模量 10⁵，泊松比 0.4
EnergyType energyType = ET_NH;        // 默认使用 Neo-Hookean
```

**Lamé 参数计算**（`Mesh.cpp` lines 661-664）：

```cpp
void Mesh<dim>::setLameParam(double YM, double PR)
{
    u = Eigen::VectorXd::Constant(F.rows(), YM / 2.0 / (1.0 + PR));           // μ = E/2(1+ν)   (§1.2)
    lambda = Eigen::VectorXd::Constant(F.rows(), YM * PR / (1.0 + PR) / (1.0 - 2.0 * PR));  // λ (§1.2)
}
```

注意 `u` 和 `lambda` 是**逐单元**的向量（`VectorXd`），支持不同单元使用不同材料参数（通过 `componentMaterial` 机制）。

**运行时实例化**（`main.cpp` lines 1384-1392）：

```cpp
switch (config.energyType) {
case IPC::ET_NH:
    energyTerms.emplace_back(new IPC::NeoHookeanEnergy<DIM>());   // 创建 Neo-Hookean 实例
    break;
case IPC::ET_FCR:
    energyTerms.emplace_back(new IPC::FixedCoRotEnergy<DIM>());   // 创建 Co-rotational 实例
    break;
}
```

**输入文件配置方式**（在场景描述文件中）：

```
energy NH          # 或 FCR
YM 1e5             # 杨氏模量
PR 0.4             # 泊松比
```

### 2.7 构造函数参数 `needElemInvSafeGuard` 的含义

```cpp
NeoHookeanEnergy<dim>::NeoHookeanEnergy(void) : Energy<dim>(true) {}   // NH: true
FixedCoRotEnergy<dim>::FixedCoRotEnergy(void) : Energy<dim>(false) {}  // FCR: false
```

这个布尔值控制的是**线搜索中的安全步长过滤**（`filterStepSize()`）：
- Neo-Hookean 需要 $J > 0$（$\ln J$ 要求正行列式），所以传 `true`——线搜索会确保步长不会导致任何单元反转。
- Fixed Co-rotational 的 $(J-1)^2$ 在 $J \leq 0$ 时也有定义（只是物理上无意义），不需要额外保护。

这是 §1.5 中"体积保护"差异的**代码层面体现**。

### 2.8 有限差分验证

基类提供了完整的有限差分验证方法（`Energy.hpp`）：

```cpp
virtual void checkGradient(const Mesh<dim>& data) const;   // 验证：∇E ≈ (E(x+εeᵢ) - E(x-εeᵢ))/(2ε)
virtual void checkHessian(const Mesh<dim>& data, bool triplet = false) const;  // 验证 Hessian
virtual void unitTest_dE_div_dsigma(std::ostream& os) const;   // σ 空间梯度验证
virtual void unitTest_d2E_div_dsigma2(std::ostream& os) const; // σ 空间 Hessian 验证
virtual void unitTest_BLeftCoef(std::ostream& os) const;        // B 矩阵系数验证
virtual void unitTest_dE_div_dF(std::ostream& os) const;       // F 空间 PK1 验证
virtual void unitTest_dP_div_dF(std::ostream& os) const;       // 完整 dP/dF 验证
```

此外，`checkEnergyVal()` 验证无变形时能量为零——两个子类都检查 $\mathbf{F} = \mathbf{I}$ 时 $\Psi = 0$。

---

## 三、论文精读

### 3.1 论文中材料模型的使用

IPC 论文的核心贡献在接触处理，材料模型是"插口"而非创新点。论文中材料相关的内容分散在 Section 7 (Evaluation) 中。

**主要观察**：

- 论文大部分实验使用 **Neo-Hookean** 模型——因为它的体积保护与 IPC 的 barrier 方法哲学一致
- 杨氏模量在不同实验中变化很大：从 $10^4$（软体）到 $10^8$（近刚体），覆盖了从果冻到金属的整个刚度谱
- 泊松比通常取 $0.3$ 或 $0.4$

### 3.2 材料参数的工程直觉

论文中使用的典型材料参数参考（无量纲化后）：

| 场景 | 杨氏模量 $E$ | 泊松比 $\nu$ | 效果 |
|------|-------------|-------------|------|
| 果冻/软体 | $10^3 \sim 10^4$ | 0.4–0.49 | 大变形，弹性回复 |
| 橡胶 | $10^5 \sim 10^6$ | 0.45–0.49 | 中等变形，近不可压缩 |
| 布料模拟 | $10^6 \sim 10^7$ | 0.3 | 薄壳，面内刚性 |
| 近刚体 | $10^8 \sim 10^{10}$ | 0.3 | 极小变形 |

> **阅读建议**：在论文 PDF 中搜索 "Neo-Hookean"、"Young's modulus"、"Poisson" 可以快速定位到具体的参数设置。Section 7 的每个子实验通常在开头说明材料参数。

---

## 四、课后练习

1. **概念题**：为什么说 Neo-Hookean 模型的 $-\mu\ln J$ 项提供了"天然的 barrier"？如果去掉这一项，会出现什么问题？给出一个具体的 $\sigma$ 值说明。

2. **推导题**：推导 Fixed Co-rotational 模型的 $\mathbf{F}$ 空间 PK1 应力闭式表达式。提示：从 $\sigma$ 空间的 $\partial\Psi/\partial\sigma_i$ 出发，利用 Lecture 2 §1.6 Step 2 的 $\mathbf{P} = \mathbf{U}\,\text{diag}(\partial\Psi/\partial\sigma)\,\mathbf{V}^T$，然后化简为包含 $\mathbf{F}$、$\mathbf{R} = \mathbf{UV}^T$ 和 $J\mathbf{F}^{-T}$ 的形式。

3. **计算题**：给定 $\mathbf{F} = \begin{pmatrix} 2 & 0 & 0 \\ 0 & 0.5 & 0 \\ 0 & 0 & 1.5 \end{pmatrix}$，$E = 10^5$，$\nu = 0.4$。
   - (a) 计算 Lamé 参数 $\mu, \lambda$
   - (b) 分别计算 Neo-Hookean 和 Fixed Co-rotational 的 $\Psi$
   - (c) 分别计算两种模型的 $\partial\Psi/\partial\sigma_1$

4. **代码阅读**：在 `NeoHookeanEnergy.cpp` 的 `compute_E()` 中，代码写的是 `-(u - lambda/2.0 * log_sigmaProd) * log_sigmaProd` 而非 `- u * log_sigmaProd + lambda/2.0 * log_sigmaProd * log_sigmaProd`。验证两种写法在数学上等价，并思考为什么代码选择了前一种。

5. **实验题**（选做）：修改 `input/tutorialExamples/2cubesFall.txt`，分别用 `energy NH` 和 `energy FCR` 运行：
   - 对比大变形下两种模型的体积保持能力
   - 将 `YM` 从默认值 $10^5$ 改为 $10^3$，观察变形行为变化
   - 将 `PR` 改为 $0.49$，观察近不可压缩行为

---

## 五、术语表

| 英文 | 中文 | 首次出现 |
|------|------|----------|
| Hyperelastic | 超弹性 | §1.1 |
| Isotropic | 各向同性 | §1.1 |
| Path-independent | 路径无关 | §1.1 |
| Young's modulus $E$ | 杨氏模量 | §1.2 |
| Poisson's ratio $\nu$ | 泊松比 | §1.2 |
| Lamé parameters $\mu, \lambda$ | Lamé 参数 | §1.2 |
| Shear modulus $\mu$ | 剪切模量 | §1.2 |
| Neo-Hookean | Neo-Hookean（模型名，不翻译） | §1.3 |
| Fixed Co-rotational | Fixed Co-rotational（模型名，不翻译） | §1.4 |
| Cofactor matrix | 余子矩阵 | §1.4.2 |
| SPD projection | 半正定投影 | §2.5 |
| Template Method pattern | 模板方法模式 | §2.1 |
| Element inversion safeguard | 单元反转保护 | §2.7 |

---

## 六、下节预告

**第 4 课：有限元方法基础——四面体离散化**

本课我们始终在单元层面讨论——一个四面体内部的 $\Psi(\mathbf{F})$、$\mathbf{P}$、Hessian。但实际的仿真对象由**成千上万个四面体**拼成。如何从连续体 PDE 出发，通过有限元离散化，得到我们一直在使用的边矩阵 $\mathbf{D}_s$、$\mathbf{D}_m$？质量矩阵 $\mathbf{M}$ 是怎么来的？下一课将回答这些问题，补上从"连续介质"到"离散计算"的最后一环。
