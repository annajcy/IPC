# 第 3 课：超弹性材料模型——Neo-Hookean 与 Fixed Co-rotational

> **所属部分**：第一部分 · 问题定义与连续介质力学基础
> **关键文件**：`src/Energy/IsotropicEnergy.hpp/cpp`, `src/Energy/Physics_Elasticity/NeoHookeanEnergy.hpp/cpp`, `src/Energy/Physics_Elasticity/FixedCoRotEnergy.hpp/cpp`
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

这意味着我们只需在**奇异值空间**中定义材料行为（一个 3 变量的标量函数），然后通过 Lecture 2 §1.6 的链式法则自动转换到顶点空间。这是 IPC 代码架构的核心设计思想——`IsotropicEnergy` 处理中间的谱链路与链式法则，材料子类只需实现 $\hat{\Psi}(\sigma)$ 及其导数。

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
- `IsotropicEnergy<dim>` 再把这些量组装成完整的 `dP/dF`

也就是说，Lecture 2 负责解释**为什么 A+B 分解成立**，本课负责解释**不同材料往 A 和 B 里填什么数**。

---

## 二、代码架构与公式对应

> 本节将 §一 的数学框架落地到代码。先看系统架构，再逐个模块展开。

### 2.1 系统架构总览

**类层次结构**（Template Method 设计模式）：

```
Energy<dim>（通用基类）
├── computeEnergyVal(...)            [纯虚接口：总能量]
├── computeGradient(...)             [纯虚接口：全局梯度]
├── computeHessian(...)              [纯虚接口：全局 Hessian]
├── checkGradient() / checkHessian() [通用有限差分验证]
└── filterStepSize()                 [通用步长 safeguard]

IsotropicEnergy<dim>（各向同性谱材料基类）
├── compute_E(σ)                     [纯虚函数：材料子类实现]
├── compute_dE_div_dsigma(σ)         [纯虚函数：材料子类实现]
├── compute_d2E_div_dsigma2(σ)       [纯虚函数：材料子类实现]
├── compute_BLeftCoef(σ)             [纯虚函数：材料子类实现，提供 B 块材料系数]
├── compute_dE_div_dF(F, svd)        [默认实现：U diag(dE/dσ) Vᵀ]
├── compute_dP_div_dF(svd)           [统一实现：Lecture 2 §1.6 Step 4 的 A+B 分解]
├── computeEnergyValBySVD()          [模板方法：遍历单元 → 调用 compute_E]
├── computeGradientByPK()            [模板方法：遍历单元 → 调用 compute_dE_div_dF → 装配]
└── computeHessianByPK()             [模板方法：遍历单元 → 调用 compute_dP_div_dF → 装配]

NeoHookeanEnergy<dim>（子类）            FixedCoRotEnergy<dim>（子类）
├── compute_E(σ): §1.3.1                ├── compute_E(σ): §1.4.1
├── compute_dE_div_dsigma(σ): §1.3.2    ├── compute_dE_div_dsigma(σ): §1.4.2
├── compute_d2E_div_dsigma2(σ): §1.3.4  ├── compute_d2E_div_dsigma2(σ): §1.4.3
├── compute_BLeftCoef(σ): 见 Lecture 2 §1.6 Step 4  ├── compute_BLeftCoef(σ): 见 Lecture 2 §1.6 Step 4
└── 构造函数: IsotropicEnergy(true)     └── 构造函数: IsotropicEnergy(false)
```

**关键设计决策**：
- `Energy<dim>` 现在只保留真正通用的“总能量 / 全局梯度 / 全局 Hessian”接口。
- `IsotropicEnergy<dim>` 统一承接**各向同性谱材料**的计算框架：遍历单元、SVD 分解、A+B 组装、装配到全局。
- 具体材料子类只需提供**谱空间里的材料公式**（$\Psi$ 及其导数）；$\mathbf{P}=\partial\Psi/\partial\mathbf{F}$ 由 `IsotropicEnergy` 默认通过 $U \operatorname{diag}(dE/d\sigma) V^T$ 旋回得到。
- 构造函数参数 `needElemInvSafeGuard`：Neo-Hookean 传 `true`（因为 $\ln J$ 要求 $J > 0$，需要在线搜索中保证不反转），Fixed Co-rotational 传 `false`。

**调用链**（以梯度计算为例）：

```
IsotropicEnergy::computeGradient()
  → computeGradientByPK(data, svd, F, coef, gradient)
    → [并行遍历每个单元 e]
       → IglUtils::computeDeformationGradient(data, e, F[e])     // 计算 F
       → AutoFlipSVD(F[e])                                        // SVD 分解
       → IsotropicEnergy::compute_dE_div_dF(F[e], svd[e], u[e], λ[e], P)
           = U_e · diag(∂Ψ/∂σ) · V_e^T
       → IglUtils::dF_div_dx_mult(P, data, e, gradient_e)        // P → ∂E/∂x（Lecture 2 §1.6 Step 3）
    → [装配到全局梯度向量]
```

### 2.2 Neo-Hookean 能量计算（对应 §1.3.1）

**关键代码**（`NeoHookeanEnergy.cpp`）：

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

**$\sigma$ 空间梯度**（`NeoHookeanEnergy.cpp`）：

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

**$\mathbf{F}$ 空间 PK1 应力**（现在由 [IsotropicEnergy.cpp](/Users/jinceyang/Desktop/codebase/IPC/src/Energy/IsotropicEnergy.cpp#L349) 默认实现）：

```cpp
void IsotropicEnergy<dim>::compute_dE_div_dF(
    const Eigen::Matrix<double, dim, dim>& F,
    const AutoFlipSVD<Eigen::Matrix<double, dim, dim>>& svd,
    double u, double lambda,
    Eigen::Matrix<double, dim, dim>& dE_div_dF) const
{
    Eigen::Matrix<double, dim, 1> dE_div_dsigma;
    compute_dE_div_dsigma(svd.singularValues(), u, lambda, dE_div_dsigma);
    dE_div_dF = svd.matrixU() * dE_div_dsigma.asDiagonal() * svd.matrixV().transpose();
}
```

对 Neo-Hookean，把 §1.3.2 的
$$
\frac{\partial \Psi}{\partial \sigma_i}
=
\mu\left(\sigma_i - \frac{1}{\sigma_i}\right)
+ \lambda \frac{\ln J}{\sigma_i}
$$
代回
$$
\mathbf{P}=U\,\operatorname{diag}\!\left(\frac{\partial \Psi}{\partial \sigma}\right)V^T
$$
后，就会恢复成熟悉的闭式公式：
$$
\mathbf{P}
=
\mu(\mathbf{F} - \mathbf{F}^{-T})
+ \lambda \ln J\,\mathbf{F}^{-T}.
$$

也就是说，**Neo-Hookean 不再在子类里手写 `dE/dF`，但数学上得到的 $\mathbf{P}$ 完全相同。**

### 2.4 Fixed Co-rotational 能量与梯度（对应 §1.4）

**能量**（`FixedCoRotEnergy.cpp`）：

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

**$\sigma$ 空间梯度**（`FixedCoRotEnergy.cpp`）：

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

**PK1 应力**（同样由 `IsotropicEnergy::compute_dE_div_dF()` 默认实现）：

```cpp
compute_dE_div_dsigma(svd.singularValues(), u, lambda, dE_div_dsigma);
dE_div_dF = svd.matrixU() * dE_div_dsigma.asDiagonal() * svd.matrixV().transpose();
```

对 Fixed Co-rotational，把
$$
\frac{\partial \Psi}{\partial \sigma_i}
=
2\mu(\sigma_i - 1) + \lambda(J-1)\prod_{j\ne i}\sigma_j
$$
旋回到 $\mathbf{F}$ 空间后，会得到与旧实现等价的闭式形式：
$$
\mathbf{P}
=
2\mu(\mathbf{F} - \mathbf{R})
+ \lambda (J-1)\,J\mathbf{F}^{-T},
\qquad
\mathbf{R}=UV^T.
$$

所以重构后的代码结构是：**材料子类只负责谱导数；`IsotropicEnergy` 统一负责把它们变成 PK1 应力。**

### 2.5 Hessian 代码链放到 Lecture 2

从这一课的定位来说，Hessian 相关内容最好分成两层看：

1. **材料层**：Neo-Hookean / Fixed Co-rotational 分别给出
   $$
   \frac{\partial \Psi}{\partial \sigma},
   \qquad
   \frac{\partial^2 \Psi}{\partial \sigma^2},
   \qquad
   \alpha_{ij} \text{（B 块系数）}
   $$
2. **通用装配层**：`IsotropicEnergy<dim>` 如何把这些量组装成
   $$
   \frac{\partial \operatorname{vec}(w\mathbf{P})}{\partial \operatorname{vec}(\mathbf{F})}
   $$
   再通过
   $$
   \mathbf{H}_e = \mathbf{J}^T \mathbf{K}_F \mathbf{J}
   $$
   变成单元 Hessian。

第二层本质上不依赖具体材料，而是 Lecture 2 里“谱 Hessian + 链式法则”的通用内容。因此这部分已经统一移到 `lecture02`：

- A+B 分解如何得到
  $$
  \frac{\partial \operatorname{vec}(w\mathbf{P})}{\partial \operatorname{vec}(\mathbf{F})}
  $$
- 为什么 `legacy` / `gop` / `kron` 都是在实现
  $$
  \mathbf{H}_e = \mathbf{J}^T \mathbf{K}_F \mathbf{J}
  $$
- `G` 算子和 Kronecker 写法为什么等价

本课保留材料模型本身，即“往 A 和 B 里填什么数”；通用 Hessian 代码链请直接看 Lecture 2 §2.5。

### 2.6 材料配置与选择

**配置定义**（`Config.hpp`）：

```cpp
enum EnergyType { ET_NH, ET_FCR };   // 两种可选模型
double YM = 1e5, PR = 0.4;           // 默认：杨氏模量 10⁵，泊松比 0.4
EnergyType energyType = ET_NH;        // 默认使用 Neo-Hookean
```

**Lamé 参数计算**（`Mesh.cpp`）：

```cpp
void Mesh<dim>::setLameParam(double YM, double PR)
{
    u = Eigen::VectorXd::Constant(F.rows(), YM / 2.0 / (1.0 + PR));           // μ = E/2(1+ν)   (§1.2)
    lambda = Eigen::VectorXd::Constant(F.rows(), YM * PR / (1.0 + PR) / (1.0 - 2.0 * PR));  // λ (§1.2)
}
```

注意 `u` 和 `lambda` 是**逐单元**的向量（`VectorXd`），支持不同单元使用不同材料参数（通过 `componentMaterial` 机制）。

**运行时实例化**（`main.cpp`）：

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
NeoHookeanEnergy<dim>::NeoHookeanEnergy(void) : IsotropicEnergy<dim>(true) {}   // NH: true
FixedCoRotEnergy<dim>::FixedCoRotEnergy(void) : IsotropicEnergy<dim>(false) {}  // FCR: false
```

这个布尔值控制的是**线搜索中的安全步长过滤**（`filterStepSize()`）：
- Neo-Hookean 需要 $J > 0$（$\ln J$ 要求正行列式），所以传 `true`——线搜索会确保步长不会导致任何单元反转。
- Fixed Co-rotational 的 $(J-1)^2$ 在 $J \leq 0$ 时也有定义（只是物理上无意义），不需要额外保护。

这是 §1.5 中"体积保护"差异的**代码层面体现**。

### 2.8 有限差分验证

通用验证和谱导数验证现在分在两层：

- [Energy.hpp](/Users/jinceyang/Desktop/codebase/IPC/src/Energy/Energy.hpp) 保留通用的 `checkGradient()`、`checkHessian()`
- [IsotropicEnergy.hpp](/Users/jinceyang/Desktop/codebase/IPC/src/Energy/IsotropicEnergy.hpp) 提供谱材料专属的导数 unit test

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

### 3.3 结构化提取补充：论文默认材料与 Figure 1 的材料语境

`paper.extract/document.md` 在实验部分有一句很重要但容易被忽略的话：论文大多数例子默认使用 non-inverting Neo-Hookean elasticity，并以 implicit Euler 作为默认时间推进。也就是说，作者的默认组合不是“任意材料 + 任意求解器”，而是：

$$
\text{non-inverting Neo-Hookean} + \text{implicit Euler} + \text{IPC barrier solver}.
$$

这对本讲有两个补充价值：

1. 论文为什么更频繁展示 Neo-Hookean，而不是 fixed corotational：因为前者本身带有对 $J \to 0^+$ 的强体积排斥，更自然地和 IPC 的“不允许反转、不允许穿透”哲学站在一起。
2. 首页 Figure 1 那种极端 squeeze-out 场景之所以能成立，不只是接触算法强，还因为材料模型本身已经在防止体单元塌缩。

所以第 3 讲学材料，不是“背景知识”；它直接决定了后面第 9 到第 11 讲里 Newton 系统的条件数、线搜索过滤是否需要 inversion-aware 分支，以及最后 Figure 1 / Figure 4 这类压力测试能否稳定跑完。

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

   可直接使用下面的命令：

   ```bash
   # 首次运行前先编译
   ./build_local.sh

   # 复制一份脚本，分别测试 NH 和 FCR
   cp input/tutorialExamples/2cubesFall.txt /tmp/2cubesFall_NH.txt
   cp input/tutorialExamples/2cubesFall.txt /tmp/2cubesFall_FCR.txt
   ```

   然后分别把两份脚本中的

   ```text
   energy NH
   ```

   和

   ```text
   energy FCR
   ```

   配好，再离线运行：

   ```bash
   ./build/IPC_bin 100 /tmp/2cubesFall_NH.txt
   ./build/IPC_bin 100 /tmp/2cubesFall_FCR.txt
   ```

   如果你想打开 viewer 而不是离线跑，把 `100` 改成 `10`：

   ```bash
   ./build/IPC_bin 10 /tmp/2cubesFall_NH.txt
   ./build/IPC_bin 10 /tmp/2cubesFall_FCR.txt
   ```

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
