# IPC 深度学习课程：从连续介质力学到无穿透接触仿真

> **论文**：*Incremental Potential Contact: Intersection- and Inversion-free Large Deformation Dynamics*
> **发表**：ACM SIGGRAPH 2020 (Transactions on Graphics, Vol. 39, No. 4, Article 49)
> **代码仓库**：[ipc-sim/IPC](https://github.com/ipc-sim/IPC)
> **项目主页**：https://ipc-sim.github.io/

---

## 课程说明

本课程共 30 课，面向有优化、线性代数、碰撞检测基础，但对有限元和连续介质力学不太熟悉的学习者。课程以理论推导为主线，同时覆盖关键代码实现与系统架构，目标是达到研究级别的掌握深度。

**学习路径**：基础力学 → 时间积分与增量势能 → IPC 核心（障碍函数 + CCD + Newton 求解） → 摩擦模型 → 距离计算 → 工程实现 → 方法对比 → 前沿拓展

---

## 课程结构总览

| 部分 | 课程 | 主题 | 侧重 |
|------|------|------|------|
| 一 | 1–6 | 问题定义与连续介质力学基础 | 理论 + 代码入门 |
| 二 | 7–13 | IPC 核心算法深度剖析 | 理论 + 论文精读 + 代码 |
| 三 | 14–17 | 变分摩擦力模型 | 理论 + 论文精读 |
| 四 | 18–22 | 系统架构与工程实现 | 代码 + 架构 |
| 五 | 23–27 | 对比方法与实验评估 | 论文精读 + 实验 |
| 六 | 28–30 | 前沿拓展与课程总结 | 研究 + 实践 |

---

## 第一部分：问题定义与连续介质力学基础

### 第 1 课：课程概览与问题动机——为什么接触问题难？

**理论讲解**
- 物理仿真中的接触问题：刚体 vs. 柔体、自碰撞、摩擦
- 朴素方法的失败模式：穿透（intersection）、反转（inversion）、不稳定跳跃
- IPC 的核心思想预览：将约束问题转化为无约束优化 + 障碍函数
- 从约束优化到势能最小化的思路演变

**论文精读**
- Section 1: Introduction（全文通读）
- Section 1.1: Contributions——理解五大贡献的概要
- Figure 1: 大变形接触场景展示——体会问题规模

**代码实践**
- 编译项目：阅读 `CMakeLists.txt`，了解构建选项和依赖
- 运行教程示例 `input/tutorialExamples/2cubesFall.txt`，观察两个立方体下落与接触
- 浏览 `src/main.cpp` 的主循环结构，建立整体运行流程的初步印象

**关键文件**：`CMakeLists.txt`, `src/main.cpp`, `input/tutorialExamples/2cubesFall.txt`

---

### 第 2 课：连续介质力学基础——变形、应变与应力

**理论讲解**
- 参考构型（reference configuration）与当前构型（deformed configuration）
- 变形映射 $\phi: \Omega_0 \to \Omega$，变形梯度 $\mathbf{F} = \nabla\phi$
- 右 Cauchy-Green 张量 $\mathbf{C} = \mathbf{F}^T\mathbf{F}$，Green-Lagrange 应变 $\mathbf{E} = \frac{1}{2}(\mathbf{C} - \mathbf{I})$
- 第一类 Piola-Kirchhoff 应力 $\mathbf{P} = \frac{\partial \Psi}{\partial \mathbf{F}}$
- 极分解 $\mathbf{F} = \mathbf{R}\mathbf{S}$ 与 SVD $\mathbf{F} = \mathbf{U}\mathbf{\Sigma}\mathbf{V}^T$ 的物理意义

**论文精读**
- Section 2: Contact Model 的前置背景——理解论文使用的力学语言
- 补充阅读：Sifakis & Barbic, "FEM Simulation of 3D Deformable Solids" (SIGGRAPH Course Notes)

**代码实践**
- 阅读 `src/Energy/Energy.hpp`：理解 `computeEnergyVal`, `computeGradient`, `computeHessian` 接口
- 阅读 `src/Energy/Energy.cpp` 中 SVD 计算变形梯度的实现
- 阅读 `src/Utils/AutoFlipSVD.hpp`：理解为什么需要 "auto-flip" 保证奇异值非负

**关键文件**：`src/Energy/Energy.hpp`, `src/Energy/Energy.cpp`, `src/Utils/AutoFlipSVD.hpp`

---

### 第 3 课：超弹性材料模型——Neo-Hookean 与 Co-rotational

**理论讲解**
- 超弹性材料的能量密度函数 $\Psi(\mathbf{F})$
- Neo-Hookean 模型：$\Psi = \frac{\mu}{2}(\text{tr}(\mathbf{F}^T\mathbf{F}) - 3) - \mu\ln J + \frac{\lambda}{2}(\ln J)^2$，其中 $J = \det(\mathbf{F})$
  - 基于奇异值的等价形式：$\Psi(\sigma_1, \sigma_2, \sigma_3)$
  - $\mu, \lambda$ 与杨氏模量 $E$、泊松比 $\nu$ 的关系
- Fixed Co-rotational 模型：$\Psi = \mu \|\mathbf{F} - \mathbf{R}\|_F^2 + \frac{\lambda}{2}(\text{tr}(\mathbf{R}^T\mathbf{F}) - 3)^2$
  - 旋转不变性的物理意义
- 两种模型的适用场景与优劣对比

**论文精读**
- 论文中材料模型的使用（搜索 "Neo-Hookean", "Young's modulus" 出现位置）
- Section 7: Evaluation 中不同材料参数的设置

**代码实践**
- 精读 `src/Energy/Physics_Elasticity/NeoHookeanEnergy.cpp`：逐行对照公式，理解能量、梯度、Hessian 的实现
- 精读 `src/Energy/Physics_Elasticity/FixedCoRotEnergy.cpp`：对比两种模型的代码结构差异
- 实验：修改 `2cubesFall.txt` 中的杨氏模量和泊松比，观察变形行为变化

**关键文件**：`src/Energy/Physics_Elasticity/NeoHookeanEnergy.hpp/cpp`, `src/Energy/Physics_Elasticity/FixedCoRotEnergy.hpp/cpp`

---

### 第 4 课：有限元方法基础——四面体离散化

**理论讲解**
- 连续体到离散体：从 PDE 到线性方程组
- 四面体单元：线性基函数、形函数梯度 $\nabla N_i$
- 等参映射：从参考四面体到物理四面体
- 质量矩阵：$\mathbf{M} = \int \rho \mathbf{N}^T\mathbf{N} \, dV$（一致 vs. 集中）
- 内力向量与刚度矩阵的组装过程

**论文精读**
- 论文对离散化的隐式假设——理解 $x$ 表示节点位移向量
- Section 4.1 中 $E(x)$ 的含义：离散化后的增量势能

**代码实践**
- 精读 `src/Mesh.hpp`：理解 `V_rest`, `V`, `F` (四面体), `SF` (表面三角形) 等核心数据结构
- 阅读 `src/Mesh.cpp` 中质量矩阵的构建逻辑
- 阅读 `src/Utils/IglUtils.hpp/cpp`：网格 I/O（OBJ, MSH 格式）
- 运行 `tools/generate_tet_block.py` 生成一个简单的四面体网格，理解输入格式

**关键文件**：`src/Mesh.hpp`, `src/Mesh.cpp`, `src/Utils/IglUtils.hpp/cpp`, `src/Utils/Types.hpp`

---

### 第 5 课：时间积分与增量势能

**理论讲解**
- 运动方程：$\mathbf{M}\ddot{x} = f_{int}(x) + f_{ext}$
- Backward Euler 隐式积分：无条件稳定，数值耗散
- Newmark 方法：$\beta, \gamma$ 参数控制精度与稳定性
- **增量势能**（Incremental Potential）：将时间步转化为优化问题
  - $E(x) = \frac{1}{2}(x - \hat{x})^T M (x - \hat{x}) + h^2 \Psi(x) - h^2 x^T f_{ext}$ （Eq. 1）
  - $\hat{x} = x^t + h v^t + h^2 M^{-1} f_{ext}$：惯性预测位置
- 这一公式的深刻含义：物理仿真 = 每步求解一个最小化问题

**论文精读**
- Section 4.1: Barrier-augmented incremental potential 的前半部分
- Equation 1–2：增量势能的定义和约束优化表述
- 理解 $A$（admissible set）的含义：不穿透、不反转的构型集合

**代码实践**
- 阅读 `src/TimeStepper/Optimizer.hpp`：找到增量势能的计算位置
- 阅读 `src/TimeStepper/Optimizer.cpp` 中时间步主循环，理解 `xTilta`（$\hat{x}$）的计算
- 实验：对比 `advanced/2cubesFall_BE.txt`（Backward Euler）和 `advanced/2cubesFall_NM.txt`（Newmark），观察数值耗散差异

**关键文件**：`src/TimeStepper/Optimizer.hpp`, `src/TimeStepper/Optimizer.cpp`

---

### 第 6 课：接触模型——无符号距离与轨迹精度

**理论讲解**
- 接触约束的数学描述：$d(x) > 0$ 对所有表面基元对
- 点-三角形（VF）和边-边（EE）两种基元对
- 无符号距离函数 $d_k(x)$ 的定义
- 轨迹精度（trajectory accuracy）：不仅关注终态，还关注中间过程
- 连续碰撞检测（CCD）的必要性：仅检查终态不够

**论文精读**
- Section 2: Contact Model（全节精读）
- Section 2.1: Trajectory accuracies
- Figure 2: 穿透示意图——理解为什么需要 CCD

**代码实践**
- 阅读 `src/CollisionObject/CollisionConstraints.hpp`：理解约束类型枚举（VOLUME, GRAPHICS 等）
- 阅读 `src/CollisionObject/CollisionObject.h`：碰撞对象的抽象接口
- 阅读 `src/Utils/CCDUtils.hpp`：CCD 接口的定义（Tight Inclusion, FPRP 等方法）

**关键文件**：`src/CollisionObject/CollisionConstraints.hpp`, `src/CollisionObject/CollisionObject.h`, `src/Utils/CCDUtils.hpp`

---

## 第二部分：IPC 核心算法深度剖析

### 第 7 课：从约束优化到障碍方法——IPC 的核心思想

**理论讲解**
- 约束优化方法的分类：罚函数法、Lagrange 乘子法、内点法
- 罚函数的问题：有限罚系数 → 仍有穿透；无穷罚系数 → 病态
- 内点法 / 障碍方法的思想：$\min_x f(x) - \mu \sum \ln(g_i(x))$
- IPC 的创新：**局部化支撑**的障碍函数——只在距离小于 $\hat{d}$ 时激活
- 障碍增强的增量势能（Eq. 5）：
  $$B_t(x) = E(x, x^t, v^t) + \kappa \sum_{k \in C} b(d_k(x), \hat{d})$$

**论文精读**
- Section 3.4: Barrier Functions——相关工作中的障碍方法综述
- Section 4.1: Barrier-augmented incremental potential（全节精读）
- Equation 3–5：从约束问题到无约束障碍问题的推导

**代码实践**
- 阅读 `src/Utils/BarrierFunctions.hpp`：C0、C1、C2 三种障碍函数的实现
- 用 Python/Matlab 绘制三种障碍函数的图像，对比光滑性
- 在 `Optimizer.cpp` 中找到 $\kappa$ 的初始化和更新逻辑

**关键文件**：`src/Utils/BarrierFunctions.hpp`, `src/TimeStepper/Optimizer.hpp/cpp`

---

### 第 8 课：光滑截断障碍函数——Eq. 6 的逐项推导

**理论讲解**
- IPC 障碍函数的设计要求：
  1. $d \to 0^+$ 时 $b \to +\infty$（防穿透）
  2. $d \geq \hat{d}$ 时 $b = 0$（局部支撑，远处无影响）
  3. 至少 $C^1$ 连续（Newton 法需要梯度连续）
- IPC 选择的 $C^2$ 障碍（Eq. 6）：
  $$b(d, \hat{d}) = -(d - \hat{d})^2 \ln(d/\hat{d}), \quad 0 < d < \hat{d}$$
- 逐项推导：
  - 一阶导 $b'(d)$：验证 $b'(\hat{d}) = 0$（光滑衔接）
  - 二阶导 $b''(d)$：验证连续性
  - $d \to 0^+$ 时的渐近行为
- $\hat{d}$ 的选择策略：默认 $10^{-3}$ × 包围盒对角线

**论文精读**
- Section 4.2: Smoothly clamped barriers（逐行推导对照）
- Equation 6 及其导数
- 理解 "clamped" 的含义：为什么需要局部支撑？

**代码实践**
- 精读 `src/Utils/BarrierFunctions.hpp` 中 `C2` 障碍的梯度和 Hessian 实现
- 手动计算几个 $d$ 值的 $b, b', b''$，与代码输出对比验证
- 在 `Optimizer.cpp` 中找到 `dHat` 的设置逻辑

**关键文件**：`src/Utils/BarrierFunctions.hpp`, `src/TimeStepper/Optimizer.cpp`

---

### 第 9 课：Newton 型障碍求解器——Hessian 投影与收敛性

**理论讲解**
- Newton 法求解 $\min_x B_t(x)$：
  $$x_{k+1} = x_k - (\nabla^2 B_t)^{-1} \nabla B_t$$
- 障碍 Hessian 的结构（Eq. 7）：
  $$\nabla^2 [\kappa b(d_k(x))] = \kappa \left[ b''(d_k) \nabla d_k \nabla d_k^T + b'(d_k) \nabla^2 d_k \right]$$
- 正定性问题：$b'(d_k) < 0$，因此 $\nabla^2 d_k$ 项可能导致 Hessian 非正定
- Per-primitive-pair PSD 投影：将每个接触对的贡献投影到半正定锥
- $\kappa$ 的自适应策略：
  - 初始值：基于问题规模
  - 上界：防止数值溢出
  - 递增策略：收敛后指数增长

**论文精读**
- Section 4.3: Newton-type barrier solver（全节精读）
- Equation 7：Hessian 分解
- 理解 "per-pair" 投影 vs. 全局投影的区别与优势

**代码实践**
- 在 `Optimizer.cpp` 中追踪 Newton 迭代主循环
- 阅读 Hessian 组装过程：弹性部分 + 障碍部分的组合
- 阅读线性求解器调用：`LinSysSolver` 接口
- 运行示例，观察日志中 Newton 迭代次数与 $\kappa$ 变化

**关键文件**：`src/TimeStepper/Optimizer.cpp`, `src/LinSysSolver/LinSysSolver.hpp`

---

### 第 10 课：交叉感知线搜索——CCD 保证的安全步长

**理论讲解**
- 标准 Armijo 线搜索的不足：步长可能跨越可行域边界
- IPC 的交叉感知线搜索：
  1. 计算 Newton 方向 $p$
  2. CCD 找到最大安全步长 $\alpha_{CCD}$：沿 $p$ 方向第一次碰撞的时间
  3. 在 $[0, 0.9 \alpha_{CCD}]$ 内做 Armijo 回退
- CFL 启发的过滤器：限制每步最大位移量
- CCD 的可靠性要求：**保守性**——宁可报告假碰撞，不可漏报
- 支持的 CCD 方法：FPRP（快速）、Tight Inclusion（证明保守）

**论文精读**
- Section 4.4: Intersection-aware line search（全节精读）
- 理解 CCD 如何嵌入优化循环
- Section 4.6 前半部分：CCD 加速

**代码实践**
- 在 `Optimizer.cpp` 中找到线搜索实现，追踪 CCD 调用位置
- 精读 `src/Utils/CCDUtils.hpp/cpp`：理解 `vertexFaceToIBisection` 和 `edgeEdgeToIBisection`
- 精读 `src/Utils/get_feasible_steps.hpp/cpp`：安全步长计算

**关键文件**：`src/Utils/CCDUtils.hpp/cpp`, `src/Utils/get_feasible_steps.hpp/cpp`, `src/TimeStepper/Optimizer.cpp`

---

### 第 11 课：IPC 求解精度与约束集更新

**理论讲解**
- IPC 的精度保证：$\kappa \to \infty$ 时解趋近于约束问题的精确解
- 实践中的收敛判定：
  - 位移增量 $\|x_{k+1} - x_k\|$ 足够小
  - 约束违反量 $d_k(x)$ 远离零
  - 活跃集稳定（不再变化）
- 约束集更新策略：
  - 每步 Newton 迭代后重新检查哪些基元对进入 $\hat{d}$ 范围
  - 增量式更新 vs. 完全重建
- 空间哈希加速碰撞检测：将 $O(n^2)$ 降低到近似 $O(n)$

**论文精读**
- Section 4.5: IPC solution accuracy
- Section 4.6: Constraint set update and CCD acceleration（全节精读）
- 理解 $\kappa$ 增长与精度的关系

**代码实践**
- 精读 `src/Utils/SpatialHash.hpp`：体素网格的构建、查询逻辑
- 在 `SelfCollisionHandler.cpp` 中追踪约束集的构建与更新
- 观察运行日志中活跃约束数量随迭代的变化

**关键文件**：`src/Utils/SpatialHash.hpp`, `src/CollisionObject/SelfCollisionHandler.hpp/cpp`

---

### 第 12 课：距离计算——组合距离与可微性

**理论讲解**
- 点到三角形的距离分类：
  - 点投影在三角形内部 → 点-面距离
  - 点投影在边上 → 点-边距离
  - 点投影在顶点上 → 点-点距离
- 边-边距离的类似分类
- **组合距离**（combinatorial distance）：根据最近点位置选择公式
- 可微性问题：分类边界处距离函数不可微
  - 但测度为零的事件集 → 几乎处处可微（$C^2$ a.e.）
  - 实践中的影响：Newton 法在边界处可能抖动

**论文精读**
- Section 6: Distance Computation（全节精读）
- Section 6.1: Combinatorial distance computation
- Section 6.2: Differentiability of $d$
- 理解距离函数的梯度和 Hessian 的解析表达式

**代码实践**
- 精读 `src/CollisionObject/CollisionConstraints.cpp`：距离函数、梯度、Hessian 的实现
- 精读 `src/CollisionObject/MeshCollisionUtils.hpp`：点-三角形、边-边距离的底层计算
- 运行 `tests/Collisions/CollisionConstraintTests.cpp`：有限差分验证梯度/Hessian 正确性

**关键文件**：`src/CollisionObject/CollisionConstraints.hpp/cpp`, `src/CollisionObject/MeshCollisionUtils.hpp`, `tests/Collisions/CollisionConstraintTests.cpp`

---

### 第 13 课：IPC 核心算法完整流程串讲

**理论讲解**
- 从输入到输出的完整算法流程：
  1. 加载网格与材料参数
  2. 时间步循环：计算 $\hat{x}$ → 初始化约束集 → Newton 循环（组装 Hessian → 解线性系统 → CCD 线搜索 → 更新约束集） → 更新 $\kappa$ → 输出结果
- 各模块间的数据流动
- 算法复杂度分析：每步 Newton 迭代的瓶颈在哪？
- 收敛性的直觉：为什么 IPC 通常只需 2–5 次 Newton 迭代？

**论文精读**
- 回顾 Section 4 全节，串联理解
- Algorithm 1（如有伪代码）或自己整理伪代码

**代码实践**
- 在 `Optimizer.cpp` 中从 `solve()` 入口开始，画出完整的调用关系图
- 标注每个步骤对应的论文公式编号
- 运行 `input/paperExamples/` 中的一个示例，用日志追踪每步细节

**关键文件**：`src/TimeStepper/Optimizer.hpp/cpp`, `src/main.cpp`

---

## 第三部分：变分摩擦力模型

### 第 14 课：离散摩擦与 Coulomb 模型

**理论讲解**
- Coulomb 摩擦定律：$\|f_t\| \leq \mu f_n$
  - 粘滞（stick）：$\|f_t\| < \mu f_n$，相对速度为零
  - 滑动（slip）：$\|f_t\| = \mu f_n$，切向力与相对速度反向
- 离散化的困难：
  - Coulomb 锥约束是非光滑的
  - 粘滞/滑动判定引入组合爆炸
  - 隐式积分中摩擦力依赖于法向力（耦合问题）
- 最大耗散原理：摩擦力最大化耗散功率

**论文精读**
- Section 5.1: Discrete friction（全节精读）
- Section 5.2: Challenges to computation
- Equation 8–11：离散摩擦力的数学表达

**代码实践**
- 阅读 `src/CollisionObject/FrictionUtils.hpp`：摩擦力计算的接口
- 理解切向基 $T_k(x)$ 的构造方式
- 理解相对滑动速度 $u_k$ 的计算

**关键文件**：`src/CollisionObject/FrictionUtils.hpp`

---

### 第 15 课：光滑化静摩擦——从非光滑到可微

**理论讲解**
- 原始 Coulomb 摩擦在零速度处不可微：$f_t \propto -v_t / \|v_t\|$
- 光滑化策略（Eq. 12）：引入光滑函数 $f(\|u\|)$ 替代阶跃函数
  $$F_k = -\mu \lambda_k T_k(x) f(\|u_k\|) s(u_k)$$
- $f(\|u\|)$ 的选择：在 $\|u\| < \epsilon_v$ 时光滑过渡
  - $f(y) = -\frac{y^2}{2\epsilon_v^2} + \frac{2y}{\epsilon_v} - \frac{3}{2}$（$y < \epsilon_v$）
  - $f(y) = \frac{1}{2}$（$y \geq \epsilon_v$）抛物线正则化
- $s(u)$：归一化方向函数，在零速度处光滑
- $\epsilon_v$ 的物理意义：静摩擦→滑动摩擦的过渡速度阈值

**论文精读**
- Section 5.3: Smoothed static friction（全节精读）
- Equation 12–14：光滑摩擦力的完整表达
- Figure 对比：原始 vs. 光滑化的摩擦锥

**代码实践**
- 在 `FrictionUtils.hpp` 中找到光滑化函数 $f$ 的实现
- 用 Python 绘制 $f(\|u\|)$ 的图像，验证光滑性
- 理解 `epsilon_v` 在代码中的设置与影响

**关键文件**：`src/CollisionObject/FrictionUtils.hpp`, `src/TimeStepper/Optimizer.cpp`

---

### 第 16 课：变分近似摩擦——滞后耗散势能

**理论讲解**
- 核心问题：摩擦力依赖法向力 $\lambda_k$，但 $\lambda_k$ 来自障碍函数梯度，与位置耦合
- **滞后（lagged）策略**：用上一步的 $\lambda_k^n$ 近似当前步的法向力
  - 解耦了法向-切向耦合
  - 允许将摩擦表述为势能的梯度
- 摩擦耗散势能（Eq. 15）：
  $$D_k(x) = \mu \lambda_k^n f_0(\|u_k\|)$$
  - $f_0$ 是 $f$ 的原函数
- 完整的摩擦障碍增量势能（Eq. 16）：
  $$\min_x B_t(x, \hat{d}) + D(x)$$
- 变分结构的好处：可以直接用 Newton 法求解，无需特殊摩擦求解器

**论文精读**
- Section 5.4: Variationally approximated friction（全节精读）
- Equation 15–16：摩擦势能的完整推导
- 理解 "lagged" 的含义与近似误差

**代码实践**
- 在 `Optimizer.cpp` 中找到摩擦势能的组装位置
- 追踪 $\lambda_k^n$ 的计算：从障碍函数梯度中提取
- 理解摩擦 Hessian 对整体 Hessian 的贡献

**关键文件**：`src/TimeStepper/Optimizer.cpp`, `src/CollisionObject/FrictionUtils.hpp`

---

### 第 17 课：摩擦接触精度验证与综合测试

**理论讲解**
- 摩擦接触的经典验证场景：
  - 斜面滑动：临界角 $\theta_c = \arctan(\mu)$
  - 粘滞-滑动转换
  - 多体堆叠稳定性
- 滞后近似的收敛性：$\Delta t \to 0$ 时趋近精确 Coulomb 解
- 数值耗散与摩擦的交互影响

**论文精读**
- Section 5.5: Frictional contact accuracy
- Section 7.3: Frictional contact tests（全节精读）
- 对照实验结果理解各测试的物理意义

**代码实践**
- 运行摩擦相关的纸面示例（搜索 `input/paperExamples/` 中含 friction 的配置）
- 修改摩擦系数 $\mu$，观察粘滞/滑动行为的转变
- 在 `Config.hpp` 中找到摩擦参数的配置方式

**关键文件**：`src/Config.hpp/cpp`, `input/paperExamples/`

---

## 第四部分：系统架构与工程实现

### 第 18 课：代码架构总览——模块组织与数据流

**理论讲解**
- 软件架构设计原则：抽象接口、策略模式、工厂模式
- IPC 代码库的分层架构：
  - **数据层**：`Mesh`, `Config` — 网格与参数
  - **物理层**：`Energy`, `NeoHookean`, `FixedCoRot` — 材料模型
  - **接触层**：`CollisionObject`, `SelfCollisionHandler`, `SpatialHash` — 碰撞检测与约束
  - **求解层**：`Optimizer`, `LinSysSolver` — 优化与线性代数
  - **驱动层**：`AnimScripter`, `main.cpp` — 动画控制与入口
- 完整数据流：配置文件 → 网格加载 → 时间步循环 → 输出

**论文精读**
- 无直接对应论文节——这是工程层面的理解
- 回顾论文 Algorithm 的伪代码，对照代码实现

**代码实践**
- 绘制模块依赖图：哪个模块调用哪个模块
- 精读 `src/main.cpp`：理解命令行解析、场景加载、主循环的完整流程
- 精读 `src/Config.hpp/cpp`：理解配置文件的所有参数及其默认值

**关键文件**：`src/main.cpp`, `src/Config.hpp/cpp`, `src/Mesh.hpp`

---

### 第 19 课：网格表示与边界条件系统

**理论讲解**
- 体网格 vs. 面网格：四面体（体积仿真）vs. 三角形（表面渲染/碰撞）
- 边界条件类型：
  - Dirichlet BC（位移/速度约束）：固定端、移动端
  - Neumann BC（力/力矩约束）：施加外力
  - 时变边界条件：随时间变化的约束
- 多体仿真：`componentNodeRange` 追踪各刚体/柔体的节点范围
- 碰撞对象层次：`CollisionObject` → `MeshCO`（变形体）, `HalfSpace`（解析平面）

**论文精读**
- 论文中边界条件的使用（搜索 "Dirichlet", "boundary"）
- Section 7 中各测试场景的边界条件设置

**代码实践**
- 精读 `src/Mesh.hpp` 中边界条件相关字段：`DirichletBCs`, `NeumannBCs`
- 精读 `src/AnimScripter.hpp/cpp`：理解 30+ 种脚本化动画的实现
- 实验：创建自定义场景——设置不同的边界条件，运行并观察
- 对比 `input/tutorialExamples/BC/` 下的三个示例

**关键文件**：`src/Mesh.hpp/cpp`, `src/AnimScripter.hpp/cpp`, `src/CollisionObject/MeshCO.hpp/cpp`, `src/CollisionObject/HalfSpace.hpp/cpp`

---

### 第 20 课：线性系统求解器——从直接法到迭代法

**理论讲解**
- 每步 Newton 迭代的核心：求解 $\mathbf{H} \Delta x = -\mathbf{g}$
- 稀疏矩阵存储：CSR 格式
- 直接法：$LDL^T$ 分解（CHOLMOD）
  - 符号分解（symbolic）+ 数值分解（numeric）
  - 填入（fill-in）与重排序（AMD, METIS）
- 迭代法：代数多重网格（AMGCL）
  - 预处理策略
  - 适用于大规模问题
- Eigen 内置求解器：SimplicialLDLT（小规模问题的备选）
- 性能对比与选择指南

**论文精读**
- Section 7.4: Scaling, Performance, and Accuracy 中关于求解器性能的讨论
- 理解线性求解在整体时间中的占比

**代码实践**
- 精读 `src/LinSysSolver/LinSysSolver.hpp`：理解抽象接口设计
- 对比 `CHOLMODSolver.cpp`, `AMGCLSolver.cpp`, `EigenLibSolver.cpp` 的实现差异
- 阅读 CMake 构建选项中求解器的选择逻辑
- 实验：切换不同求解器，对比同一场景的求解时间

**关键文件**：`src/LinSysSolver/LinSysSolver.hpp`, `src/LinSysSolver/CHOLMODSolver.hpp/cpp`, `src/LinSysSolver/AMGCLSolver.hpp/cpp`, `src/LinSysSolver/EigenLibSolver.hpp/cpp`

---

### 第 21 课：碰撞检测加速结构——空间哈希与宽相位

**理论讲解**
- 碰撞检测的两阶段策略：
  - 宽相位（Broad-phase）：快速排除不可能碰撞的基元对
  - 窄相位（Narrow-phase）：精确计算距离
- 空间哈希（Spatial Hash）的原理：
  - 体素网格划分
  - 哈希函数设计
  - 查询复杂度：$O(1)$ 每体素
- IPC 中的空间哈希应用：
  - 索引表面顶点、边、三角形
  - 支持沿搜索方向的线性插值查询（线搜索中使用）
- 替代方案：BVH、AABB 树的比较

**论文精读**
- Section 4.6 后半部分：CCD acceleration
- 理解加速结构如何影响整体性能

**代码实践**
- 精读 `src/Utils/SpatialHash.hpp`：体素网格构建、插入、查询的完整实现
- 追踪 `SelfCollisionHandler.cpp` 中空间哈希的使用位置
- 理解线性插值查询的实现细节

**关键文件**：`src/Utils/SpatialHash.hpp`, `src/CollisionObject/SelfCollisionHandler.hpp/cpp`

---

### 第 22 课：并行化、SVD 实现与性能优化

**理论讲解**
- TBB 并行化策略：
  - 能量/梯度/Hessian 的并行组装
  - 碰撞检测的并行查询
  - 注意线程安全：稀疏矩阵的并发写入
- SVD 的高效实现：
  - 3D 隐式 QR 迭代（`ImplicitQRSVD.h`）
  - 2D 封闭解（`ClosedFormSVD2d.hpp`）
  - Givens 旋转 QR（`GivensQR.hpp`）
  - Auto-flip 保证正奇异值
- SIMD 指令集（SSE, AVX, FMA）在 CMake 中的检测与使用
- 性能分析：Timer 工具的使用

**论文精读**
- Section 7.4: 性能数据与 scaling 分析
- Supplement B: 更详细的性能对比数据

**代码实践**
- 阅读 `src/Utils/ImplicitQRSVD.h`：理解 3D SVD 的实现策略
- 阅读 `src/Utils/AutoFlipSVD.hpp`：理解 flip 逻辑
- 搜索代码中 `#ifdef USE_TBB` 的位置，理解并行化范围
- 运行 `examples/block_fixed_end/` 基准测试，分析各步骤耗时

**关键文件**：`src/Utils/ImplicitQRSVD.h`, `src/Utils/AutoFlipSVD.hpp`, `src/Utils/ClosedFormSVD2d.hpp`, `src/Utils/Timer.hpp`

---

## 第五部分：对比方法与实验评估

### 第 23 课：相关工作综述——约束方法的发展脉络

**理论讲解**
- 约束与约束代理（constraint proxies）的分类：
  - 穿透深度法
  - 间隙函数法
  - 约束流形细化（CMR）
- 隐式时间步算法的演进：
  - 罚函数法 → Lagrange 乘子法 → 内点法
  - IPC 在这一谱系中的位置
- 障碍函数的历史：从经典优化到接触力学的迁移
- 摩擦建模的发展：从 Coulomb 到 NCP 到变分方法

**论文精读**
- Section 3: Related Work（全节精读，这是重要的综述）
- Section 3.1: Constraints and constraint proxies
- Section 3.2: Implicit Time Step Algorithms for Contact
- Section 3.3: Friction
- Section 3.4: Barrier Functions
- Section 3.5: Summary 表格

**代码实践**
- 阅读 `src/CollisionObject/CollisionConstraints.hpp` 中枚举的所有约束类型：VOLUME, GRAPHICS, GAP_FUNCTION, CMR, VERSCHOOR, STIV
- 理解每种类型对应的参考文献
- 对比不同约束类型的代码实现差异

**关键文件**：`src/CollisionObject/CollisionConstraints.hpp/cpp`

---

### 第 24 课：图形学方法对比——Houdini 与 SOFA

**理论讲解**
- Houdini Vellum：基于 XPBD 的接触处理
  - 位置约束投影
  - 迭代式约束满足
  - 优势：速度快；劣势：精度有限，可能穿透
- SOFA Framework：医学仿真常用框架
  - Lagrange 乘子法
  - 约束求解器的不同策略
- 与 IPC 的核心差异：
  - 穿透保证 vs. 近似无穿透
  - 收敛性 vs. 固定迭代次数
  - 隐式 vs. 半隐式/显式

**论文精读**
- Section 8.1: Computer Graphics Comparisons（全节精读）
- 对照 Figure/Table 理解各方法在相同场景下的表现差异
- Supplement B: 更详细的对比数据

**代码实践**
- 运行论文中与 Houdini/SOFA 对比的场景（在 `input/paperExamples/` 中查找）
- 运行 `input/otherExamples/` 中的对比基准
- 分析 IPC 在这些场景中的运行时间和质量

**关键文件**：`input/paperExamples/`, `input/otherExamples/`

---

### 第 25 课：工程计算对比——COMSOL 与有限元分析

**理论讲解**
- 工程有限元软件的接触处理：
  - COMSOL：增广 Lagrange 乘子法 / 罚函数法
  - ANSYS：面-面接触单元
- 工程方法的特点：
  - 注重精度和收敛证明
  - 通常限于小变形
  - 大变形时可能失败（不保证无穿透）
- IPC vs. 工程方法的互补性：
  - IPC 保证无穿透但精度可调
  - 工程方法精度高但大变形鲁棒性差

**论文精读**
- Section 8.2: Comparison with engineering codes（全节精读）
- 理解论文如何设计与工程软件的公平对比
- 注意精度指标的选择与讨论

**代码实践**
- 运行 `input/otherExamples/` 中 COMSOL 对比场景
- 分析收敛曲线：IPC 的障碍方法 vs. COMSOL 的 Lagrange 乘子法

**关键文件**：`input/otherExamples/`

---

### 第 26 课：SQP 方法与大规模测试

**理论讲解**
- 序列二次规划（SQP）方法的基本思想：
  - 将非线性约束问题线性化为 QP 子问题
  - 在 IPC 代码中的 SQP 实现
- QP 求解器：OSQP（开源） vs. Gurobi（商业）
- SQP vs. 内点法（IP）的理论对比：
  - 约束处理方式不同
  - 收敛速度差异
  - 内存与计算开销
- 大规模场景的挑战：百万自由度级别

**论文精读**
- Section 8.3: Large scale benchmark testing with SQP-type methods（全节精读）
- 理解 SQP 方法在 IPC 中的替代角色
- 性能 scaling 数据分析

**代码实践**
- 在 `Optimizer.cpp` 中找到 SQP 实现路径（搜索 "SQP", "QP"）
- 阅读 `src/Utils/OSQPWrapper.h`：理解 OSQP 的封装
- 对比 IP 和 SQP 两种方法在相同场景下的行为
- 阅读 `input/failures/` 中 SQP 相关的失败案例

**关键文件**：`src/TimeStepper/Optimizer.cpp`, `src/Utils/OSQPWrapper.h`, `input/failures/`

---

### 第 27 课：单元测试与压力测试——评估方法论

**理论讲解**
- 物理仿真的验证（verification）与确认（validation）
- 单元测试设计：
  - 梯度/Hessian 有限差分验证
  - 能量守恒测试
  - 已知解析解对比
- 压力测试设计：
  - 极端变形场景
  - 多体复杂接触
  - 长时间仿真稳定性
- 测试驱动的研究代码开发

**论文精读**
- Section 7: Evaluation（全节精读）
- Section 7.1: Unit tests
- Section 7.2: Stress tests
- Section 7.4: Scaling, Performance, and Accuracy
- 理解论文如何构建全面的评估体系

**代码实践**
- 精读 `tests/Collisions/CollisionConstraintTests.cpp`：理解有限差分验证的实现
- 运行测试套件（`cmake --build . --target tests`）
- 运行 `input/paperExamples/` 中的所有 22 个纸面示例，对照论文结果
- 阅读 `src/Projects/Diagnostic/Diagnostic.cpp`：理解调试工具的功能

**关键文件**：`tests/`, `src/Projects/Diagnostic/Diagnostic.cpp`, `input/paperExamples/`

---

## 第六部分：前沿拓展与课程总结

### 第 28 课：IPC 后续工作与生态系统

**理论讲解**
- IPC-Toolkit：模块化重构版本，更易集成
- 后续扩展方向：
  - 可微 IPC：梯度传播到接触中
  - 薄壳/布料中的 IPC
  - 刚体-柔体耦合
  - GPU 加速 IPC
- CCD 方法的进展：Tight Inclusion（Wang et al. 2021）的理论保证

**论文精读**
- Section 9: Conclusion 中的限制与未来工作
- 搜索 IPC 后续论文（2021–2025）的标题与摘要

**代码实践**
- 对比本仓库与 IPC-Toolkit 的架构差异
- 阅读 CCD-Wrapper 的 CMake 集成方式（`cmake/recipes/`）
- 理解如何将 IPC 作为库集成到其他项目

**关键文件**：`cmake/recipes/`, `src/Utils/CCDUtils.hpp`

---

### 第 29 课：开放问题与研究方向

**理论讲解**
- IPC 当前的局限性：
  - 计算开销：大规模场景仍需加速
  - $\hat{d}$ 的自适应选择
  - 摩擦的滞后近似精度
  - 显式时间积分中的 IPC
- 活跃研究方向：
  - 基于学习的接触加速
  - 多物理场耦合（流固耦合 + 接触）
  - 实时 IPC（游戏/VR 应用）
  - 可微物理仿真中的接触处理
- 如何阅读和跟进 IPC 相关文献

**论文精读**
- 回顾全文，整理未解决的问题清单
- 阅读 2–3 篇 IPC 后续论文的摘要

**代码实践**
- 总结代码中的 TODO/FIXME/HACK 注释（如有），理解已知问题
- 搜索代码中 hardcoded 的参数，思考哪些可以改进
- 列出你认为最值得改进的 3 个方向

**关键文件**：全代码库

---

### 第 30 课：综合实践——设计、运行与分析自定义场景

**理论讲解**
- 场景设计的关键考量：
  - 几何复杂度 vs. 仿真精度的权衡
  - 时间步选择与 CFL 条件
  - 材料参数的物理合理性
  - 边界条件的正确设置
- 性能调优策略：
  - 求解器选择
  - $\hat{d}$ 与 $\kappa$ 的调节
  - 网格分辨率与精度平衡

**论文精读**
- 选择论文中你最感兴趣的一个场景，深入分析其参数设置
- 尝试复现论文 Figure 中的结果

**代码实践**
- 设计一个自定义仿真场景：
  1. 用 `tools/generate_tet_block.py` 或外部工具生成网格
  2. 编写配置文件，设置材料、边界条件、碰撞对象
  3. 运行仿真，观察结果
  4. 修改参数（材料刚度、摩擦系数、时间步），对比分析
- 撰写一页实验报告：问题描述、参数选择理由、结果分析

**关键文件**：`src/Config.hpp`, `tools/generate_tet_block.py`, `input/tutorialExamples/`

---

## 附录 A：推荐阅读列表

| 课程 | 论文/资源 | 主题 |
|------|-----------|------|
| 1 | Li et al., "IPC", SIGGRAPH 2020 | **核心论文**（必读） |
| 2 | Sifakis & Barbic, "FEM Simulation of 3D Deformable Solids" | 连续介质力学与 FEM 入门 |
| 2 | Bonet & Wood, "Nonlinear Continuum Mechanics for FEA" | 参考教材 |
| 3 | Ogden, "Non-Linear Elastic Deformations" | 超弹性材料模型 |
| 5 | Kane et al. 1999 | Newmark 积分与接触 |
| 7 | Nocedal & Wright, "Numerical Optimization", Ch. 19 | 障碍方法/内点法 |
| 10 | Wang et al. 2021, "Tight Inclusion CCD" | 保守 CCD |
| 12 | Harmon et al. 2008 | 图形学距离约束 |
| 14 | Wriggers, "Computational Contact Mechanics" | 计算接触力学教材 |
| 23 | Otaduy et al. 2009, "CMR" | 约束流形细化 |
| 28 | IPC-Toolkit 文档 | 模块化 IPC 实现 |

### 矩阵微积分补充材料

以下资料用于补充矩阵微积分基础，按优先级排列。在 Lecture 2（变形梯度、SVD 微分、链式法则推导）前后阅读效果最佳。

| 优先级 | 资源 | 用途 | 建议用时 |
|--------|------|------|----------|
| ★★★ | Sifakis & Barbic, "FEM Simulation of 3D Deformable Solids" 第 3–5 章 | SVD 微分、$\partial\Psi/\partial\mathbf{F}$ 推导、力与 Hessian 投影到顶点 —— 记号与 IPC 代码几乎一致 | 1–2 天 |
| ★★☆ | The Matrix Cookbook (Petersen & Pedersen, 免费 PDF) 第 2 章 Derivatives | 查阅手册：所有常用矩阵求导公式（tr 微分、逆矩阵微分、Kronecker 积等） | 随用随查 |
| ★★☆ | 张贤达《矩阵分析与应用》第 5 章 | 系统讲解 $\text{vec}$ 算子、Kronecker 积、矩阵对矩阵求导（中文） | 1–2 天 |
| ★☆☆ | Justin Solomon, MIT 6.838 讲座视频 | 数值方法 + 物理模拟中的矩阵微分，配合可视化 | 选看 |

**最小必要知识**（足以读懂本课程全部推导）：
1. 标量对向量求导：$df = \nabla f \cdot d\mathbf{x}$
2. 标量对矩阵求导：$df = \text{tr}\!\left(\frac{\partial f}{\partial \mathbf{X}}^T d\mathbf{X}\right)$（矩阵版点积）
3. 矩阵微分法则：$d(\mathbf{AB}) = d\mathbf{A}\cdot\mathbf{B} + \mathbf{A}\cdot d\mathbf{B}$；$d(\mathbf{A}^{-1}) = -\mathbf{A}^{-1}\,d\mathbf{A}\,\mathbf{A}^{-1}$

## 附录 B：代码文件索引

| 模块 | 关键文件 | 课程 |
|------|----------|------|
| 入口与驱动 | `src/main.cpp` | 1, 13, 18 |
| 配置管理 | `src/Config.hpp/cpp` | 1, 17, 18, 30 |
| 网格数据结构 | `src/Mesh.hpp/cpp` | 4, 19 |
| 弹性能量 | `src/Energy/Energy.hpp/cpp` | 2, 3 |
| Neo-Hookean 材料 | `src/Energy/Physics_Elasticity/NeoHookeanEnergy.hpp/cpp` | 3 |
| Co-rotational 材料 | `src/Energy/Physics_Elasticity/FixedCoRotEnergy.hpp/cpp` | 3 |
| 障碍函数 | `src/Utils/BarrierFunctions.hpp` | 7, 8 |
| 优化器 | `src/TimeStepper/Optimizer.hpp/cpp` | 5, 7, 8, 9, 10, 11, 13, 16, 26 |
| 线性求解器 | `src/LinSysSolver/*.hpp/cpp` | 9, 20 |
| 碰撞约束 | `src/CollisionObject/CollisionConstraints.hpp/cpp` | 6, 12, 23 |
| 碰撞对象 | `src/CollisionObject/CollisionObject.h`, `MeshCO.hpp/cpp`, `HalfSpace.hpp/cpp` | 6, 19 |
| 自碰撞处理 | `src/CollisionObject/SelfCollisionHandler.hpp/cpp` | 11, 21 |
| 摩擦 | `src/CollisionObject/FrictionUtils.hpp` | 14, 15, 16 |
| 空间哈希 | `src/Utils/SpatialHash.hpp` | 11, 21 |
| CCD | `src/Utils/CCDUtils.hpp/cpp` | 6, 10 |
| SVD | `src/Utils/AutoFlipSVD.hpp`, `ImplicitQRSVD.h` | 2, 22 |
| 安全步长 | `src/Utils/get_feasible_steps.hpp/cpp` | 10 |
| 网格 I/O | `src/Utils/IglUtils.hpp/cpp` | 4 |
| 动画脚本 | `src/AnimScripter.hpp/cpp` | 19 |
| 诊断工具 | `src/Projects/Diagnostic/Diagnostic.cpp` | 27 |
| 测试 | `tests/Collisions/CollisionConstraintTests.cpp` | 12, 27 |
| 教程示例 | `input/tutorialExamples/` | 1, 17, 30 |
| 论文示例 | `input/paperExamples/` | 13, 24, 27 |

## 附录 C：课程结构总览

| 部分 | 课程 | 主题 | 侧重 | 论文章节 |
|------|------|------|------|----------|
| 一 | 1–6 | 问题定义与连续介质力学基础 | 理论为主，代码入门 | §1, §2 |
| 二 | 7–13 | IPC 核心算法深度剖析 | 理论推导 + 论文精读 + 代码 | §4, §6 |
| 三 | 14–17 | 变分摩擦力模型 | 理论推导 + 论文精读 | §5 |
| 四 | 18–22 | 系统架构与工程实现 | 代码架构 + 工程实践 | — |
| 五 | 23–27 | 对比方法与实验评估 | 论文精读 + 实验复现 | §3, §7, §8 |
| 六 | 28–30 | 前沿拓展与课程总结 | 研究方向 + 综合实践 | §9 |
