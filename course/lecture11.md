# Lecture 11：IPC 求解精度与约束集更新

> **所属部分**：第二部分 · IPC 核心算法深度剖析
> **关键文件**：`src/Utils/SpatialHash.hpp`, `src/CollisionObject/SelfCollisionHandler.hpp`, `src/CollisionObject/SelfCollisionHandler.cpp`, `src/TimeStepper/Optimizer.cpp`
> **论文对应**：Section 4.5 (IPC solution accuracy), Section 4.6 (Constraint set update and CCD acceleration)
> **目标**：理解 IPC 里的“求解精度”究竟由什么量刻画，为什么约束集必须随着迭代持续更新，以及空间哈希如何把近接触搜索从近似二次枚举压到工程上可接受的规模。

---

## 零、数学前置

第 10 讲已经把“安全走一步”讲清楚了：先切出一段无穿透、无翻转的安全区间，再在里面做回退。但一个时间步真正结束之前，还有两件事必须回答：

1. 我们怎样知道当前 barrier 子问题已经“解得够准”？
2. 我们怎样知道哪些 primitive pair 现在值得被放进 barrier 约束集？

这两件事分别对应本讲的两个关键词：

1. **求解精度**（solution accuracy）
2. **裁剪后的约束集**（culled constraint set）

下面先准备四个数学工具：

1. barrier 平衡方程怎样看成离散动量平衡
2. 动力学精度 $\epsilon_d$ 与几何精度 $\hat d$ 的分工
3. 约束集 $\hat C(x)$ 的定义
4. 空间哈希为什么能把候选对枚举从近似 $O(n^2)$ 降下来

### 0.1 从 barrier 驻点到离散动量平衡

把无接触的增量势能记为

$$
E_t(x),
$$

把接触 barrier 加进去之后，得到

$$
B_t(x)=E_t(x)+\kappa \sum_{k\in \hat C(x)} b(d_k(x),\hat d).
$$

这里：

- $x$ 是当前时间步要求解的位置
- $d_k(x)$ 是第 $k$ 个候选接触对的距离量
- $\hat d$ 是几何精度阈值
- $\kappa$ 是 barrier 刚度尺度

若当前点满足 barrier 子问题的一阶最优条件，则

$$
\nabla B_t(x)=0.
$$

把梯度展开，就得到

$$
\nabla E_t(x)+
\sum_{k\in \hat C(x)}
\lambda_k \nabla d_k(x)=0,
$$

其中

$$
\boxed{
\lambda_k=-\kappa \frac{\partial b}{\partial d_k}(d_k(x),\hat d).
}
$$

这个式子非常重要，因为它把 barrier 梯度直接改写成了“接触力乘以距离梯度”的形式。也就是说：

> barrier 方法在收敛后，并不是神秘地“靠能量把东西顶开”，而是等价地生成了一组离散接触力 $\lambda_k$。

对于隐式 Euler，论文把这件事写成

$$
\boxed{
\frac{M(x-\hat x)}{h^2}
=
-\nabla \Psi(x)
+
\sum_{k\in C}\lambda_k \nabla d_k(x).
}
$$

左边是惯性项，右边是弹性力与接触力的平衡。这就是本讲要说的“IPC solution accuracy”的核心对象。

#### 数值例子

设一维问题里

$$
E(x)=\frac12 (x-1)^2,
\qquad
d(x)=x,
$$

并设某个 barrier 导数在当前点满足

$$
-\kappa b'(d)=0.3.
$$

那么驻点条件

$$
E'(x)+\lambda d'(x)=0
$$

就变成

$$
(x-1)+0.3=0.
$$

于是

$$
x=0.7.
$$

这个例子告诉我们：接触 barrier 的效果，可以直接看成在平衡方程里额外加了一项正向接触力。

### 0.2 两种精度：动力学精度 $\epsilon_d$ 与几何精度 $\hat d$

IPC 里“精度”不是一个数字，而是两类不同含义的误差控制。

第一类是**动力学精度**。它问的是：

> 当前 barrier 子问题离局部驻点还有多远？

论文用 Newton 步来度量这一点。若

$$
p_N=-H^{-1}\nabla B_t(x),
$$

则终止条件写成

$$
\boxed{
h^{-1}\|p_N\|_\infty < \epsilon_d.
}
$$

第二类是**几何精度**。它问的是：

> 允许接触力在多远的距离内开始起作用？

这由 $\hat d$ 控制。对于 clamped barrier，典型性质是

$$
d_k(x)\ge \hat d
\quad \Longrightarrow \quad
\lambda_k=0.
$$

于是：

- $\epsilon_d$ 控制“解到多准才停”
- $\hat d$ 控制“几何上允许多近才开始施力”

二者绝不是一回事。

#### 数值例子

若时间步长是

$$
h=0.025\ \text{s},
$$

目标动力学精度是

$$
\epsilon_d = 2\times 10^{-4}\ \text{m/s},
$$

则允许的 Newton 步无穷范数大约是

$$
\|p_N\|_\infty < h\epsilon_d = 5\times 10^{-6}\ \text{m}.
$$

这表示的是“位置更新已经小到可以认为当前时间步收敛”。它和“两个物体之间还剩多少缝”是两回事。

### 0.3 裁剪后的约束集：为什么不是所有 pair 都要进 barrier

对于一个有很多表面基元的网格，如果把全部 primitive pair 都丢进 barrier 项，那么代价会非常高，而且绝大多数 pair 明明离得很远，根本不需要参与当前迭代。

因此自然定义一个**裁剪后的约束集**

$$
\boxed{
\hat C(x)=\{k \mid d_k(x) < \hat d\}.
}
$$

这表示：

> 只有那些当前距离已经进入 $\hat d$ 邻域的 pair，才值得被拿来计算 barrier 能量、梯度和 Hessian。

但 $\hat C(x)$ 不是固定的，因为 $x$ 在不断变化。所以每一次 Newton 更新之后，都必须重新问：

$$
\hat C(x_{m+1}) \stackrel{?}{=} \hat C(x_m).
$$

当这个集合开始稳定时，说明局部接触结构也在稳定。

### 0.4 空间哈希：为什么它能降复杂度

若表面上有 $n$ 个基元，朴素地枚举两两 pair，成本接近

$$
O(n^2).
$$

空间哈希（spatial hash）的想法是：

1. 先把空间切成很多体素（voxel）
2. 只把落进相同或相邻局部体素的基元当成候选
3. 远隔很远的 pair 根本不进入窄相位（narrow phase）

如果每个体素的平均占据数保持在一个不随 $n$ 增长的常数，那么候选检测就更接近

$$
O(n).
$$

严格地说，这不是最坏情形上界，而是工程上常见的近线性行为。但对大多数接触仿真来说，这已经足以把原本不可接受的搜索成本压下来。

#### 一个二维类比

设平面里有 $1000$ 条短线段。

- 若两两枚举，需要检查大约 $5\times 10^5$ 对
- 若把平面切成规则网格，并且每个格子平均只落入 $6$ 条线段，则真正进入细查的 pair 数会接近“格子数乘常数”，远小于全局两两配对

这就是 broad phase 的价值。

### 0.5 公式速查表

1. barrier 驻点平衡
   $$
   \nabla E_t(x)+\sum_k \lambda_k \nabla d_k(x)=0
   $$
   对应后文 §1.2, §2.2

2. barrier 接触力
   $$
   \lambda_k=-\kappa \frac{\partial b}{\partial d_k}(d_k(x),\hat d)
   $$
   对应后文 §1.3, §3.1

3. Newton 精度判据
   $$
   h^{-1}\|p_N\|_\infty < \epsilon_d
   $$
   对应后文 §1.2, §2.2

4. 裁剪后的约束集
   $$
   \hat C(x)=\{k \mid d_k(x)<\hat d\}
   $$
   对应后文 §1.4, §2.3

5. 活跃集稳定
   $$
   \hat C(x_{m+1})=\hat C(x_m)
   $$
   对应后文 §1.5, §2.8

6. 空间哈希复杂度直觉
   $$
   O(n^2)\to O(n)
   $$
   对应后文 §1.6, §2.4

---

## 一、理论讲解

这一讲的主线可以概括成一句话：

> 第 10 讲解决的是“这一步怎样走得安全”，第 11 讲解决的是“怎样知道已经解得够准，以及哪些接触对值得继续跟踪”。

为了把这个问题讲清楚，我们按下面六步推进：

1. 先区分“动力学精度”和“几何精度”
2. 再说明 barrier 收敛后为什么等价于离散接触力平衡
3. 然后解释 $\kappa$ 与 $\hat d$ 各自控制什么
4. 再把约束集写成随状态变化的集合 $\hat C(x)$
5. 之后比较完全重建与增量更新两种策略
6. 最后解释空间哈希为什么是约束集更新的必要基础设施

### 1.1 什么叫“IPC 解得够准”

在接触仿真里，“精度”至少有两层含义。

第一层是**优化意义上的精度**。它关心的是当前迭代点离 barrier 子问题的局部最优点还有多远。这个量本质上是关于 Newton 方向还剩多少、梯度是否足够小的问题。

第二层是**几何意义上的精度**。它关心的是物体表面最终能够逼近到多近，以及哪些 pair 应该被视为近接触、进入 barrier 模型。

如果不把这两层拆开，就会出现常见混淆：

- 有人把“Newton 步已经很小”误当成“几何间隙已经足够小”
- 也有人把“两个物体已经靠得很近”误当成“优化子问题已经收敛”

这两种理解都不对。因为前者是求解器误差，后者是接触建模误差。

因此，IPC 从一开始就把两件事分开：

1. 用一个动力学精度阈值，控制当前时间步内非线性求解应当停在何处
2. 用一个几何精度阈值，控制 barrier 在多近的距离内起作用

### 1.2 barrier 收敛后为什么等价于离散动量平衡

把 barrier 看成一种内点（interior-point）形式之后，收敛点不是“某个抽象的能量极小值”，而是满足受接触力修正后的离散动量平衡。

这一点的关键在于：每个 barrier 项只依赖一个距离量 $d_k(x)$。因此对它求梯度时，必然得到

先把单个 barrier 项单独记成

$$
\phi_k(x)=\kappa\, b(d_k(x),\hat d).
$$

这里有一个很重要的“函数套函数”结构：

1. $x$ 是节点位置向量；
2. $d_k(x)$ 把节点位置映成一个标量距离；
3. $b(d_k(x),\hat d)$ 再把这个距离映成一个 barrier 能量。

所以 $\phi_k(x)$ 对 $x$ 的梯度，直接由链式法则给出：

$$
\nabla_x \big(\kappa b(d_k(x),\hat d)\big)
=
\kappa b'(d_k(x),\hat d)\nabla d_k(x).
$$

把这条式子按“物理角色”拆开看，会更直白：

- $b'(d_k(x),\hat d)$ 是一个**标量**，表示 barrier 对距离变化有多敏感；
- $\nabla d_k(x)$ 是一个**方向向量**，表示怎样改动节点位置会让这对 primitive 的距离变大。

于是整个 barrier 梯度天然长成

$$
\text{标量强度}\times \text{几何方向}
$$

的形式，这已经很像“接触力大小乘接触方向”了。

把负号吸收到接触力定义里：

$$
\lambda_k=-\kappa b'(d_k(x),\hat d),
$$

这一步本身不是额外推导，而是**重新命名**。之所以特意加一个负号，是因为对 barrier 来说，距离越大，能量通常越低，所以

$$
b'(d_k(x),\hat d)\le 0.
$$

加上负号以后，$\lambda_k$ 就会是一个非负量，更适合解释成“接触力大小”。

就有

$$
\nabla_x \big(\kappa b(d_k(x),\hat d)\big)
=
-\lambda_k \nabla d_k(x).
$$

于是全部 barrier 项加起来，就变成若干“接触力大小 $\lambda_k$ 乘距离方向 $\nabla d_k(x)$”的叠加。再与惯性项、弹性项一起放进增量势能的一阶条件中，就得到离散时间下的力平衡。

这就是为什么论文把 IPC solution accuracy 解释成“收敛后直接满足离散动量平衡”。它不是额外附会出来的物理解释，而是 barrier 梯度结构本身决定的。

因此本讲最应记住的第一条结论是：

$$
\boxed{
\nabla B_t(x)=0
\quad \Longleftrightarrow \quad
\text{离散惯性、弹性与接触力达到平衡。}
}
$$

### 1.3 $\kappa$ 与 $\hat d$ 分别控制什么

虽然 $\kappa$ 和 $\hat d$ 都会影响接触行为，但它们扮演的角色并不相同。

先看 $\hat d$。它决定 barrier 的作用范围。若某个 pair 的距离大于 $\hat d$，则该 pair 不会施加接触力。也就是说，$\hat d$ 决定的是：

> “多远以内算近接触。”

再看 $\kappa$。它决定的是在已经进入近接触区间之后，barrier 的排斥强度与条件数规模。$\kappa$ 太小，则必须把距离压得很小，排斥才足够强；$\kappa$ 太大，则 barrier 曲率会非常尖，线性系统条件数会变差。

因此，这两个参数的职责分工是：

$$
\boxed{
\hat d \text{ 管几何精度，}
\qquad
\kappa \text{ 管排斥尺度与数值条件。}
}
$$

从极限观点看，随着 barrier 越来越“硬”，并且近接触窗口越来越紧，barrier 驻点会越来越接近原始不等式约束问题的解。这就是 interior-point 思想在接触问题里的版本。

但工程上我们并不真的追求“无限大”的 $\kappa$。因为一旦条件数恶化得过快，Newton 迭代本身会变得低效甚至不稳。于是更合理的做法不是一味增大 $\kappa$，而是把：

1. 目标几何精度单独交给 $\hat d$
2. 数值条件调节交给自适应的 $\kappa$

### 1.4 为什么约束集必须随着迭代更新

如果 barrier 项只对近接触 pair 起作用，那么每一步求梯度、求 Hessian 时，都必须知道“当前谁在近接触”。

这就引出一个随状态变化的集合：

$$
\hat C(x)=\{k\mid d_k(x)<\hat d\}.
$$

当 $x$ 变化时，这个集合也会变化。原因至少有三种：

1. 原本远离的 pair 可能进入 $\hat d$ 邻域
2. 原本近接触的 pair 可能离开 $\hat d$ 邻域
3. 某些 pair 的最近特征类型可能改变，例如从点面过渡到点边或点点

如果不更新 $\hat C(x)$，就会出现两类问题：

1. **漏掉新约束**：真正该施加 barrier 的 pair 没有被看到
2. **保留旧约束**：大量已经远离的 pair 还在白白消耗梯度和 Hessian 组装成本

因此，约束集更新不是附属优化，而是 barrier 求解器逻辑闭环的一部分。

### 1.5 完全重建与增量更新

有了随状态变化的 $\hat C(x)$，自然就有两种更新策略。

第一种是**完全重建**。每次迭代都从当前几何状态重新做一次 broad phase 和距离筛选，然后重新得到当前的 $\hat C(x)$。这种做法的特点是：

- 逻辑简单
- 鲁棒性强
- 容易和当前状态的 barrier 能量评估保持一致

第二种是**增量更新**。它保留上一轮的活跃约束集，只沿当前搜索方向检查是否有新的 pair 会进入接触区，并把这些新 pair 追加进去。这种做法的特点是：

- 更接近经典 active-set 方法
- 每轮不必完全丢弃已有信息
- 但需要额外考虑轨迹上的首次进入时刻，而不是只看当前终点

所以：

$$
\boxed{
\text{完全重建关注“当前状态”},
\qquad
\text{增量更新关注“从旧状态到新状态的变化”。}
}
$$

两种方法都合理，只是适配的求解框架不同。

### 1.6 活跃集稳定为什么可以作为收敛信号

当迭代接近局部解时，通常会同时发生两件事：

1. Newton 位移更新变小
2. 近接触结构趋于稳定

后者可以写成

$$
\hat C(x_{m+1})=\hat C(x_m).
$$

其物理含义是：当前局部解附近，“谁在接触、谁不在接触”的判定已经不再频繁跳变。

这当然不是单独充分的收敛条件。因为集合稳定，不代表平衡方程已经充分满足；但它往往是一个很有价值的辅助信号：

- 如果位移步长还很大，而约束集却一直剧烈变化，说明解还远未稳定
- 如果位移步长很小，约束集也不再变化，就说明当前局部接触拓扑已经稳定下来

因此，活跃集稳定更像一个“结构收敛”的信号，而不是唯一的数值停止条件。

### 1.7 空间哈希为什么是约束集更新的必要基础设施

不管是完全重建还是增量更新，核心瓶颈都不是写集合本身，而是：

> 你怎样在海量 primitive pair 里，快速找出可能进入近接触区间的那一小部分？

空间哈希的作用，就是把这个全局问题局部化。它先把空间切成离散体素，再把点、边、面按其占据的体素分桶。于是一次查询不再看全局所有 primitives，而只看若干相邻体素中的元素。

对三角网格表面而言，这个 broad phase 还有一个重要特征：

1. 运动学候选主要按 point-triangle 与 edge-edge 两大类组织
2. 但真正进入 barrier 的最近特征类型，可能是 point-point、point-edge、point-triangle 或 edge-edge

这说明：

> broad phase 的“候选类型”与 narrow phase 的“距离类型”并不是同一层概念。

这也是为什么第 11 讲先讲约束集更新，而第 12 讲才专门讲组合距离和可微性。前者先解决“找谁”，后者再解决“怎么算”。

---

## 二、代码架构与公式对应

这一讲的核心代码其实分成两条不同的更新链：

1. **IP 路线**：每次从当前几何状态重建 barrier 约束集
2. **QP/SQP 路线**：保留旧活跃集，并沿搜索方向做增量式 active-set 更新

因此如果不把这两条链分开，就很容易把 lecture11 的“约束集更新”理解混乱。

### 2.1 系统架构总览

先把两条路径压成一张文字图：

```text
IP / barrier path
Optimizer::computeConstraintSets
  -> SpatialHash::build(data, avgEdgeLen / 3.0)
  -> SelfCollisionHandler::computeConstraintSet(...)
     -> queryPointForTriangles(...)
     -> dType_PT -> d_PP / d_PE / d_PT
     -> queryEdgeForEdgesWithBBoxCheck(...)
     -> dType_EE -> d_PP / d_PE / d_EE
     -> constraintSet / paraEEMMCVIDSet / MMActiveSet_CCD

QP / SQP active-set path
Optimizer::updateActiveSet_QP
  -> SelfCollisionHandler::updateActiveSet_QP(...)
     -> SpatialHash(mesh, searchDir0, 1, avgEdgeLen / 3.0, true)
     -> queryPointForTriangles(pos, dir, eta)
     -> queryEdgeForEdges(v0, v1, p0, p1, eta, i)
     -> CCD -> toi
     -> activeSet_next / mmcvid_to_toi
```

从理论上看，这两条路径分别对应：

- 完全重建版本的 $\hat C(x)$
- 增量更新版本的活跃集 $\mathcal A_{m+1}$

也就是说，lecture11 不是一个函数的故事，而是“同一个理论问题在两种求解框架里的两套实现”。

### 2.2 动力学精度在代码里怎样落地

论文 4.5 给出的停止判据是

$$
h^{-1}\|H^{-1}\nabla B_t(x)\|_\infty < \epsilon_d.
$$

当前代码的落点是两步。

第一步，设置目标尺度：

```cpp
// src/TimeStepper/Optimizer.cpp:2946-2950
void Optimizer<dim>::updateTargetGRes(void)
{
    targetGRes = std::sqrt(
        relGL2Tol * (animConfig.useAbsParameters ? 1 : bboxDiagSize2 * dtSq));
}
```

第二步，用当前 Newton 方向做判断：

```cpp
// src/TimeStepper/Optimizer.cpp:1871-1875
double distToOpt_PN = searchDir.cwiseAbs().maxCoeff();
spdlog::info("distToOpt_PN = {:g}, targetGRes = {:g}", distToOpt_PN, targetGRes);
bool gradVanish = (distToOpt_PN < targetGRes);
```

公式到代码变量的映射是：

| 数学对象 | 代码变量 | 含义 |
|---|---|---|
| $p_N=-H^{-1}\nabla B_t(x)$ | `searchDir` | 当前 Newton 搜索方向 |
| $\|p_N\|_\infty$ | `distToOpt_PN` | 方向的无穷范数 |
| $h\epsilon_d$ 的离散版本 | `targetGRes` | 当前时间步的停止阈值 |

这和论文的精神是一致的：停止依据看的是 **Newton 步本身**，而不是 line search 之后真的迈出了多大比例。

#### 一个实现差异

lecture11 最值得记住的差异之一是：当前代码并没有把论文里的 complementarity 残差当成主停止准则。

初始化里可以直接看到：

```cpp
// src/TimeStepper/Optimizer.cpp:98-101
relGL2Tol = 1.0e-8;
// TODO: Renable the Fischer-Burmeister check
fbNormTol = std::numeric_limits<double>::infinity();
```

这意味着：

- 论文 4.5 讨论的“解精度”核心仍然成立
- 但当前仓库默认更依赖 Newton 步大小与 `dHat` 同伦，而不是严格的 Fischer-Burmeister 残差阈值

这是一处必须显式指出的 paper-vs-code 差异。

### 2.3 IP 路线：每轮从当前状态重建约束集

默认 barrier 路线里，约束集通过 `Optimizer::computeConstraintSets(...)` 统一重建：

```cpp
// src/TimeStepper/Optimizer.cpp:2449-2469
void Optimizer<dim>::computeConstraintSets(const Mesh<dim>& data, bool rehash)
{
#ifdef USE_SH_CCS
    if (rehash) {
        sh.build(data, data.avgEdgeLen / 3.0);
    }
#endif
    for (int coI = 0; coI < animConfig.meshCollisionObjects.size(); ++coI) {
        animConfig.meshCollisionObjects[coI]->computeConstraintSet(
            data, sh, dHat,
            MMActiveSet[coI], paraEEMMCVIDSet[coI], paraEEeIeJSet[coI],
            CFL_FOR_CCD, MMActiveSet_CCD[coI]);
    }
    if (animConfig.isSelfCollision) {
        SelfCollisionHandler<dim>::computeConstraintSet(
            data, sh, dHat,
            MMActiveSet.back(), paraEEMMCVIDSet.back(), paraEEeIeJSet.back(),
            CFL_FOR_CCD, MMActiveSet_CCD.back());
    }
}
```

这对应理论上的

$$
\hat C(x)=\{k\mid d_k(x)<\hat d\}.
$$

这里有三个实现细节必须说清：

1. 代码里的 `dHat` 存的是**平方距离阈值**
2. `MMActiveSet` 是当前 barrier 真正要用的裁剪后约束集
3. `MMActiveSet_CCD` 是给 lecture10 里的 CCD 线搜索加速准备的候选集，不等于 barrier 主约束集

也就是说，同一个“近接触搜索”动作，实际会同时产出：

- barrier 能量用的集合
- 近平行边特殊处理集合
- 给 CCD culling 用的 PTEE 候选集合

### 2.4 `SpatialHash`：体素化 broad phase 的具体结构

`SpatialHash` 的静态建表版本在 `src/Utils/SpatialHash.hpp:46-200`。先看关键成员：

```cpp
// src/Utils/SpatialHash.hpp:24-32
Eigen::Matrix<double, 1, dim> leftBottomCorner, rightTopCorner;
double one_div_voxelSize;
Eigen::Array<int, 1, dim> voxelCount;
int voxelCount0x1;

int surfEdgeStartInd, surfTriStartInd;
std::unordered_map<int, std::vector<int>> voxel;
```

这些量分别对应：

| 数学对象 | 代码变量 | 含义 |
|---|---|---|
| 体素网格包围盒 | `leftBottomCorner`, `rightTopCorner` | 当前表面覆盖的空间范围 |
| 体素边长倒数 | `one_div_voxelSize` | 位置到体素坐标的缩放 |
| 网格分辨率 | `voxelCount` | 各轴体素数 |
| 线性体素编号 | `ix + iy * n_x + iz * n_x n_y` | `ix + yzOffset` | 

建表时，代码把三类表面 primitive 都塞进同一张哈希表，只是用编号区间区分：

```cpp
// src/Utils/SpatialHash.hpp:61-63
surfEdgeStartInd = mesh.SVI.size();
surfTriStartInd = surfEdgeStartInd + mesh.SFEdges.size();
```

所以：

- 小于 `surfEdgeStartInd` 的编号表示表面点
- 介于 `surfEdgeStartInd` 与 `surfTriStartInd` 的表示表面边
- 大于等于 `surfTriStartInd` 的表示表面三角形

再看建表逻辑：

1. 顶点按位置插入一个体素
2. 边按自身轴对齐包围盒覆盖的所有体素插入
3. 三角形也按自身轴对齐包围盒覆盖的所有体素插入

这正是典型的 broad phase 思路：宁可多收一些假阳性候选，也不能漏掉真正近邻。

### 2.5 `computeConstraintSet` 的 point-triangle 路径

在 self-collision 的 barrier 路线里，PT 候选先通过空间哈希查出来，再通过距离分类细化。关键代码在 `src/CollisionObject/SelfCollisionHandler.cpp:2156-2255`：

```cpp
// src/CollisionObject/SelfCollisionHandler.cpp:2176-2253
std::unordered_set<int> triInds;
sh.queryPointForTriangles(mesh.V.row(vI), sqrtDHat, triInds);
for (const auto& sfI : triInds) {
    ...
    int dtype = dType_PT(...);
    double d;
    switch (dtype) {
    case 0: d_PP(..., d); break;
    case 3: d_PE(..., d); break;
    case 6: d_PT(..., d); break;
    }
    if (d < dHat) {
        constraintSetPT[svI].emplace_back(...);
    }
    if (getPTEE && d < dHat) {
        cs_PT[svI].emplace_back(sfI);
    }
}
```

这里最关键的公式到代码映射是：

| 理论对象 | 代码变量 | 说明 |
|---|---|---|
| 几何阈值 $\hat d_{\mathrm{geom}}$ | `sqrtDHat` | broad phase 查询半径 |
| 平方距离阈值 $\hat d$ | `dHat` | narrow phase 真正比较的量 |
| 点-三角形最近特征分类 | `dType_PT(...)` | 0..6 决定是 PP / PE / PT 哪一支 |
| 进入裁剪集的条件 | `d < dHat` | 当前 pair 进入 barrier 邻域 |

这段代码说明了一个 lecture11 的核心事实：

> broad phase 只按 “point-triangle 候选” 组织，但真正进入 barrier 的距离类型可能退化成 point-point、point-edge 或 point-triangle。

这也正好接上第 12 讲的主题：组合距离（combinatorial distance）。

### 2.6 `computeConstraintSet` 的 edge-edge 路径与近平行特殊处理

EE 路径更复杂，因为它不仅要分类最近特征，还要单独处理近平行边。关键代码在 `src/CollisionObject/SelfCollisionHandler.cpp:2281-2475`：

```cpp
// src/CollisionObject/SelfCollisionHandler.cpp:2281-2308
std::vector<int> edgeInds;
sh.queryEdgeForEdgesWithBBoxCheck(
    mesh, mesh.V.row(meshEI.first), mesh.V.row(meshEI.second),
    sqrtDHat, edgeInds, eI);

int dtype = dType_EE(...);
double EECrossSqNorm, eps_x;
computeEECrossSqNorm(..., EECrossSqNorm);
compute_eps_x(..., eps_x);
int add_e = (EECrossSqNorm < eps_x) ? -eJ - 2 : -1;
```

这里：

- `queryEdgeForEdgesWithBBoxCheck(...)` 先用体素查询，再做一次边包围盒相交过滤
- `dType_EE(...)` 决定当前最近特征属于 PP、PE 还是真正的 EE
- `EECrossSqNorm < eps_x` 用来识别近平行边

然后 narrow phase 根据 `dtype` 分支计算真实距离：

```cpp
// src/CollisionObject/SelfCollisionHandler.cpp:2315-2388
switch (dtype) {
case 0: d_PP(..., d); break;
case 2: d_PE(..., d); break;
case 8: d_EE(..., d); break;
}
if (d < dHat) {
    ...
}
```

这段之后还有两个非常工程化的整理步骤。

第一步，处理重复的 PP/PE 约束：

```cpp
// src/CollisionObject/SelfCollisionHandler.cpp:2434-2475
std::map<MMCVID, int> constraintCounter;
...
++constraintCounter[cI];
...
constraintSet.emplace_back(MMCVID(ccI.first[0], ccI.first[1], ccI.first[2], -ccI.second));
```

这表示同一个几何约束可能会从不同候选路径里被看到，于是代码用 `constraintCounter` 先计数，再把重数编码进 `MMCVID` 的第四个分量。

第二步，把近平行边拆去单独通道：

```cpp
// src/CollisionObject/SelfCollisionHandler.cpp:2446-2467
paraEEMMCVIDSet.emplace_back(...);
paraEEeIeJSet.emplace_back(...);
```

这对应 lecture9 里出现过的 parallel-EE 特殊 Hessian 路径。换句话说：

> lecture11 的约束集更新，不只是“找出谁近”，还要顺便告诉后续组装阶段“谁是普通约束，谁是近平行边特例”。

### 2.7 增量更新路线：`updateActiveSet_QP`

若走 QP / SQP 路线，代码不会每轮完全重建，而是沿搜索方向增量加入新活跃约束。入口在 `src/TimeStepper/Optimizer.cpp:1296-1321`：

```cpp
// src/TimeStepper/Optimizer.cpp:1296-1321
bool Optimizer<dim>::updateActiveSet_QP()
{
    const double eta = 2 * animConfig.constraintOffset;
    ...
    newConstraintsAdded |= SelfCollisionHandler<dim>::updateActiveSet_QP(
        result, searchDir, animConfig.constraintType,
        MMActiveSet_next.back(), mesh_mmcvid_to_toi, animConfig.ccdMethod,
        eta, animConfig.ccdTolerance);
    MMActiveSet.back() = MMActiveSet_next.back();
    return newConstraintsAdded;
}
```

真正的动作在 `src/CollisionObject/SelfCollisionHandler.cpp:1891-2145`。先看它怎样构造“运动感知”的空间哈希：

```cpp
// src/CollisionObject/SelfCollisionHandler.cpp:1916-1920
Eigen::MatrixXd searchDir0 = mesh.V - mesh.V_prev;
searchDir0 = Eigen::Map<Eigen::VectorXd>(searchDir0.data(), searchDir0.size());
searchDir0 += searchDir;
SpatialHash<dim> sh(mesh, searchDir0, 1, mesh.avgEdgeLen / 3.0, true);
```

这调用的是 `SpatialHash` 的第二个 `build(...)` 重载，定义在 `src/Utils/SpatialHash.hpp:589-750`。它与静态版最大的区别是：

1. 不只看当前顶点位置
2. 还看顶点沿搜索方向扫过的整段轨迹包围盒
3. 若运动跨度过大，会先缩小 `curMaxStepSize`，避免一个 primitive 横跨太多体素

核心控制逻辑是：

```cpp
// src/Utils/SpatialHash.hpp:614-618
const double spanSize = curMaxStepSize * pSize / voxelSize;
if (spanSize > 1) {
    curMaxStepSize /= spanSize;
}
```

这相当于在 broad phase 阶段做了一个工程化的 CFL 式限幅：不是为了保证物理正确性，而是为了保证哈希桶占据不会爆炸。

随后，增量 active-set 更新不再只看当前位置，而是对带方向的 PT / EE 候选做 CCD：

```cpp
// src/CollisionObject/SelfCollisionHandler.cpp:1930-1999
sh.queryPointForTriangles(
    mesh.V_prev.row(vI),
    mesh.V.row(vI) + searchDir.segment<dim>(vI * dim).transpose() - mesh.V_prev.row(vI),
    sTriInds, eta);
...
intersects = CTCD::vertexFaceCTCD(..., eta, toi);
```

```cpp
// src/CollisionObject/SelfCollisionHandler.cpp:2023-2100
sh.queryEdgeForEdges(
    mesh.V_prev.row(edge1.first).transpose(),
    mesh.V_prev.row(edge1.second).transpose(),
    ...,
    sEdgeInds, eta, i);
...
intersects = CTCD::edgeEdgeCTCD(..., eta, toi);
```

因此，这条路径真正对应的是：

$$
\mathcal A_{m+1}
=
\mathcal A_m
\cup
\{\text{沿当前搜索方向首次进入偏移接触区的 pair}\}.
$$

这就是 lecture11 里“增量更新”的代码化版本。

### 2.8 当前实现怎样处理精度、活跃集稳定和同伦

lecture11 的另一个关键点，是要看清代码真正把哪些量当停止条件，哪些量只是日志或辅助信号。

先看 `dHat` 同伦与几何精度：

```cpp
// src/TimeStepper/Optimizer.cpp:1707-1771
if (constraintVal.maxCoeff() < dHatTarget) {
    updateDHat = false;
}
...
if constexpr (HOMOTOPY_VAR == 1) {
    if (updateDHat) {
        dHat *= 0.5;
        if (dHat < dHatTarget) {
            dHat = dHatTarget;
        }
        computeConstraintSets(result);
    }
}
```

这里说明当前仓库默认并不是纯论文语气下的“直接固定 $\hat d$ 求解”，而是：

1. 从较大的 `dHat` 开始
2. 若当前距离范围已满足目标，再停止缩小
3. 否则继续把 `dHat` 对半减小并重建约束集

再看活跃集稳定：

```cpp
// src/TimeStepper/Optimizer.cpp:1555-1599, 1622-1666
bool activeSetChanged = false;
...
if (activeSet_lastH[coI] != activeSet[coI]) {
    activeSetChanged = true;
    activeSet_lastH[coI] = activeSet[coI];
}
...
if (MMActiveSet_lastH.back() != MMActiveSet.back()) {
    activeSetChanged = true;
    MMActiveSet_lastH.back() = MMActiveSet.back();
}
```

代码确实在跟踪“集合是否稳定”，但真正的 break 条件却是：

```cpp
// src/TimeStepper/Optimizer.cpp:1755-1757
// if (!updateDHat && !updateFricDHat && !activeSetChanged) {
if (!updateDHat && !updateFricDHat) {
    break;
}
```

也就是说：

- 活跃集稳定被计算了
- 但当前默认实现并**没有**把它作为硬停止条件

这同样是 lecture11 中值得明确指出的 code-vs-theory 差异。

### 2.9 这一讲更合适的验证方式

这一讲最合适的验证不是有限差分，而是“约束集与精度行为验证”。可以从四个角度做：

1. **约束集规模验证**
   观察 `MMActiveSet.back().size()`、`paraEEMMCVIDSet.back().size()` 与日志中的 `# constraint`、`# paraEE` 是否随 `dHat` 缩小而增大。

2. **空间哈希收益验证**
   比较启用和关闭 `USE_SH_CCS` 时，单次 `computeConstraintSet(...)` 的候选对数量与耗时变化。

3. **活跃集稳定验证**
   记录相邻迭代中约束集是否相同，并对照 `searchDir.cwiseAbs().maxCoeff()` 是否同步趋小。

4. **几何精度同伦验证**
   跟踪 `dHat`、`constraintVal.maxCoeff()` 与 `targetGRes`，确认代码实际上是在“先把当前 barrier 子问题解到给定 Newton 精度，再逐步把几何窗口缩紧”。

---

## 三、论文精读

本节对应论文 Section 4.5 “IPC solution accuracy”和 Section 4.6 “Constraint set update and CCD acceleration”。我按自然段转述，并在每段后补阅读笔记。

### 3.1 Section 4.5：收敛后的 IPC 直接满足离散动量平衡

**转述**

论文重新讨论“精度”时强调，IPC 收敛后并不是只得到一个表面上看起来不穿透的状态，而是直接满足离散动量平衡。以隐式 Euler 为例，若 barrier 增量势能的一阶条件成立，那么惯性项、弹性项与接触项会在离散时间层面严格平衡。论文把接触力写成 barrier 导数乘刚度系数的形式，从而说明 barrier 接触并不是一团抽象势能，而是可以明确解释成一组离散接触力。

**阅读笔记**

- 这是 lecture11 最核心的理论结论：IPC 的“精度”首先是平衡方程精度，而不只是“视觉上没穿透”。
- 它把第 9 讲的 Newton 驻点条件和第 6 讲的离散动力学重新接起来了。
- 代码层面上，`searchDir` 对应的正是 $-H^{-1}\nabla B_t$，它的范数就在衡量“离这个平衡点还有多远”。

### 3.2 Section 4.5：正接触力、可行性与离散互补性

**转述**

论文接着指出，接触力的正性来自 barrier 函数导数的符号性质；而第 10 讲讨论过的线搜索过滤器则保证每一步更新保持可行。再加上 barrier 定义本身在距离超过 $\hat d$ 时不再施力，于是离散互补性也自动满足：接触力不会作用在超过目标几何精度范围之外的 pair 上。

**阅读笔记**

- 这段实际上把第 9、10、11 讲串成了一条闭环：第 9 讲给方向，第 10 讲保可行，第 11 讲讲收敛后的物理意义。
- 论文在这里谈的是“理论上的互补性结构”，而当前代码默认并没有把 Fischer-Burmeister 残差作为主停止判据。
- 因此本仓库更像是在保留这一理论解释的同时，采用了更工程化的停止逻辑。

### 3.3 Section 4.6：为什么每次都要更新裁剪后的约束集

**转述**

论文说明，每一次 line search 在 backtracking 之前都要做 CCD，以保证轨迹无交叉；而每一次能量、梯度和 Hessian 评估又都要重新计算距离，更新当前裁剪后的约束集 $\hat C(x)$。如果没有额外加速，这会导致大量 primitive-pair 距离检测，因此作者提出把空间哈希与距离过滤结合起来，尽量减少真正需要进入窄相位计算的 pair 数量。

**阅读笔记**

- 这里的关键词不是单独的 CCD，也不是单独的距离，而是“CCD 和约束集更新一起吃掉了大量接触开销”。
- 代码里这一段的直接落点就是 `computeConstraintSets(...)`、`SpatialHash::build(...)` 和 `SelfCollisionHandler::computeConstraintSet(...)`。
- 这也解释了为什么 lecture11 的重点文件从 `Optimizer::lineSearch` 转移到了 `SpatialHash` 与 `SelfCollisionHandler`。

### 3.4 Section 4.6：CFL 风格上界如何进一步减少 CCD

**转述**

论文进一步指出，很多不在 $\hat C(x)$ 内的 pair 当前都离得至少比 $\hat d$ 更远。因此可以利用当前搜索方向上的最大相对位移，为这些远处 pair 构造一个保守步长上界。只要这个上界足够小，它们在这一轮线搜索里就不可能突然冲入接触区，于是就没有必要为它们做昂贵 CCD。论文报告说，这种 culling 在他们的实验里能显著减少 CCD 成本，而几乎不增加 Newton 迭代次数。

**阅读笔记**

- 这正对应 lecture10 里的 CFL 风格步长过滤，但 lecture11 进一步说明了它与“裁剪约束集更新”是同一个整体优化的一部分。
- 当前代码用 `CFL_FOR_CCD`、`USE_SH_CCS` 和 `USE_SH_LFSS` 三个开关把这套思路拆成了不同层次的工程实现。
- 论文文字里把这一策略表述成“避免对不在 $\hat C$ 的 pair 做不必要 CCD”，而代码则把它具体化成 `MMActiveSet_CCD`、partial CCD 和 full CCD fallback 的混合流程。

#### 一个很常见的误会：$\hat C(x)$ 已经过滤了，为什么 CCD 还要再过滤一次

答案是：因为这两次过滤针对的根本不是同一个问题。

第一层过滤，也就是

$$
\hat C(x)=\{k \mid d_k(x)<\hat d\},
$$

回答的是：

> 在当前配置 $x$ 上，哪些 pair 足够近，应该进入 barrier 能量和导数的装配？

这是一种**当前位置过滤**。它只看“现在近不近”。

但 line search 里的 CCD / CFL filter 回答的是：

> 沿当前搜索方向走这一步时，哪些 pair 可能在中途从远处冲进危险区？

这是一种**整步轨迹过滤**。它关心的是“这一段路上会不会出事”。

所以完全可能出现下面这种情况：

- 当前某对 pair 距离是 $0.05$
- 目标阈值 $\hat d = 0.01$
- 它现在不在 $\hat C(x)$ 里
- 但如果搜索步足够大，它沿途仍然可能从 $0.05$ 一路降到 $0.005$，甚至穿透

这时如果只看 $\hat C(x)$，你会误以为“它现在不重要”；但从 line search 安全性看，它显然仍然可能是危险 pair。

因此 IPC 才需要两层不同的 culling：

- $\hat C(x)$：决定谁进入 barrier 装配
- CCD / CFL filter：决定谁需要为了这一轮步长安全再接受连续时间检查

前者管“当前目标函数里谁非零”，后者管“这一整步里谁可能突然变坏”。把这两层分开，才能既不漏碰撞，又不把所有远处 pair 都拖进昂贵的 CCD。

### 3.5 结构化提取补充：Figure 4 与 Eq. (8)–(9)

![Figure 4：Extreme stress test](paper.extract/assets/paper/auto/images/1599c712647f769bf0f0c47e01026038ca3e01db16fb138b77a4aeb454d71bf6.jpg)

Figure 4 来自 `paper.extract/document.md` 对 Section 4.5 附近实验图的提取。它展示了一束细杆在两端持续扭转 100 秒后的高接触、高屈曲状态。论文把这张图放在解精度章节附近，其实不是为了“秀效果”，而是为了说明：IPC 的精度判据不是只在温和场景里成立，而是打算在长期、极端、重复接触下仍然维持动量平衡与几何合法性。

对应的两条公式清理后分别是

$$
\nabla_x B_t(x,\hat{d})=0
\;\Longrightarrow\;
M\left(\frac{x-\hat{x}}{h^2}\right)
=
-\nabla \Psi(x)
+ \sum_{k\in C}\lambda_k \nabla d_k(x),
$$

以及

$$
\lambda_k
=
-\frac{\kappa}{h^2}\frac{\partial b}{\partial d_k}.
$$

把这两条式子和 Figure 4 放一起看，会更容易理解 Section 4.5 的真实意思：所谓“IPC 解得够准”，不是一个抽象优化学指标，而是指在高压接触场景里，离散动量平衡、正接触力、无交叉和可选的无翻转会同时成立。

---

## 四、课后练习

1. 概念题：请用你自己的话区分下面三个量各自控制什么：
   $$
   \epsilon_d,\qquad \hat d,\qquad \kappa.
   $$
   要求说明它们分别对应“求解器精度”“几何精度”“条件数/排斥尺度”中的哪一个。

2. 推导题：从
   $$
   B_t(x)=E_t(x)+\kappa \sum_k b(d_k(x),\hat d)
   $$
   出发，完整推导
   $$
   \nabla E_t(x)+\sum_k \lambda_k \nabla d_k(x)=0,
   \qquad
   \lambda_k=-\kappa \frac{\partial b}{\partial d_k}.
   $$
   并解释为什么 $\lambda_k$ 可以解释成离散接触力。

3. 数值题：设
   $$
   \text{relGL2Tol}=10^{-8},
   \qquad
   \| \text{bbox} \|^2 = 4,
   \qquad
   h=0.025.
   $$
   按 lecture11 的代码公式手工计算 `targetGRes`，并解释它与论文里的 $h\epsilon_d$ 是什么关系。

4. 读码题：请在仓库中找到以下三段逻辑，并各写一句话说明它们的职责：
   - `SpatialHash::build(mesh, voxelSize)`
   - `SelfCollisionHandler::computeConstraintSet(...)`
   - `SelfCollisionHandler::updateActiveSet_QP(...)`

5. 实验题：选择一个存在明显自碰撞的例子，记录一个时间步中每次 Newton 迭代的：
   - `MMActiveSet.back().size()`
   - `paraEEMMCVIDSet.back().size()`
   - `distToOpt_PN`
   - 当前 `dHat`

   然后判断：当前代码里，真正主导终止的是 Newton 步大小、`dHat` 同伦，还是活跃集稳定性。

---

## 五、术语表

| 英文 | 中文 | 首次出现 |
|---|---|---|
| solution accuracy | 求解精度 | §0.1 |
| dynamics accuracy | 动力学精度 | §0.2 |
| geometric accuracy | 几何精度 | §0.2 |
| culled constraint set | 裁剪后的约束集 | §0.3 |
| active set | 活跃集 | §0.3 |
| momentum balance | 动量平衡 | §0.1 |
| complementarity | 互补性 | §3.2 |
| spatial hash | 空间哈希 | §0.4 |
| broad phase | 宽相位 / broad phase | §0.4 |
| narrow phase | 窄相位 / narrow phase | §0.4 |
| voxel | 体素 | §0.4 |
| incremental update | 增量更新 | §1.5 |
| full rebuild | 完全重建 | §1.5 |
| time of impact (TOI) | 首次碰撞时间 | §2.7 |
| nearly parallel edge-edge | 近平行边边 | §2.6 |

---

## 六、下节预告

这一讲我们已经知道了 barrier 求解器怎样判断“解得够准”，也知道了近接触约束集是怎样被持续更新出来的。但直到现在，还有一个核心黑盒仍未打开：

> 当代码说某个 point-triangle 或 edge-edge pair 的距离是 $d_k(x)$ 时，这个距离到底是怎样分情况定义的？为什么它几乎处处可微，却又会在分类边界上出现不可微？

下一讲就专门解决这个问题：`dType_PT`、`dType_EE`、组合距离、梯度与 Hessian 的解析表达式，会从这里正式登场。
