# Lecture 13：IPC 核心算法完整流程串讲

> **所属部分**：第二部分 · IPC 核心算法深度剖析
> **关键文件**：`src/TimeStepper/Optimizer.hpp`, `src/TimeStepper/Optimizer.cpp`, `src/main.cpp`
> **论文对应**：Section 4 (Primal Barrier Contact Mechanics), Algorithm 1 (Barrier Aware Projected Newton)
> **目标**：把前面几讲分开讲过的增量势、barrier、距离、Hessian、线搜索和约束集更新重新装回一个完整求解器，真正看懂“一次时间步”在代码里是怎样从输入一路走到输出的。

---

## 零、数学前置

第 9 到第 12 讲，我们把 IPC 求解器拆成了很多局部部件：

- 增量势（incremental potential）
- barrier 能量
- 组合距离与其梯度、Hessian
- PSD 投影
- 交叉感知线搜索
- 约束集更新

但真正运行时，程序并不是“先学完一个公式再停一下”，而是把这些部件在一次时间步里反复调用。要读懂第 13 讲，我们只需要先把六个对象重新放回同一张图里：

1. 上一时刻状态 $x^t, v^t$
2. 无接触预测位置 $\hat x$
3. 时间步势能 $E(x)$
4. barrier 增广后的目标 $B_t(x)$
5. 当前近接触约束集 $\hat C(x)$
6. Newton 方向 $p$ 与线搜索步长 $\alpha$

### 0.1 一次时间步到底在最小化什么

对隐式 Euler（implicit Euler），论文把单步更新写成增量势最小化：

$$
\boxed{
E(x, x^t, v^t)
=
\frac12 (x - \hat x)^T M (x - \hat x)
- h^2 x^T f_d
+ h^2 \Psi(x),
}
$$

其中

$$
\hat x = x^t + h v^t + h^2 M^{-1} f_e.
$$

这三个量分别代表：

- $x$：我们这一时间步真正要求解的新位置
- $\hat x$：如果暂时忽略内部弹性、接触和其它复杂耦合，只按已知速度与外力前进一步得到的“预测位置”
- $M$：质量矩阵

直觉上，$E(x)$ 在做一件很自然的事：

> 既不想离预测位置 $\hat x$ 太远，也要让材料弹性能 $\Psi(x)$ 和外力做功一起平衡。

#### 一个 1D 小例子

设一个质点质量为 $m=2$，时间步长 $h=0.1$，上一时刻位置为 $x^t=0$，速度为 $v^t=1$，暂时忽略外力。则

$$
\hat x = x^t + h v^t = 0.1.
$$

再设内部弹性能为

$$
\Psi(x)=\frac{50}{2}(x-0.08)^2.
$$

则单步增量势为

$$
E(x)
=
\frac{2}{2}(x-0.1)^2 + 0.1^2 \cdot \frac{50}{2}(x-0.08)^2
=
(x-0.1)^2 + 0.25(x-0.08)^2.
$$

对它求导并令其为零：

$$
2(x-0.1) + 0.5(x-0.08)=0
$$

即

$$
2.5x - 0.24 = 0,
$$

所以

$$
x = 0.096.
$$

这个结果正好说明：

- 若只看惯性预测，位置会在 $0.1$
- 若只看弹性恢复，位置会更想靠近 $0.08$
- 最终解落在两者之间

### 0.2 接触进入之后，目标函数会变成什么

真实接触问题不能只最小化 $E(x)$，因为我们还需要保持 primitive pair 的距离始终为正。IPC 的核心想法是：不用直接解一个显式不等式约束问题，而是在势能上加 barrier：

$$
\boxed{
B_t(x)
=
E(x)
+
\kappa \sum_{k \in \hat C(x)} b\big(d_k(x), \hat d\big).
}
$$

这里：

- $d_k(x)$ 是第 $k$ 个接触 primitive pair 的距离量
- $\hat d$ 是几何精度阈值（accuracy threshold）
- $\kappa$ 是 barrier 刚度（barrier stiffness）
- $\hat C(x)$ 是所有距离不超过 $\hat d$ 的近接触约束集

之所以只在 $\hat C(x)$ 上求和，是因为平滑截断 barrier 满足：

$$
d_k(x) > \hat d
\quad \Longrightarrow \quad
b(d_k(x), \hat d)=0.
$$

所以“远处 pair 不必参与计算”并不是近似，而是 barrier 定义本身就允许它们精确地消失。

### 0.3 Newton 方向到底是什么意思

在某个当前迭代点 $x$，设

$$
g = \nabla B_t(x), \qquad H \approx \nabla^2 B_t(x).
$$

那么二阶局部模型是

$$
m_x(\Delta x)=B_t(x)+g^T \Delta x + \frac12 \Delta x^T H \Delta x.
$$

如果 $H$ 是正定的，最小化这个二次模型得到

$$
\boxed{
p = -H^{-1} g.
}
$$

这就是 Newton 搜索方向。

#### 一个 1D 小例子

若当前某一步上，

$$
g = 1.2,\qquad H = 4,
$$

则

$$
p = -\frac{1.2}{4} = -0.3.
$$

这表示：

> 如果二阶模型可信，那么往负方向移动 $0.3$ 个单位最有希望迅速降低目标函数。

### 0.4 为什么一次时间步里其实有三层循环

IPC 的完整流程不是单层 `while`，而是三层嵌套：

1. **时间步循环**
   从 $(x^t, v^t)$ 走到 $(x^{t+1}, v^{t+1})$

2. **同伦 / 精度外循环**
   在同一个时间步内部，逐步把 barrier 问题从“较容易”推进到“目标精度”

3. **Newton 内循环**
   在固定的同伦参数下，反复做 Hessian 组装、线性求解、CCD 过滤和线搜索

可以把它想成：

> 最外层在推进物理时间；中间层在调整当前接触子问题的难度；最内层才是真正的 Newton 求解器。

### 0.5 公式速查表

1. 预测位置
   $$
   \hat x = x^t + h v^t + h^2 M^{-1} f_e
   $$

2. 隐式 Euler 增量势
   $$
   E(x)=\frac12 (x-\hat x)^T M(x-\hat x)-h^2 x^T f_d + h^2 \Psi(x)
   $$

3. barrier 增广目标
   $$
   B_t(x)=E(x)+\kappa \sum_{k\in \hat C(x)} b(d_k(x), \hat d)
   $$

4. Newton 方向
   $$
   p=-H^{-1}\nabla B_t(x)
   $$

5. 线搜索更新
   $$
   x^{+}=x+\alpha p,\qquad 0<\alpha\le \alpha_{\max}^{\mathrm{feasible}}
   $$

这些式子就是第 13 讲整条流水线的骨架。下面开始把它们串成一次完整时间步。

---

## 一、理论讲解

这一讲的目标不是再引入一个新的局部公式，而是回答一个更大的问题：

> 当 IPC 真正跑起来时，上一讲里那些局部模块到底是怎样在一次时间步里首尾相接的？

整讲按七步展开：

1. 先把一次时间步重新写成一个 barrier 增广的最优化问题
2. 再区分时间步外层、同伦外层和 Newton 内层三种循环
3. 然后把一次 Newton 迭代拆成“评估、求方向、找可行步、回退”
4. 再说明为什么约束集必须随着位置不断重建
5. 接着解释同伦变量 $\hat d$ 与 $\kappa$ 到底在控制什么
6. 然后分析每一步 Newton 迭代的主要复杂度瓶颈
7. 最后解释为什么在大量例子中只需很少几次 Newton 迭代就能收敛

### 1.1 一次时间步的本质：最小化 barrier 增广增量势

从力学上看，一次时间步的任务是：在所有不发生交叉的候选位置中，选出那个最能平衡惯性、外力、弹性与接触反力的新位置。

若暂不考虑摩擦，时间步目标可以统一写成

$$
\boxed{
x^{t+1}
=
\arg\min_x B_t(x),
}
$$

其中

$$
B_t(x)=E(x)+\kappa \sum_{k\in \hat C(x)} b(d_k(x), \hat d).
$$

这里最容易被忽略的一点是：$\hat C(x)$ 本身依赖于当前位置 $x$。因此这个目标函数并不是“固定几项加起来”的简单和，而是一个**随几何状态改变求和范围**的局部化 barrier 势。

这意味着：

1. 每次位置更新后，当前近接触 pair 集合都可能改变
2. 目标函数值、梯度和 Hessian 评估都必须基于当前的 $\hat C(x)$
3. 线搜索中即使只是沿同一条方向缩小步长，活跃 barrier 集合也可能变化

因此 IPC 的完整求解不是“固定约束上的 Newton”，而是：

> 在一个会随状态更新的 barrier 目标上做局部二阶优化。

### 1.2 三层循环：时间推进、同伦推进、Newton 求解

要看懂求解器，最重要的是把三层循环分清楚。

#### 第一层：时间步循环

最外层循环负责把系统从时刻 $t$ 推进到时刻 $t+1$。这一层做的事情包括：

1. 更新脚本化边界条件或外部驱动
2. 构造当前时间步的预测位置 $\hat x$
3. 解当前时间步的 barrier 子问题
4. 收敛后更新速度、加速度以及历史状态

这层循环的输出是新的物理状态 $(x^{t+1}, v^{t+1})$。

#### 第二层：同伦或精度外循环

在单个时间步内部，直接解最终的 barrier 问题有时会过硬。原因很直接：

- 若 $\hat d$ 很小，barrier 只在非常靠近碰撞时才急剧增长，非线性会很强
- 若 $\kappa$ 很大，排斥力会非常硬，线性系统条件数会变差

所以很多实现会在单个时间步里加入第二层外循环，逐步调整这两个量之一：

1. 固定 $\hat d$，改变 $\kappa$
2. 固定或自适应 $\kappa$，逐步减小 $\hat d$

它的本质是：

> 先解一个比较容易、比较平滑的接触子问题，再逐步收紧到目标精度。

#### 第三层：Newton 内循环

在固定的同伦参数下，内层 Newton 循环负责真正把当前 barrier 子问题解到足够精确。

每次迭代都做四件事：

1. 在当前点评估目标的梯度与 Hessian 近似
2. 解线性系统得到搜索方向 $p$
3. 用几何可行性过滤得到最大的安全步长上界
4. 在这个上界内回退，直到目标函数下降

因此，一次时间步的完整结构可以写成：

$$
\boxed{
\text{time step}
\supset
\text{homotopy subproblem}
\supset
\text{Newton iterations}.
}
$$

### 1.3 一次 Newton 迭代到底做了什么

设当前迭代点为 $x^{(m)}$。在这一点，先评估

$$
g^{(m)}=\nabla B_t(x^{(m)}),
\qquad
H^{(m)}\approx \nabla^2 B_t(x^{(m)}).
$$

由于 barrier Hessian 和部分弹性能 Hessian 可能不是正定的，Newton 法不会直接拿原始 Hessian 做全局步，而是先构造一个可以安全下降的二次模型。

于是局部模型写成

$$
m_{x^{(m)}}(\Delta x)
=
B_t(x^{(m)})
+
\big(g^{(m)}\big)^T \Delta x
+
\frac12 \Delta x^T H^{(m)} \Delta x,
$$

并解

$$
\boxed{
H^{(m)} p^{(m)} = -g^{(m)}.
}
$$

求得的 $p^{(m)}$ 是“如果当前局部二阶模型可信，最值得尝试的下降方向”。

但这个方向还不能直接全步使用，因为它可能：

- 让单元翻转
- 让曲面交叉
- 让 barrier 目标不降反升

所以接下来还必须求一个可行步长上界

$$
\alpha_{\max}^{(m)} \in (0, 1],
$$

只允许更新

$$
x^{(m+1)} = x^{(m)} + \alpha p^{(m)},
\qquad
0<\alpha\le \alpha_{\max}^{(m)}.
$$

最后再在这个可行上界里做回退，直到满足下降条件。

### 1.4 为什么约束集必须随着位置不断重建

如果 barrier 是全局支撑函数，那么约束集可能是静态的。但 IPC 刻意采用局部支撑的平滑截断 barrier，结果是：

$$
d_k(x)>\hat d
\quad\Longrightarrow\quad
b(d_k(x),\hat d)=0.
$$

因此，真正参与优化的 pair 只来自当前的近接触集 $\hat C(x)$。而一旦位置更新：

- 某些原来离得远的 pair 可能进入 $\hat d$ 邻域
- 某些原来很近的 pair 可能离开 $\hat d$ 邻域
- 某些 edge-edge pair 可能转入近平行特殊区

所以如果不重建约束集，求解器就会出现两种错误：

1. 漏掉新的危险 pair，导致下一步的 barrier 不完整
2. 保留已经远离的无关 pair，导致不必要的计算和条件数恶化

这就是为什么 IPC 的约束集更新不是一个“初始化时做一次”的动作，而是：

> 每次时间步开始要做，线搜索接受新位置后还要继续做。

### 1.5 同伦变量 $\hat d$ 与 $\kappa$ 分别控制什么

这两个量都影响 barrier 的“硬度”，但方式不同。

#### $\hat d$：几何作用范围

$\hat d$ 决定 barrier 从多远开始起作用。若它更大，则：

- 更多 primitive pair 会进入 $\hat C(x)$
- barrier 作用更早
- 接触力开始出现得更远

若它更小，则：

- 只有极近接触 pair 才保留 barrier
- 问题更接近精确接触
- 但 barrier 曲率会更集中、更尖锐

所以减小 $\hat d$ 本质上是在：

> 提高几何精度，同时增加局部非线性。

#### $\kappa$：排斥强度

$\kappa$ 直接缩放 barrier 项的整体强度。若它过小，接触排斥不够强，需要把距离压得极小才能平衡其它力；若它过大，系统会变得过硬，Hessian 条件数恶化。

因此 $\kappa$ 的作用更像：

> 在“接触反力足够强”和“线性系统不要太病态”之间找一个合适平衡。

同伦外循环的意义，就是让这两个量不要一开始就把问题推到最难的状态。

### 1.6 每次 Newton 迭代的主要瓶颈在哪里

一次 Newton 迭代的代价可以粗略拆成四部分：

$$
\boxed{
T_{\mathrm{Newton}}
\approx
T_{\mathrm{cull}}
+
T_{\mathrm{assemble}}
+
T_{\mathrm{linear\ solve}}
+
N_{\mathrm{ls}}
\big(
T_{\mathrm{CCD}}
+
T_E
\big).
}
$$

这里：

- $T_{\mathrm{cull}}$：构造当前近接触约束集
- $T_{\mathrm{assemble}}$：装配梯度和 Hessian
- $T_{\mathrm{linear\ solve}}$：稀疏矩阵分解与回代
- $N_{\mathrm{ls}}$：线搜索回退次数
- $T_{\mathrm{CCD}}$：每次试步所需的可行性判定
- $T_E$：每次试步后的能量评估

从复杂度直觉看：

1. 在接触较少、自由度很高的体网格问题里，稀疏分解通常是主瓶颈
2. 在强碰撞、频繁回退的场景里，CCD 和约束集重建会显著抬高成本
3. 若空间哈希工作良好，约束集构造通常接近“与表面 primitive 数量线性相关”的平均复杂度；但最坏情况下仍然可能退化到二次候选对规模

所以 lecture13 最需要记住的一件工程事实是：

> IPC 的代价不只在 Newton 方程本身，还在“为了保证这一步既下降又不穿透”所做的几何过滤和重复评估。

### 1.7 为什么 IPC 往往只需很少几次 Newton 迭代

论文里常提到，在很多例子中每个子问题只需要 2 到 5 次左右的 Newton 迭代。这个现象并不是偶然，而是多种机制共同作用的结果。

#### 第一，预测位置本来就离解不远

若前一时间步已经收敛，而且时间步长不是夸张地大，那么由上一时刻速度和外力得到的预测位置 $\hat x$ 往往已经很接近真正的最优解。也就是说，Newton 法不是从一个随机位置起步，而是从一个很好的 warm start 起步。

#### 第二，barrier 只在近接触区域起作用

由于远距离 pair 的 barrier 精确为零，优化器不需要同时处理所有潜在 pair，而只需要修正离碰撞真正近的局部区域。这大大降低了“无关约束带来的噪声”。

#### 第三，局部二阶模型抓住了主要非线性

前几讲已经看到，弹性能 Hessian、barrier Hessian、近平行 EE 特殊 Hessian 都不是粗糙的一阶近似，而是完整的二阶结构再配上 PSD 投影。因此 Newton 方向在局部往往相当有效。

#### 第四，线搜索允许尽量大的可行步

CCD 给出的不是拍脑袋步长，而是由几何可行性保证出来的安全上界。若这个上界接近 $1$，而能量又确实下降，那么 Newton 步经常几乎可以整步接受。这样局部二阶收敛优势就能真正发挥出来。

#### 第五，同伦把最硬的问题拆开了

若直接把系统丢到最终精度和最终刚度上，Newton 迭代往往会更难。把大问题拆成一串更平滑的小问题，本质上是在改善每次子问题的局部条件。

当然，这些都只是**为什么经常很快**的直觉，不是“永远两三步”的定理。强冲击、复杂接触网络、摩擦耦合、极小精度阈值，都会让迭代数显著上升。

---

## 二、代码架构与公式对应

第 13 讲真正重要的地方，在于把上一节的三层循环落实到代码。当前仓库的主线实际上非常清晰：

- `main.cpp` 负责配置、构造能量项与 `Optimizer`
- `Optimizer` 负责整个时间步求解流程编排
- `Energy`、`CollisionObject`、`MeshCO`、`SelfCollisionHandler` 等模块负责提供局部能量、约束、梯度和 Hessian

这一节默认以论文主线 `solveIP == true` 的 barrier 求解路径为主。仓库还支持 QP / SQP 约束求解分支，但那不是 IPC 论文 Algorithm 1 的默认路线。

### 2.1 系统架构总览

先把整条调用关系压成一张图：

```text
main.cpp
  -> 构造 energyTerms / Config
  -> new Optimizer(...)
  -> optimizer->setTime(...)
  -> optimizer->precompute()
  -> 在外部可视化/批处理循环里反复调用 optimizer->solve(1)

Optimizer::solve(1)
  -> 更新脚本化边界条件与外力
  -> fullyImplicit_IP()                      // barrier 求解主路径
     -> initX(...)                           // warm start
     -> computeConstraintSets(result)        // 当前 dHat 下的近接触集
     -> 初始化 dHat / fricDHat / kappa
     -> while (同伦未结束)
          -> initSubProb_IP()
          -> solveSub_IP(...)
             -> while (Newton 子问题未结束)
                  -> computeGradient(...)
                  -> computeSearchDir(...)
                     -> computePrecondMtr(...)
                     -> factorize + solve
                  -> CCD / CFL 过滤得到 alpha_feasible
                  -> lineSearch(alpha)
                     -> stepForward(...)
                     -> computeConstraintSets(...)
                     -> computeEnergyVal(...)
                  -> postLineSearch(...)
          -> 检查 constraint/fb/精度
          -> 更新 dHat / fricDHat / kappa
  -> 更新时间积分状态：result.V_prev / velocity / acceleration / xTilta
```

这里的设计模式很像“**总控编排器 + 多态策略模块**”：

- `Optimizer` 是 orchestrator，掌握全局流程
- `energyTerms` 是材料/能量策略
- `collisionObjects`、`meshCollisionObjects` 和 `SelfCollisionHandler` 是不同接触源的策略接口

### 2.2 `main.cpp`：时间步入口在哪里

真正把求解器跑起来的入口很短。能量项先按配置构造：

```cpp
// src/main.cpp:1410-1429
switch (config.energyType) {
case IPC::ET_NH:
    energyTerms.emplace_back(new IPC::NeoHookeanEnergy<DIM>());
    break;
case IPC::ET_FCR:
    energyTerms.emplace_back(new IPC::FixedCoRotEnergy<DIM>());
    break;
}

optimizer = new IPC::Optimizer<DIM>(
    *triSoup[0], energyTerms, energyParams, false,
    Eigen::MatrixXd(), Eigen::MatrixXi(), Eigen::VectorXi(), config);
optimizer->setTime(config.duration, config.dt);
optimizer->precompute();
```

然后在外层循环中每次只推进一个时间步：

```cpp
// src/main.cpp:153-166
if (iterNum < config.tol.size()) {
    optimizer->setRelGL2Tol(config.tol[iterNum]);
}
converged = optimizer->solve(1);
if (converged == 2) {
    converged = 0;
}
iterNum = optimizer->getIterNum();
```

这段代码说明两件事：

1. 图形界面或离线驱动层不直接碰 Newton 细节，它只负责不断调用 `solve(1)`
2. 真正的一次物理时间步，从这里开始完全交给 `Optimizer`

### 2.3 `Optimizer` 构造函数：把整台机器的状态搭起来

构造函数负责初始化几乎所有全局状态，尤其是与 paper Section 4 直接对应的变量。

最关键的一组是求解分支开关：

```cpp
// src/TimeStepper/Optimizer.cpp:124-128
solveWithQP  = (animConfig.isConstrained && (animConfig.constraintSolverType == CST_QP));
solveWithSQP = (animConfig.isConstrained && (animConfig.constraintSolverType == CST_SQP));
solveIP      = (animConfig.isConstrained && (animConfig.constraintSolverType == CST_IP));
```

lecture13 的主线只跟踪 `solveIP` 这一支，因为它才对应 paper 的 barrier-aware projected Newton。

接着，构造函数把 paper 中的三个核心参数落成成员变量：

1. 预测位置 $\hat x$ 对应 `xTilta`
2. barrier 几何阈值 $\hat d$ 对应 `dHat`
3. barrier 刚度 $\kappa$ 对应 `kappa`

对应代码如下：

```cpp
// src/TimeStepper/Optimizer.cpp:249, 275-314
computeXTilta();

dHatEps = 1.0e-3;
dHat = dHatEps * dHatEps;
if (!animConfig.useAbsParameters) {
    dHat *= bboxDiagSize2;
}

dHatTarget = 1.0e-6;
...

kappa = 0.0;
if (animConfig.tuning.size() > 0) {
    kappa = animConfig.tuning[0];
    upperBoundKappa(kappa);
}
if (kappa == 0.0) {
    suggestKappa(kappa);
}
```

这里有两个 lecture13 必须点明的实现差异。

#### 差异一：代码里的 barrier 输入默认是平方距离

前一讲已经讲过，本仓库 barrier 入口函数 `compute_b(d, dHat, ...)` 的 `d` 与 `dHat` 都是平方距离量。因此：

$$
\text{paper 里的 } d,\hat d
\quad\longleftrightarrow\quad
\text{代码里实际常用的是 } d^2,\hat d^2.
$$

也就是说，代码变量名仍叫 `dHat`，但从量纲上看它更接近“平方后的接触阈值”。

#### 差异二：当前编译配置默认更像 `dHat` 同伦

`src/Utils/Types.hpp` 里有三行对 lecture13 非常关键：

```cpp
#define HOMOTOPY_VAR 1 // 0: kappa, 1: dHat
#define CFL_FOR_CCD 2
#define ADAPTIVE_KAPPA
```

这表示：

- 默认 outer homotopy 主要通过减小 `dHat` 推进
- 线搜索前的 CCD 上界会混合 CFL 风格界和完整 CCD
- `kappa` 还允许在特定时刻被自适应初始化/更新

这和论文 4.3 里“直接设定目标 $\hat d$，并自适应调整 $\kappa$”的叙述并不完全一样。当前实现更像：

> 以 `dHat` 同伦为主，以 `kappa` 自适应为辅。

### 2.4 `computeXTilta()`：论文里的 $\hat x$ 在代码里是什么

论文 Eq. (1) 里的

$$
\hat x = x^t + h v^t + h^2 M^{-1} f_e
$$

在代码里由 `computeXTilta()` 计算。以 backward Euler 为例：

```cpp
// src/TimeStepper/Optimizer.cpp:1237-1254
if (result.isDBCVertex(vI)) {
    xTilta.row(vI) = result.V_prev.row(vI);
} else {
    xTilta.row(vI) =
        result.V_prev.row(vI)
        + (velocity.segment<dim>(vI * dim) * dt + gravityDtSq).transpose();
}
```

这段代码和公式的对应关系是：

- `result.V_prev.row(vI)` 对应 $x^t$
- `velocity.segment<dim>(vI * dim) * dt` 对应 $h v^t$
- `gravityDtSq` 对应 $h^2 M^{-1} f_e$ 的重力部分
- DBC 顶点直接冻结到上一时刻位置

也就是说，`xTilta` 不是一个“神秘缓存”，它就是 lecture13 理论主线里那个：

$$
\hat x.
$$

### 2.5 `precompute()` 与 `solve()`：外层时间步循环怎样展开

在正式推进时间步之前，`precompute()` 先把稀疏模式和初始能量等准备好：

```cpp
// src/TimeStepper/Optimizer.cpp:458-482
linSysSolver->set_pattern(result.vNeighbor, result.DBCVertexIds);
if (solveIP) {
    computeConstraintSets(result);
}
computePrecondMtr(result, true, linSysSolver, animConfig.dampingStiff);
linSysSolver->analyze_pattern();
computeEnergyVal(result, false, lastEnergyVal);
```

这对应的是“先知道系统大概长什么样，再开始正式时间推进”。

真正的时间步循环在 `solve()`：

```cpp
// src/TimeStepper/Optimizer.cpp:511-569
if (animScripter.stepAnimScript(...)) {
    updatePrecondMtrAndFactorize();
}

if (globalIterNum >= frameAmt) {
    return 1;
} else {
    if (solveIP) {
        if (fullyImplicit_IP()) {
            returnFlag = 2;
        }
    } else {
        if (fullyImplicit()) {
            returnFlag = 2;
        }
    }
}
```

从理论角度看，`solve()` 干的就是：

1. 更新当前时间步的脚本驱动与边界条件
2. 选择求解路径
3. 结束后再更新速度、加速度和历史位置

在时间步结束时，状态积分更新也和 lecture13 的物理量一一对应：

```cpp
// src/TimeStepper/Optimizer.cpp:573-591
dx_Elastic = result.V - xTilta;
velocity = ...
acceleration = ...
result.V_prev = result.V;
computeXTilta();
```

这说明 `Optimizer` 不是只解“一个静态最优化问题”，而是在每次时间步结束后立刻把结果重新写回动力学状态，为下一步构造新的 $\hat x$。

### 2.6 `initX()`：为什么 warm start 能显著减少 Newton 次数

上一节理论上说过，IPC 通常只需少量 Newton 迭代，一个关键原因就是 warm start。这个 warm start 在代码里由 `initX()` 负责。

它支持多个初始化策略：

```cpp
// src/TimeStepper/Optimizer.cpp:930-1115
case 0: // last timestep config
case 1: // explicit Euler
case 2: // xHat
case 3: // Symplectic Euler
case 4: // uniformly accelerated motion approximation
case 5: // Jacobi
```

其中和论文直觉最接近的是 `case 2`：

```cpp
// src/TimeStepper/Optimizer.cpp:955-969
case 2: // xHat
    ...
    searchDir.segment<dim>(vI * dim)
        = dt * velocity.segment<dim>(vI * dim) + gravityDtSq;
```

这等价于先把当前位置沿预测位移推进到 $\hat x$ 附近，再让 barrier Newton 从那里开始修正。

更重要的是，`initX()` 在真正接受这个 warm start 之前，还会先做一次几何可行性过滤：

```cpp
// src/TimeStepper/Optimizer.cpp:1118-1229
energyTerms[0]->filterStepSize(result, searchDir, stepSize);
...
if (solveIP) {
    // always use full CCD for warm start
    ...
}
stepForward(V0, result, stepSize);
...
while (isIntersected(result, sh, V0, animConfig)) {
    stepSize /= 2.0;
    stepForward(V0, result, stepSize);
}
```

所以 warm start 不是“盲目先走一步”，而是：

> 先按物理预测给出一个好初值，再用可行性过滤把它裁回 admissible set。

### 2.7 `fullyImplicit_IP()`：时间步内部的同伦外循环

这是真正对应 lecture13 “第二层循环”的函数。开头就把当前时间步要用的同伦变量重新初始化：

```cpp
// src/TimeStepper/Optimizer.cpp:1531-1548
initX(animConfig.warmStart, activeSet_next);

fricDHat = solveFric ? fricDHat0 : -1.0;
dHat = dHatEps * dHatEps;
if (!animConfig.useAbsParameters) {
    dHat *= bboxDiagSize2;
}
computeConstraintSets(result);

kappa = 0.0;
...
if (kappa == 0.0) {
    suggestKappa(kappa);
}
```

这段和理论的对应关系很直接：

- `initX(...)`：给 Newton 一个靠近解的初值
- `dHat = ...`：从当前时间步的 barrier 几何阈值开始
- `computeConstraintSets(result)`：构造 $\hat C(x)$
- `kappa = ...`：初始化 barrier 刚度

如果启用了 `ADAPTIVE_KAPPA`，还会进一步调用

```cpp
initKappa(kappa);
```

利用当前 elastic gradient 和 contact gradient 的平衡关系估一个更合适的最小刚度。

然后进入真正的外层循环：

```cpp
// src/TimeStepper/Optimizer.cpp:1614-1788
while (true) {
    initSubProb_IP();
    solveSub_IP(kappa, activeSet_next, MMActiveSet_next);
    ...
    if (!updateDHat && !updateFricDHat) {
        break;
    }

    if constexpr (HOMOTOPY_VAR == 1) {
        if (updateDHat) {
            dHat *= 0.5;
            if (dHat < dHatTarget) {
                dHat = dHatTarget;
            }
            computeConstraintSets(result);
        }
        if (updateFricDHat && fricDHat > 0.0) {
            fricDHat *= 0.5;
            ...
        }
    }
}
```

这正好说明：

1. `solveSub_IP(...)` 负责在固定 `(kappa, dHat, fricDHat)` 下把当前子问题解到局部收敛
2. 子问题结束后再检查是否该继续减小 `dHat` / `fricDHat`
3. 若已达到目标精度，就结束本时间步

#### 代码与论文的一个关键差异

论文 Algorithm 1 更像“固定目标 $\hat d$ 下直接做 projected Newton，并在循环内更新 $\kappa$”。当前实现则明确拆成：

- `fullyImplicit_IP()`：同伦外循环
- `solveSub_IP()`：Newton 内循环

因此 lecture13 读代码时要把 paper 的单个伪代码循环，在脑中展开成当前实现里的两层循环。

### 2.8 `solveSub_IP()`：Newton 子问题是怎样一步步跑完的

`solveSub_IP()` 就是 lecture13 理论里的“第三层循环”。把它按公式顺序拆开看最清楚。

#### 第一步：建立当前约束编号与统计信息

```cpp
// src/TimeStepper/Optimizer.cpp:1848-1858
buildConstraintStartIndsWithMM(activeSet, MMActiveSet, constraintStartInds);
...
if (n_collPairs_total_max < constraintStartInds.back()) {
    n_collPairs_total_max = constraintStartInds.back();
}
```

这里不是在算新物理量，而是在给所有 active constraints 分配线性索引区间，好让后续能量、梯度、Hessian 装配能够把不同碰撞对象的贡献累加到同一条全局向量/矩阵里。

#### 第二步：计算当前梯度

```cpp
// src/TimeStepper/Optimizer.cpp:1860-1863
computeGradient(result, false, gradient, m_projectDBC);
```

这一步对应理论中的

$$
g = \nabla B_t(x).
$$

后面我们会看到，`computeGradient()` 实际上会把：

- 弹性能梯度
- 惯性项梯度
- Neumann 外力项
- barrier 梯度
- paraEE 特殊梯度
- 可能的摩擦梯度

全部装进同一个 `gradient`。

#### 第三步：检查是否已经足够接近局部极小点

代码里使用的是 projected-Newton 风格的步长判据：

```cpp
// src/TimeStepper/Optimizer.cpp:1870-1879
double gradSqNorm = gradient.squaredNorm();
double distToOpt_PN = searchDir.cwiseAbs().maxCoeff();
...
bool gradVanish = (distToOpt_PN < targetGRes);
if (!useGD && k && gradVanish
    && (animScripter.getCompletedStepSize() > 1.0 - 1.0e-3)
    && (animScripter.getCOCompletedStepSize() > 1.0 - 1.0e-3)) {
    return false;
}
```

这里的对应关系是：

- 论文 4.3 用的是
  $$
  h^{-1}\|H^{-1}\nabla B_t(x)\|_\infty < \epsilon_d
  $$
- 代码里 `searchDir` 就是上一轮已经求出的 $-H^{-1}\nabla B_t$
- `targetGRes` 在 `updateTargetGRes()` 中写成
  $$
  \texttt{targetGRes}
  =
  \sqrt{\texttt{relGL2Tol}\cdot(\text{scale}\cdot h^2)}
  $$

因此它本质上还是“Newton 步长足够小”的停止条件，只是把时间步尺度吸收到阈值里了。

#### 第四步：组装 Hessian 并解线性系统

```cpp
// src/TimeStepper/Optimizer.cpp:2325-2355
computePrecondMtr(result, false, linSysSolver, false, projectDBC);

Eigen::VectorXd minusG = -gradient;
if (useGD || !linSysSolver->factorize()) {
    linSysSolver->precondition_diag(minusG, searchDir);
} else {
    linSysSolver->solve(minusG, searchDir);
}
```

这就是 lecture13 理论里的

$$
H p = -g.
$$

变量对应关系是：

- $H$ 对应 `linSysSolver` 当前存着的系数矩阵
- $g$ 对应 `gradient`
- $p$ 对应 `searchDir`

同时，这段代码还体现了一个很务实的降级策略：

- 若矩阵可因式分解，就走真正的 Newton / projected Newton 方向
- 若矩阵数值上不够好，就退回到对角预条件的负梯度方向

也就是说，求解器并不会因为一次 Hessian 病态就直接停机，而是允许暂时退成更保守的一阶下降方向。

#### 第五步：先求几何可行步长上界

`solveSub_IP()` 在真正回退 line search 之前，会先做一次“最大可行步长”的求解：

```cpp
// src/TimeStepper/Optimizer.cpp:1887-1945
double alpha = 1.0, slackness_a = 0.9, slackness_m = 0.8;
energyTerms[0]->filterStepSize(result, searchDir, alpha);
for (int coI = 0; coI < animConfig.collisionObjects.size(); ++coI) {
    animConfig.collisionObjects[coI]->largestFeasibleStepSize(..., alpha);
}
...
animConfig.meshCollisionObjects[coI]->largestFeasibleStepSize_exact(..., alpha);
...
SelfCollisionHandler<dim>::largestFeasibleStepSize_exact(..., alpha);
```

这里把 lecture10 里分开讲过的三件事真正并在了一起：

1. **单元可逆性过滤**
   先让材料模型自己把可能翻转的步长裁小

2. **解析/数值 CCD 上界**
   对 mesh-mesh 和 self-collision 沿 `searchDir` 求一个安全步长

3. **slackness**
   不是走到几何临界点，而是留一点安全余量

若启用了 `CFL_FOR_CCD`，还会额外加入 CFL 风格上界：

```cpp
// src/TimeStepper/Optimizer.cpp:1948-2028
double alpha_CFL = std::sqrt(dHat) / (pMag.maxCoeff() * 2.0);
...
alpha = std::min(alpha, alpha_CFL);
```

这正对应 paper 4.6 里的“先用一个便宜的保守界过滤掉不必要的 CCD，再对真正需要的 pair 做 CCD”。

#### 第六步：在可行区间里做回退 line search

拿到可行上界 `alpha` 后，`solveSub_IP()` 并不直接接受，而是继续调用

```cpp
lineSearch(alpha);
```

理论上这一句对应的是：

$$
x^{+}=x+\alpha p,
\qquad
\alpha \le \alpha_{\max}^{\mathrm{feasible}},
\qquad
B_t(x^{+}) \le B_t(x).
$$

注意这里的分工非常清晰：

- `largestFeasibleStepSize...` 负责“别穿过去”
- `lineSearch(...)` 负责“别让能量升高”

#### 第七步：接受步长后做后处理

每次 line search 之后，`solveSub_IP()` 还会调用

```cpp
postLineSearch(alpha);
```

若启用了 `ADAPTIVE_KAPPA`，这里会检查那些极近约束的距离是否进一步变小，如果是，就把 `kappa` 放大：

```cpp
// src/TimeStepper/Optimizer.cpp:2365-2395
if (updateKappa) {
    kappa *= 2.0;
    upperBoundKappa(kappa);
}
```

这说明 barrier 刚度并不总是只在时间步开头决定一次，而可以在子问题求解过程中根据“近接触是否真的在往危险方向靠拢”来增大。

### 2.9 `lineSearch()`：论文伪代码里的回退逻辑在代码里怎样落地

`lineSearch()` 的逻辑比 paper 伪代码更具体，因为它必须同时处理：

- 单元翻转
- mesh 交叉
- 约束集更新
- 能量重算
- Armijo 式回退

核心骨架如下：

```cpp
// src/TimeStepper/Optimizer.cpp:2677-2803
if (!solveIP) {
    initStepSize(result, stepSize);
} else {
    computeEnergyVal(result, false, lastEnergyVal);
}

stepForward(resultV0, result, stepSize);
...
while (!result.checkInversion(true)) {
    stepSize /= 2.0;
    stepForward(resultV0, result, stepSize);
}
...
while (isIntersected(result, sh, resultV0, animConfig)) {
    stepSize /= 2.0;
    stepForward(resultV0, result, stepSize);
}

computeConstraintSets(result, rehash);
computeEnergyVal(result, 2, testingE);

while ((testingE > lastEnergyVal + stepSize * c1m) &&
       (stepSize > lowerBound)) {
    stepSize /= 2.0;
    stepForward(resultV0, result, stepSize);
    computeConstraintSets(result);
    computeEnergyVal(result, 2, testingE);
}
```

这段代码体现了三个 lecture13 很值得记住的实现细节。

#### 细节一：可行性回退发生在 Armijo 之前

也就是说，代码并不是先测能量，再看会不会穿透，而是：

1. 先强制裁剪到不翻转、不交叉
2. 再在这个已经可行的区间上找下降步长

这和 paper 4.4 的叙述完全一致。

#### 细节二：默认并不是严格 slope-aware Armijo

代码里

```cpp
double c1m = 0.0;
if (armijoParam > 0.0) {
    c1m = armijoParam * searchDir.dot(gradient);
}
```

而 `lineSearch(alpha)` 默认并没有传入正的 `armijoParam`。因此当前默认判据实际上退化成

$$
\texttt{testingE} \le \texttt{lastEnergyVal},
$$

也就是：

> 只要求单调降能，不要求标准 Armijo 斜率余量。

这也是 lecture13 必须明确点出的一个“论文与实现差异”。

#### 细节三：每次回退后都要重建约束集再算能量

因为 `testingE` 不是固定约束集上的能量，而是当前 `result` 上真实的 barrier 增量势，所以每个候选步长都必须重新：

1. `stepForward(...)`
2. `computeConstraintSets(...)`
3. `computeEnergyVal(...)`

这就是为什么 line search 在 IPC 里比普通无约束优化更贵。

### 2.10 `computeConstraintSets()`：近接触集怎样贯穿全流程

构造约束集的入口非常短：

```cpp
// src/TimeStepper/Optimizer.cpp:2449-2469
for (int coI = 0; coI < animConfig.collisionObjects.size(); ++coI) {
    animConfig.collisionObjects[coI]->computeConstraintSet(data, dHat, activeSet[coI]);
}
for (int coI = 0; coI < animConfig.meshCollisionObjects.size(); ++coI) {
    animConfig.meshCollisionObjects[coI]->computeConstraintSet(
        data, sh, dHat, MMActiveSet[coI],
        paraEEMMCVIDSet[coI], paraEEeIeJSet[coI],
        CFL_FOR_CCD, MMActiveSet_CCD[coI]);
}
if (animConfig.isSelfCollision) {
    SelfCollisionHandler<dim>::computeConstraintSet(
        data, sh, dHat, MMActiveSet.back(),
        paraEEMMCVIDSet.back(), paraEEeIeJSet.back(),
        CFL_FOR_CCD, MMActiveSet_CCD.back());
}
```

但它在整条流水线里起着中心作用。它的输出同时被下面几类计算复用：

1. barrier 能量评估
2. barrier 梯度装配
3. barrier Hessian 装配
4. line search 的 CCD culling
5. 统计/调试信息

也就是说，`computeConstraintSets()` 不只是“碰撞检测模块”，而是：

> 整个求解器里 barrier 相关一切量的索引基础设施。

### 2.11 `computeEnergyVal()`、`computeGradient()`、`computePrecondMtr()`：三件事其实在装配同一个目标

这一组函数是 lecture13 最核心的公式映射。

#### 2.11.1 能量装配

`computeEnergyVal()` 先装配弹性能，再加惯性项、外力项、barrier、摩擦和 damping：

```cpp
// src/TimeStepper/Optimizer.cpp:3208-3245
energyTerms[eI]->computeEnergyVal(..., dtSq * energyParams[eI], ...);
...
energyVals[vI] =
    (data.V.row(vI) - xTilta.row(vI)).squaredNorm()
    * data.massMatrix.coeff(vI, vI) / 2.0;
energyVal += energyVals.sum();
```

这正对应

$$
E(x)=h^2 \Psi(x)+\frac12 (x-\hat x)^T M(x-\hat x)-h^2 x^T f_d.
$$

变量映射是：

- $h^2 \Psi(x)$ 对应 `energyTerms[eI]->computeEnergyVal(..., dtSq * energyParams[eI], ...)`
- $\hat x$ 对应 `xTilta`
- 质量项对应 `energyVals[vI]`
- 外力项对应 `NBC.force` 那一段负号累加

然后 barrier 能量继续加进来：

```cpp
// src/TimeStepper/Optimizer.cpp:3257-3358
evaluateConstraints(..., constraintVals);
compute_b(constraintVals[cI], dHat, bVals[cI]);
...
energyVal += kappa * bVals.sum();
```

所以从全局看，代码真正实现的是

$$
\boxed{
B_t(x)
=
E(x)
+
\kappa \sum_k b_k(x)
+
\text{(optional friction)}
+
\text{(optional damping / DBC penalty)}.
}
$$

其中这里的简写

$$
b_k(x)=b\big(d_k(x), \hat d\big)
$$

表示第 $k$ 个 primitive pair 的 barrier 项。

其中 paraEE 特殊项也在这一层被单独补上：

```cpp
animConfig.meshCollisionObjects[coI]->augmentParaEEEnergy(...);
SelfCollisionHandler<dim>::evaluateConstraints(data, paraEEMMCVIDSet.back(), constraintVals);
...
bVals[cI] *= e;
```

这正对应 lecture12 讲过的“近平行 edge-edge barrier 不是普通 barrier，而是 $e(x)b(d(x),\hat d)$”。

#### 2.11.2 梯度装配

`computeGradient()` 的骨架与能量完全平行：

```cpp
// src/TimeStepper/Optimizer.cpp:3419-3451
energyTerms[eI]->computeGradient(...);
...
gradient.segment<dim>(vI * dim)
    += data.massMatrix.coeff(vI, vI)
       * (data.V.row(vI) - xTilta.row(vI)).transpose();
```

对应的理论式是

$$
\nabla E(x)
=
h^2 \nabla \Psi(x)
+
M(x-\hat x)
- h^2 f_d.
$$

随后 barrier 梯度装配：

```cpp
// src/TimeStepper/Optimizer.cpp:3468-3507
evaluateConstraints(..., constraintVal);
for (...) {
    compute_g_b(constraintVal[cI], dHat, constraintVal[cI]);
}
leftMultiplyConstraintJacobianT(..., gradient, kappa);
augmentParaEEGradient(..., gradient, dHat, kappa);
```

这一步的理论结构是

$$
\nabla B_t(x)
=
\nabla E(x)
+
\kappa \sum_k b'(d_k)\,\nabla d_k
+
\text{paraEE / friction corrections}.
$$

代码中：

- `compute_g_b(...)` 负责标量导数 $b'(d_k)$
- `leftMultiplyConstraintJacobianT(...)` 负责乘上 $\nabla d_k$
- `augmentParaEEGradient(...)` 负责再加上 mollifier 的乘积法则项

#### 2.11.3 Hessian / 线性系统矩阵装配

真正的 Newton 矩阵由 `computePrecondMtr()` 组装：

```cpp
// src/TimeStepper/Optimizer.cpp:3621-3638
p_linSysSolver->setZero();
for (int eI = 0; eI < energyTerms.size(); eI++) {
    energyTerms[eI]->computeHessian(..., p_linSysSolver, true, projectDBC);
}
```

然后再把质量矩阵对角项补进去：

```cpp
// src/TimeStepper/Optimizer.cpp:3641-3668
p_linSysSolver->addCoeff(ind0, ind0, massI);
...
```

最后再把 barrier Hessian 和 paraEE Hessian 加进去：

```cpp
// src/TimeStepper/Optimizer.cpp:3676-3707
animConfig.collisionObjects[coI]->augmentIPHessian(..., dHat, kappa, ...);
animConfig.meshCollisionObjects[coI]->augmentIPHessian(..., dHat, kappa, ...);
animConfig.meshCollisionObjects[coI]->augmentParaEEHessian(..., dHat, kappa, ...);
SelfCollisionHandler<dim>::augmentIPHessian(..., dHat, kappa, ...);
SelfCollisionHandler<dim>::augmentParaEEHessian(..., dHat, kappa, ...);
```

这和 lecture9 的 Eq. (7) 在全局装配层面的对应关系是：

$$
\boxed{
H_{\mathrm{total}}
=
M
+
h^2 \nabla^2 \Psi
+
\kappa \sum_k \nabla^2\!\big(b_k\big)
+
\text{paraEE / friction / damping / DBC terms}.
}
$$

也就是说，`computeEnergyVal()`、`computeGradient()` 和 `computePrecondMtr()` 并不是三套互不相干的实现，而是在分别装配：

- 同一个标量目标
- 它的一阶导
- 它的二阶导或其安全近似

### 2.12 稀疏模式为什么会动态变化：接触会改图结构

lecture13 还有一个必须强调的工程点：接触不仅改变数值，还会改变 Hessian 的非零结构。

这件事体现在 `computePrecondMtr()` 里：

```cpp
// src/TimeStepper/Optimizer.cpp:3561-3598
if (animConfig.isSelfCollision &&
    (MMActiveSet.back().size()
     + paraEEeIeJSet.back().size()
     + MMActiveSet_lastH.back().size())) {
    std::vector<std::set<int>> vNeighbor_IP_new = data.vNeighbor;
    SelfCollisionHandler<dim>::augmentConnectivity(data, MMActiveSet.back(), vNeighbor_IP_new);
    SelfCollisionHandler<dim>::augmentConnectivity(data, paraEEMMCVIDSet.back(), paraEEeIeJSet.back(), vNeighbor_IP_new);
    ...
    if (vNeighbor_IP_new != vNeighbor_IP) {
        vNeighbor_IP = vNeighbor_IP_new;
        p_linSysSolver->set_pattern(vNeighbor_IP, data.DBCVertexIds);
        p_linSysSolver->analyze_pattern();
    }
}
```

这段代码的意义是：

- 纯弹性系统的耦合图只看网格拓扑邻接
- 一旦有 self-contact，原本拓扑上不相邻的顶点/边/面也会通过接触 Hessian 耦合起来
- 所以稀疏模式不能只在程序开始时分析一次，而要在接触图变化时重新分析

这正是 lecture13 所说“各模块间数据流动”的一个典型例子：

> 约束集更新不只影响 barrier 求值，还会反向影响线性系统的稀疏结构。

### 2.13 `fullyImplicit()`：仓库里还有一条 QP/SQP 分支

为了避免读者在代码里迷路，还需要明确另一条路径。

仓库并不只实现 paper 的 barrier Newton，它还保留了非 barrier 的约束优化路线：

```cpp
// src/TimeStepper/Optimizer.cpp:1341-1515
bool Optimizer<dim>::fullyImplicit(void)
{
    initX(...);
    computeEnergyVal(...);
    computeGradient(...);
    ...
    do {
        solve_oneStep();
        ...
        if (solveWithQP || solveWithSQP) {
            computeQPResidual(...);
            newConstraintsAdded = updateActiveSet_QP();
        } else {
            sqn_g = gradient.squaredNorm();
        }
    } while (...);
}
```

这条路径更接近：

- QP
- SQP
- 活跃集更新
- Fischer-Burmeister 残差

它不是 lecture13 的主线，但它解释了为什么 `Optimizer` 里会同时出现：

- `solveWithQP`
- `solveWithSQP`
- `solveIP`

因此，若你是顺着 paper 学代码，应该优先跟 `solveIP -> fullyImplicit_IP -> solveSub_IP` 这条链，而不是被 `fullyImplicit()` 分支带偏。

### 2.14 有限差分验证：全链路如何做自检

当前仓库给 `Optimizer` 提供了全局层面的有限差分自检函数。

梯度检查：

```cpp
// src/TimeStepper/Optimizer.cpp:3789-3827
computeConstraintSets(result);
computeEnergyVal(result, true, energyVal0);
...
perturbed.V(vI, dimI) += h;
computeConstraintSets(perturbed);
computeEnergyVal(perturbed, true, energyVal_perturbed);
gradient_finiteDiff[...] = (energyVal_perturbed - energyVal0) / h;
...
computeGradient(result, true, gradient_symbolic);
```

对应公式是

$$
\frac{\partial B_t}{\partial x_i}
\approx
\frac{B_t(x + h e_i)-B_t(x)}{h}.
$$

Hessian 检查：

```cpp
// src/TimeStepper/Optimizer.cpp:3837-3889
computeConstraintSets(result);
computeGradient(result, true, gradient0);
...
perturbed.V(vI, dimI) += h;
computeGradient(perturbed, true, gradient_perturbed);
hessian_colI = (gradient_perturbed - gradient0) / h;
...
computePrecondMtr(result, true, linSysSolver);
```

对应公式是

$$
\nabla^2 B_t(x)\,e_i
\approx
\frac{\nabla B_t(x + h e_i)-\nabla B_t(x)}{h}.
$$

这里有一个 lecture13 非常值得注意的注释：

```cpp
// computeConstraintSets(perturbed); // the transition is only C1 continuous
```

也就是说，Hessian 有限差分检查故意不在每个扰动点重建约束集，因为跨分支时整体只有 $C^1$，而不是处处 $C^2$。这正好把 lecture12 的“距离函数几乎处处可微”与 lecture13 的“全局 Hessian 检查要小心约束切换”连起来了。

---

## 三、论文精读

本节回顾论文 Section 4 全节，并把它压成适合和当前仓库对照阅读的版本。为保持 lecture13 的主线清晰，我仍按“转述 + 阅读笔记”组织。

### 3.1 Section 4.1：barrier 增广增量势

**转述**

论文先回到时间离散本身：给定时刻 $t$ 的位置和速度，隐式时间步可以写成一个增量势最小化问题。对 implicit Euler，这个势由惯性距离项、外力项和内部弹性能组成。加入接触约束后，问题就变成在 admissible trajectory 集合上最小化这个增量势。IPC 的总体策略是：不直接在复杂约束集合上做受限优化，而是在增量势上加 barrier，使问题转化为无约束优化，同时通过 CCD 保证整个迭代轨迹保持 admissible。

**阅读笔记**

- 这段给出了 lecture13 的总目标：求解器不是在“解力平衡方程”和“解碰撞约束”之间来回切，而是在最小化一个统一的 barrier 增广势。
- 论文里写的是
  $$
  E(x, x^t, v^t)=\frac12(x-\hat x)^TM(x-\hat x)-h^2x^Tf_d+h^2\Psi(x),
  $$
  这正是本讲 §0.1 和 §1.1 的起点。
- 代码里把重力主要吸收到预测位置中，把 Neumann 力单独作为能量和梯度中的负项加入；这是实现分工差异，不是理论差异。

### 3.2 Section 4.2：平滑截断 barrier 与裁剪约束集

**转述**

论文接着定义了局部支撑的平滑截断 barrier。它要求：距离为零时 barrier 发散；距离大于目标阈值 $\hat d$ 时 barrier 精确为零；在截断点处保持足够平滑，以免 Newton 法失去效率。这样就能把所有 primitive pair 的总 barrier 精确地写成一个只在近接触集上求和的形式，从而既不漏约束，又不必对远距离 pair 做无意义计算。

**阅读笔记**

- 这段是 lecture13 里“为什么 `computeConstraintSets()` 如此核心”的理论根源。
- 论文把近接触集写成
  $$
  \hat C(x)=\{k\in C: d_k(x)\le \hat d\},
  $$
  而代码里它具体化为 `activeSet`、`MMActiveSet`、`paraEEMMCVIDSet` 这些容器。
- 论文的 barrier 定义是按距离写的；当前仓库的 barrier 实际入口常直接使用平方距离。

#### 配图：Figure 3

![Figure 3：Smoothly clamped barriers](paper.extract/assets/paper/auto/images/0d826bc806075d85f1fe1a35cf6e53b77177509f64e7ff858d5a541515e61b49.jpg)

这张图直接来自 `paper.extract/document.md` 对 Figure 3 的结构化提取。左边比较不同连续阶数的 clamped barrier；右边强调，当 $\hat d$ 继续减小时，平滑截断后的 barrier 会越来越接近“零外支持、近接触急剧抬升”的理想接触势。把这张图和本讲 §0.2、§1.4 一起看，会更容易理解为什么 IPC 能同时做到：

- 远距离 pair 精确不参与
- 近距离 pair 又能提供非常强的排斥
- 且这种排斥仍然足够平滑，允许 Newton 型方法工作

### 3.3 Section 4.3：Newton-type barrier solver 与终止判据

**转述**

论文随后给出 Barrier Aware Projected Newton。核心思想是：每轮迭代先把局部弹性能 Hessian 与 barrier Hessian 投影到 PSD 锥，再装配出全局 SPD 系统，解线性方程得到搜索方向。作者强调，他们曾试过只保留 barrier Hessian 中天然 SPD 的 Gauss-Newton 部分，但实际效率不如使用完整投影 Hessian。终止判据则不是简单看梯度范数，而是看经过 Hessian 度量后的 Newton 步长，具体形式为
$$
h^{-1}\|H^{-1}\nabla B_t(x)\|_\infty < \epsilon_d.
$$

**阅读笔记**

- 这段直接对应 lecture9 和 lecture13 中 `computePrecondMtr()`、`computeSearchDir()` 的主线。
- 代码里 Newton 步长度量被写成 `searchDir.cwiseAbs().maxCoeff() < targetGRes`。它和论文判据本质一致，只是把尺度因子吸收到 `targetGRes` 的定义里了。
- 当前仓库在数值上更务实：若分解失败，会退回到对角预条件的负梯度方向；论文伪代码没有展开这个保底路径。

### 3.4 Section 4.3：barrier stiffness adaptation 与 homotopy

**转述**

论文指出，$\hat d$ 和 $\kappa$ 共同决定 barrier 的有效刚度。$\kappa$ 太小，会让 pair 距离被迫压得极小才能产生足够排斥；$\kappa$ 太大，又会让 barrier 过硬，带来不必要的病态条件数。作者因此提出自适应 stiffness 更新，并强调：对 elastodynamics 来说，直接在目标几何精度下求解通常比传统 interior-point 的多阶段 homotopy 更高效，因为前一时间步已经提供了很好的 warm start。

**阅读笔记**

- 这是 lecture13 里最需要和代码对比着看的地方。
- 论文态度更偏向“direct solve + adaptive $\kappa$”。
- 当前仓库默认编译配置更偏向“`dHat` 逐步减半 + 可选 `kappa` 自适应”，所以它比 paper 伪代码多了一层很显式的同伦外循环。

### 3.5 Section 4.4：交叉感知线搜索

**转述**

论文强调，barrier 自己是无穷大并不意味着普通线搜索自动安全。因为沿一条搜索方向，优化器完全可能先穿过交叉状态，再走到另一边某个能量更低的位置。为避免这种情况，他们先用 CCD 计算一条 conservatively feasible 的步长上界，再从这个上界出发做 backtracking line search，从而保证每次接受的步都始终保持无交叉；若材料能量本身还会防翻转，则再叠加一个 injectivity filter，最终得到始终 intersection-free 且 inversion-free 的更新轨迹。

**阅读笔记**

- 这段就是 lecture10 在第 13 讲里的全局归位：可行性过滤不只是一个局部技巧，而是 Newton 流水线的正式组成部分。
- 代码的 `solveSub_IP()` 和 `lineSearch()` 明确分成两段：先求 `alpha_feasible`，再做降能回退。
- 代码默认的回退条件更接近“单调降能”，而不是完整的 slope-aware Armijo。

### 3.6 Section 4.5：IPC 解精度的物理含义

**转述**

论文重新解释了 IPC 收敛后的物理意义。以 implicit Euler 为例，若 barrier 增量势的梯度为零，就得到离散动量平衡：
$$
M(x-\hat x) = -\nabla \Psi(x) + h^2 \sum_{k\in C}\lambda_k \nabla d_k(x),
$$
其中接触力系数由 barrier 导数给出。由于 barrier 导数非正，接触力天然满足 positivity；由于线搜索总保持 admissibility，系统始终不穿透；而 barrier 只在距离不超过 $\hat d$ 时起作用，所以又得到离散意义下的 $\hat d$-complementarity。

**阅读笔记**

- 这段说明，lecture13 里的 stopping criterion 不是单纯的数值指标，它直接控制离散动量平衡误差。
- 代码里 `targetGRes`、`fbNormTol`、`dTol` 等阈值，本质上都在控制“你愿意接受多大的动力学残差与接触误差”。
- 当前默认 `fbNormTol` 被设成无穷大，说明 Fischer-Burmeister 检查默认并不是主停止条件。

#### 配图：Figure 4

![Figure 4：Extreme stress test](paper.extract/assets/paper/auto/images/1599c712647f769bf0f0c47e01026038ca3e01db16fb138b77a4aeb454d71bf6.jpg)

Figure 4 不在讲新公式，它的作用更像“总体验收图”。前面几讲分开讨论的 barrier、PSD Hessian、CCD 线搜索、约束集更新，最后都要在这种长时间、高接触密度、反复屈曲的场景里同时成立。把它放在 4.5 附近尤其合适，因为这里论文正在强调：收敛后的 IPC 不只是数学上“解了一个优化问题”，而是在极端接触下依然维持了 admissibility、injectivity 和离散动量平衡。

### 3.7 Section 4.6：约束集更新与 CCD 加速

**转述**

论文最后指出，CCD 不应该在每次回退上都对所有 primitive pair 全量执行，否则成本过高。为此，他们用空间哈希和距离过滤先构造当前近接触集，再借鉴 CFL 条件推导一个保守步长上界，只对必要的 pair 执行 CCD。这样既保持了严格可行性，又把大量无关 pair 剪掉，显著降低整体碰撞检测成本。

**阅读笔记**

- 这段和 lecture11、lecture13 的对应关系最紧密。
- 代码里 `computeConstraintSets()`、`MMActiveSet_CCD`、`CFL_FOR_CCD` 就是这段理论的具体实现落点。
- 论文把这一层写成“acceleration”；在实际实现里，它已经不是纯优化，而是影响整条 Newton 流水线是否高效的核心部件。

### 3.8 Algorithm 1：把 paper 伪代码翻成 lecture13 语言

**转述**

Algorithm 1 的逻辑可以压缩成下面七句话：

1. 从当前时间步初值开始
2. 构造当前近接触约束集 $\hat C$
3. 评估 barrier 增量势
4. 投影 Hessian 到 PSD，解出 Newton 方向
5. 用 CCD 给出当前方向上的可行步长上界
6. 从这个上界开始回退，直到能量下降
7. 更新 $\kappa$、边界条件与等式约束，直到 Newton 步足够小

**阅读笔记**

- 当前仓库并没有把这七句话写成一个单独的 `Algorithm1()` 函数，而是拆散到了 `solve()`、`fullyImplicit_IP()`、`solveSub_IP()`、`lineSearch()` 和 `computeConstraintSets()` 里。
- lecture13 的真正任务，就是把这张被拆散的调用网重新还原成 paper 的那条主线。

#### 结构化提取补充：Algorithm 1 清稿版

下面这版不是逐字照抄，而是依据 `paper.extract/document.md` 里的 Algorithm 1 结构化表格，重新整理成便于和代码对照的伪代码：

```text
BarrierAwareProjectedNewton(x^t, epsilon_d):
  x <- x^t
  C_hat <- ComputeConstraintSet(x, d_hat)
  E_prev <- B_t(x; d_hat, C_hat)
  x_prev <- x

  repeat
    H <- SPDProject(nabla_x^2 B_t(x; d_hat, C_hat))
    p <- - H^{-1} nabla_x B_t(x; d_hat, C_hat)

    alpha <- min(1, StepSizeUpperBound(x, p, C_hat))
    repeat
      x <- x_prev + alpha p
      C_hat <- ComputeConstraintSet(x, d_hat)
      alpha <- alpha / 2
    until B_t(x; d_hat, C_hat) <= E_prev

    E_prev <- B_t(x; d_hat, C_hat)
    x_prev <- x
    update kappa, BCs, equality constraints
  until h^{-1} ||p||_inf <= epsilon_d

  return x
```

把这段伪代码与本讲 §2.5 到 §2.11 对照，你会看到 paper 的单个主循环在当前仓库里被拆成了三层：`solve()` 负责时间步，`fullyImplicit_IP()` 负责同伦外循环，`solveSub_IP()` 负责固定参数下的 Newton 子问题。

---

## 四、课后练习

1. 概念题：不用看代码，只根据本讲 §一 的理论描述，画出“一次时间步”的三层循环图，并说明每一层的输入、输出和停止条件分别是什么。

2. 推导题：从
   $$
   E(x)=\frac12(x-\hat x)^TM(x-\hat x)-h^2x^Tf_d+h^2\Psi(x)
   $$
   出发，直接求出 $\nabla E(x)$，并说明为什么它自然等于“惯性残差 + 内力残差 - 外力项”。

3. 数值题：设某一时刻的局部 Newton 子问题满足
   $$
   g=
   \begin{bmatrix}
   2\\-1
   \end{bmatrix},
   \qquad
   H=
   \begin{bmatrix}
   4&1\\
   1&3
   \end{bmatrix}.
   $$
   请手算 Newton 方向 $p=-H^{-1}g$，并说明若 CCD 给出 $\alpha_{\max}=0.5$，那么真正候选更新应写成什么形式。

4. 读码题：在仓库里分别找到下面四段逻辑，并用一句话说明它们在整条求解链中的角色：
   - `initX(...)`
   - `fullyImplicit_IP(...)`
   - `solveSub_IP(...)`
   - `lineSearch(...)`

5. 实验题：选择 `input/paperExamples/` 中一个碰撞明显的例子，在日志中记录同一个时间步里的
   - 约束数
   - `dHat`
   - `kappa`
   - Newton 迭代次数
   - line search 回退次数

   然后回答：该例子里真正的主瓶颈更像是线性系统分解、CCD，还是约束集更新？

---

## 五、术语表

| 英文 | 中文 | 首次出现 |
|---|---|---|
| incremental potential | 增量势 | §0.1 |
| predictor | 预测位置 / 预测器 | §0.1 |
| barrier-augmented potential | barrier 增广势 | §0.2 |
| culled constraint set | 裁剪后的约束集 / 近接触集 | §0.2 |
| warm start | 热启动 | §1.7 |
| Newton direction | Newton 方向 | §0.3 |
| feasible step size | 可行步长 | §1.3 |
| backtracking line search | 回退线搜索 | §1.3 |
| homotopy | 同伦 | §0.4 |
| barrier stiffness | barrier 刚度 | §1.5 |
| accuracy threshold | 几何精度阈值 | §0.2 |
| sparse factorization | 稀疏分解 | §1.6 |
| continuous collision detection (CCD) | 连续碰撞检测 | §1.3 |
| projected Newton | 投影 Newton | §3.3 |
| complementarity | 互补性 | §3.6 |

---

## 六、下节预告

这一讲我们终于把整台 IPC 求解器装起来了：从 `main.cpp` 进入时间步，到 barrier 子问题里的 Newton、CCD、同伦和状态更新，整条链已经闭合。下一讲就要回答一个新问题：

> 既然 `Optimizer` 里已经悄悄出现了 `fricDHat`、lagged 接触力和切向基，那真正的离散摩擦模型到底是什么，它为什么比无摩擦接触更难？

从第 14 讲开始，我们进入 IPC 的第三部分：变分摩擦力模型。
