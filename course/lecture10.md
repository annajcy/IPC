# Lecture 10：交叉感知线搜索——CCD 保证的安全步长

> **所属部分**：第二部分 · IPC 核心算法深度剖析
> **关键文件**：`src/Utils/CCDUtils.hpp`, `src/Utils/CCDUtils.cpp`, `src/Utils/get_feasible_steps.hpp`, `src/Utils/get_feasible_steps.cpp`, `src/TimeStepper/Optimizer.cpp`
> **论文对应**：Section 4.4 (Intersection-aware line search), Section 4.6 前半部分
> **目标**：理解为什么 Newton 方向本身还不够，为什么 IPC 必须在“能量下降”之外再额外保证“整条轨迹无穿透、无翻转”，以及 $\alpha_{\mathrm{CCD}}$、CFL 风格上界、injectivity filter、backtracking 在代码里怎样拼成一个真正可用的安全步长机制。

---

## 零、数学前置

第 9 讲已经解决了“方向”的问题：我们知道怎样从 projected Newton 线性系统中得到一个下降方向 $p$。但这还只是走完了优化中的前半句：

> 找到一个好方向。

第 10 讲要解决的是后半句：

> 沿这个方向到底能走多远？

在普通无约束优化里，这只是一个一维函数的 backtracking 问题；但在接触仿真里，它同时还是一个几何可行性问题。我们需要的不是“终点能量更小”这么简单，而是：

1. 从当前位置到新位置的整段轨迹上都不能发生穿透
2. 如果材料模型要求单元可注入（injective），那么整段轨迹上也不能翻转
3. 在满足上面两条的前提下，再去追求能量下降

因此这一节先准备四个工具：

1. 线搜索的一维化视角
2. 连续时间下的首次碰撞时间（time of impact, TOI）
3. 保守 CCD（conservative CCD）的含义
4. 三角形面积 / 四面体体积沿步长的多项式根

### 0.1 把多维更新压成一维：$x(\alpha)=x+\alpha p$

给定当前迭代点 $x$ 和下降方向 $p$，所有线搜索都在研究一条一维曲线：

$$
x(\alpha)=x+\alpha p,
\qquad
\alpha\in[0,1].
$$

于是多维目标函数就被压成一元函数

$$
\varphi(\alpha)=B_t(x+\alpha p).
$$

标准线搜索关心的是：怎样找一个 $\alpha>0$，使得 $\varphi(\alpha)$ 比 $\varphi(0)$ 小。

#### 数值例子

设

$$
\varphi(\alpha)=(\alpha-2)^2,
\qquad
\alpha\in[0,1].
$$

那么

$$
\varphi(0)=4,
\qquad
\varphi(1)=1.
$$

此时直接取 $\alpha=1$ 就能下降。

但如果我们换成

$$
\varphi(\alpha)=10(\alpha-0.1)^2+1,
$$

则

$$
\varphi(1)=9.1 > \varphi(0)=1.1.
$$

这说明即使方向是好的，单位步长也可能太大，必须沿着 $\alpha$ 回退。

### 0.2 Armijo 条件：为什么只看函数值还不够“像 Newton”

标准 Armijo（充分下降）条件写成

$$
\boxed{
\varphi(\alpha)\le \varphi(0)+c_1\alpha \varphi'(0),
\qquad
0<c_1<1.
}
$$

因为

$$
\varphi'(0)=\nabla B_t(x)^T p<0,
$$

所以右边其实比 $\varphi(0)$ 更小。这意味着：

> Armijo 不是只要求“有下降”，而是要求“下降得别太差”，至少要和当前方向的一阶模型相称。

把它改写一下会更直观。由于 $\varphi'(0)<0$，上式等价于

$$
\varphi(\alpha)\le \varphi(0)-c_1\alpha |\varphi'(0)|.
$$

也就是说，走完这一步之后，函数值不但要比原来小，还至少要小这么一截。

#### 一句人话

可以把这一段想成“下坡走路”：

- $\varphi(0)$ 是你当前站着的高度。
- $p$ 是你选的前进方向。
- $\alpha$ 是你这一步迈多大。
- $\varphi'(0)<0$ 表示你刚起步那一瞬间，这个方向确实是下坡。

于是 Armijo 条件说的其实就是：

> 你既然说这条路是下坡路，那走了 $\alpha$ 这一步以后，海拔不但要下降，而且至少要下降一点像样的量，我才接受这一步。

这里的 $c_1\alpha |\varphi'(0)|$ 可以理解成：

> 按照“刚起步时看到的坡度”，这一步本来大概应该降多少；Armijo 只要求你达到这份预测下降量的一小部分。

所以它不是“只要比原来低一点点就行”，而是“下降不能太敷衍”。如果某一步虽然让 $\varphi(\alpha)<\varphi(0)$，但只降了一丝丝，那往往说明这一步太大、局部模型已经不太可信，或者这个方向虽然起步是下降的，走远之后却没有延续这种下降趋势。

#### 数值例子

设

$$
\varphi(0)=10,
\qquad
\varphi'(0)=-8,
\qquad
c_1=10^{-4}.
$$

若取 $\alpha=0.5$，则 Armijo 右端是

$$
10 + 10^{-4}\cdot 0.5 \cdot (-8)=9.9996.
$$

因此只要

$$
\varphi(0.5)\le 9.9996
$$

就满足 Armijo。这个条件通常并不苛刻，但它会利用方向导数信息，而不只是“终点能量有没有碰巧变小”。

### 0.3 接触问题真正的难点：轨迹可行，不只是终点可行

在接触仿真中，单看终点是不够的。因为我们真正要求的是：

$$
x(\tau)\in \mathcal{A},
\qquad
\forall \tau\in[0,\alpha],
$$

其中 $\mathcal{A}$ 是可行集（admissible set），包含：

- 不穿透
- 若需要则不翻转

因此自然的可行步长定义是

$$
\boxed{
\alpha_{\mathrm{feas}}
=
\sup\{\alpha\in[0,1]\mid x(\tau)\in \mathcal{A},\ \forall \tau\in[0,\alpha]\}.
}
$$

这和普通优化里“看一眼终点 $x+\alpha p$”完全不同。哪怕终点仍然是非穿透的，轨迹中间也可能先穿过去再出来，也就是所谓 tunneling（隧穿）。

#### 一个一维类比

设两个点之间的间隙沿步长变化为

$$
g(\alpha)=0.2-0.4\alpha.
$$

那么首次接触发生在

$$
g(\alpha)=0
\iff
\alpha=0.5.
$$

所以：

- $\alpha<0.5$ 时轨迹安全
- $\alpha=0.5$ 时刚好接触
- $\alpha>0.5$ 时已经穿透

这就是“first collision time”最基本的数学原型。

### 0.4 连续碰撞检测（CCD）与首次碰撞时间

把刚才的一维间隙函数推广到真实几何之后，每个 primitive pair $k$ 都对应一个连续时间距离函数

$$
d_k(\alpha),
\qquad
\alpha\in[0,1].
$$

若存在某个 $\alpha$ 使得

$$
d_k(\alpha)=0,
$$

那么这就是该 pair 的接触时刻。于是该 pair 的首次碰撞时间定义为

$$
\tau_k
=
\inf\{\alpha\in(0,1]\mid d_k(\alpha)=0\}.
$$

对所有可能碰撞的 pair 取最小值，就得到接触可行步长上界

$$
\boxed{
\alpha_{\mathrm{CCD}}=\min_k \tau_k.
}
$$

线搜索真正能用的初始步长不会直接取到 $\alpha_{\mathrm{CCD}}$，而往往还会乘一个 slackness 系数 $\beta\in(0,1)$：

$$
\alpha_0=\beta\,\alpha_{\mathrm{CCD}}.
$$

这样做的直觉是：

> 不把步子迈到“刚好擦边”的位置，而是故意留一层几何余量，给数值误差和模型切换留缓冲带。

### 0.5 什么叫保守 CCD（conservative CCD）

如果真实 TOI 是 $\tau^\star$，而某个 CCD 算法返回的是 $\tilde{\tau}$，那么：

- 若 $\tilde{\tau}\le \tau^\star$，我们叫它保守（conservative）
- 若 $\tilde{\tau}>\tau^\star$，它就漏报了真实碰撞，是不可接受的

因此，CCD 的理想误差方向只能是：

> 宁可把安全步长报小，也不能把它报大。

这意味着假阳性（false positive）还能接受，因为它只会让线搜索更保守；但假阴性（false negative）不行，因为它会真的让轨迹穿过去。

### 0.6 单元不翻转过滤：面积 / 体积沿步长的多项式

除了接触，另一个必须持续监控的几何量是单元的有向面积 / 有向体积。

对 2D 三角形而言，有向面积沿步长是一个二次多项式：

$$
A(\alpha)=a\alpha^2+b\alpha+A_0.
$$

对 3D 四面体而言，有向体积沿步长是一个三次多项式：

$$
V(\alpha)=a\alpha^3+b\alpha^2+c\alpha+V_0.
$$

如果我们希望整个步子里都保持 injective，不只是要求

$$
A(\alpha)>0\quad \text{或}\quad V(\alpha)>0,
$$

而通常还会更保守一些，要求保留一部分裕量：

$$
A(\alpha)\ge sA_0,
\qquad
V(\alpha)\ge sV_0,
\qquad
0<s<1.
$$

于是安全步长由最小正实根给出。

#### 数值例子：2D 三角形的 slackness 根

设初始三角形顶点是

$$
x_1=(0,0),\quad x_2=(1,0),\quad x_3=(0,1),
$$

让第二个点沿

$$
p_2=(0,-1)
$$

向下移动，其余点不动。则有向面积变成

$$
A(\alpha)=1-\alpha.
$$

如果只要求不翻转，那么根是

$$
A(\alpha)=0 \iff \alpha=1.
$$

如果要求至少保留 $20\%$ 的面积，即

$$
A(\alpha)=0.2A_0=0.2,
$$

则安全上界变成

$$
1-\alpha=0.2
\iff
\alpha=0.8.
$$

这正体现了 slackness 的作用：

> 它不是等到单元完全翻过来才刹车，而是提前刹车。

### 0.7 CFL 风格上界：为什么能用最大位移估计安全步长

如果当前近接触阈值是 $\hat{d}$，我们只想保证“远离接触的 pair 不会在这一小步里突然冲进 $\hat{d}$ 邻域”，那么一个很粗但很安全的上界是：

$$
\boxed{
\alpha_{\mathrm{CFL}}
\le
\frac{\hat{d}_{\mathrm{geom}}}{2\,\max_i \|p_i\|},
}
$$

其中 $\hat{d}_{\mathrm{geom}}$ 是几何距离阈值，而不是平方距离。

这个式子的直觉非常简单：

1. 单个顶点在这一步里最多移动 $\alpha \max_i \|p_i\|$
2. 两个几何基元的相对靠近速度最多近似为两倍这个量
3. 若希望它们在一步内最多只缩短 $\hat{d}_{\mathrm{geom}}$，就得到上界

这类估计很像 CFL 条件：它不追求精确 TOI，只追求“绝不一下子冲得太远”。

### 0.8 公式速查表

1. 一维线搜索轨迹
   $$
   x(\alpha)=x+\alpha p
   $$
   对应后文 §1.1, §2.2

2. Armijo 条件
   $$
   B_t(x+\alpha p)\le B_t(x)+c_1\alpha \nabla B_t(x)^T p
   $$
   对应后文 §1.4, §2.6

3. 首次碰撞时间
   $$
   \tau_k=\inf\{\alpha>0\mid d_k(\alpha)=0\}
   $$
   对应后文 §1.3, §2.5

4. 接触安全步长
   $$
   \alpha_{\mathrm{CCD}}=\min_k \tau_k
   $$
   对应后文 §1.4, §2.3

5. 四面体体积多项式
   $$
   V(\alpha)=a\alpha^3+b\alpha^2+c\alpha+V_0
   $$
   对应后文 §1.5, §2.2

6. CFL 风格上界
   $$
   \alpha_{\mathrm{CFL}}
   \le
   \frac{\hat{d}_{\mathrm{geom}}}{2\,\max_i\|p_i\|}
   $$
   对应后文 §1.6, §2.4

---

## 一、理论讲解

这一讲的主线可以概括成一句话：

> 第 9 讲解决的是“往哪走”，第 10 讲解决的是“能走多远而不出事”。

为了把这件事讲透，我们按下面六步推进：

1. 先说明标准 backtracking 为什么不适用于接触问题
2. 再把“安全步长”定义成整条轨迹上的可行性问题
3. 然后引入 CCD，解释为什么首次碰撞时间是步长上界
4. 再把它与 Armijo 回退结合，形成 intersection-aware line search
5. 之后补上 injectivity filter，说明为什么还要防翻转
6. 最后解释 CFL 风格过滤器为什么能在不漏碰撞的前提下减少 CCD 成本

### 1.1 为什么标准线搜索在接触问题里不够

在普通无约束优化里，我们有一个下降方向 $p$，然后只需要在

$$
x(\alpha)=x+\alpha p
$$

上找一个合适的 $\alpha$，使目标函数变小即可。

但接触问题比这多了一层“几何合法性”的要求。这里的合法不是说终点看起来没问题，而是说从起点到终点的整个连续轨迹都必须位于可行集内。

这意味着：

> 终点下降，不等于轨迹合法。

例如，一个点可能在线段运动中“穿过”一张薄片，最后又停在薄片另一侧的非穿透位置。若只检查终点，这一步似乎没问题；但从连续时间的角度看，它已经发生了不可接受的穿透。

因此，接触仿真里线搜索的职责比普通优化更多：

1. 它要保证目标函数下降
2. 它要保证轨迹始终可行

两者缺一不可。

### 1.2 把“可行”写成时间区间条件

设当前迭代点为 $x$，搜索方向为 $p$。我们真正需要的是：

$$
x(\tau)=x+\tau p \in \mathcal{A},
\qquad
\forall \tau\in[0,\alpha].
$$

这里的可行集 $\mathcal{A}$ 至少包含两类条件：

1. 接触条件：所有潜在接触基元对在整个轨迹中都不应交叉
2. 注入条件：若材料模型要求元素可注入，则所有单元在整个轨迹中都不应翻转

于是安全步长不再是“某个经验比例”，而是由这些条件共同定义出来的最大前缀区间。

如果把首次违反接触条件的时间记为 $\alpha_{\mathrm{contact}}$，首次违反注入条件的时间记为 $\alpha_{\mathrm{inv}}$，那么真正允许的起始步长上界就是

$$
\boxed{
\alpha_{\mathrm{safe}}
=
\min(1,\alpha_{\mathrm{contact}},\alpha_{\mathrm{inv}}).
}
$$

这一式子是第 10 讲最核心的结构：它说明“安全步长”并不是某一个模块单独给出来的，而是几个几何机制共同取最小值。

### 1.3 接触安全步长：首次碰撞时间为什么是天然上界

对任意一个 primitive pair $k$，我们都可以把它的连续时间距离写成

$$
d_k(\alpha),
\qquad
\alpha\in[0,1].
$$

当

$$
d_k(\alpha)=0
$$

第一次发生时，就说明这对几何基元首次接触。于是

$$
\tau_k
=
\inf\{\alpha\in(0,1]\mid d_k(\alpha)=0\}
$$

就是这对基元的首次碰撞时间。

如果我们允许一步中发生任何一次穿透，那整套 barrier 理论就被破坏了；所以对所有 pair 来说，线搜索都必须满足

$$
\alpha < \tau_k,\qquad \forall k.
$$

因此全局接触安全上界自然就是

$$
\boxed{
\alpha_{\mathrm{contact}}
=
\min_k \tau_k.
}
$$

这一步没有任何优化技巧，它只是几何逻辑的直接结论：只要有一对基元先撞上了，整个步子就必须在它之前停下。

### 1.4 交叉感知线搜索：先保可行，再谈降能

现在就能把 IPC 的 intersection-aware line search 说清楚了。它不是把 Armijo 条件改写得多么花哨，而是把步骤顺序改了：

1. 先根据连续碰撞检测求出一个安全上界 $\alpha_{\mathrm{safe}}$
2. 从这个安全上界开始，而不是从 $1$ 开始
3. 再在这个安全区间里做 backtracking，直到满足能量下降条件

用公式写，就是：

$$
\alpha_0 \le \alpha_{\mathrm{safe}},
$$

然后在

$$
\alpha_0,\ \alpha_0/2,\ \alpha_0/4,\ \dots
$$

这条序列上测试

$$
B_t(x+\alpha p)
$$

是否足够小。

这和标准线搜索最大的区别是：

> 标准线搜索把“可行性”隐含地交给目标函数处理；而 IPC 先用 CCD 显式切出可行区间，再在其中做能量回退。

由于 barrier 只保证“非法终点会有巨大代价”，却不保证“非法中间轨迹一定会被终点能量检查发现”，所以这一步显式可行性过滤是必需的。

### 1.5 为什么还要加 injectivity filter

如果材料势能自身允许元素翻转，那么只做接触 CCD 仍然不够。因为：

- 物体可能没有穿透别的物体
- 但它自己的某个四面体已经变成负体积

这同样会让物理模型和数值求解一起崩掉。

因此 IPC 在线搜索里还需要第二个几何过滤器：单元注入过滤（injectivity filter）。

对 2D 三角形和 3D 四面体而言，有向面积 / 有向体积沿着步长是多项式，因此可以直接通过求最小正实根，得到首次翻转时间。

如果记这个时间为 $\alpha_{\mathrm{inv}}$，那么只要

$$
\alpha < \alpha_{\mathrm{inv}},
$$

就保证这一步中不会发生翻转。

从物理角度看，接触可行性和注入可行性是两类不同的几何约束：

- 接触可行性防止物体彼此穿透
- 注入可行性防止物体自身拓扑折叠

二者都必须满足，Newton 步才真正可用。

### 1.6 保守性为什么比精确性更重要

在 CCD 里，一个很重要但经常被误解的目标是：我们首先要求保守，而不是首先要求最精确。

原因很简单。设真实首次碰撞时间为 $\tau^\star$。

- 如果算法返回 $\tilde{\tau}<\tau^\star$，那么你只是走慢了，代价是效率下降
- 如果算法返回 $\tilde{\tau}>\tau^\star$，那么你就真的走进了穿透区，代价是正确性丢失

因此，接触线搜索允许“把安全步长报小”，但不允许“把危险步长报成安全”。

这就是为什么论文强调 Tight Inclusion 这类方法的价值，也解释了为什么很多工程实现愿意接受一点假阳性，只要它不漏报。

### 1.7 CFL 风格过滤器：为什么它能省下大量 CCD

如果对所有可能的 primitive pair 每次都做完整 CCD，代价会非常高。幸运的是，很多 pair 其实离得很远，它们在当前这一小步里根本不可能冲到接触区附近。

于是可以先用一个非常便宜的上界过滤：

1. 看当前最大顶点位移量
2. 估计任意 pair 在这一步里最多能相对靠近多少
3. 如果这个靠近量连 $\hat{d}$ 量级都达不到，就没必要为远处 pair 做完整 CCD

这就是 CFL 风格过滤器的思想。它的本质不是“更精确的 TOI”，而是“更便宜的排除法”。

只要这个过滤器本身也是保守的，它就不会漏掉真正危险的 pair；它只会告诉你：

> 有一大批 pair 这一步根本不用做 CCD。

这也是为什么 IPC 能把“每步都做连续碰撞检测”这件事做得在工程上仍然可承受。

### 1.8 安全步长与能量回退的职责分工

到这里，可以把整个线搜索的职责分工说得很清楚：

1. 接触 CCD 决定“哪一段区间是安全的”
2. injectivity filter 决定“哪一段区间是不翻转的”
3. backtracking 决定“在这段合法区间里，哪一个点有足够好的能量下降”

所以安全步长机制并不是一个单一算法，而是三层嵌套：

$$
\text{方向可用}
\Longrightarrow
\text{几何上先截断}
\Longrightarrow
\text{再做能量回退}.
$$

第 9 讲给出的 Newton 方向解决的是第一步；第 10 讲解决的是后两步。

### 1.9 为什么“先可行后下降”特别适合 IPC

IPC 的 barrier 目标有一个很强的特点：接触不只是一个软惩罚，而是整个方法保持无穿透性质的核心机制。如果线搜索允许中间轨迹跨出可行域，那么：

1. 局部 barrier 模型的前提被破坏
2. 下一步的活动集、距离、梯度、Hessian 都可能建立在非法状态之上
3. 一旦元素翻转或物体深度穿透，后续迭代很难再稳定地“拉回来”

因此，对 IPC 来说，“先切出安全步长上界，再做降能回退”不是保守过度，而是维持整个求解器逻辑闭环的必要条件。

---

## 二、代码架构与公式对应

这一讲的代码链条比第 9 讲更长，因为“安全步长”不是一个函数算完就结束，而是四个子模块串联：

1. 弹性能量先给出单元不翻转上界
2. 碰撞模块再给出接触安全上界
3. `solveSub_IP` 组合出一个初始可行步长
4. `lineSearch` 再在这个可行区间里做能量回退与 fail-safe 检查

### 2.1 系统架构总览

本讲涉及的调用链可以先压成一张文字图：

```text
Optimizer::solveSub_IP
  -> energyTerms[0]->filterStepSize(...)           // α_inv
  -> collisionObjects[*]->largestFeasibleStepSize(...)
  -> meshCollisionObjects[*]->largestFeasibleStepSize(...)
  -> SelfCollisionHandler::largestFeasibleStepSize(...)
  -> (optional) CFL-style upper bound α_CFL
  -> lineSearch(alpha)
     -> stepForward(...)
     -> checkInversion(...)
     -> isIntersected(...)
     -> computeConstraintSets(...)
     -> computeEnergyVal(...)
     -> backtracking
```

从理论角度，对应的就是

$$
\alpha_{\mathrm{safe}}
=
\min(1,\alpha_{\mathrm{inv}},\alpha_{\mathrm{contact}},\alpha_{\mathrm{CFL}}),
$$

然后在这个区间内做降能回退。

这里的模块关系也体现出一个很清晰的设计模式：

- `Energy` 负责材料自身的注入安全性
- `CollisionObject` / `MeshCO` / `SelfCollisionHandler` 负责不同接触场景的 CCD 上界
- `Optimizer` 负责把这些上界整合成一个真正用于 Newton 迭代的步长策略

### 2.2 第一道过滤：单元不翻转步长 $\alpha_{\mathrm{inv}}$

`solveSub_IP` 里最先发生的事情不是 CCD，而是弹性能量先限制步长：

```cpp
// src/TimeStepper/Optimizer.cpp:1887-1890
double alpha = 1.0, slackness_a = 0.9, slackness_m = 0.8;
energyTerms[0]->filterStepSize(result, searchDir, alpha);
```

这对应理论里的

$$
\alpha \leftarrow \min(1,\alpha_{\mathrm{inv}}).
$$

真正的实现落在 `Energy::filterStepSize(...)`：

```cpp
// src/Energy/Energy.cpp:197-212
if (needElemInvSafeGuard) {
    if constexpr (dim == 2) {
        computeInjectiveStepSize_2d(data.F, data.V, searchDir, 1.0e-6, 0.1, output.data());
    } else {
        computeInjectiveStepSize_3d(data.F, data.V, searchDir, 1.0e-6, 0.2, output.data());
    }

    double tentativeStepSize = output.minCoeff();
    if ((tentativeStepSize > 0.0) && (tentativeStepSize < stepSize)) {
        stepSize = tentativeStepSize;
    }
}
```

公式与代码变量的对应关系是：

| 数学对象 | 代码变量 | 含义 |
|---|---|---|
| $\alpha_{\mathrm{inv},e}$ | `output[ii]` | 第 `ii` 个单元的首次翻转上界 |
| $\alpha_{\mathrm{inv}}=\min_e \alpha_{\mathrm{inv},e}$ | `output.minCoeff()` | 全局不翻转步长 |
| $s$（面积/体积保留比例） | `0.1` / `0.2` | 2D / 3D slackness |

`computeInjectiveStepSize_2d/3d` 的声明在 `src/Utils/get_feasible_steps.hpp:12-38`。核心数学对象就是 §0.6 里的面积 / 体积多项式。

以 3D 为例，`computeInjectiveStepSize_3d(...)` 在 `src/Utils/get_feasible_steps.cpp:174-208` 里先把四面体边向量和位移差写成

$$
v_{01},v_{02},v_{03},\qquad p_{01},p_{02},p_{03},
$$

然后构造：

```cpp
196 double a = p03.dot(p01xp02);
197 double b = v03.dot(p01xp02) + p03.dot(v01xp02pp01xv02);
198 double c = p03.dot(v01xv02) + v03.dot(v01xp02pp01xv02);
199 double d = v03.dot(v01xv02);
201 double t = getSmallestPositiveRealCubicRoot(a, b, c, d, tol);
```

这正对应

$$
V(\alpha)=a\alpha^3+b\alpha^2+c\alpha+d.
$$

如果用 slackness 写成“保留一部分初始体积”，那么根方程就是

$$
V(\alpha)=sV(0).
$$

在 2D 中则退化成二次根问题；代码通过 `getSmallestPositiveRealQuadRoot(...)` 和 `getSmallestPositiveRealCubicRoot(...)` 实现这两个最小正实根求解器。

### 2.3 第二道过滤：接触安全步长 $\alpha_{\mathrm{contact}}$

在拿到单元不翻转上界后，`solveSub_IP` 继续对碰撞对象求接触安全步长：

```cpp
// src/TimeStepper/Optimizer.cpp:1889-1944
for (int coI = 0; coI < animConfig.collisionObjects.size(); ++coI) {
    animConfig.collisionObjects[coI]->largestFeasibleStepSize(
        result, searchDir, slackness_a, AHat[coI], alpha);
}
...
for (int coI = 0; coI < animConfig.meshCollisionObjects.size(); ++coI) {
    switch (animConfig.ccdMethod) {
    case ccd::CCDMethod::FLOATING_POINT_ROOT_FINDER:
        animConfig.meshCollisionObjects[coI]->largestFeasibleStepSize(
            result, sh, searchDir, slackness_m, MMActiveSet_CCD[coI], alpha);
        break;
    case ccd::CCDMethod::TIGHT_INCLUSION:
        ...
    default:
        animConfig.meshCollisionObjects[coI]->largestFeasibleStepSize_exact(
            result, sh, searchDir, animConfig.ccdMethod, MMActiveSet_CCD[coI], alpha);
        break;
    }
}
```

这里有两个不同的 slackness：

- `slackness_a = 0.9`：作用于解析碰撞对象（例如 half-space）
- `slackness_m = 0.8`：作用于 mesh-mesh / self-collision

这对应理论上的缓冲步长

$$
\alpha_0=\beta\,\alpha_{\mathrm{CCD}},
\qquad
\beta<1.
$$

只不过代码并不是“先算真实 TOI 再统一乘 $\beta$”，而是把 slackness 直接塞进每个 CCD 子程序的最小分离阈值里。

#### `MMActiveSet_CCD` 是什么

这里出现了一个容易混淆但很关键的集合：`MMActiveSet_CCD`。

它不是第 9 讲里的 barrier 活动集 `MMActiveSet`，而是给线搜索专门准备的 CCD candidate set。它在 `computeConstraintSets(...)` 中被同时构建：

```cpp
// src/TimeStepper/Optimizer.cpp:2465-2468
animConfig.meshCollisionObjects[coI]->computeConstraintSet(
    data, sh, dHat,
    MMActiveSet[coI], paraEEMMCVIDSet[coI], paraEEeIeJSet[coI],
    CFL_FOR_CCD, MMActiveSet_CCD[coI]);
SelfCollisionHandler<dim>::computeConstraintSet(
    data, sh, dHat,
    MMActiveSet.back(), paraEEMMCVIDSet.back(), paraEEeIeJSet.back(),
    CFL_FOR_CCD, MMActiveSet_CCD.back());
```

也就是说：

- `MMActiveSet` 给 barrier 势能、梯度、Hessian 用
- `MMActiveSet_CCD` 给线搜索步长过滤用

这一分离的好处是：你不必对所有可能远处 pair 都做 CCD，只需对当前近接触候选做更精细的连续时间筛查。

#### 常见疑问：既然只有距离小于 $\hat d$ 的 pair 才进约束集，为什么还要再做 CCD 过滤

这里最容易混淆的是：当前在不在 $\hat C(x)$，和 这一整步里会不会变危险，是两件不同的事。

`MMActiveSet` 或论文里的 $\hat C(x)$ 回答的是：

> 在当前位置 $x$ 上，哪些 pair 需要进入 barrier 能量、梯度、Hessian 的装配？

因为当 $d_k(x)>\hat d$ 时，barrier 本来就是零，所以这些 pair 不需要参与当前目标函数。

但线搜索里的 CCD 回答的是另一件事：

> 从当前位置 $x$ 沿搜索方向走到 $x+\alpha p$ 的整条轨迹里，哪些 pair 可能在中途变得危险，甚至穿透？

举个最直观的例子：

- 设 $\hat d = 0.01$
- 某对原语当前距离是 $0.05$
- 所以它**现在不在** $\hat C(x)$ 里
- 但如果这一步很大，它完全可能在中途经历

$$
0.05 \to 0.03 \to 0.015 \to 0.005,
$$

甚至继续撞上

也就是说，不在 $\hat C(x)$ 只能说明“现在不够近”，并不能说明“这一步一定安全”。

因此代码才会把两套集合分开：

- `MMActiveSet` / $\hat C(x)$：服务于 barrier 装配，是**当前位置的近接触集**
- `MMActiveSet_CCD` 与后续 CFL / CCD filter：服务于 line search 安全性，是**本步的潜在危险集**

这就是为什么还需要过滤。不是重复劳动，而是在回答两个不同问题：一个是“当前谁该进能量”，另一个是“这一整步谁可能出事”。

#### 再补一句：CCD 底层是不是一个 pair 一个 pair 做

是的，从最底层几何判定看，CCD 本质上就是 per-pair 的。也就是说，真正被问的问题通常都是：

- 这一对 point-triangle 会不会在这一步里相撞？
- 这一对 edge-edge 会不会在这一步里相撞？

每个 pair 都会给出自己的可行步长上界，或者首次碰撞时间（TOI）估计。最后全局线搜索能接受的步长，必须满足所有这些 pair 的限制，因此本质上是取

$$
\alpha_{\mathrm{safe}}=\min_k \alpha_k.
$$

但系统层面并不是对所有 pair 暴力逐个做 CCD。正确的理解是：

1. 先用空间哈希、距离筛选、`MMActiveSet_CCD` 把 candidate pairs 缩小。
2. 再对保留下来的这些 pair 逐个做真正的 CCD 判定。
3. 最后取其中最严格的步长约束。

所以可以把 CCD 理解成：

> 几何检测是 per-pair 的；算法流程不是 all-pairs 暴力枚举的。

### 2.4 CFL 风格加速：$\alpha_{\mathrm{CFL}}$

在完成一轮“部分 CCD”之后，代码还会再算一个非常便宜的全局上界：

```cpp
// src/TimeStepper/Optimizer.cpp:1948-2026
Eigen::VectorXd pMag(result.SVI.size());
for (int i = 0; i < pMag.size(); ++i) {
    pMag[i] = searchDir.segment<dim>(result.SVI[i] * dim).norm();
}
double alpha_CFL = std::sqrt(dHat) / (pMag.maxCoeff() * 2.0);
```

这正对应 §0.7 的估计：

$$
\alpha_{\mathrm{CFL}}
=
\frac{\sqrt{dHat}}{2\max_i \|p_i\|}.
$$

注意代码里 `dHat` 存的是**平方距离阈值**，所以这里要先开方，变成真正的几何距离阈值。

当前仓库在 `src/Utils/Types.hpp:28-34` 中默认配置：

```cpp
#define USE_SH_LFSS
#define CFL_FOR_CCD 2
```

`CFL_FOR_CCD == 2` 对应一种混合策略：

1. 先对 `MMActiveSet_CCD` 做部分 CCD
2. 算出 `alpha_CFL`
3. 若部分 CCD 给出的步长过大，则退回一次 full CCD
4. 否则直接取 `min(alpha, alpha_CFL)`

这段逻辑在 `1961-2026` 行，核心判断是：

```cpp
if ((!k && alpha > alpha_CFL) || alpha > 2.0 * alpha_CFL) {
    // full CCD
    ...
} else {
    alpha = std::min(alpha, alpha_CFL);
}
```

因此，代码实现并不是“只用 CFL bound”或“只用 full CCD”，而是：

> 用 CFL 上界判断当前 partial CCD 是否已经足够可信；不够时再花钱做 full CCD。

这是一个非常典型的工程折中。

### 2.5 Mesh / Self-collision 的 CCD 上界是怎样算出来的

先看 mesh-collision object 的 FPRP 路径，`src/CollisionObject/MeshCO.cpp:613-732`：

```cpp
613 computePointTriD(..., d_sqrt);
615 d_sqrt = std::sqrt(d_sqrt);
617 largestAlphasAS[cI] = 1.0;
618 if (CTCD::vertexFaceCTCD(
    ...,
    CCDDistRatio * d_sqrt,
    largestAlphasAS[cI])) {
    ...
    largestAlphasAS[cI] *= slackness;
}
...
732 stepSize = std::min(stepSize, largestAlphasAS.minCoeff());
```

这段代码直接对应下面这个理论模板：

1. 先计算当前 pair 的距离 $d_k$
2. 给定一个最小允许分离
   $$
   \eta_k=(1-\text{slackness})\,d_k
   $$
3. 用连续时间 CCD 求出“首次逼近到 $\eta_k$”的最大步长
4. 对所有 pair 取最小值

公式到变量的映射是：

| 数学对象 | 代码变量 | 含义 |
|---|---|---|
| $d_k$ | `d_sqrt` | 当前 pair 的几何距离 |
| $\eta_k$ | `CCDDistRatio * d_sqrt` | 缓冲后的最小允许分离 |
| $\alpha_k$ | `largestAlphasAS[cI]` | 该 pair 的安全步长 |
| $\alpha_{\mathrm{contact}}$ | `largestAlphasAS.minCoeff()` | 全局接触上界 |

这里的 `CCDDistRatio = 1 - slackness`，所以如果 `slackness = 0.8`，那么 CCD 不是等到距离变成 0 才停，而是等到距离降到当前距离的 $20\%$ 左右就先停下来。

同样的结构在 self-collision 中也出现，见 `src/CollisionObject/SelfCollisionHandler.cpp:564-681`。区别只在于：

- self-collision 需要同时考虑 PT 和 EE 的全动-全动情形
- 还需要排除共享顶点、低维共维、全 Dirichlet 等不可能产生有效碰撞的 pair

#### 一个非常重要的细节：代码不是直接求“真实 TOI = 0 距离”

在 FPRP / CTCD 路径里，代码优先求的是“达到缓冲分离 $\eta_k$”的时间，而不是“真正接触 0 距离”的时间。只有当返回值极小，才会再以 `0.0` 阈值重试一次，然后再乘一次 `slackness`。

这说明当前实现有意识地把“理论上的首次接触时间”替换成了“更保守的缓冲到达时间”，目的是数值稳健，而不是纯几何精确。

### 2.6 `lineSearch`：在安全区间里做降能回退

上一步只是把 `alpha` 压到了一个几何安全上界。真正的能量回退在 `Optimizer::lineSearch(...)` 中进行，代码位于 `src/TimeStepper/Optimizer.cpp:2663-2816`。

先看主骨架：

```cpp
2682 computeEnergyVal(result, false, lastEnergyVal);
2712 stepForward(resultV0, result, stepSize);
2714 while (!result.checkInversion(true)) {
    stepSize /= 2.0;
    stepForward(resultV0, result, stepSize);
}
2724 while (isIntersected(result, sh, resultV0, animConfig)) {
    stepSize /= 2.0;
    stepForward(resultV0, result, stepSize);
}
2747 computeEnergyVal(result, 2, testingE);
2766 while ((testingE > lastEnergyVal + stepSize * c1m) &&
            (stepSize > lowerBound)) {
    stepSize /= 2.0;
    stepForward(resultV0, result, stepSize);
    ...
    computeEnergyVal(result, 2, testingE);
}
```

这段逻辑的数学流程是：

1. 先从 `solveSub_IP` 传进来的 `stepSize` 出发，它已经满足
   $$
   \alpha \le \alpha_{\mathrm{safe}}
   $$
2. 真正试走一步
   $$
   x \leftarrow x + \alpha p
   $$
3. 若仍出现翻转或相交，继续二分回退
4. 在确认几何上安全后，检查能量是否下降
5. 若能量还不够低，再继续二分

因此，`lineSearch` 并不是“只做 Armijo”，而是：

> 先做几何 fail-safe，再做能量回退。

#### 一个代码与论文的关键差异

论文 4.4 讲的是从可行步长上界出发做 Armijo backtracking。这个方向没错，但当前代码有一个很重要的实现差异：

```cpp
// src/TimeStepper/Optimizer.hpp:256
virtual bool lineSearch(double& stepSize,
    double armijoParam = 0.0,
    double lowerBound = 0.0);
```

而所有调用点都是：

```cpp
lineSearch(alpha);
```

因此 `armijoParam` 默认是 `0.0`，进而

```cpp
2689 double c1m = 0.0;
2690 if (armijoParam > 0.0) {
2691     c1m = armijoParam * searchDir.dot(gradient);
}
```

这意味着当前代码实际检查的是

$$
B_t(x+\alpha p)\le B_t(x),
$$

也就是**单调降能**，而不是标准的 slope-aware Armijo：

$$
B_t(x+\alpha p)\le B_t(x)+c_1\alpha \nabla B_t(x)^T p.
$$

这不是小差别，而是这一讲最值得记住的“论文 vs. 仓库实现”差异之一：

- 论文表述更像标准 Armijo
- 当前代码默认做的是“先保证可行，再要求终点能量不升”

### 2.7 Fail-safe 为什么要做两次

`lineSearch` 的一个很工程化的地方在于：即使外面已经算过 `alpha`，函数内部仍然再检查一次翻转和相交，而且 Armijo 回退之后如果 `stepSize` 小于进入线搜索前的 `LFStepSize`，还会再做一轮相交检查：

```cpp
// src/TimeStepper/Optimizer.cpp:2804-2815
if (stepSize < LFStepSize && solveIP) {
    while (isIntersected(result, sh, resultV0, animConfig)) {
        stepSize /= 2.0;
        stepForward(resultV0, result, stepSize);
        sh.build(result, result.avgEdgeLen / 3.0);
        needRecomputeCS = true;
    }
    if (needRecomputeCS) {
        computeConstraintSets(result, false);
    }
}
```

直觉上你可能会问：既然更小的步长理应更安全，为什么还要重查？

答案是这里防的不是理想数学，而是工程现实：

1. 候选 CCD 集合可能和真正碰撞集不完全一致
2. 数值误差会让“理论上安全”的步长在浮点下变得边缘
3. 线搜索中间会重建哈希、重算约束集，局部几何关系可能发生细微变化

所以这第二次检查不是重复劳动，而是数值求解器的保险丝。

### 2.8 `CCDUtils`：什么时候需要 bisection TOI

`src/Utils/CCDUtils.cpp` 中的 `vertexFaceToIBisection(...)` 与 `edgeEdgeToIBisection(...)` 做的事非常明确：

```cpp
// src/Utils/CCDUtils.cpp:176-197
double t0 = 0, t1 = 1;
while (abs(t1 - t0) > eps_t) {
    double t = (t0 + t1) / 2;
    ...
    colliding = ccd::vertexFaceCCD(v_t0, ..., v_t, ...);
    if (colliding) {
        t1 = t;
    } else {
        t0 = t;
    }
}
toi = t0; // conservative answer
```

它对应的数学意义是：

1. 先用一个只会回答“有没有碰撞”的 CCD 谓词，检查区间前缀 $[0,t]$
2. 对时间做二分
3. 最终返回一个仍然在安全侧的下界 `t0`

因此它返回的不是“最精确的真实 TOI”，而是：

$$
\tilde{\tau}\le \tau^\star
$$

的保守下界。

#### 一个容易忽略的调用位置差异

这两个 bisection 包装器并不在 `largestFeasibleStepSize_exact(...)` 里直接出现。`largestFeasibleStepSize_exact(...)` 更像是：

> 对 boolean CCD 结果做几何级数式步长对半削减。

而 `vertexFaceToIBisection(...)` / `edgeEdgeToIBisection(...)` 主要出现在 `computeConstraintSet(...)` 与 active-set 更新路径中，当代码需要为“只会返回碰撞与否”的 exact CCD 方法补一个 conservative TOI 时，就会走这条路径。比如：

```cpp
// src/CollisionObject/MeshCO.cpp:2906-2916
intersects = vertexFaceToIBisection(..., ccdMethod, toi);

// src/CollisionObject/MeshCO.cpp:3115-3125
intersects = edgeEdgeToIBisection(..., ccdMethod, toi);

// src/CollisionObject/SelfCollisionHandler.cpp:1989-1999
intersects = vertexFaceToIBisection(..., ccdMethod, toi);

// src/CollisionObject/SelfCollisionHandler.cpp:2090-2100
intersects = edgeEdgeToIBisection(..., ccdMethod, toi);
```

所以 lecture10 里应该把它们放在“CCD 辅助 TOI 提取工具”这个位置理解，而不是误以为它们就是所有线搜索步长的统一后端。

### 2.9 验证与实验：这一讲应该怎么检查实现

这一讲没有像第 9 讲那样自然对应的梯度 / Hessian 有限差分，因此更合适的验证方式是“步长有效性验证”。可以从三个层次做：

1. **Injectivity root 验证**
   对一个手工构造的三角形或四面体，显式写出 $A(\alpha)$ 或 $V(\alpha)$，确认 `getSmallestPositiveRealQuadRoot` / `getSmallestPositiveRealCubicRoot` 给出的根，确实对应首次触及 slackness 阈值的位置。

2. **CCD 保守性验证**
   对一组已知会发生 VF / EE 接触的轨迹，比较：
   $$
   \alpha_{\mathrm{returned}}
   \quad \text{与} \quad
   \alpha_{\mathrm{visual\ TOI}}
   $$
   应满足返回值不大于真实 TOI。

3. **线搜索回退验证**
   记录一轮 Newton 迭代中的：
   - $\alpha_{\mathrm{feasible}}$
   - 最终 $\alpha$
   - 是否触发 `safeGuard`
   - 是否触发能量回退

   若某次迭代里 $\alpha_{\mathrm{feasible}}$ 很大但最终 $\alpha$ 很小，说明此时真正限制步长的不是 CCD，而是能量模型本身。

---

## 三、论文精读

本节对应论文 Section 4.4 “Intersection-aware line search”和 Section 4.6 的前半部分。我按段落做中文转述，并在每段后补阅读笔记。

### 3.1 为什么标准线搜索不够

**转述**

论文首先指出，barrier 能量在接触时趋于无穷大，这并不自动保证数值求解器在一次迭代中不会跨越到非法区域。标准的 backtracking 或 Wolfe 线搜索只关心终点能量是否下降，因此可能接受一条“中途已经穿透，但终点能量反而更小”的步子。这样一来，求解器就会把当前迭代点直接送出可行集。

**阅读笔记**

- 这段话的真正重点是“trajectory validity”，不是“endpoint validity”。
- 它解释了为什么第 10 讲不能只讲 Armijo，而必须把 CCD 放在线搜索定义里。
- 这和第 6 讲的 trajectory accuracy 是直接呼应的：时间步内部的 Newton 更新，同样必须尊重连续时间轨迹。

### 3.2 交叉感知线搜索的基本流程

**转述**

论文随后借鉴二维参数化里用于防翻转的 line-search filter，推广出一个适用于三维网格的 intersection-aware filter。做法是：每次线搜索先用 CCD 估计一个较大的安全步长上界，再从这个上界开始做 backtracking，直到得到足够的能量下降。这样一来，CCD 负责证明每一次实际接受的更新都没有交叉，而 backtracking 负责在安全区间内找到一个足够好的降能点。

**阅读笔记**

- 这正是 lecture10 的核心结构：先可行，后降能。
- 论文把 CCD 放在 backtracking 之前，而不是把它当成 backtracking 失败后的补丁。这一点和代码整体结构是一致的。
- 代码里则进一步把这个“安全上界”分解成 injectivity filter、contact CCD、CFL 过滤和 fail-safe 四层。

### 3.3 接触过滤与翻转过滤要一起用

**转述**

论文强调，当弹性能量自身带有 barrier 型防翻转机制时，intersection-aware filter 需要和 inversion-aware filter 一起使用。两者结合之后，求解器每一次位置更新都能维持一条既无交叉、又无翻转的连续轨迹。

**阅读笔记**

- 论文这里讲得很紧凑，但代码把它拆得很开：翻转过滤先在 `Energy::filterStepSize` 中做，接触过滤再在 `largestFeasibleStepSize` 系列函数里做。
- 因此 lecture10 的代码理解必须同时覆盖 `get_feasible_steps` 和 CCD 后端，不能只盯着 `Optimizer::lineSearch`。

### 3.4 Section 4.6：为什么不用对所有 pair 每步都做 full CCD

**转述**

进入 Section 4.6 后，论文说明每次线搜索在 backtracking 之前都会先做 CCD，以保证无交叉；而每次能量、梯度、Hessian 评估又会更新当前裁剪后的近接触集合 $\hat{C}(x)$。为了减少成本，作者用空间哈希和距离过滤结构来减少需要检查的 primitive pair 数量。更进一步，由于所有不在 $\hat{C}$ 内的 pair 当前都至少离得比 $\hat{d}$ 更远，因此可以依据当前搜索方向的最大相对位移，先构造一个保守步长上界。这样就只需要对 $\hat{C}$ 内的 pair 做更昂贵的 CCD。论文报告说，这种 CCD culling 在整体上能显著减少 CCD 成本，而只带来很小的 Newton 迭代数变化。

**阅读笔记**

- 这段和代码中的 `MMActiveSet_CCD`、`USE_SH_LFSS`、`alpha_CFL` 是一一对应的。
- 论文的“距离阈值 + 最大相对位移”思想，在代码里被实现成
  $$
  \alpha_{\mathrm{CFL}}=\frac{\sqrt{dHat}}{2\max_i \|p_i\|}.
  $$
- 也就是说，仓库默认实现已经把论文 4.6 的思路进一步 concretize 成一个固定公式和一套 hybrid policy。

### 3.5 结构化提取补充：line search 的 paper 原话

`paper.extract/document.md` 对 Section 4.4 的两句主旨可以压缩成下面这条流程：

1. 先用 CCD 沿 Newton 方向保守地求一个可行步长上界。
2. 再从这个上界开始做 backtracking，直到能量下降。
3. 如果弹性能本身也是 barrier 型的，还要把 inversion-aware filter 和 intersection-aware filter 组合起来。

对应的 paper 逻辑并不是经典 Armijo 那种“只要降能就行”，而是

$$
\text{feasible first} \;\to\; \text{descent second}.
$$

这个顺序和 lecture10 的代码阅读结论完全一致：`lineSearch` 真正依赖的不是单一的函数值判据，而是一套先由 CCD / injectivity filter 划定安全区间、再在安全区间里回退降能的两阶段机制。

---

## 四、课后练习

1. 概念题：为什么标准 Armijo 线搜索即使保证
   $$
   B_t(x+\alpha p) < B_t(x)
   $$
   也仍然可能接受一条非法接触轨迹？请用“终点合法但中间穿透”的语言解释这一点。

2. 推导题：设某对 primitive 的连续时间距离满足
   $$
   d(\alpha)=0.3-0.5\alpha+0.1\alpha^2.
   $$
   请手工求出首次接触时间的最小正根，并解释为什么安全步长必须小于它。

3. 数值题：设一个三角形的有向面积沿步长满足
   $$
   A(\alpha)=1-1.5\alpha+0.5\alpha^2.
   $$
   若要求至少保留 $20\%$ 的初始面积，请解出安全步长上界。

4. 读码题：在仓库里分别找到下面三处逻辑，并写一句话解释它们的职责：
   - `Energy::filterStepSize(...)`
   - `alpha_CFL = std::sqrt(dHat) / (pMag.maxCoeff() * 2.0)`
   - `armijoParam = 0.0` 对 `lineSearch` 条件的影响

5. 实验题：选择一个明显存在自碰撞的例子，记录某一步 Newton 迭代中的
   - $\alpha_{\mathrm{feasible}}$
   - 线搜索最终 $\alpha$
   - 是否触发 `safeGuard_IP`
   - 是否触发 `stepSize < LFStepSize` 后的二次相交检查

   然后判断：这一轮真正限制步长的主要因素是接触、翻转，还是能量回退。

---

## 五、术语表

| 英文 | 中文 | 首次出现 |
|---|---|---|
| line search | 线搜索 | §0.1 |
| backtracking | 回退 / backtracking | §0.1 |
| Armijo condition | Armijo 条件 / 充分下降条件 | §0.2 |
| admissible set | 可行集 | §0.3 |
| time of impact (TOI) | 首次碰撞时间 | §0.4 |
| continuous collision detection (CCD) | 连续碰撞检测 | §0.4 |
| conservative CCD | 保守 CCD | §0.5 |
| false positive | 假阳性 | §0.5 |
| false negative | 假阴性 | §0.5 |
| injectivity | 可注入性 / injectivity | §0.6 |
| slackness | 裕量系数 / slackness | §0.6 |
| CFL-style bound | CFL 风格上界 | §0.7 |
| candidate set | 候选集合 | §2.3 |
| fail-safe | 保险回退 / fail-safe | §2.6 |
| bisection | 二分搜索 | §2.8 |

---

## 六、下节预告

这一讲我们已经把“怎么安全地迈出 Newton 步”讲清楚了：先用 injectivity filter 和 CCD 切出安全区间，再在这个区间里做降能回退。下一讲要往前再走一步：

> 这些 CCD、距离、候选对到底是怎样高效构建出来的？为什么 IPC 可以只看 point-triangle 和 edge-edge 这两类基元对，就完成整个接触求解？

到那时，`computeConstraintSets(...)`、空间哈希、PTEE 候选集和距离评估本身就会从“线搜索的前置黑盒”变成新的主角。
