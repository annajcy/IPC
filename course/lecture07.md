# Lecture 7：从约束优化到障碍方法——IPC 的核心思想

> **所属部分**：第二部分 · IPC 核心算法深度剖析
> **关键文件**：`src/Utils/BarrierFunctions.hpp`, `src/TimeStepper/Optimizer.hpp`, `src/TimeStepper/Optimizer.cpp`
> **论文对应**：Section 3.4 (Barrier Functions), Section 4.1 (Barrier-augmented incremental potential), Equation 3–5
> **目标**：理解 IPC 为什么把“带接触约束的时间步”改写成 barrier-augmented 的无约束最小化，并看懂 $d_k$、$\hat{d}$、$\kappa$、constraint set、barrier 值/梯度/Hessian 在代码里的完整落点。

---

## 零、数学前置

第 6 讲已经把几何对象讲清楚了：我们知道接触约束最终会落成很多个原语对距离条件

$$
d_k(x) > 0,\qquad k\in C.
$$

第 7 讲的问题变成了：

> 既然已经有了这些不等式约束，为什么 IPC 不直接做传统约束优化，而要绕一层 barrier？

在进入 barrier 细节之前，先把一个更大的背景说清楚：**IPC 相比之前方法到底改进了什么，它想解决什么新的问题？**

最短的概括是：

> IPC 不是只换了一个接触势能写法，而是把“隐式动力学 + 精确接触几何 + 不穿透可行域 + 优化求解”第一次真正统一到了一套可微、可实现、可稳定迭代的框架里。

如果和之前常见的方法相比，它主要推进了四件事。

#### 这一代方法之前的典型困难

很多旧方法往往只解决其中一部分问题：

1. 只检查离散时刻是否穿透，而不保证整个时间步中间不穿透
2. 用局部法向、gap function 或其他代理量近似接触几何，在余维接触、case 切换、平行边等情况下容易失稳
3. 用 penalty、投影或显式约束修修补补地处理接触，难以和隐式 Newton / FEM 时间步统一起来
4. 可能能防接触穿透，但未必能同时防止弹性单元翻转；或者能防翻转，却仍会在接触上出问题

IPC 的贡献，正是把这些原来分散的问题联合起来解决。

#### 1. 从“终态不穿透”推进到“整段轨迹都合法”

很多传统方法只关心

$$
x^t,\qquad x^{t+1}
$$

两个离散时刻是否无交，而 IPC 关心的是整条轨迹

$$
x^\tau=(1-\tau)x^t+\tau x^{t+1}
$$

在整个时间步中都要保持合法。

这就对应了我们前面一直在强调的 **intersection-free**。这里的意思不是“某个时刻看起来没穿透”，而是：

> 对所有接触原语对，都有距离约束在整个时间步上保持正值。

也就是说，

$$
d_k(x^\tau)>0,\qquad \forall \tau\in[0,1],\ \forall k.
$$

这里的 `intersection-free` 主要是接触几何层的要求：轨迹中不能发生原语对交叉。

#### 2. 从代理接触几何推进到精确原语对距离

旧方法里常见的是局部法向、gap function、体积代理约束等近似量；而 IPC 把接触对象精确压缩成：

- 点-三角形距离
- 边-边距离

再通过 PP / PE / PT / EE 退化统一处理。

这解决的是“接触几何定义不统一、不稳定、不适合余维接触”的问题。也正因为这样，IPC 的 barrier 不是抽象地对“物体间距离”加势垒，而是对具体原语对的 unsigned distance 加势垒。

#### 3. 从显式约束法推进到 barrier-augmented optimization

第 6 讲已经看到，仓库里其实保留了很多 constraint-based 的旧路线：它们把不穿透写成

$$
c_k(x)\ge 0
$$

之类的显式约束，再交给 QP / SQP 或其他约束处理机制。

IPC 论文主线改走 barrier 路线，把问题写成

$$
E(x)+\kappa\sum_k b(d_k(x)).
$$

这样做的好处是：

- 接触、惯性、弹性都进入同一个优化目标
- Newton、线搜索、Hessian 投影可以统一使用
- 不再需要在“动力学求解器”和“接触约束处理器”之间来回切换思路

所以第 7 讲要讲的 barrier，不只是一个“数学技巧”，而是把接触真正嵌进隐式时间步求解器的关键桥梁。

#### 4. 同时追求 intersection-free 和 inversion-free

这也是 IPC 很关键、但很容易被忽略的一点。本文不是只想防止接触穿透，还希望在优化迭代过程中保持单元不翻转。

这里的 **inversion-free** 指的是：

> 对所有四面体单元，都保持
> $$
> J=\det F>0.
> $$

也就是说：

- `intersection-free` 关注的是接触原语之间不要交叉
- `inversion-free` 关注的是单元本身不要塌陷或翻转

两者分别对应两类可行域：

- 接触可行域：$d_k(x)>0$
- 弹性能可行域：$\det F>0$

而 IPC 的做法不是只在理论上写出这两个条件，而是配合 barrier、弹性能定义域、线搜索和 CCD/feasible step 控制，让数值迭代真正尽量留在这两个可行域内部。

所以如果压缩成一句更工程化的话，就是：

> IPC 解决的不是单一“碰撞检测”问题，而是“在隐式大变形动力学里，如何同时保持不穿透、不翻转，并让 Newton 型优化仍然可用”的问题。

要回答这个问题，先把后面会反复出现的四个数学工具补齐：

1. 不等式约束、可行域和边界
2. 罚函数、Lagrange 乘子、障碍函数三种处理思路
3. 一个最小一维例子，说明“有限罚系数”为什么一定会残留穿透
4. 标量 barrier 复合到距离函数上时的梯度与 Hessian 链式法则

### 0.1 不等式约束、可行域与边界

考虑一个一般形式的约束优化问题：

$$
\boxed{
\min_x f(x)
\quad
\text{s.t.}
\quad
g_i(x)\ge 0,\ i=1,\dots,m.
}
$$

这里：

- $f(x)$ 是你本来就想最小化的目标
- $g_i(x)\ge 0$ 是必须满足的不等式约束

所有满足约束的点组成**可行域**（feasible set）：

$$
\Omega=\{x\mid g_i(x)\ge 0,\ i=1,\dots,m\}.
$$

如果某个点满足所有严格不等式

$$
g_i(x)>0,\qquad \forall i,
$$

那它在可行域内部（interior）。

如果某个点满足至少一个等号

$$
g_j(x)=0,
$$

那它在可行域边界（boundary）上。

这个区分对 barrier 非常关键，因为 barrier 的基本哲学就是：

> 只在可行域内部求解，并让目标函数在边界附近发散，从而“把边界变成一道无限高的墙”。

一个最简单的例子就是一维约束

$$
x\ge 0.
$$

它的可行域是半轴 $[0,+\infty)$。其中：

- $x>0$ 是内部
- $x=0$ 是边界
- $x<0$ 是不可行区域

后面你可以一直把接触约束想成它的高维版：只是这里的“$x\ge 0$”被换成了“所有原语对距离都严格为正”。

### 0.2 同一个约束，三种常见处理方法

面对

$$
\min_x f(x)\quad \text{s.t.}\quad g(x)\ge 0,
$$

最常见的三条路是罚函数法（penalty method）、Lagrange 乘子法（Lagrange multiplier method）和障碍法（barrier / interior-point method）。

#### 0.2.1 罚函数法：把违约写成额外代价

罚函数法的想法最直观：

> 违反约束就罚钱，违反得越多，罚得越重。

例如可以写成

$$
f_\rho(x)
=
f(x)+\frac{\rho}{2}\max(0,-g(x))^2,
$$

其中 $\rho>0$ 是罚系数。

这条式子的含义是：

- 如果 $g(x)\ge 0$，说明没违反约束，罚项为 $0$
- 如果 $g(x)<0$，说明穿出可行域，罚项变成正数，并且随着违反程度增大而增大

罚函数的优点是实现简单，但它有一个根本问题：

> 只要 $\rho$ 是有限的，最优解通常就允许一点点违约。

这在接触问题里就是“仍然会有一点点穿透”。

#### 0.2.2 Lagrange 乘子法：把约束力显式引进来

第一次接触这个方法时，最容易疑惑的是：

> 为什么“额外引入一个 $\lambda$ 变量”，就能把约束问题变清楚？

要理解它，最好先不要一上来就看不等式，而是先看**等式约束**。

##### 先从等式约束开始：为什么会冒出一个乘子

考虑最经典的形式

$$
\min_x f(x)
\quad
\text{s.t.}
\quad
h(x)=0.
$$

这里 $h(x)=0$ 定义了一条曲线、一个曲面，或者更一般地说，一个可行流形。你在最优点附近能做的“合法移动”，只能沿着这条流形的切向方向走，不能随便离开它。

设最优点是 $x^\star$，考虑一个很小的可行扰动 $\delta x$。因为扰动之后还要保持

$$
h(x^\star+\delta x)=0,
$$

对它做一阶线性化，就得到

$$
\nabla h(x^\star)^T \delta x = 0.
$$

这句话的意思是：

> 所有合法的小位移 $\delta x$，都必须和约束法向 $\nabla h(x^\star)$ 正交。

另一方面，如果 $x^\star$ 真的是约束最优点，那么你沿着任何合法方向都不能继续把目标函数降下去。所以也必须有

$$
\nabla f(x^\star)^T \delta x = 0
$$

对所有可行切向方向 $\delta x$ 都成立。

这就逼出一个非常关键的几何事实：

> 在约束最优点，目标函数梯度 $\nabla f(x^\star)$ 不能再有切向分量，它必须完全落在约束法向方向上。

而约束法向方向恰好由 $\nabla h(x^\star)$ 给出，因此必然存在某个标量 $\lambda$，使得

$$
\boxed{
\nabla f(x^\star)-\lambda \nabla h(x^\star)=0.
}
$$

这里的 $\lambda$ 就叫 **Lagrange 乘子**（Lagrange multiplier）。

所以你可以先把它理解成：

> 一个系数，表示“约束法向方向”要乘多大，才能正好抵消目标函数本来想继续下降的趋势。

##### 一个最小二维例子

考虑

$$
\min_{x,y}\frac{1}{2}(x^2+y^2)
\quad
\text{s.t.}
\quad
x+y-1=0.
$$

无约束时，目标函数最小点在原点 $(0,0)$，但它不满足 $x+y=1$。所以在约束下，我们只能在线

$$
x+y=1
$$

上找离原点最近的点。

这里

$$
f(x,y)=\frac{1}{2}(x^2+y^2),
\qquad
h(x,y)=x+y-1.
$$

于是

$$
\nabla f=(x,y)^T,
\qquad
\nabla h=(1,1)^T.
$$

Lagrange 条件要求

$$
(x,y)^T-\lambda(1,1)^T=0,
$$

也就是

$$
x=\lambda,\qquad y=\lambda.
$$

再结合约束

$$
x+y=1
$$

得到

$$
x=y=\frac{1}{2},
\qquad
\lambda=\frac{1}{2}.
$$

这个例子最值得记住的不是数值本身，而是图像直觉：

- 约束把你限制在一条线上
- 最优点处，等高线正好和这条线相切
- 因此目标函数梯度一定和约束法向平行

这就是 Lagrange 乘子法最核心的几何内容。

##### 从等式走到不等式：为什么会出现 KKT 条件

现在回到我们真正关心的不等式约束

$$
\min_x f(x)
\quad
\text{s.t.}
\quad
g_i(x)\ge 0.
$$

和等式约束相比，它多了一个新的现象：约束不一定“贴住”。

最优点有两种可能：

1. **约束不活跃**：$g_i(x^\star)>0$
   这说明当前点离边界还有余量，这条约束对最优点没有直接作用。

2. **约束活跃**：$g_i(x^\star)=0$
   这说明最优点正好卡在边界上。这时它在局部上就像一个等式约束，必须由一个法向反力把解顶在边界上。

所以，不等式约束的乘子法其实是在表达一个更细的物理事实：

> 只有真正贴住边界的约束，才需要反力；没贴住的约束，不应该凭空产生力。

这就得到 Lagrangian

$$
\mathcal{L}(x,\lambda)
=
f(x)-\sum_i \lambda_i g_i(x),
\qquad
\lambda_i\ge 0.
$$

这里为什么是减号，也值得解释一下。因为我们的约束写成

$$
g_i(x)\ge 0.
$$

如果某个方向让 $g_i$ 变小，说明你在往危险边界甚至不可行域走。于是对应的法向反力应该沿着

$$
\nabla g_i(x)
$$

的正方向把你推回去，写成平衡式时就自然是

$$
\nabla f(x)-\sum_i \lambda_i \nabla g_i(x)=0.
$$

在最优解上，它满足一整套 KKT 条件（Karush-Kuhn-Tucker conditions）：

$$
\boxed{
\nabla_x f(x)-\sum_i \lambda_i \nabla g_i(x)=0
}
$$

$$
\boxed{
g_i(x)\ge 0
}
$$

$$
\boxed{
\lambda_i\ge 0
}
$$

$$
\boxed{
\lambda_i g_i(x)=0
}
$$

这四条分别表示：

1. **stationarity**：目标函数梯度和约束反力达到平衡
2. **primal feasibility**：位置本身必须可行
3. **dual feasibility**：反力不能朝错误方向拉你进边界
4. **complementarity**：不接触就没有力，有力就说明贴住了

最后一条

$$
\lambda_i g_i(x)=0
$$

叫做**互补性**（complementarity）。它是整个乘子法里最关键、也最有物理味道的一条：

- 如果约束没贴住，即 $g_i(x)>0$，那 $\lambda_i$ 必须是 $0$
- 如果反力 $\lambda_i>0$，那约束必须正好贴在边界上，即 $g_i(x)=0$

这和接触力的物理直觉完全一致。

##### 一个一维不等式例子：把 KKT 真正算一遍

再看最简单的例子

$$
\min_x \frac{1}{2}(x+1)^2
\quad
\text{s.t.}
\quad
x\ge 0.
$$

把约束写成

$$
g(x)=x,
$$

则 Lagrangian 是

$$
\mathcal{L}(x,\lambda)=\frac{1}{2}(x+1)^2-\lambda x.
$$

KKT 条件变成

$$
x+1-\lambda=0,
$$

$$
x\ge 0,\qquad \lambda\ge 0,\qquad \lambda x=0.
$$

现在分情况：

1. 若 $x>0$，则由互补性知 $\lambda=0$。代回第一式得
   $$
   x=-1,
   $$
   矛盾，因为它不满足 $x>0$。

2. 所以只能有
   $$
   x=0.
   $$
   再代回第一式得
   $$
   \lambda=1.
   $$

因此最优解是

$$
\boxed{
x^\star=0,\qquad \lambda^\star=1.
}
$$

这个结果怎么理解？

- 目标函数单独看时，最想往左走到 $x=-1$
- 但约束边界在 $x=0$
- 因此边界必须提供一个大小正好为 $1$ 的反力，把系统“顶住”

这时 $\lambda^\star=1$ 不是抽象参数，而是真的在表示“约束把你往回推了多大”。

如果你从接触力角度记忆 Lagrange 乘子法，那么最自然的一句话就是：

> 乘子 $\lambda$ 就是约束反力的大小；约束梯度 $\nabla g$ 就是这股力作用的方向。

#### 0.2.3 障碍法：不让你走出可行域

障碍法的思路和罚函数法刚好相反。罚函数法是在可行域外惩罚你，障碍法是在可行域内靠近边界时阻止你。

最经典的 log barrier 写成

$$
f_\mu(x)=f(x)-\mu \log g(x),
\qquad
g(x)>0,
$$

其中 $\mu>0$。

它的性质非常重要：

- 当 $g(x)$ 远离 $0$ 时，$-\log g(x)$ 的影响不大
- 当 $g(x)\to 0^+$ 时，$-\log g(x)\to +\infty$
- 当 $g(x)\le 0$ 时，这个表达式根本没定义

所以 barrier 的本质不是“穿透了之后惩罚”，而是：

> 你只能在可行域内部走，一旦逼近边界，目标函数就变得无限大。

这也是“内点法”（interior-point method）这个名字的来源。

### 0.3 一个一维例子：为什么有限罚系数一定会残留穿透

下面用一个最小例子，把 penalty 和 barrier 的差异算到纸面上。

考虑

$$
\min_x \frac{1}{2}(x+1)^2
\quad
\text{s.t.}
\quad
x\ge 0.
$$

这个问题的无约束最优解是 $x=-1$，但它不可行。真正的约束最优解显然在边界上：

$$
x^\star=0.
$$

#### 0.3.1 用罚函数法

定义

$$
F_\rho(x)
=
\frac{1}{2}(x+1)^2+\frac{\rho}{2}\max(0,-x)^2.
$$

当 $x<0$ 时，

$$
F_\rho(x)=\frac{1}{2}(x+1)^2+\frac{\rho}{2}x^2.
$$

对它求导：

$$
F_\rho'(x)=x+1+\rho x=(1+\rho)x+1.
$$

令导数为零，得到

$$
(1+\rho)x+1=0
\quad\Longrightarrow\quad
\boxed{
x_\rho^\star=-\frac{1}{1+\rho}.
}
$$

注意这个结果永远是负的。也就是说：

$$
\forall \rho<+\infty,\qquad x_\rho^\star<0.
$$

这句话的物理意义极其重要：

> 只要罚系数是有限的，penalty 法就一定允许一点点“穿过去”。

比如取 $\rho=9$，则

$$
x_\rho^\star=-0.1.
$$

这已经是明确的约束违背了。

#### 0.3.2 用 log barrier

定义

$$
F_\mu(x)=\frac{1}{2}(x+1)^2-\mu\log x,
\qquad x>0.
$$

求导：

$$
F_\mu'(x)=x+1-\frac{\mu}{x}.
$$

令导数为零：

$$
x+1-\frac{\mu}{x}=0.
$$

两边乘以 $x$：

$$
x^2+x-\mu=0.
$$

于是可行根为

$$
\boxed{
x_\mu^\star=\frac{-1+\sqrt{1+4\mu}}{2}>0.
}
$$

例如取 $\mu=0.01$，则

$$
x_\mu^\star
=
\frac{-1+\sqrt{1.04}}{2}
\approx 0.00995>0.
$$

而且当 $\mu\to 0^+$ 时，

$$
x_\mu^\star\to 0^+.
$$

也就是说：

> barrier 解会从可行域内部逼近真实边界解，而不是从不可行域外侧“带着穿透”逼近。

这正是 IPC 想要的方向。

### 0.4 标量 barrier 复合到距离上时，梯度和 Hessian 怎么来

后面会反复遇到这样的结构：

$$
\phi(x)=b(s(x)),
$$

其中：

- $x$ 是所有顶点位置组成的高维变量
- $s(x)$ 是一个标量函数，通常是某个原语对距离或平方距离
- $b(\cdot)$ 是 barrier 这个一元函数

这是一个“标量复合标量，再依赖高维变量”的典型链式结构。

#### 0.4.1 一阶导数

对 $x$ 求梯度时，链式法则给出

$$
\boxed{
\nabla_x \phi(x)
=
b'(s(x))\,\nabla_x s(x).
}
$$

这里最容易混淆的是：

- $b'(s)$ 是对**标量自变量** $s$ 的导数
- $\nabla_x s$ 是 $s$ 对高维变量 $x$ 的梯度

所以它们不是同一种对象：

- 前者是一个标量
- 后者是一个向量

#### 0.4.2 二阶导数

再求一次导数，就得到

$$
\boxed{
\nabla_x^2 \phi(x)
=
b''(s(x))\,\nabla s(x)\nabla s(x)^T

+ b'(s(x))\,\nabla^2 s(x).
}
$$

这一步如果第一次看，会很容易觉得像“凭空跳出来”的。其实它只是把第 0.4.1 节的一阶导

$$
\nabla \phi(x)=b'(s(x))\,\nabla s(x)
$$

再求一次导数，而这正是一个**标量乘向量**的乘积求导。

为了不混淆，先临时记

$$
\alpha(x)=b'(s(x)),
\qquad
g(x)=\nabla s(x).
$$

那么一阶导就写成

$$
\nabla \phi(x)=\alpha(x)\,g(x).
$$

这里：

- $\alpha(x)$ 是一个标量函数
- $g(x)$ 是一个向量函数

因此 Hessian 就是这个向量的 Jacobian，也就是

$$
\nabla^2 \phi(x)=\nabla(\alpha g).
$$

对“标量乘向量”使用乘积法则，有

$$
\nabla(\alpha g)
=
(\nabla \alpha)\, g^T + \alpha\, \nabla g.
$$

现在分别看这两项。

第一项里，$\alpha(x)=b'(s(x))$ 仍然是复合函数，所以再用一次链式法则：

$$
\nabla \alpha(x)
=
\nabla\big(b'(s(x))\big)
=
b''(s(x))\,\nabla s(x).
$$

第二项里，

$$
g(x)=\nabla s(x),
$$

所以它的导数就是

$$
\nabla g(x)=\nabla^2 s(x).
$$

把这两条代回去，就得到

$$
\nabla^2 \phi(x)
=
\big(b''(s(x))\,\nabla s(x)\big) g(x)^T
+ b'(s(x))\,\nabla^2 s(x).
$$

再用

$$
g(x)=\nabla s(x)
$$

替换，就得到

$$
\boxed{
\nabla_x^2 \phi(x)
=
b''(s(x))\,\nabla s(x)\nabla s(x)^T
+ b'(s(x))\,\nabla^2 s(x).
}
$$

如果你更喜欢按分量看，也可以把 Hessian 的第 $(i,j)$ 个元素直接展开：

$$
\frac{\partial \phi}{\partial x_i}
=
b'(s(x))\frac{\partial s}{\partial x_i}.
$$

再对 $x_j$ 求导：

$$
\begin{aligned}
\frac{\partial^2 \phi}{\partial x_j\partial x_i}
&=
\frac{\partial}{\partial x_j}
\left(
b'(s(x))\frac{\partial s}{\partial x_i}
\right) \\
&=
\frac{\partial b'(s(x))}{\partial x_j}\frac{\partial s}{\partial x_i}
+
b'(s(x))\frac{\partial^2 s}{\partial x_j\partial x_i}.
\end{aligned}
$$

而

$$
\frac{\partial b'(s(x))}{\partial x_j}
=
b''(s(x))\frac{\partial s}{\partial x_j},
$$

所以

$$
\frac{\partial^2 \phi}{\partial x_j\partial x_i}
=
b''(s(x))
\frac{\partial s}{\partial x_j}
\frac{\partial s}{\partial x_i}
+
b'(s(x))
\frac{\partial^2 s}{\partial x_j\partial x_i}.
$$

把所有 $(i,j)$ 元素重新拼成矩阵，就正好回到上面的 Hessian 公式。

因此，这条式子本质上没有任何神秘步骤，它只是两件事叠在一起：

1. 外层一元函数 $b(\cdot)$ 的链式法则
2. 标量乘向量的乘积法则

这条式子特别值得记住，因为它后面几乎会原封不动地出现在 barrier Hessian 的实现里。

它由两部分组成：

1. $b''(s)\nabla s\nabla s^T$：一个秩一外积项，天然是半正定方向
2. $b'(s)\nabla^2 s$：由距离本身的曲率带来的项，符号不一定好看

后面看到 Newton 系统时，只要你认出这两块，就不会再觉得 barrier Hessian 是“从天上掉下来的”。

### 0.5 公式速查表

本节最重要的公式有四条：

1. 可行域定义
   $$
   \Omega=\{x\mid g_i(x)\ge 0\}
   $$
   对应后文 §1.2, §1.5

2. KKT 的互补性
   $$
   \lambda_i g_i(x)=0
   $$
   对应后文 §1.4, §1.8

3. 一维罚函数最优解
   $$
   x_\rho^\star=-\frac{1}{1+\rho}
   $$
   对应后文 §1.3

4. 复合函数的 Hessian 链式法则
   $$
   \nabla_x^2 (b\circ s)
   =
   b''(s)\nabla s\nabla s^T + b'(s)\nabla^2 s
   $$
   对应后文 §1.7, §2.8

---

## 一、理论讲解

这一讲的主线可以压缩成一句话：

> 第 5 讲已经把一个时间步写成增量势能最小化，第 6 讲已经把接触写成很多个距离不等式；第 7 讲要做的，就是把这两件事安全地拼起来。

### 1.1 本讲路线

这一节按下面四步推进：

1. 先把“带接触约束的时间步”写成一个标准约束优化问题
2. 再说明为什么罚函数法和显式乘子法在这里都不理想
3. 然后引出 barrier 方法，并解释 IPC 真正的创新不是“用了 barrier”，而是“用了局部化、可 Newton 化的 barrier”
4. 最后把 Eq. (3) 到 Eq. (5) 串成一条逻辑链，说明 $\hat{d}$ 和 $\kappa$ 分别控制什么

### 1.2 从增量势能到接触约束时间步

不考虑接触时，第 5 讲已经得到：一个隐式时间步可以写成

$$
x^{t+1}
=
\arg\min_x E(x,x^t,v^t).
$$

这里的 $E(x,x^t,v^t)$ 是增量势能（incremental potential），它把惯性、弹性和外力统一进了一个标量目标。

但一旦加入接触，问题就变了。我们不再能在所有位置上随便最小化，而必须要求整条从 $x^t$ 到 $x^{t+1}$ 的轨迹都合法。于是问题变成

$$
\boxed{
x^{t+1}
=
\arg\min_x E(x,x^t,v^t),
\qquad
x^\tau\in A.
}
$$

这就是论文里的 Eq. (2)。

第 6 讲已经解释过，集合 $A$ 的本质是：

> 所有不发生穿透的 admissible trajectories 的集合。

为了让它变成可计算的离散问题，IPC 用原语对无符号距离来代理这件事。于是“轨迹合法”最终被压缩成很多个距离约束：

$$
d_k(x)>0,\qquad k\in C,
$$

这里：

- $C$ 是所有需要监控的原语对集合
- $d_k(x)$ 是第 $k$ 个原语对的无符号距离

因此，一个离散时间步可以进一步写成

$$
\boxed{
\min_x E(x,x^t,v^t)
\quad
\text{s.t.}
\quad
d_k(x)>0,\ \forall k\in C.
}
$$

如果把所有约束统一记作某个向量函数 $\mathcal{G}(x)$，就得到论文写法

$$
\boxed{
\min_x E(x,x^t,v^t)
\quad
\text{s.t.}
\quad
\mathcal{G}(x)\ge 0.
}
$$

这就是 Eq. (4) 的精神。

### 1.3 为什么传统罚函数法不够

罚函数法的诱惑很大，因为它看起来只要做一件事：

> 把约束违背写成额外能量，然后继续做无约束最小化。

比如我们可以想象一种接触罚能：

$$
E_{\text{pen}}(x)
=
E(x)+\eta\sum_{k\in C}\psi(d_k(x)),
$$

其中 $\psi(d)$ 在 $d<0$ 时快速增长。

这个想法的问题在第 0 节的一维例子里已经算清楚了。只要罚系数 $\eta$ 是有限的，最优解一般就允许一点点约束违背。翻译回接触问题就是：

> 有限罚刚度通常意味着有限穿透。

你当然可以说，那我把 $\eta$ 调得极大不就行了？问题是这会立刻带来第二个麻烦：

> 罚刚度一大，目标函数的曲率就会极端不均匀，Hessian 会非常病态，Newton 步和线性求解都会变难。

所以 penalty 的两难是：

1. 罚得不够重，就会穿透
2. 罚得太重，数值条件数就会爆炸

这正是 IPC 不愿意走“大罚系数”路线的根本原因。

### 1.4 为什么不直接把所有乘子都显式求出来

另一条经典路线是 Lagrange 乘子法。它在理论上很干净，因为接触反力 $\lambda_k$ 恰好就是我们真正想要的物理量：

$$
\nabla E(x)-\sum_{k\in C}\lambda_k \nabla d_k(x)=0,
$$

$$
d_k(x)\ge 0,
\qquad
\lambda_k\ge 0,
\qquad
\lambda_k d_k(x)=0.
$$

这几条式子从物理上几乎是完美的：

- $\nabla E$ 是系统本身的动力学残差
- $\lambda_k \nabla d_k$ 是接触约束力
- 互补性保证“只有接触时才有接触力”

如果把第 0 节的结论搬到这里，其实可以用一句更直白的话来理解：

> 对第 $k$ 个接触对而言，$\lambda_k$ 说的是“这对原语现在到底需要多大的法向反力，才能阻止它继续往穿透方向走”。

所以从物理建模角度看，乘子法确实非常诱人。因为它不是间接地“猜一个惩罚势能”，而是直接把你最想要的接触反力写成未知量。

但也正因为如此，它求的未知量不再只有位置 $x$，而是变成了

$$
(x,\lambda_1,\lambda_2,\dots).
$$

这带来一个本质变化：

> 问题不再只是“最小化一个普通目标函数”，而是要同时解位置、反力和互补关系耦合在一起的系统。

而互补关系

$$
\lambda_k d_k(x)=0
$$

又恰好是最难处理的一块，因为它表达的是一种“二选一”逻辑：

- 要么还没接触，$d_k(x)>0$，于是 $\lambda_k=0$
- 要么正在接触，$\lambda_k>0$，于是 $d_k(x)=0$

这不是平滑的单一分支，而是带 active-set 切换的混合条件。

问题不在思想，而在规模。

在接触仿真里，可疑原语对数量非常大，甚至会随着几何复杂度接近二次增长。若给每个约束都显式引入一个乘子未知量，那么系统规模会显著膨胀，而且：

- 哪些约束当前活跃，本身还在不断切换
- 每个原语对的距离函数又是高度非线性的
- 几何 case 会在 PP、PE、PT、EE 间切换

换句话说，困难不是“多了几个变量”这么简单，而是同时多了三层耦合：

1. **位置和反力耦合**：$d_k(x)$ 取决于位置，而反力又反过来进入位置平衡式
2. **连续和离散耦合**：$x$ 是连续变量，但“哪条约束活跃”却在不断离散切换
3. **几何和优化耦合**：距离函数本身还有不同 primitive case 的退化和切换

因此显式乘子法在接触里通常会走向 primal-dual、互补问题或更复杂的约束求解框架，而不是普通的无约束 Newton 最小化。

所以 IPC 不是在说“乘子法错误”，而是在说：

> 对这样一个数量巨大、活跃集快速变化的接触系统，显式把全部乘子并入主未知量，工程代价很高。

### 1.5 barrier 的核心直觉：把反力隐藏进目标函数梯度里

这时 barrier 方法的好处就显出来了。

先看最经典的 log barrier：

$$
f_\mu(x)=f(x)-\mu\sum_i \log g_i(x).
$$

对它求梯度：

$$
\nabla f_\mu(x)
=
\nabla f(x)-\sum_i \frac{\mu}{g_i(x)}\nabla g_i(x).
$$

把它和乘子法的一阶平衡条件

$$
\nabla f(x)-\sum_i \lambda_i \nabla g_i(x)=0
$$

放在一起对比，你就会发现一个很重要的事实：

> barrier 的梯度里，已经自动长出了“像乘子一样”的系数。

对 log barrier 而言，这个系数就是

$$
\lambda_i^{\text{barrier}}
\sim
\frac{\mu}{g_i(x)}.
$$

当 $g_i(x)$ 逼近 $0^+$ 时，这个系数会迅速增大，于是系统会受到越来越强的“推回去”的力。

所以 barrier 的思路不是额外再引进一个 $\lambda_i$ 未知量，而是：

> 让反力以目标函数梯度系数的方式隐式出现。

这就是为什么它仍然能表达接触推力，但变量里只保留位置自由度。

### 1.6 IPC 的关键创新不是“用了 barrier”，而是“用了局部 barrier”

如果只说“对每个约束套一个 log barrier”，其实还不够，因为接触问题的约束数量太多了。

真正的难点是：

> 远离接触的原语对，根本不应该参与当前时间步的计算。

这就引出 IPC 的关键设计目标。一个合适的接触 barrier 至少要满足三件事：

1. 当 $d\to 0^+$ 时，它必须发散到 $+\infty$，这样才能防穿透
2. 当 $d\ge \hat{d}$ 时，它必须精确为 $0$，这样远处原语对就完全不参与
3. 在 $d=\hat{d}$ 附近，它必须足够光滑，这样 Newton 法才能稳定工作

这里的 $\hat{d}>0$ 叫做**几何精度阈值**（geometric accuracy target）或**激活半径**。它定义了一个很小的接触邻域：

- 距离大于 $\hat{d}$ 的原语对，完全没有 barrier
- 只有距离不超过 $\hat{d}$ 的原语对，才会产生 barrier 项

因此，IPC 真正想要的不是“全局 barrier”，而是

$$
\boxed{
\text{局部支撑（locally supported）的 barrier}
}
$$

这一步非常关键，因为它把原本可能极其庞大的约束集合压缩成了一个当前位置相关的小集合。

### 1.7 从 Eq. (4) 到 Eq. (5)：障碍增强的增量势能

有了前面的铺垫，Eq. (5) 就很好理解了。IPC 把约束问题

$$
\min_x E(x,x^t,v^t)
\quad
\text{s.t.}
\quad
d_k(x)>0,\ \forall k\in C
$$

改写成 barrier-augmented 的无约束问题

$$
\boxed{
B_t(x)
=
E(x,x^t,v^t)+\kappa\sum_{k\in C} b(d_k(x),\hat{d}).
}
$$

这条式子里每一项都对应一个非常明确的角色：

- $E(x,x^t,v^t)$：原本的增量势能，不管接触时系统也要最小化它
- $d_k(x)$：第 $k$ 个原语对的无符号距离
- $b(d_k,\hat{d})$：只在近接触区域激活的 barrier
- $\kappa$：barrier stiffness，也可以理解为 barrier 的整体放大系数

它的含义可以直接翻成中文：

> 在“惯性 + 弹性 + 外力”原本倾向的运动上，再叠加一层只在接近碰撞时才出现的局部排斥势能。

这个写法的最大好处是：问题重新变成了一个**无约束标量最小化**，从而可以继续走 Newton 型路线。

### 1.8 $\hat{d}$ 和 $\kappa$ 控制的是两件不同的事

读 Eq. (5) 时，最容易把 $\hat{d}$ 和 $\kappa$ 混成同一类参数，但它们其实控制的是两层完全不同的东西。

#### 1.8.1 $\hat{d}$ 决定 barrier 在多远开始工作

$\hat{d}$ 是一个几何尺度。它回答的问题是：

> 两个原语对距离多近时，我才开始把它们视为“需要接触响应”的对象？

如果 $\hat{d}$ 很大，那么 barrier 会更早介入，参与计算的原语对更多。

如果 $\hat{d}$ 很小，那么 barrier 只在非常接近接触时才激活，参与计算的原语对更少，但目标函数的非线性会更尖锐。

#### 1.8.2 $\kappa$ 决定已激活 barrier 有多硬

$\kappa$ 是一个强度系数。它回答的问题是：

> 一旦某个原语对已经进入 barrier 激活区，这个 barrier 要施加多大的排斥？

如果 $\kappa$ 太小，barrier 不够硬，距离可能会被压得很小才能产生足够大的排斥。

如果 $\kappa$ 太大，barrier 又会变得过于陡峭，使优化问题病态。

所以它们的分工可以压缩成两句口诀：

$$
\boxed{
\hat{d}\ \text{管“多远开始管”}
}
$$

$$
\boxed{
\kappa\ \text{管“开始管之后有多硬”}
}
$$

### 1.9 barrier 如何保证 positivity 与近似 complementarity

论文在 Eq. (3) 里给出的离散互补性指标是

$$
\lambda_k \max(0,d_k(x)-\epsilon)=0.
$$

这条式子想表达的是：

- 如果距离明显大于精度阈值 $\epsilon$，就不该有接触力
- 如果确实有接触力，那距离就应该已经被压缩到 $\epsilon$ 邻域里

barrier 方法和这件事的关系非常直接。对一般 barrier，接触力大小可以理解为

$$
\lambda_k=-\kappa\, b'(d_k).
$$

只要 barrier 满足

$$
b'(d)\le 0,
$$

就有

$$
\lambda_k\ge 0.
$$

这就对应了**positivity**：接触力只会推开，不会吸引。

同时，当 $d_k\ge \hat{d}$ 时，barrier 被截断为 $0$，因此接触力也自然为 $0$。这说明：

> IPC 并不是要求“精确在 $d_k=0$ 时才有力”，而是要求“只要距离还明显大于几何精度阈值，就绝不施力”。

这就是它的 $\epsilon$-complementarity 视角。

### 1.10 为什么 barrier 还不够，仍然需要轨迹级安全性

到这里容易产生一个误解：

> 既然 barrier 在 $d\to 0^+$ 时发散，是不是只要做 barrier 最小化，就自动永远不会穿透？

答案是不够。

原因在于：barrier 保证的是“目标函数在边界附近非常大”，但非线性求解器一次试探步仍然可能跨过边界。如果你允许迭代点跳进不可行域，再回来看 barrier 值，很多理论和实现前提都已经破坏了。

所以 IPC 的完整思想其实是：

1. 用 barrier 把接触并入总能量
2. 用接触感知的线搜索和 CCD 保证每一步迭代都留在可行域内部

这一讲只把第 1 步讲透。第 10 讲会专门讲第 2 步。

### 1.11 本讲结论

这一讲真正要记住的不是某一个公式，而是下面四件事：

1. 接触时间步的母问题是“增量势能最小化 + 原语对距离约束”
2. 罚函数法的问题是有限刚度意味着有限穿透，过大刚度又会严重病态
3. barrier 方法把接触反力隐式编码进目标函数梯度里，从而仍然只解位置变量
4. IPC 的关键创新是局部支撑的 barrier：只对距离不超过 $\hat{d}$ 的近邻原语对施加势能

---

## 二、代码架构与公式对应

这一节开始把上面的理论落到源码里。第 7 讲最重要的，不是某一个“神奇函数”，而是一整条装配链：

$$
\hat{C}(x)
\ \Longrightarrow\
\sum b
\ \Longrightarrow\
\sum b_s'\nabla s
\ \Longrightarrow\
\sum \left(b_s''\nabla s\nabla s^T+b_s'\nabla^2 s\right).
$$

在看代码前，先记住一个本仓库的关键记号差异：

> 论文主文通常把 $d_k(x)$ 当作“真实距离”，而仓库主路径大量用的是**平方距离**。

下面我把这两个层次明确分开：

- 理论层写 $d_k$
- 代码层写 $s_k=d_k^2$

因此代码里真正计算的常常是

$$
b(s_k,\hat{s}),
\qquad
\hat{s}=\hat{d}^2.
$$

### 2.1 系统架构总览

第 7 讲相关模块可以压缩成下面这张文字图：

```text
Types.hpp / Config
    |
    | 提供 HOMOTOPY_VAR, BARRIER_FUNC_TYPE, tuning, kappaMinMultiplier
    v
Optimizer<dim>
    |
    |-- computeConstraintSets(...)   -> 对应 §1.6: 构造 \hat{C}(x)
    |-- computeEnergyVal(...)        -> 对应 §1.7: B_t = E + kappa * sum b
    |-- computeGradient(...)         -> 对应 §0.4 / §1.7: grad B_t
    |-- computePrecondMtr(...)       -> 对应 §0.4 / §1.7: Hessian B_t
    |
    v
CollisionObject / MeshCO / SelfCollisionHandler
    |
    | 评估每个 primitive pair 的 s_k, grad s_k, Hessian s_k
    v
PP / PE / PT / EE 距离内核
```

这一讲你要把“代码里到底是谁负责什么”分清楚：

1. `Optimizer` 负责总目标 $B_t$ 的外层组织
2. `BarrierFunctions.hpp` 负责一元 barrier 函数 $b(s)$、$b'(s)$、$b''(s)$
3. 原语对距离内核负责 $s_k(x)$、$\nabla s_k(x)$、$\nabla^2 s_k(x)$
4. 碰撞对象层把所有原语对贡献装配回全局向量和矩阵

### 2.2 编译期开关与运行时参数：仓库默认到底在跑什么 barrier

先看编译期开关：

```cpp
25 #define HOMOTOPY_VAR 1 // 0: kappa, 1: dHat
26 #define BARRIER_FUNC_TYPE 2 // 0: C0 clamped log, 2: C2 clamped log
40 #define USE_DISCRETE_CMS
41 #define ADAPTIVE_KAPPA
```

这四行已经说明了当前仓库默认策略：

1. `BARRIER_FUNC_TYPE 2`
   对应使用 $C^2$ 光滑截断 barrier，也就是论文 Eq. (6) 这一支的默认实现。

2. `HOMOTOPY_VAR 1`
   对应外层同伦（homotopy）默认沿着 $\hat{d}$ 走，而不是沿着 $\kappa$ 走。

3. `ADAPTIVE_KAPPA`
   对应 barrier stiffness 不是死写常数，而是会基于当前状态自适应初始化。

再看运行时参数：

```cpp
137 std::vector<double> tuning;
138 bool useAbsParameters = false;
139 double kappaMinMultiplier = 1e11;
```

以及配置解析：

```cpp
542 else if (token == "dHat") {
543     ss >> tuning[1];
544     tuning[2] = tuning[1];
545 }
556 else if (token == "kappaMinMultiplier" || token == "minBarrierStiffnessScale") {
557     ss >> kappaMinMultiplier;
558 }
```

这说明：

- `tuning[0]` 可以直接给定 $\kappa$
- `tuning[1]` 是初始 $dHat$
- `tuning[2]` 是目标 $dHat$
- `kappaMinMultiplier` 控制自动建议的最小 barrier stiffness 量级

这里要注意一个很重要的“论文叙述 vs. 仓库实现”差异：

> 论文正文更强调直接在目标 $\hat{d}$ 上做 barrier 求解，而当前仓库默认启用了 `HOMOTOPY_VAR 1`，也就是先用较大的 $dHat$，再逐步减小到目标值。

这不是理论错误，而是实现层面的工程选择：它往往更稳，也更容易 warm start。

### 2.3 `BarrierFunctions.hpp`：这里只实现了 barrier 的“内部公式”

先看默认的 $C^2$ barrier：

```cpp
56  inline void b_C2(double d, double dHat, double& b)
57  {
58      b = -(d - dHat) * (d - dHat) * log(d / dHat);
59  }
61  inline void g_bC2(double d1, double dHat1, double& g)
62  {
69      double t2 = d1 - dHat1;
70      g = t2 * log(d1 / dHat1) * -2.0 - (t2 * t2) / d1;
71  }
73  inline void H_bC2(double d1, double dHat1, double& H)
74  {
81      double t2 = d1 - dHat1;
82      H = (log(d1 / dHat1) * -2.0 - t2 * 4.0 / d1)
83        + 1.0 / (d1 * d1) * (t2 * t2);
84  }
```

它和 §1.7 的对应关系非常直接：

- `b_C2` 对应 barrier 本体 $b(s,\hat{s})$
- `g_bC2` 对应一元导数 $b'(s)$
- `H_bC2` 对应一元二阶导数 $b''(s)$

这里必须特别强调一个容易忽略的实现细节：

> `BarrierFunctions.hpp` 本身并没有写 `if (d >= dHat) b = 0` 这一支。

也就是说，这个文件只实现了分段函数的“内侧分支”：

$$
0<d<\hat{d}.
$$

那么“外侧为零”那一支是谁实现的？

答案是下一步的 constraint culling。只有已经进入近邻集合的原语对，才会调用 `compute_b / compute_g_b / compute_H_b`。于是：

- barrier 内侧公式由 `BarrierFunctions.hpp` 提供
- barrier 外侧恒为零这件事，由 `computeConstraintSets()` 保证

这就是论文里“局部支撑”在代码中的真正落点。

### 2.4 `dHat` 与 `kappa` 在 `Optimizer` 构造时怎样落地

先看初始化代码：

```cpp
275 dHatEps = 1.0e-3;
276 if (animConfig.tuning.size() > 1) {
277     dHatEps = animConfig.tuning[1];
278 }
279 dHat = dHatEps * dHatEps;
280 if (!animConfig.useAbsParameters) {
281     dHat *= bboxDiagSize2;
282 }
284 dHatTarget = 1.0e-6;
285 if (animConfig.tuning.size() > 2) {
286     dHatTarget = animConfig.tuning[2] * animConfig.tuning[2];
287 }
288 if (!animConfig.useAbsParameters) {
289     dHatTarget *= bboxDiagSize2;
290 }
307 kappa = 0.0;
308 if (animConfig.tuning.size() > 0) {
309     kappa = animConfig.tuning[0];
310     upperBoundKappa(kappa);
311 }
312 if (kappa == 0.0) {
313     suggestKappa(kappa);
314 }
```

这一段同时解释了两个问题。

#### 2.4.1 论文里的 $\hat{d}$，代码里为什么先平方

前两行给的是长度尺度 `dHatEps`，但真正保存进优化器的是

$$
\hat{s}=dHat=(dHatEps)^2.
$$

如果启用了相对参数模式，还会再乘包围盒对角线平方 `bboxDiagSize2`。这说明：

> 代码里真正流经 barrier 内核和 active set 的量，是**平方距离阈值**。

这和第 6 讲结论完全一致。

#### 2.4.2 `kappa` 不是强行写死，而是“用户指定优先，否则自动建议”

如果配置里给了 `tuning[0]`，那就先用用户给的 $\kappa$，但还要经过 `upperBoundKappa()` 限幅。

如果用户没给，则调用 `suggestKappa()` 自动给一个初值。

这意味着仓库默认并不是“论文里某个固定神秘常数”，而是：

> 基于问题尺度自动估一个足够大、但不至于太夸张的 barrier stiffness。

### 2.5 `computeConstraintSets()`：论文里的 $\hat{C}(x)$ 在代码里是谁

论文在 Eq. (6) 后面给出了 culled constraint set：

$$
\hat{C}(x)=\{k\in C\mid d_k(x)\le \hat{d}\}.
$$

在代码里，对应的是：

```cpp
2449 void Optimizer<dim>::computeConstraintSets(const Mesh<dim>& data, bool rehash)
2450 {
2461     for (int coI = 0; coI < animConfig.collisionObjects.size(); ++coI) {
2462         animConfig.collisionObjects[coI]->computeConstraintSet(data, dHat, activeSet[coI]);
2463     }
2464     for (int coI = 0; coI < animConfig.meshCollisionObjects.size(); ++coI) {
2465         animConfig.meshCollisionObjects[coI]->computeConstraintSet(
2466             data, sh, dHat, MMActiveSet[coI], paraEEMMCVIDSet[coI],
2467             paraEEeIeJSet[coI], CFL_FOR_CCD, MMActiveSet_CCD[coI]);
2468     }
2469 }
```

这里的 `activeSet / MMActiveSet` 就是在保存当前需要参与 barrier 的近邻约束集合。

这里很容易产生一个误解：

> `computeConstraintSets()` 不是“SQP method 专有的 active-set 更新步骤”，而是 IPC 局部 barrier 自己就必须做的 culling 步骤。

原因很简单。论文里的 Eq. (5) 不是对所有候选 pair 无脑求和，而是只对

$$
\hat{C}(x)=\{k\in C\mid d_k(x)\le \hat{d}\}
$$

里的近邻 pair 求和。既然 barrier 从定义上就是**局部支撑**的，那么实现里就必须先把这批 pair 找出来；否则你根本不知道后面的

- `computeEnergyVal()`
- `computeGradient()`
- `augmentIPHessian()`

到底要对谁累计 barrier。

也就是说，`computeConstraintSets()` 在 barrier 路径里的角色更接近：

> “构造当前配置下真正有资格进入 barrier 求和的近邻约束集合”。

它当然也会被仓库里的 QP / SQP 旧路径复用，因为这些求解器同样需要先知道当前有哪些接触约束候选。但从概念上说：

- 对 SQP/QP 而言，它是后续线性化约束之前的候选集合收集
- 对 barrier 而言，它是局部支撑定义本身的一部分

这一点从 `Optimizer.hpp` 的函数划分也能看出来：真正和 QP / SQP 更直接绑定的，是另一组函数，比如 `updateActiveSet_QP()` 和 `computeQPInequalityConstraint(...)`；而 `computeConstraintSets()` 负责的是更前面的几何筛选。

这时一定要分清两个“active set”：

1. 第 6 讲说的 active set
   指的是单个原语对最近点问题里，PP/PE/PT/EE 哪个几何 case 活跃。

2. 这里的 `activeSet / MMActiveSet`
   指的是哪些原语对距离已经小于 `dHat`，需要进入 barrier 求和。

它们不是同一层概念。

#### 2.5.0 一个必须彻底分清的五层概念图

如果你第一次读这套代码，最容易混淆的其实不是公式，而是下面五个词：

1. broad phase
2. narrow phase
3. constraint set
4. active set
5. 几何 case

它们看起来都像“筛约束”，但其实根本不是同一层处理。

最不容易混的记法，是把它们按“从粗到细”的流水线记成：

$$
\boxed{
\text{broad phase}
\;\to\;
\text{narrow phase}
\;\to\;
\text{constraint set}
\;\to\;
\text{barrier assembly}
}
$$

而“几何 case”其实夹在 narrow phase 里面，“active set”则要看你说的是几何 active set，还是代码里的 barrier active set，还是 QP/SQP 的 active set。

下面逐个拆开。

##### 第一层：broad phase

broad phase 的任务只有一个：

> 用尽量便宜的几何筛选，把“绝不可能靠近”的原语对先排掉。

它回答的问题不是“精确距离是多少”，而只是：

> 谁可能值得进一步精查？

在这个仓库里，最典型的 broad phase 角色就是 spatial hash。比如 `computeConstraintSets()` 开头会先做

```cpp
2454     if (rehash) {
2455         sh.build(data, data.avgEdgeLen / 3.0);
2456     }
```

而在 `MeshCO::computeConstraintSet()` 里，又会通过

```cpp
1819 sh.queryTriangleForPoints(..., std::sqrt(dHatFI), pointInds);
```

先找“某个三角形附近有哪些点”。这一步还没有算精确点三角形距离，只是在做候选收集。

所以 broad phase 的关键词是：

- 粗筛
- 候选对
- 便宜但不精确

##### 第二层：narrow phase

narrow phase 的任务是：

> 对 broad phase 留下来的候选对，真正去算精确距离和精确局部构型。

它已经不满足于“可能接近”，而要回答：

> 这对原语现在到底离多远？最近点落在什么局部位置？

在本仓库里，这一步对应的就是各种距离核与 case 判定，比如：

- `dType_PT(...)`
- `dType_EE(...)`
- `d_PP(...)`
- `d_PE(...)`
- `d_PT(...)`
- `d_EE(...)`

所以 narrow phase 是“精算层”，而不是“收集层”。

这里要补一句实现层面的澄清：概念上，`narrow phase` 和下面的“几何 case 判定”可以分成两层来讲；但在这份代码里，它们通常不是两个彻底分开的独立阶段，而是在同一次精确距离判定过程中一起完成的。

原因很简单：一旦你真的开始算最近点和精确距离，就几乎必然会同时知道最近点落在内部、边上还是顶点上；而这件事本身就是 case classification。

##### 第三层：几何 case

所以第三层更准确地说，是对 narrow phase 内部结果的一个“解释视角”，而不是完全独立于 narrow phase 的另一套流水线。

它回答的问题是：

> 对同一个 primitive pair，最近点到底落在内部、边上还是顶点上？

比如点三角形会细分成：

- PP
- PE
- PT

边边会细分成：

- PP
- PE
- EE

这里一定要注意：

> 几何 case 不是在问“这对 pair 要不要进入 barrier”，而是在问“如果它要被计算，应该调用哪个几何距离核”。

所以它比 constraint set 更细。

##### 第四层：constraint set

constraint set 才是在回答：

> 在当前配置下，哪些 pair 真的要进入接触/障碍计算？

论文里的符号就是

$$
\hat{C}(x)=\{k\in C\mid d_k(x)\le \hat{d}\}.
$$

这一步已经默认你对候选 pair 做过了足够的几何检查，然后再依据精确距离阈值 `dHat`，决定是否把它放进当前集合。

所以 constraint set 不是 broad phase，因为它不只是粗筛；也不是几何 case，因为它不关心你是 PP 还是 PE，而是关心：

> 这对原语是否近到需要进入 barrier 求和。

##### 第五层：active set

active set 这个词在这里最危险，因为它有三种不同语境。

第一种，是第 6 讲里的“活跃约束集”：

> 说的是单个最近点问题内部，哪些边界条件活跃，从而决定 PP / PE / PT / EE 哪个 case。

这其实是“几何 case 的理论来源”。

第二种，是当前代码里的 `activeSet / MMActiveSet`：

> 它们在工程上基本就是“当前 constraint set 的存储容器”。

也就是说，这里的 `activeSet` 更接近“当前 barrier 要处理的近邻 pair 列表”，而不是优化教科书里那种 active-set method。

第三种，才是 QP/SQP 语境下的 active set：

> 指的是在线性化约束子问题里，哪些不等式当前被当成活跃约束来处理。

这对应的是 `updateActiveSet_QP()` 这一类函数，而不是 `computeConstraintSets()` 这一层。

所以如果一定要给这五个词各写一句最短定义，可以记成：

- broad phase：先粗筛谁可能近
- narrow phase：再精算谁真的近
- 几何 case：精算时最近点落在哪种局部构型
- constraint set：最后收集谁要进入 barrier
- active set：要先问清楚你说的是几何 active set、barrier active set，还是 QP/SQP active set

只要把这五层分开，后面再看 `computeConstraintSets() -> evaluateConstraints() -> compute_b()` 这条链，你就不会再把“近邻筛选”“距离计算”“case 判定”“优化活跃约束”混成一个词了。

#### 2.5.1 barrier 的近邻集合，内部还要再分几何 case

再看 `MeshCO::computeConstraintSet()` 的核心分支：

```cpp
1828 int dtype = dType_PT(mesh.V.row(vI), Base::V.row(sfVInd[0]),
1829     Base::V.row(sfVInd[1]), Base::V.row(sfVInd[2]));
1830 double d;
1831 switch (dtype) {
1832 case 0: {
1833     d_PP(mesh.V.row(vI), Base::V.row(sfVInd[0]), d);
1834     if (d < dHatFI) {
1835         constraintSetPT[sfI].emplace_back(-vI - 1, sfVInd[0], -1, -1);
1836     }
1837     break;
1838 }
1855 case 3: {
1856     d_PE(mesh.V.row(vI), Base::V.row(sfVInd[0]), Base::V.row(sfVInd[1]), d);
1857     if (d < dHatFI) {
1858         constraintSetPT[sfI].emplace_back(-vI - 1, sfVInd[0], sfVInd[1], -1);
1859     }
1860     break;
1861 }
1879 case 6: {
1880     d_PT(mesh.V.row(vI), Base::V.row(sfVInd[0]), Base::V.row(sfVInd[1]),
1881         Base::V.row(sfVInd[2]), d);
1882     if (d < dHatFI) {
1883         constraintSetPT[sfI].emplace_back(-vI - 1, sfVInd[0], sfVInd[1], sfVInd[2]);
1884     }
1885     break;
1886 }
```

边边分支也一样：

```cpp
2027 int dtype = dType_EE(mesh.V.row(meshEI.first), mesh.V.row(meshEI.second),
2028     Base::V.row(meshEJ.first), Base::V.row(meshEJ.second));
2042 switch (dtype) {
2043 case 0: {
2044     d_PP(..., d);
2045     if (d < dHatEJ) { ... }
2046     break;
2047 }
2060 case 2: {
2061     d_PE(..., d);
2062     if (d < dHatEJ) { ... }
2063     break;
2064 }
2107 case 8: {
2108     d_EE(..., d);
2109     if (d < dHatEJ) { ... }
2110     break;
2111 }
```

这一段把第 6 讲的几何故事完整接上了：

1. 先由 `dType_PT` 或 `dType_EE` 判定当前最近点属于哪种几何 case
2. 再调用对应的 `d_PP / d_PE / d_PT / d_EE`
3. 最后只把满足 $s_k < \hat{s}$ 的 pair 放进当前 constraint set

所以：

- 第 6 讲负责回答“一个 pair 的距离公式是哪一个”
- 第 7 讲负责回答“哪些 pair 需要进入 barrier 总和”

### 2.6 `computeEnergyVal()`：Eq. (5) 是怎样被逐项装出来的

先看总能量里 barrier 的加入位置：

```cpp
3232 Eigen::VectorXd energyVals(data.V.rows());
3239 energyVals[vI] = ((data.V.row(vI) - xTilta.row(vI)).squaredNorm()
3240     * data.massMatrix.coeff(vI, vI) / 2.0);
3244 energyVal += energyVals.sum();
3246 if (animScripter.isNBCActive()) {
3251     energyVal -= dtSq * data.massMatrix.coeff(vI, vI)
3252         * data.V.row(vI).dot(NBC.force.transpose());
3253 }
3257 if (solveIP) {
3261     animConfig.collisionObjects[coI]->evaluateConstraints(data, activeSet[coI], constraintVals);
3269     compute_b(constraintVals[cI], dHat, bVals[cI]);
3275     animConfig.meshCollisionObjects[coI]->evaluateConstraints(data, MMActiveSet[coI], constraintVals);
3283     compute_b(constraintVals[cI], dHat, bVals[cI]);
3358     energyVal += kappa * bVals.sum();
3359 }
```

这段代码和 Eq. (5) 的对应关系非常直接：

$$
B_t(x)=E(x,x^t,v^t)+\kappa\sum_{k\in \hat{C}(x)} b(s_k(x),\hat{s}).
$$

逐行解释如下：

1. `3232-3255`
   先装原本的增量势能 $E$，包括惯性项和外力项。

2. `3261 / 3275`
   `evaluateConstraints(...)` 取回当前 active set 中每个 pair 的约束值，这里实际是平方距离 $s_k$。

3. `3269 / 3283`
   `compute_b(...)` 把每个 $s_k$ 送进 barrier，一对原语得到一个标量 barrier 值。

4. `3358`
   把所有 barrier 值求和，再统一乘以 `kappa` 加回总能量。

这里还有两个值得注意的细节。

#### 2.6.1 代码层面真正实现的是“截断后的求和”

理论上 Eq. (5) 写的是对 $k\in C$ 求和，但因为远处 pair 已经不在 `activeSet / MMActiveSet` 里，所以代码真正做的是

$$
\sum_{k\in \hat{C}(x)} b(s_k,\hat{s}),
$$

这和论文里“局部支撑 + culling”完全一致。

#### 2.6.2 `augmentParaEEEnergy(...)` 是对近似平行边的额外修正

在 mesh-mesh 分支中还会看到

```cpp
3292 animConfig.meshCollisionObjects[coI]->augmentParaEEEnergy(
3293     data, paraEEMMCVIDSet[coI], paraEEeIeJSet[coI], constraintVals, bVals, dHat, 1.0);
```

这对应论文后面针对近似平行 edge-edge 的 mollifier 处理。第 7 讲先把它当成“在基础 barrier 外再乘一个平滑修正因子”即可，具体细节会在后续讲 parallel EE 和 Hessian 光滑性时展开。

### 2.7 `computeGradient()`：`compute_g_b` 加上 Jacobian 转置，就是 barrier 梯度

看梯度组装的核心几行：

```cpp
3468 if (solveIP) {
3469     Eigen::VectorXd constraintVal;
3472     animConfig.collisionObjects[coI]->evaluateConstraints(data, activeSet[coI], constraintVal);
3473     for (int cI = startCI; cI < constraintVal.size(); ++cI) {
3474         compute_g_b(constraintVal[cI], dHat, constraintVal[cI]);
3475     }
3476     animConfig.collisionObjects[coI]->leftMultiplyConstraintJacobianT(
3477         data, activeSet[coI], constraintVal.segment(startCI, activeSet[coI].size()),
3478         gradient, kappa);
3487     animConfig.meshCollisionObjects[coI]->evaluateConstraints(data, MMActiveSet[coI], constraintVal);
3488     for (int cI = startCI; cI < constraintVal.size(); ++cI) {
3489         compute_g_b(constraintVal[cI], dHat, constraintVal[cI]);
3490     }
3491     animConfig.meshCollisionObjects[coI]->leftMultiplyConstraintJacobianT(
3492         data, MMActiveSet[coI], constraintVal.segment(startCI, MMActiveSet[coI].size()),
3493         gradient, kappa);
3494 }
```

理论上，如果使用真实距离 $d_k$，梯度公式是

$$
\nabla B_t(x)
=
\nabla E(x)+\kappa\sum_k b'(d_k)\nabla d_k.
$$

而代码使用平方距离 $s_k=d_k^2$，所以它对应的是

$$
\boxed{
\nabla B_t(x)
=
\nabla E(x)+\kappa\sum_k b_s'(s_k)\nabla s_k.
}
$$

这段代码正是在做这件事：

1. `evaluateConstraints(...)`
   先拿到每个 pair 的 $s_k$。

2. `compute_g_b(...)`
   再把每个 `constraintVal[cI]` 原地改写成 $b_s'(s_k)$。

3. `leftMultiplyConstraintJacobianT(...)`
   最后做
   $$
   J_s(x)^T\, b_s'(s)
   $$
   的装配，并把整体乘上 `kappa`。

所以 `constraintVal` 这个变量在这里有一个很值得注意的“身份切换”：

- 进入循环前，它存的是约束值 $s_k$
- 经过 `compute_g_b` 后，它存的是 barrier 一元导数 $b_s'(s_k)$

这是典型的“先逐约束生成标量权重，再左乘 Jacobian 转置装回全局梯度”的模式。

### 2.8 `computePrecondMtr()` 与 `augmentIPHessian()`：Hessian 链式法则在代码里原样出现

先看外层装配入口：

```cpp
3676 if (solveIP) {
3678     for (int coI = 0; coI < animConfig.collisionObjects.size(); ++coI) {
3679         animConfig.collisionObjects[coI]->augmentIPHessian(
3680             data, activeSet[coI], p_linSysSolver, dHat, kappa, projectDBC);
3681     }
3690     for (int coI = 0; coI < animConfig.meshCollisionObjects.size(); ++coI) {
3691         animConfig.meshCollisionObjects[coI]->augmentIPHessian(
3692             data, MMActiveSet[coI], p_linSysSolver, dHat, kappa, projectDBC);
3693     }
3697     if (animConfig.isSelfCollision) {
3698         SelfCollisionHandler<dim>::augmentIPHessian(
3699             data, MMActiveSet.back(), p_linSysSolver, dHat, kappa, projectDBC);
3700     }
3701 }
```

再看叶子层的一个典型实现：

```cpp
427 d_EE(..., d);
429 Eigen::Matrix<double, dim * 4, 1> g;
430 g_EE(..., g);
431 Eigen::Matrix<double, dim * 4, dim * 4> H;
432 H_EE(..., H);
434 double g_b, H_b;
435 compute_g_b(d, dHat, g_b);
436 compute_H_b(d, dHat, H_b);
437 IPHessian[cI] = ((coef * H_b) * g) * g.transpose() + (coef * g_b) * H;
438 IglUtils::makePD(IPHessian[cI]);
```

这几行几乎就是 §0.4.2 的链式法则逐字翻译：

$$
\nabla_x^2 (b\circ s)
=
b''(s)\nabla s\nabla s^T + b'(s)\nabla^2 s.
$$

代码变量对应关系是：

- `d`
  对应代码层的标量约束值 $s_k$

- `g`
  对应 $\nabla s_k$

- `H`
  对应 $\nabla^2 s_k$

- `g_b`
  对应 $b_s'(s_k)$

- `H_b`
  对应 $b_s''(s_k)$

- `coef`
  对应外层传下来的 `kappa`

因此

```cpp
((coef * H_b) * g) * g.transpose() + (coef * g_b) * H
```

就是

$$
\boxed{
\kappa\left[b_s''(s_k)\nabla s_k\nabla s_k^T + b_s'(s_k)\nabla^2 s_k\right].
}
$$

这正是 barrier Hessian 的单 pair 贡献。

最后一行

```cpp
IglUtils::makePD(IPHessian[cI]);
```

是在做 per-pair PSD 投影，用来保证 Newton 系统更稳定。它属于“barrier Hessian 怎样被投影成更安全的二次模型”的内容，下一讲 Newton solver 时会成为主角。

### 2.9 `suggestKappa()`、`initKappa()` 和外层同伦：代码如何给 barrier 选尺度

#### 2.9.1 默认建议值和上界

看两段核心代码：

```cpp
2219 double H_b;
2220 compute_H_b(1.0e-16 * bboxDiagSize2, dHat, H_b);
2221 double kappaMax = 100 * animConfig.kappaMinMultiplier * result.avgNodeMass(dim)
2222     / (4.0e-16 * bboxDiagSize2 * H_b);
```

以及

```cpp
2231 double H_b;
2232 compute_H_b(1.0e-16 * bboxDiagSize2, dHat, H_b);
2233 kappa = animConfig.kappaMinMultiplier * result.avgNodeMass(dim)
2234     / (4.0e-16 * bboxDiagSize2 * H_b);
```

这说明自动建议的 $\kappa$ 不是拍脑袋来的，而是和下面几件事有关：

- 平均节点质量 `avgNodeMass(dim)`
- 当前的 barrier 曲率 `H_b`
- 当前问题的几何尺度 `bboxDiagSize2`

直觉上，这样做是在让：

> barrier 在极小距离附近的曲率量级，和系统本身的惯性尺度处于一个可解的平衡范围。

#### 2.9.2 `initKappa()`：用当前接触方向和原始能量梯度做一次平衡

更有意思的是自适应初始化：

```cpp
2243 solveIP = false;
2244 computeGradient(result, true, g_E);
2245 solveIP = true;
2248 Eigen::VectorXd constraintVal, g_c;
2253 compute_g_b(constraintVal[cI], dHat, constraintVal[cI]);
2255 ... leftMultiplyConstraintJacobianT(..., g_c);
2281 double minKappa = -g_c.dot(g_E) / g_c.squaredNorm();
2282 if (minKappa > 0.0) {
2283     kappa = minKappa;
2284 }
```

这段代码的思想可以直接写成一个最小二乘平衡问题。

设：

- $g_E=\nabla E(x)$ 是不带 barrier 的原始能量梯度
- $g_c=\sum_k b_s'(s_k)\nabla s_k$ 是“单位系数 barrier 梯度方向”

那么总梯度近似就是

$$
g_E+\kappa g_c.
$$

代码里取

$$
\boxed{
\kappa_{\min}
=
-\frac{g_c^T g_E}{\|g_c\|^2}
}
$$

本质上是在求一个标量，让 barrier 梯度在当前约束方向上尽量抵消原始能量想继续压近接触的趋势。

这和“靠手调一个固定 stiffness”相比，要理性得多。

#### 2.9.3 外层同伦默认沿着 `dHat` 走

再看外层更新：

```cpp
1760 if constexpr (HOMOTOPY_VAR == 0) {
1761     kappa *= 0.5;
1762 }
1764 else if (HOMOTOPY_VAR == 1) {
1765     if (updateDHat) {
1766         dHat *= 0.5;
1767         if (dHat < dHatTarget) {
1768             dHat = dHatTarget;
1769         }
1770         computeConstraintSets(result);
1771 #ifdef ADAPTIVE_KAPPA
1772         initKappa(kappa);
1773 #endif
1774     }
1775 }
```

默认宏是 `HOMOTOPY_VAR 1`，所以仓库当前默认策略是：

1. 先用较大的 `dHat`
2. 在这个较宽的激活区里把问题解到一定程度
3. 再把 `dHat` 逐步减半，收紧到 `dHatTarget`
4. 每次收紧后，重新计算当前 constraint set，并在启用 `ADAPTIVE_KAPPA` 时重新估一次 `kappa`

这就是一个很典型的 continuation / homotopy 思路。

### 2.10 论文里的接触力 $\lambda_k$，代码里为什么多了一个 `2 * sqrt(d)`

看代码中为摩擦缓存接触力大小的地方：

```cpp
1564 for (int i = 0; i < lambda_lastH[coI].size(); ++i) {
1565     compute_g_b(constraintVal[startCI + i], dHat, lambda_lastH[coI][i]);
1566     lambda_lastH[coI][i] *= -kappa * 2.0 * std::sqrt(constraintVal[startCI + i]);
1567 }
```

如果只看论文，接触力大小通常写成

$$
\lambda_k=-\kappa\frac{\partial b}{\partial d_k}.
$$

但代码里多出了一个

$$
2\sqrt{s_k}.
$$

这不是额外拍上去的经验系数，而是因为代码用的是平方距离

$$
s_k=d_k^2.
$$

由链式法则，

$$
\frac{\partial b}{\partial d_k}
=
\frac{\partial b}{\partial s_k}
\frac{\partial s_k}{\partial d_k}
=
b_s'(s_k)\cdot 2d_k
=
b_s'(s_k)\cdot 2\sqrt{s_k}.
$$

因此代码中的

$$
-\kappa \cdot 2\sqrt{s_k}\cdot b_s'(s_k)
$$

恰好就是论文里

$$
-\kappa \frac{\partial b}{\partial d_k}
$$

在平方距离变量下的等价写法。

这一步非常值得记住，因为它把“论文记号”和“实现记号”彻底对上了。

### 2.11 有限差分验证：总 barrier 能量、梯度、Hessian 怎么自查

仓库里已经内置了总能量的数值微分检查。

先看梯度检查：

```cpp
3793 double energyVal0;
3794 computeConstraintSets(result);
3795 computeEnergyVal(result, true, energyVal0);
3797 const double h = 1.0e-6 * igl::avg_edge_length(result.V, result.F);
3804 perturbed.V(vI, dimI) += h;
3806 computeConstraintSets(perturbed);
3807 computeEnergyVal(perturbed, true, energyVal_perturbed);
3808 gradient_finiteDiff[vI * dim + dimI] = (energyVal_perturbed - energyVal0) / h;
3820 computeConstraintSets(result);
3821 computeGradient(result, true, gradient_symbolic);
3823 Eigen::VectorXd difVec = gradient_symbolic - gradient_finiteDiff;
```

它验证的是

$$
\frac{\partial B_t}{\partial x_i}
\approx
\frac{B_t(x+h e_i)-B_t(x)}{h}.
$$

再看 Hessian 检查：

```cpp
3842 Eigen::VectorXd gradient0;
3843 computeConstraintSets(result);
3844 computeGradient(result, true, gradient0);
3861 perturbed.V(vI, dimI) += h;
3864 computeGradient(perturbed, true, gradient_perturbed);
3865 Eigen::VectorXd hessian_colI = (gradient_perturbed - gradient0) / h;
3883 computeConstraintSets(result);
3884 computePrecondMtr(result, true, linSysSolver);
3885 linSysSolver->getCoeffMtr(hessian_symbolicPK);
```

它验证的是

$$
\frac{\partial^2 B_t}{\partial x_i \partial x_j}
\approx
\frac{\big(\nabla B_t(x+h e_i)-\nabla B_t(x)\big)_j}{h}.
$$

这里有一个很细的注释值得注意：

```cpp
3863 // computeConstraintSets(perturbed); // the transition is only C1 continuous
```

这句话说明作者非常清楚 barrier 系统有 active-set 切换和 case 切换导致的光滑性边界。因此在 Hessian 检查时，他们故意避免让 perturbation 再次重建 constraint set，以免把“导数误差”和“切换引起的非光滑误差”混在一起。

这对读者的启发是：

> 当你做 barrier 导数验证时，一定要区分“固定当前 active set 的解析导数对不对”和“跨 case / 跨 constraint-set 切换时函数是否更高阶光滑”这两件事。

---

## 三、论文精读

这一节按 syllabus 要求，精读 Section 3.4、Section 4.1 和 Equation 3–5。延续前几讲的风格，这里采用“中文转述 + 阅读笔记”的方式组织。

### 3.1 Section 3.4：Barrier Functions

#### 中文转述

论文先说，barrier function 是非线性优化里非常常见的一类工具，尤其经常出现在 interior-point methods 里。标准优化文献中，人们通常偏好 primal-dual interior point，因为把 Lagrange 乘子也作为未知量以后，往往能得到更好的收敛表现。

但论文紧接着指出，这条路对接触问题并不现实。原因不是原理不对，而是规模太大。接触系统的约束数量可能比自由度多很多个数量级；如果每个约束都再带一个额外乘子未知量，系统规模会急剧膨胀。

随后论文又指出，即便只做 primal barrier，大多数传统 barrier 也是**全局支撑**的。这对接触同样不合适，因为接触约束来自原语对集合，而这个集合的潜在规模接近二次。若 barrier 不局部化，就会迫使优化器在每次迭代里都处理海量根本不靠近接触的 pair。

因此，论文把重点放在“局部支撑的 barrier”上。它回顾了一些相关工作：有的方法在显式小时间步里用分层 penalty barrier，有的方法在二维网格参数化里用局部 barrier 防止翻转和重叠。IPC 的切入点是借鉴这种“局部 barrier”的思想，但为三维可变形接触重新设计一套更光滑、适合 Newton 型隐式时间积分的构造。

#### 阅读笔记

1. 这一节最重要的信息不是“barrier 很常见”，而是“IPC 明确拒绝把所有乘子都并入主系统”，这是一个算法规模上的选择。

2. 论文强调 local support，不是为了好看，而是因为接触约束的候选集合太大。如果没有 culling，barrier 方法在工程上根本跑不起来。

3. 这一节也说明 IPC 的 barrier 不是单纯把优化教材里的 $-\log g$ 搬过来，而是为了接触问题重新设计了“激活半径 + 光滑截断 + Newton 友好”这一整套结构。

### 3.2 Section 4.1：Barrier-augmented incremental potential

#### 中文转述

论文在这一节开门见山地说：它们要解决的是 Section 2 给出的时间步问题，也就是带原语对 admissibility 约束的增量势能最小化。为此，它们构造了一个精心设计的 barrier-augmented incremental potential，并配合自定义的 contact-aware Newton solver 来求解。

接着论文解释，为了强制满足所有距离约束

$$
d_k(t)>0,\qquad k\in C,
$$

它们引入一个连续的 barrier energy $b$。这个 barrier 有两个核心性质：

- 当原语对接近碰撞时，它会产生局部排斥
- 当原语对距离已经大于用户指定的小阈值时，它会完全消失

于是原始时间步势能

$$
E(x,x^t,v^t)
$$

被扩展成

$$
B_t(x)=E(x,x^t,v^t)+\kappa\sum_{k\in C} b(d_k(x),\hat{d}).
$$

其中 $\kappa>0$ 是一个自适应 conditioning parameter，用来控制 barrier stiffness。论文明确说，最小化这个无约束目标，就等价于把接触动力学问题转化成一个可由无约束 Newton 型优化器处理的形式。

#### 阅读笔记

1. 这一节就是第 5 讲和第 6 讲的会师点。第 5 讲给了你 $E(x)$，第 6 讲给了你 $d_k(x)$，第 7 讲告诉你怎样把两者组成 $B_t(x)$。

2. 论文把 $\kappa$ 叫作 conditioning parameter 而不是单纯的 physical stiffness，这个措辞很准确。它确实会影响排斥强度，但更直接的角色是控制优化问题的数值条件。

3. 这一节还隐含了一个重要思想：**constraint culling 不是另外的近似黑魔法，而是 barrier 局部支撑设计的一部分**。因为 barrier 本来就在远处严格为零，所以远处 pair 不进求和是完全合法的。

### 3.3 Equation 3–5：这三条式子应该怎样连着读

#### 中文串讲

Eq. (3) 给出的是离散互补性精度标准：

$$
\lambda_k \max(0,d_k(x)-\epsilon)=0.
$$

它回答的是“什么样的接触力-距离关系算准确”。

Eq. (4) 给出的是接触时间步的原始约束优化形式：

$$
\min_x E(x,x^t,v^t)\quad \text{s.t.}\quad \mathcal{G}(x)\ge 0.
$$

它回答的是“如果不做近似，母问题到底长什么样”。

Eq. (5) 给出的是 IPC 真正求解的 barrier 版本：

$$
B_t(x)=E(x,x^t,v^t)+\kappa\sum_{k\in C} b(d_k(x),\hat{d}).
$$

它回答的是“怎样把母问题改写成一个仍然适合无约束 Newton 求解的目标”。

这三条式子连起来，其实就是一整条算法哲学：

1. 先定义你到底想逼近什么精度标准
2. 再写出真实的接触约束优化问题
3. 最后设计一个局部 barrier，把它变成可解的无约束问题

#### 阅读笔记

1. 很多初学者只会背 Eq. (5)，但真正理解 IPC 一定要把 Eq. (3) 和 Eq. (4) 也带上。否则你只知道“它加了个 barrier”，却不知道 barrier 在近似谁。

2. Eq. (3) 说明 IPC 不是在追求“严格零距离接触”，而是在追求“几何精度阈值控制下的近似互补性”。

3. Eq. (5) 不是凭空发明出来的新能量，而是对 Eq. (4) 的一种特定数值近似。只有把这层“近似关系”看明白，后面再看 Newton、line search、friction 才不会散。

### 3.4 结构化提取补充：Eq. (5) 的 paper 原文形态

`paper.extract/document.md` 里 Section 4.1 的 Eq. (5) 可以整理成下面这版更干净的写法：

$$
B_t(x)
=
E(x,x^t,v^t)
+ \kappa \sum_{k\in C} b(d_k(x)).
$$

接着论文马上补了一句很关键的话：如果直接对所有 $O(|\mathcal{T}|^2)$ primitive pair 都算 barrier，代价会过高；因此需要设计“远处严格为零”的 local barrier，这样后续才能合法地只计算近接触集合。

也就是说，Eq. (5) 后面隐藏着两层要求：

1. 数学上，它必须仍然像 barrier，一旦接近碰撞就急剧抬升。
2. 计算上，它必须是 local support，否则约束集裁剪没有理论基础。

这两层要求结合起来，才会自然通向第 8 讲的 smoothly clamped barrier 与第 11 讲的 constraint culling。

---

## 四、课后练习

1. **概念题**：用你自己的话解释 penalty method、Lagrange multiplier method、barrier method 三者的差别。要求你的回答至少覆盖“是否允许有限违约”“是否引入额外未知量”“求解器通常在可行域内还是可行域外工作”三点。

2. **推导题**：对第 0 节的一维问题
   $$
   \min_x \frac{1}{2}(x+1)^2,\qquad x\ge 0
   $$
   分别推导 penalty 版本和 log barrier 版本的最优解，并说明为什么前者对任意有限罚系数都会残留穿透，而后者始终保持可行。

3. **数值题**：设 `dHatEps = 10^{-3}`，包围盒对角线长度为 $2.5$，且 `useAbsParameters = false`。根据第 7 讲的代码初始化逻辑，计算代码里真正使用的 `dHat` 是多少。再假设 `dHatTarget = 10^{-6}`，说明同伦过程中 `dHat` 会怎样更新。

4. **代码阅读题**：沿着
   `computeConstraintSets -> computeEnergyVal -> computeGradient -> augmentIPHessian`
   这条链路，写一页笔记说明：论文中的 Eq. (5) 在仓库里分别由哪些函数负责“构造求和集合、计算 barrier 值、计算 barrier 一阶导、计算 barrier 二阶导”。

5. **实现题**：检查 `src/Utils/Types.hpp` 中的 `BARRIER_FUNC_TYPE` 和 `HOMOTOPY_VAR`，再阅读 `BarrierFunctions.hpp` 与 `Optimizer.cpp`。写一页对比说明：默认仓库为什么选择 `C2` barrier 和 `dHat` homotopy；如果你把 `BARRIER_FUNC_TYPE` 改成 `0`，你预期 Newton 收敛行为会发生什么变化，为什么？

---

## 五、术语表

| 英文 | 中文 | 首次出现 |
|------|------|----------|
| feasible set | 可行域 | §0.1 |
| boundary | 边界 | §0.1 |
| penalty method | 罚函数法 | §0.2 |
| Lagrange multiplier | Lagrange 乘子 | §0.2 |
| interior-point method | 内点法 | §0.2 |
| barrier function | 障碍函数 | §0.2 |
| complementarity | 互补性 | §0.2 |
| barrier stiffness | 障碍刚度 | §1.7 |
| geometric accuracy target | 几何精度阈值 | §1.6 |
| local support | 局部支撑 | §1.6 |
| culled constraint set | 裁剪后的约束集合 | §1.6 |
| homotopy | 同伦 | §2.2 |
| conditioning parameter | 条件控制参数 | §3.2 |
| squared distance | 平方距离 | §2 |
| positive semi-definite | 半正定 | §2.8 |
| projected Newton | 投影 Newton | §2.8 |

---

## 六、下节预告

这一讲我们已经回答了“为什么要用 barrier”，但还没有回答另一个更细的问题：

> 既然 barrier 需要同时满足“接近零时发散、远处精确为零、阈值处足够光滑”，那它为什么恰好会写成
> $$
> -(d-\hat{d})^2\log(d/\hat{d})
> $$

下一讲会逐项推导 IPC 的光滑截断 barrier，也就是 Eq. (6) 以及它的一阶、二阶导数。到那时，`BarrierFunctions.hpp` 里那些看起来像符号工具自动生成的表达式，就会和纸面推导完全对上。
