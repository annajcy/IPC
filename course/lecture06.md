# Lecture 6：接触模型——无符号距离与轨迹精度

> **所属部分**：第一部分 · 问题定义与连续介质力学基础
> **关键文件**：`src/CollisionObject/CollisionConstraints.hpp`, `src/CollisionObject/CollisionObject.h`, `src/Utils/CCDUtils.hpp`
> **论文对应**：Section 2 (Contact Model)，Section 2.1 (Trajectory accuracies)，Figure 2
> **目标**：理解 IPC 为什么把接触写成“整段轨迹上原语对的无符号距离约束”，并看懂这一几何模型在代码里的接口、原语编码、CCD 调用和距离实现。

---

## 零、数学前置

这一讲的关键词是“距离”，但这里的距离不是随手写一个欧氏范数就结束了。真正重要的是三件事：

1. 点到三角形、边到边的最近点问题为什么会天然带出 active set（活跃约束集）
2. 为什么同一个“原语对距离”在不同几何相对位置下会切换成 PP、PE、PT、EE 四种闭式公式
3. 为什么接触判定必须发生在一条时间轨迹上，而不是只在两个离散时刻上做静态检查

这一节先把后面会反复用到的几何工具从头搭好。

### 0.1 点到平面的无符号距离

设三角形三个顶点为 $a,b,c$，点为 $p$。三角形所在平面的法向量可写成

$$
n=(b-a)\times(c-a).
$$

于是点到该平面的无符号距离为

$$
\boxed{
D_{\text{point-plane}}(p,\Pi)
=
\frac{|(p-a)\cdot n|}{\|n\|}
=
\frac{|(p-a)\cdot ((b-a)\times(c-a))|}{\|(b-a)\times(c-a)\|}
}
$$

这条公式非常重要，因为后面点-三角形和边-边的闭式距离，在“最近点落在内部”的情形下，本质上都退化成一个“沿法向的平行平面距离”。

#### 一个数值例子

取

$$
a=(0,0,0),\quad b=(1,0,0),\quad c=(0,1,0),\quad p=(0.2,0.3,2).
$$

则

$$
n=(1,0,0)\times(0,1,0)=(0,0,1),
$$

所以

$$
D_{\text{point-plane}}(p,\Pi)
=
\frac{|(0.2,0.3,2)\cdot(0,0,1)|}{\|(0,0,1)\|}
=2.
$$

如果我们存储的是平方距离，那么就是

$$
D_{\text{point-plane}}(p,\Pi)^2=4.
$$

这会在代码部分非常关键，因为 IPC 的很多距离内核和 barrier 阈值实际就是按平方距离组织的。

### 0.2 最近点问题与活跃约束集

这一节最容易卡住的地方，其实不是公式，而是两个词：

- 什么叫“约束”
- 什么叫“活跃约束”

先把这两个概念说清楚，再看公式就会顺很多。

#### 0.2.1 这里的“约束”到底是什么

我们想求“点到三角形的最近距离”。但三角形不是整张无限平面，而只是平面上的一个**有限区域**。所以“最近点”不能随便落在平面任意位置，它必须真的落在三角形内部。

为了把“三角形内部”这件事写成数学约束，我们用重心坐标表示三角形上的任意点：

$$
q(\beta_1,\beta_2)
=
v_{T1}+\beta_1(v_{T2}-v_{T1})+\beta_2(v_{T3}-v_{T1}).
$$

这里：

- $\beta_1,\beta_2$ 决定你从顶点 $v_{T1}$ 朝另外两个方向走多远
- 不是任意的 $\beta_1,\beta_2$ 都会落在三角形内部

要落在三角形内部，必须满足

$$
\beta_1\ge 0,\qquad
\beta_2\ge 0,\qquad
\beta_1+\beta_2\le 1.
$$

这三条不等式就是这里说的**约束**。它们的作用非常朴素：

- $\beta_1\ge 0$：不能越过一条边
- $\beta_2\ge 0$：不能越过第二条边
- $\beta_1+\beta_2\le 1$：不能越过第三条边

三条一起就把“整张平面”切成了一个三角形区域。

因此，点到三角形距离的更本质定义不是“点到平面距离”，而是下面这个**带约束的最优化问题**：

$$
\boxed{
D_{PT}(v_P,T)
=
\min_{\beta_1,\beta_2}
\left\|
v_P-\big(v_{T1}+\beta_1(v_{T2}-v_{T1})+\beta_2(v_{T3}-v_{T1})\big)
\right\|
}
$$

满足

$$
\beta_1\ge 0,\qquad
\beta_2\ge 0,\qquad
\beta_1+\beta_2\le 1.
$$

这句话翻成中文其实就是：

> 在所有“真的属于这个三角形”的点里，找一个离点 $v_P$ 最近的。

#### 0.2.2 什么叫“活跃约束”

“活跃约束”这个词来自约束优化。直觉上，它表示：

> 在最优点上，哪些约束刚好被卡住了，等号成立了。

比如约束

$$
\beta_1\ge 0
$$

如果在最优点上恰好有

$$
\beta_1=0,
$$

那就说明最优点已经顶到这条边界上了，这条约束就是**活跃的**。

反过来，如果最优点满足

$$
\beta_1>0,
$$

说明离这条边界还有余量，这条约束就是**不活跃的**。

所以“活跃约束”完全可以先用一句不那么优化理论的话来理解：

> 最近点到底是落在区域内部，还是被边界“卡”在边上、顶点上。

#### 0.2.3 为什么会分成 PT / PE / PP 三类

现在回到点到三角形问题。

如果最优点在三角形内部，那么三条约束都没有被卡住，也就是都不活跃：

$$
\beta_1>0,\qquad \beta_2>0,\qquad \beta_1+\beta_2<1.
$$

这时最近点真的落在三角形面内，所以这是**点-三角形** case，也就是 PT。

如果最优点落在某条边的内部，那么就会有一条约束恰好被卡成等号。例如：

$$
\beta_1=0,\qquad \beta_2>0,\qquad \beta_2<1.
$$

这表示最近点已经不在三角形面内部，而是落在边

$$
v_{T1}v_{T3}
$$

上。此时原来的“点-三角形最近点问题”就退化成了“点到一条线段的最近点问题”，也就是 **PE**。

如果最优点再进一步落到顶点上，那么就会有两条约束同时活跃。例如：

$$
\beta_1=0,\qquad \beta_2=0.
$$

这时最近点就是顶点 $v_{T1}$ 本身。于是原问题又进一步退化成“点到点距离”，也就是 **PP**。

所以这里说“退化”并不是说问题坏掉了，而是说：

> 原本的母问题是“点到三角形”，但最优点如果落到边界上，真正起作用的几何对象会自动缩小成边或顶点。

这就是为什么同一个母问题，最后会分流成：

1. 没有约束活跃：最近点在三角形内部，对应 PT
2. 一个约束活跃：最近点在某条边内部，对应 PE
3. 两个约束活跃：最近点退化到某个顶点，对应 PP

#### 0.2.4 一个点-三角形的具体例子

取三角形

$$
v_{T1}=(0,0,0),\quad
v_{T2}=(1,0,0),\quad
v_{T3}=(0,1,0).
$$

1. 若点是

$$
v_P=(0.2,0.2,1),
$$

它投影到平面上的点是 $(0.2,0.2,0)$，这个点满足

$$
\beta_1=0.2,\qquad \beta_2=0.2,\qquad \beta_1+\beta_2=0.4<1,
$$

所以三条约束都不活跃，最近点在三角形内部，这是 PT。

2. 若点是

$$
v_P=(1.2,0.1,0.3),
$$

它投影到平面上会落到三角形外侧，更靠近边

$$
v_{T2}v_{T3}
$$

附近。此时最近点会被某条边界卡住，所以会变成 PE。

3. 若点是

$$
v_P=(-0.2,-0.1,0.4),
$$

它在平面上的投影落到三角形左下方，更靠近顶点 $v_{T1}$，所以最近点会直接是顶点，问题退化成 PP。

#### 0.2.4.1 PE 的闭式距离公式

当点到三角形问题退化到某条边时，本质上就变成了“点到线段”的最近距离。设边端点为

$$
a,\quad b,
$$

点为 $p$，则可以把边上的任意点写成

$$
q(\gamma)=a+\gamma(b-a),\qquad 0\le \gamma\le 1.
$$

于是点到边的距离定义为

$$
\boxed{
D_{PE}(p,\overline{ab})
=
\min_{0\le \gamma\le 1}\|p-(a+\gamma(b-a))\|
}
$$

它的最优参数先按直线投影计算：

$$
\gamma^\star_{\mathrm{line}}
=
\frac{(p-a)\cdot(b-a)}{\|b-a\|^2}.
$$

这个公式可以直接从“点到直线的平方距离最小”推出来。

先把边方向记成

$$
u=b-a.
$$

若暂时忽略线段端点约束，把最近点看成落在无限直线上，那么直线上的任意一点都可以写成

$$
q(\gamma)=a+\gamma u.
$$

我们要找的是让

$$
\|p-q(\gamma)\|
=
\|p-a-\gamma u\|
$$

最小的 $\gamma$。为了方便求导，等价地最小化平方距离：

$$
\phi(\gamma)
=
\|p-a-\gamma u\|^2.
$$

把它展开：

$$
\phi(\gamma)
=
(p-a-\gamma u)\cdot(p-a-\gamma u).
$$

对 $\gamma$ 求导：

$$
\phi'(\gamma)
=
-2\,u\cdot(p-a-\gamma u).
$$

最优点满足一阶导数为零，因此

$$
u\cdot(p-a-\gamma u)=0.
$$

移项后得到

$$
u\cdot(p-a)=\gamma\, u\cdot u.
$$

所以

$$
\gamma^\star_{\mathrm{line}}
=
\frac{u\cdot(p-a)}{u\cdot u}
=
\frac{(p-a)\cdot(b-a)}{\|b-a\|^2}.
$$

这个结果的几何意义也很清楚：它其实就是向量

$$
p-a
$$

在边方向

$$
b-a
$$

上的投影系数。

因此：

- 若 $\gamma^\star_{\mathrm{line}}<0$，投影点落在线段左端点之外
- 若 $0\le \gamma^\star_{\mathrm{line}}\le 1$，投影点在线段内部
- 若 $\gamma^\star_{\mathrm{line}}>1$，投影点落在线段右端点之外

这也就是为什么后面要再做一次 clamp：直线投影给出的是“无限直线上的最近点参数”，而 IPC 真正需要的是“线段上的最近点参数”。

但因为我们要的是**线段**而不是无限直线，所以必须把它截断到区间 $[0,1]$：

$$
\boxed{
\gamma^\star=\operatorname{clamp}\!\left(
\frac{(p-a)\cdot(b-a)}{\|b-a\|^2},
0,1\right)
}
$$

然后最近点就是

$$
q^\star=a+\gamma^\star(b-a),
$$

对应距离为

$$
\boxed{
D_{PE}(p,\overline{ab})=\|p-q^\star\|.
}
$$

这个公式很好理解：

- 如果投影参数 $0<\gamma^\star<1$，最近点在线段内部，是真正的 PE
- 如果 $\gamma^\star=0$ 或 $1$，最近点落到端点，问题就进一步退化成 PP

所以 PE 可以看成“PP 和 PT 之间的中间层”：它已经不在三角形面内部，但还没有完全退化到顶点。

#### 0.2.5 边到边为什么也一样

边到边距离完全是同一个思路，只不过这次我们在两条线段上各选一个点：

$$
\boxed{
D_{EE}
=
\min_{\gamma_1,\gamma_2}
\left\|
v_{11}+\gamma_1(v_{12}-v_{11})
-
\big(v_{21}+\gamma_2(v_{22}-v_{21})\big)
\right\|
}
$$

这个式子如果第一次看，很容易只觉得“长得很复杂”。其实它表达的事情非常简单：

> 在第一条边上选一个点，在第二条边上也选一个点，让这两个点之间的距离尽可能小。

把它逐项翻译一下就很清楚了。

第一条边由端点

$$
v_{11},\quad v_{12}
$$

确定。式子

$$
v_{11}+\gamma_1(v_{12}-v_{11})
$$

表示第一条边上的一个点：

- 当 $\gamma_1=0$ 时，它就是端点 $v_{11}$
- 当 $\gamma_1=1$ 时，它就是端点 $v_{12}$
- 当 $0<\gamma_1<1$ 时，它是边内部的某个插值点

也就是说，$\gamma_1$ 是“你在第一条边上走到哪里”的参数。

同理，

$$
v_{21}+\gamma_2(v_{22}-v_{21})
$$

表示第二条边上的一个点，而 $\gamma_2$ 决定这个点在第二条边上的位置。

于是整个范数

$$
\left\|
v_{11}+\gamma_1(v_{12}-v_{11})
-
\big(v_{21}+\gamma_2(v_{22}-v_{21})\big)
\right\|
$$

就是：

- 第一条边上选出的点
- 和第二条边上选出的点

之间的欧氏距离。

再对 $\gamma_1,\gamma_2$ 做最小化，就是在问：

> 两条边上哪一对点彼此最近？

所以这个式子其实就是“边到边最近距离”的最直接定义。

如果你喜欢把它想得更几何一点，也可以这样理解：

1. 第一条边不是一个点，而是一整条候选点集合
2. 第二条边也不是一个点，而是另一整条候选点集合
3. 我们在这两个集合里各挑一个点，使两者距离最小

这和点到三角形问题完全平行。点到三角形时：

- 点 $v_P$ 是固定的
- 只需要在三角形上找最近点

而边到边时：

- 两侧都不是固定点
- 需要在两条边上同时各找一个最近点

这也是为什么这里会有两个参数 $\gamma_1,\gamma_2$，而不是只有一个。

满足

$$
0\le \gamma_1\le 1,\qquad
0\le \gamma_2\le 1.
$$

这里的含义是：

- $\gamma_1$ 控制第一条边上的最近点
- $\gamma_2$ 控制第二条边上的最近点
- 约束 $0\le \gamma_i\le 1$ 保证这两个点真的落在线段内部，而不是无限延长线上

如果暂时把这些约束去掉，只允许 $\gamma_1,\gamma_2$ 是任意实数，那么你求到的就不再是“线段到线段”的最近距离，而是“两条无限延长直线”之间的最近距离。IPC 真正需要的是边界原语之间的距离，所以必须把参数限制在

$$
[0,1]
$$

里。

这也正是“为什么会退化”的来源：

- 如果最优解满足 $0<\gamma_1<1$ 且 $0<\gamma_2<1$，最近点都在线段内部，这是 EE
- 如果某个参数被卡在 $0$ 或 $1$，说明其中一条边上的最近点其实落在端点上，于是问题退化成 PE
- 如果两个参数都被卡在端点上，最近点对就是两个端点，于是退化成 PP

所以从优化角度看，PP / PE / EE 不是三个互相无关的问题，而是同一个边到边母问题在不同活跃约束集下的不同解型。

#### 0.2.5.1 EE 的闭式距离公式

当最近点真的落在两条边的内部时，边到边问题就是“线段内部点对”的最近距离。设两条边分别为

$$
\overline{ab},\qquad \overline{cd},
$$

并记方向向量

$$
u=b-a,\qquad v=d-c,\qquad w=a-c.
$$

则两条支撑直线上的点可写成

$$
a+\gamma_1 u,\qquad c+\gamma_2 v.
$$

若暂时先忽略线段端点限制，只求两条直线之间的最近点，则最优参数满足

$$
\begin{aligned}
(u\cdot u)\gamma_1 - (u\cdot v)\gamma_2 &= -u\cdot w,\\
(u\cdot v)\gamma_1 - (v\cdot v)\gamma_2 &= -v\cdot w.
\end{aligned}
$$

这两条方程和前面的点到边投影公式是完全同一个套路，只不过现在未知量从一个参数变成了两个参数。

先看两条支撑直线上的点：

$$
p(\gamma_1)=a+\gamma_1 u,\qquad
q(\gamma_2)=c+\gamma_2 v.
$$

我们希望这两个点之间的距离最小，也就是最小化

$$
\|p(\gamma_1)-q(\gamma_2)\|.
$$

和前面一样，为了方便求导，等价地最小化平方距离：

$$
\phi(\gamma_1,\gamma_2)
=
\|p(\gamma_1)-q(\gamma_2)\|^2.
$$

代入

$$
p(\gamma_1)-q(\gamma_2)
=
(a+\gamma_1 u)-(c+\gamma_2 v)
=
w+\gamma_1 u-\gamma_2 v,
$$

其中

$$
w=a-c,
$$

所以

$$
\phi(\gamma_1,\gamma_2)
=
\|w+\gamma_1 u-\gamma_2 v\|^2.
$$

现在分别对 $\gamma_1,\gamma_2$ 求偏导。

对 $\gamma_1$ 求偏导：

$$
\frac{\partial \phi}{\partial \gamma_1}
=
2u\cdot(w+\gamma_1 u-\gamma_2 v).
$$

最优点必须满足

$$
\frac{\partial \phi}{\partial \gamma_1}=0,
$$

因此

$$
u\cdot(w+\gamma_1 u-\gamma_2 v)=0.
$$

展开就是

$$
u\cdot w + (u\cdot u)\gamma_1 - (u\cdot v)\gamma_2 = 0,
$$

也就是

$$
(u\cdot u)\gamma_1 - (u\cdot v)\gamma_2 = -u\cdot w.
$$

同理，对 $\gamma_2$ 求偏导：

$$
\frac{\partial \phi}{\partial \gamma_2}
=
-2v\cdot(w+\gamma_1 u-\gamma_2 v).
$$

令其为零，得到

$$
v\cdot(w+\gamma_1 u-\gamma_2 v)=0.
$$

展开后就是

$$
v\cdot w + (u\cdot v)\gamma_1 - (v\cdot v)\gamma_2 = 0,
$$

也就是

$$
(u\cdot v)\gamma_1 - (v\cdot v)\gamma_2 = -v\cdot w.
$$

把这两条方程合在一起，就得到上面的 $2\times 2$ 线性系统。

这个系统的几何意义也值得记一下。设最短连线向量为

$$
r^\star = w+\gamma_1^\star u-\gamma_2^\star v.
$$

一阶最优条件

$$
u\cdot r^\star = 0,\qquad v\cdot r^\star = 0
$$

说明什么？说明在最优点处，连接两条直线上最近点的那条线段，必须同时垂直于两条直线的方向。也就是说：

> 两条直线最近点对之间的连线，是两条直线的公共法线。

这正是“直线到直线最近距离”的经典几何结论；上面的线性系统只是把这个几何条件写成代数形式。

解这个 $2\times 2$ 线性系统，就得到

$$
\boxed{
\gamma_1^\star=
\frac{(u\cdot v)(v\cdot w)-(v\cdot v)(u\cdot w)}
{(u\cdot u)(v\cdot v)-(u\cdot v)^2}
}
$$

$$
\boxed{
\gamma_2^\star=
\frac{(u\cdot u)(v\cdot w)-(u\cdot v)(u\cdot w)}
{(u\cdot u)(v\cdot v)-(u\cdot v)^2}
}
$$

如果这两个参数恰好满足

$$
0<\gamma_1^\star<1,\qquad 0<\gamma_2^\star<1,
$$

那么最近点都在线段内部，于是这就是真正的 EE case。此时最近距离为

$$
\boxed{
D_{EE}
=
\left\|
\big(a+\gamma_1^\star u\big)-\big(c+\gamma_2^\star v\big)
\right\|.
}
$$

如果解出来的某个参数跑出了区间 $[0,1]$，就说明最近点其实不在那条边的内部，而是被端点约束卡住了。这时问题就不再是 EE，而会自动退化到 PE 或 PP。

所以 EE 的闭式公式虽然看起来比 PE 更复杂，但逻辑其实完全一样：

- 先按“无限直线”求最优参数
- 再检查这些参数是否真的落在线段内部
- 若是，则得到 EE
- 若否，则说明活跃约束切换，问题退化成 PE / PP

于是“活跃约束”的解释完全类比：

- 如果
  $$
  0<\gamma_1<1,\qquad 0<\gamma_2<1,
  $$
  两个最近点都在线段内部，这是**真正的 EE**

- 如果某个 $\gamma_i$ 被卡到 $0$ 或 $1$，说明一条边上的最近点跑到了端点，问题就退化成**点-边**，也就是 PE

- 如果两个参数都被卡到端点上，最近点对变成两个端点之间的距离，也就是 PP

因此边到边距离的 case 分解就是：

1. 两条边的内部，对应 EE
2. 一条边的端点和另一条边的内部，对应 PE
3. 两个端点，对应 PP

#### 0.2.6 为什么实现里一定要显式分 case

到这里，活跃约束集的作用就很清楚了。

从数学上看，它告诉你：

- 最近点是在内部
- 还是在边上
- 还是在顶点上

从实现上看，这三种情况对应的是**不同的闭式距离公式、不同的梯度、不同的 Hessian**。所以代码里不能只写一个抽象的“点到三角形距离”，然后假装所有几何位置都一样；它必须先判断当前是哪种活跃约束集，再分发到 PP / PE / PT / EE 这些具体内核。

这就是为什么论文虽然写的是抽象的“原语对无符号距离”，而实现里往往要显式分成 PP、PE、PT、EE 多种 case。

### 0.3 线性轨迹与碰撞发生时刻

上一讲我们已经见过单步线性轨迹：

$$
\boxed{
x^\tau=(1-\tau)x^t+\tau x^{t+1},\qquad \tau\in[0,1].
}
$$

对于某个接触原语对 $k$，如果存在某个 $\tau^\star\in[0,1]$ 使得

$$
d_k(x^{\tau^\star})=0,
$$

就说明在这个时间步内发生了接触；如果进一步出现穿透，则会有一个时间段使得“应该为正的距离”被破坏。

因此连续碰撞检测（continuous collision detection, CCD）关心的不是

$$
d_k(x^t),\quad d_k(x^{t+1}),
$$

而是整个函数

$$
\tau\mapsto d_k(x^\tau).
$$

一个常用的观念是时间冲击时刻（time of impact, TOI）：

$$
\boxed{
\tau_{\text{TOI}}
=
\inf\{\tau\in[0,1]\mid \exists k,\ d_k(x^\tau)=0\}.
}
$$

如果我们把步长截断到 $\tau_{\text{TOI}}$ 之前，就能保证这一小步仍处在合法轨迹内部。

### 0.4 一个最小反例：为什么终态检查不够

设一条线段障碍非常细，而一个点从它一侧高速运动到另一侧。起点和终点都可能看起来“没有重合”，但在中间某个时刻会真实穿过障碍。

更抽象地说，下面这两个条件并不等价：

$$
d_k(x^t)>0,\qquad d_k(x^{t+1})>0
$$

与

$$
d_k(x^\tau)>0,\qquad \forall \tau\in[0,1].
$$

IPC 关心的是后者。这正是“trajectory accuracy（轨迹精度）”比“终态几何精度”更严格的地方。

### 0.5 公式速查表

本讲会频繁回到下面几条式子：

1. 点到平面的距离
   $$
   D_{\text{point-plane}}(p,\Pi)
   =
   \frac{|(p-a)\cdot ((b-a)\times(c-a))|}{\|(b-a)\times(c-a)\|}.
   $$

2. 点-三角形距离的约束优化形式
   $$
   D_{PT}(v_P,T)
   =
   \min_{\beta_1,\beta_2}
   \left\|
   v_P-\big(v_{T1}+\beta_1(v_{T2}-v_{T1})+\beta_2(v_{T3}-v_{T1})\big)
   \right\|.
   $$

3. 边-边距离的约束优化形式
   $$
   D_{EE}
   =
   \min_{\gamma_1,\gamma_2}
   \left\|
   v_{11}+\gamma_1(v_{12}-v_{11})
   -
   \big(v_{21}+\gamma_2(v_{22}-v_{21})\big)
   \right\|.
   $$

4. 线性时间轨迹
   $$
   x^\tau=(1-\tau)x^t+\tau x^{t+1}.
   $$

5. 时间冲击时刻
   $$
   \tau_{\text{TOI}}
   =
   \inf\{\tau\in[0,1]\mid \exists k,\ d_k(x^\tau)=0\}.
   $$

---

## 一、理论讲解

这一讲的主线可以概括为四个问题：

1. 接触约束到底约束的是什么对象，是一个时刻的构形，还是一整段轨迹
2. 为什么 IPC 选用无符号距离，而不是更常见的 signed distance
3. 为什么在三角网格表面上，只需要关心点-三角形和边-边两类基元对
4. 论文里说的 trajectory accuracy 到底在衡量什么

### 1.1 从“合法构形”到“合法轨迹”

在没有接触的弹性动力学里，我们求的是一个随时间变化的位移场。上一讲把一个时间步写成增量势能最小化之后，问题看起来只剩“找下一个位置”。

但一旦有接触，单独问“下一个位置在哪里”就不够了。

原因是：接触不是终点性质，而是路径性质。

如果两个物体在时刻 $t$ 没有穿透，在时刻 $t+1$ 也没有穿透，这并不自动意味着从 $x^t$ 走到 $x^{t+1}$ 的那条轨迹没有穿透。只要中间某个时刻发生交叉，整条时间步轨迹就已经不合法。

因此，接触模型首先不是一个“终态几何惩罚”，而是一个“轨迹 admissibility（可接受性）”定义。

### 1.2 为什么要用无符号距离

在刚体碰撞或静态几何处理里，我们经常会想到 signed distance。它的直觉很好：正表示在外部，负表示在内部，零表示接触。

但 IPC 面对的不是“一个点对一个固定闭合体”的简单情形，而是：

1. 物体本身在形变
2. 接触对可能是点-三角形，也可能是边-边
3. 障碍可能是余维对象，例如点障碍、线障碍、薄三角形障碍
4. 一个统一的全局法向和“内外”方向未必天然存在

在这种情况下，signed distance 往往会带来额外的表示歧义，而 unsigned distance 永远是明确的：它只问“两者有多近”，不问“谁在谁里面”。

更重要的是，IPC 需要的 admissibility 是“非交叉轨迹”的精确定义。对于这个目标，距离是否带符号不是核心；核心是距离是否在所有时间上都保持正值。

于是论文采用的核心约束是：

$$
\boxed{
d_k(x(t))>0,\qquad
\forall t,\ \forall k\in C,
}
$$

其中 $k$ 枚举所有需要检查的表面原语对。

这里“表面原语对”是一个非常核心、但又很容易被一带而过的术语。

先说“原语”（primitive）是什么意思。对三角网格表面来说，最基本的几何部件只有两类：

- 顶点（vertex）
- 边（edge）
- 三角形面片（triangle face）

它们之所以叫 primitive，就是因为它们是表面几何里最基础、不可再拆的离散单元。所谓“表面原语对”，就是从两个物体的表面上，或者同一个物体的表面上，取出一对可能发生接触的基础几何对象来做距离检查。

例如，下面这些都可以叫原语对：

- 一个顶点和一个三角形
- 一条边和另一条边
- 一个顶点和一个顶点
- 一个顶点和一条边

不过 IPC 并不会把所有类型都当成独立母问题处理。它真正重点检查的是两类：

1. 点-三角形原语对（vertex-face, VF / PT）
2. 边-边原语对（edge-edge, EE）

原因是：对三角网格表面来说，任意可能的最近接触见证对，最后都可以归结到这两类母问题里；点-点和点-边只是它们在不同 active set 下的退化情况。

所以这里的

$$
\forall k\in C
$$

可以更具体地理解成：

> 对所有需要监测的点-三角形对和边-边对，都要求它们的无符号距离在整个时间步里保持正值。

再举一个最小例子。假设物体 A 上有一个顶点 $v_i$，物体 B 上有一个三角形 $(f_j)$。那么

$$
k=(v_i,f_j)
$$

就是一个表面原语对；对应约束值就是它们的距离

$$
d_k(x)=D_{PT}(v_i,f_j).
$$

再比如，若物体 A 上有一条边 $(e_p)$，物体 B 上有一条边 $(e_q)$，那么

$$
k=(e_p,e_q)
$$

就是另一个表面原语对；对应约束值就是

$$
d_k(x)=D_{EE}(e_p,e_q).
$$

因此这里的索引 $k$ 不是在枚举“节点编号”或“接触点编号”，而是在枚举：

> 哪一对表面几何原语，需要在当前构形和当前时间步里接受距离检查。

这也是为什么后面代码里会有 active set、constraint set、`MMCVID` 这类数据结构：它们本质上都在存“当前需要关注的原语对列表”。

这里还要特别澄清一个很自然的问题：**是不是要把所有表面原语对全部枚举出来？**

从理论表述上看，约束集合 $C$ 确实可以理解成“所有需要保持正距离的相关原语对”。但在实际实现里，几乎不会在每一步都把所有可能原语对完整枚举并逐一精确处理，因为这样代价太高。

实际做法通常分成两层：

1. 先用 broad phase / 空间近邻筛选，找出“可能接近”的候选原语对
2. 再只对这些候选对做精确距离、CCD、barrier 和 Hessian 计算

所以更准确的理解应该是：

> 理论上约束是对所有相关原语对写的；实现上真正被显式枚举和计算的，通常只是当前活跃或足够接近的那一小部分原语对。

这也就是为什么后面你会看到 `activeSet`、`MMActiveSet`、`constraintSetPT`、`constraintSetEE` 这些名字：它们存的不是“原语对全集”，而是“当前需要重点处理的原语对候选集”。

### 1.3 为什么只需要点-三角形和边-边

这一点在 §0.2 已经从最近点问题角度铺垫过了，这里只把结论重新收束成 IPC 真正需要的建模对象。

当表面由三角网格构成时，潜在的最小接触见证对可以归结为两种母问题：

1. 一个顶点接触某个三角形面片
2. 两条边彼此接触

这并不是说点-点或点-边不会出现，而是说它们都已经包含在这两类母问题内部：它们只是前两类距离优化在不同活跃约束集下的退化情形。

例如：

1. 点到三角形的最近点若落在顶点，就退化成点-点
2. 点到三角形的最近点若落在边内部，就退化成点-边
3. 边到边的最近点若落在两边内部，才是“真正的”边-边
4. 边到边的最近点若有一端落在端点，就会退化成点-边或点-点

因此，从数学上看，点-三角形和边-边是母问题，点-点与点-边只是它们的子 case。

### 1.4 点-三角形距离的优化定义

这一节不再重复 §0.2.1–§0.2.4 的全部直觉解释，而是把后面要反复调用的母问题定义和内部 case 结论集中列出来。

设点为 $v_P$，三角形为 $T=(v_{T1},v_{T2},v_{T3})$。其无符号距离定义为

$$
\boxed{
D_{PT}(v_P,T)
=
\min_{\beta_1,\beta_2}
\left\|
v_P-\big(v_{T1}+\beta_1(v_{T2}-v_{T1})+\beta_2(v_{T3}-v_{T1})\big)
\right\|
}
$$

满足

$$
\beta_1\ge 0,\qquad
\beta_2\ge 0,\qquad
\beta_1+\beta_2\le 1.
$$

它的几何意义就是“点到三角形上任一点的最近欧氏距离”；而从优化角度看，它统一包含了三种解型。正如 §0.2 已经说明的，不同的活跃约束集会自动对应不同的闭式距离公式：

1. 无约束活跃：最近点在三角形内部，对应 PT
2. 一个约束活跃：最近点落在一条边的内部，对应 PE
3. 两个约束活跃：最近点落在某个顶点，对应 PP

当最近点在三角形内部时，它的距离就是点到三角形平面的无符号距离：

$$
\boxed{
d_{PT}
=
\frac{|(v_P-v_{T1})\cdot((v_{T2}-v_{T1})\times(v_{T3}-v_{T1}))|}
{\|(v_{T2}-v_{T1})\times(v_{T3}-v_{T1})\|}
}
$$

### 1.5 边-边距离的优化定义

同样地，这里把 §0.2.5–§0.2.5.1 的结果压缩成后面代码和 barrier 推导会直接使用的形式。

设第一条边为 $(v_{11},v_{12})$，第二条边为 $(v_{21},v_{22})$。其无符号距离定义为

$$
\boxed{
D_{EE}
=
\min_{\gamma_1,\gamma_2}
\left\|
v_{11}+\gamma_1(v_{12}-v_{11})
-
\big(v_{21}+\gamma_2(v_{22}-v_{21})\big)
\right\|
}
$$

满足

$$
0\le \gamma_1\le 1,\qquad
0\le \gamma_2\le 1.
$$

若最优参数都落在线段内部，就得到真正的 EE case；这时距离就是两条支撑直线之间的平行平面距离：

$$
\boxed{
d_{EE}
=
\frac{|(v_{11}-v_{21})\cdot((v_{12}-v_{11})\times(v_{22}-v_{21}))|}
{\|(v_{12}-v_{11})\times(v_{22}-v_{21})\|}
}
$$

而一旦某个参数被端点约束卡住，问题就会像 §0.2.5 讨论的那样退化成 PE 或 PP。

所以“无符号距离函数 $d_k(x)$”的真实含义并不是某个单一解析式，而是：

1. 先根据当前相对几何位置判断哪个约束子集活跃
2. 再应用该子域里有效的闭式公式

### 1.6 轨迹精度：为什么只看终态一定不够

假设一个顶点在时刻 $t$ 位于三角形一侧，在时刻 $t+1$ 也位于三角形一侧。听起来似乎没有问题，但如果它在这两个时刻之间先穿过三角形、再回到同一侧，那么终态检查仍会给出“安全”的错觉。

这说明：

$$
d_k(x^t)>0,\quad d_k(x^{t+1})>0
$$

只是两个采样点的合法性；

而

$$
\boxed{
d_k(x^\tau)>0,\qquad \forall \tau\in[0,1]
}
$$

才是整条时间步轨迹的合法性。

这就是论文所谓 trajectory accuracies 的第一层含义：不是近似碰撞时刻，不是近似终态，而是要对整条离散轨迹负责。

### 1.7 admissible set 的闭包为什么不是“把大于号换成大于等于号”

论文对 admissible trajectory 的定义非常精细。它先定义交叉自由轨迹集合，然后取其闭包。这个做法是为了把“刚好接触但不穿透”的极限轨迹纳入合法集合。

关键点在于：对无符号距离而言，单纯写

$$
d(p,q)\ge 0
$$

没有任何信息，因为无符号距离本来就总是非负。

真正区分“接触”和“穿过去”的，不是这个点值不等式，而是轨迹是否可以被任意小扰动成一条完全无交叉的轨迹。

一个经典例子是点朝平面运动：

1. 如果它只是碰到平面后又折返，那么做一个足够小的扰动就可以让整条轨迹完全不碰到平面，所以这是 admissible 的极限情况
2. 如果它真正穿过了平面，那么任意小扰动都无法把穿越改造成完全无交叉轨迹，所以它不属于 admissible set

因此 admissibility 是一个关于轨迹邻域结构的拓扑概念，而不只是一个逐点代数不等式。

### 1.8 论文给出的五个轨迹精度标准

Section 2.1 给出了一条“离散接触轨迹是否准确”的判断清单，共五项：

1. admissibility：整条轨迹无交叉
2. discrete momentum balance：离散动量平衡成立
3. positivity：接触力大小非负，只能推不能拉
4. injectivity：单元保持正体积，不发生翻转
5. complementarity：只有真正贴近接触时才允许存在接触力

其中第 2 项上一讲已经从增量势能和最优性条件角度讲过，这一讲新增的是第 1、3、5 项所依赖的几何定义。

论文把离散的 $\epsilon$-complementarity 写成

$$
\boxed{
\lambda_k \max(0,d_k(x)-\epsilon)=0,\qquad \forall k\in C.
}
$$

它的含义是：

1. 如果某个接触对距离明显大于 $\epsilon$，那对应的接触力必须为零
2. 如果某个接触对有非零接触力，那么它们的距离必须已经被压到 $\epsilon$ 附近

这不是经典严格互补条件的原样照搬，而是一个离散数值版本：允许在用户可控的 $\epsilon$ 邻域里逼近接触。

### 1.9 Figure 2 想表达的不是“碰撞很复杂”，而是“碰撞有余维和非光滑”

Figure 2 的关键不是视觉冲击，而是建模难点：

1. 左图是薄体碰到余维三角障碍
2. 右图是软球落到点障碍阵列

这类场景说明，接触对未必发生在两个厚实体边界之间；它可能发生在点、边、面这些不同维度的原语之间。

一旦如此，“用某个局部法向做线性 gap 约束”就容易失效，因为接触类型会切换、法向会跳变、局部线性化的有效域会很小。

IPC 的应对方式是：先把几何 admissibility 精确定义到原语对的无符号距离上，再用连续碰撞检测保证每一次迭代步都不越界。

### 1.10 本讲结论

到这里，本讲最核心的认识应该已经明确：

1. 接触不是终态约束，而是整段线性轨迹上的约束
2. 约束对象不是一个模糊的“物体间距离”，而是所有相关表面原语对的无符号距离
3. 点-点和点-边不是独立母问题，而是点-三角形和边-边母问题的退化 case
4. 真正困难之处不只在“定义距离”，还在“在每一步优化和线搜索时始终保持这条轨迹合法”

下一讲会继续回答一个自然问题：既然我们已经有了 $d_k(x)>0$ 的几何约束，为什么 IPC 最后没有走传统约束优化，而是走向 barrier 方法？

---

## 二、代码架构与公式对应

这一节开始把上面的几何对象落到代码里。第 6 讲有一个明显特点：syllabus 指定的三个关键文件里，两个主要是接口，一个主要是声明。也就是说，这一讲的重点不是“某个单独函数的几十行实现”，而是“整个接触几何子系统怎样把理论拆成接口、原语编码和具体求值”。

### 2.1 系统架构总览

可以先把相关模块关系压缩成一张文字图：

```text
Config / Optimizer
    |
    | 读取 ccdMethod, constraintType, dHat
    v
CollisionObject<dim>      SelfCollisionHandler<dim>
    |                           |
    | 抽象 mesh-object 接口     | 处理 self-collision
    v                           v
MeshCO<dim>                MMCVID active set
    |                           |
    | 调用距离内核与 CCD        | 调用距离内核与 CCD
    +-----------+---------------+
                |
                v
      MeshCollisionUtils.hpp
      PP / PE / PT / EE
      d, grad, Hessian, dType
                |
                v
          CCDUtils.hpp/.cpp
      TOI bisection / method wrappers
```

这张图对应前面理论的四个层次：

1. 上层求解器只知道“我需要一个合法步长”和“我需要当前 active set 的距离、梯度、Hessian”
2. 中间层碰撞对象接口决定“自碰撞”和“物体-障碍碰撞”怎样统一成一套协议
3. 底层距离内核决定当前原语对到底属于 PP、PE、PT 还是 EE
4. CCD 层负责把“轨迹合法”变成可计算的 TOI 或可行步长

### 2.2 `CollisionConstraints.hpp`：旧式约束代理的总入口

这一文件先给出了一个重要枚举：

```cpp
14  enum CollisionConstraintType {
15      VOLUME,             // 对应 §1.9: 定向体积类代理约束
16      GRAPHICS,           // 对应 §1.2: 经典图形学距离/法向代理
17      NONSMOOTH_NEWMARK,  // 对应 §1.9: 历史上的时空约束变体
18      GAP_FUNCTION,       // 对应 §1.2: gap function 路线
19      CMR,                // 对应 §1.9: constraint manifold refinement
20      VERSCHOOR,          // 对应 §1.9: 另一类几何代理
21      STIV                // 对应 §1.9: space-time interference volume
22  };
```

这段代码很值得注意，因为它说明 IPC 仓库并不只保留了“最终论文里的 barrier 路线”，还把许多对照方法、历史代理约束和 QP/SQP 分支都留在了一套统一接口下。

这里很容易误解成“这些是不是不同的碰撞检测算法”。更准确的说法是：

> 它们主要不是不同的 **CCD 方法**，而是不同的 **接触约束建模/碰撞响应约束函数**。

也就是说，它们回答的问题不是“怎样检测什么时候会撞上”，而是：

> 一旦我已经知道某个原语对需要施加接触约束，我要用什么数学函数来写这个约束值 $c(x)$？

这一点可以从代码接口上直接看出来：`compute_collision_constraint(...)` 的输入里同时有

- `constraintType`
- `toi`
- `is_edge_edge`

其中：

- `toi` 和后面的 `ccdMethod` 属于“轨迹检测/时间冲击时刻”这一层
- `constraintType` 属于“约束函数长什么样”这一层

换句话说：

- **CCD 方法** 负责回答：这一时间步里会不会撞？最早什么时候撞？
- **CollisionConstraintType** 负责回答：我要怎样把接触写成一个可优化、可线性化、可求梯度/Hessian 的约束函数？

因此这两个概念不要混在一起。

如果只抓最粗的直觉，这几个枚举大致可以这样理解：

- `VOLUME`：用四点构成的有向体积当作“不翻过去/不穿过去”的代理约束
- `GRAPHICS`：经典图形学里的法向距离型代理约束
- `GAP_FUNCTION`：计算力学里常见的 gap function 思路
- `NONSMOOTH_NEWMARK`：较早时空离散碰撞约束的一类变体
- `CMR`：constraint manifold refinement 路线
- `VERSCHOOR`：Verschoor 与 Jalba 提出的时空约束变体
- `STIV`：space-time interference volume，直接对时空干涉体积建约束

所以最准确的一句话是：

> 它们不是“不同的碰撞检测方法”本身，而是“不同的接触约束/碰撞响应建模方法”。

这一点也能从 `CollisionConstraints.cpp` 看出来：不同 `constraintType` 会分发到不同的 `compute_*_constraint(...)` 内核，而 CCD 则在别的模块中单独处理。

为了避免把这两个层次混淆，可以记成：

- `ccdMethod`：怎么找碰撞发生时刻
- `constraintType`：怎么写碰撞约束函数

如果把这份仓库放回 IPC 论文主线来看，这些 `constraintType` 也可以近似理解成一组 baseline / alternative formulations：

- 对第 6 讲和论文主线来说，真正要抓住的是 `unsigned distance + CCD + barrier-IP`
- 而 `CollisionConstraintType` 里的这些选项，更多是在保留历史路线、约束式方法和文献中的对照建模方式

不过也不要把它们理解成“随便留着的旧代码”。像 `VERSCHOOR`、`STIV` 这类方法本身也是文献中认真提出过的时空接触约束路线，只是对 IPC 这篇论文的最终主线而言，它们不是被选中的那一条。

所以最稳妥的理解是：

> 对 IPC 主线来说，这些可以看成对照组、baseline 或历史路线；  
> 它们说明作者比较过多种接触约束建模方式，而论文最终主线选择了 unsigned-distance barrier 这一套。

这里还可以再把一个更大的分类讲清楚：**barrier 方法**和**约束方法**本身就是两条不同路线。

最短地区分：

- **约束方法**：直接把不穿透写成显式约束，比如
  $$
  c_k(x)\ge 0
  $$
  然后去解一个带约束优化问题，或在线性化后解 QP / SQP

- **barrier 方法**：不把约束单独留在外面，而是把它变成目标函数里的障碍项，例如
  $$
  E(x)+\kappa\sum_k b(d_k(x))
  $$
  距离越接近零，barrier 越大，从而把解“挡”在可行域内部

所以它们的差别不是小实现细节，而是建模层面的差别：

- 约束方法：约束是问题的一部分
- barrier 方法：约束被改写成目标函数中的无穷势垒

对这份仓库来说，可以把分类整理成：

1. **constraint-based 路线**  
   对应 `CollisionConstraintType` 这一组方法。它们在问的是：  
   “如果我要做显式接触约束，那么约束函数 $c(x)$ 应该选哪一种？”

2. **barrier-IP 路线**  
   这是 IPC 论文主线。它在问的是：  
   “我不用显式约束，而是用 unsigned distance $d_k(x)$ 构造 barrier energy，该怎样保证整个时间步都不穿透？”

因此你可以把这一段最简洁地记成：

> `CollisionConstraintType` 主要属于约束法家族；  
> `unsigned distance + CCD + barrier` 才是 IPC 论文主线采用的方法。

紧接着的总入口函数是：

```cpp
44  void compute_collision_constraint(
45      const Eigen::Vector3d& v0_t0, const Eigen::Vector3d& v1_t0,
46      const Eigen::Vector3d& v2_t0, const Eigen::Vector3d& v3_t0,
47      const Eigen::Vector3d& v0_t1, const Eigen::Vector3d& v1_t1,
48      const Eigen::Vector3d& v2_t1, const Eigen::Vector3d& v3_t1,
49      const CollisionConstraintType constraintType, bool is_edge_edge,
50      double toi, double& c);
```

它直接暴露了三个第 6 讲最关心的量：

1. `t0` 到 `t1` 的起止位置：对应 §0.3 的线性轨迹
2. `is_edge_edge`：对应 §1.3 的原语类型切换
3. `toi`：对应 §0.3 的 time of impact

不过要特别分清一件事：这个文件里的 `CollisionConstraintType` 主要服务于约束式 QP/SQP 路线中的“代理约束函数”，而论文主线里的 $d_k(x)$ 是用于 barrier-IP 的无符号距离模型。两者相关，但不是一回事。

### 2.3 `CollisionObject.h`：接触几何的抽象接口

`CollisionObject<dim>` 是第 6 讲最重要的架构文件之一。它把“碰撞对象应该提供什么能力”定义成虚接口。

最核心的一段是：

```cpp
43  virtual void updateConstraints_QP(const Mesh<dim>& mesh,
44      const std::vector<int>& activeSet,
45      std::vector<Eigen::Triplet<double>>& A_triplet,
46      Eigen::VectorXd& l) const = 0;

127 virtual void leftMultiplyConstraintJacobianT(const Mesh<dim>& mesh,
128     const std::vector<int>& activeSet,
129     const Eigen::VectorXd& input,
130     Eigen::VectorXd& output,
131     double coef = 1.0) const = 0;

137 virtual void augmentIPHessian(const Mesh<dim>& mesh,
138     const std::vector<int>& activeSet,
139     LinSysSolver<Eigen::VectorXi, Eigen::VectorXd>* mtr_incremental,
140     double dHat, double coef = 1.0, bool projectDBC = true) const = 0;
```

这三类接口分别对应：

1. 约束式方法需要的线性约束更新
2. barrier 或约束方法都需要的 Jacobian 转置乘向量
3. barrier-IP 在 Newton 法里需要的 Hessian 增量装配

而和“轨迹精度”直接相关的接口在后面：

```cpp
151 virtual bool updateActiveSet_QP(
152     const Mesh<dim>& mesh,
153     const Eigen::VectorXd& searchDir,
154     const CollisionConstraintType constraintType,
155     std::vector<MMCVID>& activeSet,
156     const ccd::CCDMethod ccdMethod,
157     const double eta = 0,
158     const double ccd_tol = 1e-6) { return false; };

274 virtual void largestFeasibleStepSize_CCD(const Mesh<dim>& mesh,
275     const SpatialHash<dim>& sh, const Eigen::VectorXd& searchDir,
276     double slackness, double& stepSize) {}

298 virtual void largestFeasibleStepSize_exact(const Mesh<dim>& mesh,
299     const SpatialHash<dim>& sh,
300     const Eigen::VectorXd& searchDir,
301     ccd::CCDMethod method,
302     const std::vector<std::pair<int, int>>& constraintSet,
303     double& stepSize) {}
```

这里的设计含义非常清楚：

1. 上层只提供当前搜索方向 `searchDir`
2. 碰撞子系统负责判断这个方向能走多远仍不穿透
3. 采用哪种 CCD 算法由 `ccdMethod` 决定

再往后看 distance-based IP 的入口：

```cpp
323 virtual void computeConstraintSet(const Mesh<dim>& mesh,
324     double dHat, std::vector<int>& constraintSet) const
325 {
326     std::vector<int> isActive(mesh.SVI.size(), 0);
...
336         evaluateConstraint(mesh, vI, d);
337         if (d < dHat) {
338             isActive[svI] = 1;
339         }
```

这段默认实现已经在暗示一个重要事实：代码世界里的“接近接触”不是由某个抽象集合决定的，而是由一个阈值 `dHat` 和当前距离值 `d` 直接裁出来的 active set。

这里可以顺手把 `activeSet` 和 `MMActiveSet` 的区别也讲清楚，因为第一次读 `Optimizer` 时这两个名字很容易混。

最直观的理解是：

- `activeSet`：给“普通碰撞对象”用的活跃约束列表
- `MMActiveSet`：给“网格-网格 / 自碰撞”用的活跃原语对列表

它们的差别，主要体现在“一个约束条目到底需要记录多少信息”。

#### 一个最小例子

假设场景里有一个解析平面障碍物，比如地面

$$
y=0.
$$

如果某些顶点靠近这个平面，那么对这个碰撞对象来说，一个约束通常只需要记住：

> 是哪个顶点正在和这个平面形成接触约束。

所以这类 active set 完全可以写成

```cpp
activeSet[0] = {3, 10, 25};
```

意思就是：

- 顶点 3 需要和这个平面做距离检查
- 顶点 10 也需要
- 顶点 25 也需要

这里一个 `int` 就够了，因为“另一侧是谁”已经固定了，就是这个碰撞对象本身。

但如果现在不是“顶点 vs 平面”，而是“一个网格 vs 另一个网格”，或者“网格自碰撞”，情况就完全不同了。一个接触约束必须说明：

- 是哪个顶点
- 对哪个三角形
- 或是哪两条边
- 以及当前是不是退化成 PP / PE / PT / EE 中的哪一种

这时单个整数就远远不够了，所以必须用 `MMCVID` 这种四元组编码。

例如，一个点-三角形原语对可以长成

```cpp
MMActiveSet[coI].emplace_back(-7, 12, 18, 23);
```

直观上可以把它读成：

- 顶点 7
- 正在和三角形 `(12,18,23)`
- 构成一个需要检查的点-三角形原语对

而一个边-边原语对可能长成

```cpp
MMActiveSet[coI].emplace_back(4, 9, 20, 21);
```

这时它表示的是：

- 边 `(4,9)`
- 和边 `(20,21)`
- 构成一个边-边接触原语对

所以一句话总结就是：

> `activeSet` 更像“这几个点要和这个障碍物算距离”；  
> `MMActiveSet` 更像“这几对网格原语彼此要算距离”。

### 2.4 `MMCVID`：原语对在代码里的编码方式

理论里我们写的是“原语对 $k$”，但程序里必须有一个可哈希、可排序、可携带退化信息的离散标识。IPC 用的是 `MMCVID`：

```cpp
24  class MMCVID {
25  public:
26      std::array<int, 4> data;
```

单看这三行看不出门道，真正关键在于这些整数的位置语义。

看 `SelfCollisionHandler::evaluateConstraint()` 的分发就很清楚了：

```cpp
41  if (MMCVIDI[0] >= 0) {
42      // edge-edge
43      d_EE(..., val);
44  } else {
45      // point-triangle and degenerate edge-edge
48      if (MMCVIDI[2] < 0) {
49          // PP
50          d_PP(..., val);
52      } else if (MMCVIDI[3] < 0) {
53          // PE
54          d_PE(..., val);
56      } else {
57          // PT
58          d_PT(..., val);
```

也就是说，这个四元组不只是“存四个顶点编号”：

1. 第一个位置是否为负，决定了当前 pair 是 EE 还是“点对某个 simplex”
2. 第三个、第四个位置是否为负，进一步区分 PP、PE、PT 退化情形
3. 同一个抽象的原语对距离，在代码里其实已经被展平成一个带 case 信息的离散状态

这正是 §1.4 和 §1.5 里“活跃约束集决定闭式公式”的直接程序化结果。

### 2.5 `MeshCollisionUtils.hpp`：距离内核实际返回的是平方距离

这一点是第 6 讲必须明确指出的一个实现差异。

点-三角形闭式内核写成：

```cpp
685 inline void d_PT(const Eigen::RowVector3d& v0,
686     const Eigen::RowVector3d& v1,
687     const Eigen::RowVector3d& v2,
688     const Eigen::RowVector3d& v3,
689     double& d)
690 {
691     Eigen::RowVector3d b = (v2 - v1).cross(v3 - v1);
692     double aTb = (v0 - v1).dot(b);
693     d = aTb * aTb / b.squaredNorm();
694 }
```

边-边闭式内核写成：

```cpp
1287 inline void d_EE(const Eigen::RowVector3d& v0,
1288     const Eigen::RowVector3d& v1,
1289     const Eigen::RowVector3d& v2,
1290     const Eigen::RowVector3d& v3,
1291     double& d)
1292 {
1293     Eigen::RowVector3d b = (v1 - v0).cross(v3 - v2);
1294     double aTb = (v2 - v0).dot(b);
1295     d = aTb * aTb / b.squaredNorm();
1296 }
```

如果和 §1.4、§1.5 的理论公式对照，就会发现这里少了绝对值和平方根，因此这两个函数返回的其实是

$$
D_{PT}^2,\qquad D_{EE}^2,
$$

不是原始距离 $D_{PT},D_{EE}$。

这不是偶然。`Optimizer.cpp` 里对 `dHat` 的初始化也明确按平方距离处理：

```cpp
274 dHatEps = 1.0e-3;
278 dHat = dHatEps * dHatEps;
280 dHat *= bboxDiagSize2;
...
3120 json << "\"dhat_squared\":" << dHat << ",\n";
```

因此，本仓库里很多地方的“距离阈值”其实是平方距离阈值。这也是为什么 barrier 内核、active set 筛选和导数公式都能在不显式开根号的前提下保持一致。

这个差异在阅读论文时必须时时记住：

1. 论文记号通常写 $d_k(x)$，偏向“真实距离”
2. 代码主路径大量使用的是 $d_k(x)^2$

### 2.6 `dType_PT` 与 `dType_EE`：active set 在代码里的离散化

理论上我们说“当前最近点落在内部、边上还是顶点上”。代码里则需要一个明确 case 编号。

对于点-三角形，`dType_PT()` 负责做这个判断：

```cpp
2160 inline int dType_PT(const Eigen::RowVector3d& v0,
...
2175     if (...) {
2176         return 3; // PE v1v2
2183         return 4; // PE v2v3
2191         return 5; // PE v3v1
2195         return 0; // PP v1
2198         return 1; // PP v2
2201         return 2; // PP v3
2205         return 6; // PT
```

这和 §1.4 的数学叙述是一一对应的：

1. `0,1,2`：最近点落在三个顶点之一，对应 PP
2. `3,4,5`：最近点落在三条边之一，对应 PE
3. `6`：最近点落在三角形内部，对应 PT

对于边-边，`dType_EE()` 和后续分发更直接：

```cpp
2333 switch (dType_EE(v0, v1, v2, v3)) {
2334 case 0: { d_PP(v0, v2, d); break; }
2339 case 1: { d_PP(v0, v3, d); break; }
2344 case 2: { d_PE(v0, v2, v3, d); break; }
2349 case 3: { d_PP(v1, v2, d); break; }
2354 case 4: { d_PP(v1, v3, d); break; }
2359 case 5: { d_PE(v1, v2, v3, d); break; }
2364 case 6: { d_PE(v2, v0, v1, d); break; }
2369 case 7: { d_PE(v3, v0, v1, d); break; }
2374 case 8: { d_EE(v0, v1, v2, v3, d); break; }
```

因此边-边 case 的含义是：

1. `0-4`：端点-端点最近，对应 PP
2. `2,5,6,7`：端点-边最近，对应 PE
3. `8`：内部-内部最近，对应 EE

这就是“一个抽象的距离函数，在实现里被展开为一组按 active set 切换的闭式分支”。

### 2.7 active set 构造：当前几何位置决定当前距离公式

`SelfCollisionHandler::computeConstraintSet()` 把上述 `dType` 真正用起来了。点-三角形分支里：

```cpp
2232 case 5: {
2233     d_PE(mesh.V.row(vI), mesh.V.row(sfVInd[2]), mesh.V.row(sfVInd[0]), d);
2234     if (d < dHat) {
2235         constraintSetPT[svI].emplace_back(-vI - 1, sfVInd[2], sfVInd[0], -1);
2236     }
2237     break;
2238 }

2240 case 6: {
2241     d_PT(mesh.V.row(vI), mesh.V.row(sfVInd[0]), mesh.V.row(sfVInd[1]), mesh.V.row(sfVInd[2]), d);
2242     if (d < dHat) {
2243         constraintSetPT[svI].emplace_back(-vI - 1, sfVInd[0], sfVInd[1], sfVInd[2]);
2244     }
```

边-边分支里：

```cpp
2300 int dtype = dType_EE(...);
...
2316 case 0: { d_PP(..., d); ... }
2332 case 2: { d_PE(..., d); ... }
2364 case 6: { d_PE(..., d); ... }
2380 case 8: {
2381     d_EE(..., d);
2382     if (d < dHat) {
2383         ...
2387         constraintSetEE[eI].emplace_back(meshEI.first, meshEI.second, meshEJ.first, meshEJ.second);
```

这里有两个非常关键的实现思想：

1. active set 不是“所有可能接触对”的全集，而是“当前距离小于阈值 `dHat` 的原语对”
2. 每个 active 对不仅知道自己是谁，还知道当前应使用哪一个距离闭式公式

换句话说，距离状态并不是计算 barrier 时临时现想的；它在 active set 构造阶段就已经被离散化并缓存进 `MMCVID` 了。

### 2.8 近似平行边：第 6 讲提前埋下的一个难点

边-边 case 里还有一段很值得注意：

```cpp
2304 double EECrossSqNorm, eps_x;
2305 computeEECrossSqNorm(..., EECrossSqNorm);
2306 compute_eps_x(..., eps_x);
2308 int add_e = (EECrossSqNorm < eps_x) ? -eJ - 2 : -1;
2309 // == -1: regular,
2310 // <= -2 && >= -mesh.SFEdges.size()-1: nearly parallel PP or PE,
2311 // <= -mesh.SFEdges.size()-2: nearly parallel EE
```

这说明仓库作者非常清楚“平行或近似平行边”是一个特殊退化区。这里先把这类信息编码进 active set，后面 barrier、mollifier 和 Hessian 稳定化还会继续利用它。

为什么平行边会变成退化 case？核心原因是：标准 EE case 默认假设“两条边的内部最近点对是唯一且稳定的”。而一旦两条边平行或近似平行，这个假设就会失效。

几何上看，普通 EE 情形里，连接最近点对的那条线段会同时垂直于两条边方向；但如果两条边平行，那么可能会出现：

- 最近点对不再唯一
- 一整段点对都具有相同距离
- “公共法线”方向不再稳定

所以原本干净的“内部-内部最近点”结构会塌成一个更平的退化集合。

代数上看，前面 EE 闭式公式中的分母是

$$
(u\cdot u)(v\cdot v)-(u\cdot v)^2,
$$

它其实正好等于

$$
\|u\times v\|^2.
$$

因此：

- 如果两条边完全平行，那么 $u\times v=0$
- 分母就变成 0，闭式公式失效
- 如果只是近似平行，那么分母会非常小，数值上就会很不稳定

微分层面的问题更严重。IPC 不只需要距离值，还需要梯度和 Hessian；而在平行附近，最近点类型很容易在 EE、PE、PP 之间来回切换。于是：

- active set 变得不稳定
- 梯度会跳
- Hessian 更容易变坏

所以这里说“平行边是退化区”，不是单纯说“代码里单独处理一下更保险”，而是因为：

> 平行或近似平行会让 EE case 的唯一性、闭式公式和导数稳定性同时出问题。

这也正是为什么代码用

$$
\texttt{EECrossSqNorm}=\|u\times v\|^2
$$

去检测它是否足够小：本质上就是在判断“两条边是不是平行或近似平行”。

这也正好对应论文后文关于 parallel edge-edge nondifferentiability 的讨论。第 6 讲先知道这件事存在即可；真正的 smoothing/mollifier 会在后面的 lecture 里展开。

### 2.9 `CCDUtils.hpp/.cpp`：把轨迹合法性变成 TOI 计算

`CCDUtils.hpp` 给出的接口非常干净：

```cpp
14 static constexpr double DEFAULT_CCD_TOLERANCE = 1e-6;
...
57 bool vertexFaceToIBisection(
58     const Eigen::Vector3d& v_t0,
59     const Eigen::Vector3d& f0_t0,
...
66     const ccd::CCDMethod ccdMetod,
67     double& toi,
68     double eps_t = 1e-3);

70 bool edgeEdgeToIBisection(
71     const Eigen::Vector3d& ea0_t0,
...
79     const ccd::CCDMethod ccdMetod,
80     double& toi,
81     double eps_t = 1e-3);
```

这里直接把 §0.3 的几何对象写成了函数签名：

1. 起点构形 `*_t0`
2. 终点构形 `*_t1`
3. CCD 方法类型
4. 输出 `toi`

对应实现里，二分求 TOI 的逻辑更直白：

```cpp
168 bool colliding = ccd::vertexFaceCCD(..., ccdMetod);
172 if (!colliding) {
173     return false;
174 }

176 double t0 = 0, t1 = 1;
177 while (abs(t1 - t0) > eps_t) {
178     double t = (t0 + t1) / 2;
...
184     colliding = ccd::vertexFaceCCD(... up to t ..., ccdMetod);
189     if (colliding) {
190         t1 = t;
191     } else {
192         t0 = t;
193     }
195 }
196 toi = t0; // conservative answer
```

边-边版本完全同理，只是把 `vertexFaceCCD` 换成 `edgeEdgeCCD`。

最后一行 `toi = t0` 非常关键，因为它说明这里取的是保守可行解：宁愿稍微早停，也不要跨过第一次接触时刻。

### 2.10 真正的 CCD 分流发生在 `MeshCO.cpp` 和 `SelfCollisionHandler.cpp`

虽然 skill 指定的关键文件是接口，但真正的“用哪种 CCD 算法”和“对哪些原语对做 CCD”发生在实现文件里。

以 `MeshCO.cpp` 的点-三角形分支为例：

```cpp
2863 switch (ccdMethod) {
2864 case ccd::CCDMethod::FLOATING_POINT_ROOT_FINDER: {
2865     intersects = CTCD::vertexFaceCTCD(..., eta, toi);
2866     break;
2867 }
2878 case ccd::CCDMethod::TIGHT_INCLUSION: {
2879 #ifdef IPC_WITH_TIGHT_INCLUSION
2881     intersects = inclusion_ccd::vertexFaceCCD_double(..., eta, toi, ...);
2899     break;
2900 #else
2901     ...
2903 #endif
2904 }
2905 default:
2906     intersects = vertexFaceToIBisection(..., ccdMethod, toi);
```

边-边分支同样如此：

```cpp
3073 switch (ccdMethod) {
3074 case ccd::CCDMethod::FLOATING_POINT_ROOT_FINDER:
3075     intersects = CTCD::edgeEdgeCTCD(..., eta, toi);
3087 case ccd::CCDMethod::TIGHT_INCLUSION:
3090     intersects = inclusion_ccd::edgeEdgeCCD_double(..., eta, toi, ...);
3114 default:
3115     intersects = edgeEdgeToIBisection(..., ccdMethod, toi);
```

`SelfCollisionHandler.cpp` 的自碰撞版本也用同样模式：

```cpp
1946 switch (ccdMethod) {
1947 case ccd::CCDMethod::FLOATING_POINT_ROOT_FINDER: {
1948     intersects = CTCD::vertexFaceCTCD(..., eta, toi);
1961 case ccd::CCDMethod::TIGHT_INCLUSION: {
1964     intersects = inclusion_ccd::vertexFaceCCD_double(..., eta, toi, ...);
1988 default:
1989     intersects = vertexFaceToIBisection(..., ccdMethod, toi);
```

以及

```cpp
2048 switch (ccdMethod) {
2049 case ccd::CCDMethod::FLOATING_POINT_ROOT_FINDER:
2050     intersects = CTCD::edgeEdgeCTCD(..., eta, toi);
2062 case ccd::CCDMethod::TIGHT_INCLUSION: {
2065     intersects = inclusion_ccd::edgeEdgeCCD_double(..., eta, toi, ...);
2089 default:
2090     intersects = edgeEdgeToIBisection(..., ccdMethod, toi);
```

从 lecture 6 的角度，这些实现告诉我们：

1. “trajectory accuracy” 在代码里不是口号，而是每个候选步都可能触发的 CCD 查询
2. 自碰撞和物体-障碍碰撞走的是同一理论框架，只是数据来源不同
3. 不同 CCD 后端只是求 TOI 的不同数值实现，而几何约束本身不变

### 2.11 barrier Hessian 的链式结构：距离、barrier、解析导数三层拼接

虽然 barrier 方法是下一讲主角，但这一讲可以先看一下距离模型在 Hessian 装配里是怎样被消费的。`SelfCollisionHandler::augmentIPHessian()` 的 PT 分支写得很典型：

```cpp
507 double d;
508 d_PT(..., d);
509 Eigen::Matrix<double, dim * 4, 1> g;
510 g_PT(..., g);
511 Eigen::Matrix<double, dim * 4, dim * 4> H;
512 H_PT(..., H);

514 double g_b, H_b;
515 compute_g_b(d, dHat, g_b);
516 compute_H_b(d, dHat, H_b);

518 IPHessian[cI] = ((coef * H_b) * g) * g.transpose() + (coef * g_b) * H;
519 IglUtils::makePD(IPHessian[cI]);
```

这正是标量复合函数 $b(d(x))$ 的 Hessian 链式法则：

$$
\nabla^2 (b\circ d)
=
b''(d)\,\nabla d\,\nabla d^T

+ b'(d)\,\nabla^2 d.
$$

所以第 6 讲的距离几何并不是孤立的准备知识，它直接决定了下一讲 barrier 的梯度和 Hessian 长什么样。

### 2.12 有限差分验证：距离导数并不是黑盒

`MeshCollisionUtils.hpp` 已经内置了多组导数检查函数：

```cpp
178  inline void derivTest_PP(void)
633  inline void derivTest_PE(void)
1232 inline void derivTest_PT(void)
2017 inline void derivTest_EE(void)
```

它们采用的就是最标准的有限差分思路：

$$
\frac{\partial d}{\partial x_i}
\approx
\frac{d(x+\epsilon e_i)-d(x)}{\epsilon},
$$

以及

$$
\frac{\partial^2 d}{\partial x_i\partial x_j}
\approx
\frac{\big(\nabla d(x+\epsilon e_i)-\nabla d(x)\big)_j}{\epsilon}.
$$

这说明仓库并不是“手写一堆复杂解析式然后盲信它们”。相反，PP、PE、PT、EE 的解析梯度和 Hessian 都配了本地数值对照入口。

对于读代码的人来说，这很有价值：当你怀疑某个 barrier Hessian 方向不对时，第一步不是去猜 Newton 法出了什么玄学问题，而是先回到底层距离导数检查。

---

## 三、论文精读

这一节按 syllabus 要求，精读 Section 2、Section 2.1 和 Figure 2。为了和前两讲风格一致，这里采用“中文转述 + 阅读笔记”的方式组织。

### 3.1 Section 2：Contact Model

#### 中文转述

论文首先指出，它们为轨迹 admissibility 构造了一个新的定义，这个定义建立在无符号距离函数之上。这个定义的优点在于，它天然允许把精确接触约束写成原语对之间的距离约束，而且不依赖物体维数：点、曲线、曲面和体都能用同一个思路处理。

具体地说，如果对任意时刻、任意两个边界上的不同点 $p,q$，距离 $d(p,q)$ 都严格为正，那么这条轨迹就是 intersection-free 的。所有这样的轨迹组成一个开集。由于优化问题在这个开集里不一定有解，论文进一步把它的极限轨迹也纳入进来，于是得到 admissible set，也就是交叉自由轨迹集合的闭包。

论文接着强调，这个闭包并不等价于把条件 $d(p,q)>0$ 换成 $d(p,q)\ge 0$。因为对于无符号距离，后者总是成立，根本无法区分“刚好接触”与“真正穿过”。一个典型例子是点朝平面移动：若它碰到平面后折返，那么可用任意小扰动把轨迹改成完全不接触；若它直接穿过平面，则任何小扰动都无法消除交叉。

随后，论文把一般边界点对的定义收缩到网格原语对。它先定义所有非相邻、非 incident 的表面原语对集合，再进一步观察到：只要没有交叉，任意原语对之间的距离都可以由点-三角形和边-边两类距离从下界住。因此只需要对所有点-三角形和边-边对持续施加正距离约束即可。

然后论文把时间离散化，与上一讲对应：给定 $x^t$ 和 $v^t$，把下一时刻位置 $x^{t+1}$ 写成某个增量势能的最小化。对于 implicit Euler，增量势能就是质量加权二次项加上弹性能以及外力项。加入接触之后，最小化不再是在所有位置上进行，而是限制到 admissible trajectory 上，也就是要求从 $x^t$ 到 $x^{t+1}$ 的线性轨迹始终合法。

最后，论文引入 $\epsilon$-separated trajectory 的概念，并说明整体算法策略：在远离接触区域时不修改原有增量势能；在接近边界时加入一个在距离趋于零时发散、在距离大于阈值时消失的 barrier，同时在最小化过程中使用 CCD 保证迭代步始终保持 intersection-free。

#### 阅读笔记

1. 这一节和第 5 讲的衔接点非常强：第 5 讲回答“为什么一个时间步可以写成最小化问题”，而这里回答“这个最小化为什么不能只在终态位置上看”。
2. “闭包而不是大于等于零”是 IPC 的定义核心之一。很多初读者会觉得这只是数学上更严谨，但实际上它直接决定了穿透轨迹不会被错误地判成合法。
3. 论文把原语对从一般边界点对压缩到 VF/EE 两类，是第 6 讲最关键的一步。因为从这里开始，接触模型才真正变成一个可实现的离散算法。
4. $\epsilon$-separated 的引入是在为后续 barrier 做准备：它允许算法在一个用户可控的小邻域里对真实约束做平滑近似，同时保留精确不穿透保证。

### 3.2 Section 2.1：Trajectory accuracies

#### 中文转述

论文把“离散接触轨迹是否准确”分成五个条件：

1. admissibility：轨迹必须合法，不发生穿透
2. momentum balance：增量势能的梯度要和时间积分后的接触力平衡
3. positivity：接触力大小必须非负，只能推开物体而不能吸引物体
4. injectivity：在可变形网格中，所有单元都必须保持正体积
5. complementarity：只有当表面真正贴近接触时，接触力才可以非零

对于动量平衡，论文说得很直接：它就是约束增量势能优化残差的大小，因此可以通过非线性求解器的停止阈值来控制。

对于 positivity，论文强调它们的方法可以严格保证接触力的非负性。

对于 injectivity，论文指出只要材料模型本身是 non-inverting 的，例如 neo-Hookean，就可以把正体积不变量一起维持下来。

最后，针对 complementarity，论文没有强行要求严格的“距离为零当且仅当接触力非零”，因为在数值算法中它们不允许距离真的到零，而是采用一个 $\epsilon$-complementarity 指标：

$$
\lambda_k \max(0,d_k(x)-\epsilon)=0.
$$

这意味着：如果某个接触对距离仍明显大于 $\epsilon$，就不该施加接触力；如果施加了接触力，那么这个距离就必须已经被压缩到 $\epsilon$ 附近。

#### 阅读笔记

1. 第 6 讲最重要的是第 1 项和第 5 项。第 1 项告诉我们为什么需要 CCD；第 5 项告诉我们为什么只定义几何合法性还不够，还需要把接触力和几何距离耦合起来。
2. 第 2 项实际上把第 5 讲的增量势能视角重新装回了接触问题里：接触不是独立插件，而是要与离散动量平衡一起成立。
3. 第 4 项提醒我们，接触合法并不等于单元合法。即便没有外部接触，如果材料模型允许反转，网格仍可能失去 injectivity。
4. 从课程结构看，这一节为后面的 barrier 求解器、线搜索、摩擦和精度评估都埋了定义基础。

### 3.3 Figure 2：为什么 IPC 必须支持余维和非光滑接触

#### 中文转述

Figure 2 的左图展示了一个薄的体材料落到余维三角障碍上；右图展示了一个软球落到点障碍阵列上。论文用这两个例子强调：真实的可变形接触场景并不总是“两个厚实体表面之间的大块面接触”，而经常包含点、边、面之间的 codimensional collisions（余维碰撞）。

#### 阅读笔记

1. 这张图之所以被单独点出来，是因为它说明了传统基于局部法向的代理约束为什么很脆弱：在余维和 case 切换场景里，法向、接触点和活跃约束都可能剧烈变化。
2. 这也解释了为什么第 6 讲必须花很大篇幅讲“原语对距离”和“活跃约束集”。如果没有这个离散几何层，后面的 barrier 和 Newton 法都无从谈起。
3. 从课程编排上看，Figure 2 其实是从视觉上预告了本仓库后面会处理的所有难点：余维障碍、非光滑几何、连续时间合法性，以及大变形下的接触切换。

### 3.4 结构化提取补充：Figure 2 视觉锚点

![Figure 2：Codimensional collisions](paper.extract/assets/paper/auto/images/0c58c68ee410ff287320aea92d4cf21954c4fe47b0030b690029c5483d71205e.jpg)

这张图来自 `paper.extract/document.md` 对 Figure 2 的提取。左图是薄体撞到共维三角障碍，右图是软球撞到点障碍阵列。它提供了一个比文字更直接的提醒：

1. IPC 的接触几何不是只服务于“厚实体对厚实体”的常规面接触。
2. unsigned primitive-pair distance 的选型，是为了把点、边、面统一放进同一套 admissibility 定义里。
3. 一旦障碍降维，传统“法向 + 穿透深度”的局部代理约束就更容易失去一致性；而原语对距离虽然更麻烦，却能保持定义统一。

如果后面读到 `dType_PT`、`dType_EE`、`MMCVID` 这些代码对象时觉得抽象，把它们和这张图一起看，会更容易理解为什么仓库要显式记录“到底是哪类原语对、当前活跃的是哪条闭式距离公式”。

---

## 四、课后练习

1. **概念题**：解释为什么对点-三角形或边-边原语对，unsigned distance 比 signed distance 更适合作为 IPC 的统一接触几何量。你的回答至少要覆盖“余维障碍”“方向歧义”和“轨迹 admissibility”三点。

2. **推导题**：从
   $$
   D_{PT}(v_P,T)
   =
   \min_{\beta_1,\beta_2}
   \left\|
   v_P-\big(v_{T1}+\beta_1(v_{T2}-v_{T1})+\beta_2(v_{T3}-v_{T1})\big)
   \right\|
   $$
   出发，说明为什么不同活跃约束集会对应 PP、PE、PT 三类闭式距离公式。

3. **数值题**：取三角形顶点 $(0,0,0)$、$(1,0,0)$、$(0,1,0)$，分别计算点 $(0.2,0.2,1)$、$(1.2,0.1,0.3)$、$(-0.2,-0.1,0.4)$ 到该三角形的最近点类型，并判断它们属于 PT、PE 还是 PP。

4. **代码阅读题**：沿着
   `dType_PT / dType_EE -> computeConstraintSet -> evaluateConstraint -> augmentIPHessian`
   这条链路，说明一个“抽象的原语对无符号距离”在代码里是怎样被分流成 PP、PE、PT、EE 四类 case，并最终进入 barrier Hessian 装配的。

5. **实现题**：检查 `src/CollisionObject/MeshCollisionUtils.hpp` 中 `d_PT()`、`d_EE()` 与 `src/TimeStepper/Optimizer.cpp` 中 `dHat` 的初始化，写一页笔记回答：论文中的距离记号和代码中的平方距离记号分别是什么，它们为什么没有矛盾。

---

## 五、术语表

| 英文 | 中文 | 首次出现 |
|------|------|----------|
| contact model | 接触模型 | §1.1 |
| unsigned distance | 无符号距离 | §1.2 |
| admissible trajectory | 合法轨迹 / 可接受轨迹 | §1.1 |
| admissible set | 可接受集合 | §1.7 |
| point-triangle pair | 点-三角形原语对 | §1.3 |
| edge-edge pair | 边-边原语对 | §1.3 |
| active set | 活跃约束集 | §0.2 |
| time of impact | 冲击时刻 | §0.3 |
| continuous collision detection | 连续碰撞检测 | §0.3 |
| trajectory accuracy | 轨迹精度 | §0.4 |
| positivity | 正性 | §1.8 |
| injectivity | 单射性 / 正体积保持 | §1.8 |
| complementarity | 互补性 | §1.8 |
| codimensional collision | 余维碰撞 | §1.9 |
| closest-point query | 最近点查询 | §0.2 |
| squared distance | 平方距离 | §0.1 |

---

## 六、下节预告

这一讲我们已经把接触几何对象彻底讲清了：约束的是整条轨迹，基本原语是 VF/EE，两类母问题又会退化成 PP/PE/PT/EE 四种距离 case。下一讲会把问题推进一步：**既然已经有了 $d_k(x)>0$，IPC 为什么不直接做传统约束优化，而是把它改写成 barrier-augmented 的无约束最小化？**

到那时，接触模型就不再只是“怎么定义距离”，而会进入“怎么把这些距离安全、稳定、可 Newton 化地塞进总能量里”的问题。
