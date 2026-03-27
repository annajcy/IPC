# Lecture 12：距离计算——组合距离与可微性

> **所属部分**：第二部分 · IPC 核心算法深度剖析
> **关键文件**：`src/CollisionObject/CollisionConstraints.hpp`, `src/CollisionObject/CollisionConstraints.cpp`, `src/CollisionObject/MeshCollisionUtils.hpp`, `tests/Collisions/CollisionConstraintTests.cpp`
> **论文对应**：Section 6 (Distance Computation), Section 6.1 (Combinatorial distance computation), Section 6.2 (Differentiability of $d$)
> **目标**：理解 point-triangle 与 edge-edge 距离为什么必须按最近点位置分情况计算，为什么这些分支函数几乎处处可微，以及仓库里怎样把分支选择、距离梯度/Hessian 和近平行 edge-edge 平滑真正落成代码。

---

## 零、数学前置

第 11 讲最后留下的问题是：当程序说某个 primitive pair 的距离是 $d_k(x)$ 时，这个量究竟是什么？

看上去“距离”像是一个单一公式，但对 point-triangle（点-三角形）和 edge-edge（边-边）来说，真实情况并不是：

- 最近点可能落在顶点
- 也可能落在边的内部
- 还可能落在三角形内部，或者两条边的内部点上

因此 lecture12 的第一步，不是直接背公式，而是先把“距离”重新理解成一个**最近点约束优化问题**。这样我们才能看懂：

1. 为什么 point-triangle 会分成 PP / PE / PT 三类
2. 为什么 edge-edge 会分成 PP / PE / EE 九类
3. 为什么这些分支内部都很光滑，但分支边界会带来不可微问题

下面先准备五个工具：

1. 最近点约束优化的写法
2. 活跃约束（active constraints）怎样对应不同几何情形
3. 组合距离（combinatorial distance）的定义
4. 为什么代码更喜欢用平方距离
5. 为什么“几乎处处可微”足够支撑 Newton 法，但平行 edge-edge 仍然危险

### 0.1 点到三角形距离是一个带不等式约束的小优化问题

设点为 $v_P$，三角形顶点为 $v_{T1}, v_{T2}, v_{T3}$。三角形内部任一点都可以写成

$$
v_{T1} + \beta_1 (v_{T2} - v_{T1}) + \beta_2 (v_{T3} - v_{T1}),
$$

并满足约束

$$
\beta_1 \ge 0, \qquad \beta_2 \ge 0, \qquad \beta_1 + \beta_2 \le 1.
$$

因此 point-triangle 距离可以写成

$$
\boxed{
D^{PT}
=
\min_{\beta_1,\beta_2}
\left\|
v_P - \big(v_{T1} + \beta_1 (v_{T2} - v_{T1}) + \beta_2 (v_{T3} - v_{T1})\big)
\right\|.
}
$$

如果最优点落在三角形内部，就说明最近点是点-面（point-triangle interior）关系；如果最优点落在边界，就会退化成点-边（point-edge）或点-点（point-point）关系。

#### 数值例子

设三角形为

$$
v_{T1}=(0,0,0), \qquad v_{T2}=(1,0,0), \qquad v_{T3}=(0,1,0).
$$

1. 若
   $$
   v_P=(0.2,0.3,1),
   $$
   则其正交投影在三角形内部，因为
   $$
   \beta_1=0.2,\qquad \beta_2=0.3,\qquad \beta_1+\beta_2=0.5<1.
   $$
   所以这是 PT 情形。

2. 若
   $$
   v_P=(0.7,-0.2,0.5),
   $$
   则投影越过边 $v_{T1}v_{T2}$ 之外，最近点会落到那条边上，所以这是 PE 情形。

3. 若
   $$
   v_P=(-0.4,-0.3,0.1),
   $$
   则最近点是顶点 $v_{T1}$，这是 PP 情形。

### 0.2 边到边距离也是一个带盒约束的小优化问题

设两条边分别是

$$
(v_{11}, v_{12}), \qquad (v_{21}, v_{22}).
$$

边内部点可写成

$$
v_{11} + \gamma_1 (v_{12} - v_{11}), \qquad
v_{21} + \gamma_2 (v_{22} - v_{21}),
$$

其中

$$
0 \le \gamma_1 \le 1, \qquad 0 \le \gamma_2 \le 1.
$$

于是 edge-edge 距离写成

$$
\boxed{
D^{EE}
=
\min_{\gamma_1,\gamma_2}
\left\|
v_{11} + \gamma_1 (v_{12} - v_{11})
- \big(v_{21} + \gamma_2 (v_{22} - v_{21})\big)
\right\|.
}
$$

这比 point-triangle 更简单，因为约束域只是一个矩形 $[0,1]^2$。但分类数更多：

- 两个参数都在边界上，对应 4 个 PP 情形
- 一个在边界、一个在内部，对应 4 个 PE 情形
- 两个都在内部，对应 1 个真正的 EE 情形

所以一共有

$$
4 + 4 + 1 = 9
$$

个分支。

### 0.3 什么叫组合距离

上面两个优化问题告诉我们：距离不是一条全局统一公式，而是“同一个最优化问题在不同活跃约束集合上的不同闭式解”。

因此可以定义**组合距离**（combinatorial distance）：

$$
\boxed{
d_{\mathrm{comb}}(x) = d_{\sigma(x)}(x),
}
$$

其中：

- $x$ 表示 primitive pair 的所有顶点位置
- $\sigma(x)$ 表示当前几何状态所属的分支标签
- $d_{\sigma}$ 是该分支对应的闭式距离公式

对 point-triangle，$\sigma(x)$ 取值属于

$$
\{\mathrm{PP}_1,\mathrm{PP}_2,\mathrm{PP}_3,\mathrm{PE}_{12},\mathrm{PE}_{23},\mathrm{PE}_{31},\mathrm{PT}\}.
$$

对 edge-edge，$\sigma(x)$ 取值属于 9 个分支之一。

组合距离的关键不是“哪一条公式最美”，而是：

> 先判断最近点落在哪里，再选择正确的闭式表达式。

### 0.4 为什么代码更喜欢平方距离

论文第 6 节写的是 unsigned distance，也就是非负距离本身。但本仓库的大部分 barrier 相关代码使用的是**平方距离**。原因有两个：

1. 去掉平方根后，表达式更适合做解析微分
2. 在距离接近零时，平方距离的导数结构更稳定

四个基础平方距离分支可以写成：

1. point-point
   $$
   d^{PP} = \|v_a - v_b\|^2
   $$

2. point-edge
   $$
   d^{PE} =
   \frac{\|(v_a - v_c) \times (v_b - v_c)\|^2}{\|v_a - v_b\|^2}
   $$

3. point-triangle
   $$
   d^{PT} =
   \frac{\big((v_P - v_{T1}) \cdot ((v_{T2} - v_{T1}) \times (v_{T3} - v_{T1}))\big)^2}
   {\|(v_{T2} - v_{T1}) \times (v_{T3} - v_{T1})\|^2}
   $$

4. edge-edge
   $$
   d^{EE} =
   \frac{\big((v_{21} - v_{11}) \cdot ((v_{12} - v_{11}) \times (v_{22} - v_{21}))\big)^2}
   {\|(v_{12} - v_{11}) \times (v_{22} - v_{21})\|^2}
   $$

你可以把这些都理解成：

> “沿当前最近点几何关系，把 unsigned distance 的平方写成一个有理函数。”

### 0.5 几乎处处可微是什么意思

组合距离本质上是一个分片定义函数。于是它的可微性也必须分片看。

在每一个固定分支内部，例如：

- 当前确定是 PT
- 当前确定是某一条边上的 PE
- 当前确定是某一类 EE

距离公式都是光滑的有理函数，因此在该分支内部可以无限次求导。

问题出在分支边界。例如：

- 从 PT 过渡到 PE
- 从 PE 过渡到 PP
- 从一个 PE 过渡到另一个 PE

这时函数值通常连续，一阶导数通常也连续，但二阶导数一般会跳变。因此更准确地说：

$$
d(x) \text{ 或 } d^2(x)
$$

往往是：

- 分支内部 $C^\infty$
- 多数分支边界上至少 $C^1$
- 整体上 $C^2$ almost everywhere

这里 almost everywhere（几乎处处）的意思是：

> 不可微或高阶不可微的点集存在，但在连续几何状态空间里，它们占据测度为零的薄集合。

### 0.6 为什么平行 edge-edge 是例外

如果两条边平行或近乎平行，最近点不再唯一，或者说最近点对会在多个候选之间突然切换。此时虽然距离值本身仍然连续变化，但梯度可能发生跳跃。

这就是论文第 6.2 节强调的 notorious failure mode：平行 edge-edge 的危险不在于“距离算不出来”，而在于：

> 距离对顶点位置的导数失去连续性，Newton 法会因此抖动甚至失效。

因此 lecture12 的最终目标不是只把四个距离公式背下来，而是要理解：

1. 组合距离为什么是必要的
2. 组合距离为什么几乎处处可微
3. 平行 edge-edge 为什么必须额外做平滑

### 0.7 公式速查表

1. point-triangle 最近点优化
   $$
   D^{PT}
   =
   \min_{\beta_1,\beta_2}
   \|v_P - (v_{T1} + \beta_1 e_1 + \beta_2 e_2)\|
   $$
   对应后文 §1.2, §2.3

2. edge-edge 最近点优化
   $$
   D^{EE}
   =
   \min_{\gamma_1,\gamma_2}
   \|v_{11} + \gamma_1 u - (v_{21} + \gamma_2 v)\|
   $$
   对应后文 §1.3, §2.3

3. 组合距离
   $$
   d_{\mathrm{comb}}(x)=d_{\sigma(x)}(x)
   $$
   对应后文 §1.4, §2.4

4. 平方 point-triangle 距离
   $$
   d^{PT} =
   \frac{\big((v_P - v_{T1}) \cdot n\big)^2}{\|n\|^2}
   $$
   对应后文 §1.4, §2.2

5. 平方 edge-edge 距离
   $$
   d^{EE} =
   \frac{\big((v_{21} - v_{11}) \cdot (u \times v)\big)^2}{\|u \times v\|^2}
   $$
   对应后文 §1.4, §2.2

6. 近平行 edge-edge 的平滑因子
   $$
   e(c)=
   \begin{cases}
   -\dfrac{c^2}{\epsilon_\times^2} + \dfrac{2c}{\epsilon_\times}, & c < \epsilon_\times, \\
   1, & c \ge \epsilon_\times
   \end{cases}
   $$
   对应后文 §1.7, §2.6

---

## 一、理论讲解

这一讲的主线可以概括成一句话：

> 第 11 讲解决的是“该跟踪哪些接触对”，第 12 讲解决的是“跟踪到一对之后，距离、梯度和 Hessian 到底该怎么算”。

为了把这个问题讲透，我们按下面七步推进：

1. 先说明为什么 point-triangle 和 edge-edge 距离不是单一公式
2. 再把 point-triangle 的七个分支从约束优化里推出来
3. 然后把 edge-edge 的九个分支也推出来
4. 再定义组合距离，并说明为什么它是正确的“全局对象”
5. 之后分析距离函数的光滑性层次
6. 再说明平行 edge-edge 为什么是唯一真正危险的例外
7. 最后解释为什么论文把平滑作用在 barrier 上，而不是粗暴修改全部距离公式

### 1.1 为什么一个“距离”需要多条公式

如果我们只看最简单的 point-point 情形，距离确实只有一个公式：

$$
\|v_a - v_b\|.
$$

但 point-triangle 和 edge-edge 不同。它们的最近点位置本身是未知的，必须先通过一个小优化问题解出来。于是距离的闭式表达式会随最近点所在的几何位置改变。

例如 point-triangle：

- 若投影在三角形内部，距离是点到平面的垂直距离
- 若投影落在边内，距离是点到线段的距离
- 若投影落到角点附近，距离就退化成点到点距离

从“最近点优化”的角度看，这不是三个彼此无关的公式，而是**同一个优化问题的三个不同活跃约束模式**。

因此，lecture12 的核心观念不是“记住四种距离”，而是：

> 先看当前几何状态对应哪一个活跃约束集合，再调用那个集合对应的闭式距离公式。

### 1.2 point-triangle 的七个分支是怎样来的

重新看 point-triangle 问题：

$$
\min_{\beta_1,\beta_2}
\left\|
v_P - \big(v_{T1} + \beta_1 (v_{T2} - v_{T1}) + \beta_2 (v_{T3} - v_{T1})\big)
\right\|
$$

约束是

$$
\beta_1 \ge 0,\qquad \beta_2 \ge 0,\qquad \beta_1 + \beta_2 \le 1.
$$

它的可行域是一个二维三角形。最近点问题的最优点只能发生在三类位置：

1. 三角形内部
2. 某条边内部
3. 某个顶点

把这三类完全展开，就得到七个分支。

#### 情形 A：没有约束活跃

若最优点在可行域内部，则

$$
\beta_1 > 0,\qquad \beta_2 > 0,\qquad \beta_1 + \beta_2 < 1.
$$

这说明最近点在三角形面内，是 PT 分支。

#### 情形 B：一个约束活跃

若恰有一个约束活跃，最近点就在某条边内部。

1. 若
   $$
   \beta_2 = 0,\qquad 0 < \beta_1 < 1,
   $$
   最近点在边 $v_{T1}v_{T2}$ 上。

2. 若
   $$
   \beta_1 + \beta_2 = 1,\qquad 0 < \beta_1 < 1,
   $$
   最近点在边 $v_{T2}v_{T3}$ 上。

3. 若
   $$
   \beta_1 = 0,\qquad 0 < \beta_2 < 1,
   $$
   最近点在边 $v_{T3}v_{T1}$ 上。

于是得到三个 PE 分支。

#### 情形 C：两个约束同时活跃

若两个约束同时活跃，最近点落在顶点上。

1. 若
   $$
   \beta_1 = 0,\qquad \beta_2 = 0,
   $$
   最近点是 $v_{T1}$。

2. 若
   $$
   \beta_1 = 1,\qquad \beta_2 = 0,
   $$
   最近点是 $v_{T2}$。

3. 若
   $$
   \beta_1 = 0,\qquad \beta_2 = 1,
   $$
   最近点是 $v_{T3}$。

于是得到三个 PP 分支。

把三类合起来，point-triangle 一共就是：

$$
\boxed{
3\ \mathrm{PP}
+
3\ \mathrm{PE}
+
1\ \mathrm{PT}
=
7\ \text{个分支。}
}
$$

### 1.3 edge-edge 的九个分支是怎样来的

再看 edge-edge 问题：

$$
\min_{\gamma_1,\gamma_2}
\left\|
v_{11} + \gamma_1 (v_{12} - v_{11})
- \big(v_{21} + \gamma_2 (v_{22} - v_{21})\big)
\right\|,
$$

约束是

$$
0 \le \gamma_1 \le 1,\qquad 0 \le \gamma_2 \le 1.
$$

可行域现在是一个矩形。最优点对应的是这个矩形上的某一点，于是又分三类：

#### 情形 A：矩形内部

若

$$
0 < \gamma_1 < 1,\qquad 0 < \gamma_2 < 1,
$$

则最近点分别位于两条边内部，这是真正的 EE 分支。

#### 情形 B：一边界一内部

若其中一个参数被钳在 $0$ 或 $1$，另一个仍在内部，则一条边贡献一个端点，另一条边贡献一个内部点，于是是 PE 分支。

这样的组合一共有四种：

1. 第一条边取第一个端点，第二条边内部
2. 第一条边取第二个端点，第二条边内部
3. 第二条边取第一个端点，第一条边内部
4. 第二条边取第二个端点，第一条边内部

#### 情形 C：两个参数都在边界

若

$$
\gamma_1 \in \{0,1\},\qquad \gamma_2 \in \{0,1\},
$$

则最近点是四个端点组合之一，于是是 PP 分支，共四种。

所以 edge-edge 总共有

$$
\boxed{
4\ \mathrm{PP}
+
4\ \mathrm{PE}
+
1\ \mathrm{EE}
=
9\ \text{个分支。}
}
$$

### 1.4 组合距离：先选分支，再算解析式

上面两个小优化问题已经说明，point-triangle 与 edge-edge 距离的正确“全局定义”不是单公式，而是分支选择后的组合函数：

$$
d_{\mathrm{comb}}(x)=d_{\sigma(x)}(x).
$$

这里最关键的是状态标签 $\sigma(x)$。它记录的是：

1. 当前最近点在顶点、边还是面
2. 若在边界，具体是哪一条边、哪一个端点

一旦 $\sigma(x)$ 固定，距离公式就变成一个普通的解析函数。例如：

- PP 分支上是二次函数
- PE 分支上是有理函数
- PT 和 EE 分支上是“平面距离平方除以法向量平方范数”的有理函数

因此组合距离的本质可以概括成：

$$
\boxed{
\text{几何分类} + \text{闭式解析式}
=
\text{可用于优化的距离模型。}
}
$$

这一步非常重要，因为 Newton 法需要的不只是距离值，还需要：

$$
\nabla d(x), \qquad \nabla^2 d(x).
$$

只有当当前分支固定时，这两个对象才有明确定义并且易于解析计算。

### 1.5 为什么说距离函数是 $C^2$ a.e.

一旦分支固定，距离函数就是解析的，所以当然是 $C^\infty$。问题出在分支交界面。

以 point-triangle 为例，PT 分支与某条 PE 分支的交界，表示最近点恰好落在三角形边界上。此时：

- 距离值从两边靠近是相同的
- 梯度通常也会一致
- 但二阶导数一般会从两边给出不同极限

因此整体上更合理的描述是：

1. 在每个开分支域内，距离是 $C^\infty$
2. 在大多数分支边界上，距离至少是 $C^1$
3. 二阶导数的跳变只发生在这些边界上

而这些边界在连续状态空间里只占测度为零的集合，所以可以说距离函数是

$$
\boxed{
C^2\ \text{almost everywhere}.
}
$$

这句话对 Newton 法的意义是：

> 绝大多数迭代点都处在某个固定分支的内部，因此二阶模型是成立的；只有在少数边界附近，二阶信息会突然变差。

### 1.6 为什么平行 edge-edge 不是普通边界，而是真正的不可微点

如果只是从 PT 跨到 PE，或者从 PP 跨到 PE，最近点虽然换了分支，但几何上仍然有一个唯一的极限最近点。于是梯度通常不会炸裂，只是 Hessian 会跳。

平行 edge-edge 不一样。设两条边平行，此时它们之间可能有一整条“同样最近”的点对集合。于是最近点不再唯一，法向量也失去唯一选择。

这会造成一种现象：

1. 距离值仍然连续
2. 但从不同方向逼近平行构型时，梯度极限可能不同

这正是不可微的定义性症状。

所以平行 edge-edge 的问题不只是“数值不稳定”，而是：

$$
\boxed{
\text{最近点集不唯一}
\Longrightarrow
\text{梯度不唯一}
\Longrightarrow
\text{Newton 二阶模型失效。}
}
$$

这就是论文 Figure 9 想说明的事情。

### 1.7 为什么平滑作用在 barrier 上，而不是强行改写全部距离

一种看似直接的做法是：既然平行 edge-edge 的距离不可微，那就把距离公式本身全局改掉。但 IPC 论文没有这么做，而是只在**近平行 edge-edge 的 barrier 项**上乘了一个平滑因子。

记

$$
c(x)=\|(v_{12} - v_{11}) \times (v_{22} - v_{21})\|^2,
$$

它衡量两条边有多“不平行”。再定义阈值

$$
\epsilon_\times > 0.
$$

然后令平滑因子为

$$
e(x)=
\begin{cases}
-\dfrac{c(x)^2}{\epsilon_\times^2} + \dfrac{2c(x)}{\epsilon_\times}, & c(x) < \epsilon_\times, \\
1, & c(x) \ge \epsilon_\times.
\end{cases}
$$

这样：

- 当两条边几乎平行时，$c(x)$ 很小，$e(x)$ 会把 EE barrier 柔和地压低
- 当两条边远离平行退化时，$e(x)=1$，原 barrier 完全不受影响

于是真正参与优化的是

$$
\phi(x)=e(x)\,b(d(x),\hat d).
$$

这里要专门辨析一句：这个 mollifier **不是**在“专门修复平行 EE 时二阶导不连续”。更准确地说，它是在修复一个更严重的问题：

$$
\text{平行 EE 附近，原始距离 } d(x) \text{ 可能连一阶都不可微。}
$$

也就是说，IPC 在这里首先要救的是“梯度不连续 / 梯度不唯一”，而不是单纯去追求一个全局二阶连续的距离函数。论文真正想达到的目标是：让最终进入 Newton 的 barrier 形式在非相交构型上至少恢复到 $C^1$，这样梯度是连续的，Newton 型方法才不会在近平行构型附近立刻失效。

#### 什么时候是一阶导不连续，什么时候是二阶导不连续

这两类情况要严格区分：

1. **普通分支切换边界**

   例如 PT 的面内最近点切到边上最近点，或者 EE / PT 从 PE 分支切到 PP 分支。此时距离值连续，梯度通常也还能连续，所以函数往往至少是 $C^1$；真正跳变的通常是 Hessian，也就是二阶导不再连续。

   直观地说，这类边界上虽然“公式换了”，但几何上的最近点极限仍然是唯一的，所以一阶方向信息还能接上，只是曲率信息会突然换一套表达。

2. **平行 edge-edge 退化**

   这时麻烦更大。因为最近点对不再唯一，距离方向本身就失去唯一极限。于是会出现：

   - 距离值仍然连续；
   - 但从不同方向逼近平行构型时，梯度极限可能不同；
   - 所以这里不是“二阶导跳一下”那么简单，而是**一阶导就已经不连续，甚至不可微**。

可以把这件事压成下面这张表：

| 几何情况 | 距离值 | 一阶导 | 二阶导 |
|---------|--------|--------|--------|
| 普通 PT / EE 分支边界 | 连续 | 通常连续 | 常常跳变 |
| 平行 EE 退化 | 连续 | 可能不连续 / 不存在 | 更谈不上稳定 |

所以 mollifier 的主要作用不是“把 Hessian 修漂亮”，而是先把更根本的一阶不可微问题局部压平，让整体 barrier 至少有连续梯度。二阶信息随后仍然更适合理解成**分片良好**，而不是“全局处处二阶连续”。

它的梯度由乘积法则给出：

$$
\nabla \phi
=
e\,b'(d)\nabla d + b(d)\nabla e.
$$

Hessian 则是

$$
\boxed{
\nabla^2 \phi
=
e\,b''(d)\nabla d \nabla d^T
+
e\,b'(d)\nabla^2 d
+
b(d)\nabla^2 e
+
b'(d)\big(\nabla d \nabla e^T + \nabla e \nabla d^T\big).
}
$$

这个式子非常关键，因为它说明：

> 平滑并不是“拍脑袋乘个系数”，而是一个有完整一阶、二阶链式结构的局部修补。

论文这样做的原因也很务实：即使某个 EE 分支被压低，仍然总能找到不比它更远的 point-triangle 接触对，因此不会因此漏掉真正的碰撞。

---

## 二、代码架构与公式对应

这一讲的代码需要分成三层看：

1. `MeshCollisionUtils.hpp` 负责基础平方距离、梯度和 Hessian
2. `SelfCollisionHandler` / `MeshCO` 负责把几何分类结果编码进约束集
3. `CollisionConstraints.cpp` 与测试文件负责 constraint-based 路线的值/梯度接口和有限差分校验

### 2.1 系统架构总览

先把这一讲涉及的调用链压成一张文字图：

```text
Broad / narrow phase
  -> dType_PT / dType_EE             // 判断最近点落在哪个几何分支
  -> d_PP / d_PE / d_PT / d_EE       // 计算平方距离
  -> g_PP / g_PE / g_PT / g_EE       // 计算距离梯度
  -> H_PP / H_PE / H_PT / H_EE       // 计算距离 Hessian

Constraint-set representation
  -> computeConstraintSet(...)
  -> MMCVID encoding of PP / PE / PT / EE
  -> evaluateConstraint(...)

Barrier assembly for near-parallel EE
  -> compute_e / compute_e_g / compute_e_H
  -> augmentParaEEGradient(...)
  -> augmentParaEEHessian(...)

Constraint-based SQP path
  -> compute_collision_constraint(...)
  -> compute_collision_constraint_gradient(...)
  -> CollisionConstraintTests.cpp finite differences
```

这张图对应 lecture12 的三条主线：

- 论文 6.1 的组合距离
- 论文 6.2 的可微性与近平行平滑
- 仓库里“分类结果如何被存储、重用和验证”

### 2.2 底层距离核：四个平方距离分支

`src/CollisionObject/MeshCollisionUtils.hpp` 里最底层的几何核函数就是四类平方距离：

1. `d_PP`
2. `d_PE`
3. `d_PT`
4. `d_EE`

最简单的是 point-point：

```cpp
// src/CollisionObject/MeshCollisionUtils.hpp:156-171
inline void d_PP(const Eigen::RowVector3d& v0,
    const Eigen::RowVector3d& v1,
    double& d)
{
    d = (v0 - v1).squaredNorm();
}

inline void g_PP(..., Eigen::Matrix<double, 6, 1>& g)
{
    g.segment<3>(0) = 2.0 * (v0 - v1);
    g.segment<3>(3) = -g.segment<3>(0);
}
```

这直接对应 §0.4 的

$$
d^{PP} = \|v_a - v_b\|^2.
$$

Hessian 也最简单，是常系数块矩阵：

```cpp
// src/CollisionObject/MeshCollisionUtils.hpp:171-177
inline void H_PP(Eigen::Matrix<double, 6, 6>& H)
{
    H(0,0)=...=2.0;
    H(0,3)=...=-2.0;
}
```

对于 PE、PT 和 EE，代码结构完全一致，只是解析式更复杂：

| 分支 | 距离函数 | 梯度函数 | Hessian 函数 |
|---|---|---|---|
| PP | `d_PP` | `g_PP` | `H_PP` |
| PE | `d_PE` | `g_PE` | `H_PE` |
| PT | `d_PT` | `g_PT` | `H_PT` |
| EE | `d_EE` | `g_EE` | `H_EE` |

其中 `g_PE/H_PE`、`g_PT/H_PT`、`g_EE/H_EE` 都是离线符号推导后生成的闭式代码。你可以从文件注释直接看到：

```cpp
/* This function was generated by the Symbolic Math Toolbox */
```

这和 §1.4 的理论是一一对应的：一旦分支固定，距离就只是一个有理函数，因此可以直接做解析微分。

#### 代码与论文的一个记号差异

论文 6.1 写的是 unsigned distance：

$$
D^{PP},\quad D^{PE},\quad D^{PT},\quad D^{EE}.
$$

而这里的 `d_PP/d_PE/d_PT/d_EE` 返回的是**平方距离**。因此 lecture12 里必须显式写出这个换算：

$$
d = D^2.
$$

不把这一点说出来，就很容易把论文里的公式和代码里的 `dHat`、barrier 输入搞混。

### 2.3 `dType_PT` 与 `computePointTriD`：七分支分类怎样落地

point-triangle 的组合距离由 `dType_PT(...)` 先做分类，再由 `computePointTriD(...)` 调对应公式。核心代码在 `src/CollisionObject/MeshCollisionUtils.hpp:2160-2325`。

先看分类器：

```cpp
// src/CollisionObject/MeshCollisionUtils.hpp:2160-2206
inline int dType_PT(const Eigen::RowVector3d& v0,
    const Eigen::RowVector3d& v1,
    const Eigen::RowVector3d& v2,
    const Eigen::RowVector3d& v3)
{
    ...
    if (param(0, 0) > 0.0 && param(0, 0) < 1.0 && param(1, 0) >= 0.0) {
        return 3; // PE v1v2
    }
    ...
    if (param(0, 0) <= 0.0 && param(0, 2) >= 1.0) {
        return 0; // PP v1
    }
    ...
    else {
        return 6; // PT
    }
}
```

它的返回码与理论分支的对应关系是：

| `dType_PT` 返回值 | 理论分支 |
|---|---|
| `0` | PP at $v_{T1}$ |
| `1` | PP at $v_{T2}$ |
| `2` | PP at $v_{T3}$ |
| `3` | PE on $v_{T1}v_{T2}$ |
| `4` | PE on $v_{T2}v_{T3}$ |
| `5` | PE on $v_{T3}v_{T1}$ |
| `6` | PT interior |

然后统一封装函数做真正 dispatch：

```cpp
// src/CollisionObject/MeshCollisionUtils.hpp:2279-2325
inline void computePointTriD(..., double& d)
{
    switch (dType_PT(v0, v1, v2, v3)) {
    case 0: d_PP(v0, v1, d); break;
    case 3: d_PE(v0, v1, v2, d); break;
    case 6: d_PT(v0, v1, v2, v3, d); break;
    }
}
```

这正对应 §1.2 的组合距离定义：

$$
d_{\mathrm{comb}}^{PT}(x)=d_{\sigma(x)}(x).
$$

更具体地说，这里“存储 active subset”的方式并不是额外保存 KKT 乘子，而是直接把分支标签压缩成一个整型返回码。

### 2.4 `dType_EE` 与 `computeEdgeEdgeD`：九分支分类怎样落地

edge-edge 分类器在 `src/CollisionObject/MeshCollisionUtils.hpp:2072-2158`。它遵循的是经典线段最近点参数法：

```cpp
// src/CollisionObject/MeshCollisionUtils.hpp:2078-2088
Eigen::RowVector3d u = v1 - v0;
Eigen::RowVector3d v = v3 - v2;
Eigen::RowVector3d w = v0 - v2;
double a = u.squaredNorm();
double b = u.dot(v);
double c = v.squaredNorm();
double d = u.dot(w);
double e = v.dot(w);
double D = a * c - b * b;
```

从这组量里恢复两条无限直线的最近点参数，再裁剪到线段盒约束上。最终返回值映射为：

| `dType_EE` 返回值 | 理论分支 |
|---|---|
| `0` | PP: $v_0$ to $v_2$ |
| `1` | PP: $v_0$ to $v_3$ |
| `2` | PE: $v_0$ to edge $(v_2,v_3)$ |
| `3` | PP: $v_1$ to $v_2$ |
| `4` | PP: $v_1$ to $v_3$ |
| `5` | PE: $v_1$ to edge $(v_2,v_3)$ |
| `6` | PE: $v_2$ to edge $(v_0,v_1)$ |
| `7` | PE: $v_3$ to edge $(v_0,v_1)$ |
| `8` | EE interior-interior |

统一调度函数是：

```cpp
// src/CollisionObject/MeshCollisionUtils.hpp:2327-2383
inline void computeEdgeEdgeD(..., double& d)
{
    switch (dType_EE(v0, v1, v2, v3)) {
    case 0: d_PP(v0, v2, d); break;
    case 2: d_PE(v0, v2, v3, d); break;
    case 8: d_EE(v0, v1, v2, v3, d); break;
    }
}
```

#### 一个非常重要的实现细节

`dType_EE` 里有一段防退化逻辑：

```cpp
// src/CollisionObject/MeshCollisionUtils.hpp:2112-2127
if (tN > 0.0 && tN < tD &&
    (u.cross(v).dot(w) == 0.0 || u.cross(v).squaredNorm() < 1.0e-20 * a * c)) {
    // avoid coplanar or nearly parallel EE
    if (sN < D / 2) {
        defaultCase = 2;
    } else {
        defaultCase = 5;
    }
}
```

也就是说，代码并不是只在 paper 的“外层平滑”里处理近平行 EE；它在**分支选择阶段**就已经尽量避免把极度近平行的情形送进纯 `d_EE` 分支，而是优先退回某个 PE 分支。

这是一处非常典型的工程化稳健性增强：

- 理论上，EE interior 是合法分支
- 实现上，若太接近平行，就先别硬用它

### 2.5 组合距离状态怎样存进约束集：`MMCVID`

论文 6.1 说“当前有效的 active constraint subset 会和裁剪后的约束集一起被存储”。当前仓库里的具体落点不是单独存一个 `dtype` 数组，而是把分支结构编码进 `MMCVID`。

最直观的例子是 `SelfCollisionHandler::evaluateConstraint(...)`：

```cpp
// src/CollisionObject/SelfCollisionHandler.cpp:38-60
if (MMCVIDI[0] >= 0) {
    // edge-edge
    d_EE(mesh.V.row(MMCVIDI[0]), mesh.V.row(MMCVIDI[1]),
         mesh.V.row(MMCVIDI[2]), mesh.V.row(MMCVIDI[3]), val);
} else {
    if (MMCVIDI[2] < 0) {
        // PP
        d_PP(..., val);
    } else if (MMCVIDI[3] < 0) {
        // PE
        d_PE(..., val);
    } else {
        // PT
        d_PT(..., val);
    }
}
```

这里的编码规则其实非常清楚：

| `MMCVID` 形状 | 对应几何情形 |
|---|---|
| 四个槽位全非负 | EE |
| 第一位负，第二位非负，后两位为 `-1` / 重数编码 | PP |
| 第一位负，前 3 位有效，第 4 位负 | PE |
| 第一位负，其余三位都是三角形顶点索引 | PT |

因此，paper 里的“store the active subset”在代码里被具体化成：

> 直接把“最近点到底落在谁身上”编码进约束 ID 本身。

这件事非常重要，因为后续 barrier 评估根本不必重新做一遍分类，而是可以直接依据 `MMCVID` 选择对应的 `d_* / g_* / H_*`。

### 2.6 `CollisionConstraints.cpp`：constraint-based 路线并不等于 barrier 距离核

lecture12 的另一个容易混淆点是：`CollisionConstraints.cpp` 和 `MeshCollisionUtils.hpp` 都在处理“碰撞相关几何量”，但它们负责的东西不同。

`MeshCollisionUtils.hpp` 负责的是 barrier / distance kernel：

- 距离值
- 梯度
- Hessian

而 `CollisionConstraints.cpp` 负责的是 constraint-based SQP / QP 路线下的约束值与约束梯度。入口函数是：

```cpp
// src/CollisionObject/CollisionConstraints.cpp:12-65
void compute_collision_constraint(...)
{
    switch (constraintType) {
    case GRAPHICS:
        ...
    case VERSCHOOR:
        ...
    case STIV:
        ...
    }
}
```

以及对应梯度：

```cpp
// src/CollisionObject/CollisionConstraints.cpp:68-140
void compute_collision_constraint_gradient(...)
{
    switch (constraintType) {
    case GRAPHICS:
        ...
    case VERSCHOOR:
        ...
    }
}
```

这里有两个要点。

第一，`GRAPHICS` 路线更像传统图形学接触约束：

- PT 用当前法向
- EE 先求当前最近点参数，再用法向构造约束梯度

例如 PT 梯度：

```cpp
// src/CollisionObject/CollisionConstraints.cpp:263-274
Eigen::Vector3d normal = (v2 - v1).cross(v3 - v1).normalized();
Eigen::Vector3d projected_point = v0 - dist * normal;
Eigen::Vector3d barycentric_coords;
barycentric_coordinates(projected_point, v1, v2, v3, barycentric_coords);
for (int i = 0; i < 4; i++) {
    double coef = i == 0 ? 1 : (-barycentric_coords(i - 1));
    grad_c.segment<3>(3 * i) = coef * normal;
}
```

这对应的正是

$$
\nabla C = [N,\,-\alpha_1 N,\,-\alpha_2 N,\,-\alpha_3 N].
$$

第二，`VERSCHOOR` 路线会先用 TOI 固定接触点或接触参数，再把这个局部接触结构滞后到当前迭代点：

```cpp
// src/CollisionObject/CollisionConstraints.cpp:333-349
const Eigen::Vector3d vc_toi = ...;
barycentric_coordinates(vc_toi, v1_toi, v2_toi, v3_toi, barycentric_coords);
const Eigen::Vector3d vc_t1 = barycentric_coords(0) * v1_t1 + ...;
Eigen::Vector3d normal = (v2_t1 - v1_t1).cross(v3_t1 - v1_t1).normalized();
c = normal.dot(v0_t1 - vc_t1);
```

所以：

- `MeshCollisionUtils.hpp` 是 lecture12 里“组合距离”的主角
- `CollisionConstraints.cpp` 是另一条 constraint-based 接触方法的接口层

这也解释了为什么 `CollisionConstraints.cpp` 里只有梯度、没有 barrier Hessian；真正的 Hessian 核心在 `MeshCollisionUtils.hpp`。

### 2.7 近平行 edge-edge 平滑：`compute_e / compute_e_g / compute_e_H`

paper 6.2 的平滑因子在代码里的落点就在 `src/CollisionObject/MeshCollisionUtils.hpp:2833-2980`。

先看阈值：

```cpp
// src/CollisionObject/MeshCollisionUtils.hpp:2970-2980
inline void compute_eps_x(const Mesh<dim>& mesh,
    int eI0, int eI1, int eJ0, int eJ1, double& eps_x)
{
    eps_x = 1.0e-3
        * (mesh.V_rest.row(eI0) - mesh.V_rest.row(eI1)).squaredNorm()
        * (mesh.V_rest.row(eJ0) - mesh.V_rest.row(eJ1)).squaredNorm();
}
```

这正对应论文里的

$$
\epsilon_\times = 10^{-3}\|e_1'\|^2 \|e_2'\|^2,
$$

并且明确是相对于 rest pose 定义。

再看平滑因子本体：

```cpp
// src/CollisionObject/MeshCollisionUtils.hpp:2834-2865
inline void compute_q(double input, double eps_x, double& e)
{
    double input_div_eps_x = input / eps_x;
    e = (-input_div_eps_x + 2.0) * input_div_eps_x;
}

inline void compute_e(..., double eps_x, double& e)
{
    double EECrossSqNorm;
    computeEECrossSqNorm(v0, v1, v2, v3, EECrossSqNorm);
    if (EECrossSqNorm < eps_x) {
        compute_q(EECrossSqNorm, eps_x, e);
    } else {
        e = 1.0;
    }
}
```

公式到代码变量的映射是：

| 理论对象 | 代码变量 |
|---|---|
| $c(x)=\|(e_1 \times e_2)\|^2$ | `EECrossSqNorm` |
| $\epsilon_\times$ | `eps_x` |
| $e(x)$ | `e` |

此外，代码还显式提供

- `compute_e_g` 计算 $\nabla e$
- `compute_e_H` 计算 $\nabla^2 e$

这说明平滑因子不是只拿来乘一下数值，而是完整参与后续一阶和二阶装配。

### 2.8 平滑后的 barrier Hessian 怎样对应乘积法则

lecture12 里最漂亮的一段公式到代码对应，出现在近平行 EE Hessian 的装配里。以 `SelfCollisionHandler::augmentParaEEHessian(...)` 为例：

```cpp
// src/CollisionObject/SelfCollisionHandler.cpp:3068-3168
compute_b(d, dHat, b);
compute_g_b(d, dHat, g_b);
compute_H_b(d, dHat, H_b);

compute_e(..., eps_x, e);
compute_e_g(..., eps_x, e_g);
compute_e_H(..., eps_x, e_H);

g_EE(..., grad_d);
H_EE(..., H_d);

Eigen::Matrix<double, 12, 12> kappa_gradb_gradeT;
kappa_gradb_gradeT = ((coef * g_b) * grad_d) * e_g.transpose();

PEEHessian[cI] =
    kappa_gradb_gradeT + kappa_gradb_gradeT.transpose()
    + (coef * b) * e_H
    + ((coef * e * H_b) * grad_d) * grad_d.transpose()
    + (coef * e * g_b) * H_d;
```

这和 §1.7 的

$$
\nabla^2 \phi
=
e\,b''(d)\nabla d \nabla d^T
+
e\,b'(d)\nabla^2 d
+
b(d)\nabla^2 e
+
b'(d)\big(\nabla d \nabla e^T + \nabla e \nabla d^T\big)
$$

是一一对应的：

| 理论项 | 代码项 |
|---|---|
| $e\,b''(d)\nabla d \nabla d^T$ | `((coef * e * H_b) * grad_d) * grad_d.transpose()` |
| $e\,b'(d)\nabla^2 d$ | `(coef * e * g_b) * H_d` |
| $b(d)\nabla^2 e$ | `(coef * b) * e_H` |
| $b'(d)(\nabla d \nabla e^T + \nabla e \nabla d^T)$ | `kappa_gradb_gradeT + transpose` |

这段代码把 paper 6.2 里最抽象的一句话，真正落成了完整可组装的 12×12 Hessian。

### 2.9 有限差分验证：仓库当前到底测了什么

`tests/Collisions/CollisionConstraintTests.cpp` 当前真正跑的是 **constraint-based** 接触约束的值和梯度校验，而不是 barrier 距离 Hessian 的 Catch2 单测。

point-triangle 测试骨架：

```cpp
// tests/Collisions/CollisionConstraintTests.cpp:36-76
IPC::compute_collision_constraint(..., constraintType, false, toi, c);
IPC::compute_collision_constraint_gradient(..., constraintType, false, toi, grad_c);

Eigen::VectorXd x(12);
...
fd::finite_gradient(x, f, finite_grad_c);
CHECK(fd::compare_gradient(grad_c, finite_grad_c));
```

edge-edge 测试也是同样结构：

```cpp
// tests/Collisions/CollisionConstraintTests.cpp:99-142
IPC::compute_collision_constraint(..., constraintType, true, toi, c);
IPC::compute_collision_constraint_gradient(..., constraintType, true, toi, grad_c);
fd::finite_gradient(x, f, finite_grad_c);
CHECK(fd::compare_gradient(grad_c, finite_grad_c));
```

这说明当前公开单测直接验证的是：

1. constraint value 的符号是否与 CCD 交叉结果一致
2. analytic gradient 是否与有限差分一致

测试覆盖的 `constraintType` 是：

- `VOLUME`
- `GRAPHICS`
- `VERSCHOOR`

#### 一个值得注意的测试空白

lecture12 必须指出一个现实情况：

> 当前 Catch2 测试并没有直接覆盖 `MeshCollisionUtils.hpp` 中 barrier 距离核的 Hessian。

不过仓库仍然保留了一组本地调试辅助函数：

- `derivTest_PP`
- `derivTest_PE`
- `derivTest_PT`
- `derivTest_EE`
- `derivTest_EECross`
- `derivTest_e`

它们都在 `src/CollisionObject/MeshCollisionUtils.hpp` 内部，用有限差分对 `g_* / H_*` 与 `e_g / e_H` 做局部检查。也就是说：

- 单元测试主要覆盖 constraint-based 路线
- 内联调试函数则主要服务 barrier distance kernel 的手工验证

---

## 三、论文精读

本节对应论文 Section 6 “Distance Computation”、Section 6.1 “Combinatorial distance computation”和 Section 6.2 “Differentiability of $d$”。我按自然段转述，并在每段后补阅读笔记。

### 3.1 Section 6.1：为什么 point-triangle 和 edge-edge 不能只写一条距离公式

**转述**

论文先指出，unsigned distance 的求值必须非常小心，因为对于 point-triangle 与 edge-edge 配对，闭式距离公式会随着 primitive 相对位置而改变。作者随后把 point-triangle 距离写成一个带三角形重心约束的最优化问题，把 edge-edge 距离写成一个带盒约束的最优化问题。每一个可能的活跃约束集合，都对应一条闭式距离公式；而在这两个问题里，同时活跃的约束至多只有两个。

**阅读笔记**

- 这是 lecture12 的出发点：组合距离不是技巧，而是最优化问题的自然分支结果。
- 论文用 active set 语言讲这件事，代码则把它具体化成 `dType_PT`、`dType_EE` 和 `MMCVID` 编码。
- “同时至多两个约束活跃”也是为什么 point-triangle 最终分成 7 类、edge-edge 分成 9 类，而不是无穷多类。

### 3.2 Section 6.1：四种闭式公式与 active subset 的存储

**转述**

论文接着把所有 possible active sets 归约成四种闭式几何公式：point-point、point-edge、point-triangle 和 edge-edge。之后每次只需要根据当前相对位置判断 active subset，再调用对应公式与其解析导数即可。作者特别强调，这个 active subset 信息会和裁剪后的约束集一起存储，以便在相同节点位置下复用到 barrier 能量、梯度和 Hessian 的所有评估中。

**阅读笔记**

- 这和 elasticity 里缓存 SVD 的比喻非常贴切：不是每次都重新“理解几何”，而是先把局部状态分类好，再反复使用。
- 当前代码并没有单独存一个显式的“subset object”，而是直接把分类结果编码进 `MMCVID` 的符号和槽位。
- 论文写的是 unsigned distance，本仓库则把真正进入 barrier 的主变量换成了平方距离。

### 3.3 Section 6.2：几乎处处可微，但平行 edge-edge 是危险例外

**转述**

论文指出，每条解析距离公式都只在相对配置空间的一个子域内有效。对 vertex-triangle 而言，只要固定三角形，点的位置就把空间分成若干区域：投影在面内时没有约束活跃，投影在边上时有一个约束活跃，投影在顶点附近时有两个约束活跃。每个区域内部距离函数都是光滑的；在一般的分支边界上，它通常至少是 $C^1$。真正的例外是平行 edge-edge：在那里距离函数不再可微。接近平行 edge-edge 的配置会让 Newton 迭代明显变慢，甚至失败。

**阅读笔记**

- 这段正好回答了 syllabus 里“几乎处处可微”那句话的真正含义：不是全局二阶光滑，而是分支边界只占测度零集合。
- 论文把平行 edge-edge 单独拎出来，说明这不是普通的二阶不连续，而是一阶不可微。
- 代码里对这个问题的防御是双层的：分类器尽量避开纯 EE 分支，同时对 near-parallel barrier 再乘一个平滑因子。

### 3.4 Section 6.2：为什么平滑因子不会漏碰撞

**转述**

论文随后为近平行 edge-edge 定义了一个基于叉积平方范数的 piecewise-polynomial mollifier。当两条边平行时，该因子为零；随着两边远离平行，它会平滑增长到 $1$。作者强调，这种平滑不会导致碰撞漏报，因为总存在 point-triangle 接触对，其距离不大于对应的 parallel edge-edge 距离。经过这一步修补后，整体 barrier 变成分片 $C^\infty$、在非相交配置上处处 $C^1$ 的形式，从而足以重新获得 Newton 型方法所需的鲁棒性。

**阅读笔记**

- 这段是 lecture12 最值得记住的“paper insight”：平滑不是直接改几何真相，而是局部修补 barrier 的数值病态。
- 当前仓库把这件事写得很实：`compute_e`、`compute_e_g`、`compute_e_H` 再加乘积法则装配，而不是只乘一个经验权重。
- 论文说“nonintersecting configurations 上处处 $C^1$”，代码里对应的正是 paraEE 特殊梯度/Hessian 通道。

### 3.5 结构化提取补充：Figure 9 与 mollifier

![Figure 9：Nonsmoothness of parallel edge-edge distance](paper.extract/assets/paper/auto/images/e0d2d9f82606d11d4696dc377c1e6e629c2c44dca56fbc03c5a3a12bd614f40e.jpg)

Figure 9 直接把平行 edge-edge 的麻烦画出来了：距离值本身连续，但当点 $C$ 从 $D$ 上方滑过“正好平行”的时刻时，距离梯度会发生不连续跳变。

`paper.extract/document.md` 里的 mollifier 清理后可写成

$$
e_k(x)
=
\begin{cases}
-\dfrac{1}{\epsilon_\times^2}c^2 + \dfrac{2}{\epsilon_\times}c, & c<\epsilon_\times,\\
1, & c\ge \epsilon_\times,
\end{cases}
$$

其中

$$
c=\|(v_{12}-v_{11})\times(v_{22}-v_{21})\|^2.
$$

于是 edge-edge barrier 不再单独写成 $b(d_k(x))$，而是写成

$$
e_k(x)\, b(d_k(x)).
$$

这一补丁最重要的不是公式本身，而是它背后的设计原则：不去篡改“真实距离”在大多数正常构型下的解析表达，只在接近平行退化时局部降低 barrier 的尖锐程度，从而把整体非相交构型上的光滑性至少抬到 $C^1$。

---

## 四、课后练习

1. 概念题：为什么 point-triangle 距离不能只写成“点到三角形平面的距离”？请用“最近点落在面内、边上、顶点上”三种情况各写一句解释。

2. 推导题：从
   $$
   \min_{\beta_1,\beta_2}
   \left\|
   v_P - \big(v_{T1} + \beta_1 (v_{T2} - v_{T1}) + \beta_2 (v_{T3} - v_{T1})\big)
   \right\|
   $$
   及其约束出发，完整列出 point-triangle 的 7 个分支，并说明每个分支对应哪一个几何最近点关系。

3. 数值题：设
   $$
   v_{11}=(0,0,0),\quad v_{12}=(1,0,0),\quad
   v_{21}=(0.2,1,0),\quad v_{22}=(0.8,1,0).
   $$
   请解释为什么这一组 edge-edge 配置属于“近平行危险区”，并写出
   $$
   c=\|(v_{12}-v_{11})\times(v_{22}-v_{21})\|^2
   $$
   的值。

4. 读码题：在仓库中分别找到下面三处逻辑，并用一句话说明它们和 lecture12 的理论对应关系：
   - `dType_PT(...)`
   - `computeEdgeEdgeD(...)`
   - `compute_e_H(...)`

5. 实验题：选择一个包含自碰撞的例子，临时在调试输出里记录某个约束对的
   - 分支类型
   - 距离值
   - 距离梯度范数
   - 是否进入 paraEE 通道

   然后观察：当这个 pair 接近平行 edge-edge 时，分支选择和 paraEE 平滑是否会发生切换。

---

## 五、术语表

| 英文 | 中文 | 首次出现 |
|---|---|---|
| unsigned distance | 无符号距离 | §0.4 |
| combinatorial distance | 组合距离 | §0.3 |
| active set | 活跃约束集 | §0.3 |
| closest point | 最近点 | §0.1 |
| point-point (PP) | 点点距离 | §0.4 |
| point-edge (PE) | 点边距离 | §0.4 |
| point-triangle (PT) | 点三角形距离 | §0.1 |
| edge-edge (EE) | 边边距离 | §0.2 |
| barycentric coordinates | 重心坐标 | §0.1 |
| branch / case | 分支 / 情形 | §0.3 |
| almost everywhere (a.e.) | 几乎处处 | §0.5 |
| differentiability | 可微性 | §0.5 |
| mollifier | 平滑因子 / mollifier | §1.7 |
| near-parallel edge-edge | 近平行边边 | §0.6 |
| finite difference | 有限差分 | §2.9 |

---

## 六、下节预告

这一讲我们已经把“接触距离黑盒”拆开了：point-triangle 和 edge-edge 的距离怎样按分支计算，梯度和 Hessian 怎样得到，平行 edge-edge 又为什么需要额外平滑。下一讲就把这些部件重新装回完整机器：

> 从 `main.cpp` 进入一次时间步求解时，网格、材料、约束集、距离、Hessian、线搜索和同伦更新到底是怎样首尾相接的？

到那时，lecture9 到 lecture12 讲过的所有局部模块，都会在 `Optimizer` 的完整调用链里连成一张总图。
