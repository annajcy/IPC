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

点到三角形的真实无符号距离，不是“点到三角形所在平面的距离”这么简单。只有当点投影到三角形内部时，它才等于点到平面的距离；否则最近点会落在边或顶点上。

因此更本质的定义是：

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

满足约束

$$
\beta_1\ge 0,\qquad
\beta_2\ge 0,\qquad
\beta_1+\beta_2\le 1.
$$

这三个不等式约束定义了三角形内部的重心坐标区域。于是最近点的位置分成三类：

1. 没有约束活跃：最近点在三角形内部，对应 PT
2. 一个约束活跃：最近点在某条边内部，对应 PE
3. 两个约束活跃：最近点退化到某个顶点，对应 PP

边到边距离完全类似：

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

此时最近点可以落在：

1. 两条边的内部，对应 EE
2. 一条边的端点和另一条边的内部，对应 PE
3. 两个端点，对应 PP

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

### 1.3 为什么只需要点-三角形和边-边

表面由三角网格构成时，潜在的最小接触见证对可以归结为两种：

1. 一个顶点接触某个三角形面片
2. 两条边彼此接触

这并不是说点-点或点-边不会出现，而是说它们都可以看成前两类距离优化在不同活跃约束集下的退化情形。

例如：

1. 点到三角形的最近点若落在顶点，就退化成点-点
2. 点到三角形的最近点若落在边内部，就退化成点-边
3. 边到边的最近点若落在两边内部，才是“真正的”边-边
4. 边到边的最近点若有一端落在端点，就会退化成点-边或点-点

因此，从数学上看，点-三角形和边-边是母问题，点-点与点-边只是它们的子 case。

### 1.4 点-三角形距离的优化定义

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

这一定义有两个层次：

第一层，几何上它只是“点到三角形上任一点的最近欧氏距离”。

第二层，优化上它把“最近点在内部、边上、顶点”三种情形统一进了一个约束优化问题。于是不同的活跃约束集自动对应不同的闭式距离公式：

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

这时如果最近点落在两条边的内部，就得到真正的 EE case，其距离是两条支撑直线之间的平行平面距离：

$$
\boxed{
d_{EE}
=
\frac{|(v_{11}-v_{21})\cdot((v_{12}-v_{11})\times(v_{22}-v_{21}))|}
{\|(v_{12}-v_{11})\times(v_{22}-v_{21})\|}
}
$$

如果最近点触到端点，问题又会退化成 PE 或 PP。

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
