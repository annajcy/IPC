# Lecture 9：Newton 型障碍求解器——Hessian 投影与收敛性

> **所属部分**：第二部分 · IPC 核心算法深度剖析
> **关键文件**：`src/TimeStepper/Optimizer.cpp`, `src/LinSysSolver/LinSysSolver.hpp`
> **论文对应**：Section 4.3 (Newton-type barrier solver)，Equation 7，Algorithm 1
> **目标**：理解 Eq. (7) 为什么会自然出现，为什么 barrier Hessian 不能直接送进 Newton 线性系统，per-pair PSD 投影究竟投影了什么，以及这些量在 `Optimizer`、碰撞 Hessian 组装和稀疏线性求解器里如何闭环。

---

## 零、数学前置

第 8 讲最后留下的悬念是：

> 当我们把第 8 讲的一元 barrier
> $$
> b(d,\hat{d})
> $$
> 套到每一个 primitive-pair 的距离
> $$
> d_k(x)
> $$
> 上时，为什么二阶导会变成
> $$
> b''(d_k)\nabla d_k \nabla d_k^T + b'(d_k)\nabla^2 d_k,
> $$
> 而且这个矩阵还可能不是正定的？

这一讲真正需要的数学工具只有三件事：

1. 向量变量上的复合函数 Hessian 链式法则
2. 什么叫半正定（PSD）与正定（SPD）
3. 为什么可以先在局部小矩阵上投影，再做全局稀疏组装

### 0.1 从一元函数到向量 Hessian：复合函数的二阶链式法则

设

$$
\phi(x)=\psi(d(x)),
\qquad
x\in \mathbb{R}^n,
$$

其中：

- $d(x)$ 是一个标量函数，在 IPC 里它就是某个 primitive pair 的无符号距离
- $\psi(\cdot)$ 是一个一元函数，在 IPC 里它就是 $\kappa b(\cdot,\hat{d})$

我们先求梯度。

由一元链式法则，

$$
d\phi = \psi'(d)\, dd.
$$

而

$$
dd = \nabla d(x)^T dx,
$$

所以

$$
d\phi = \psi'(d)\nabla d(x)^T dx.
$$

因此梯度是

$$
\boxed{
\nabla \phi(x)=\psi'(d(x))\,\nabla d(x).
}
$$

再对它求一次导数。把上式看成“标量乘向量”：

$$
\nabla \phi(x)=\psi'(d(x))\,\nabla d(x).
$$

于是

$$
\nabla^2 \phi(x)
=
\nabla\!\big(\psi'(d(x))\,\nabla d(x)\big).
$$

按乘积法则拆开：

$$
\nabla^2 \phi(x)
=
\nabla\!\big(\psi'(d(x))\big)\nabla d(x)^T
+\psi'(d(x))\,\nabla^2 d(x).
$$

再对第一项用链式法则：

$$
\nabla\!\big(\psi'(d(x))\big)=\psi''(d(x))\,\nabla d(x).
$$

代回去得到

$$
\boxed{
\nabla^2 \phi(x)
=
\psi''(d(x))\,\nabla d(x)\nabla d(x)^T
+\psi'(d(x))\,\nabla^2 d(x).
}
$$

这就是本讲最重要的数学骨架。Eq. (7) 其实并不神秘，它只是这条公式在

$$
\psi(d)=\kappa b(d,\hat{d})
$$

时的直接代入。

#### 数值例子

取

$$
d(x_1,x_2)=x_1^2+x_2,
\qquad
\psi(d)=d^2.
$$

在点

$$
x=(1,2)^T
$$

处，

$$
d(x)=3,
\qquad
\nabla d(x)=
\begin{bmatrix}
2\\
1
\end{bmatrix},
\qquad
\nabla^2 d(x)=
\begin{bmatrix}
2&0\\
0&0
\end{bmatrix}.
$$

同时

$$
\psi'(3)=6,
\qquad
\psi''(3)=2.
$$

所以

$$
\nabla^2\phi
=
2
\begin{bmatrix}
2\\
1
\end{bmatrix}
\begin{bmatrix}
2&1
\end{bmatrix}
+
6
\begin{bmatrix}
2&0\\
0&0
\end{bmatrix}
=
\begin{bmatrix}
20&4\\
4&2
\end{bmatrix}.
$$

这个例子把两项的角色分得很清楚：

- 第一项来自梯度外积
- 第二项来自距离函数本身的曲率

### 0.2 什么叫 PSD，为什么 Newton 会在意它

对称矩阵 $A$ 若满足

$$
v^TAv\ge 0,\qquad \forall v,
$$

就叫半正定（positive semidefinite, PSD）。

若更强地满足

$$
v^TAv>0,\qquad \forall v\neq 0,
$$

就叫正定（positive definite, SPD）。

为什么 Newton 法在意这件事？因为 Newton 步来自线性系统

$$
Hp=-g.
$$

如果 $H$ 是 SPD，那么

$$
g^Tp = -p^THp < 0
$$

对任何非零步长都成立，于是 $p$ 一定是下降方向。反过来，如果 $H$ 有负特征值，Newton 步就可能朝着“错误的弯曲方向”走，导致能量上升，甚至连分解都做不出来。

#### 数值例子：把不定矩阵投影到 PSD 锥

看矩阵

$$
A=
\begin{bmatrix}
2&-3\\
-3&2
\end{bmatrix}.
$$

它的特征值是

$$
\lambda_1=-1,\qquad \lambda_2=5.
$$

因为有负特征值，所以它不是 PSD。最常见的 PSD 投影方式是：

1. 做特征分解 $A=Q\Lambda Q^T$
2. 把所有负特征值截断到零
3. 重组得到
   $$
   \Pi_{\mathrm{PSD}}(A)=Q\,\max(\Lambda,0)\,Q^T
   $$

对这个例子，投影结果是

$$
\Pi_{\mathrm{PSD}}(A)=
\begin{bmatrix}
2.5&-2.5\\
-2.5&2.5
\end{bmatrix},
$$

它的特征值变成了 $0$ 和 $5$，于是已经是 PSD 了。

### 0.3 为什么可以先投影局部 Hessian，再做全局组装

在 IPC 里，一个接触 barrier 项只依赖有限个顶点：

- 点点（PP）只依赖 2 个顶点
- 点边（PE）依赖 3 个顶点
- 点三角形（PT）和边边（EE）依赖 4 个顶点

在 3D 中，这对应的局部矩阵大小分别是：

- $6\times 6$
- $9\times 9$
- $12\times 12$

所以每个 barrier Hessian 都是一个“小 stencil 矩阵”。先在这个小矩阵上做 PSD 投影，有三个好处：

1. 代价低：只需对很小的对称矩阵做特征分解
2. 保局部性：投影前后非零耦合顶点不变，稀疏模式不被破坏
3. 易并行：每个接触对可以独立处理

#### 数值例子：局部只半正定，但全局加质量后变成正定

设一个极简局部接触矩阵是

$$
H_c=
\begin{bmatrix}
1&-1\\
-1&1
\end{bmatrix}.
$$

它的特征值是 $0$ 和 $2$，所以它只是 PSD，不是 SPD。零特征值对应“整体平移不改变相对距离”的模态。

现在把质量项

$$
M=0.1I
$$

加进去：

$$
H = M + H_c
=
\begin{bmatrix}
1.1&-1\\
-1&1.1
\end{bmatrix}.
$$

此时特征值变成

$$
0.1,\qquad 2.1,
$$

于是整个系统变成 SPD。这正是论文里“局部 barrier 先投影到 PSD，再由质量项把全局矩阵抬成 SPD”的核心直觉。

### 0.4 公式速查表

1. 复合函数 Hessian
   $$
   \nabla^2 \psi(d(x))
   =
   \psi''(d)\nabla d\nabla d^T
   +
   \psi'(d)\nabla^2 d
   $$
   对应后文 §1.3, §2.5

2. PSD 投影
   $$
   A=Q\Lambda Q^T
   \;\Longrightarrow\;
   \Pi_{\mathrm{PSD}}(A)=Q\,\max(\Lambda,0)\,Q^T
   $$
   对应后文 §1.6, §2.5

3. Newton 线性系统
   $$
   \tilde{H}p=-\nabla B_t(x)
   $$
   对应后文 §1.7, §2.2

4. 终止准则
   $$
   h^{-1}\|p\|_\infty < \epsilon_d
   $$
   对应后文 §1.8, §2.6

---

## 一、理论讲解

这一讲的核心目标不是“再写一遍 Newton 法公式”，而是回答三个更具体的问题：

1. 为什么 contact barrier 的 Hessian 必然长成 Eq. (7) 的两项结构？
2. 为什么这个 Hessian 即使 barrier 本身是光滑的，也可能不是正定的？
3. 为什么 IPC 选择“每个接触对先投影到 PSD，再组装全局矩阵”的 projected Newton，而不是直接用原始 Hessian 或更粗糙的 Gauss-Newton？

### 1.1 从 barrier-augmented 增量势能出发

第 7 讲已经把一个时间步的目标写成 barrier-augmented incremental potential：

$$
B_t(x)
=
E_t(x)+\kappa \sum_{k\in \hat{C}(x)} b(d_k(x),\hat{d}).
$$

这里：

- $E_t(x)$ 是没有接触时的增量势能
- $d_k(x)$ 是第 $k$ 个 primitive pair 的无符号距离
- $\hat{d}$ 是几何精度阈值
- $\kappa$ 是 barrier stiffness
- $\hat{C}(x)$ 是当前被裁剪出来的近接触集合

在单次 Newton 迭代里，我们把当前的近接触集合视为固定集合，于是问题变成一个普通的无约束非线性最小化：

$$
\min_x B_t(x).
$$

Newton 法要做的事就是在当前迭代点 $x_k$ 处，用二次模型近似这个目标，然后解出一个搜索方向 $p_k$。

### 1.2 整体 Hessian 的结构

对上式求二阶导，整体 Hessian 可以写成

$$
\nabla^2 B_t(x)
=
\nabla^2 E_t(x)
+
\kappa\sum_{k\in \hat{C}(x)} \nabla^2 \big[b(d_k(x),\hat{d})\big].
$$

因此，真正的关键不在弹性项，而在于如何理解每个接触对的单项 Hessian

$$
\nabla^2 \big[b(d_k(x),\hat{d})\big].
$$

只要这一项看懂了，Eq. (7)、PSD 投影和 projected Newton 的逻辑就全部顺下来了。

### 1.3 Eq. (7) 的逐步推导

对某一个接触对 $k$，定义

$$
\phi_k(x)=\kappa b(d_k(x),\hat{d}).
$$

把 §0.1 的复合函数公式直接套进去，令

$$
\psi(d)=\kappa b(d,\hat{d}),
$$

则有

$$
\psi'(d)=\kappa b'(d,\hat{d}),
\qquad
\psi''(d)=\kappa b''(d,\hat{d}).
$$

因此

$$
\nabla \phi_k(x)
=
\kappa b'(d_k,\hat{d})\,\nabla d_k(x),
$$

再求一次导数得到

$$
\boxed{
\nabla^2 \phi_k(x)
=
\kappa\Big[
b''(d_k,\hat{d})\,\nabla d_k\,\nabla d_k^T
+
b'(d_k,\hat{d})\,\nabla^2 d_k
\Big].
}
$$

这就是论文 Eq. (7)。

为了避免记号堆积，我们通常把

$$
g_k=\nabla d_k(x),
\qquad
H_k=\nabla^2 d_k(x)
$$

记成更短的形式，那么单对 barrier Hessian 就是

$$
\boxed{
H_k^{\mathrm{raw}}
=
\kappa\Big[
b''(d_k)\,g_k g_k^T
+
b'(d_k)\,H_k
\Big].
}
$$

这里“raw”的意思是：它还是原始二阶导，还没有做任何投影修正。

### 1.4 这两项分别代表什么物理与几何信息

Eq. (7) 里的两项看起来很像数学展开，但它们的角色完全不同。

第一项

$$
\kappa b''(d_k)\,g_k g_k^T
$$

是一个梯度外积项。它只沿着“距离变化最快的方向”提供刚度。因为

$$
g_k g_k^T
$$

本身就是一个秩至多为 1 的 PSD 矩阵，所以这一项的意义很像“接触法向上的局部弹簧”。

第二项

$$
\kappa b'(d_k)\,H_k
$$

是几何曲率项。它描述的不是“距离本身有多敏感”，而是“距离梯度方向随着位移怎样转动和弯曲”。如果把第一项看成“沿当前法向推开”，那么第二项就是“法向本身会不会在移动时改变”。

这也是为什么 Gauss-Newton 近似只保留第一项时，通常会更保守：它保留了主导的法向刚度，但丢掉了接触几何自身的曲率信息。

### 1.5 为什么 raw barrier Hessian 可能非正定

这一步是第 9 讲最关键的判断。

先看第一项。第 8 讲已经说明，对 IPC 采用的 $C^2$ barrier，在

$$
0<d_k<\hat{d}
$$

时有：

$$
b'(d_k,\hat{d})<0,
\qquad
b''(d_k,\hat{d})>0.
$$

因此

$$
b''(d_k,\hat{d})\,g_k g_k^T
$$

一定是 PSD。

问题只会出在第二项：

$$
b'(d_k,\hat{d})\,H_k.
$$

因为：

1. $b'(d_k,\hat{d})$ 是负数
2. $H_k=\nabla^2 d_k$ 一般并不是 PSD 矩阵

于是第二项可能沿某些方向提供负曲率。换句话说，虽然 barrier 作为关于标量距离 $d$ 的函数是“往上拱”的，但把它复合到多自由度的几何距离 $d_k(x)$ 上以后，几何曲率会把这份“标量凸性”扭曲掉。

#### 一个玩具例子

假设某一时刻有

$$
g_k=
\begin{bmatrix}
1\\
0
\end{bmatrix},
\qquad
H_k=
\begin{bmatrix}
-3&0\\
0&1
\end{bmatrix},
\qquad
b''(d_k)=1,
\qquad
b'(d_k)=-1.
$$

那么

$$
H_k^{\mathrm{raw}}
=
g_k g_k^T - H_k
=
\begin{bmatrix}
1&0\\
0&0
\end{bmatrix}
-
\begin{bmatrix}
-3&0\\
0&1
\end{bmatrix}
=
\begin{bmatrix}
4&0\\
0&-1
\end{bmatrix}.
$$

这个矩阵明显有一个负特征值，所以它是不定的。也就是说，即使第一项是好的，第二项仍然足以把整个局部 Hessian 拉成不定矩阵。

### 1.6 为什么要做 per-pair PSD 投影

既然问题来自每一个接触对的局部 Hessian，那么最自然的修复方法就是：

> 不等到所有项组装成一个巨大的全局矩阵后再修，而是在每一个 primitive pair 的小 stencil 上，先把它投影到 PSD 锥。

于是我们定义

$$
\tilde{H}_k
=
\Pi_{\mathrm{PSD}}\!\big(H_k^{\mathrm{raw}}\big).
$$

然后用这些修正过的局部矩阵做全局组装：

$$
\tilde{H}
=
\nabla^2 E_t(x)
+
\sum_{k\in \hat{C}(x)} \tilde{H}_k.
$$

这样做的好处有四个：

1. 每个接触对只需要处理一个很小的对称矩阵
2. 投影前后 stencil 不变，不会破坏稀疏结构
3. 每个 pair 的投影可以并行
4. 得到的全局二次模型更适合作为 Newton 下降方向的度量

这里要特别注意：投影后的 $\tilde{H}_k$ 已经不再是原始目标函数的精确 Hessian，它是一个“为了保持二次模型稳定而修正过的曲率模型”。这就是 projected Newton 的本质。

### 1.7 为什么投影后还能保留 Newton 的效率

如果只为了安全，最粗糙的做法是完全丢掉第二项，只保留

$$
\kappa b''(d_k)\,g_k g_k^T.
$$

这就是一个 Gauss-Newton 风格的近似。它当然更安全，但也更保守，因为它完全放弃了几何曲率信息。

IPC 选择的是更平衡的路线：

1. 先保留完整的二阶结构
2. 只在局部矩阵真的出现负特征值时，把那部分负曲率切掉

因此，投影后的矩阵通常比纯 Gauss-Newton 更接近真实二阶模型，搜索方向也更有效率。论文明确指出，他们试过只保留第一项，但效果不如“完整 Hessian + PSD 投影”。

### 1.8 为什么全局系统会变成 SPD

局部投影只能保证每个接触项是 PSD，还不能保证整个系统是 SPD。真正把系统“抬起来”的，是增量势能里的惯性项。

从第 5 讲我们知道

$$
E_t(x)
=
\frac{1}{2}(x-\hat{x})^T M (x-\hat{x})
+
h^2\Psi(x)
-h^2 x^T f_{\mathrm{ext}}.
$$

所以

$$
\nabla^2 E_t(x)=M+h^2\nabla^2\Psi(x).
$$

其中质量矩阵 $M$ 在自由度方向上提供了严格正的对角贡献。于是，只要自由度没有被完全约束住，整体矩阵通常就能从“若干个 PSD 局部项的和”提升为真正可分解的 SPD 全局矩阵。

这时 Newton 方向 $p$ 由

$$
\tilde{H}p=-\nabla B_t(x)
$$

给出，并满足

$$
\nabla B_t(x)^T p = -p^T\tilde{H}p < 0
$$

只要 $p\neq 0$。这就保证了它是一个真正的下降方向。

### 1.9 终止准则为什么用 Newton 步，而不是只看梯度

论文采用的终止准则是

$$
\boxed{
h^{-1}\|p\|_\infty < \epsilon_d.
}
$$

这里的 $p$ 是当前的 Newton 搜索方向，不是已经乘了线搜索步长后的更新量。

这个判据比单纯看梯度范数更有物理意义，原因有两点：

1. $p=\tilde{H}^{-1}\nabla B_t$ 已经把 Hessian 的尺度吸收进去了，所以它反映的是“在当前局部二次模型下，你离驻点还有多远”
2. 除以时间步长 $h$ 之后，量纲变成速度，因此 $\epsilon_d$ 可以直接解释成“还允许多大的速度级残差”

例如，如果

$$
h=10^{-2}\ \mathrm{s},
\qquad
\epsilon_d = 10^{-5}\ \mathrm{m/s},
$$

那么停止条件就是

$$
\|p\|_\infty < 10^{-7}\ \mathrm{m}.
$$

这比“梯度小于某个无量纲常数”更容易跨场景比较。

### 1.10 $\kappa$ 为什么既影响物理，也影响条件数

Barrier stiffness $\kappa$ 的角色很容易被误解成“越大越安全”。实际上并不是。

如果 $\kappa$ 太小，那么 barrier 斥力太弱，接触对必须靠得非常近，才能产生足够大的反推力。

如果 $\kappa$ 太大，那么 barrier 会在

$$
d_k < \hat{d}
$$

这段窄区间里变得非常陡峭。这样虽然也能阻止穿透，但 Hessian 的谱会变得非常尖锐，数值条件数恶化，Newton 迭代反而更难走。

因此，$\hat{d}$ 和 $\kappa$ 是一组共同决定 barrier 有效刚度的参数：

- $\hat{d}$ 主要控制几何精度窗口
- $\kappa$ 主要控制在这个窗口内的数值条件

论文的观点是：既然几何精度已经由 $\hat{d}$ 直接指定，那么 $\kappa$ 就应该更多被拿来做“条件数调节”，而不是交给用户手工乱调。

### 1.11 什么时候不能指望 textbook 式超线性收敛

Projected Newton 之所以快，是因为它尽量保留了二阶信息。但这并不意味着任何时候都能看到教科书式的超线性收敛。真正会拖慢它的因素有：

1. 近接触集合在迭代中变化，目标函数发生分段切换
2. 距离函数在某些退化构型附近只有分段光滑，而不是处处 $C^2$
3. $\kappa$ 过大或距离过小会带来严重病态
4. 实际更新还要经过可行性过滤和线搜索阻尼

所以 IPC 的 Newton 不是“纯理论中的裸 Newton”，而是“局部二阶模型 + PSD 修复 + 安全步长控制”的工程化 Newton。也正因为如此，它才既快又稳。

---

## 二、代码架构与公式对应

这一节把上面的数学对象逐一落到代码里。虽然 syllabus 只列了 `Optimizer.cpp` 和 `LinSysSolver.hpp`，但如果只看这两个文件，你会看见“谁在调用谁”，却看不见“Eq. (7) 到底在哪里被组出来”。所以本节会把四个辅助文件一起纳入：

- `src/Utils/BarrierFunctions.hpp`
- `src/CollisionObject/MeshCO.cpp`
- `src/CollisionObject/SelfCollisionHandler.cpp`
- `src/Utils/IglUtils.hpp`

### 2.1 系统架构总览

本讲涉及的调用链可以先压缩成一张文字图：

```text
Optimizer::fullyImplicit_IP
  -> Optimizer::solveSub_IP
     -> Optimizer::computeGradient
     -> Optimizer::computeSearchDir
        -> Optimizer::computePrecondMtr
           -> energyTerms[*]->computeHessian
           -> collisionObjects[*]->augmentIPHessian
           -> meshCollisionObjects[*]->augmentIPHessian
           -> SelfCollisionHandler::augmentIPHessian
        -> LinSysSolver::factorize
        -> LinSysSolver::solve
     -> Optimizer::lineSearch
     -> Optimizer::postLineSearch
```

这条链里，各层的职责非常清楚：

- `fullyImplicit_IP` 负责一个时间步的外层控制，包括初始化 `dHat`、`kappa` 和同伦更新
- `solveSub_IP` 负责某个固定 `dHat / kappa` 下的 Newton 内层
- `computeGradient` 负责把 $\nabla B_t(x)$ 组出来
- `computePrecondMtr` 负责把 projected Hessian $\tilde{H}$ 组出来
- `LinSysSolver` 负责稀疏模式、数值分解与线性求解

在 `Optimizer.hpp` 中，这一讲最重要的状态变量都直接摆在类成员上：

```cpp
// src/TimeStepper/Optimizer.hpp:49-50, 68, 91-94
LinSysSolver<Eigen::VectorXi, Eigen::VectorXd>* linSysSolver, *dampingMtr;
double kappa, dHat;
Eigen::VectorXd gradient;
Eigen::VectorXd searchDir;
double targetGRes;
```

它们分别对应：

- `linSysSolver`：求解 $\tilde{H}p=-g$ 的线性系统对象
- `kappa`：barrier stiffness
- `dHat`：几何精度阈值
- `gradient`：当前总梯度 $\nabla B_t(x)$
- `searchDir`：当前或上一次 Newton 步 $p$
- `targetGRes`：终止阈值，对应论文里的 $h\epsilon_d$

### 2.2 Newton 内层：从梯度到步长提议

`Optimizer::solveSub_IP` 是 Newton 型 barrier solver 的主循环，核心入口在 `src/TimeStepper/Optimizer.cpp:1823-2213`。其中最关键的几行是：

```cpp
1862 computeGradient(result, false, gradient, m_projectDBC);
1871 double distToOpt_PN = searchDir.cwiseAbs().maxCoeff();
1874 bool gradVanish = (distToOpt_PN < targetGRes);
1875 if (!useGD && k && gradVanish && ...)
1883 computeSearchDir(k, m_projectDBC);
2060 lineSearch(alpha);
```

这段代码和理论的对应关系是：

- `computeGradient(...)` 组装当前迭代点的总梯度 $g_k=\nabla B_t(x_k)$
- `distToOpt_PN` 不是梯度范数，而是上一次 Newton 步的 $\ell_\infty$ 范数
- `targetGRes` 是步长阈值，因此这里实现的是“步长型终止准则”，而不是“纯梯度型终止准则”
- `computeSearchDir(...)` 才真正去解 $\tilde{H}_k p_k = -g_k$
- `lineSearch(alpha)` 则把这个方向送去做可行性过滤与能量下降检查

这里有一个很容易忽略、但非常合理的细节：

> 终止判断发生在 `computeSearchDir(...)` 之前，因此它检查的是“上一次接受的迭代之后，当前局部模型给出的 Newton 步是否已经足够小”。

也就是说，代码不是在检查“梯度刚算出来有多小”，而是在检查“按当前 metric 看，你离局部驻点还剩多少位移”。这和论文的 $h^{-1}\|p\|_\infty<\epsilon_d$ 思路是一致的。

### 2.3 梯度组装：$\nabla B_t(x)$ 在代码里如何出现

`Optimizer::computeGradient` 位于 `src/TimeStepper/Optimizer.cpp:3414-3552`。先看惯性项：

```cpp
3449 if (!data.isProjectDBCVertex(vI, projectDBC)) {
3450     gradient.segment<dim>(vI * dim) +=
3451         data.massMatrix.coeff(vI, vI) *
3452         (data.V.row(vI) - xTilta.row(vI)).transpose();
```

这对应第 5 讲的惯性梯度：

$$
\nabla \frac{1}{2}(x-\hat{x})^TM(x-\hat{x}) = M(x-\hat{x}).
$$

这里的 $\hat{x}$ 就是 `xTilta`。它由 `computeXTilta()` 在 `src/TimeStepper/Optimizer.cpp:1237-1253` 中计算，本质上就是上一讲一直在用的惯性预测位置。

再看 barrier 梯度的组装：

```cpp
3472 animConfig.collisionObjects[coI]->evaluateConstraints(data, activeSet[coI], constraintVal);
3474 compute_g_b(constraintVal[cI], dHat, constraintVal[cI]);
3476 animConfig.collisionObjects[coI]->leftMultiplyConstraintJacobianT(
3477     data, activeSet[coI],
3478     constraintVal.segment(startCI, activeSet[coI].size()),
3479     gradient, kappa);
```

这里有一个非常值得记住的“变量复用技巧”：

1. `evaluateConstraints(...)` 先把 `constraintVal` 填成各个距离值 $d_k(x)$
2. `compute_g_b(...)` 原地把它改写成 $b'(d_k,\hat{d})$
3. `leftMultiplyConstraintJacobianT(...)` 再做
   $$
   \kappa J_d(x)^T b'(d)
   $$
   的累加

所以此处的数学意义正是

$$
\sum_k \kappa b'(d_k,\hat{d})\,\nabla d_k(x).
$$

`compute_g_b` 和 `compute_H_b` 的定义在 `src/Utils/BarrierFunctions.hpp:101-127`。它们的符号意义非常直接：

- `compute_g_b` 返回 $b'(d,\hat{d})$
- `compute_H_b` 返回 $b''(d,\hat{d})$

其中第 8 讲已经推过的 C2 barrier 导数，在代码里就是：

```cpp
// src/Utils/BarrierFunctions.hpp:61-82
g = t2 * std::log(d1 / dHat1) * -2.0 - (t2 * t2) / d1;
H = (std::log(d1 / dHat1) * -2.0 - t2 * 4.0 / d1) + 1.0 / (d1 * d1) * (t2 * t2);
```

因此，到这里为止，Lecture 8 的一元导数已经完整接回了 Lecture 9 的向量梯度。

### 2.4 Hessian 总装配：名字叫 preconditioner，实际装的是 projected Hessian

`Optimizer::computePrecondMtr` 位于 `src/TimeStepper/Optimizer.cpp:3554-3710`。名字看起来像“预条件矩阵”，但在 Newton 阶段它实际干的是：

> 组装总 Hessian 的稀疏近似，并把它送入线性求解器。

先看骨架：

```cpp
3621 p_linSysSolver->setZero();
3625 energyTerms[eI]->computeHessian(..., p_linSysSolver, true, projectDBC);
3648 if (!data.isProjectDBCVertex(vI, projectDBC)) {
3652     p_linSysSolver->addCoeff(ind0, ind0, massI);
...
3679 animConfig.collisionObjects[coI]->augmentIPHessian(..., dHat, kappa, projectDBC);
3691 animConfig.meshCollisionObjects[coI]->augmentIPHessian(..., dHat, kappa, projectDBC);
3698 SelfCollisionHandler<dim>::augmentIPHessian(..., dHat, kappa, projectDBC);
```

它对应的数学结构是

$$
\tilde{H}
=
h^2 \nabla^2\Psi(x)
+
M
+
\sum_{k\in \hat{C}} \tilde{H}_k.
$$

这里：

- `energyTerms[eI]->computeHessian(..., true, ...)` 负责弹性能量项的局部 PSD 投影
- 对角线上加的 `massI` 对应质量矩阵 $M$
- `augmentIPHessian(...)` 负责接触 barrier 项的局部 Hessian

有一个工程上极其关键的前置步骤在 `3554-3598`：如果当前 self-contact 引入了新的远程耦合边，代码会先更新 `vNeighbor_IP`，再重新 `set_pattern(...)` 和 `analyze_pattern()`。这意味着：

> 稀疏模式不是永远固定的；接触会改变图结构，而线性求解器必须先知道新的耦合模式，后面才能安全累加局部块。

### 2.5 Eq. (7) 在哪里被真正写出来：局部碰撞 Hessian

虽然 `Optimizer.cpp` 负责调度，但 Eq. (7) 本体不是在那里写出来的。真正写公式的地方在碰撞对象的局部 Hessian 组装函数里。

以 mesh-collision object 为例，`src/CollisionObject/MeshCO.cpp:427-438` 这几行就是 Eq. (7) 的直接实现：

```cpp
427 d_EE(..., d);
429 g_EE(..., g);
431 H_EE(..., H);
434 compute_g_b(d, dHat, g_b);
435 compute_H_b(d, dHat, H_b);
437 IPHessian[cI] = ((coef * H_b) * g) * g.transpose() + (coef * g_b) * H;
438 IglUtils::makePD(IPHessian[cI]);
```

公式和变量一一对应如下：

| 数学对象 | 代码变量 | 含义 |
|---|---|---|
| $d_k(x)$ | `d` | 当前 primitive pair 的无符号距离 |
| $\nabla d_k(x)$ | `g` | 距离梯度 |
| $\nabla^2 d_k(x)$ | `H` | 距离 Hessian |
| $b'(d_k,\hat{d})$ | `g_b` | barrier 一阶导 |
| $b''(d_k,\hat{d})$ | `H_b` | barrier 二阶导 |
| $\kappa$ | `coef` | barrier stiffness |
| $H_k^{raw}$ | `IPHessian[cI]` | 该接触对的原始局部 Hessian |
| $\Pi_{\mathrm{PSD}}(H_k^{raw})$ | `IglUtils::makePD(...)` | 局部 PSD 投影 |

所以 `MeshCO.cpp` 这一行

$$
\texttt{((coef * H\_b) * g) * g.transpose() + (coef * g\_b) * H}
$$

对应的正是

$$
\kappa\Big[b''(d_k)\nabla d_k\nabla d_k^T + b'(d_k)\nabla^2 d_k\Big].
$$

对 self-collision 而言，同样的结构在 `src/CollisionObject/SelfCollisionHandler.cpp:442-447` 出现：

```cpp
442 double g_b, H_b;
443 compute_g_b(d, dHat, g_b);
444 compute_H_b(d, dHat, H_b);
446 IPHessian[cI] = ((coef * H_b) * g) * g.transpose() + (coef * g_b) * H;
447 IglUtils::makePD(IPHessian[cI]);
```

这也说明论文所谓的 “per-pair projection” 在代码里不是抽象概念，而是真的“每个接触对先形成一个 $6\times 6/9\times 9/12\times 12$ 的局部矩阵，再对它做特征值截断”。

而 `IglUtils::makePD` 的实现就在 `src/Utils/IglUtils.hpp:118-136`：

```cpp
122 Eigen::SelfAdjointEigenSolver<...> eigenSolver(symMtr);
123 if (eigenSolver.eigenvalues()[0] >= 0.0) return;
126 Eigen::DiagonalMatrix<Scalar, size> D(eigenSolver.eigenvalues());
128 for (int i = 0; i < rows; i++) {
129     if (D.diagonal()[i] < 0.0) {
130         D.diagonal()[i] = 0.0;
131     }
...
136 symMtr = eigenSolver.eigenvectors() * D * eigenSolver.eigenvectors().transpose();
```

这正是 §0.2 里的

$$
\Pi_{\mathrm{PSD}}(A)=Q\,\max(\Lambda,0)\,Q^T.
$$

#### 关于退化 primitive 类型的一个细节

`MeshCO.cpp` 和 `SelfCollisionHandler.cpp` 不只处理 EE 和 PT，还处理 PP、PE 以及退化 edge-edge。你会看到：

- `coef_dup = coef * -MMCVIDI[3]`
- 只填局部块的某一部分
- 一些 `rowIStart` 位置被设成 `-1`

它们对应的是：

1. 某些接触类型需要 duplication 权重
2. 对 mesh-vs-rigid 的情形，只把可动顶点的自由度装配进全局矩阵
3. 退化接触不一定占满 4 个顶点的全部自由度

这就是论文“small matrix restricted to the vertices in the stencil”在工程代码里的具体形状。

### 2.6 线性求解器接口：稀疏模式、增量累加与失败回退

`LinSysSolver` 抽象类定义在 `src/LinSysSolver/LinSysSolver.hpp`。这一讲最关键的是三组接口：

1. `set_pattern(...)`：建立稀疏结构
2. `addCoeff(...)` / `setCoeff(...)`：往已知结构中写数值
3. `factorize()` / `solve()`：做数值分解和线性求解

`set_pattern(...)` 在 `46-149` 行。它根据顶点邻接 `vNeighbor` 生成只存上三角的 CSR 结构，并建立 `IJ2aI` 索引表，方便后续局部块装配时按 `(row, col)` 快速找到存储地址。

真正的累加入口是：

```cpp
// src/LinSysSolver/LinSysSolver.hpp:402-409
virtual void addCoeff(int rowI, int colI, double val)
{
    if (rowI <= colI) {
        const auto finder = IJ2aI[rowI].find(colI);
        a[finder->second] += val;
    }
}
```

所以 `MeshCO.cpp`、`SelfCollisionHandler.cpp` 里那些 `addCoeff(...)` 调用，并不是往一个动态哈希表随手插值，而是在“已经符号分析过的稀疏模式”里做数值增量。这一点对高频 Newton 迭代非常重要。

在 `computeSearchDir(...)` 中，线性求解阶段非常紧凑：

```cpp
2331 Eigen::VectorXd minusG = -gradient;
2332 if (useGD || !linSysSolver->factorize()) {
2343     linSysSolver->precondition_diag(minusG, searchDir);
2350 } else {
2353     linSysSolver->solve(minusG, searchDir);
```

数学上对应：

- 若分解成功：解
  $$
  \tilde{H}p=-g
  $$
- 若分解失败：退回到对角预条件的负梯度方向

其中 `precondition_diag(...)` 在 `411-419` 行，做的是

$$
p_i = -\frac{g_i}{\tilde{H}_{ii}}.
$$

这不是 Newton 步，但在 Hessian 过于病态或投影仍不足以让分解稳定时，它至少还能提供一个可用的下降型备选方向。这是工程实现里非常典型的 safeguard。

### 2.7 终止阈值与 $\kappa$：论文思想在代码里的落点

论文写的是

$$
h^{-1}\|p\|_\infty < \epsilon_d.
$$

代码里的阈值在 `src/TimeStepper/Optimizer.cpp:2946-2950`：

```cpp
targetGRes = std::sqrt(
    relGL2Tol * (animConfig.useAbsParameters ? 1 : bboxDiagSize2 * dtSq));
```

如果采用相对参数，那么

$$
\texttt{targetGRes}
=
\sqrt{\texttt{relGL2Tol}}\; \sqrt{\texttt{bboxDiagSize2}}\; dt.
$$

也就是说，`targetGRes` 本质上就是

$$
h \times (\text{场景尺度归一化后的速度容差}).
$$

于是 `searchDir.cwiseAbs().maxCoeff() < targetGRes` 与论文的步长判据在量纲上是对得上的。

再看 $\kappa$。代码里有三层逻辑：

1. `suggestKappa(...)` 在 `2229-2233` 行给出一个基于平均节点质量、包围盒尺度和 barrier 二阶导的建议量级
2. `upperBoundKappa(...)` 在 `2217-2224` 行防止数值溢出
3. `initKappa(...)` 在 `2237-2309` 行进一步根据当前弹性梯度 `g_E` 和 barrier 梯度方向 `g_c` 估计一个最小可用刚度

`initKappa(...)` 的关键公式是：

$$
\kappa_{\min} = -\frac{g_c^T g_E}{\|g_c\|^2}.
$$

这里：

- $g_E$ 是“关掉接触项后”的总梯度
- $g_c$ 是“单位 barrier stiffness 下”的接触梯度方向

直觉上，它想做的是：至少让 barrier 梯度能够在接触方向上抵消当前非接触梯度。

#### 论文与当前代码的一个重要差异

论文 4.3 强调的是“直接求目标 $\hat{d}$ 下的 barrier solve，并自适应调 $\kappa$”；它还明确说，沿 $\hat{d}$ 做 homotopy 在弹性动力学里通常没必要。

但当前代码在 `src/Utils/Types.hpp:25` 中把

```cpp
#define HOMOTOPY_VAR 1 // 0: kappa, 1: dHat
```

设成了 `1`，这意味着外层主逻辑更偏向：

1. 先以较大的 `dHat` 开始
2. 每轮把 `dHat` 减半
3. 必要时再重新初始化 `kappa`

这个行为体现在 `src/TimeStepper/Optimizer.cpp:1764-1774`：

```cpp
if (updateDHat) {
    dHat *= 0.5;
    if (dHat < dHatTarget) {
        dHat = dHatTarget;
    }
    computeConstraintSets(result);
    ...
    initKappa(kappa);
}
```

所以，当前实现并不是“只做 adaptive $\kappa$”，而是“以 `dHat` 同伦为主，`kappa` 调整为辅”。这个差异值得在读论文时明确记住。

### 2.8 有限差分验证：验证的是“真 Hessian”还是“投影后 Hessian”

`Optimizer::checkHessian()` 在 `src/TimeStepper/Optimizer.cpp:3837-3894` 中提供了有限差分验证。核心公式是：

$$
H_{:,i}^{\mathrm{FD}}
\approx
\frac{\nabla B_t(x+h e_i)-\nabla B_t(x)}{h}.
$$

代码实现里：

```cpp
3845 const double h = 1.0e-6 * igl::avg_edge_length(result.V, result.F);
3864 computeGradient(perturbed, true, gradient_perturbed);
3865 Eigen::VectorXd hessian_colI = (gradient_perturbed - gradient0) / h;
3884 computePrecondMtr(result, true, linSysSolver);
3887 Eigen::SparseMatrix<double> difMtrPK = hessian_symbolicPK - hessian_finiteDiff;
```

这里最重要的不是公式本身，而是函数开头的注释：

```cpp
// TODO: needs to turn off SPD projection
```

这句话点出了 projected Newton 的本质：

> `computePrecondMtr(...)` 组出来的是“投影后的曲率模型”，而有限差分近似的是“原始梯度的真导数”。二者只有在关闭 PSD 投影、并且活动集不发生切换时，才应该严格一致。

因此，验证时应当分两种情形理解：

1. 若关闭局部 PSD 投影，并固定活动集，期望相对误差能落在大约 $10^{-5}$ 到 $10^{-3}$ 的量级
2. 若保留 PSD 投影，误差不再只反映导数实现对不对，还反映“投影后的二次模型与真 Hessian 的偏离”

这正好也是一个很好的研究级思考题：projected Newton 的矩阵，到底应该拿“二阶导正确性”来评判，还是拿“下降与收敛效率”来评判？

---

## 三、论文精读

本节对应论文 Section 4.3 “Newton-type barrier solver”。我按自然段翻译，并在每段后补阅读批注。

### 3.1 Projected Newton 与 Eq. (7)

**译文**

Projected Newton（PN）方法是一类用于最小化非线性、非凸目标的二阶无约束优化方法；在这类问题里，Hessian 可能是不定的。论文把 PN 定制到 barrier-augmented incremental potential 上。每次迭代中，作者都会在组装之前，先把每个局部能量 stencil 的 Hessian 投影到对称半正定矩阵锥。对于弹性项，他们沿用已有工作中“逐单元做 PSD 投影”的做法；对于接触 barrier，他们也对每个 barrier 的 Hessian 做同样的投影。每个 barrier Hessian 都具有 Eq. (7) 的形式，因此可以作为一个只作用在该 primitive pair 所涉顶点上的小矩阵来构造。再加上质量项之后，整体增量势能 Hessian 就会成为对称正定矩阵。作者还尝试过 Gauss-Newton 近似，也就是只保留 Eq. (7) 的第一项；但实验发现，这样得到的搜索方向明显不如“完整 Hessian 再做投影”高效。

**阅读批注**

- 论文里的 $H$ 同时承担“原始 Hessian”和“投影后线性系统矩阵”的叙述角色。为了避免混淆，本讲把原始局部项记成 $H_k^{\mathrm{raw}}$，投影后记成 $\tilde{H}_k$。
- “small matrix restricted to the vertices in the stencil” 在代码里是非常字面的意思：PP 是 $6\times 6$，PE 是 $9\times 9$，PT/EE 是 $12\times 12$。
- “mass terms then ensures SPD” 不是一句抽象正确的话，而是与 `computePrecondMtr(...)` 里显式加对角质量完全对应。
- 论文专门拿 Gauss-Newton 做过对比，这解释了为什么代码没有偷懒只保留 $b''(d)\nabla d\nabla d^T$。

### 3.2 终止准则

**译文**

在终止方面，论文检查的是 Newton 搜索方向的无穷范数，并且会按时间步长做缩放，但不会乘上线搜索步长。具体地，每个时间步的 barrier 增量势能都会被求解到满足

$$
h^{-1}\|H^{-1}\nabla B_t(x)\|_\infty < \epsilon_d
$$

的精度。这样做的好处是：这个判据具有仿射不变性，并且使用 Hessian 自带的尺度作为度量。于是精度参数 $\epsilon_d$ 直接具有速度单位，不依赖于所用时间步长，而且可以在不同尺度、不同条件的例子之间，稳定地衡量离局部最优点还有多远。

**阅读批注**

- 论文把终止对象写成 $H^{-1}\nabla B_t(x)$，这正是 Newton 步本身。
- “unscaled by line-search step size” 非常关键。线搜索步长小，不代表你已经接近最优；它也可能只是因为可行域边界很近。
- 当前代码实现使用的是相同思想，但把 $\epsilon_d$ 用“相对包围盒尺度 + 时间步长”的方式编码进了 `targetGRes`。

### 3.3 Barrier stiffness adaptation

**译文**

论文指出，barrier stiffness 应当自动调节，从而在“足够强的接触排斥”和“可接受的数值条件数”之间取得平衡。Barrier-augmented potential 里有两个共同决定有效刚度的参数：$\hat{d}$ 和 $\kappa$。接触力的强度等价地由当前距离 $d_k$ 与刚度 $\kappa$ 一起决定。当 $\kappa$ 太小时，接触对必须把距离压得非常小，才能产生足够的排斥；当 $\kappa$ 太大时，接触对必须进入 $\hat{d}$ 内部，并且又要极其靠近 $\hat{d}$，才能既非零又不过大，这同样会带来不必要的病态和非光滑。由于几何精度已经由 $\hat{d}$ 直接控制，$\kappa$ 就可以作为调节 Newton 条件数的参数自适应更新。论文强调，依赖人工经验去为每个例子手调 $\kappa$ 是不能接受的；因此他们在补充材料里推导了一套自动更新规则。

**阅读批注**

- 这段话最重要的观念不是“$\kappa$ 要自动调”，而是“$\hat{d}$ 管精度，$\kappa$ 管条件数”。
- 从这段往回看 Eq. (7)，就能理解为什么 $\kappa$ 过大时不仅力变大，Hessian 的谱也会一起变尖。
- 代码里 `suggestKappa`、`upperBoundKappa`、`initKappa` 正是在把这件事工程化。

### 3.4 Relation to homotopy solves

**译文**

论文接着讨论了一种自然替代思路：像传统 interior-point 方法那样做 homotopy，即先在较大的距离阈值上求解，使系统较软，再逐步减小到目标 $\hat{d}$。作者说他们最初尝试过这种路线，但对弹性动力学而言，直接在目标 barrier 上求解通常更高效，因为每个时间步本来就拥有来自上一步的良好 warm start。

**阅读批注**

- 这一段和当前代码的差异最大。论文文字立场是“direct barrier solve 往往就够了”。
- 但本仓库当前默认宏 `HOMOTOPY_VAR == 1`，因此实现更接近“沿 `dHat` 做外层递减”的版本。
- 这不是简单的对错问题，而是一个很有研究价值的工程选择：在复杂自碰撞场景里，代码作者显然更偏向把稳健性押在 `dHat` 同伦上。

### 3.5 结构化提取补充：Eq. (7) 与 PN 的局部 Hessian

`paper.extract/document.md` 在 Section 4.3 里把 barrier Hessian 写成了最标准的一行：

$$
\frac{\partial^2 b}{\partial d^2}\nabla_x d(\nabla_x d)^T
+
\frac{\partial b}{\partial d}\nabla_x^2 d.
$$

这其实正是本讲反复强调的 Eq. (7) 核心结构。论文紧接着又补了两句很关键的话：

1. 这个 Hessian 先在每个局部 stencil 上构成一个小矩阵，再做 PSD 投影。
2. 加上质量矩阵项后，整体 IP Hessian 会变成 SPD，从而能安全交给线性求解器。

换句话说，paper 的 PN 不是“先组全局再统一修正”，而是

$$
\text{local Hessian}
\to
\text{per-stencil PSD project}
\to
\text{global assembly}.
$$

这条顺序和仓库里的 `augmentIPHessian()`、碰撞局部 Hessian 组装、再到线性系统求解的实现策略是一致的。

---

## 四、课后练习

1. 证明题：设
   $$
   \phi(x)=\kappa b(d(x),\hat{d}),
   $$
   请在不直接引用本讲结论的前提下，完整推导
   $$
   \nabla^2 \phi(x)
   =
   \kappa\big[b''(d)\nabla d\nabla d^T + b'(d)\nabla^2 d\big].
   $$

2. 概念题：为什么
   $$
   b''(d)\nabla d\nabla d^T
   $$
   一定是 PSD，而
   $$
   b'(d)\nabla^2 d
   $$
   可能让总 Hessian 变成不定矩阵？请给出一个你自己构造的 $2\times 2$ 反例。

3. 数值题：令
   $$
   g=
   \begin{bmatrix}
   1\\2
   \end{bmatrix},
   \qquad
   H=
   \begin{bmatrix}
   3&4\\
   4&-1
   \end{bmatrix},
   \qquad
   b''=0.5,
   \qquad
   b'=-2,
   \qquad
   \kappa=3.
   $$
   请先算出 raw Hessian，再手工做一次特征值截断，得到 PSD 投影后的矩阵。

4. 读码题：在仓库中找到以下三件事，并分别写一句话说明它们和论文 4.3 的对应关系：
   - `targetGRes` 的定义
   - `IglUtils::makePD(...)` 的调用位置
   - `linSysSolver->precondition_diag(...)` 的 fallback 触发条件

5. 实验题：在单独分支里临时关闭某一个碰撞模块中的 `makePD(...)`，运行一个包含明显自碰撞的例子，记录以下现象：
   - 稀疏分解是否更容易失败
   - Newton 迭代次数是否上升
   - 是否更容易触发对角预条件的负梯度 fallback

---

## 五、术语表

| 英文 | 中文 | 首次出现 |
|---|---|---|
| projected Newton | 投影 Newton 法 | §0.2 |
| positive semidefinite (PSD) | 半正定 | §0.2 |
| positive definite (SPD) | 正定 | §0.2 |
| stencil | 局部模板 / stencil | §0.3 |
| outer product | 外积 | §1.4 |
| curvature term | 曲率项 | §1.4 |
| local Hessian | 局部 Hessian | §1.6 |
| descent direction | 下降方向 | §1.8 |
| barrier stiffness | 障碍刚度 | §1.10 |
| homotopy | 同伦 | §2.7 |
| factorization | 数值分解 | §2.6 |
| diagonal preconditioner | 对角预条件器 | §2.6 |
| culled constraint set | 裁剪后的约束集合 | §1.1 |
| warm start | 热启动 | §3.4 |

---

## 六、下节预告

这一讲我们已经把 Newton 方向本身讲清楚了：Eq. (7) 怎么来，为什么要做局部 PSD 投影，以及为什么质量项能把整个系统抬成可求解的 SPD 线性系统。下一讲要解决的是另一个同样关键的问题：

> 即使方向 $p$ 已经是下降方向，为什么仍然不能直接取 $\alpha=1$？在接触问题里，怎样的线搜索才能既保证能量下降，又绝不跨出可行域？

到那时，`lineSearch(alpha)` 就不再只是 Newton 循环里的一个黑盒，而会变成 IPC 保证“全程无穿透”的第二根支柱。
