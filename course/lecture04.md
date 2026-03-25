# Lecture 4：有限元方法基础——四面体离散化

> **所属部分**：第一部分 · 问题定义与连续介质力学基础
> **关键文件**：`src/Mesh.hpp`, `src/Mesh.cpp`, `src/Utils/IglUtils.hpp/cpp`, `src/Utils/Types.hpp`
> **论文对应**：Section 4.1 (Barrier-augmented incremental potential)，并回看 Section 2 中对 Incremental Potential 的定义
> **目标**：理解 IPC 如何把连续弹性体离散成四面体有限元系统，并看懂质量矩阵、单元几何预处理、内力/Hessian 装配在代码里的落点。

---

## 零、数学前置

这一讲第一次系统进入**三维四面体有限元**（tetrahedral finite element）的离散细节。后面你会不断看到三个对象：

1. 参考单元（reference tetrahedron）
2. 参考构形中的四面体（material/rest tetrahedron）
3. 当前构形中的四面体（deformed/current tetrahedron）

如果这三个层次混在一起，公式会很快失控。先把它们分清楚，后面所有代码都会顺。

### 0.1 参考四面体与线性形函数

我们从标准参考四面体开始：

$$
\hat T=\{(\xi,\eta,\zeta)\mid \xi\ge 0,\ \eta\ge 0,\ \zeta\ge 0,\ \xi+\eta+\zeta\le 1\}.
$$

它有四个顶点：

$$
\hat X_1=(0,0,0),\quad
\hat X_2=(1,0,0),\quad
\hat X_3=(0,1,0),\quad
\hat X_4=(0,0,1).
$$

在线性四面体里，四个**形函数**（shape functions）就是四个重心坐标（barycentric coordinates）：

$$
N_1(\xi,\eta,\zeta)=1-\xi-\eta-\zeta,\quad
N_2(\xi,\eta,\zeta)=\xi,\quad
N_3(\xi,\eta,\zeta)=\eta,\quad
N_4(\xi,\eta,\zeta)=\zeta.
$$

它们满足两个最关键的性质：

$$
\sum_{a=1}^4 N_a = 1,\qquad
N_a(\hat X_b)=\delta_{ab}.
$$

第一个性质意味着刚体平移不会改变内部应变；第二个性质意味着节点自由度可以直接插值整个单元内部的位置场。

在参考坐标中，这些形函数的梯度是常数：

$$
\nabla_{\hat X}N_1=
\begin{bmatrix}-1\\-1\\-1\end{bmatrix},\quad
\nabla_{\hat X}N_2=
\begin{bmatrix}1\\0\\0\end{bmatrix},\quad
\nabla_{\hat X}N_3=
\begin{bmatrix}0\\1\\0\end{bmatrix},\quad
\nabla_{\hat X}N_4=
\begin{bmatrix}0\\0\\1\end{bmatrix}.
$$

这就是为什么线性四面体单元里的应变、变形梯度在每个单元内都是**常值**（piecewise constant）。

### 0.2 从参考四面体到材料四面体

现在把参考单元映射到材料空间中的一个真实四面体。设参考构形中的四个节点位置为

$$
X_1,\ X_2,\ X_3,\ X_4 \in \mathbb{R}^3.
$$

定义材料边矩阵（material edge matrix）

$$
\boxed{
D_m =
\begin{bmatrix}
X_2-X_1 & X_3-X_1 & X_4-X_1
\end{bmatrix}
}
$$

则材料点可写成

$$
X(\xi,\eta,\zeta)=\sum_{a=1}^4 N_a(\xi,\eta,\zeta)X_a
= X_1 + D_m
\begin{bmatrix}
\xi\\\eta\\\zeta
\end{bmatrix}.
$$

这说明线性四面体的几何映射是一个**仿射映射**（affine map）。

其 Jacobian 就是 $D_m$，因此体积满足

$$
\boxed{
V_e=\frac{|\det D_m|}{6}
}
$$

因为标准参考四面体的体积正好是 $1/6$。

### 0.3 形函数梯度如何变到材料空间

对任意标量函数 $f$，链式法则给出

$$
\nabla_X f = \left(\frac{\partial \hat X}{\partial X}\right)^T \nabla_{\hat X}f
= D_m^{-T}\nabla_{\hat X}f.
$$

因此

$$
\boxed{
\nabla_X N_a = D_m^{-T}\nabla_{\hat X}N_a
}
$$

特别地，

$$
\nabla_X N_2 = D_m^{-T}e_1,\quad
\nabla_X N_3 = D_m^{-T}e_2,\quad
\nabla_X N_4 = D_m^{-T}e_3,
$$

而

$$
\nabla_X N_1 = -\nabla_X N_2-\nabla_X N_3-\nabla_X N_4.
$$

这组梯度稍后会直接变成节点力的系数。

### 0.4 一个最小数值例子

取单位参考四面体：

$$
X_1=(0,0,0),\quad
X_2=(1,0,0),\quad
X_3=(0,1,0),\quad
X_4=(0,0,1).
$$

则

$$
D_m =
\begin{bmatrix}
1&0&0\\
0&1&0\\
0&0&1
\end{bmatrix},
\qquad
D_m^{-1}=I,
\qquad
V_e=\frac{1}{6}.
$$

于是材料空间中的形函数梯度就是

$$
\nabla_X N_1=
\begin{bmatrix}-1\\-1\\-1\end{bmatrix},\ 
\nabla_X N_2=
\begin{bmatrix}1\\0\\0\end{bmatrix},\ 
\nabla_X N_3=
\begin{bmatrix}0\\1\\0\end{bmatrix},\ 
\nabla_X N_4=
\begin{bmatrix}0\\0\\1\end{bmatrix}.
$$

这个例子非常重要，因为很多代码里的“逆矩阵”“体积权重”“首节点负号”都能在它身上直接看懂。

### 0.5 公式速查表

本课最常用的四个式子是：

$$
\boxed{
D_m=[X_2-X_1,\ X_3-X_1,\ X_4-X_1]
}
$$

$$
\boxed{
V_e=\frac{|\det D_m|}{6}
}
$$

$$
\boxed{
\nabla_X N_a = D_m^{-T}\nabla_{\hat X}N_a
}
$$

$$
\boxed{
\nabla_X N_1 = -\nabla_X N_2-\nabla_X N_3-\nabla_X N_4
}
$$

它们会分别在 §1.2 的运动学、§1.3 的质量矩阵、§1.4 的内力装配、§2.3 的代码预处理里反复出现。

---

## 一、理论讲解

这一节只讲数学与物理，不谈代码。你需要先清楚地知道：**有限元不是“把公式抄成矩阵”**，而是把连续体上的场变量，用网格节点上的有限维自由度来近似。

本节路线如下：

1. 从连续动量平衡到离散未知量 $x$
2. 在线性四面体上建立位置插值与变形梯度
3. 推导一致质量矩阵与集中质量矩阵
4. 从单元能量得到内力向量与刚度矩阵
5. 解释论文里的 $E(x)$ 为什么本质上是“时间离散后的有限元总势能”

### 1.1 从连续体到离散未知量

在参考构形 $\Omega_0$ 上，连续体动力学的一个基本形式是

$$
\rho_0 \ddot{x}(X,t)=\nabla_X\cdot P(X,t)+f_{\mathrm{ext}}(X,t),
$$

其中：

- $X$ 是材料坐标（material coordinate）
- $x(X,t)$ 是当前位置
- $P$ 是第一类 Piola-Kirchhoff 应力（PK1 stress）
- $\rho_0$ 是参考密度

把它写成弱形式后，所有未知都落到试探函数与测试函数的系数上。有限元的关键近似是：

$$
x_h(X,t)=\sum_{a=1}^{n} N_a(X)x_a(t),
$$

这里 $x_a(t)\in\mathbb{R}^3$ 是第 $a$ 个节点的当前位置，$N_a$ 是全局形函数。于是整套连续系统被压缩成一个有限维向量：

$$
\boxed{
x=
\begin{bmatrix}
x_1\\x_2\\ \vdots \\ x_n
\end{bmatrix}
\in \mathbb{R}^{3n}
}
$$

注意这里的 $x$ 是**节点位置向量**，不是位移向量。若要写位移，只需定义

$$
u_a = x_a - X_a.
$$

这也是 IPC 论文里最容易让初学者困惑的一点：它始终把优化变量写成位置 $x$，而不是位移 $u$。

空间离散完成后，连续体的总弹性能变成单元求和：

$$
\boxed{
\Psi_h(x)=\sum_{e=1}^{m} \Psi_e(x)=\sum_{e=1}^{m} V_e\,\psi(F_e(x))
}
$$

其中 $m$ 是四面体单元数，$\psi$ 是上一讲讨论过的能量密度函数，$F_e$ 是第 $e$ 个单元的变形梯度。

于是半离散动力学系统变成

$$
M\ddot{x} + \nabla_x \Psi_h(x) = f_{\mathrm{ext}}.
$$

这条式子已经把“连续 PDE”变成了“非线性 ODE 系统”。再做时间离散，就得到论文中的增量势能。

### 1.2 线性四面体的运动学：$F = D_s D_m^{-1}$

在线性四面体单元 $T_e$ 内，当前位置也用同一组形函数插值：

$$
x(X)=\sum_{a=1}^{4} N_a(X)x_a.
$$

把它写到参考单元坐标 $(\xi,\eta,\zeta)$ 下，

$$
x(\xi,\eta,\zeta)
= x_1 +
\begin{bmatrix}
x_2-x_1 & x_3-x_1 & x_4-x_1
\end{bmatrix}
\begin{bmatrix}
\xi\\\eta\\\zeta
\end{bmatrix}.
$$

定义当前边矩阵（spatial edge matrix）

$$
\boxed{
D_s=
\begin{bmatrix}
x_2-x_1 & x_3-x_1 & x_4-x_1
\end{bmatrix}
}
$$

则

$$
\frac{\partial x}{\partial \hat X}=D_s,
\qquad
\frac{\partial X}{\partial \hat X}=D_m.
$$

由链式法则，

$$
\boxed{
F = \frac{\partial x}{\partial X}
= \frac{\partial x}{\partial \hat X}
\frac{\partial \hat X}{\partial X}
= D_s D_m^{-1}
}
$$

这就是线性四面体最核心的公式。它有三层含义：

1. $D_m^{-1}$ 完全由参考构形决定，因此可以预处理
2. $D_s$ 只依赖当前节点位置，因此每次迭代都要更新
3. 因为单元内形函数梯度是常数，$F$ 在单元内也是常数

也就是说，线性四面体的计算效率很高，但它的应变场是分片常值，所以精度受网格分辨率影响很大。

### 1.3 质量矩阵：一致质量 vs. 集中质量

对单元 $T_e$，标量场的一致质量矩阵定义为

$$
M_e^{\mathrm{cons}}(a,b)
= \rho \int_{T_e} N_a N_b\,dV.
$$

在线性四面体上，这个积分有闭式结果：

$$
\boxed{
M_e^{\mathrm{cons}}
= \frac{\rho V_e}{20}
\begin{bmatrix}
2&1&1&1\\
1&2&1&1\\
1&1&2&1\\
1&1&1&2
\end{bmatrix}
}
$$

若考虑三维向量自由度，则应再与 $I_3$ 做 Kronecker 积：

$$
M_{e,\mathrm{vec}}^{\mathrm{cons}}
= M_e^{\mathrm{cons}} \otimes I_3.
$$

一致质量矩阵的优点是更忠实地反映单元内部的质量耦合；缺点是全局矩阵不是对角的，时间积分与线性代数成本都会更高。

把每一行求和并集中到对角线上，就得到**集中质量矩阵**（lumped mass matrix）：

$$
\boxed{
M_e^{\mathrm{lump}}=\frac{\rho V_e}{4}I_4
}
$$

其向量形式仍然是对每个坐标分量重复同样的节点质量。

物理上，这意味着我们把单元质量平均分配给四个节点。它牺牲了一部分耦合精度，但换来了三个重要好处：

1. 存储量低
2. 惯性项求值简单
3. 隐式优化中的梯度与 Hessian 实现更直接

对于 IPC 这类每一步都要做非线性求解、碰撞过滤和线搜索的系统，这种折中非常实际。

### 1.4 从单元能量到内力向量与刚度矩阵

现在推导“为什么一个四面体最后会对 4 个节点各自产生一个 3 维力”。

单元弹性能为

$$
\Psi_e(x)=V_e\,\psi(F_e).
$$

对它做一阶变分：

$$
\delta \Psi_e
= V_e \frac{\partial \psi}{\partial F_e} : \delta F_e
= V_e P_e : \delta F_e,
$$

其中

$$
P_e = \frac{\partial \psi}{\partial F_e}.
$$

另一方面，

$$
F_e = \sum_{a=1}^{4} x_a \otimes \nabla_X N_a,
$$

因此

$$
\delta F_e = \sum_{a=1}^{4} \delta x_a \otimes \nabla_X N_a.
$$

代回去：

$$
\delta \Psi_e
= V_e P_e :
\left(\sum_{a=1}^{4} \delta x_a \otimes \nabla_X N_a\right)
= \sum_{a=1}^{4} \delta x_a \cdot \left(V_e P_e \nabla_X N_a\right).
$$

由虚功系数对应关系可得，能量对第 $a$ 个节点位置的梯度为

$$
\boxed{
g_a^{(e)}=\frac{\partial \Psi_e}{\partial x_a}
= V_e P_e \nabla_X N_a
}
$$

这就是单元对节点的“内力型贡献”。如果你写的是力平衡方程，通常会再取一个负号，把它写成内部弹性力

$$
f_{a,\mathrm{int}}^{(e)} = -g_a^{(e)}.
$$

继续再求导就得到单元刚度矩阵：

$$
\boxed{
K_e
= \frac{\partial^2 \Psi_e}{\partial x_e^2}
=
\left(\frac{\partial F_e}{\partial x_e}\right)^T
\left(V_e\frac{\partial P_e}{\partial F_e}\right)
\left(\frac{\partial F_e}{\partial x_e}\right)
}
$$

这里的核心对象是

$$
\frac{\partial P_e}{\partial F_e},
$$

也就是上一讲讲过的材料 Hessian。有限元层做的事情，本质上是把这个 $3\times 3 \to 3\times 3$ 的局部导数，通过 $\partial F/\partial x$ 映射回节点自由度空间。

### 1.5 全局装配：为什么矩阵是稀疏的

单元公式推完之后，还差最后一步：装配（assembly）。

全局总能量是所有单元能量之和：

$$
\Psi_h(x)=\sum_e \Psi_e(x).
$$

所以全局梯度和全局 Hessian 也只是逐单元求和：

$$
\nabla_x \Psi_h(x) = \sum_e A_e^T g_e,
\qquad
\nabla_x^2 \Psi_h(x) = \sum_e A_e^T K_e A_e,
$$

其中 $A_e$ 是把单元局部自由度散射（scatter）到全局向量的布尔选择矩阵。

因为一个四面体只连接 4 个节点，所以它只会修改与这 4 个节点相关的 12 个自由度。全局矩阵天然是稀疏的，这正是有限元能扩展到大规模问题的根本原因。

### 1.6 论文里的 $E(x)$ 到底是什么

论文里在时间离散后写出增量势能（incremental potential）：

$$
\boxed{
E(x, x^t, v^t)
= \frac{1}{2}(x-\hat x)^T M (x-\hat x)
- h^2 x^T f_d
+ h^2 \Psi_h(x)
}
$$

其中

$$
\hat x = x^t + hv^t + h^2 M^{-1}f_e.
$$

这条式子里每一项现在都应该很清楚：

- 第一项是时间离散后得到的惯性项
- 第二项是耗散/摩擦等非保守项的离散贡献
- 第三项是空间离散后的有限元弹性能

所以 $E(x)$ 不是一个“凭空出现的优化目标”，它只是把**时间离散**和**空间离散**拼接在一起后的总势能。

IPC 在此基础上再加上表面接触障碍项：

$$
B_t(x)=E(x)+\kappa\sum_{k\in\mathcal{C}} b(d_k(x)).
$$

也就是说：

- 体内弹性能来自四面体有限元
- 接触约束来自表面几何
- 二者共享同一个节点位置向量 $x$

这正是本仓库数据结构设计的根本原因。

---

## 二、代码架构与公式对应

这一节把上面的数学对象落到仓库实现中。你应该把它理解成一条数据流：

```text
.msh / .obj / 生成脚本
    -> IglUtils 读入顶点与四面体
    -> Mesh 持有 V_rest / V / F / SF / CE
    -> Mesh::computeFeatures() 预处理 Dm^{-1}、体积、邻接、质量
    -> Energy 逐单元计算 F、P、dP/dF
    -> 通过 vFLoc / vNeighbor 装配全局梯度与 Hessian
    -> Optimizer 组成增量势能 E(x) 或障碍势能 B_t(x)
```

### 2.1 `Mesh`：离散系统的核心容器

`src/Mesh.hpp` 先把“离散几何”和“求解所需缓存”放在一起：

```cpp
// src/Mesh.hpp
61  Eigen::MatrixXd V_rest;   // 参考构形节点位置
62  Eigen::MatrixXd V;        // 当前构形节点位置
63  Eigen::MatrixXi F;        // 四面体索引
64  Eigen::MatrixXi SF;       // 表面三角形索引
65  Eigen::MatrixXi CE;       // 余维边段

83  Eigen::SparseMatrix<double> massMatrix; // 每个节点一个标量质量
85  Eigen::VectorXd u, lambda;              // 每个单元的 Lamé 参数
86  Eigen::VectorXd triArea;                // 3D 下实际存的是 tet 体积
92  std::vector<Eigen::Matrix<double, dim, dim>> restTriInv;

96  std::vector<std::set<int>> vNeighbor;   // 线性系统稀疏模式
97  std::vector<std::set<std::pair<int, int>>> vFLoc; // 顶点在哪些单元的哪个局部槽位
98  std::vector<std::pair<int, int>> SFEdges;
```

对应关系非常直接：

- `V_rest` 对应理论里的参考节点 $X_a$
- `V` 对应当前节点位置 $x_a$
- `F` 给出单元拓扑
- `restTriInv[e]` 对应 $D_m^{-1}$
- `triArea[e]` 对应单元权重 $V_e$
- `massMatrix` 对应时间离散中的 $M$
- `vFLoc` 是装配所需的“顶点到单元局部槽位”反向索引
- `vNeighbor` 是线性求解器的非零模式近似

一个值得注意的命名细节是：`triArea` 在模板代码里沿用了二维名字，但在三维分支中实际存的不是“三角形面积”，而是**四面体体积**。

### 2.2 `computeFeatures()`：预处理 $D_m^{-1}$、体积和邻接

`src/Mesh.cpp` 中的 `computeFeatures()` 就是在做 §0 和 §1 的预处理：

```cpp
// src/Mesh.cpp
425  restTriInv.resize(F.rows());
426  triArea.resize(F.rows());
430  for (int triI = 0; triI < F.rows(); triI++) {
431      const Eigen::Matrix<int, 1, dim + 1>& triVInd = F.row(triI);
433      vFLoc[triVInd[0]].insert(std::pair<int, int>(triI, 0));
434      vFLoc[triVInd[1]].insert(std::pair<int, int>(triI, 1));
435      vFLoc[triVInd[2]].insert(std::pair<int, int>(triI, 2));
437      vFLoc[triVInd[3]].insert(std::pair<int, int>(triI, 3));

440      const Eigen::Vector3d& P1 = V_rest.row(triVInd[0]);
441      const Eigen::Vector3d& P2 = V_rest.row(triVInd[1]);
442      const Eigen::Vector3d& P3 = V_rest.row(triVInd[2]);
445      const Eigen::Vector3d& P4 = V_rest.row(triVInd[3]);
446      X0.col(0) = P2 - P1;
447      X0.col(1) = P3 - P1;
448      X0.col(2) = P4 - P1;
449      restTriInv[triI] = X0.inverse();
455      triArea[triI] = X0.determinant() / dim / (dim - 1);
465      computeMassMatrix(igl::MASSMATRIX_TYPE_VORONOI);
```

逐行对应：

- 第 446-448 行构造的是 $D_m$
- 第 449 行就是 §1.2 的 $D_m^{-1}$
- 第 455 行在 `dim == 3` 时变成 $\det(D_m)/6$，即单元体积
- 第 433-437 行把“顶点 -> 单元局部编号”存进 `vFLoc`，供后续装配直接使用

这里还有一个很关键的工程假设：第 455 行没有取绝对值，说明作者默认**静止构形网格已经是正定向的**。如果参考网格一开始就翻转，后续弹性能和接触逻辑都会出问题。

### 2.3 四面体质量矩阵：仓库里用的是集中质量

四面体质量矩阵的三维分支在 `computeMassMatrix()` 里：

```cpp
// src/Mesh.cpp
241  else if (simplex_size == 4) {
243      if (eff_type != MASSMATRIX_TYPE_BARYCENTRIC) {
244          spdlog::info("switched to barycentric mass matrix for tetrahedra");
245      }
246      MI.resize(m * 4, 1);
247      MJ.resize(m * 4, 1);
248      MV.resize(m * 4, 1);
249      MI.block(0 * m, 0, m, 1) = F.col(0);
250      MI.block(1 * m, 0, m, 1) = F.col(1);
251      MI.block(2 * m, 0, m, 1) = F.col(2);
252      MI.block(3 * m, 0, m, 1) = F.col(3);
255      for (int i = 0; i < m; i++) {
258          v0m3.head(V.cols()) = V.row(F(i, 0)) - V.row(F(i, 3));
259          v1m3.head(V.cols()) = V.row(F(i, 1)) - V.row(F(i, 3));
260          v2m3.head(V.cols()) = V.row(F(i, 2)) - V.row(F(i, 3));
261          Scalar v = fabs(v0m3.dot(v1m3.cross(v2m3))) / 6.0;
262          MV(i + 0 * m) = v / 4.0;
263          MV(i + 1 * m) = v / 4.0;
264          MV(i + 2 * m) = v / 4.0;
265          MV(i + 3 * m) = v / 4.0;
399  sparse(MI, MJ, MV, n, n, M);
401  massMatrix *= density;
```

这正对应 §1.3 的集中质量矩阵：

$$
M_e^{\mathrm{lump}}=\frac{\rho V_e}{4}I_4.
$$

几个实现细节值得记住：

1. `massMatrix` 只有 `V.rows() x V.rows()`，也就是**每个节点一个标量质量**，不是显式的 $3n\times 3n$ 块对角矩阵。
2. 三个坐标方向共享同一个节点质量，所以惯性项写成 `mass * squaredNorm(...)` 即可。
3. 对于四面体，函数名虽然允许选择 Voronoi / barycentric，但实际上会强制切到 barycentric，也就是集中质量。

这也是为什么后面优化器里惯性项写得非常简洁。

### 2.4 `SF` 与表面三角形：体网格如何暴露给接触系统

接触发生在表面上，不发生在体单元内部。所以除了四面体列表 `F`，还必须有表面三角形 `SF`。

如果网格文件没有直接给出表面，`IglUtils::findSurfaceTris()` 会从四面体拓扑中恢复：

```cpp
// src/Utils/IglUtils.cpp
203  void IglUtils::findSurfaceTris(const Eigen::MatrixXi& TT, Eigen::MatrixXi& F)
206      std::unordered_map<Triplet, int> tri2Tet(4 * TT.rows());
207      for (int elemI = 0; elemI < TT.rows(); elemI++) {
208          const Eigen::RowVector4i& elemVInd = TT.row(elemI);
209          tri2Tet[Triplet(elemVInd[0], elemVInd[2], elemVInd[1])] = elemI;
210          tri2Tet[Triplet(elemVInd[0], elemVInd[3], elemVInd[2])] = elemI;
211          tri2Tet[Triplet(elemVInd[0], elemVInd[1], elemVInd[3])] = elemI;
212          tri2Tet[Triplet(elemVInd[1], elemVInd[2], elemVInd[3])] = elemI;
217      for (const auto& triI : tri2Tet) {
220          bool isSurfaceTriangle =
221              tri2Tet.find(Triplet(triVInd[2], triVInd[1], triVInd[0])) == tri2Tet.end()
222              && tri2Tet.find(Triplet(triVInd[1], triVInd[0], triVInd[2])) == tri2Tet.end()
223              && tri2Tet.find(Triplet(triVInd[0], triVInd[2], triVInd[1])) == tri2Tet.end();
224          if (isSurfaceTriangle) {
225              tmpF.emplace_back(triVInd[0], triVInd[1], triVInd[2]);
```

逻辑是：

- 每个四面体贡献 4 个带方向的三角面
- 如果某个面在另一个四面体里出现了反向版本，它就是内部面
- 如果找不到反向对偶面，它就是表面三角形

这相当于用“只被一个体单元拥有的面”定义边界 $\partial \Omega$。

随后 `computeFeatures()` 还会从 `SF` 中提取 `SFEdges`，为点-三角形和边-边接触约束准备表面原语。

### 2.5 网格 I/O：生成器、Gmsh、以及缺失的 `$Surface`

读入四面体网格的主入口是 `readTetMesh()`：

```cpp
// src/Utils/IglUtils.cpp
451  bool IglUtils::readTetMesh(const std::string& filePath,
459      mshio::MshSpec spec;
460      try {
461          spec = mshio::load_msh(filePath);
468      const auto& nodes = spec.nodes;
469      const auto& els = spec.elements;
478      TV.resize(vAmt, 3);
487      TT.resize(elemAmt, 4);
499      if (!findSurface) {
500          spdlog::warn("readTetMesh is finding the surface because $Surface is not supported by MshIO");
502      spdlog::info("Finding the surface triangle mesh for {:s}", filePath);
503      findSurfaceTris(TT, F);
```

这说明：即使文件里只有节点和四面体，系统也能通过 `findSurfaceTris()` 恢复表面网格。

这和课程里提供的生成脚本正好形成互补。`tools/generate_tet_block.py` 会生成一个规则块体网格：

```python
# tools/generate_tet_block.py
19  def generate_block(nx: int, ny: int, nz: int, spacing: float):
21      verts = []
22      for k in range(nz + 1):
23          for j in range(ny + 1):
24              for i in range(nx + 1):
25                  verts.append([i * spacing, j * spacing, k * spacing])
31      def orient(tet: list[int]) -> list[int]:
32          X0 = verts[tet[0]]
33          Dm = np.column_stack([verts[tet[1]] - X0, verts[tet[2]] - X0, verts[tet[3]] - X0])
34          if np.linalg.det(Dm) < 0.0:
35              tet[1], tet[2] = tet[2], tet[1]
51      tets.append(orient([v000, v100, v110, v111]))
52      tets.append(orient([v000, v100, v101, v111]))
53      tets.append(orient([v000, v001, v101, v111]))
54      tets.append(orient([v000, v001, v011, v111]))
55      tets.append(orient([v000, v010, v110, v111]))
56      tets.append(orient([v000, v010, v011, v111]))
61  def write_gmsh41(path: str, verts: np.ndarray, tets: list[list[int]]) -> None:
66      f.write("$MeshFormat\\n4.1 0 8\\n$EndMeshFormat\\n")
77      f.write("$Elements\\n")
80      for i, t in enumerate(tets):
81          f.write(f"{i + 1} {t[0] + 1} {t[1] + 1} {t[2] + 1} {t[3] + 1}\\n")
```

这个脚本做了两件很关键的事：

1. 每个小立方体切成 6 个 tetrahedra
2. 用 `orient()` 保证 $\det D_m > 0$，也就是参考单元定向一致

我实际跑了一个最小例子：

```bash
python3 tools/generate_tet_block.py --nx 1 --ny 1 --nz 1 --spacing 1.0 -o /private/tmp/tet_block_111.msh
```

输出会得到 8 个顶点、6 个四面体。文件中只有 `$Nodes` 和 `$Elements`，没有 `$Surface`；但前面的 `readTetMesh()` 仍然能正确恢复表面三角形，这正是 `findSurfaceTris()` 存在的意义。

### 2.6 `Types.hpp`：这一讲最相关的编译开关

`src/Utils/Types.hpp` 并不直接定义有限元公式，但它控制了离散流水线的执行方式：

```cpp
// src/Utils/Types.hpp
15  #define USE_TBB
16  #ifdef USE_TBB
17  #include <tbb/parallel_for.h>
19  #define TBB_NUM_THREADS (tbb::info::default_concurrency())

22  #define USE_IQRSVD
25  #define HOMOTOPY_VAR 1
26  #define BARRIER_FUNC_TYPE 2
28  #define USE_SH_LFSS
29  #define USE_SH_CCS
30  #define USE_SH_INTERSECTED
40  #define USE_DISCRETE_CMS
41  #define ADAPTIVE_KAPPA
42  #define SFCLAMPING_ORDER 1
```

本课最值得关注的是两点：

1. `USE_TBB`：后面 `Energy` 的逐单元能量、梯度、Hessian 计算都用 `parallel_for` 并行。
2. `BARRIER_FUNC_TYPE`、`ADAPTIVE_KAPPA`：它们说明离散 FEM 只是基础层，真正的 IPC 还会在其上叠加障碍势能与条件数调节。

### 2.7 从 `restTriInv` 到全局梯度：`Energy.cpp` 的装配链

虽然 syllabus 里这一讲的重点文件是 `Mesh.*` 和 `IglUtils.*`，但如果你想真正理解“内力向量与刚度矩阵的组装过程”，必须把 `src/Energy/Energy.cpp` 一起看掉。

首先是单元变形梯度与单元能量：

```cpp
// src/Energy/Energy.cpp
207  if (redoSVD) {
208      const Eigen::Matrix<int, 1, dim + 1>& triVInd = data.F.row(triI);
209      Eigen::Matrix<double, dim, dim> Xt;
210      Xt.col(0) = (data.V.row(triVInd[1]) - data.V.row(triVInd[0])).transpose();
211      Xt.col(1) = (data.V.row(triVInd[2]) - data.V.row(triVInd[0])).transpose();
213      Xt.col(2) = (data.V.row(triVInd[3]) - data.V.row(triVInd[0])).transpose();
215      F[triI] = Xt * data.restTriInv[triI];
217      svd[triI].compute(F[triI], Eigen::ComputeFullU | Eigen::ComputeFullV);
222  compute_E(svd[triI].singularValues(), data.u[triI], data.lambda[triI], energyValPerElem[triI]);
224  energyValPerElem[triI] *= data.triArea[triI];
```

这里完全对应 §1.2 和 §1.4：

- `Xt` 是当前边矩阵 $D_s$
- `data.restTriInv[triI]` 是 $D_m^{-1}$
- `F = D_s D_m^{-1}`
- `compute_E(...)` 给出能量密度 $\psi(F)$
- 再乘 `data.triArea[triI]`，就是 $\Psi_e = V_e \psi(F_e)$

接着看单元梯度如何装配到全局：

```cpp
// src/Energy/Energy.cpp
252  std::vector<Eigen::Matrix<double, dim*(dim + 1), 1>> gradient_cont(data.F.rows());
259  computeGradientByPK(data, triI, redoSVD, svd[triI], F[triI], coef, gradient_cont[triI]);
267  gradient.conservativeResize(data.V.rows() * dim);
268  gradient.setZero();
275  int _dimVI = vI * dim;
276  for (const auto FLocI : data.vFLoc[vI]) {
277      gradient.segment<dim>(_dimVI) += gradient_cont[FLocI.first].segment(FLocI.second * dim, dim);
278  }
```

这正是在做“顶点把自己参与的所有单元贡献加起来”。`vFLoc` 在这一刻派上用场：

- `FLocI.first` 是单元编号
- `FLocI.second` 是该顶点在该单元的局部序号 $0,1,2,3$

单元级梯度本身则写得更直接：

```cpp
// src/Energy/Energy.cpp
341  const Eigen::Matrix<double, dim, dim>& A = data.restTriInv[elemI];
358  Eigen::Matrix<double, dim, dim> P;
359  compute_dE_div_dF(F, svd, data.u[elemI], data.lambda[elemI], P);
362  const double w = coef * data.triArea[elemI];
363  P *= w;
365  IglUtils::dF_div_dx_mult(P, A, gradient);
```

可把它读成

$$
g_e
=
\left(\frac{\partial F_e}{\partial x_e}\right)^T
(V_e P_e).
$$

其中 `IglUtils::dF_div_dx_mult()` 就是在做 $(\partial F/\partial x)^T$ 与 PK1 应力的乘法。

最后是 Hessian：

```cpp
// src/Energy/Energy.cpp
393  Eigen::Matrix<double, dim * dim, dim * dim> wdP_div_dF;
394  const double w = coef * data.triArea[elemI];
395  compute_dP_div_dF(svd, data.u[elemI], data.lambda[elemI], wdP_div_dF, w, projectSPD);
398  Eigen::Matrix<double, dim*(dim + 1), dim * dim> wdP_div_dx;
399  IglUtils::dF_div_dx_mult<dim * dim>(wdP_div_dF.transpose(), A, wdP_div_dx, false);
400  IglUtils::dF_div_dx_mult<dim*(dim + 1)>(wdP_div_dx.transpose(), A, hessian, true);
```

这里对应的数学结构就是

$$
K_e=
\left(\frac{\partial F_e}{\partial x_e}\right)^T
\left(V_e\frac{\partial P_e}{\partial F_e}\right)
\left(\frac{\partial F_e}{\partial x_e}\right).
$$

换句话说：

- `Mesh` 提供 $D_m^{-1}$ 和 $V_e$
- 材料模型提供 $P$ 和 $\partial P/\partial F$
- `Energy` 负责完成有限元层的链式法则和装配

这就是本讲理论和上一讲材料模型真正接上的地方。

### 2.8 论文里的 $E(x)$ 在求解器里怎样落地

真正把有限元弹性能和时间离散惯性项拼到一起的是 `src/TimeStepper/Optimizer.cpp`：

```cpp
// src/TimeStepper/Optimizer.cpp
3234  energyVals[vI] = ((data.V.row(vI) - xTilta.row(vI)).squaredNorm()
3235      * data.massMatrix.coeff(vI, vI) / 2.0);
3239  energyVal += energyVals.sum();

3445  gradient.segment<dim>(vI * dim) +=
3446      (data.massMatrix.coeff(vI, vI)
3447      * (data.V.row(vI) - xTilta.row(vI)).transpose());
```

把这几行和 §1.6 对照起来看就很直接：

$$
\frac{1}{2}(x-\hat x)^T M (x-\hat x)
= \sum_{i=1}^n \frac{m_i}{2}\|x_i-\hat x_i\|^2.
$$

因为本仓库用的是节点标量质量 $m_i$，所以代码按节点逐行求和即可，不需要显式构造 $3n\times 3n$ 质量矩阵。

也正因为如此，你现在可以把整个优化器目标函数分成三层来看：

1. `Optimizer`：时间离散与惯性项
2. `Energy`：体单元弹性能、梯度、Hessian
3. 碰撞对象 / 自碰撞模块：表面距离障碍与摩擦

这三个层次合起来，正是论文里的 $B_t(x)$。

### 2.9 有限差分验证：仓库已经给你准备好了

因为这一讲第一次真正接触“单元能量 -> 全局梯度 -> 全局 Hessian”，最容易出错的不是理论，而是索引和链式法则。仓库已经提供了有限差分检查。

梯度检查：

```cpp
// src/Energy/Energy.cpp
93   double energyVal0;
94   computeEnergyVal(data, true, svd, F, 1.0, energyVal0);
96   const double h = 1.0e-6 * igl::avg_edge_length(data.V, data.F);
100  for (int vI = 0; vI < data.V.rows(); vI++) {
101      for (int dimI = 0; dimI < dim; dimI++) {
102          perturbed.V = data.V;
103          perturbed.V(vI, dimI) += h;
105          computeEnergyVal(perturbed, true, svd, F, 1.0, energyVal_perturbed);
106          gradient_finiteDiff[vI * dim + dimI] = (energyVal_perturbed - energyVal0) / h;
117  Eigen::VectorXd gradient_symbolic;
118  computeGradient(data, true, svd, F, 1.0, gradient_symbolic);
120  Eigen::VectorXd difVec = gradient_symbolic - gradient_finiteDiff;
```

Hessian 检查：

```cpp
// src/Energy/Energy.cpp
141  Eigen::VectorXd gradient0;
142  computeGradientByPK(data, true, svd, F, 1.0, gradient0);
143  const double h = 1.0e-6 * igl::avg_edge_length(data.V, data.F);
157  for (int dimI = 0; dimI < dim; dimI++) {
158      perturbed.V = data.V;
159      perturbed.V(vI, dimI) += h;
161      computeGradientByPK(perturbed, true, svd, F, 1.0, gradient_perturbed);
162      Eigen::VectorXd hessian_colI = (gradient_perturbed - gradient0) / h;
178  linSysSolver = LinSysSolver<Eigen::VectorXi, Eigen::VectorXd>::create(IPC_DEFAULT_LINSYSSOLVER);
180  linSysSolver->set_pattern(data.vNeighbor, data.DBCVertexIds);
182  computeHessianByPK(data, true, svd, F, 1.0, linSysSolver, false);
```

验证公式就是最标准的：

$$
\frac{\partial E}{\partial x_i}
\approx \frac{E(x+h e_i)-E(x)}{h},
\qquad
\frac{\partial^2 E}{\partial x_j \partial x_i}
\approx
\frac{g_j(x+h e_i)-g_j(x)}{h}.
$$

实践建议：

- 梯度相对误差通常应显著小于 $10^{-4}$
- Hessian 相对误差会更敏感，但趋势上应随 $h$ 变小而先下降后受舍入误差限制
- 如果梯度对、Hessian 不对，优先检查装配索引和对称填充
- 如果单元能量就不对，先回头检查 $D_m^{-1}$、体积权重和单元定向

---

## 三、论文精读

这一讲的论文阅读重点不在“重新发明四面体 FEM”，而在于看懂：论文默认读者已经接受了一个空间离散后的系统，并直接在这个离散系统上构造增量势能与接触障碍。

### 3.1 Section 2 中关于时间离散的关键段落

#### 中文转述

论文先说明：系统已经被有限元离散，未知量是所有节点位置组成的向量 $x$，质量矩阵是有限元质量矩阵 $M$，弹性能是超弹性能 $\Psi(x)$。在这种前提下，对时间做离散后，可以直接把时间步更新写成一个增量势能的最小化问题。以隐式欧拉为例，

$$
E(x, x^t, v^t)
= \frac{1}{2}(x-\hat x)^T M (x-\hat x)
- h^2 x^T f_d
+ h^2 \Psi(x),
$$

其中 $\hat x = x^t + hv^t + h^2 M^{-1}f_e$。换句话说，只要你已经有了离散质量矩阵、离散弹性能和节点位置变量，就可以把时间步更新交给一个无约束最优化问题来完成。

#### 阅读笔记

1. 这里的 $x$ 是**节点位置向量**，不是位移场，也不是某个连续函数的系数抽象符号。
2. 这里的 $\Psi(x)$ 不是“连续材料能量密度”，而是**已经对所有四面体积分并求和后的离散总弹性能**。
3. 这就是为什么本仓库里 `Mesh` 和 `Energy` 必须先把四面体 FEM 建好，`Optimizer` 才能在其上写出时间离散势能。
4. 如果你不先明白本讲的有限元离散，论文里的 $E(x)$ 看起来会像一个从天而降的黑盒目标函数；其实它只是离散化后的牛顿第二定律。

### 3.2 Section 4.1：Barrier-augmented incremental potential

#### 中文转述

为了满足所有接触对 $k\in\mathcal{C}$ 的距离约束 $d_k(x)>0$，论文构造了一个连续障碍函数 $b(d_k(x))$。这个障碍函数只在原语接近接触时才会产生明显排斥，远离时为零。于是时间步势能 $E(x)$ 被增强为

$$
B_t(x)=E(x, x^t, v^t)+\kappa\sum_{k\in\mathcal{C}} b(d_k(x)),
$$

其中 $\kappa>0$ 是自适应的条件数控制参数。这样一来，原本带接触约束的动力学问题就被转换成了一个无约束优化问题，只是目标函数多了一组在接触附近迅速增大的障碍项。

#### 阅读笔记

1. 论文并没有在这一节重新解释 $M$ 和 $\Psi(x)$ 从何而来，它默认这些量已经由有限元空间离散准备好了。
2. 接触障碍项依赖的是**表面原语之间的距离**，这解释了为什么 `Mesh` 里既要有体单元 `F`，又要有表面三角形 `SF` 和表面边 `SFEdges`。
3. 体内弹性与表面接触共享同一个优化变量 $x$，所以一次牛顿迭代会同时更新四面体的变形状态和表面原语的相对位置。
4. 从建模上看，IPC 并没有“替代有限元”，而是在有限元之上再叠加一个针对接触的屏障层。

### 3.3 本讲帮你补上的“隐式假设”

论文真正隐含但没有展开的前提有三条：

1. $x\in\mathbb{R}^{3n}$ 来自节点位置自由度，而不是连续场直接优化。
2. $M$ 来自网格与密度，即本讲的质量矩阵离散。
3. $\Psi(x)$ 来自四面体单元能量求和，即本讲的 $V_e\psi(F_e)$ 装配。

这也是为什么想读懂 IPC 论文，必须先把本讲和前两讲吃透。

---

## 四、课后练习

1. **概念题**：解释为什么线性四面体单元内部的 $\nabla_X N_a$ 与 $F$ 都是常量。这个性质会带来什么优点，又会限制什么精度？

2. **推导题**：从
   $$
   M_e(a,b)=\rho\int_{T_e} N_aN_b\,dV
   $$
   出发，推导线性四面体的一致质量矩阵
   $$
   \frac{\rho V_e}{20}
   \begin{bmatrix}
   2&1&1&1\\
   1&2&1&1\\
   1&1&2&1\\
   1&1&1&2
   \end{bmatrix}
   $$
   并验证其按行求和后得到集中质量矩阵。

3. **数值题**：给定四面体
   $$
   X_1=(0,0,0),\ 
   X_2=(2,0,0),\ 
   X_3=(0,1,0),\ 
   X_4=(0,0,3),
   $$
   计算 $D_m$、$D_m^{-1}$、体积 $V_e$ 和四个形函数梯度 $\nabla_X N_a$。

4. **代码阅读题**：说明为什么 `src/Mesh.cpp` 里的 `triArea` 在三维里其实代表 tetrahedron volume。继续追踪它在 `src/Energy/Energy.cpp` 中如何同时影响能量、梯度和 Hessian。

5. **实现题**：运行
   ```bash
   python3 tools/generate_tet_block.py --nx 2 --ny 1 --nz 1 --spacing 0.5 -o /private/tmp/block211.msh
   ```
   先手算顶点数和四面体数，再说明如果文件里没有 `$Surface` 段，`readTetMesh()` 会如何恢复表面三角形。

---

## 五、术语表

| 英文 | 中文 | 首次出现 |
|------|------|----------|
| tetrahedron | 四面体 | §0.1 |
| shape function | 形函数 | §0.1 |
| barycentric coordinates | 重心坐标 | §0.1 |
| reference tetrahedron | 参考四面体 | §0.1 |
| rest configuration | 参考构形 / 静止构形 | §0.2 |
| current configuration | 当前构形 | §1.1 |
| material edge matrix | 材料边矩阵 | §0.2 |
| deformation gradient | 变形梯度 | §1.2 |
| consistent mass matrix | 一致质量矩阵 | §1.3 |
| lumped mass matrix | 集中质量矩阵 | §1.3 |
| assembly | 装配 | §1.5 |
| PK1 stress | 第一类 Piola-Kirchhoff 应力 | §1.4 |
| incremental potential | 增量势能 | §1.6 |
| barrier-augmented incremental potential | 障碍增强增量势能 | §1.6 |
| surface triangle | 表面三角形 | §2.4 |

---

## 六、下节预告

这一讲我们把连续弹性体压缩成了离散节点系统，并得到了 $M$、$\Psi_h(x)$ 和单元装配规则。下一讲会继续回答一个更关键的问题：**为什么把它们放进隐式时间积分后，就会自然出现论文里的增量势能 $E(x)$？**

到那时，你会看到“质量矩阵 + 弹性能 + 上一时刻状态”如何组合成一个牛顿法可以直接最小化的目标函数，这也是 IPC 真正开始进入求解器层的地方。
