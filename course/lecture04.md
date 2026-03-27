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

推导其实很直接。这里参考坐标写成

$$
\hat X=(\xi,\eta,\zeta)^T,
\qquad
\nabla_{\hat X}=
\begin{bmatrix}
\partial/\partial \xi\\
\partial/\partial \eta\\
\partial/\partial \zeta
\end{bmatrix}.
$$

因此只要分别对四个形函数做偏导即可：

$$
N_1(\xi,\eta,\zeta)=1-\xi-\eta-\zeta
\ \Longrightarrow\
\frac{\partial N_1}{\partial \xi}=-1,\ 
\frac{\partial N_1}{\partial \eta}=-1,\ 
\frac{\partial N_1}{\partial \zeta}=-1,
$$

所以

$$
\nabla_{\hat X}N_1=
\begin{bmatrix}
\partial N_1/\partial \xi\\
\partial N_1/\partial \eta\\
\partial N_1/\partial \zeta
\end{bmatrix}
=
\begin{bmatrix}-1\\-1\\-1\end{bmatrix}.
$$

同理，

$$
N_2(\xi,\eta,\zeta)=\xi
\ \Longrightarrow\
\frac{\partial N_2}{\partial \xi}=1,\ 
\frac{\partial N_2}{\partial \eta}=0,\ 
\frac{\partial N_2}{\partial \zeta}=0,
$$

$$
N_3(\xi,\eta,\zeta)=\eta
\ \Longrightarrow\
\frac{\partial N_3}{\partial \xi}=0,\ 
\frac{\partial N_3}{\partial \eta}=1,\ 
\frac{\partial N_3}{\partial \zeta}=0,
$$

$$
N_4(\xi,\eta,\zeta)=\zeta
\ \Longrightarrow\
\frac{\partial N_4}{\partial \xi}=0,\ 
\frac{\partial N_4}{\partial \eta}=0,\ 
\frac{\partial N_4}{\partial \zeta}=1.
$$

于是就得到上面的四个梯度向量。

从几何上也可以这样理解：线性四面体的形函数本身就是一次函数，而一次函数的梯度一定是常数，所以它们在整个单元内不会随位置变化。再结合

$$
\sum_{a=1}^4 N_a = 1
\quad\Longrightarrow\quad
\sum_{a=1}^4 \nabla_{\hat X}N_a = 0,
$$

也能快速检查结果是否自洽：

$$
\begin{bmatrix}-1\\-1\\-1\end{bmatrix}
+
\begin{bmatrix}1\\0\\0\end{bmatrix}
+
\begin{bmatrix}0\\1\\0\end{bmatrix}
+
\begin{bmatrix}0\\0\\1\end{bmatrix}
=
\begin{bmatrix}0\\0\\0\end{bmatrix}.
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

这一步可以直接从形函数定义展开。因为

$$
N_1=1-\xi-\eta-\zeta,\qquad
N_2=\xi,\qquad
N_3=\eta,\qquad
N_4=\zeta,
$$

所以

$$
\begin{aligned}
X(\xi,\eta,\zeta)
&=\sum_{a=1}^4 N_a X_a \\
&=(1-\xi-\eta-\zeta)X_1+\xi X_2+\eta X_3+\zeta X_4 \\
&=X_1+\xi(X_2-X_1)+\eta(X_3-X_1)+\zeta(X_4-X_1).
\end{aligned}
$$

把三条边向量并成矩阵列，就得到

$$
X(\xi,\eta,\zeta)
=X_1+
\begin{bmatrix}
X_2-X_1 & X_3-X_1 & X_4-X_1
\end{bmatrix}
\begin{bmatrix}
\xi\\\eta\\\zeta
\end{bmatrix}
=X_1+D_m
\begin{bmatrix}
\xi\\\eta\\\zeta
\end{bmatrix}.
$$

这说明线性四面体的几何映射是一个**仿射映射**（affine map）。

“仿射”的意思是：它不是纯线性映射 $AX$，而是

$$
X(\hat X)=b+A\hat X
$$

这种“线性变换 + 平移”的形式。这里

$$
b=X_1,\qquad
A=D_m,\qquad
\hat X=
\begin{bmatrix}
\xi\\\eta\\\zeta
\end{bmatrix}.
$$

直观上看，参考四面体里从顶点 $\hat X_1=(0,0,0)$ 出发，沿着三个参考坐标轴方向各走 $\xi,\eta,\zeta$，经过矩阵 $D_m$ 之后，就变成了在材料四面体里沿三条实际边

$$
X_2-X_1,\quad X_3-X_1,\quad X_4-X_1
$$

的线性组合，然后再整体平移到顶点 $X_1$ 附近。

其 Jacobian 就是 $D_m$，因此体积满足

$$
\boxed{
V_e=\frac{|\det D_m|}{6}
}
$$

这里 Jacobian 是对参考坐标求导：

$$
\frac{\partial X}{\partial \hat X}
=
\frac{\partial}{\partial (\xi,\eta,\zeta)}
\left(
X_1+D_m
\begin{bmatrix}
\xi\\\eta\\\zeta
\end{bmatrix}
\right)
=D_m.
$$

之所以平移项 $X_1$ 消失，是因为常数对坐标求导为零；真正决定局部拉伸、剪切、翻转的，就是线性部分 $D_m$。

体积公式则来自多元积分里的变量替换。参考单元上的体积元满足

$$
dV = |\det D_m|\, d\hat V,
$$

因此材料四面体的体积为

$$
V_e
=\int_{T_e} dV
=\int_{\hat T} |\det D_m|\, d\hat V
=|\det D_m|\int_{\hat T} d\hat V.
$$

而标准参考四面体

$$
\hat T=\{(\xi,\eta,\zeta)\mid \xi\ge 0,\eta\ge 0,\zeta\ge 0,\xi+\eta+\zeta\le 1\}
$$

的体积正好是

$$
\operatorname{vol}(\hat T)=\frac{1}{6},
$$

所以

$$
V_e=|\det D_m|\,\operatorname{vol}(\hat T)=\frac{|\det D_m|}{6}.
$$

你也可以把它理解成一个更熟悉的几何公式：三个边向量

$$
X_2-X_1,\quad X_3-X_1,\quad X_4-X_1
$$

张成的平行六面体体积是 $|\det D_m|$，而四面体体积正好是它的 $1/6$。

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

这一步的核心只是把上一节已经算出的参考梯度代进去。因为在参考四面体中

$$
\nabla_{\hat X}N_2=
\begin{bmatrix}1\\0\\0\end{bmatrix}=e_1,\qquad
\nabla_{\hat X}N_3=
\begin{bmatrix}0\\1\\0\end{bmatrix}=e_2,\qquad
\nabla_{\hat X}N_4=
\begin{bmatrix}0\\0\\1\end{bmatrix}=e_3,
$$

所以把它们代入

$$
\nabla_X N_a = D_m^{-T}\nabla_{\hat X}N_a
$$

就立刻得到

$$
\nabla_X N_2 = D_m^{-T}e_1,\quad
\nabla_X N_3 = D_m^{-T}e_2,\quad
\nabla_X N_4 = D_m^{-T}e_3.
$$

这里的 $e_1,e_2,e_3$ 没有什么神秘之处，它们只是三维标准基：

$$
e_1=\begin{bmatrix}1\\0\\0\end{bmatrix},\quad
e_2=\begin{bmatrix}0\\1\\0\end{bmatrix},\quad
e_3=\begin{bmatrix}0\\0\\1\end{bmatrix}.
$$

也就是说，$N_2,N_3,N_4$ 在参考坐标里分别只对 $\xi,\eta,\zeta$ 这一个坐标“敏感”，所以它们的参考梯度正好就是三个坐标轴方向。

特别地，

$$
\nabla_X N_2 = D_m^{-T}e_1,\quad
\nabla_X N_3 = D_m^{-T}e_2,\quad
\nabla_X N_4 = D_m^{-T}e_3,
$$

更进一步，如果把

$$
D_m=
\begin{bmatrix}
d_1 & d_2 & d_3
\end{bmatrix},
\qquad
d_1=X_2-X_1,\ d_2=X_3-X_1,\ d_3=X_4-X_1,
$$

那么

$$
D_m^T \nabla_X N_2 = e_1,\quad
D_m^T \nabla_X N_3 = e_2,\quad
D_m^T \nabla_X N_4 = e_3.
$$

拿第一式来说，它等价于

$$
d_1\cdot \nabla_X N_2 = 1,\qquad
d_2\cdot \nabla_X N_2 = 0,\qquad
d_3\cdot \nabla_X N_2 = 0.
$$

这很有几何意义：沿着边 $d_1=X_2-X_1$ 走，$N_2$ 以单位速度增长；沿另外两条边 $d_2,d_3$ 走，$N_2$ 不变。所以 $\nabla_X N_2$ 正是“在材料四面体里，哪个方向最能让 $N_2$ 增大”的那个向量。$N_3,N_4$ 完全同理。

因此，$D_m^{-T}$ 的作用可以理解成：它把参考单元中的坐标轴方向梯度 $e_1,e_2,e_3$，转换成材料空间里的真实梯度方向。之所以是逆转置而不是逆矩阵，是因为梯度属于协变量（covector），在坐标变换下按逆转置变换。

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

这条式子不是凭空写出来的，它本质上就是**连续介质版的牛顿第二定律**：

$$
\text{质量}\times \text{加速度}=\text{内力}+\text{外力}.
$$

只不过对连续体来说，受力对象不再是“一个质点”，而是材料体中的任意一个小体积块。

#### 1.1.1 先从最熟悉的动量守恒开始

如果在当前构形 $\Omega_t$ 里写动量平衡，最常见的强形式是

$$
\rho\,\ddot{x}=\nabla_x\cdot \sigma + b,
$$

其中：

- $\rho$ 是当前密度
- $\sigma$ 是 Cauchy 应力
- $b$ 是单位当前体积上的体力
- $\nabla_x\cdot \sigma$ 表示周围材料通过应力传来的净内力密度

它的意义很直接：当前时刻某个很小的体积元，之所以会加速，是因为周围材料通过表面 traction 拉它，加上重力这类体力一起作用。

#### 1.1.2 为什么会有散度项

对当前构形中的任意小区域 $\omega_t\subset \Omega_t$，牛顿第二定律写成积分形式就是

$$
\frac{d}{dt}\int_{\omega_t}\rho \dot{x}\, dv
=
\int_{\partial \omega_t} t\, da
+
\int_{\omega_t} b\, dv,
$$

其中表面力满足 Cauchy 公式

$$
t=\sigma n.
$$

这里的 $n$ 是区域边界 $\partial \omega_t$ 上的**单位外法向量**（unit outward normal）：

- “法向”表示它垂直于边界表面
- “外”表示它指向区域 $\omega_t$ 的外侧，而不是内侧
- “单位”表示它的长度是 $1$

所以，对边界上的每一个表面点，都有一个对应的方向 $n=n(x)$。如果你把 $\omega_t$ 想成当前构形中的一个很小材料块，那么 $n$ 就是这个材料块表面朝外的法向方向。

之所以要引入 $n$，是因为应力本身不是一个单独的力向量，而是一个**二阶张量**：它需要知道“你在看哪一个方向的截面”，才能告诉你这个截面上承受的表面力方向和大小。Cauchy 公式

$$
t=\sigma n
$$

说的正是这件事：

- 给定一个单位法向 $n$
- 张量 $\sigma$ 作用到这个法向上
- 得到的向量 $t$ 就是这个截面上的**单位面积表面力**（traction）

因此，边界总表面力就是把所有边界面元上的 traction 累加起来：

$$
\int_{\partial \omega_t} t\, da
=
\int_{\partial \omega_t}\sigma n\, da.
$$

这个式子并不是说 “$\nabla_x\cdot \sigma$ 的积分先等于 traction”，而是先有**边界上的真实表面力总和**

$$
\int_{\partial \omega_t} t\, da,
$$

再用 $t=\sigma n$ 把它改写成

$$
\int_{\partial \omega_t}\sigma n\, da.
$$

然后才使用散度定理，把这个边界积分改写成体积分。

如果你以前没接触过散度定理，可以先把它当成下面这条非常重要的“体内源汇 = 边界流出”公式：

$$
\int_{\partial \omega} q\cdot n\, da
=
\int_{\omega}\nabla\cdot q\, dv.
$$

这里：

- $\omega$ 是空间中的一个体积区域
- $\partial \omega$ 是它的边界表面
- $n$ 是边界上的单位外法向
- $q(x)$ 是一个向量场，比如流体速度场、热流向量场，或者别的“会流动”的量

这条公式的直觉意思是：

- 左边：有多少“东西”穿过边界流出去
- 右边：体内一共创造了多少“净流出趋势”

所以散度 $\nabla\cdot q$ 可以粗略理解为“这个点附近是不是在往外冒东西”。如果

$$
\nabla\cdot q > 0,
$$

说明这个点附近更像一个“源”；如果

$$
\nabla\cdot q < 0,
$$

说明它更像一个“汇”；如果散度是零，就表示局部流入和流出大致平衡。

更具体一点，在三维里如果

$$
q=
\begin{bmatrix}
q_1\\q_2\\q_3
\end{bmatrix},
$$

那么

$$
\nabla\cdot q
=
\frac{\partial q_1}{\partial x_1}
+
\frac{\partial q_2}{\partial x_2}
+
\frac{\partial q_3}{\partial x_3}.
$$

它衡量的就是：沿三个坐标方向看，这个向量场是不是总体在向外发散。

一个一维版本更容易看懂。假设区间是 $[a,b]$，向量场退化成标量函数 $q(x)$，那么散度定理就变成微积分基本定理：

$$
\int_a^b \frac{dq}{dx}\,dx = q(b)-q(a).
$$

这个式子可以直接按“边界净流出”来理解。

在一维里，区域 $\omega=[a,b]$ 的边界不是一个曲面，而只是两个端点：

$$
\partial \omega = \{a,b\}.
$$

这两个端点的**外法向**要分别看：

- 在左端点 $a$，朝区域外侧的方向是向左，所以外法向是 $n(a)=-1$
- 在右端点 $b$，朝区域外侧的方向是向右，所以外法向是 $n(b)=+1$

因此，一维里的“边界通量”

$$
\int_{\partial \omega} q\,n
$$

就不再是曲面积分，而只是两个边界点贡献的相加：

$$
\int_{\partial \omega} q\,n
=
q(a)\,(-1)+q(b)\,(+1)
=
q(b)-q(a).
$$

这正好就是右边那一项。

如果把 $q(x)$ 想成“沿着 $x$ 轴方向的流量”，那么：

- $q(b)$ 是从右端流出的量
- $q(a)$ 前面带负号，是因为左端的外法向朝左；如果 $q(a)$ 本身朝右，它其实是在**流入**区间，而不是流出

所以

$$
q(b)-q(a)
$$

就是“右端流出减去左端流入”，也就是整个区间的**净流出**。

而左边

$$
\int_a^b \frac{dq}{dx}\,dx
$$

表示区间内部把局部变化率 $\frac{dq}{dx}$ 全部累加起来。于是微积分基本定理告诉你：

- 内部总变化量
- 恰好等于边界净流出

这就是散度定理在一维里的完整含义。

再从图像上理解一下也很直观：

- 如果 $q(x)$ 在区间内逐渐增大，那么通常 $q(b)>q(a)$，净流出为正
- 如果 $q(x)$ 在区间内逐渐减小，那么通常 $q(b)<q(a)$，净流出为负
- 如果 $q(x)$ 是常数，那么 $q'(x)=0$，同时 $q(b)-q(a)=0$，说明流入和流出正好平衡

右边是边界上的净流出，左边是区间内部的累积变化率。三维散度定理本质上就是这件事的高维推广。

所以在连续介质里，一旦某个物理量的边界通量能写成“某个场和法向的乘积”，就往往能用散度定理把边界积分改写成体积分，这正是从表面力走到内力密度的关键一步。

于是

$$
\int_{\partial \omega_t} t\, da
=
\int_{\partial \omega_t}\sigma n\, da.
$$

再用散度定理，

$$
\int_{\partial \omega_t}\sigma n\, da
=
\int_{\omega_t}\nabla_x\cdot \sigma\, dv.
$$

这里用的是**张量版本的散度定理**。它和向量场的公式

$$
\int_{\partial \omega} q\cdot n\, da
=
\int_{\omega}\nabla\cdot q\, dv
$$

完全同一个结构，只是现在 $q$ 不再是向量，而是矩阵/张量 $\sigma$。

如果把应力写成分量形式

$$
\sigma=
\begin{bmatrix}
\sigma_{11}&\sigma_{12}&\sigma_{13}\\
\sigma_{21}&\sigma_{22}&\sigma_{23}\\
\sigma_{31}&\sigma_{32}&\sigma_{33}
\end{bmatrix},
\qquad
n=
\begin{bmatrix}
n_1\\n_2\\n_3
\end{bmatrix},
$$

那么

$$
\sigma n=
\begin{bmatrix}
\sigma_{11}n_1+\sigma_{12}n_2+\sigma_{13}n_3\\
\sigma_{21}n_1+\sigma_{22}n_2+\sigma_{23}n_3\\
\sigma_{31}n_1+\sigma_{32}n_2+\sigma_{33}n_3
\end{bmatrix}.
$$

也就是说，$\sigma n$ 的每一个分量，都是某一行应力向量场与法向 $n$ 的点积。于是可以对三行分别使用普通散度定理：

$$
\int_{\partial \omega_t}(\sigma n)_i\, da
=
\int_{\omega_t}\sum_{j=1}^3 \frac{\partial \sigma_{ij}}{\partial x_j}\, dv.
$$

把三个分量重新拼回向量，就得到

$$
\int_{\partial \omega_t}\sigma n\, da
=
\int_{\omega_t}\nabla_x\cdot \sigma\, dv,
$$

其中

$$
\nabla_x\cdot \sigma=
\begin{bmatrix}
\partial_{x_1}\sigma_{11}+\partial_{x_2}\sigma_{12}+\partial_{x_3}\sigma_{13}\\
\partial_{x_1}\sigma_{21}+\partial_{x_2}\sigma_{22}+\partial_{x_3}\sigma_{23}\\
\partial_{x_1}\sigma_{31}+\partial_{x_2}\sigma_{32}+\partial_{x_3}\sigma_{33}
\end{bmatrix}.
$$

所以，$\nabla_x\cdot \sigma$ 可以理解成“单位体积内，由于周围应力分布不均而产生的净内力密度”。如果应力在一个小区域里完全均匀，那么进入和流出的表面力会彼此抵消，散度就是零；只有应力有空间变化时，才会留下净内力。

因为这个等式对任意小区域都成立，所以积分形式就变成局部微分形式

$$
\rho\,\ddot{x}=\nabla_x\cdot \sigma + b.
$$

所以，散度项并不神秘，它只是“表面应力总和”经过散度定理改写后的体积密度表达。

#### 1.1.3 为什么又换成参考构形

有限元里，尤其是大变形弹性里，通常更喜欢把方程写在**参考构形** $\Omega_0$ 上，而不是当前构形 $\Omega_t$ 上。原因很实际：

- 网格节点 $X_a$ 在参考构形里是固定编号的，不会随时间改变连通关系
- 形函数 $N_a(X)$ 自然定义在参考单元上
- 材料参数、单元积分、质量矩阵都更方便在参考域里组织

因此我们把当前构形中的方程拉回参考构形。

#### 1.1.4 从 Cauchy 应力变到 Piola 应力

设变形梯度

$$
F=\frac{\partial x}{\partial X},
\qquad J=\det F.
$$

当前构形和参考构形之间有两个标准变换：

$$
\rho_0 = J\rho,
\qquad
P = J\,\sigma\,F^{-T}.
$$

这两条公式分别来自**质量守恒**和**表面力守恒**。

##### 1.1.4.1 为什么 $\rho_0 = J\rho$

先看密度变换。设参考构形中的一个小体积元是 $dV$，变形后在当前构形中变成体积元 $dv$。变形梯度的行列式

$$
J=\det F
$$

描述的正是局部体积缩放率，所以

$$
dv = J\, dV.
$$

另一方面，同一块材料在变形前后质量不变，因此

$$
dm = \rho_0\, dV = \rho\, dv.
$$

把 $dv = J\, dV$ 代进去：

$$
\rho_0\, dV = \rho\, J\, dV.
$$

消去 $dV$，得到

$$
\boxed{\rho_0 = J\rho.}
$$

它的物理意义非常直接：

- 如果材料局部被拉伸，$J>1$，当前体积变大，所以当前密度 $\rho$ 变小
- 如果材料局部被压缩，$J<1$，当前体积变小，所以当前密度 $\rho$ 变大

因此参考密度 $\rho_0$ 可以理解成“单位参考体积的质量”，当前密度 $\rho$ 则是“单位当前体积的质量”。

##### 1.1.4.2 为什么 $P = J\sigma F^{-T}$

再看应力变换。这里“**真实受力必须一致**”这句话，意思需要说得更精确一些：

- 我们讨论的是**同一块材料面元**
- 它在参考构形里记成 $N\,dA$
- 在当前构形里记成 $n\,da$

虽然这两个记法对应的法向、面积都变了，但它们描述的是**同一个物理对象**在**同一时刻**承受的那一个实际表面力向量。

也就是说，一块材料小面片受到的真实力，不能因为你换了一套坐标、或者把它记到参考构形上，就变成另一个力。变化的只是：

- 你用的是参考面积 $dA$ 还是当前面积 $da$
- 你用的是参考法向 $N$ 还是当前法向 $n$
- 你因此采用的是哪一种应力张量来“记账”

所以这里“一致”的意思不是说

$$
PN=\sigma n
$$

这种逐点逐量纲的简单相等，而是说**乘上对应面元后得到的实际力向量相同**：

$$
P N\, dA = \sigma n\, da.
$$

左边是“按参考构形记账”得到的力，右边是“按当前构形记账”得到的力；它们表示的是同一个真实表面力。

从这个角度看，你也可以把 $P$ 理解为一个“换算器”：

- $\sigma$ 把当前法向 $n$ 映成单位当前面积上的 traction
- $P$ 把参考法向 $N$ 映成单位参考面积上的 traction

两者不是说数值本身处处相同，而是说它们对同一块面元积分出来的总力必须一致。

你提到“是不是说转换到参考构形再转换回当前构形是完全可逆”，可以这样理解：

- 在几何上，只要变形是局部可逆的，也就是 $F$ 可逆、$J=\det F>0$，那么参考面元和当前面元之间的变换确实是可逆的
- 在这种前提下，用 $P$ 和用 $\sigma$ 只是同一个物理受力的两种等价表示
- 但更准确的说法不是“受力数值本身不变”，而是“对应同一块材料面元的实际力向量不变”

设参考构形中的一个小面元写成

$$
N\, dA,
$$

其中 $N$ 是参考表面的单位法向，$dA$ 是参考面积。变形之后，这个面元在当前构形中变成

$$
n\, da,
$$

其中 $n$ 是当前表面的单位法向，$da$ 是当前面积。

两者之间满足著名的 **Nanson 公式**：

$$
n\, da = J F^{-T} N\, dA.
$$

这条公式的意思是：参考构形里的“法向面积向量” $N\,dA$，经过变形后，会变成当前构形里的“法向面积向量” $n\,da$，变换矩阵正是 $J F^{-T}$。

这里你可以先记一个学习判断：

- **需要掌握直观意义和会用**：是
- **需要在第一次学 FEM 时熟练背出完整微分几何推导**：不是

对这门课来说，更重要的是你知道它在做什么、为什么能用来推导 $P=J\sigma F^{-T}$，以及为什么法向面积向量的变换不是简单的 $FN$。

如果想看它怎么来的，可以用一个很短的面元推导。

设参考构形里某个小面元由两条切向量张成：

$$
dX^{(1)},\qquad dX^{(2)}.
$$

那么这个面元对应的**法向面积向量**就是

$$
N\,dA = dX^{(1)} \times dX^{(2)}.
$$

变形之后，这两条切向量会被 $F$ 映射成

$$
dx^{(1)} = F\,dX^{(1)},\qquad
dx^{(2)} = F\,dX^{(2)}.
$$

因此当前构形中的法向面积向量为

$$
n\,da
=
dx^{(1)} \times dx^{(2)}
=
(F\,dX^{(1)})\times(F\,dX^{(2)}).
$$

这时用到一个关键恒等式：

$$
(Fa)\times(Fb)=J\,F^{-T}(a\times b).
$$

把 $a=dX^{(1)}, b=dX^{(2)}$ 代进去，就得到

$$
n\,da
=
J\,F^{-T}(dX^{(1)}\times dX^{(2)})
=
J\,F^{-T}(N\,dA),
$$

也就是

$$
\boxed{n\, da = J F^{-T} N\, dA.}
$$

所以 Nanson 公式本质上就是：**面元的法向面积向量在变形下如何变化**。

它为什么不是 $FN\,dA$ 呢？因为法向量不是普通切向量。切向量沿着表面走，所以直接乘 $F$；但法向面积向量既包含方向，也包含面积，而且必须保持“与变形后表面垂直”这个性质，因此它按

$$
J F^{-T}
$$

来变换，而不是按 $F$ 变换。

你也可以把它拆成两部分理解：

- $F^{-T}$：负责把参考法向变成当前法向对应的方向
- $J$：负责补上面积缩放

所以 $J F^{-T} N\,dA$ 不是单纯的单位法向，而是已经把“方向 + 面积”一起编码进去的**法向面积向量**。

如果只想抓最核心的记忆点，可以记成一句话：

> 切向量乘 $F$，法向面积向量乘 $J F^{-T}$。

现在看同一个面元上的真实表面力。当前构形里根据 Cauchy 公式，

$$
t\, da = \sigma n\, da.
$$

如果我们想把它改写成参考构形上的形式，就定义一个参考表面 traction：

$$
t_0 = P N,
$$

使得同一个真实力也能写成

$$
t_0\, dA = P N\, dA.
$$

因为两边描述的是同一块材料面元上的同一个力，所以必须满足

$$
P N\, dA = \sigma n\, da.
$$

再代入 Nanson 公式

$$
n\, da = J F^{-T} N\, dA,
$$

得到

$$
P N\, dA = \sigma (J F^{-T} N\, dA)
= J \sigma F^{-T} N\, dA.
$$

消去 $dA$，并且这个关系对任意法向 $N$ 都成立，所以

$$
\boxed{P = J\,\sigma\,F^{-T}.}
$$

这就是第一类 Piola-Kirchhoff 应力的来源。

##### 1.1.4.3 如何直观理解这两个公式

这两条变换本质上都在做同一件事：把“按当前构形度量的量”改写成“按参考构形度量的量”。

- $\rho_0 = J\rho$：把“每单位当前体积的质量”改写成“每单位参考体积的质量”
- $P = J\sigma F^{-T}$：把“每单位当前面积的表面力”改写成“每单位参考面积的表面力”

它们之所以都会带一个 $J$，原因也一致：当前体积/面积和参考体积/面积之间存在几何缩放。

这里 $P$ 就是第一类 Piola-Kirchhoff 应力。它的作用可以理解成：把“当前表面上的力”重新记到“参考表面”上。

对应地，散度项也满足 Piola 变换公式

$$
\nabla_X\cdot P = J\,\nabla_x\cdot \sigma.
$$

把空间形式

$$
\rho\,\ddot{x}=\nabla_x\cdot \sigma + b
$$

两边同时乘上 $J$，得到

$$
J\rho\,\ddot{x}=J\,\nabla_x\cdot \sigma + Jb.
$$

再用

$$
J\rho=\rho_0,\qquad J\,\nabla_x\cdot \sigma=\nabla_X\cdot P,
$$

就得到参考构形下的形式

$$
\rho_0 \ddot{x}=\nabla_X\cdot P + f_{\mathrm{ext}},
$$

其中通常把

$$
f_{\mathrm{ext}}:=Jb
$$

记成单位参考体积上的外力密度。

#### 1.1.5 这条方程到底在说什么

现在再看

$$
\rho_0 \ddot{x}(X,t)=\nabla_X\cdot P(X,t)+f_{\mathrm{ext}}(X,t),
$$

它的物理意义就很清楚了：

- 左边 $\rho_0\ddot{x}$：参考体积上的惯性力密度
- 右边第一项 $\nabla_X\cdot P$：周围材料通过内部应力传来的净内力密度
- 右边第二项 $f_{\mathrm{ext}}$：重力等外力造成的体力密度

所以它仍然是“惯性 = 内力 + 外力”，只是所有量都改成了**参考构形上的表达**。

#### 1.1.6 为什么后面有限元会从它出发

因为一旦写成参考构形形式，后面就能非常自然地做两件事：

1. 用形函数近似位移/位置场
2. 对参考单元做数值积分，把 PDE 变成节点自由度上的 ODE

这就是从连续体动力学走到有限元离散的真正起点。

其中：

- $X$ 是材料坐标（material coordinate）
- $x(X,t)$ 是当前位置
- $P$ 是第一类 Piola-Kirchhoff 应力（PK1 stress）
- $\rho_0$ 是参考密度

要把这条连续 PDE 变成有限元可处理的离散系统，通常先做两步：

1. 把强形式改写成弱形式
2. 再用形函数把未知场和测试函数都限制到一个有限维空间里

如果你第一次在这里被“测试函数 + 散度项分部积分 + 边界项”同时卡住，建议先读专题讲义 `note_weak_form_from_zero.md`，再回来看下面这一段。

先看第一步。所谓弱形式，就是取任意一个足够光滑的测试函数 $w(X)$，把它乘到强形式上，再对整个参考域积分：

$$
\int_{\Omega_0} \rho_0 \ddot{x}\cdot w\, dV
=
\int_{\Omega_0} (\nabla_X\cdot P)\cdot w\, dV
+
\int_{\Omega_0} f_{\mathrm{ext}}\cdot w\, dV.
$$

其中中间那一项含有散度，不方便直接做有限元离散，所以对它做分部积分。利用张量版积分分部公式，

$$
\int_{\Omega_0} (\nabla_X\cdot P)\cdot w\, dV
=
-\int_{\Omega_0} P:\nabla_X w\, dV
+
\int_{\partial \Omega_0} (P N)\cdot w\, dA,
$$

这一步如果直接看结论会有点跳，最稳妥的理解方式是把它按分量展开。

先记住两个定义：

$$
(\nabla_X\cdot P)_i=\sum_{J=1}^3 \frac{\partial P_{iJ}}{\partial X_J},
\qquad
P:\nabla_X w=\sum_{i=1}^3\sum_{J=1}^3 P_{iJ}\frac{\partial w_i}{\partial X_J}.
$$

因此左边可以写成

$$
\int_{\Omega_0} (\nabla_X\cdot P)\cdot w\, dV
=
\int_{\Omega_0}
\sum_{i=1}^3
\left(
\sum_{J=1}^3 \frac{\partial P_{iJ}}{\partial X_J}
\right)
w_i\, dV.
$$

交换求和和积分：

$$
=
\sum_{i=1}^3\sum_{J=1}^3
\int_{\Omega_0}
\frac{\partial P_{iJ}}{\partial X_J} w_i\, dV.
$$

现在对每一项都做一次最普通的一维分部积分。把它看成

$$
\int \frac{\partial P_{iJ}}{\partial X_J} w_i
$$

中的导数从 $P_{iJ}$ 挪到 $w_i$ 上，就得到

$$
\int_{\Omega_0}
\frac{\partial P_{iJ}}{\partial X_J} w_i\, dV
=
-\int_{\Omega_0}
P_{iJ}\frac{\partial w_i}{\partial X_J}\, dV
+
\int_{\partial\Omega_0}
P_{iJ}N_J w_i\, dA.
$$

把所有 $i,J$ 项重新求和：

$$
\int_{\Omega_0} (\nabla_X\cdot P)\cdot w\, dV
=
-\sum_{i,J}\int_{\Omega_0} P_{iJ}\frac{\partial w_i}{\partial X_J}\, dV
+
\sum_{i,J}\int_{\partial\Omega_0} P_{iJ}N_J w_i\, dA.
$$

第一项正好就是

$$
-\int_{\Omega_0} P:\nabla_X w\, dV.
$$

第二项则可以识别成

$$
\int_{\partial\Omega_0}(PN)\cdot w\, dA,
$$

因为

$$
(PN)_i=\sum_{J=1}^3 P_{iJ}N_J.
$$

于是就得到

$$
\boxed{
\int_{\Omega_0} (\nabla_X\cdot P)\cdot w\, dV
=
-\int_{\Omega_0} P:\nabla_X w\, dV
+
\int_{\partial \Omega_0} (P N)\cdot w\, dA
}
$$

这个公式本质上就是“散度项的积分分部”。它和一维里

$$
\int_a^b u'(x)v(x)\,dx
=
-\int_a^b u(x)v'(x)\,dx + [u(x)v(x)]_a^b
$$

是同一件事，只不过现在：

- 标量导数 $u'$ 换成了张量散度 $\nabla_X\cdot P$
- 标量乘积 $uv'$ 换成了双重点积 $P:\nabla_X w$
- 端点边界项换成了曲面边界项 $(PN)\cdot w$

这里：

- $N$ 是参考边界上的单位外法向
- $P:\nabla_X w=\sum_{i,j}P_{ij}\frac{\partial w_i}{\partial X_j}$ 是双重点积

因此，弱形式就是

$$
\boxed{
\int_{\Omega_0} \rho_0 \ddot{x}\cdot w\, dV
+
\int_{\Omega_0} P:\nabla_X w\, dV
=
\int_{\Omega_0} f_{\mathrm{ext}}\cdot w\, dV
+
\int_{\partial \Omega_0} (P N)\cdot w\, dA
}
$$

对所有测试函数 $w$ 都成立。

如果暂时忽略 Neumann 边界力，或者把边界 traction 并入外力项，那么常见的简化写法是

$$
\int_{\Omega_0} \rho_0 \ddot{x}\cdot w\, dV
+
\int_{\Omega_0} P:\nabla_X w\, dV
=
\int_{\Omega_0} f_{\mathrm{ext}}\cdot w\, dV.
$$

这个式子比强形式更适合有限元，原因有两个：

1. 不再要求 $x$ 具有很强的二阶可微性，分段线性函数也能放进去
2. 导数从 $\nabla_X\cdot P$ 转移到了测试函数 $\nabla_X w$ 上，单元装配会更自然

接下来才进入有限元近似。式子

$$
x_h(X,t)=\sum_{a=1}^{n} N_a(X)x_a(t)
$$

的意思不是“随便凑一个和”，而是在说：

- 连续位置场 $x(X,t)$ 本来在每个材料点 $X$ 上都有一个值
- 有限元不再保留所有点的自由度，只保留网格节点上的值 $x_a(t)$
- 单元内部任意一点的位置，用这些节点值通过形函数插值得到

所以 $x_h$ 是对真实连续场 $x$ 的一个有限维近似。

$$
x_h(X,t)=\sum_{a=1}^{n} N_a(X)x_a(t),
$$

这里 $x_a(t)\in\mathbb{R}^3$ 是第 $a$ 个节点的当前位置，$N_a$ 是全局形函数。你可以把它理解成：

- 当 $X$ 正好落在节点 $a$ 上时，$N_a(X)=1$，其余形函数为 $0$，所以 $x_h(X,t)=x_a(t)$
- 当 $X$ 在单元内部时，$x_h(X,t)$ 是周围几个节点位置的加权平均
- 对线性四面体来说，这个插值在每个单元内是仿射的，因此单元内的变形梯度是常数

测试函数也用同一组形函数展开：

$$
w_h(X)=\sum_{a=1}^{n} N_a(X)w_a.
$$

下面看“代回弱形式”到底发生了什么。先用省略边界项的弱形式：

$$
\int_{\Omega_0} \rho_0 \ddot{x}\cdot w\, dV
+
\int_{\Omega_0} P:\nabla_X w\, dV
=
\int_{\Omega_0} f_{\mathrm{ext}}\cdot w\, dV.
$$

把

$$
x_h(X,t)=\sum_{b=1}^{n} N_b(X)x_b(t),
\qquad
w_h(X)=\sum_{a=1}^{n} N_a(X)w_a
$$

代进去，第一项变成

$$
\int_{\Omega_0} \rho_0 \ddot{x}_h\cdot w_h\, dV
=
\int_{\Omega_0}
\rho_0
\left(\sum_{b=1}^n N_b \ddot{x}_b\right)
\cdot
\left(\sum_{a=1}^n N_a w_a\right)\, dV.
$$

把求和展开并交换积分与求和：

$$
=
\sum_{a=1}^n\sum_{b=1}^n
w_a\cdot
\left(
\int_{\Omega_0}\rho_0 N_a N_b\, dV
\right)\ddot{x}_b.
$$

这就自然产生了质量矩阵块

$$
M_{ab}=
\int_{\Omega_0}\rho_0 N_a N_b\, dV\ I_{3\times 3}.
$$

同理，内力项变成

$$
\int_{\Omega_0} P:\nabla_X w_h\, dV
=
\int_{\Omega_0}
P:
\left(
\sum_{a=1}^n \nabla_X N_a \otimes w_a
\right)dV
=
\sum_{a=1}^n
w_a\cdot
\left(
\int_{\Omega_0} (\nabla_X N_a)^T P\, dV
\right).
$$

因此可以把第 $a$ 个节点对应的内力定义成

$$
f^{\mathrm{int}}_a
=
\int_{\Omega_0} (\nabla_X N_a)^T P\, dV.
$$

外力项同样写成

$$
\int_{\Omega_0} f_{\mathrm{ext}}\cdot w_h\, dV
=
\sum_{a=1}^n
w_a\cdot
\left(
\int_{\Omega_0} N_a f_{\mathrm{ext}}\, dV
\right),
$$

于是第 $a$ 个节点对应的外力可以定义为

$$
f^{\mathrm{ext}}_a
=
\int_{\Omega_0} N_a f_{\mathrm{ext}}\, dV.
$$

把三项合起来，弱形式就变成

$$
\sum_{a=1}^n
w_a\cdot
\left(
\sum_{b=1}^n M_{ab}\ddot{x}_b
+
f^{\mathrm{int}}_a
-
f^{\mathrm{ext}}_a
\right)=0.
$$

这里最关键的一步是：每个 $w_a\in\mathbb{R}^3$ 都是任意的。既然这个式子对任意测试系数都成立，那么括号里每一项都必须单独为零，于是得到每个节点的离散平衡方程：

$$
\sum_{b=1}^n M_{ab}\ddot{x}_b + f^{\mathrm{int}}_a = f^{\mathrm{ext}}_a,
\qquad a=1,\dots,n.
$$

这就是“PDE 被压缩成节点自由度方程”的准确含义。

再把所有节点的三维位置按顺序堆叠起来：

$$
\boxed{
x=
\begin{bmatrix}
x_1\\x_2\\ \vdots \\ x_n
\end{bmatrix}
\in \mathbb{R}^{3n}
}
$$

这里并不是说“一个三维问题突然变成了一维长向量”，而是说：我们只是把所有节点的未知坐标分量统一收集到一个代数向量里，方便写成矩阵形式。具体来说，

$$
x_a=
\begin{bmatrix}
x_{a1}\\x_{a2}\\x_{a3}
\end{bmatrix}
\in\mathbb{R}^3,
$$

所以总未知数个数就是

$$
3\times n.
$$

例如，如果网格有 $n=1000$ 个节点，那么未知向量 $x$ 的维数就是 $3000$。

对应地，所有节点加速度、内力、外力也都按同样方式堆叠：

$$
\ddot{x}=
\begin{bmatrix}
\ddot{x}_1\\ \ddot{x}_2\\ \vdots\\ \ddot{x}_n
\end{bmatrix},
\qquad
f^{\mathrm{int}}=
\begin{bmatrix}
f^{\mathrm{int}}_1\\ f^{\mathrm{int}}_2\\ \vdots\\ f^{\mathrm{int}}_n
\end{bmatrix},
\qquad
f^{\mathrm{ext}}=
\begin{bmatrix}
f^{\mathrm{ext}}_1\\ f^{\mathrm{ext}}_2\\ \vdots\\ f^{\mathrm{ext}}_n
\end{bmatrix}.
$$

于是所有节点方程就能统一写成一条矩阵式：

$$
M\ddot{x}+f^{\mathrm{int}}=f^{\mathrm{ext}}.
$$

再进一步，如果内力来自离散弹性能

$$
\Psi_h(x),
$$

那么

$$
f^{\mathrm{int}} = \nabla_x \Psi_h(x),
$$

就得到后面常见的形式

$$
M\ddot{x}+\nabla_x\Psi_h(x)=f^{\mathrm{ext}}.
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

这个式子来自上一节弱形式里的惯性项。因为

$$
\int_{T_e}\rho\,\ddot{x}_h\cdot w_h\,dV
=
\sum_{a,b}
w_a\cdot
\left(
\rho\int_{T_e}N_aN_b\,dV
\right)\ddot{x}_b,
$$

所以单元质量矩阵的 $(a,b)$ 元自然就是

$$
\rho\int_{T_e}N_aN_b\,dV.
$$

下面看这个积分为什么会变成那个熟悉的 `2-1-1-1` 矩阵。

先把积分拉回标准参考四面体 $\hat T$。因为线性四面体映射是仿射的，Jacobian 为常数，所以

$$
dV = |\det D_m|\, d\hat V = 6V_e\, d\hat V.
$$

因此

$$
\int_{T_e}N_aN_b\,dV
=
6V_e\int_{\hat T}\hat N_a\hat N_b\,d\hat V,
$$

其中 $\hat N_a$ 是参考四面体上的形函数：

$$
\hat N_1=1-\xi-\eta-\zeta,\quad
\hat N_2=\xi,\quad
\hat N_3=\eta,\quad
\hat N_4=\zeta.
$$

由于四个顶点在参考单元中是完全对称的，只需要计算两种情况：

1. 对角项：$\int_{\hat T}\hat N_a^2\,d\hat V$
2. 非对角项：$\int_{\hat T}\hat N_a\hat N_b\,d\hat V\ (a\neq b)$

#### 1.3.1 非对角项为什么是 $\frac{V_e}{20}$

例如取

$$
\hat N_2\hat N_3 = \xi\eta.
$$

则

$$
\int_{\hat T}\xi\eta\,d\hat V
=
\int_0^1\int_0^{1-\xi}\int_0^{1-\xi-\eta}\xi\eta\,d\zeta\,d\eta\,d\xi.
$$

先对 $\zeta$ 积分：

$$
=
\int_0^1\int_0^{1-\xi}\xi\eta(1-\xi-\eta)\,d\eta\,d\xi
=
\frac{1}{120}.
$$

因此

$$
\int_{T_e}N_2N_3\,dV
=
6V_e\cdot \frac{1}{120}
=
\frac{V_e}{20}.
$$

所以所有非对角项都相同，都是

$$
\int_{T_e}N_aN_b\,dV=\frac{V_e}{20},
\qquad a\neq b.
$$

#### 1.3.2 对角项为什么是 $\frac{V_e}{10}$

例如取

$$
\hat N_2^2=\xi^2.
$$

则

$$
\int_{\hat T}\xi^2\,d\hat V
=
\int_0^1\int_0^{1-\xi}\int_0^{1-\xi-\eta}\xi^2\,d\zeta\,d\eta\,d\xi
=
\frac{1}{60}.
$$

因此

$$
\int_{T_e}N_2^2\,dV
=
6V_e\cdot \frac{1}{60}
=
\frac{V_e}{10}.
$$

所以所有对角项都相同，都是

$$
\int_{T_e}N_a^2\,dV=\frac{V_e}{10}.
$$

把这两类结果合起来：

$$
M_e^{\mathrm{cons}}(a,b)
=
\rho
\begin{cases}
\dfrac{V_e}{10}, & a=b,\\[4pt]
\dfrac{V_e}{20}, & a\neq b,
\end{cases}
$$

于是就得到

$$
M_e^{\mathrm{cons}}
=
\frac{\rho V_e}{20}
\begin{bmatrix}
2&1&1&1\\
1&2&1&1\\
1&1&2&1\\
1&1&1&2
\end{bmatrix}.
$$

你也可以做一个快速自检：每一行之和都是

$$
\frac{\rho V_e}{20}(2+1+1+1)=\frac{\rho V_e}{4},
$$

正好表示“这个单元的总质量 $\rho V_e$，按一致质量的方式分摊后，每个节点对应的行和都是四分之一单元质量”。这也正是后面集中质量矩阵的来源。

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

这里之所以会出现 $\otimes I_3$，是因为前面写出的

$$
M_e^{\mathrm{cons}}(a,b)=\rho\int_{T_e}N_aN_b\,dV
$$

其实只是**标量场**的质量矩阵，也就是假设每个节点只有一个自由度时的结果。

但真实弹性体里，每个节点的位置是三维向量

$$
x_a=
\begin{bmatrix}
x_{a1}\\x_{a2}\\x_{a3}
\end{bmatrix},
$$

所以每个节点其实有三个自由度：$x,y,z$ 三个坐标分量。此时单元插值写成

$$
x_h(X)=\sum_{a=1}^4 N_a(X)x_a,
$$

把它代回惯性项

$$
\int_{T_e}\rho\,\ddot{x}_h\cdot w_h\,dV
$$

后，会得到

$$
\sum_{a,b=1}^4
\ddot{x}_b^T
\left(
\rho\int_{T_e}N_aN_b\,dV\ I_3
\right)
w_a.
$$

注意这里括号中的系数不是标量，而是

$$
\left(\rho\int_{T_e}N_aN_b\,dV\right)I_3.
$$

原因很简单：惯性项里做的是向量点积，

$$
\ddot{x}_b\cdot w_a
=
\ddot{x}_{b1}w_{a1}+\ddot{x}_{b2}w_{a2}+\ddot{x}_{b3}w_{a3},
$$

所以同一个标量质量系数，会同样地作用在 $x,y,z$ 三个分量上，而且不同坐标分量之间**没有交叉耦合**。也就是说：

- 节点 $a$ 和节点 $b$ 之间会通过 $N_aN_b$ 发生耦合
- 但同一个节点块内部，$x,y,z$ 三个方向的质量系数完全一样

这正是 Kronecker 积

$$
M_e^{\mathrm{cons}}\otimes I_3
$$

的含义：把标量问题里的每个矩阵元素，复制成一个 $3\times 3$ 的对角块。

例如，如果标量质量矩阵是

$$
M_e^{\mathrm{cons}}=
\begin{bmatrix}
m_{11}&m_{12}&m_{13}&m_{14}\\
m_{21}&m_{22}&m_{23}&m_{24}\\
m_{31}&m_{32}&m_{33}&m_{34}\\
m_{41}&m_{42}&m_{43}&m_{44}
\end{bmatrix},
$$

那么向量质量矩阵就是一个 $12\times 12$ 矩阵：

$$
M_{e,\mathrm{vec}}^{\mathrm{cons}}=
\begin{bmatrix}
m_{11}I_3&m_{12}I_3&m_{13}I_3&m_{14}I_3\\
m_{21}I_3&m_{22}I_3&m_{23}I_3&m_{24}I_3\\
m_{31}I_3&m_{32}I_3&m_{33}I_3&m_{34}I_3\\
m_{41}I_3&m_{42}I_3&m_{43}I_3&m_{44}I_3
\end{bmatrix}.
$$

这说明：一个四面体单元有 $4$ 个节点、每个节点 $3$ 个坐标自由度，所以总共有 $12$ 个局部自由度。

更重要的是，要理解 $M$ 的物理含义。

在连续体里，惯性项是

$$
\rho\,\ddot{x},
$$

意思是“单位体积的质量密度 $\rho$ 乘以加速度 $\ddot{x}$，得到惯性力密度”。离散之后，对应的式子变成

$$
M\ddot{x}.
$$

所以 $M$ 的本质就是：**连续质量分布在有限元节点上的离散表示**，或者说，是把“节点加速度”转换成“节点惯性力”的线性算子。

如果你把它和质点系统类比，会更容易理解：

- 单个质点：牛顿第二定律是 $m\ddot{q}=f$
- 多个彼此独立的质点：就是对角矩阵形式 $M\ddot{q}=f$
- 有限元连续体：质量分布不是集中在点上，而是分布在整个单元内部，所以离散后一般得到带耦合项的质量矩阵 $M$

因此，$M_{ab}$ 表示的可以理解成：节点 $b$ 的加速度，会在多大程度上对节点 $a$ 的虚功/惯性响应产生贡献。

对一致质量矩阵来说，这种贡献不是只落在自己节点上，还会通过形函数重叠传播到同一单元里的其他节点，所以会出现非对角项。

而对集中质量矩阵来说，我们人为把这些耦合忽略掉，把质量全部压到对角线上，于是变成更像“若干个离散质点”的形式。

一致质量矩阵的优点是更忠实地反映单元内部的质量耦合；缺点是全局矩阵不是对角的，时间积分与线性代数成本都会更高。

把每一行求和并集中到对角线上，就得到**集中质量矩阵**（lumped mass matrix）：

$$
\boxed{
M_e^{\mathrm{lump}}=\frac{\rho V_e}{4}I_4
}
$$

其向量形式仍然是对每个坐标分量重复同样的节点质量。

你完全可以把它直观地理解成：我们给 FEM 系统中的每个节点分配了一个“等效质量”。

以线性四面体为例，单元总质量是

$$
\rho V_e,
$$

集中质量矩阵就是把这部分质量平均分给四个节点，所以每个节点分到

$$
\frac{\rho V_e}{4}.
$$

如果考虑三维情况，那么这个节点质量会同时作用在该节点的 $x,y,z$ 三个坐标方向上。

不过要注意，这是一种**离散记账方式**，不是说物理上真的把连续材料变成了四个带质量的小球；它只是用“节点质量”的方式来近似连续体的质量分布。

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

#### 1.5.1 一个最小数值例子：局部 Hessian 如何装到全局

先用一个**标量版本**看装配，因为它最容易看清索引。假设全局只有 5 个节点，标量自由度向量是

$$
x=
\begin{bmatrix}
x_0&x_1&x_2&x_3&x_4
\end{bmatrix}^T.
$$

现在有两个四面体单元：

$$
e_0=(0,1,2,3),\qquad e_1=(1,2,3,4).
$$

它们共享节点 $1,2,3$。假设两个单元各自的局部 Hessian 恰好是

$$
K_{e_0}=
\begin{bmatrix}
2&-1&0&-1\\
-1&2&-1&0\\
0&-1&2&-1\\
-1&0&-1&2
\end{bmatrix},
\qquad
K_{e_1}=
\begin{bmatrix}
3&-1&0&-2\\
-1&3&-2&0\\
0&-2&3&-1\\
-2&0&-1&3
\end{bmatrix}.
$$

那么装配到全局时：

- $K_{e_0}$ 的第 0,1,2,3 行列分别加到全局节点 0,1,2,3
- $K_{e_1}$ 的第 0,1,2,3 行列分别加到全局节点 1,2,3,4

为了看清楚“累加”这个过程，最好分两步写。

第一步，只装配第一个单元 $e_0=(0,1,2,3)$。此时全局矩阵里只有前四个节点被填到，所以

$$
K^{(0)}=
\begin{bmatrix}
2&-1&0&-1&0\\
-1&2&-1&0&0\\
0&-1&2&-1&0\\
-1&0&-1&2&0\\
0&0&0&0&0
\end{bmatrix}.
$$

第二步，再把第二个单元 $e_1=(1,2,3,4)$ 的局部矩阵加进去。它不会覆盖前面的值，而是按对应全局节点

$$
1,2,3,4
$$

继续做累加。于是最终全局 Hessian 变成

$$
K=
\begin{bmatrix}
2&-1&0&-1&0\\
-1&5&-2&0&-2\\
0&-2&5&-3&0\\
-1&0&-3&5&-1\\
0&-2&0&-1&3
\end{bmatrix}.
$$

这里最值得注意的是“共享节点上的累加”：

- 全局 $(1,1)$ 位置同时收到 $K_{e_0}(1,1)=2$ 和 $K_{e_1}(0,0)=3$，所以变成 $5$
- 全局 $(2,3)$ 位置同时收到 $K_{e_0}(2,3)=-1$ 和 $K_{e_1}(1,2)=-2$，所以变成 $-3$

这就是装配的本质：**局部矩阵不是覆盖到全局上，而是按拓扑索引散射并累加到全局矩阵里。**

再看和本仓库更一致的**三维向量版本**。对一个四面体，局部自由度不是 4 个，而是 12 个：

$$
x_e=
\begin{bmatrix}
x_0\\x_1\\x_2\\x_3
\end{bmatrix},
\qquad x_i\in\mathbb{R}^3,
\qquad x_e\in\mathbb{R}^{12}.
$$

因此局部 Hessian $K_e$ 是一个 $12\times 12$ 矩阵。更自然的看法是把它当成一个 $4\times 4$ 的块矩阵，每个块是 $3\times 3$：

$$
K_e=
\begin{bmatrix}
K_{00}&K_{01}&K_{02}&K_{03}\\
K_{10}&K_{11}&K_{12}&K_{13}\\
K_{20}&K_{21}&K_{22}&K_{23}\\
K_{30}&K_{31}&K_{32}&K_{33}
\end{bmatrix},
\qquad K_{ij}\in\mathbb{R}^{3\times 3}.
$$

如果某个单元的全局顶点编号是

$$
(7,10,13,20),
$$

那么这 4 个局部顶点对应到全局自由度区间就是

$$
7\mapsto [21,22,23],\quad
10\mapsto [30,31,32],\quad
13\mapsto [39,40,41],\quad
20\mapsto [60,61,62].
$$

例如局部块 $K_{12}$ 的含义是：

- 行对应局部顶点 1，也就是全局顶点 10
- 列对应局部顶点 2，也就是全局顶点 13

所以它要加到全局 Hessian 的

$$
K[30\!:\!32,\ 39\!:\!41]
$$

这个 $3\times 3$ 子块里。

如果另一个单元也同时包含顶点 10 和 13，那么它的对应局部块也会继续加到这个同一个全局子块上。这就是为什么全局 Hessian 既稀疏，又带有“共享节点耦合”。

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

#### 2.7.1 把上面的数值例子和代码逐行对照

如果你想真正看懂“局部 Hessian 怎样进全局矩阵”，最关键的是这三步：

1. 先为每个单元算出一个局部 $12\times 12$ Hessian
2. 记住这个单元 4 个局部顶点分别对应哪些全局顶点
3. 把局部矩阵的每个 $3\times 3$ 块累加到对应的全局块中

代码里正是这样做的。

先看单元局部 Hessian 的产生：

```cpp
// src/Energy/IsotropicEnergy.cpp
185  std::vector<Eigen::Matrix<double, dim*(dim + 1), dim*(dim + 1)>> triHessians(data.F.rows());
193  computeHessianByPK(data, triI, redoSVD,
195      triHessians[triI], vInds[triI],
```

在三维里，`dim*(dim+1)=12`，所以 `triHessians[triI]` 就是第 `triI` 个四面体的局部 $12\times 12$ Hessian，也就是前面例子里的 $K_e$。

接着看单元到全局顶点编号的记录：

```cpp
// src/Energy/IsotropicEnergy.cpp
311  vInd[0] = ... triVInd[0];
312  vInd[1] = ... triVInd[1];
313  vInd[2] = ... triVInd[2];
315  vInd[3] = ... triVInd[3];
```

这里的 `vInd` 就是单元局部顶点到全局顶点的映射。如果某个单元顶点编号是

$$
(7,10,13,20),
$$

那么这一行结束后就相当于记录了

```text
local 0 -> global 7
local 1 -> global 10
local 2 -> global 13
local 3 -> global 20
```

然后进入真正的装配循环：

```cpp
// src/Energy/IsotropicEnergy.cpp
207  for (const auto FLocI : data.vFLoc[vI]) {
208      IglUtils::addBlockToMatrix<dim>(
209          triHessians[FLocI.first].block(FLocI.second * dim, 0, dim, dim * (dim + 1)),
210          vInds[FLocI.first], FLocI.second, linSysSolver);
211  }
```

这里每个量分别是什么意思：

- `vI`：当前正在处理的全局顶点
- `data.vFLoc[vI]`：这个顶点参与了哪些单元，以及在这些单元里是第几个局部顶点
- `FLocI.first`：单元编号
- `FLocI.second`：这个顶点在该单元中的局部编号 `0/1/2/3`

所以这一段代码的逻辑是：

- 取出“全局顶点 `vI` 参与的某个单元 `elemI`”
- 从该单元的局部 Hessian `triHessians[elemI]` 里，截取属于这个局部顶点的那一整行块
- 再根据 `vInds[elemI]` 把这行块加到全局矩阵正确的位置

注意第 209 行取出的不是单个 $3\times 3$ 小块，而是

$$
3\times 12
$$

的一整行块。比如局部顶点编号是 1，那么取出的就是

$$
\begin{bmatrix}
K_{10}&K_{11}&K_{12}&K_{13}
\end{bmatrix},
$$

它会被一次性加到全局顶点 10 对应的三行上。

真正执行“分块散射”的是 `addBlockToMatrix`：

```cpp
// src/Utils/IglUtils.hpp
35  int rowStart = index[rowIndI] * dim;
48  if (index[0] >= 0) { ... addCoeff(rowStart,     index[0] * dim + 0, block(0, 0)); ... }
63  if (index[1] >= 0) { ... addCoeff(rowStart,     index[1] * dim + 0, block(0, dim)); ... }
80  if (index[2] >= 0) { ... addCoeff(rowStart,     index[2] * dim + 0, block(0, 2 * dim)); ... }
95  if (index[3] >= 0) { ... addCoeff(rowStart,     index[3] * dim + 0, block(0, 3 * dim)); ... }
```

把它翻译成数学就是：

- `rowStart = index[rowIndI] * 3` 先找到这一行块该写到全局哪三行
- 然后把局部行块里的 4 个 $3\times 3$ 子块，分别加到 4 个全局列块

还是用刚才那个单元

$$
(7,10,13,20)
$$

举例。如果当前 `rowIndI = 1`，那么：

- `rowStart = 10 * 3 = 30`
- 行块对应全局行 `30,31,32`

随后 `addBlockToMatrix` 会把

- `block(:,0:2)` 加到全局列 `21,22,23`，也就是块 $K_{10}$
- `block(:,3:5)` 加到全局列 `30,31,32`，也就是块 $K_{11}$
- `block(:,6:8)` 加到全局列 `39,40,41`，也就是块 $K_{12}$
- `block(:,9:11)` 加到全局列 `60,61,62`，也就是块 $K_{13}$

这和前面理论里说的“局部块 $K_{12}$ 要加到全局块 $K[30\!:\!32,39\!:\!41]$”完全一致。

最后再回头看 `vFLoc` 的作用。它是在预处理时建立的：

```cpp
// src/Mesh.cpp
433  vFLoc[triVInd[0]].insert(std::pair<int, int>(triI, 0));
434  vFLoc[triVInd[1]].insert(std::pair<int, int>(triI, 1));
435  vFLoc[triVInd[2]].insert(std::pair<int, int>(triI, 2));
437  vFLoc[triVInd[3]].insert(std::pair<int, int>(triI, 3));
```

这表示：对每个全局顶点，提前记住“我属于哪些单元、在这些单元里我是第几个局部顶点”。这样装配时就不用每次遍历所有单元去找包含某个顶点的元素，效率会高很多。

把理论和代码合起来，整个流程可以压缩成一句话：

> `computeHessianByPK(elem)` 负责算单元局部 $12\times12$；`vInds` 负责告诉它这 12 个局部自由度对应哪些全局顶点；`addBlockToMatrix` 负责把这些 $3\times3$ 子块累加到全局稀疏矩阵的正确位置。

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

### 3.4 结构化提取补充：Eq. (5) 里的 $M$ 和 $\Psi(x)$ 从哪里来

`paper.extract/document.md` 在 Section 4.1 给出 barrier-augmented IP 时，直接把

$$
B_t(x)=E(x,x^t,v^t)+\kappa\sum_{k\in C} b(d_k(x))
$$

写成了一个“看起来已经完全离散”的目标。论文正文没有回头解释的是：这里的每个量都建立在本讲的有限元离散之上。

更明确地说，

$$
\Psi(x)=\sum_{e=1}^{N_{\mathrm{tet}}} V_e \,\psi(F_e(x)),
\qquad
F_e(x)=D_s(x)D_m^{-1},
$$

而

$$
M=\text{assemble}\big(M_e(\rho,V_e)\big).
$$

所以从连续体到 IPC 目标函数，真正的对象流是：

$$
\text{weak form}
\;\to\;
\text{tet FEM discretization}
\;\to\;
M,\ \Psi(x)
\;\to\;
E(x,x^t,v^t)
\;\to\;
B_t(x).
$$

这也是为什么第 4 讲虽然表面上还没碰接触，却已经把后面所有 barrier、Newton、line search 里的“体内弹性那一半”全部准备好了。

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
