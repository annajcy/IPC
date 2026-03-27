# 专题讲义：从强形式到弱形式的零基础桥梁

> **所属部分**：第一部分 · 问题定义与连续介质力学基础
> **定位**：`lecture04` 中“从强形式到弱形式”的独立数学桥梁
> **建议阅读顺序**：先读 `lecture04 §1.1.1–1.1.5`，再读本专题，最后回看 `lecture04 §1.1.6`
> **目标**：从零看懂测试函数、散度项分部积分、边界项、虚功意义，以及为什么 FEM 需要弱形式

---

## 1. 为什么这份讲义值得单开

如果你第一次看到

$$
\int_{\Omega_0} (\nabla_X\cdot P)\cdot w\, dV
=
-\int_{\Omega_0} P:\nabla_X w\, dV
+
\int_{\partial \Omega_0} (P N)\cdot w\, dA,
$$

最容易卡住的通常不是“某一步算错了”，而是根本不知道整件事在干什么。初学者最常见的四个卡点是：

1. 为什么明明在写动量平衡，式子里却突然冒出了一个测试函数 $w$？
2. 为什么真实的表面力明明写在边界上，最后却变成了体内的散度项 $\nabla_x\cdot \sigma$ 或 $\nabla_X\cdot P$？
3. 为什么
   $$
   \int (\nabla_X\cdot P)\cdot w
   $$
   可以变成
   $$
   -\int P:\nabla_X w + \int (PN)\cdot w
   $$
   这种看起来完全不同的形式？
4. 为什么只做了这一步，有限元离散一下子就变得自然了？

这份讲义要解决的就是这四个问题。

如果把整份讲义压缩成一句话，它的主线就是：

$$
\boxed{
\text{弱形式的核心动作，就是把导数从应力 } P \text{ 身上转移到测试函数 } w \text{ 身上。}
}
$$

这个动作看起来像一个纯数学技巧，但它同时完成了三件事：

1. 把强形式中的“散度”改写成更适合有限元的形式；
2. 自动生成边界上的 traction 项；
3. 把连续 PDE 变成“可以拿形函数去测试”的积分方程。

所以它不是一段可有可无的推导，而是连续介质力学走向 FEM 的门。

---

## 2. 最小预备知识

这一节只做一件事：把后面会反复出现的符号都先翻译成人话。

### 2.1 标量、向量、矩阵

- **标量**（scalar）就是一个数，比如 $3$、$\rho_0$、$J$
- **向量**（vector）是一列数，比如
  $$
  w=
  \begin{bmatrix}
  w_1\\
  w_2\\
  w_3
  \end{bmatrix}
  $$
- **矩阵**（matrix）是一个长方形数组，比如
  $$
  P=
  \begin{bmatrix}
  P_{11}&P_{12}&P_{13}\\
  P_{21}&P_{22}&P_{23}\\
  P_{31}&P_{32}&P_{33}
  \end{bmatrix}
  $$

在这份讲义里：

- $w$ 是向量场
- $P$ 是二阶张量，也可以暂时直接把它看成一个 $3\times 3$ 矩阵场
- $x(X,t)$ 也是向量场，因为每个材料点都有一个三维当前位置

### 2.2 点积与双重点积

两个向量 $a,b\in\mathbb{R}^3$ 的点积是

$$
a\cdot b = a_1b_1+a_2b_2+a_3b_3.
$$

两个同型矩阵 $A,B\in\mathbb{R}^{3\times 3}$ 的**双重点积**（double contraction）定义为

$$
A:B=\sum_{i=1}^3\sum_{J=1}^3 A_{iJ}B_{iJ}.
$$

也就是说，先把对应位置的 9 个元素逐个相乘，再把结果全部加起来。

例如

$$
A=
\begin{bmatrix}
1&2&0\\
0&-1&3\\
4&0&2
\end{bmatrix},
\qquad
B=
\begin{bmatrix}
5&0&1\\
2&3&0\\
1&1&-2
\end{bmatrix},
$$

那么

$$
A:B
=
1\cdot 5 + 2\cdot 0 + 0\cdot 1
+ 0\cdot 2 + (-1)\cdot 3 + 3\cdot 0
+ 4\cdot 1 + 0\cdot 1 + 2\cdot (-2)
=2.
$$

所以以后看到 $P:\nabla_X w$，你可以先把它翻译成一句话：

> “应力矩阵 $P$ 和测试函数梯度矩阵 $\nabla_X w$ 做逐项乘加。”

### 2.3 梯度与散度

#### 标量函数的梯度

如果 $\phi(X_1,X_2,X_3)$ 是一个标量函数，那么它的梯度是

$$
\nabla_X \phi =
\begin{bmatrix}
\dfrac{\partial \phi}{\partial X_1}\\
\dfrac{\partial \phi}{\partial X_2}\\
\dfrac{\partial \phi}{\partial X_3}
\end{bmatrix}.
$$

它告诉你：$\phi$ 往哪个方向增长最快。

#### 向量函数的梯度

如果

$$
w(X)=
\begin{bmatrix}
w_1(X)\\
w_2(X)\\
w_3(X)
\end{bmatrix},
$$

那么它的梯度是一个矩阵：

$$
\nabla_X w =
\begin{bmatrix}
\dfrac{\partial w_1}{\partial X_1} & \dfrac{\partial w_1}{\partial X_2} & \dfrac{\partial w_1}{\partial X_3}\\
\dfrac{\partial w_2}{\partial X_1} & \dfrac{\partial w_2}{\partial X_2} & \dfrac{\partial w_2}{\partial X_3}\\
\dfrac{\partial w_3}{\partial X_1} & \dfrac{\partial w_3}{\partial X_2} & \dfrac{\partial w_3}{\partial X_3}
\end{bmatrix}.
$$

这里我们采用和 `lecture04` 一样的约定：第 $i$ 行第 $J$ 列是

$$
(\nabla_X w)_{iJ}=\frac{\partial w_i}{\partial X_J}.
$$

#### 矩阵场的散度

如果 $P(X)$ 是一个 $3\times 3$ 矩阵场，那么它的散度是一个向量：

$$
(\nabla_X\cdot P)_i=\sum_{J=1}^3\frac{\partial P_{iJ}}{\partial X_J}.
$$

也就是说：**对矩阵的每一行分别求一次向量散度，最后拼成一个三维向量。**

把它完整写出来就是

$$
\nabla_X\cdot P=
\begin{bmatrix}
\dfrac{\partial P_{11}}{\partial X_1}+\dfrac{\partial P_{12}}{\partial X_2}+\dfrac{\partial P_{13}}{\partial X_3}\\[6pt]
\dfrac{\partial P_{21}}{\partial X_1}+\dfrac{\partial P_{22}}{\partial X_2}+\dfrac{\partial P_{23}}{\partial X_3}\\[6pt]
\dfrac{\partial P_{31}}{\partial X_1}+\dfrac{\partial P_{32}}{\partial X_2}+\dfrac{\partial P_{33}}{\partial X_3}
\end{bmatrix}.
$$

### 2.4 区域、边界、外法向

我们会同时看到两个区域：

- 当前构形里的区域 $\Omega_t$
- 参考构形里的区域 $\Omega_0$

对应的边界分别是：

$$
\partial\Omega_t,
\qquad
\partial\Omega_0.
$$

对应的单位外法向分别记为：

$$
n \quad \text{和} \quad N.
$$

“外法向”有三个关键词：

1. **法向**：垂直于边界表面
2. **外**：指向区域外侧
3. **单位**：长度为 $1$

在当前构形里，表面力常写成 $\sigma n$；在参考构形里，表面力常写成 $PN$。后面我们会专门解释它们之间的关系。

---

## 3. 一维热身：先把分部积分真正看懂

在三维张量公式出现之前，先只看最熟悉的一维公式：

$$
\int_a^b u'(x)v(x)\,dx
=
-\int_a^b u(x)v'(x)\,dx
+[u(x)v(x)]_a^b.
$$

这条式子不是天降神谕，它只是乘积求导公式

$$
(uv)'=u'v+uv'
$$

的重排。

把它改写成

$$
u'v=(uv)' - uv'
$$

之后，两边从 $a$ 积到 $b$：

$$
\int_a^b u'v\,dx
=
\int_a^b (uv)'\,dx
-\int_a^b uv'\,dx.
$$

再对第一项使用微积分基本定理：

$$
\int_a^b (uv)'\,dx=[uv]_a^b,
$$

就得到

$$
\boxed{
\int_a^b u'v\,dx
=
-\int_a^b uv'\,dx
+[uv]_a^b
}
$$

这条式子的三个核心现象，后面在三维里会原封不动地再次出现：

1. **导数从 $u$ 身上转移到了 $v$ 身上**
2. **因此出现了一个负号**
3. **边界上会吐出一个额外项**

所以如果你后面对三维公式感到陌生，最稳妥的做法永远是先回到这一句：

$$
\boxed{
\text{分部积分 = 导数转移 + 负号 + 边界项。}
}
$$

等会儿你会看到，三维里

- $u'$ 对应 $\nabla_X\cdot P$
- $v$ 对应 $w$
- $uv'$ 对应 $P:\nabla_X w$
- 端点项 $[uv]_a^b$ 对应边界面积分 $\int_{\partial\Omega_0}(PN)\cdot w\,dA$

本质上还是同一件事。

---

## 4. 从表面力到散度：为什么强形式里会有 $\nabla\cdot\sigma$

### 4.1 边界上的真实受力是什么

先暂时待在**当前构形**里。取当前时刻物体内部任意一个小区域 $\omega_t\subset\Omega_t$。

对这个小区域应用牛顿第二定律，可以写成

$$
\frac{d}{dt}\int_{\omega_t}\rho \dot{x}\,dv
=
\int_{\partial\omega_t} t\,da
+
\int_{\omega_t} b\,dv,
$$

其中：

- $\rho$ 是当前密度
- $t$ 是单位面积上的表面力，也叫 traction
- $b$ 是单位体积上的体力，比如重力

这里真正直接作用在边界上的，是 $t$，不是 $\nabla\cdot\sigma$。

### 4.2 为什么 traction 能写成 $\sigma n$

Cauchy 公式告诉我们：

$$
t=\sigma n.
$$

这个式子的含义是：

1. 边界上先给你一个朝外的单位法向 $n$
2. 应力张量 $\sigma$ 作用在这个法向上
3. 得到的向量 $t$，就是这个方向截面上的单位面积表面力

所以总表面力可以写成

$$
\int_{\partial\omega_t} t\,da
=
\int_{\partial\omega_t} \sigma n\,da.
$$

### 4.3 为什么边界积分会变成散度

接下来用散度定理。对任意向量场 $q$，都有

$$
\int_{\partial\omega} q\cdot n\,da
=
\int_{\omega} \nabla\cdot q\,dv.
$$

对于应力张量 $\sigma$，可以按“逐行”理解。把它的三行分别看成三个向量场：

$$
\sigma=
\begin{bmatrix}
\sigma_{11}&\sigma_{12}&\sigma_{13}\\
\sigma_{21}&\sigma_{22}&\sigma_{23}\\
\sigma_{31}&\sigma_{32}&\sigma_{33}
\end{bmatrix}.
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

你可以把它理解成：第一分量来自第一行与 $n$ 的点积，第二分量来自第二行与 $n$ 的点积，第三分量来自第三行与 $n$ 的点积。

于是对三行分别使用普通散度定理，就得到张量版本：

$$
\int_{\partial\omega_t}\sigma n\,da
=
\int_{\omega_t}\nabla_x\cdot\sigma\,dv.
$$

因此局部动量平衡可写成

$$
\int_{\omega_t}\rho \ddot{x}\,dv
=
\int_{\omega_t}\nabla_x\cdot\sigma\,dv
+
\int_{\omega_t}b\,dv.
$$

由于这对任意小区域都成立，就得到点式强形式

$$
\boxed{
\rho \ddot{x}=\nabla_x\cdot \sigma + b.
}
$$

所以 $\nabla_x\cdot \sigma$ 不是凭空冒出来的抽象符号，而是**边界上表面力总和经过散度定理改写后的体内净内力密度**。

---

## 5. 为什么又切到参考构形

上面那条式子写在当前构形上没有错，但有限元和大变形分析更常用的是**参考构形**版本：

$$
\boxed{
\rho_0 \ddot{x}(X,t)=\nabla_X\cdot P(X,t)+f_{\mathrm{ext}}(X,t).
}
$$

这里的主要角色变成：

- $X$：材料坐标，给每个材料点贴上的“身份证”
- $x(X,t)$：这个材料点在时刻 $t$ 的当前位置
- $\Omega_0$：参考域，也就是初始构形
- $\rho_0$：参考密度
- $P$：第一类 Piola-Kirchhoff 应力（PK1 stress）
- $N$：参考边界上的单位外法向
- $f_{\mathrm{ext}}$：单位参考体积上的外力

为什么要切到参考构形？最核心的原因是：**参考域 $\Omega_0$ 是固定的。**

这会给后面的 FEM 带来两个直接好处：

1. 网格、单元、形函数都可以固定在参考域上定义
2. 体积分和面积分都不必每一时刻跟着变形后的几何重新改写

你可以把当前构形和参考构形的角色对应先记成一张最小对照表：

| 当前构形 | 参考构形 |
|----------|----------|
| $\Omega_t$ | $\Omega_0$ |
| 当前法向 $n$ | 参考法向 $N$ |
| Cauchy 应力 $\sigma$ | PK1 应力 $P$ |
| 当前体力 $b$ | 参考体力 $f_{\mathrm{ext}}$ |
| 当前密度 $\rho$ | 参考密度 $\rho_0$ |

这一讲义后面一律使用参考构形记号，因为 `lecture04` 的弱形式和四面体离散都是在这套记号下展开的。

---

## 6. 测试函数 $w$ 到底是什么

这是初学者最容易产生心理障碍的对象，因为书上经常直接写“取任意测试函数 $w$”，但不解释它到底像什么。

最实用的理解方式是：

$$
\boxed{
w(X)\ \text{是一个你主动拿来“探测方程是否成立”的虚拟向量场。}
}
$$

它有三个关键特点：

1. 它是**人为选取**的，不是系统真实发生的位移
2. 它通常与未知量 $x(X,t)$ 生活在同一个函数空间里
3. 如果某些边界位移被固定，通常要求 $w$ 在这些边界上取零

所以 $w$ 常被称为：

- 测试函数（test function）
- 权函数（weight function）
- 虚位移（virtual displacement）

这三个名字强调的是同一件事的不同侧面。

### 6.1 为什么要乘一个 $w$

原来的强形式

$$
\rho_0 \ddot{x}=\nabla_X\cdot P+f_{\mathrm{ext}}
$$

是一个**点式向量方程**，意思是每个材料点都要逐点满足。

弱形式的想法是：不再一上来就要求“每一点都看得见”，而是先让它对所有测试函数的加权平均都成立。于是我们取一个向量场 $w(X)$，点乘后变成标量，再对整个区域积分。

这样做的好处有两个：

1. 可以把逐点方程转成积分方程
2. 可以利用分部积分把导数转移出去

### 6.2 “对所有测试函数都成立”到底是什么意思

假设你只选一个固定的 $w$，那么你只能得到一个积分等式，这远远不够，因为它只告诉了你“在这一个权重下，平均起来是平衡的”。

真正强的是这句话：

$$
\text{该积分恒等式对所有允许的 } w \text{ 都成立。}
$$

它的意思是：无论你拿怎样的探针函数去“照”这个方程，它都不会露馅。

直觉上：

- 如果你选一个只在很小区域里不为零的 $w$，你就在测试那一小块地方
- 如果你选一个变化很快的 $w$，你就在测试更细的空间变化
- 如果它对所有这些测试都成立，那么它实际上包含了原方程的全部信息

在足够光滑的情况下：

- 强形式成立 $\Rightarrow$ 弱形式成立
- 反过来，若弱形式对所有合适的 $w$ 成立，也可以恢复强形式

所以弱形式不是“把方程变弱了就不严格了”，而是换了一种更适合积分和离散的表达方式。

---

## 7. 核心推导：把导数从 $P$ 挪到 $w$

现在开始真正推导。

### 7.1 从强形式出发

参考构形下的强形式是

$$
\rho_0 \ddot{x}(X,t)=\nabla_X\cdot P(X,t)+f_{\mathrm{ext}}(X,t).
$$

取任意一个足够光滑的测试函数 $w(X)$，两边点乘后在整个参考域上积分：

$$
\int_{\Omega_0}\rho_0 \ddot{x}\cdot w\,dV
=
\int_{\Omega_0}(\nabla_X\cdot P)\cdot w\,dV
+
\int_{\Omega_0}f_{\mathrm{ext}}\cdot w\,dV.
$$

现在真正难啃的，只有中间这一项：

$$
\int_{\Omega_0}(\nabla_X\cdot P)\cdot w\,dV.
$$

因为它让导数落在了应力 $P$ 上，而这恰恰是 FEM 最不想直接处理的地方。

### 7.2 先按分量彻底展开

写成分量形式：

$$
(\nabla_X\cdot P)_i=\sum_{J=1}^3 \frac{\partial P_{iJ}}{\partial X_J}.
$$

因此

$$
(\nabla_X\cdot P)\cdot w
=
\sum_{i=1}^3
\left(
\sum_{J=1}^3\frac{\partial P_{iJ}}{\partial X_J}
\right)w_i.
$$

代回积分：

$$
\int_{\Omega_0}(\nabla_X\cdot P)\cdot w\,dV
=
\int_{\Omega_0}
\sum_{i=1}^3
\left(
\sum_{J=1}^3\frac{\partial P_{iJ}}{\partial X_J}
\right)w_i\,dV.
$$

交换求和与积分：

$$
=
\sum_{i=1}^3\sum_{J=1}^3
\int_{\Omega_0}
\frac{\partial P_{iJ}}{\partial X_J}w_i\,dV.
$$

到这里你可以把它理解成：三维张量版公式其实只是 9 个一维分部积分并排放在一起。

### 7.3 先对单个 $(i,J)$ 项做分部积分

固定一个 $i$ 和一个 $J$，只看

$$
\int_{\Omega_0}
\frac{\partial P_{iJ}}{\partial X_J}w_i\,dV.
$$

对这一个量使用乘积法则：

$$
\frac{\partial}{\partial X_J}(P_{iJ}w_i)
=
\frac{\partial P_{iJ}}{\partial X_J}w_i
+
P_{iJ}\frac{\partial w_i}{\partial X_J}.
$$

把它重排成

$$
\frac{\partial P_{iJ}}{\partial X_J}w_i
=
\frac{\partial}{\partial X_J}(P_{iJ}w_i)
-
P_{iJ}\frac{\partial w_i}{\partial X_J}.
$$

再对整个区域积分：

$$
\int_{\Omega_0}
\frac{\partial P_{iJ}}{\partial X_J}w_i\,dV
=
\int_{\Omega_0}
\frac{\partial}{\partial X_J}(P_{iJ}w_i)\,dV
-
\int_{\Omega_0}
P_{iJ}\frac{\partial w_i}{\partial X_J}\,dV.
$$

后面第二项已经是我们想要的“导数落在 $w_i$ 上”的形式了。现在只剩前面第一项还没处理。

### 7.4 为什么第一项会变成边界面积分

为了使用散度定理，把

$$
\frac{\partial}{\partial X_J}(P_{iJ}w_i)
$$

看成一个向量场的散度。定义一个只有第 $J$ 个分量非零的向量场

$$
q^{(iJ)}=
\begin{bmatrix}
0\\
\vdots\\
P_{iJ}w_i\\
\vdots\\
0
\end{bmatrix},
$$

那么它的散度正好就是

$$
\nabla_X\cdot q^{(iJ)}
=
\frac{\partial}{\partial X_J}(P_{iJ}w_i).
$$

于是散度定理给出

$$
\int_{\Omega_0}
\frac{\partial}{\partial X_J}(P_{iJ}w_i)\,dV
=
\int_{\partial\Omega_0}
q^{(iJ)}\cdot N\,dA.
$$

而 $q^{(iJ)}$ 只有第 $J$ 个分量非零，所以

$$
q^{(iJ)}\cdot N = P_{iJ}w_iN_J.
$$

因此

$$
\int_{\Omega_0}
\frac{\partial}{\partial X_J}(P_{iJ}w_i)\,dV
=
\int_{\partial\Omega_0}
P_{iJ}N_Jw_i\,dA.
$$

把它代回上一节的式子：

$$
\int_{\Omega_0}
\frac{\partial P_{iJ}}{\partial X_J}w_i\,dV
=
-\int_{\Omega_0}
P_{iJ}\frac{\partial w_i}{\partial X_J}\,dV
+
\int_{\partial\Omega_0}
P_{iJ}N_Jw_i\,dA.
$$

这一步就是张量版积分分部的“原子步骤”。

### 7.5 把全部 $i,J$ 项重新求和

现在把所有 $i=1,2,3$ 和 $J=1,2,3$ 全部加回去：

$$
\int_{\Omega_0}(\nabla_X\cdot P)\cdot w\,dV
=
-\sum_{i=1}^3\sum_{J=1}^3
\int_{\Omega_0}
P_{iJ}\frac{\partial w_i}{\partial X_J}\,dV
+
\sum_{i=1}^3\sum_{J=1}^3
\int_{\partial\Omega_0}
P_{iJ}N_Jw_i\,dA.
$$

第一项正是双重点积：

$$
P:\nabla_X w
=
\sum_{i=1}^3\sum_{J=1}^3
P_{iJ}\frac{\partial w_i}{\partial X_J}.
$$

所以

$$
\sum_{i,J}
\int_{\Omega_0}
P_{iJ}\frac{\partial w_i}{\partial X_J}\,dV
=
\int_{\Omega_0}P:\nabla_X w\,dV.
$$

第二项则可以识别成 $(PN)\cdot w$。因为先做矩阵乘向量：

$$
(PN)_i=\sum_{J=1}^3P_{iJ}N_J,
$$

再与 $w$ 点积：

$$
(PN)\cdot w
=
\sum_{i=1}^3 (PN)_i w_i
=
\sum_{i=1}^3\sum_{J=1}^3 P_{iJ}N_Jw_i.
$$

因此

$$
\sum_{i,J}
\int_{\partial\Omega_0}
P_{iJ}N_Jw_i\,dA
=
\int_{\partial\Omega_0}(PN)\cdot w\,dA.
$$

最终得到

$$
\boxed{
\int_{\Omega_0}(\nabla_X\cdot P)\cdot w\,dV
=
-\int_{\Omega_0}P:\nabla_X w\,dV
+
\int_{\partial\Omega_0}(PN)\cdot w\,dA
}
$$

这就是你在 `lecture04` 里看到的关键公式。

### 7.6 负号到底从哪里来

负号不是“记忆规则”，而是直接来自乘积法则的重排：

$$
\frac{\partial P_{iJ}}{\partial X_J}w_i
=
\frac{\partial}{\partial X_J}(P_{iJ}w_i)
-
P_{iJ}\frac{\partial w_i}{\partial X_J}.
$$

导数从 $P_{iJ}$ 身上挪到 $w_i$ 身上时，右边就必然出现一个负号。三维张量版的负号，和一维公式里

$$
\int u'v = -\int uv' + \text{边界项}
$$

是同一个负号。

### 7.7 边界项为什么一定会出现

边界项也不是“后来为了补物理意义而手动加上的”。它来自

$$
\int_{\Omega_0}
\frac{\partial}{\partial X_J}(P_{iJ}w_i)\,dV,
$$

而任何这种“整体散度的体积分”都会通过散度定理变成边界上的面积分。

所以边界项的出现不是偶然，而是几何上不可避免的结果：

- 一维里，整体导数积分变成端点项
- 三维里，整体散度积分变成曲面积分项

### 7.8 把它放回原始动量平衡

把刚才的公式代回

$$
\int_{\Omega_0}\rho_0 \ddot{x}\cdot w\,dV
=
\int_{\Omega_0}(\nabla_X\cdot P)\cdot w\,dV
+
\int_{\Omega_0}f_{\mathrm{ext}}\cdot w\,dV,
$$

就得到弱形式：

$$
\boxed{
\int_{\Omega_0}\rho_0 \ddot{x}\cdot w\,dV
+
\int_{\Omega_0}P:\nabla_X w\,dV
=
\int_{\Omega_0}f_{\mathrm{ext}}\cdot w\,dV
+
\int_{\partial\Omega_0}(PN)\cdot w\,dA
}
$$

这条式子对所有允许的测试函数 $w$ 都成立。

---

## 8. 物理解释：这就是虚功原理

上面的弱形式有一个非常重要的物理名字：**虚功原理**（principle of virtual work）。

把它分项翻译成人话：

- $\int_{\Omega_0}\rho_0 \ddot{x}\cdot w\,dV$：惯性力对虚位移 $w$ 做的虚功
- $\int_{\Omega_0}P:\nabla_X w\,dV$：内部应力对虚变形 $\nabla_X w$ 做的虚功
- $\int_{\Omega_0}f_{\mathrm{ext}}\cdot w\,dV$：体力做的虚功
- $\int_{\partial\Omega_0}(PN)\cdot w\,dA$：边界 traction 做的虚功

所以这条式子可以读成：

$$
\boxed{
\text{惯性虚功} + \text{内力虚功}
=
\text{外部体力虚功} + \text{边界力虚功}.
}
$$

它的物理美感在于：

1. 内力不再以“散度”形式出现，而是以“应力对虚应变做功”的形式出现
2. 边界 traction 项不是额外拼上去的，而是自动从分部积分里长出来
3. 这一形式天然适合做有限元测试与装配

不同教材有时会把内力项或外力项挪到等号另一边，因此符号上看起来略有差别。但只要记住你使用的是哪一种号约定，物理内容是不变的。

---

## 9. 为什么 FEM 喜欢弱形式

这是整份讲义最重要的“落地问题”。

### 9.1 原因一：它降低了对未知场光滑性的要求

强形式里有

$$
\nabla_X\cdot P,
$$

这意味着你需要对 $P$ 再求一次空间导数。

而 $P$ 本身又依赖于变形梯度 $F=\nabla_X x$，所以对强形式来说，$x$ 通常要有更高阶的可微性。

弱形式里则变成了

$$
\int_{\Omega_0}P:\nabla_X w\,dV.
$$

导数落在测试函数上，未知场的要求被“降阶”了。这也是为什么分段线性形函数能合法地进入 FEM 的关键原因之一。

### 9.2 原因二：它和形函数的结构天然匹配

有限元做的事，是把连续位置场近似为节点值的线性组合：

$$
x_h(X,t)=\sum_{a=1}^n N_a(X)x_a(t).
$$

这里：

- $N_a(X)$ 是形函数
- $x_a(t)\in\mathbb{R}^3$ 是节点位置

测试函数也选在同一个有限维空间里：

$$
w_h(X)=\sum_{a=1}^n N_a(X)w_a.
$$

于是它的梯度是

$$
\nabla_X w_h
=
\sum_{a=1}^n w_a\otimes \nabla_X N_a.
$$

这正好和弱形式中的

$$
P:\nabla_X w_h
$$

结构咬合得非常自然。

### 9.3 代回弱形式后会发生什么

把 $x_h$ 和 $w_h$ 代回弱形式：

$$
\int_{\Omega_0}\rho_0 \ddot{x}_h\cdot w_h\,dV
+
\int_{\Omega_0}P(x_h):\nabla_X w_h\,dV
=
\int_{\Omega_0}f_{\mathrm{ext}}\cdot w_h\,dV
+
\int_{\partial\Omega_0}(PN)\cdot w_h\,dA.
$$

然后做两件事：

1. 把整个区域拆成单元求和
2. 利用“该式对所有离散测试函数 $w_h$ 都成立”，把积分方程转成节点自由度上的代数方程

这样未知量就不再是“整个连续场 $x(X,t)$”，而是有限个节点位置

$$
x=
\begin{bmatrix}
x_1\\
x_2\\
\vdots\\
x_n
\end{bmatrix}
\in\mathbb{R}^{3n}.
$$

最终得到的半离散系统就是

$$
\boxed{
M\ddot{x}+\nabla_x\Psi_h(x)=f_{\mathrm{ext}}.
}
$$

这条式子正是从连续 PDE 通往 FEM 节点系统的入口。

所以“为什么 FEM 喜欢弱形式”的真正答案是：

$$
\boxed{
\text{弱形式把连续微分方程改写成了一个和形函数测试、单元积分、节点自由度天然兼容的积分方程。}
}
$$

---

## 10. 两个小例子

### 10.1 一维杆件例子

先看一个最小的一维版本。设一根杆占据区间 $[0,L]$，位移记为 $u(X,t)$。它的动力学方程可以写成

$$
\rho_0 A \ddot{u}
=
\frac{d}{dX}\left(EA\,\frac{du}{dX}\right)
+ f,
$$

其中：

- $\rho_0$ 是参考密度
- $A$ 是截面积
- $E$ 是杨氏模量
- $f$ 是单位参考长度上的外力

取任意测试函数 $w(X)$，乘上去并在 $[0,L]$ 上积分：

$$
\int_0^L \rho_0 A \ddot{u}\,w\,dX
=
\int_0^L
\frac{d}{dX}\left(EA\,u_X\right)w\,dX
+
\int_0^L f\,w\,dX.
$$

对中间一项分部积分：

$$
\int_0^L
\frac{d}{dX}\left(EA\,u_X\right)w\,dX
=
-\int_0^L EA\,u_X\,w_X\,dX
+\left[EA\,u_X\,w\right]_0^L.
$$

于是弱形式为

$$
\boxed{
\int_0^L \rho_0 A \ddot{u}\,w\,dX
+
\int_0^L EA\,u_X\,w_X\,dX
=
\int_0^L f\,w\,dX
+
\left[EA\,u_X\,w\right]_0^L
}
$$

这和三维公式完全同构：

- $EA\,u_X$ 扮演了一维“应力”角色
- $u_X$ 和 $w_X$ 对应三维里的 $\nabla_X x$ 和 $\nabla_X w$
- 边界项 $\left[EA\,u_X\,w\right]_0^L$ 对应三维里的 $\int_{\partial\Omega_0}(PN)\cdot w\,dA$

### 10.2 一个显式 $3\times 3$ 矩阵例子

下面只做“算子识别练习”，不要求它满足任何真实平衡方程。

令

$$
P(X)=
\begin{bmatrix}
X_1 & 2X_2 & 0\\
0 & X_2+X_3 & X_1\\
X_3 & 0 & X_1-X_2
\end{bmatrix},
\qquad
w(X)=
\begin{bmatrix}
X_1^2\\
X_1X_2\\
X_3
\end{bmatrix}.
$$

先算散度：

$$
\nabla_X\cdot P=
\begin{bmatrix}
\dfrac{\partial X_1}{\partial X_1}
+
\dfrac{\partial (2X_2)}{\partial X_2}
+
\dfrac{\partial 0}{\partial X_3}\\[6pt]
\dfrac{\partial 0}{\partial X_1}
+
\dfrac{\partial (X_2+X_3)}{\partial X_2}
+
\dfrac{\partial X_1}{\partial X_3}\\[6pt]
\dfrac{\partial X_3}{\partial X_1}
+
\dfrac{\partial 0}{\partial X_2}
+
\dfrac{\partial (X_1-X_2)}{\partial X_3}
\end{bmatrix}
=
\begin{bmatrix}
3\\
1\\
0
\end{bmatrix}.
$$

再算测试函数梯度：

$$
\nabla_X w=
\begin{bmatrix}
2X_1 & 0 & 0\\
X_2 & X_1 & 0\\
0 & 0 & 1
\end{bmatrix}.
$$

于是双重点积为

$$
\begin{aligned}
P:\nabla_X w
&=
X_1(2X_1) + 2X_2(0) + 0(0) \\
&\quad + 0(X_2) + (X_2+X_3)(X_1) + X_1(0) \\
&\quad + X_3(0) + 0(0) + (X_1-X_2)(1) \\
&=
2X_1^2 + X_1X_2 + X_1X_3 + X_1 - X_2.
\end{aligned}
$$

如果边界法向写成

$$
N=
\begin{bmatrix}
N_1\\
N_2\\
N_3
\end{bmatrix},
$$

那么

$$
PN=
\begin{bmatrix}
X_1N_1 + 2X_2N_2\\
(X_2+X_3)N_2 + X_1N_3\\
X_3N_1 + (X_1-X_2)N_3
\end{bmatrix}.
$$

最后

$$
(\nabla_X\cdot P)\cdot w
=
\begin{bmatrix}
3\\
1\\
0
\end{bmatrix}
\cdot
\begin{bmatrix}
X_1^2\\
X_1X_2\\
X_3
\end{bmatrix}
=
3X_1^2+X_1X_2.
$$

这个例子的作用只是让你亲手看到三件事：

1. $\nabla_X\cdot P$ 是一个向量
2. $P:\nabla_X w$ 是一个标量
3. $PN$ 是一个向量，再和 $w$ 点积后才变成标量边界被积函数

---

## 11. 常见误区

### 11.1 “弱形式”不是“近似形式”

弱形式本身还是连续问题的等价表达，不是 FEM 近似。真正的近似发生在你把

$$
x,\ w
$$

限制到有限维形函数空间之后。

### 11.2 测试函数 $w$ 不是实际位移

$w$ 是虚位移，是你拿来测试方程的探针，不是系统真实走出来的那条运动轨迹。

### 11.3 $\nabla_X\cdot P$ 不是标量

对矩阵场做散度得到的是向量，不是单个数。很多人把“散度”三个字一看到就下意识联想到标量，这是常见误解。

### 11.4 $P:\nabla_X w$ 不是普通矩阵乘法

这里的冒号 $:$ 表示双重点积，不是矩阵乘矩阵。它的结果是一个标量。

### 11.5 边界项不是人为补上的

它不是为了让公式“看起来完整”才加上的，而是从分部积分和散度定理里自动出现的。

### 11.6 不要混用当前构形和参考构形记号

当前构形里常见的是

$$
\sigma,\ n,\ \Omega_t,
$$

参考构形里常见的是

$$
P,\ N,\ \Omega_0.
$$

两套量都描述同一个物理系统，但它们定义在不同的区域上。初学时最容易乱掉的就是这里。

### 11.7 “对所有 $w$ 成立”不是一句废话

这句话是弱形式能够携带完整方程信息的关键。如果只对一个固定的 $w$ 成立，那几乎说明不了什么。

---

## 12. 公式速查表

### 12.1 当前构形强形式

$$
\boxed{
\rho \ddot{x}=\nabla_x\cdot \sigma + b
}
$$

### 12.2 参考构形强形式

$$
\boxed{
\rho_0 \ddot{x}=\nabla_X\cdot P + f_{\mathrm{ext}}
}
$$

### 12.3 张量版积分分部公式

$$
\boxed{
\int_{\Omega_0}(\nabla_X\cdot P)\cdot w\,dV
=
-\int_{\Omega_0}P:\nabla_X w\,dV
+
\int_{\partial\Omega_0}(PN)\cdot w\,dA
}
$$

### 12.4 弱形式

$$
\boxed{
\int_{\Omega_0}\rho_0 \ddot{x}\cdot w\,dV
+
\int_{\Omega_0}P:\nabla_X w\,dV
=
\int_{\Omega_0}f_{\mathrm{ext}}\cdot w\,dV
+
\int_{\partial\Omega_0}(PN)\cdot w\,dA
}
$$

### 12.5 有限元近似

$$
\boxed{
x_h(X,t)=\sum_{a=1}^n N_a(X)x_a(t),
\qquad
w_h(X)=\sum_{a=1}^n N_a(X)w_a
}
$$

### 12.6 半离散系统

$$
\boxed{
M\ddot{x}+\nabla_x\Psi_h(x)=f_{\mathrm{ext}}
}
$$

---

## 13. 练习题

1. **概念题**：为什么弱形式里必须强调“对所有测试函数 $w$ 都成立”？如果只取一个固定的 $w$，信息会损失在哪里？

2. **推导题**：从乘积法则
   $$
   \frac{\partial}{\partial X_J}(P_{iJ}w_i)
   =
   \frac{\partial P_{iJ}}{\partial X_J}w_i
   +
   P_{iJ}\frac{\partial w_i}{\partial X_J}
   $$
   出发，逐步推出
   $$
   \int_{\Omega_0}(\nabla_X\cdot P)\cdot w\,dV
   =
   -\int_{\Omega_0}P:\nabla_X w\,dV
   +
   \int_{\partial\Omega_0}(PN)\cdot w\,dA.
   $$
   要求写出每一步中使用的公式。

3. **计算题**：令
   $$
   P(X)=
   \begin{bmatrix}
   X_1+X_2 & 0 & X_3\\
   X_2 & 2X_1 & 0\\
   0 & X_3 & X_1
   \end{bmatrix},
   \qquad
   w(X)=
   \begin{bmatrix}
   X_1\\
   X_2^2\\
   X_1X_3
   \end{bmatrix}.
   $$
   计算：
   $$
   \nabla_X\cdot P,\qquad
   \nabla_X w,\qquad
   P:\nabla_X w,\qquad
   PN.
   $$

4. **一维题**：对长度为 $L$ 的一维杆件，假设左端固支、右端给定端力 $T$。从
   $$
   \rho_0 A \ddot{u}
   =
   \frac{d}{dX}(EA\,u_X)+f
   $$
   出发推导弱形式，并解释右端边界项如何变成与 $T$ 相关的外力项。

5. **FEM 入口题**：把
   $$
   x_h(X,t)=\sum_{a=1}^n N_a(X)x_a(t),
   \qquad
   w_h(X)=\sum_{a=1}^n N_a(X)w_a
   $$
   代入弱形式后，说明为什么最终未知量不再是连续场 $x(X,t)$，而是节点向量
   $$
   x\in\mathbb{R}^{3n}.
   $$
   不要求写完整装配公式，但要清楚说明“有限维化”是在哪一步发生的。

## 14. 与 IPC 论文主线的连接

如果把这份讲义和 `paper.extract/document.md` 对照起来，你会发现 IPC 论文一开头就默认站在这份笔记的终点上说话。

论文在 Section 2 直接写

$$
E(x,x^t,v^t)
=
\frac{1}{2}(x-\hat{x})^T M (x-\hat{x})
- h^2 x^T f_d
+ h^2 \Psi(x),
$$

这行式子背后隐含了三件已经做完的事：

1. 连续体动量平衡已经被写成弱形式，所以导数可以从应力那边转移到测试函数和形函数上。
2. 空间离散已经完成，因此未知量不再是连续场 $x(X,t)$，而是节点向量 $x\in\mathbb{R}^{3n}$。
3. 质量矩阵 $M$、内力和总弹性能 $\Psi(x)$ 都已经由单元装配得到。

所以从这份笔记到 IPC 主文的真正过渡链条是

$$
\text{strong form}
\to
\text{weak form}
\to
\text{shape-function discretization}
\to
M,\ \Psi(x),\ f_{\mathrm{int}}(x)
\to
\text{incremental potential}
\to
\text{barrier-augmented IP}.
$$

这也解释了课程结构里为什么要把这份 note 单独拉出来：如果没有这一步，你在读 `lecture04.md` 到 `lecture05.md` 时会觉得论文突然“凭空出现了” $M$、$\Psi(x)$ 和 $x\in\mathbb{R}^{3n}$；而实际上它们都只是把弱形式做完有限维化之后的自然结果。
