# 专题讲义：矩阵扰动、谱函数与 A+B 分解

> **所属部分**：第一部分 · 问题定义与连续介质力学基础
> **定位**：`lecture02` 与 `lecture03` 之间的独立数学桥梁
> **建议阅读顺序**：先读 `lecture02` 的基础矩阵微积分，再读本专题，最后回看 `lecture02 §1.6 Step 4` 与 `lecture03` 的材料模型 Hessian
> **目标**：系统梳理“矩阵扰动”这一类问题的统一脉络，并把它落回 SVD 扰动、谱 Hessian、A+B 分解，以及 IPC 中 `legacy / gop / kron` 的关系

---

## 1. 为什么需要矩阵扰动理论

如果你第一次看到 IPC 里的 A+B 分解，最容易产生的困惑通常是这几个：

1. 为什么明明材料能量写成了
   $$
   \Psi(\mathbf{F}) = \phi(\sigma_1,\sigma_2,\sigma_3),
   $$
   但 Hessian 却不是“直接对 $\sigma$ 求两次导”就完了？
2. 为什么会突然出现一个 $9 \times 9$ 的矩阵？
3. 为什么还要把它拆成 A 块和 B 块？
4. 为什么最后又会冒出 `legacy / gop / kron` 这种不同的 Hessian 组装公式？

这些问题其实都不是代码问题，而是**矩阵扰动理论**的问题。

更准确地说，我们在做的是一条三层链式法则：

$$
\boldsymbol{\sigma}
\quad\longrightarrow\quad
\mathbf{F}
\quad\longrightarrow\quad
\mathbf{x}.
$$

三层分别代表：

- **奇异值空间**：材料函数自然定义在这里，子类给出
  $$
  \frac{\partial \Psi}{\partial \boldsymbol{\sigma}},
  \qquad
  \frac{\partial^2 \Psi}{\partial \boldsymbol{\sigma}^2}
  $$
- **$\mathbf{F}$ 空间**：真正需要的材料 Hessian 是
  $$
  \frac{\partial \operatorname{vec}(\mathbf{P})}{\partial \operatorname{vec}(\mathbf{F})}
  $$
- **顶点自由度空间**：最终牛顿法需要的是
  $$
  \frac{\partial^2 E}{\partial \mathbf{x}^2}
  $$

本专题的职责是把前两层彻底讲清楚，也就是：

$$
\boldsymbol{\sigma}
\quad\longrightarrow\quad
\mathbf{F}.
$$

我们会反复回答三个问题：

1. **现在在哪个空间里？**
2. **当前这个矩阵的维度和含义是什么？**
3. **这一块为什么是 A，而不是 B？**

如果这三个问题你在每一段都能自己回答，A+B 分解就不会再显得像“玄学拼块”。

### 1.1 一个贯穿全文的例子

这次我们不用抽象的 $2 \times 2$ toy example，而是直接固定一个和 IPC 更接近的 3D Neo-Hookean worked example，并让它贯穿全文。

我们选

$$
\mathbf{F}_\star
=
\operatorname{diag}(3,1,2).
$$

它已经处在自己的 SVD 坐标系里，因此

$$
\mathbf{F}_\star
=
\mathbf{U}\boldsymbol{\Sigma}\mathbf{V}^T,
\qquad
\mathbf{U}=\mathbf{V}=\mathbf{I},
\qquad
\boldsymbol{\Sigma}
=
\operatorname{diag}(3,1,2).
$$

所以这个例子里的奇异值就是

$$
\sigma_1 = 3,\qquad \sigma_2 = 1,\qquad \sigma_3 = 2.
$$

我们同时固定材料函数为 3D Neo-Hookean：

$$
\Psi_{\mathrm{NH}}(\mathbf{F})
=
\frac{\mu}{2}\left(\sigma_1^2+\sigma_2^2+\sigma_3^2-3\right)
-\mu \ln J
+\frac{\lambda}{2}(\ln J)^2,
\qquad
J=\sigma_1\sigma_2\sigma_3.
$$

在当前点上，

$$
J_\star = 3\cdot 1\cdot 2 = 6,
\qquad
L := \ln J_\star = \ln 6.
$$

为了把它和对称矩阵特征扰动也连起来，我们再看对应的对称矩阵

$$
\mathbf{C}_\star
=
\mathbf{F}_\star^T\mathbf{F}_\star
=
\operatorname{diag}(9,1,4).
$$

后面我们会一直沿用下面这个一般扰动：

$$
\delta \mathbf{F}
=
\widehat{\mathbf{H}}
=
\begin{bmatrix}
h_{11} & h_{12} & h_{13}\\
h_{21} & h_{22} & h_{23}\\
h_{31} & h_{32} & h_{33}
\end{bmatrix}.
$$

这里要特别强调一件事：

$$
\widehat{\mathbf{H}} := \mathbf{U}^T \delta \mathbf{F}\, \mathbf{V}
$$

一般**不等于** $\delta \mathbf{F}$。只有在我们当前这个特例基点上，由于

$$
\mathbf{U}=\mathbf{V}=\mathbf{I},
$$

才有

$$
\widehat{\mathbf{H}} = \delta \mathbf{F}.
$$

另外，对角的是当前矩阵

$$
\boldsymbol{\Sigma},
$$

而不是一般扰动 $\widehat{\mathbf{H}}$。$\widehat{\mathbf{H}}$ 只有在“纯奇异值方向扰动”时才会是对角阵；对一般扰动来说，它完全可以有非对角项，而这些非对角项正对应奇异向量旋转。

在这个贯穿例子里：

- $(h_{11},h_{22},h_{33})$ 是对角方向扰动
- $(h_{12},h_{21})$、$(h_{23},h_{32})$、$(h_{13},h_{31})$ 是三对非对角方向扰动

所以你可以先把整份讲义的主线压成一句话：

$$
\boxed{
\text{沿着 }\mathbf{F}_\star=\operatorname{diag}(3,1,2)\text{ 这个 3D Neo-Hookean 例子，看 A 块如何控制奇异值方向，B 块如何控制三对主轴耦合方向。}
}
$$

---

## 2. 基础对象与记号

这一节只做两件事：

1. 把后面会反复出现的对象一次性定义清楚。
2. 统一“一阶扰动 / 二阶能量 / Hessian”的记号。

### 2.1 对称矩阵特征值问题

设

$$
\mathbf{A} \in \mathbb{R}^{n\times n}
$$

是对称矩阵，满足

$$
\mathbf{A} q_i = \lambda_i q_i,
\qquad
q_i^T q_i = 1.
$$

其中：

- $\lambda_i$ 是第 $i$ 个特征值
- $q_i$ 是对应的单位特征向量

如果 $\mathbf{A}$ 做一个小扰动

$$
\mathbf{A} \to \mathbf{A} + \delta \mathbf{A},
$$

那么特征值和特征向量也会随之改变：

$$
\lambda_i \to \lambda_i + \delta \lambda_i,
\qquad
q_i \to q_i + \delta q_i.
$$

这就是最基本的“矩阵扰动问题”。

### 2.2 SVD 与谱函数

对任意矩阵

$$
\mathbf{F} \in \mathbb{R}^{m\times n},
$$

其 SVD 写成

$$
\mathbf{F} = \mathbf{U}\boldsymbol{\Sigma}\mathbf{V}^T,
\qquad
\boldsymbol{\Sigma} = \operatorname{diag}(\sigma_1,\sigma_2,\ldots).
$$

这里：

- $\mathbf{U}, \mathbf{V}$ 是正交矩阵
- $\sigma_i$ 是奇异值

如果一个标量函数只依赖于奇异值，我们称它是一个**谱函数**（spectral function）：

$$
\Psi(\mathbf{F}) = \phi(\sigma(\mathbf{F})).
$$

在 IPC 的超弹性材料里，这就是最自然的写法：

$$
\Psi(\mathbf{F}) = \phi(\sigma_1,\sigma_2,\sigma_3).
$$

### 2.3 一阶扰动

后面我们统一用

$$
\delta \mathbf{A},\quad \delta \mathbf{F}
$$

表示“一个很小的扰动方向”，它们不是具体数值步长，而是“沿着某个方向动一点”。

你可以把

$$
\delta \mathbf{F}
$$

理解成：

- 它既可以是一个方向
- 也可以在 Taylor 展开里代表一个无穷小增量

这和 `lecture02` 里的 $d\mathbf{F}$ 在本质上是同一个东西。

### 2.4 $\operatorname{vec}_r$、Frobenius 内积与 $\operatorname{tr}$

对矩阵

$$
\mathbf{A} \in \mathbb{R}^{m\times n},
$$

我们经常需要在这三种写法之间切换：

1. **矩阵写法**
2. **向量化写法**
3. **trace / Frobenius 内积写法**

定义按行向量化：

$$
\operatorname{vec}_r(\mathbf{A})
=
[A_{11},A_{12},\ldots,A_{1n},A_{21},\ldots,A_{mn}]^T.
$$

矩阵的 Frobenius 内积是

$$
\langle \mathbf{A}, \mathbf{B} \rangle_F
=
\sum_{i,j} A_{ij} B_{ij}
=
\operatorname{tr}(\mathbf{A}^T \mathbf{B})
=
\operatorname{vec}_r(\mathbf{A})^T \operatorname{vec}_r(\mathbf{B}).
$$

这三个写法是完全等价的，只是强调的角度不同：

- $\operatorname{tr}$ 写法更适合推导
- $\operatorname{vec}_r$ 写法更适合把四阶张量变成普通矩阵
- Frobenius 内积写法更适合表达“二次型”

### 2.5 标准基矩阵 $E_{ij}$ 是什么

后面会反复出现

$$
E_{ij}.
$$

这里的 $E_{ij}$ 不是某个能量，也不是应变张量，而是**矩阵空间里的标准基矩阵**：它只有第 $(i,j)$ 个位置是 1，其余位置全是 0。

例如在 $3 \times 3$ 情况下，

$$
E_{12}
=
\begin{bmatrix}
0 & 1 & 0\\
0 & 0 & 0\\
0 & 0 & 0
\end{bmatrix},
\qquad
E_{21}
=
\begin{bmatrix}
0 & 0 & 0\\
1 & 0 & 0\\
0 & 0 & 0
\end{bmatrix},
\qquad
E_{33}
=
\begin{bmatrix}
0 & 0 & 0\\
0 & 0 & 0\\
0 & 0 & 1
\end{bmatrix}.
$$

因此：

- $E_{11},E_{22},E_{33}$ 是三个对角方向
- $E_{12},E_{21}$ 是一对非对角方向
- $\operatorname{span}(E_{11},E_{22},E_{33})$ 就是“所有对角矩阵”组成的子空间
- $\operatorname{span}(E_{12},E_{21})$ 就是“只在 $(1,2)$ 和 $(2,1)$ 两个位置可能非零”的二维子空间

更一般地，任意矩阵都可以写成这些标准基矩阵的线性组合：

$$
\mathbf{H}
=
\sum_{i,j} H_{ij} E_{ij}.
$$

所以当我们写

$$
\widehat{\mathbf{H}} = a_1 E_{11} + a_2 E_{22} + a_3 E_{33}
$$

时，意思就是“这个扰动只含三个对角分量”；而当我们写

$$
\widehat{\mathbf{H}} = bE_{12}+cE_{21}
$$

时，意思就是“这个扰动只激活 $(1,2)$ 和 $(2,1)$ 这一对子空间”。

> 注意：这里的 $E_{ij}$ 和连续介质力学里常写的 Green-Lagrange 应变 $\mathbf{E}$ 不是同一个对象。前者是**标准基矩阵**，后者是**应变张量**。本专题里凡是写成带下标的 $E_{ij}$，都指标准基矩阵。

### 2.6 二阶能量、二次型与 Hessian

设

$$
f(\mathbf{X})
$$

是一个矩阵变量上的标量函数，对一个小扰动

$$
\delta \mathbf{X}
$$

做 Taylor 展开：

$$
f(\mathbf{X}+\delta \mathbf{X})
=
f(\mathbf{X})
+
\langle \nabla f(\mathbf{X}), \delta \mathbf{X} \rangle_F
+
\frac12 \, \delta^2 f[\delta \mathbf{X}]
+
o(\|\delta \mathbf{X}\|^2).
$$

这里

$$
\delta^2 f[\delta \mathbf{X}]
$$

就是沿扰动方向 $\delta \mathbf{X}$ 的**二阶能量**。它是一个关于扰动的二次型。

如果把

$$
x := \operatorname{vec}_r(\mathbf{X})
$$

看成一个普通向量变量，并把原函数重新记成

$$
\tilde f(x) := f(\mathbf{X}),
$$

那么矩阵变量上的 Hessian 就可以直接定义为这个向量函数的普通 Hessian：

$$
\boxed{
\mathbf{H}_f
:=
\frac{\partial^2 f}{\partial \operatorname{vec}_r(\mathbf{X})^2}
=
\frac{\partial^2 \tilde f}{\partial x^2}
}
$$

也就是说，$\mathbf{H}_f$ 不是一个额外引入的新对象，而是“先把矩阵按 $\operatorname{vec}_r$ 摊平成向量后，对这个向量变量求普通 Hessian”得到的矩阵表示。

如果 $\mathbf{X} \in \mathbb{R}^{m\times n}$，那么

$$
\operatorname{vec}_r(\mathbf{X}) \in \mathbb{R}^{mn},
$$

所以

$$
\mathbf{H}_f \in \mathbb{R}^{mn \times mn}.
$$

例如当

$$
\mathbf{X}
=
\begin{bmatrix}
x_{11} & x_{12}\\
x_{21} & x_{22}
\end{bmatrix},
\qquad
x = \operatorname{vec}_r(\mathbf{X}) = [x_{11},x_{12},x_{21},x_{22}]^T,
$$

时，$\mathbf{H}_f$ 就是

$$
\mathbf{H}_f
=
\begin{bmatrix}
\frac{\partial^2 f}{\partial x_{11}^2} &
\frac{\partial^2 f}{\partial x_{11}\partial x_{12}} &
\frac{\partial^2 f}{\partial x_{11}\partial x_{21}} &
\frac{\partial^2 f}{\partial x_{11}\partial x_{22}}
\\
\frac{\partial^2 f}{\partial x_{12}\partial x_{11}} & \cdots & \cdots & \cdots
\\
\vdots & & & \vdots
\\
\cdots & \cdots & \cdots &
\frac{\partial^2 f}{\partial x_{22}^2}
\end{bmatrix}.
$$

有了这个定义以后，二阶能量写成二次型就是普通向量 Taylor 展开的直接翻译：

$$
\delta^2 f[\delta \mathbf{X}]
=
\operatorname{vec}_r(\delta \mathbf{X})^T
\mathbf{H}_f
\operatorname{vec}_r(\delta \mathbf{X}).
$$

所以这里你可以把这条式子同时理解成两件事：

1. **定义层面**：$\mathbf{H}_f$ 是使这个二次型成立的 Hessian 矩阵表示。
2. **Taylor 展开层面**：它就是
   $$
   f(x+\delta x)
   =
   f(x)+\nabla f(x)^T\delta x+\frac12 \delta x^T \mathbf{H}_f \delta x + o(\|\delta x\|^2)
   $$
   在矩阵变量写法下的对应形式。

后面所有 A 块、B 块，本质上都是在描述这个二次型在不同子空间上的限制。

---

## 3. 对称矩阵的特征值与特征向量扰动

> **本节先回答三个问题**
>
> 1. 现在在哪个空间里？
>    在**对称矩阵的特征分解空间**里。
> 2. 当前矩阵的维度和含义是什么？
>    当前对象是 $n \times n$ 的对称矩阵 $\mathbf{A}$ 及其扰动 $\delta \mathbf{A}$。
> 3. 这一节为什么重要？
>    因为 SVD 扰动本质上就是“左右两个对称特征问题”的变体。

### 3.1 特征值一阶扰动公式

从特征值方程出发：

$$
\mathbf{A} q_i = \lambda_i q_i,
\qquad
q_i^T q_i = 1.
$$

对它做一阶扰动：

$$
(\mathbf{A}+\delta \mathbf{A})(q_i+\delta q_i)
=
(\lambda_i+\delta \lambda_i)(q_i+\delta q_i).
$$

展开并只保留一阶小量：

$$
\mathbf{A}\,\delta q_i + \delta \mathbf{A}\, q_i
=
\lambda_i \delta q_i + \delta \lambda_i q_i.
$$

左乘 $q_i^T$，利用 $\mathbf{A}$ 对称与 $q_i^T q_i = 1$，可得

$$
\boxed{
\delta \lambda_i = q_i^T (\delta \mathbf{A}) q_i.
}
$$

这个公式非常重要。它说明：

- 特征值的一阶变化，等于扰动矩阵在该特征方向上的二次型投影
- 特别地，只有当 $\delta \mathbf{A}$ 在 $q_{i}$ 方向上有“对角分量”时，$\lambda_i$ 才会一阶变化

### 3.2 特征向量一阶扰动的直觉

如果 $\lambda_i$ 是单特征值，那么把上面式子继续整理，可得对 $j\neq i$

$$
q_j^T \delta q_i
=
\frac{q_j^T (\delta \mathbf{A}) q_i}{\lambda_i - \lambda_j}.
$$

这个公式可以直接从一阶扰动方程推出。起点仍然是特征值方程

$$
\mathbf{A} q_i = \lambda_i q_i.
$$

对它做一阶扰动：

$$
(\mathbf{A}+\delta \mathbf{A})(q_i+\delta q_i)
=
(\lambda_i+\delta \lambda_i)(q_i+\delta q_i).
$$

展开并只保留一阶小量，得到

$$
\mathbf{A}\,\delta q_i + \delta \mathbf{A}\, q_i
=
\lambda_i \delta q_i + \delta \lambda_i q_i.
$$

整理成

$$
(\mathbf{A}-\lambda_i \mathbf{I}) \delta q_i
=
-\delta \mathbf{A}\, q_i + \delta \lambda_i q_i.
$$

现在左乘 $q_j^T$，其中 $j\neq i$：

$$
q_j^T(\mathbf{A}-\lambda_i \mathbf{I}) \delta q_i
=
-q_j^T \delta \mathbf{A}\, q_i + \delta \lambda_i\, q_j^T q_i.
$$

由于 $\mathbf{A}$ 是对称矩阵，

$$
q_j^T \mathbf{A} = \lambda_j q_j^T,
$$

并且不同特征值对应的特征向量正交，所以

$$
q_j^T q_i = 0.
$$

于是上式化成

$$
(\lambda_j - \lambda_i)\, q_j^T \delta q_i
=
-q_j^T \delta \mathbf{A}\, q_i.
$$

移项即可得到

$$
\boxed{
q_j^T \delta q_i
=
\frac{q_j^T (\delta \mathbf{A}) q_i}{\lambda_i - \lambda_j}.
}
$$

它的物理/几何含义是：

- 分子
  $$
  q_j^T (\delta \mathbf{A}) q_i
  $$
  描述扰动是否把两个特征方向耦合起来
- 分母
  $$
  \lambda_i - \lambda_j
  $$
  描述两个特征值之间的间距

因此特征值越接近，特征向量通常越敏感。

这说明：

- 非对角耦合项
  $$
  q_j^T (\delta \mathbf{A}) q_i
  $$
  会让特征向量发生旋转
- 当两个特征值很接近时，分母变小，特征向量会变得更敏感

所以一个很重要的经验是：

$$
\text{“对角扰动倾向于改特征值，非对角耦合倾向于改特征向量。”}
$$

这句话后面会原封不动地出现在 SVD 扰动里。

### 3.3 Worked Example 1：沿用贯穿例子，先看对称矩阵特征值扰动

继续沿用 §1.1 的 3D 例子。对应的对称矩阵是：

$$
\mathbf{C}_\star
=
\operatorname{diag}(9,1,4).
$$

它的特征向量就是标准基：

$$
q_1 = e_1,\qquad q_2 = e_2,\qquad q_3 = e_3.
$$

为了聚焦最核心的耦合，我们只在 $(1,2)$ 这一对主轴里加扰动：

$$
\delta \mathbf{C}
=
\begin{bmatrix}
a & b & 0 \\
b & d & 0 \\
0 & 0 & 0
\end{bmatrix}.
$$

根据上一节公式：

$$
\delta \lambda_1 = e_1^T (\delta \mathbf{C}) e_1 = a,
\qquad
\delta \lambda_2 = e_2^T (\delta \mathbf{C}) e_2 = d,
\qquad
\delta \lambda_3 = 0.
$$

注意这个结论非常关键：

$$
\boxed{
\delta \lambda_1,\delta \lambda_2
\text{ 的一阶变化只看对角元 } a,d,\text{ 与 } b \text{ 无关。}
}
$$

那 $b$ 去哪了？它没有消失，而是跑去影响特征向量：

$$
q_2^T \delta q_1
=
\frac{e_2^T (\delta \mathbf{C}) e_1}{9 - 1}
=
\frac{b}{8}.
$$

也就是说：

- $a,d$ 主要在一阶上改变特征值
- $b$ 主要在一阶上让 $(q_1,q_2)$ 这一对特征方向发生旋转

第三个主轴在这个局部扰动里没有参与，所以这个例子恰好把“3D 里的一对耦合方向”单独切出来了。后面 SVD 的 B 块也是按这种“成对主轴”的方式出现的。

### 3.4 为什么这个例子对 A+B 分解重要

因为 A+B 分解的核心，不是某个神秘的 $9 \times 9$ 拼块，而是把 $3 \times 3$ 矩阵扰动拆成两类方向：

1. **会直接一阶改奇异值的方向**
2. **不会一阶改奇异值、而是先诱发奇异向量变化的方向**

对称矩阵特征扰动已经把这件事讲明白了一半。

---

## 4. 从特征值扰动到 SVD 扰动

> **本节先回答三个问题**
>
> 1. 现在在哪个空间里？
>    在 **SVD 坐标系**里。
> 2. 当前矩阵的维度和含义是什么？
>    当前对象是矩阵 $\mathbf{F}$ 及其扰动 $\delta \mathbf{F}$。
> 3. 这一节为什么重要？
>    因为 A+B 分解真正发生的地方，不是在世界坐标里，而是在 SVD 主轴坐标系里。

> **和对称特征分解空间的区别**
>
> 这一节最容易让人误会的地方是：SVD 坐标系是不是就是“矩阵版的特征分解空间”？它们非常像，但不完全一样。
>
> 对称矩阵特征分解是：
>
> $$
> \mathbf{A} = \mathbf{Q}\boldsymbol{\Lambda}\mathbf{Q}^T.
> $$
>
> 这里输入空间和输出空间是**同一个空间**，所以只需要一套基 $Q$。换到特征向量基底后，
>
> $$
> \mathbf{Q}^T \mathbf{A} \mathbf{Q} = \boldsymbol{\Lambda}.
> $$
>
> 而 SVD 是：
>
> $$
> \mathbf{F} = \mathbf{U}\boldsymbol{\Sigma}\mathbf{V}^T.
> $$
>
> 这里 $\mathbf{F}$ 是一个从输入空间到输出空间的线性映射，因此需要两套基：
>
> - 输入侧基底：$\mathbf{V}$
> - 输出侧基底：$\mathbf{U}$
>
> 换到这两套基之后，
>
> $$
> \mathbf{U}^T \mathbf{F} \mathbf{V} = \boldsymbol{\Sigma}.
> $$
>
> 所以两者最核心的区别是：
>
> $$
> \boxed{
> \text{对称特征分解是在同一个空间里换基；SVD 是在输入空间和输出空间各换一次基。}
> }
> $$
>
> 它们之所以又很像，是因为 SVD 本质上可以看成两个对称特征问题的组合：
>
> $$
> \mathbf{F}^T \mathbf{F} = \mathbf{V}\boldsymbol{\Sigma}^2\mathbf{V}^T,
> \qquad
> \mathbf{F}\mathbf{F}^T = \mathbf{U}\boldsymbol{\Sigma}^2\mathbf{U}^T.
> $$
>
> 所以后面你会发现：SVD 扰动分析的很多感觉，和前一节的对称矩阵特征扰动是同一套直觉，只是这次要同时处理左右两个空间。

### 4.1 为什么要看 SVD 坐标系

设

$$
\mathbf{F} = \mathbf{U}\boldsymbol{\Sigma}\mathbf{V}^T.
$$

如果直接在世界坐标里看 $\delta \mathbf{F}$，它混合了三种变化：

1. 奇异值本身变化
2. 左奇异向量旋转
3. 右奇异向量旋转

最自然的做法，是把扰动搬到 SVD 主轴坐标系里：

$$
\widehat{\mathbf{H}}
:=
\mathbf{U}^T \delta \mathbf{F}\, \mathbf{V}.
$$

这样做的好处是：

- $\boldsymbol{\Sigma}$ 已经是对角矩阵
- 哪些分量对应“改单个奇异值”
- 哪些分量对应“主轴耦合”

都会一眼可见

### 4.2 SVD 微分的核心公式

对

$$
\mathbf{F} = \mathbf{U}\boldsymbol{\Sigma}\mathbf{V}^T
$$

取微分，利用乘积法则：

$$
\delta \mathbf{F}
=
\delta \mathbf{U}\,\boldsymbol{\Sigma}\mathbf{V}^T
+
\mathbf{U}\,\delta \boldsymbol{\Sigma}\,\mathbf{V}^T
+
\mathbf{U}\,\boldsymbol{\Sigma}\,\delta \mathbf{V}^T.
$$

左乘 $\mathbf{U}^T$、右乘 $\mathbf{V}$，定义

$$
\boldsymbol{\Omega}_U = \mathbf{U}^T \delta \mathbf{U},
\qquad
\boldsymbol{\Omega}_V = \mathbf{V}^T \delta \mathbf{V},
$$

可得

$$
\boxed{
\widehat{\mathbf{H}}
=
\mathbf{U}^T \delta \mathbf{F}\,\mathbf{V}
=
\boldsymbol{\Omega}_U \boldsymbol{\Sigma}
+
\delta \boldsymbol{\Sigma}
-
\boldsymbol{\Sigma}\boldsymbol{\Omega}_V
}
$$

其中 $\boldsymbol{\Omega}_U,\boldsymbol{\Omega}_V$ 都是反对称矩阵。

### 4.3 对角项为什么对应奇异值一阶变化

看上式的对角元。因为反对称矩阵对角线为 0，所以

$$
(\boldsymbol{\Omega}_U \boldsymbol{\Sigma})_{ii} = 0,
\qquad
(\boldsymbol{\Sigma}\boldsymbol{\Omega}_V)_{ii} = 0.
$$

因此

$$
\boxed{
\delta \sigma_i = \widehat{H}_{ii}.
}
$$

这个结论其实比后面“纯对角扰动”的说法更强。它并不要求 $\widehat{\mathbf{H}}$ 先是对角阵，而是对任意一阶扰动都成立。下面把推导完整写一遍。

从上一节的 SVD 微分公式出发：

$$
\widehat{\mathbf{H}}
=
\boldsymbol{\Omega}_U \boldsymbol{\Sigma}
+
\delta \boldsymbol{\Sigma}
-
\boldsymbol{\Sigma}\boldsymbol{\Omega}_V.
$$

看它的第 $i$ 个对角元：

$$
\widehat{H}_{ii}
=
(\boldsymbol{\Omega}_U \boldsymbol{\Sigma})_{ii}
+
(\delta \boldsymbol{\Sigma})_{ii}
-
(\boldsymbol{\Sigma}\boldsymbol{\Omega}_V)_{ii}.
$$

逐项来看：

$$
(\boldsymbol{\Omega}_U \boldsymbol{\Sigma})_{ii}
=
(\Omega_U)_{ii}\sigma_i
=
0,
$$

因为 $\boldsymbol{\Omega}_U$ 是反对称矩阵，所以对角元为 0。

同理，

$$
(\boldsymbol{\Sigma}\boldsymbol{\Omega}_V)_{ii}
=
\sigma_i (\Omega_V)_{ii}
=
0,
$$

因为 $\boldsymbol{\Omega}_V$ 的对角元也为 0。

而中间这一项正好就是

$$
(\delta \boldsymbol{\Sigma})_{ii} = \delta \sigma_i.
$$

因此立刻得到

$$
\widehat{H}_{ii} = \delta \sigma_i.
$$

也就是说：

$$
\boxed{
\text{SVD 坐标系里，扰动矩阵的第 } i \text{ 个对角元，就是第 } i \text{ 个奇异值的一阶变化。}
}
$$

所以后面如果再进一步假设

$$
\widehat{\mathbf{H}}
=
\operatorname{diag}(a_1,a_2,\ldots),
$$

那只是这个更一般结论的特例。因为这时

$$
\widehat{H}_{ii}=a_i,
$$

所以才有

$$
\delta \sigma_i = a_i.
$$

这句话非常重要：

$$
\text{在 SVD 坐标系里，纯对角扰动就是“直接改奇异值”。}
$$

### 4.4 非对角项为什么对应奇异向量耦合

对 $i\neq j$，有

$$
\widehat{H}_{ij}
=
(\Omega_U)_{ij}\sigma_j - \sigma_i (\Omega_V)_{ij}.
$$

可以看到，非对角项根本不来自 $\delta \boldsymbol{\Sigma}$，而是来自：

- 左奇异向量旋转
- 右奇异向量旋转

所以非对角扰动在一阶上主要描述的是“主轴方向在转”，不是“奇异值在变”。

### 4.5 Worked Example 2：继续沿用贯穿例子，回到 SVD 坐标系

继续沿用 §1.1 里定义的

$$
\mathbf{F}_\star
=
\operatorname{diag}(3,1,2).
$$

因为它本来就已经是对角矩阵，所以它已经处在自己的 SVD 坐标系里。在这个特例点上

$$
\mathbf{U}=\mathbf{V}=\mathbf{I},
$$

因此

$$
\widehat{\mathbf{H}} = \mathbf{U}^T \delta \mathbf{F}\,\mathbf{V} = \delta \mathbf{F}.
$$

但这只是当前选取的基点带来的简化，不是普遍成立的恒等式。继续考虑一般扰动

$$
\widehat{\mathbf{H}}
=
\begin{bmatrix}
h_{11} & h_{12} & h_{13}\\
h_{21} & h_{22} & h_{23}\\
h_{31} & h_{32} & h_{33}
\end{bmatrix}.
$$

#### 情况 A：纯对角扰动

令

$$
\widehat{\mathbf{H}}
=
\operatorname{diag}(a,d,f).
$$

根据上一节：

$$
\delta \sigma_1 = a,
\qquad
\delta \sigma_2 = d,
\qquad
\delta \sigma_3 = f.
$$

这时 $\widehat{\mathbf{H}}$ 恰好是对角阵，因为我们主动只保留了纯奇异值方向。一般情况下，$\widehat{\mathbf{H}}$ 并不需要是对角阵。这里说明对角方向

$$
E_{11},\ E_{22},\ E_{33}
$$

就是“纯奇异值方向”。

#### 情况 B：只在 $(1,2)$ 子空间里做纯非对角扰动

令

$$
\widehat{\mathbf{H}}
=
\begin{bmatrix}
0 & p & 0 \\
q & 0 & 0 \\
0 & 0 & 0
\end{bmatrix}.
$$

此时

$$
\delta \sigma_1 = 0,
\qquad
\delta \sigma_2 = 0,
\qquad
\delta \sigma_3 = 0.
$$

所以奇异值一阶上不变。

为了更直观地看这点，考虑

$$
\mathbf{C} = \mathbf{F}^T \mathbf{F}
=
\operatorname{diag}(9,1,4).
$$

一阶扰动为

$$
\delta \mathbf{C}
=
\delta \mathbf{F}^T \boldsymbol{\Sigma}
+
\boldsymbol{\Sigma}\delta \mathbf{F}
=
\begin{bmatrix}
0 & 3p + q & 0 \\
3p + q & 0 & 0 \\
0 & 0 & 0
\end{bmatrix}.
$$

它的对角线仍然是 0，所以对应特征值的一阶变化为 0。这说明：

$$
\boxed{
\text{纯非对角扰动不会一阶改奇异值，它先诱发的是奇异向量旋转。}
}
$$

完全同理：

- $(h_{12},h_{21})$ 会形成 $B_{12}$
- $(h_{23},h_{32})$ 会形成 $B_{23}$
- $(h_{13},h_{31})$ 会形成 $B_{31}$

这就是为什么 A 块只管 3 个对角方向，而非对角方向必须按三对子空间分别形成 B 块。

---

## 5. 二阶能量的统一视角

> **本节先回答三个问题**
>
> 1. 现在在哪个空间里？
>    仍然在 **SVD 坐标系**里，但开始讨论二阶曲率。
> 2. 当前矩阵的维度和含义是什么？
>    当前对象不再只是扰动矩阵，而是“二阶能量对应的二次型”。
> 3. 这一节为什么重要？
>    因为 A 块和 B 块本质上都是某个二次型在不同子空间上的限制。

### 5.1 什么叫“二阶能量”

设

$$
\Psi(\mathbf{F}) = \phi(\sigma(\mathbf{F})).
$$

沿扰动方向 $\delta \mathbf{F}$ 做 Taylor 展开：

$$
\Psi(\mathbf{F}+\delta \mathbf{F})
=
\Psi(\mathbf{F})
+
\langle \mathbf{P}, \delta \mathbf{F} \rangle_F
+
\frac12 \,\delta^2 \Psi[\delta \mathbf{F}]
+
o(\|\delta \mathbf{F}\|^2).
$$

这里

$$
\delta^2 \Psi[\delta \mathbf{F}]
$$

就叫这条扰动方向上的**二阶能量**。它不是一个新函数，而是“能量二次项的系数”。

如果写成二次型，就是

$$
\delta^2 \Psi[\delta \mathbf{F}]
=
\operatorname{vec}_r(\widehat{\mathbf{H}})^T
\mathbf{M}
\operatorname{vec}_r(\widehat{\mathbf{H}}),
$$

其中：

- $\widehat{\mathbf{H}} = \mathbf{U}^T \delta \mathbf{F}\,\mathbf{V}$ 是 SVD 坐标系中的扰动
- $\mathbf{M}$ 是谱空间里的 Hessian 表示

这条式子本质上就是普通 Taylor 展开的二次项，只不过我们先把矩阵扰动换到了 SVD 坐标系里。

更具体地说，设

$$
h := \operatorname{vec}_r(\widehat{\mathbf{H}}),
\qquad
\widehat{\mathbf{H}} = \mathbf{U}^T \delta \mathbf{F}\,\mathbf{V}.
$$

我们可以把原来的矩阵函数重新看成一个普通向量函数：

$$
g(h)
:=
\Psi\!\big(\mathbf{U}(\boldsymbol{\Sigma} + \operatorname{mat}_r(h))\mathbf{V}^T\big),
$$

其中 $\operatorname{mat}_r(h)$ 表示把向量 $h$ 按行还原成矩阵。这样以后，$g(h)$ 就只是一个普通的标量函数

$$
g : \mathbb{R}^{mn} \to \mathbb{R}.
$$

于是它在 $h = 0$ 附近的二阶 Taylor 展开就是

$$
g(h)
=
g(0)
+
\nabla g(0)^T h
+
\frac12 h^T \nabla^2 g(0) h
+
o(\|h\|^2).
$$

这里：

- $g(0) = \Psi(\mathbf{F})$
- $h = \operatorname{vec}_r(\widehat{\mathbf{H}})$ 是扰动坐标
- $\nabla^2 g(0)$ 就是这个坐标系下的 Hessian 矩阵表示

于是我们自然定义

$$
\mathbf{M} := \nabla^2 g(0),
$$

从而二阶能量就是

$$
\delta^2 \Psi[\delta \mathbf{F}]
=
h^T \mathbf{M} h
=
\operatorname{vec}_r(\widehat{\mathbf{H}})^T
\mathbf{M}
\operatorname{vec}_r(\widehat{\mathbf{H}}).
$$

所以这里不是额外发明了一个新公式，而只是把“普通多元函数的二阶 Taylor 二次项”改写到了 SVD 坐标系里。

继续沿用贯穿例子时，

$$
\mathbf{F}_\star = \operatorname{diag}(3,1,2),
\qquad
\delta \mathbf{F}
=
\widehat{\mathbf{H}}
=
\begin{bmatrix}
h_{11} & h_{12} & h_{13}\\
h_{21} & h_{22} & h_{23}\\
h_{31} & h_{32} & h_{33}
\end{bmatrix}.
$$

所以这时“二阶能量”就是一个关于 9 个坐标

$$
(h_{11},h_{12},h_{13},h_{21},h_{22},h_{23},h_{31},h_{32},h_{33})
$$

的二次型。A 块会控制 $(h_{11},h_{22},h_{33})$ 这 3 个纯奇异值方向，$B_{12}$、$B_{23}$、$B_{31}$ 会分别控制三对非对角耦合方向。

### 5.2 为什么 A 块是“纯奇异值方向上的二次曲率”

如果扰动只在对角方向：

$$
\widehat{\mathbf{H}}
=
\operatorname{diag}(a_1,a_2,\ldots),
$$

那么

$$
\delta \sigma_i = a_i.
$$

这一步的真正含义是：我们把一般矩阵扰动，限制到了“只改变奇异值、不引起奇异向量旋转”的那条子空间上。

先记对角子空间为

$$
\mathcal{D}
:=
\operatorname{span}(E_{11},E_{22},E_{33}).
$$

如果扰动只落在这条子空间里，那么

$$
\widehat{\mathbf{H}}
=
a_1E_{11}+a_2E_{22}+a_3E_{33}
=
\delta\boldsymbol{\Sigma}.
$$

也就是说，此时扰动没有任何非对角项，所以不会去激活前面讲过的奇异向量旋转模式；它只是在直接改变奇异值本身。

把这一点代回前面定义的向量函数

$$
g(h)
:=
\Psi\!\big(\mathbf{U}(\boldsymbol{\Sigma} + \operatorname{mat}_r(h))\mathbf{V}^T\big),
$$

现在由于 $\operatorname{mat}_r(h)$ 只含对角项，我们实际上是在看

$$
\Psi\!\big(\mathbf{U}(\boldsymbol{\Sigma}+\delta \boldsymbol{\Sigma})\mathbf{V}^T\big).
$$

而谱函数只依赖奇异值，所以

$$
\Psi\!\big(\mathbf{U}(\boldsymbol{\Sigma}+\delta \boldsymbol{\Sigma})\mathbf{V}^T\big)
=
\phi(\boldsymbol{\sigma}+\delta \boldsymbol{\sigma}),
\qquad
\delta \boldsymbol{\sigma} = [a_1,a_2,a_3]^T.
$$

于是问题就退化成一个普通三元标量函数

$$
\phi(\sigma_1,\sigma_2,\sigma_3)
$$

在点 $\boldsymbol{\sigma}$ 处，沿方向 $\delta\boldsymbol{\sigma}$ 的二阶 Taylor 展开：

$$
\phi(\boldsymbol{\sigma}+\delta \boldsymbol{\sigma})
=
\phi(\boldsymbol{\sigma})
+
\nabla_{\sigma}\phi(\boldsymbol{\sigma})^T \delta \boldsymbol{\sigma}
+
\frac12 \,
\delta \boldsymbol{\sigma}^T
\frac{\partial^2 \phi}{\partial \boldsymbol{\sigma}^2}
\delta \boldsymbol{\sigma}
+
o(\|\delta \boldsymbol{\sigma}\|^2).
$$

因此，原矩阵能量在对角子空间上的二阶能量就是

$$
\delta^2 \Psi
=
\delta \boldsymbol{\sigma}^T
\frac{\partial^2 \Psi}{\partial \boldsymbol{\sigma}^2}
\delta \boldsymbol{\sigma}.
$$

这就给出了 $A$ 的正式定义：

$$
\boxed{
\mathbf{A}
\text{ 是谱空间 Hessian } \mathbf{M} \text{ 限制在 } \mathcal{D} \text{ 上之后，在基 } (E_{11},E_{22},E_{33}) \text{ 下的矩阵表示。}
}
$$

等价地，也可以把它写成二阶方向导数的坐标定义：

$$
\boxed{
A_{ij}
=
D^2\Psi(\boldsymbol{\Sigma})[E_{ii},E_{jj}]
=
\frac{\partial^2 \phi}{\partial \sigma_i \partial \sigma_j}.
}
$$

也就是说，如果我们只允许扰动写成

$$
\widehat{\mathbf{H}}
=
a_1 E_{11} + a_2 E_{22} + a_3 E_{33},
$$

那么二阶能量一定能写成

$$
\delta^2 \Psi
=
\begin{bmatrix}
a_1 & a_2 & a_3
\end{bmatrix}
\mathbf{A}
\begin{bmatrix}
a_1\\a_2\\a_3
\end{bmatrix}.
$$

在我们贯穿全文的 3D Neo-Hookean、$\sigma=(3,1,2)$ 例子里，$A$ 就是 [NeoHookeanEnergy.cpp](/Users/jinceyang/Desktop/codebase/IPC/src/Energy/Physics_Elasticity/NeoHookeanEnergy.cpp#L92) 里 `compute_d2E_div_dsigma2(...)` 返回的那个 $3 \times 3$ 矩阵。代入

$$
L := \ln 6
$$

以后得到

$$
\mathbf{A}
=
\begin{bmatrix}
\frac{10\mu-\lambda(L-1)}{9} & \frac{\lambda}{3} & \frac{\lambda}{6}\\[6pt]
\frac{\lambda}{3} & 2\mu-\lambda(L-1) & \frac{\lambda}{2}\\[6pt]
\frac{\lambda}{6} & \frac{\lambda}{2} & \frac{5\mu-\lambda(L-1)}{4}
\end{bmatrix}.
$$

所以：

$$
\boxed{
\text{A 块不是凭空抽出来的一部分，而就是完整谱 Hessian 在纯对角子空间上的限制；对 Neo-Hookean 来说，它直接由 } \frac{\partial^2 \Psi}{\partial \sigma^2} \text{ 构成。}
}
$$

### 5.3 为什么 B 块来自“非对角二维子空间上的曲率”

现在固定一对主轴 $(i,j)$，只看对应的非对角二维子空间

$$
\mathcal{S}_{ij}
:=
\operatorname{span}(E_{ij},E_{ji}).
$$

例如对 $(1,2)$ 这一对，我们只允许扰动写成

$$
\widehat{\mathbf{H}}
=
bE_{12}+cE_{21}
=
\begin{bmatrix}
0 & b & 0 \\
c & 0 & 0 \\
0 & 0 & 0
\end{bmatrix}.
$$

这时

$$
\delta \sigma_1 = \delta \sigma_2 = \delta \sigma_3 = 0.
$$

所以它不再属于 A 块那条“纯奇异值方向”，但能量仍然会发生二阶变化，因为非对角扰动会通过奇异向量旋转进入 Hessian。

要把 $B$ 块具体构造出来，最自然的做法不是直接用基 $(E_{ij},E_{ji})$，而是先换到这两个方向：

$$
P_{ij}^+ := E_{ij}+E_{ji},
\qquad
P_{ij}^- := E_{ij}-E_{ji}.
$$

这里最值得先想清楚的一点是：为什么不直接拿 $E_{ij}$ 和 $E_{ji}$ 做基？

因为单独的 $E_{ij}$ 或 $E_{ji}$ 其实都不是“纯模式”。它们各自都把两种不同的效应混在了一起：

1. 一种是**对称混合**，更像“主轴之间的对称剪切”
2. 另一种是**反对称混合**，更像“主轴之间的无穷小旋转”

这一点从最简单的分解就能看出来：

$$
E_{ij}
=
\frac12 P_{ij}^+
+
\frac12 P_{ij}^-,
\qquad
E_{ji}
=
\frac12 P_{ij}^+
-
\frac12 P_{ij}^-.
$$

也就是说：

- $E_{ij}$ 本身 = 一半对称模式 + 一半反对称模式
- $E_{ji}$ 本身 = 一半对称模式 - 一半反对称模式

所以如果你坚持用 $(E_{ij},E_{ji})$ 作为基，Hessian 在这组基下通常不会直接对角；因为每个基向量都已经把两种物理上不同的模式混在一起了。

而 $(P_{ij}^+,P_{ij}^-)$ 的好处正相反：它们把这两种模式拆开了。

它们分别对应两种不同的主轴混合模式：

- $P_{ij}^+$：对称混合
- $P_{ij}^-$：反对称混合

结合我们当前的 $3 \times 3$ 例子，看 $(1,2)$ 这对子空间会更直观：

$$
P_{12}^+
=
E_{12}+E_{21}
=
\begin{bmatrix}
0 & 1 & 0\\
1 & 0 & 0\\
0 & 0 & 0
\end{bmatrix},
\qquad
P_{12}^-
=
E_{12}-E_{21}
=
\begin{bmatrix}
0 & 1 & 0\\
-1 & 0 & 0\\
0 & 0 & 0
\end{bmatrix}.
$$

如果把当前点的主轴矩阵写成

$$
\boldsymbol{\Sigma}_\star = \operatorname{diag}(3,1,2),
$$

那么沿这两个方向加一个很小的扰动 $\varepsilon$，会得到两种很不一样的矩阵：

1. 沿 $P_{12}^+$：
   $$
   \boldsymbol{\Sigma}_\star + \varepsilon P_{12}^+
   =
   \begin{bmatrix}
   3 & \varepsilon & 0\\
   \varepsilon & 1 & 0\\
   0 & 0 & 2
   \end{bmatrix}
   $$

2. 沿 $P_{12}^-$：
   $$
   \boldsymbol{\Sigma}_\star + \varepsilon P_{12}^-
   =
   \begin{bmatrix}
   3 & \varepsilon & 0\\
   -\varepsilon & 1 & 0\\
   0 & 0 & 2
   \end{bmatrix}
   $$

第一种矩阵的 $(1,2)$ 和 $(2,1)$ 项同号，它表示的是一种**对称耦合**：第 1、2 主轴被“对称地掺在一起”。

第二种矩阵的 $(1,2)$ 和 $(2,1)$ 项异号，它表示的是一种**反对称耦合**：它的非对角部分本身就是一个反对称矩阵，而反对称矩阵正是无穷小旋转的生成元。所以 $P_{12}^-$ 更接近“主轴在转”，而不是“主轴被对称剪切地混合”。

所以你可以这样记：

$$
\boxed{
P_{ij}^+ \text{ 是“对称混合模式”，}\qquad
P_{ij}^- \text{ 是“旋转型混合模式”。}
}
$$

任意扰动

$$
bE_{ij}+cE_{ji}
$$

都可以重写成

$$
bE_{ij}+cE_{ji}
=
\frac{b+c}{2}P_{ij}^+
+
\frac{b-c}{2}P_{ij}^-.
$$

这条式子还有一个非常直接的解释：

- 系数 $\frac{b+c}{2}$ 测量的是“对称部分有多大”
- 系数 $\frac{b-c}{2}$ 测量的是“反对称部分有多大”

特别地：

- 如果 $b=c$，那么扰动纯粹沿 $P_{ij}^+$，没有任何旋转型成分
- 如果 $b=-c$，那么扰动纯粹沿 $P_{ij}^-$，没有任何对称混合成分

所以 $(P_{ij}^+,P_{ij}^-)$ 就像把二维子空间拆成了两条最干净的坐标轴。

对于谱函数的 Hessian，这两个方向正好是 $\mathcal{S}_{ij}$ 里的两条自然本征方向。也就是说，在基

$$
(P_{ij}^+,P_{ij}^-)
$$

下，这个二维子空间上的 Hessian 是对角的。直觉上，这是因为谱函数只依赖奇异值，它不会把“对称混合模式”和“旋转型混合模式”再彼此搅在一起；这两条方向正是这类函数最自然区分的两种非对角扰动。

于是我们定义两个标量曲率：

$$
\boxed{
\alpha_{ij}
:=
\frac14 D^2\Psi(\boldsymbol{\Sigma})[P_{ij}^+,P_{ij}^+],
\qquad
\beta_{ij}
:=
\frac14 D^2\Psi(\boldsymbol{\Sigma})[P_{ij}^-,P_{ij}^-].
}
$$

这两个量不是凭空拍脑袋定义出来的，而是“沿两条纯模式分别测曲率”之后得到的。

先看 $\alpha_{ij}$。如果我们沿纯 $P_{ij}^+$ 方向取一个小扰动

$$
\widehat{\mathbf H}(t) = t P_{ij}^+,
$$

那么在原始基 $(E_{ij},E_{ji})$ 下，这就对应

$$
b=t,\qquad c=t.
$$

代回前面的分解式

$$
bE_{ij}+cE_{ji}
=
\frac{b+c}{2}P_{ij}^+
+
\frac{b-c}{2}P_{ij}^-,
$$

可以看到此时只有 $P_{ij}^+$ 分量，完全没有 $P_{ij}^-$ 分量。于是二阶能量应该只测到“对称混合模式”的曲率：

$$
\delta^2 \Psi[tP_{ij}^+]
=
\alpha_{ij}(t+t)^2 + \beta_{ij}(t-t)^2
=
4\alpha_{ij} t^2.
$$

因此

$$
\alpha_{ij}
=
\frac{1}{4t^2}\,\delta^2 \Psi[tP_{ij}^+].
$$

而二阶方向导数的定义正是

$$
\delta^2 \Psi[tP_{ij}^+] = t^2 D^2\Psi(\boldsymbol{\Sigma})[P_{ij}^+,P_{ij}^+],
$$

这里的记号如果你之前没见过，可以先把它翻译成“矩阵变量版本的 Hessian 二次型”。

- $D\Psi(\boldsymbol{\Sigma})[H]$
  表示：函数 $\Psi$ 在点 $\boldsymbol{\Sigma}$ 沿方向 $H$ 的一阶方向导数
- $D^2\Psi(\boldsymbol{\Sigma})[H,K]$
  表示：函数 $\Psi$ 在点 $\boldsymbol{\Sigma}$ 的二阶导数这个**双线性型**，作用在两个方向 $H,K$ 上

它和普通多元微积分里更熟悉的 Hessian 关系完全一样。对向量函数 $f(x)$ 有

$$
D^2 f(x)[u,v] = u^T \nabla^2 f(x)\, v.
$$

矩阵变量时只是把方向从向量换成了矩阵，所以

$$
D^2\Psi(\boldsymbol{\Sigma})[H,K]
=
\operatorname{vec}_r(H)^T\, \mathbf M\, \operatorname{vec}_r(K),
$$

其中 $\mathbf M$ 就是我们前面一直在说的谱空间 Hessian。

因此

$$
D^2\Psi(\boldsymbol{\Sigma})[H,H]
=
\operatorname{vec}_r(H)^T\, \mathbf M\, \operatorname{vec}_r(H)
$$

就是“沿方向 $H$ 的二阶曲率”。

如果再把单变量函数

$$
f(t) := \Psi(\boldsymbol{\Sigma}+tH)
$$

拿出来看，那么它在 $t=0$ 处的二阶 Taylor 展开是

$$
f(t)
=
f(0)
+
f'(0)t
+
\frac12 f''(0)t^2
+
o(t^2),
$$

而这里

$$
f''(0)=D^2\Psi(\boldsymbol{\Sigma})[H,H].
$$

所以当方向从 $H$ 缩放成 $tH$ 时，二阶项自然会乘上 $t^2$，这就是

$$
\delta^2 \Psi[tP_{ij}^+] = t^2 D^2\Psi(\boldsymbol{\Sigma})[P_{ij}^+,P_{ij}^+]
$$

这条式子的来源。

所以得到

$$
\alpha_{ij}
=
\frac14 D^2\Psi(\boldsymbol{\Sigma})[P_{ij}^+,P_{ij}^+].
$$

同理，如果沿纯 $P_{ij}^-$ 方向取扰动

$$
\widehat{\mathbf H}(t) = t P_{ij}^-,
$$

那么这对应

$$
b=t,\qquad c=-t.
$$

于是二阶能量变成

$$
\delta^2 \Psi[tP_{ij}^-]
=
\alpha_{ij}(t-t)^2 + \beta_{ij}(t-(-t))^2
=
4\beta_{ij} t^2,
$$

从而

$$
\beta_{ij}
=
\frac14 D^2\Psi(\boldsymbol{\Sigma})[P_{ij}^-,P_{ij}^-].
$$

所以这里的 $\frac14$ 并不是随便放进去的，它只是为了把“沿纯 $P^+$ / 纯 $P^-$ 模式的二阶曲率”直接归一化成 $\alpha_{ij}$ 和 $\beta_{ij}$。

如果真的要**具体去算**这两个量，最直接的数学定义就是上面这两个二阶方向导数。也就是：

$$
\alpha_{ij}
=
\frac14
\left.\frac{d^2}{dt^2}\Psi(\boldsymbol{\Sigma}+tP_{ij}^+)\right|_{t=0},
\qquad
\beta_{ij}
=
\frac14
\left.\frac{d^2}{dt^2}\Psi(\boldsymbol{\Sigma}+tP_{ij}^-)\right|_{t=0}.
$$

但在实际实现里，通常不会每次真的去做一次单变量二阶微分，而是用谱函数的闭式公式直接算。

这里“闭式公式”这个词如果你没听过，可以把它理解成：

$$
\text{不是再去数值微分，也不是临时重新推一遍导数，而是直接写成显式代数表达式的公式。}
$$

也就是说，一旦知道当前奇异值

$$
\sigma_1,\sigma_2,\sigma_3
$$

以及一阶导数

$$
g_i := \frac{\partial \Psi}{\partial \sigma_i},
$$

我们就可以**直接代公式**算出：

- A 块里的条目 $A_{ij}$
- B 块里的两个系数 $\alpha_{ij},\beta_{ij}$

而不需要每次都再去重新做一次

$$
\left.\frac{d^2}{dt^2}\Psi(\boldsymbol{\Sigma}+tP_{ij}^{\pm})\right|_{t=0}
$$

这样的二阶方向导数。

所以“谱函数的闭式公式”在这份讲义里的具体意思就是：

$$
\boxed{
\text{对于只依赖奇异值的函数 } \Psi(\mathbf F)=\phi(\sigma(\mathbf F)),
\text{A 块和 B 块的系数可以直接写成关于 } \sigma_i \text{ 和 } g_i \text{ 的显式公式。}
}
$$

这样做的好处是：

- 推导上更清楚：你能直接看到每个系数依赖哪些量
- 实现上更高效：不需要做数值差分
- 数值上更稳定：避免用很小步长近似二阶导

下面这两条就是本节最核心的闭式公式。

记

$$
g_i := \frac{\partial \Psi}{\partial \sigma_i}.
$$

对于光滑谱函数，在奇异值互异时，有标准结果

$$
\boxed{
\alpha_{ij}
=
\frac{g_i-g_j}{2(\sigma_i-\sigma_j)},
\qquad
\beta_{ij}
=
\frac{g_i+g_j}{2(\sigma_i+\sigma_j)}.
}
$$

这两条公式正是把上面的二阶方向导数显式算开后的结果。下面把推导写出来。

先只看第 $(i,j)$ 对主轴对应的那个 $2 \times 2$ 子块，把其余方向都暂时忽略。记

$$
\boldsymbol{\Sigma}_{ij}
=
\begin{bmatrix}
\sigma_i & 0\\
0 & \sigma_j
\end{bmatrix}.
$$

为了避免绝对值记号干扰，下面先假设

$$
\sigma_i > \sigma_j > 0.
$$

最后得到的结果仍然正是上面的闭式公式。

#### 推导 $\alpha_{ij}$：沿 $P_{ij}^+$ 的纯对称混合模式

对称模式对应的扰动块是

$$
\boldsymbol{\Sigma}_{ij} + tP_{ij}^+
=
\begin{bmatrix}
\sigma_i & t\\
t & \sigma_j
\end{bmatrix}.
$$

这个矩阵是对称的，而且当 $t$ 足够小时仍然保持正定，因此它的奇异值就等于它的特征值。

它的两个特征值可以直接写成

$$
\lambda_{\pm}(t)
=
\frac{\sigma_i+\sigma_j \pm \sqrt{(\sigma_i-\sigma_j)^2+4t^2}}{2}.
$$

记

$$
\Delta := \sigma_i-\sigma_j.
$$

那么

$$
\sqrt{\Delta^2+4t^2}
=
\Delta \sqrt{1+\frac{4t^2}{\Delta^2}}
=
\Delta + \frac{2t^2}{\Delta} + O(t^4).
$$

于是两个奇异值展开成

$$
s_i(t)
=
\sigma_i + \frac{t^2}{\sigma_i-\sigma_j} + O(t^4),
$$

$$
s_j(t)
=
\sigma_j - \frac{t^2}{\sigma_i-\sigma_j} + O(t^4).
$$

现在把它代回谱函数

$$
f_+(t):=\Psi(\boldsymbol{\Sigma}+tP_{ij}^+)=\phi(\ldots,s_i(t),\ldots,s_j(t),\ldots).
$$

由于这里

$$
s_i'(0)=s_j'(0)=0,
$$

所以对 $f_+(t)$ 做二阶求导时，不会出现

$$
\frac{\partial^2 \phi}{\partial \sigma^2}
$$

乘上一阶项的贡献，只剩下一阶梯度乘上奇异值的二阶变化：

$$
f_+''(0)
=
g_i s_i''(0) + g_j s_j''(0).
$$

而由上面的展开可知

$$
s_i''(0)=\frac{2}{\sigma_i-\sigma_j},
\qquad
s_j''(0)=-\frac{2}{\sigma_i-\sigma_j}.
$$

因此

$$
f_+''(0)
=
\frac{2(g_i-g_j)}{\sigma_i-\sigma_j}.
$$

再结合定义

$$
\alpha_{ij}
=
\frac14 f_+''(0),
$$

立刻得到

$$
\boxed{
\alpha_{ij}
=
\frac{g_i-g_j}{2(\sigma_i-\sigma_j)}.
}
$$

#### 推导 $\beta_{ij}$：沿 $P_{ij}^-$ 的旋转型混合模式

现在看反对称模式：

$$
\boldsymbol{\Sigma}_{ij} + tP_{ij}^-
=
\begin{bmatrix}
\sigma_i & t\\
-t & \sigma_j
\end{bmatrix}.
$$

这个矩阵一般不是对称矩阵，所以不能直接把“奇异值 = 特征值”拿来用。最自然的办法是看它的奇异值平方，也就是看

$$
\mathbf C(t)
:=
(\boldsymbol{\Sigma}_{ij} + tP_{ij}^-)^T
(\boldsymbol{\Sigma}_{ij} + tP_{ij}^-).
$$

直接算可得

$$
\mathbf C(t)
=
\begin{bmatrix}
\sigma_i^2+t^2 & t(\sigma_i-\sigma_j)\\
t(\sigma_i-\sigma_j) & \sigma_j^2+t^2
\end{bmatrix}.
$$

它的两个特征值就是奇异值平方。把它们记成

$$
\rho_i(t)=s_i(t)^2,\qquad \rho_j(t)=s_j(t)^2.
$$

用和上面同样的方法展开，记

$$
S:=\sigma_i+\sigma_j,
\qquad
\Delta:=\sigma_i-\sigma_j,
$$

则有

$$
\rho_{\pm}(t)
=
\frac{\sigma_i^2+\sigma_j^2+2t^2 \pm \Delta\sqrt{S^2+4t^2}}{2}.
$$

再展开平方根：

$$
\sqrt{S^2+4t^2}
=
S\sqrt{1+\frac{4t^2}{S^2}}
=
S+\frac{2t^2}{S}+O(t^4).
$$

于是得到

$$
\rho_i(t)
=
\sigma_i^2 + \frac{2\sigma_i}{\sigma_i+\sigma_j}t^2 + O(t^4),
$$

$$
\rho_j(t)
=
\sigma_j^2 + \frac{2\sigma_j}{\sigma_i+\sigma_j}t^2 + O(t^4).
$$

最后对平方根再做一次展开：

$$
s_i(t)=\sqrt{\rho_i(t)}
=
\sigma_i + \frac{t^2}{\sigma_i+\sigma_j} + O(t^4),
$$

$$
s_j(t)=\sqrt{\rho_j(t)}
=
\sigma_j + \frac{t^2}{\sigma_i+\sigma_j} + O(t^4).
$$

所以

$$
s_i''(0)=\frac{2}{\sigma_i+\sigma_j},
\qquad
s_j''(0)=\frac{2}{\sigma_i+\sigma_j}.
$$

因此

$$
f_-''(0)
=
g_i s_i''(0)+g_j s_j''(0)
=
\frac{2(g_i+g_j)}{\sigma_i+\sigma_j}.
$$

再结合定义

$$
\beta_{ij}=\frac14 f_-''(0),
$$

就得到

$$
\boxed{
\beta_{ij}
=
\frac{g_i+g_j}{2(\sigma_i+\sigma_j)}.
}
$$

这就是为什么一个分母里是

$$
\sigma_i-\sigma_j,
$$

另一个分母里是

$$
\sigma_i+\sigma_j.
$$

直觉上：

- 对称混合模式 $P_{ij}^+$ 让两个奇异值“此消彼长”，所以出现差
- 旋转型混合模式 $P_{ij}^-$ 让两个奇异值“同时上升”，所以出现和

其中：

- $\alpha_{ij}$ 对应“对称混合模式” $P_{ij}^+$
- $\beta_{ij}$ 对应“旋转型混合模式” $P_{ij}^-$

代码里的 `rightCoef` 就是后一条：

$$
\beta_{ij}
=
\frac{g_i+g_j}{2(\sigma_i+\sigma_j)},
$$

见 [IsotropicEnergy.cpp](/Users/jinceyang/Desktop/codebase/IPC/src/Energy/IsotropicEnergy.cpp#L387)。

而代码里的 `leftCoef` 则对应 $\alpha_{ij}$。在很多材料里它也能写成

$$
\alpha_{ij}
=
\frac{g_i-g_j}{2(\sigma_i-\sigma_j)},
$$

但在实现上通常把它交给每个材料模型自己提供一个解析式，这就是 `compute_BLeftCoef(...)` 的意义。

在我们贯穿全文的 Neo-Hookean 例子里，

$$
g_1 = \frac{8\mu+\lambda L}{3},
\qquad
g_2 = \lambda L,
\qquad
g_3 = \frac{3\mu+\lambda L}{2}.
$$

例如对 $(1,2)$ 这对子空间，直接代公式：

$$
\alpha_{12}
=
\frac{g_1-g_2}{2(\sigma_1-\sigma_2)}
=
\frac{\frac{8\mu+\lambda L}{3} - \lambda L}{2(3-1)}
=
\frac{4\mu-\lambda L}{6},
$$

$$
\beta_{12}
=
\frac{g_1+g_2}{2(\sigma_1+\sigma_2)}
=
\frac{\frac{8\mu+\lambda L}{3} + \lambda L}{2(3+1)}
=
\frac{2\mu+\lambda L}{6}.
$$

这就和后面代码里算出来的 `leftCoef/rightCoef` 完全对上了。

对 $(2,3)$ 和 $(3,1)$ 也完全同理：

$$
\alpha_{23}=\frac{g_2-g_3}{2(\sigma_2-\sigma_3)}=\frac{3\mu-\lambda L}{4},
\qquad
\beta_{23}=\frac{g_2+g_3}{2(\sigma_2+\sigma_3)}=\frac{\mu+\lambda L}{4},
$$

$$
\alpha_{31}=\frac{g_3-g_1}{2(\sigma_3-\sigma_1)}=\frac{7\mu-\lambda L}{12},
\qquad
\beta_{31}=\frac{g_3+g_1}{2(\sigma_3+\sigma_1)}=\frac{5\mu+\lambda L}{12}.
$$

按这个定义，二阶能量直接变成

$$
\delta^2 \Psi
=
\alpha_{ij}(b+c)^2
+
\beta_{ij}(b-c)^2.
$$

把它展开：

$$
\delta^2 \Psi
=
(\alpha_{ij}+\beta_{ij})(b^2+c^2)
+
2(\alpha_{ij}-\beta_{ij})bc.
$$

现在把这一步再拆得更细一点。我们要找的是一个 $2 \times 2$ 矩阵 $\mathbf B_{ij}$，使得

$$
\delta^2 \Psi
=
\begin{bmatrix}
b & c
\end{bmatrix}
\mathbf B_{ij}
\begin{bmatrix}
b\\c
\end{bmatrix}.
$$

先把一个一般的 $2 \times 2$ 矩阵写成

$$
\mathbf B_{ij}
=
\begin{bmatrix}
m_{11} & m_{12}\\
m_{21} & m_{22}
\end{bmatrix}.
$$

那么对应的二次型展开后就是

$$
\begin{bmatrix}
b & c
\end{bmatrix}
\begin{bmatrix}
m_{11} & m_{12}\\
m_{21} & m_{22}
\end{bmatrix}
\begin{bmatrix}
b\\c
\end{bmatrix}
=
m_{11}b^2 + (m_{12}+m_{21})bc + m_{22}c^2.
$$

而我们前面已经从 $(P_{ij}^+,P_{ij}^-)$ 的曲率分解得到了

$$
\delta^2 \Psi
=
(\alpha_{ij}+\beta_{ij})b^2
+
2(\alpha_{ij}-\beta_{ij})bc
+
(\alpha_{ij}+\beta_{ij})c^2.
$$

所以只要把这两条式子的系数一项一项对比，就得到：

$$
m_{11} = \alpha_{ij}+\beta_{ij},
\qquad
m_{22} = \alpha_{ij}+\beta_{ij},
$$

以及

$$
m_{12}+m_{21} = 2(\alpha_{ij}-\beta_{ij}).
$$

又因为 Hessian 必须是对称的，所以

$$
m_{12}=m_{21}.
$$

因此

$$
m_{12}=m_{21}=\alpha_{ij}-\beta_{ij}.
$$

把这四个条目放回去，就得到唯一的矩阵表示：

$$
\boxed{
\mathbf{B}_{ij}
=
\begin{bmatrix}
\alpha_{ij}+\beta_{ij} & \alpha_{ij}-\beta_{ij}\\
\alpha_{ij}-\beta_{ij} & \alpha_{ij}+\beta_{ij}
\end{bmatrix}.
}
$$

这就是代码里

$$
\texttt{leftCoef}+\texttt{rightCoef},
\qquad
\texttt{leftCoef}-\texttt{rightCoef}
$$

这四个条目为什么会长成这个形式的根本原因。

和代码对一下：

- `leftCoef` 对应 $\alpha_{ij}$，由材料模型给出，也就是 `compute_BLeftCoef(...)`
- `rightCoef` 对应 $\beta_{ij}$，由一阶导数
  $$
  g_i := \frac{\partial \Psi}{\partial \sigma_i}
  $$
  通过
  $$
  \beta_{ij} = \frac{g_i+g_j}{2(\sigma_i+\sigma_j)}
  $$
  计算得到

所以 [IsotropicEnergy.cpp](/Users/jinceyang/Desktop/codebase/IPC/src/Energy/IsotropicEnergy.cpp#L380) 里的

$$
\mathbf{B}_{ij}
=
\begin{bmatrix}
\alpha_{ij}+\beta_{ij} & \alpha_{ij}-\beta_{ij}\\
\alpha_{ij}-\beta_{ij} & \alpha_{ij}+\beta_{ij}
\end{bmatrix}
$$

不是“拍脑袋构造”，而是先在自然基 $(P_{ij}^+,P_{ij}^-)$ 下得到两条曲率，再换回 $(E_{ij},E_{ji})$ 基底后的结果。

在我们贯穿全文的 3D Neo-Hookean、$\sigma=(3,1,2)$ 例子里，前面记

$$
L := \ln 6,
\qquad
g_1 = \frac{8\mu+\lambda L}{3},
\qquad
g_2 = \lambda L,
\qquad
g_3 = \frac{3\mu+\lambda L}{2}.
$$

先算材料给出的 `leftCoef`：

$$
\alpha_{12}=\frac{4\mu-\lambda L}{6},
\qquad
\alpha_{23}=\frac{3\mu-\lambda L}{4},
\qquad
\alpha_{31}=\frac{7\mu-\lambda L}{12}.
$$

再算代码里的 `rightCoef`：

$$
\beta_{12}=\frac{g_1+g_2}{2(3+1)}=\frac{2\mu+\lambda L}{6},
$$

$$
\beta_{23}=\frac{g_2+g_3}{2(1+2)}=\frac{\mu+\lambda L}{4},
$$

$$
\beta_{31}=\frac{g_3+g_1}{2(2+3)}=\frac{5\mu+\lambda L}{12}.
$$

代回矩阵公式，就得到

$$
\mathbf{B}_{12}
=
\begin{bmatrix}
\mu & \frac{\mu-\lambda L}{3}\\[4pt]
\frac{\mu-\lambda L}{3} & \mu
\end{bmatrix},
\qquad
\mathbf{B}_{23}
=
\begin{bmatrix}
\mu & \frac{\mu-\lambda L}{2}\\[4pt]
\frac{\mu-\lambda L}{2} & \mu
\end{bmatrix},
$$

$$
\mathbf{B}_{31}
=
\begin{bmatrix}
\mu & \frac{\mu-\lambda L}{6}\\[4pt]
\frac{\mu-\lambda L}{6} & \mu
\end{bmatrix}.
$$

因此，$B$ 块的正式定义也很明确：

$$
\boxed{
\mathbf{B}_{ij}
\text{ 就是完整谱 Hessian } \mathbf{M} \text{ 限制在 } \mathcal{S}_{ij}=\operatorname{span}(E_{ij},E_{ji}) \text{ 上之后，在基 } (E_{ij},E_{ji}) \text{ 下的矩阵表示。}
}
$$

### 5.4 回到主线：$M$ 到底是干什么的

到这里如果你已经看懂了 $A$ 和 $B$，还会自然追问一句：

$$
\text{那它们最后拼出来的 } \mathbf M \text{ 到底是干什么的？}
$$

最短的答案是：

$$
\boxed{
\mathbf M \text{ 是材料能量 } \Psi \text{ 在当前点的完整二阶曲率，在 SVD 主轴坐标系下的矩阵表示。}
}
$$

更具体地说，设

$$
\mathbf F = \mathbf U \boldsymbol{\Sigma}\mathbf V^T,
\qquad
\widehat{\mathbf H} = \mathbf U^T \delta \mathbf F \mathbf V,
$$

那么对任意一个小扰动 $\delta \mathbf F$，二阶能量都可以写成

$$
\delta^2 \Psi[\delta \mathbf F]
=
\operatorname{vec}_r(\widehat{\mathbf H})^T
\mathbf M
\operatorname{vec}_r(\widehat{\mathbf H}).
$$

所以 $M$ 的作用就是：

$$
\text{给定当前点 } \mathbf F \text{ 和一个任意扰动 } \delta \mathbf F,
\text{ 告诉你材料能量的二次项是多少。}
$$

为什么它不是直接等于

$$
\frac{\partial^2 \Psi}{\partial \boldsymbol{\sigma}^2}
$$

呢？因为后者只回答了“纯奇异值方向”的曲率，而真实的矩阵扰动还可能包含非对角项。那些非对角项会诱发奇异向量旋转，它们的二阶响应正是三个 $B$ 块在负责。

所以：

- $A$：纯奇异值方向上的二阶曲率
- $B_{12},B_{23},B_{31}$：三对非对角耦合方向上的二阶曲率
- $M$：把这些方向全部合起来后的完整谱空间 Hessian

从主线角度看，整个过程是：

$$
\Psi(\sigma)
\quad\Longrightarrow\quad
\mathbf M
\quad\Longrightarrow\quad
\frac{\partial \operatorname{vec}(\mathbf P)}{\partial \operatorname{vec}(\mathbf F)}
\quad\Longrightarrow\quad
\frac{\partial^2 E}{\partial \mathbf x^2}.
$$

也就是说：

1. 材料子类先给出
   $$
   \frac{\partial \Psi}{\partial \sigma},
   \qquad
   \frac{\partial^2 \Psi}{\partial \sigma^2}
   $$
2. 基类再把这些量组装成 $A$ 和 $B$
3. $A+B$ 拼成完整的谱空间 Hessian $\mathbf M$
4. 再把 $\mathbf M$ 旋回世界坐标，得到
   $$
   \frac{\partial \operatorname{vec}(\mathbf P)}{\partial \operatorname{vec}(\mathbf F)}
   $$
5. 最后再通过几何链式法则，得到单元/全局的顶点 Hessian

所以 $M$ 不是最终的刚度矩阵，也不是最终的 $dP/dF$；它是中间那座关键的桥：

$$
\boxed{
\mathbf M \text{ 把“奇异值上的材料导数”变成了“对任意矩阵扰动的完整二阶响应”。}
}
$$

### 5.5 为什么 A 和 B 会拼成这样的 M

现在把前两节合在一起看。对任意一个 $3 \times 3$ 扰动

$$
\widehat{\mathbf{H}}
=
\sum_{i=1}^3 h_{ii}E_{ii}
+
h_{12}E_{12}+h_{21}E_{21}
+
h_{23}E_{23}+h_{32}E_{32}
+
h_{13}E_{13}+h_{31}E_{31},
$$

它正好被拆成 4 个互不耦合的子空间：

$$
\mathcal{D}
\oplus
\mathcal{S}_{12}
\oplus
\mathcal{S}_{23}
\oplus
\mathcal{S}_{31}.
$$

也就是说，谱空间 Hessian 在这四个子空间之间没有交叉项，所以二阶能量一定分解成

$$
\delta^2\Psi
=
\begin{bmatrix}
h_{11} & h_{22} & h_{33}
\end{bmatrix}
\mathbf A
\begin{bmatrix}
h_{11}\\h_{22}\\h_{33}
\end{bmatrix}
+
\begin{bmatrix}
h_{12} & h_{21}
\end{bmatrix}
\mathbf B_{12}
\begin{bmatrix}
h_{12}\\h_{21}
\end{bmatrix}
$$

$$
+
\begin{bmatrix}
h_{23} & h_{32}
\end{bmatrix}
\mathbf B_{23}
\begin{bmatrix}
h_{23}\\h_{32}
\end{bmatrix}
+
\begin{bmatrix}
h_{13} & h_{31}
\end{bmatrix}
\mathbf B_{31}
\begin{bmatrix}
h_{13}\\h_{31}
\end{bmatrix}.
$$

如果按“先对角、再三对子空间”的顺序给基底重排，也就是用

$$
(E_{11},E_{22},E_{33})
\oplus
(E_{12},E_{21})
\oplus
(E_{23},E_{32})
\oplus
(E_{13},E_{31}),
$$

那么完整谱 Hessian 就直接是块对角：

$$
\mathbf M_{\text{reordered}}
=
\begin{bmatrix}
\mathbf A & 0 & 0 & 0\\
0 & \mathbf B_{12} & 0 & 0\\
0 & 0 & \mathbf B_{23} & 0\\
0 & 0 & 0 & \mathbf B_{31}
\end{bmatrix}.
$$

但 IPC 代码并没有用这个“重排后的基底”，它用的是按行向量化

$$
\operatorname{vec}_r(\widehat{\mathbf H})
=
[\widehat H_{11},\widehat H_{12},\widehat H_{13},\widehat H_{21},\widehat H_{22},\widehat H_{23},\widehat H_{31},\widehat H_{32},\widehat H_{33}]^T.
$$

在这个坐标顺序里：

- $A$ 的三个坐标出现在索引 $(0,4,8)$
- $B_{12}$ 出现在索引 $(1,3)$
- $B_{23}$ 出现在索引 $(5,7)$
- $B_{31}$ 出现在索引 $(2,6)$

因此代码里的 $M$ 看上去不是“连续的四个块”，而是把同一个块对角结构嵌进了一个 $9 \times 9$ 稀疏矩阵里：

$$
\text{A 放在 }(0,4,8),\qquad
\mathbf B_{12}\text{ 放在 }(1,3),\qquad
\mathbf B_{23}\text{ 放在 }(5,7),\qquad
\mathbf B_{31}\text{ 放在 }(2,6).
$$

这正对应 [IsotropicEnergy.cpp](/Users/jinceyang/Desktop/codebase/IPC/src/Energy/IsotropicEnergy.cpp#L405) 后面的填充方式。你看到的那些散落索引，不是额外技巧，而只是“块对角矩阵在 $\operatorname{vec}_r$ 坐标顺序下的展开”。

### 5.6 一定要分清的三个对象

这一段最容易混的是三个不同层次的矩阵：

1. **奇异值空间 Hessian**
   $$
   \frac{\partial^2 \Psi}{\partial \boldsymbol{\sigma}^2}
   $$
   它只管纯奇异值方向。

2. **谱空间矩阵**
   $$
   \mathbf{M}
   $$
   它把 A 块和 B 块都收进来，是在 SVD 坐标系下对完整 $3 \times 3$ 扰动的 Hessian 表示。

3. **世界坐标中的 $F$ 空间 Hessian**
   $$
   \frac{\partial \operatorname{vec}(\mathbf{P})}{\partial \operatorname{vec}(\mathbf{F})}
   $$
   它还要通过
   $$
   (\mathbf{U}\otimes\mathbf{V})\,\mathbf{M}\,(\mathbf{U}\otimes\mathbf{V})^T
   $$
   才能得到。

一句话总结：

$$
\frac{\partial^2 \Psi}{\partial \boldsymbol{\sigma}^2}
\neq
\mathbf{M}
\neq
\frac{\partial \operatorname{vec}(\mathbf{P})}{\partial \operatorname{vec}(\mathbf{F})}.
$$

它们分别处在不同层次。

---

## 6. A+B 分解的系统推导

> **本节先回答三个问题**
>
> 1. 现在在哪个空间里？
>    在 **SVD 坐标系**里，把 Hessian 写成一个关于 $vec_r(\hat H)$ 的二次型。
> 2. 当前矩阵的维度和含义是什么？
>    当前对象是谱空间矩阵 $\mathbf{M}$。
> 3. 为什么这一块是 A 或 B？
>    看它作用的是“对角子空间”还是“非对角二维子空间”。

### 6.1 Worked Example：3D Neo-Hookean 在 $\sigma=(3,1,2)$ 的 A 块和 B 块

现在直接把贯穿全文的例子算完。

我们固定

$$
\mathbf{F}_\star = \operatorname{diag}(3,1,2),
\qquad
\boldsymbol{\sigma}_\star = (3,1,2),
\qquad
J_\star = 6,
\qquad
L := \ln 6.
$$

材料函数取仓库里的 3D Neo-Hookean：

$$
\Psi_{\mathrm{NH}}(\sigma)
=
\frac{\mu}{2}(\sigma_1^2+\sigma_2^2+\sigma_3^2-3)
-\mu \ln J
+\frac{\lambda}{2}(\ln J)^2,
\qquad
J=\sigma_1\sigma_2\sigma_3.
$$

这里我们先算 4 个对象：

1. 一阶导
   $$
   g_i := \frac{\partial \Psi}{\partial \sigma_i}
   $$
2. A 块
   $$
   \mathbf{A} = \frac{\partial^2 \Psi}{\partial \boldsymbol{\sigma}^2}
   $$
3. `BLeftCoef` 对应的
   $$
   \alpha_{12},\alpha_{23},\alpha_{31}
   $$
4. 代码里的
   $$
   \beta_{ij} = \frac{g_i + g_j}{2(\sigma_i+\sigma_j)}
   $$

先看一阶导。根据 [NeoHookeanEnergy.cpp](/Users/jinceyang/Desktop/codebase/IPC/src/Energy/Physics_Elasticity/NeoHookeanEnergy.cpp#L71)，

$$
\frac{\partial \Psi}{\partial \sigma_i}
=
\mu\left(\sigma_i-\frac{1}{\sigma_i}\right)
+
\lambda \frac{\ln J}{\sigma_i}.
$$

代入 $\sigma=(3,1,2)$ 可得

$$
g_1 = \frac{8\mu+\lambda L}{3},
\qquad
g_2 = \lambda L,
\qquad
g_3 = \frac{3\mu+\lambda L}{2}.
$$

再看 A 块。根据 [NeoHookeanEnergy.cpp](/Users/jinceyang/Desktop/codebase/IPC/src/Energy/Physics_Elasticity/NeoHookeanEnergy.cpp#L92)，

$$
A_{ii}
=
\mu\left(1+\frac{1}{\sigma_i^2}\right)
-\lambda \frac{\ln J - 1}{\sigma_i^2},
\qquad
A_{ij} = \frac{\lambda}{\sigma_i\sigma_j}\ (i\neq j).
$$

代入 $\sigma=(3,1,2)$ 后得到

$$
\boxed{
\mathbf{A}
=
\begin{bmatrix}
\frac{10\mu-\lambda(L-1)}{9} & \frac{\lambda}{3} & \frac{\lambda}{6}\\[6pt]
\frac{\lambda}{3} & 2\mu-\lambda(L-1) & \frac{\lambda}{2}\\[6pt]
\frac{\lambda}{6} & \frac{\lambda}{2} & \frac{5\mu-\lambda(L-1)}{4}
\end{bmatrix}
}
$$

这就是 `d2E_div_dsigma2` 在这个点上的具体值。

再看每个 B 块里的 $\alpha_{ij}$。根据 [NeoHookeanEnergy.cpp](/Users/jinceyang/Desktop/codebase/IPC/src/Energy/Physics_Elasticity/NeoHookeanEnergy.cpp#L116)，

$$
\alpha_{12}
=
\frac12\left(\mu+\frac{\mu-\lambda L}{\sigma_1\sigma_2}\right),
\qquad
\alpha_{23}
=
\frac12\left(\mu+\frac{\mu-\lambda L}{\sigma_2\sigma_3}\right),
\qquad
\alpha_{31}
=
\frac12\left(\mu+\frac{\mu-\lambda L}{\sigma_3\sigma_1}\right).
$$

代入 $\sigma=(3,1,2)$：

$$
\alpha_{12}=\frac{4\mu-\lambda L}{6},
\qquad
\alpha_{23}=\frac{3\mu-\lambda L}{4},
\qquad
\alpha_{31}=\frac{7\mu-\lambda L}{12}.
$$

代码里的右半项

$$
\beta_{ij}
=
\frac{g_i+g_j}{2(\sigma_i+\sigma_j)}
$$

则变成

$$
\beta_{12}=\frac{2\mu+\lambda L}{6},
\qquad
\beta_{23}=\frac{\mu+\lambda L}{4},
\qquad
\beta_{31}=\frac{5\mu+\lambda L}{12}.
$$

于是根据 [IsotropicEnergy.cpp](/Users/jinceyang/Desktop/codebase/IPC/src/Energy/IsotropicEnergy.cpp#L380)，

$$
\mathbf{B}_{ij}
=
\begin{bmatrix}
\alpha_{ij}+\beta_{ij} & \alpha_{ij}-\beta_{ij}\\
\alpha_{ij}-\beta_{ij} & \alpha_{ij}+\beta_{ij}
\end{bmatrix}.
$$

把上面的系数代进去以后，会得到三个非常整齐的块：

$$
\boxed{
\mathbf{B}_{12}
=
\begin{bmatrix}
\mu & \frac{\mu-\lambda L}{3}\\[4pt]
\frac{\mu-\lambda L}{3} & \mu
\end{bmatrix}
}
$$

$$
\boxed{
\mathbf{B}_{23}
=
\begin{bmatrix}
\mu & \frac{\mu-\lambda L}{2}\\[4pt]
\frac{\mu-\lambda L}{2} & \mu
\end{bmatrix}
}
$$

$$
\boxed{
\mathbf{B}_{31}
=
\begin{bmatrix}
\mu & \frac{\mu-\lambda L}{6}\\[4pt]
\frac{\mu-\lambda L}{6} & \mu
\end{bmatrix}
}
$$

如果你想先看一个具体数字，再取最简单的

$$
\mu=\lambda=1,
\qquad
L=\ln 6 \approx 1.791759.
$$

那么

$$
\mathbf{A} \approx
\begin{bmatrix}
1.02314 & 0.33333 & 0.16667\\
0.33333 & 1.20824 & 0.50000\\
0.16667 & 0.50000 & 1.05206
\end{bmatrix}
$$

$$
\mathbf{B}_{12}\approx
\begin{bmatrix}
1 & -0.26392\\
-0.26392 & 1
\end{bmatrix},
\qquad
\mathbf{B}_{23}\approx
\begin{bmatrix}
1 & -0.39588\\
-0.39588 & 1
\end{bmatrix},
\qquad
\mathbf{B}_{31}\approx
\begin{bmatrix}
1 & -0.13196\\
-0.13196 & 1
\end{bmatrix}.
$$

这一组矩阵就是“3D Neo-Hookean 在 $\sigma=(3,1,2)$ 点上的 A+B 分解”最具体的样子。

### 6.2 从这个 worked example 读出 A 块和 B 块各自管什么

在这个例子里，按行向量化

$$
\operatorname{vec}_r(\widehat{\mathbf{H}})
=
[h_{11},h_{12},h_{13},h_{21},h_{22},h_{23},h_{31},h_{32},h_{33}]^T.
$$

于是 9 个自由度自然分成四组：

1. 对角子空间
   $$
   \operatorname{span}(E_{11},E_{22},E_{33})
   $$
   对应坐标 $(h_{11},h_{22},h_{33})$

2. 非对角子空间
   $$
   \operatorname{span}(E_{12},E_{21})
   $$
   对应坐标 $(h_{12},h_{21})$

3. 非对角子空间
   $$
   \operatorname{span}(E_{23},E_{32})
   $$
   对应坐标 $(h_{23},h_{32})$

4. 非对角子空间
   $$
   \operatorname{span}(E_{13},E_{31})
   $$
   对应坐标 $(h_{13},h_{31})$

所以在这个具体例子里：

- $A$ 管的是三个纯奇异值方向的二次曲率
- $B_{12}$ 管的是主轴 $1$ 和 $2$ 的混合扰动
- $B_{23}$ 管的是主轴 $2$ 和 $3$ 的混合扰动
- $B_{31}$ 管的是主轴 $3$ 和 $1$ 的混合扰动

你也可以反过来看：每个 B 块之所以一定是 $2 \times 2$，就是因为每一对非对角方向本身就张成一个二维子空间。

### 6.3 从这个具体例子推广到一般 $3 \times 3$

对 $3 \times 3$ 扰动矩阵，一共有 9 个自由度。最自然的基正是：

1. 3 个对角方向
   $$
   E_{11},\ E_{22},\ E_{33}
   $$

2. 3 对非对角方向
   $$
   (E_{12},E_{21}),\quad
   (E_{23},E_{32}),\quad
   (E_{13},E_{31})
   $$

所以维度分解为：

$$
3 + 2 + 2 + 2 = 9.
$$

因此谱空间 Hessian 的最自然结构就是：

$$
\mathbf{M}_{3\times 3}
=
\begin{bmatrix}
\mathbf{A} & 0 & 0 & 0 \\
0 & \mathbf{B}_{12} & 0 & 0 \\
0 & 0 & \mathbf{B}_{23} & 0 \\
0 & 0 & 0 & \mathbf{B}_{31}
\end{bmatrix}
$$

这里块对角不是说“矩阵 literally 按这个顺序存储”，而是说它在合适基底下分解成：

- 一个 $3 \times 3$ 的 A 块
- 三个 $2 \times 2$ 的 B 块

### 6.4 为什么代码里的索引是 $(0,4,8)$、$(1,3)$、$(5,7)$、$(2,6)$

IPC 代码采用按行向量化：

$$
\operatorname{vec}_r(\widehat{\mathbf{H}})
=
[\widehat H_{11},\widehat H_{12},\widehat H_{13},\widehat H_{21},\widehat H_{22},\widehat H_{23},\widehat H_{31},\widehat H_{32},\widehat H_{33}]^T.
$$

于是：

- 对角方向
  $$
  E_{11}, E_{22}, E_{33}
  $$
  对应索引
  $$
  0,\ 4,\ 8
  $$

- 子空间
  $$
  (E_{12},E_{21})
  $$
  对应索引
  $$
  (1,3)
  $$

- 子空间
  $$
  (E_{23},E_{32})
  $$
  对应索引
  $$
  (5,7)
  $$

- 子空间
  $$
  (E_{13},E_{31})
  $$
  对应索引
  $$
  (2,6)
  $$

这就是代码里 $M$ 的布局来源。它不是某种优化技巧先决定的，而是数学分解先决定的。你在 [IsotropicEnergy.cpp](/Users/jinceyang/Desktop/codebase/IPC/src/Energy/IsotropicEnergy.cpp#L435) 里会看到这最后一块的注释仍然对应零基索引的 `(2,0)` 那一对；按我们这里的数学记号，它对应的仍然是 $B_{31}$ / $(E_{13},E_{31})$ 这对子空间。

### 6.5 一句话压缩 A+B 分解

如果你只想记住一句话，那么就是：

$$
\boxed{
\text{A+B 分解是在 SVD 主轴基底下，把 Hessian 按“3个对角方向 + 3个非对角二维子空间”写成块结构。}
}
$$

---

## 7. 更一般的谱函数理论视角

这一节不试图展开成一本矩阵分析教材，只补上实现 A+B 分解所需的最低充分理论。

### 7.1 什么叫 unitarily invariant / spectral function

如果一个函数满足

$$
\Psi(\mathbf{Q}_1 \mathbf{F} \mathbf{Q}_2)
=
\Psi(\mathbf{F}),
$$

对所有正交矩阵 $\mathbf{Q}_1,\mathbf{Q}_2$ 都成立，那么它只依赖于奇异值。

这类函数就是矩阵上的**谱函数**。换句话说，存在一个对称标量函数 $\phi$ 使得

$$
\Psi(\mathbf{F}) = \phi(\sigma(\mathbf{F})).
$$

“对称”意味着交换奇异值顺序不改变函数值。

### 7.2 Fréchet derivative 的直觉

对标量函数 $f(\mathbf{X})$，Fréchet 导数不是一个数，而是一个线性映射：

$$
Df(\mathbf{X})[\mathbf{H}]
$$

表示在点 $\mathbf{X}$ 沿方向 $\mathbf{H}$ 的一阶变化。

它满足

$$
f(\mathbf{X}+\mathbf{H})
=
f(\mathbf{X})
+
Df(\mathbf{X})[\mathbf{H}]
+
o(\|\mathbf{H}\|).
$$

在我们最熟悉的矩阵情形里，这个线性映射通常能写成

$$
Df(\mathbf{X})[\mathbf{H}]
=
\langle \nabla f(\mathbf{X}), \mathbf{H} \rangle_F.
$$

二阶导数则是一个双线性型：

$$
D^2 f(\mathbf{X})[\mathbf{H},\mathbf{H}].
$$

这就是前面反复出现的“二阶能量”。

### 7.3 为什么谱函数的 Hessian 会在主轴基底下块化

对谱函数来说，主轴基底天然把矩阵扰动拆成两类：

1. **改奇异值的方向**
2. **改奇异向量的方向**

由于函数本身对左右正交变换不敏感，它不关心“具体是哪一个世界坐标轴”，只关心：

- 主拉伸值变了多少
- 主轴之间的相对混合怎样变化

这会强迫 Hessian 在主轴基底下保持前面讲过的子空间分解：

$$
\operatorname{span}(E_{11},E_{22},E_{33})
\oplus
\operatorname{span}(E_{12},E_{21})
\oplus
\operatorname{span}(E_{23},E_{32})
\oplus
\operatorname{span}(E_{13},E_{31}).
$$

因此它自然长成 A+B 结构，而不是一个无规律的 $9 \times 9$ 稠密矩阵。

### 7.4 为什么还要旋回世界坐标

前面整个 A+B 分解都在主轴基底下进行。可实际求解器并不知道“当前主轴坐标系”是什么，它只知道当前世界坐标里的 $\mathbf{F}$。

所以谱空间里的 Hessian 表示 $M$，还必须通过基变换回到世界坐标里的 $F$ 空间：

$$
\boxed{
\frac{\partial \operatorname{vec}(\mathbf{P})}{\partial \operatorname{vec}(\mathbf{F})}
=
(\mathbf{U}\otimes\mathbf{V})\,
\mathbf{M}\,
(\mathbf{U}\otimes\mathbf{V})^T
}
$$

这一步不是“又做了一次新推导”，而只是把同一个线性算子从主轴基底换回世界坐标基底。

---

## 8. 回到 IPC：从数学对象到代码对象

到这里为止，前面的主线完全是数学。现在我们一次性把它对回 IPC 里的对象。

### 8.1 四个最重要的对象

| 数学对象 | 含义 | IPC 中的对象 |
|---|---|---|
| $\frac{\partial^2 \Psi}{\partial \boldsymbol{\sigma}^2}$ | 奇异值空间 Hessian | `d2E_div_dsigma2` |
| $\alpha_{ij}$ | B 块里的材料相关系数 | `BLeftCoef` |
| $\mathbf{M}$ | SVD 坐标系里的谱空间 Hessian | `M` |
| $\frac{\partial \operatorname{vec}(w\mathbf{P})}{\partial \operatorname{vec}(\mathbf{F})}$ | 世界坐标里的 $F$ 空间材料 Hessian | `wdP_div_dF` |

这里要再强调一次：

$$
\frac{\partial^2 \Psi}{\partial \boldsymbol{\sigma}^2}
\neq
\mathbf{M}
\neq
wdP\_div\_dF.
$$

### 8.2 `compute_dP_div_dF(...)` 在做什么

在 [IsotropicEnergy.cpp](/Users/jinceyang/Desktop/codebase/IPC/src/Energy/IsotropicEnergy.cpp#L362) 的 `compute_dP_div_dF(...)` 里，代码正是在做这条链：

$$
\frac{\partial \Psi}{\partial \boldsymbol{\sigma}},
\quad
\frac{\partial^2 \Psi}{\partial \boldsymbol{\sigma}^2},
\quad
\alpha_{ij}
\quad\Longrightarrow\quad
\mathbf{M}
\quad\Longrightarrow\quad
wdP\_div\_dF.
$$

结构对应关系是：

- `d2E_div_dsigma2` 提供 A 块
- `compute_BLeftCoef(...)` 提供每个 B 块里的 `α`
- 代码用
  $$
  \beta_{ij} = \frac{\partial\Psi/\partial\sigma_i + \partial\Psi/\partial\sigma_j}{2(\sigma_i+\sigma_j)}
  $$
  组装 $B$
- $M$ 的索引布局正是前面讲过的
  $$
  (0,4,8),\ (1,3),\ (5,7),\ (2,6)
  $$
- 最后通过
  $$
  (\mathbf{U}\otimes\mathbf{V})\,\mathbf{M}\,(\mathbf{U}\otimes\mathbf{V})^T
  $$
  得到 `wdP_div_dF`

### 8.3 为什么 `legacy / gop / kron` 不在 A+B 这一层

这三个实现不是在回答“如何从 $\sigma$ 得到 `wdP_div_dF`”，而是在回答：

$$
\text{既然已经有了 }
\mathbf{K}_F
=
\frac{\partial \operatorname{vec}(w\mathbf{P})}{\partial \operatorname{vec}(\mathbf{F})},
\text{怎样把它映射回顶点空间？}
$$

也就是：

$$
\mathbf{H}_e
=
\mathbf{J}^T \mathbf{K}_F \mathbf{J},
\qquad
\mathbf{J}
=
\frac{\partial \operatorname{vec}(\mathbf{F})}{\partial \mathbf{x}_e}.
$$

所以层次关系是：

- **A+B 分解**
  $$
  \sigma \to F
  $$
- **`legacy / gop / kron`**
  $$
  F \to x
  $$

### 8.4 三条 Hessian 路径的数学关系

1. `legacy`
   - 不显式构造 $\mathbf{J}$
   - 用两次 `dF_div_dx_mult(...)` 实现
     $$
     \mathbf{J}^T \mathbf{K}_F \mathbf{J}
     $$

2. `kron`
   - 显式构造
     $$
     \mathbf{J}
     $$
   - 直接做
     $$
     \mathbf{H}_e = \mathbf{J}^T \mathbf{K}_F \mathbf{J}
     $$

3. `gop`
   - 不显式构造整个 $\mathbf{J}$
   - 而是利用
     $$
     \mathbf{F} = \mathbf{X}\mathbf{G}
     $$
     的块结构，按 `G` 的行向量做小块收缩

三者数学上是同一个对象，只是实现形式不同。

### 8.5 一个对象流图

把整个链路压成一个图，就是：

```text
材料模型给出：
  ∂Ψ/∂σ,  ∂²Ψ/∂σ²,  α_ij
        │
        ▼
谱空间 Hessian：
  A 块 + B 块  →  M
        │
        ▼
旋回 F 空间：
  wdP_div_dF = ∂vec(wP)/∂vec(F)
        │
        ▼
几何链式法则：
  H_e = J^T K_F J
        │
        ├── legacy：两次 dF_div_dx_mult
        ├── kron：显式 J^T K_F J
        └── gop：G-operator 块收缩
```

### 8.6 读完这份讲义后，你应该能自己回答的问题

如果这份专题真的起到了桥梁作用，那么你现在应该能自己回答：

1. 为什么不能只看
   $$
   \frac{\partial^2 \Psi}{\partial \sigma^2}
   $$
2. 为什么 A 对应对角方向、B 对应非对角二维子空间
3. 为什么 $M$ 是谱空间 Hessian，而 `wdP_div_dF` 是 $F$ 空间 Hessian
4. 为什么 `legacy / gop / kron` 是在 A+B 之后才出现的

如果这四个问题你已经能说清楚，那么 A+B 分解就已经不再是“一个奇怪的代码技巧”，而是一个很自然的矩阵扰动分解。

## 9. 与 IPC 论文主线的连接

如果把这份专题笔记放回 IPC 论文主线，它真正支撑的是“为什么每个单元的弹性 Hessian 可以先在局部谱空间里处理，再稳定地装到全局 Newton 系统里”。

`paper.extract/document.md` 在 Section 4.3 有一句很关键的话：论文沿用了 Teran et al. 的做法，对 per-element elasticity Hessian 先做 PSD 投影，再进行全局装配。要想读懂这句话，至少要分清本笔记里反复强调的四层对象：

1. 谱空间的一阶量：$\partial \Psi / \partial \sigma$。
2. 谱空间的二阶量：A 块、B 块，以及它们拼成的 $M$。
3. 旋回到 $F$ 空间后的 Hessian：`wdP_div_dF` 这一类对象。
4. 再通过几何链式法则落到节点位置 $x$ 上的单元刚度块。

于是 IPC 论文里那句看似轻描淡写的“project per-element elasticity Hessians to PSD”，背后真正的对象流其实是

$$
\frac{\partial^2 \Psi}{\partial \sigma^2}
\;\to\;
A+B
\;\to\;
\frac{\partial\,\mathrm{vec}(P)}{\partial\,\mathrm{vec}(F)}
\;\to\;
\frac{\partial^2 \Psi}{\partial x^2}\Big|_{\text{element}}
\;\to\;
\text{PSD projection}
\;\to\;
\text{global assembly}.
$$

从课程依赖关系上看，这份笔记正好位于：

1. `note_weak_form_from_zero.md` 之后，因为你得先知道连续体和 FEM 离散从哪里来。
2. `lecture02.md` 到 `lecture04.md` 之后，因为你得已经认识 $F$、$\Psi$、$P$、四面体装配。
3. `lecture09.md` 之前，因为到了 projected Newton 那一讲，论文已经默认你接受“局部 Hessian 可先修正再装配”这一整套思路。

所以它不是一份独立数学附录，而是把“材料模型的二阶信息”接到 IPC 求解器核心的一座桥。
