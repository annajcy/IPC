# Lecture 5：时间积分与增量势能

> **所属部分**：第一部分 · 问题定义与连续介质力学基础
> **关键文件**：`src/TimeStepper/Optimizer.hpp`, `src/TimeStepper/Optimizer.cpp`
> **论文对应**：Equation 1–2，Section 2 (Time discretization)，Section 4.1 (Barrier-augmented incremental potential)
> **目标**：理解为什么一个隐式时间步可以写成最小化问题，并看懂 IPC 中 Backward Euler、Newmark、admissible set 与 barrier IP 在代码里的具体落点。

---

## 零、数学前置

本讲真正的门槛不是记住 Backward Euler 或 Newmark 的公式，而是看懂：

1. 为什么离散动力学方程可以写成某个标量函数的一阶最优性条件
2. 为什么接触约束不是“只看时刻 $t+1$ 的几何状态”，而是要看整个时间段上的轨迹
3. 为什么 Newmark 里是 $\beta$ 进入位置优化，而 $\gamma$ 主要出现在速度更新中

### 0.1 质量加权二次型的梯度

设 $M\in\mathbb{R}^{3n\times 3n}$ 是对称正定矩阵，定义

$$
\phi(x)=\frac{1}{2}(x-\hat{x})^T M (x-\hat{x}).
$$

因为 $M=M^T$，它的梯度就是

$$
\boxed{
\nabla_x \phi(x)=M(x-\hat{x})
}
$$

这条式子是增量势能的代数核心。只要离散动力学残差能写成

$$
M(x-\hat{x}) + \text{其他项}=0,
$$

就很可能存在一个“二次型 + 其他势能项”的优化目标，其驻点恰好给出该时间步的解。

一个最小例子：令

$$
M=
\begin{bmatrix}
2&0\\
0&1
\end{bmatrix},
\qquad
\hat{x}=
\begin{bmatrix}
1\\0
\end{bmatrix},
\qquad
x=
\begin{bmatrix}
1.5\\-2
\end{bmatrix}.
$$

则

$$
M(x-\hat{x})=
\begin{bmatrix}
2&0\\
0&1
\end{bmatrix}
\begin{bmatrix}
0.5\\-2
\end{bmatrix}
=
\begin{bmatrix}
1\\-2
\end{bmatrix}.
$$

这说明：质量越大，偏离预测位置的代价梯度就越大。

### 0.2 线性时间轨迹

在一个时间步里，我们常把轨迹近似成从 $x^t$ 到 $x^{t+1}$ 的线性插值：

$$
\boxed{
x^\tau = (1-\tau)x^t + \tau x^{t+1},\qquad \tau\in[0,1]
}
$$

这条轨迹会在 IPC 论文的 admissible set 里反复出现。它表达的不是“两个端点是否有效”，而是“这一整段插值轨迹是否一直有效”。

这一区别非常重要。一个构形在 $t$ 时刻和 $t+1$ 时刻都不穿透，并不自动意味着它们之间的线性插值也不穿透。这正是连续碰撞检测（continuous collision detection, CCD）存在的根本原因。

### 0.3 Newmark 的预测-校正结构

Newmark 方法是用来解决**二阶动力学方程的时间离散**问题的。我们在 FEM 里真正要推进的是

$$
M\ddot{x}=f_{\mathrm{int}}(x)+f_{\mathrm{ext}}(t),
$$

也就是“已知当前时刻的位置、速度、加速度，怎样走到下一时刻”。

这里的困难在于：未知量不只一个。到 $t+1$ 时刻时，我们同时关心

- 位置 $x^{t+1}$
- 速度 $v^{t+1}$
- 加速度 $a^{t+1}$

如果只写一条动力学方程，其实还不够把三者关系完全定住。所以时间积分方法本质上都在做同一件事：

> 用某种近似规则，把 $x,v,a$ 在一个时间步内的关系补充完整。

Newmark 就是其中最经典的一类规则。它特别适合**二阶系统**，因为它不是先把系统硬改写成一阶再积分，而是直接围绕“位置-速度-加速度”三者来设计更新公式。

#### 0.3.1 它到底想解决什么问题

最朴素的想法是：如果我知道当前加速度 $a^t$，那能不能直接做一个泰勒展开？

$$
x^{t+1}\approx x^t + h v^t + \frac{1}{2}h^2 a^t.
$$

这其实就是“假设这一个时间步里加速度不变”。问题是，在隐式弹性里，真正决定运动的是

$$
a^{t+1}=M^{-1}(f_{\mathrm{int}}(x^{t+1})+f_{\mathrm{ext}}^{t+1}),
$$

也就是说，加速度本身取决于**下一时刻的位置**。所以如果只用 $a^t$ 去外推，往往会不稳定，尤其当系统很硬时。

Newmark 的思想就是：

- 先用已知的旧信息做一个“预测”
- 再把真正未知的 $a^{t+1}$ 留出来做“校正”

这样既保留了时间推进的结构，又允许把下一时刻的内力隐式地带进来。

#### 0.3.2 为什么叫“预测-校正”

把位置公式写成

$$
x^{t+1}=x^t + h v^t + h^2\left(\frac{1}{2}-\beta\right)a^t + \beta h^2 a^{t+1}.
$$

这个式子可以拆成两部分看：

第一部分

$$
\hat{x}_{\mathrm{NM},0}
=
x^t + h v^t + h^2\left(\frac{1}{2}-\beta\right)a^t
$$

只依赖旧时刻已知量，因此它是一个**预测位置**。你可以把它理解成：

- 先按当前速度走一步
- 再用旧加速度做一个二阶修正
- 但故意不把整份 $\tfrac12 h^2 a^t$ 都用掉，而是给未来加速度 $a^{t+1}$ 留出一个权重 $\beta$

第二部分

$$
\beta h^2 a^{t+1}
$$

就是**校正量**。它告诉我们：最终位置不等于单纯预测值，而是要再根据下一时刻真实加速度修正一次。

于是

$$
x^{t+1}-\hat{x}_{\mathrm{NM},0}=\beta h^2 a^{t+1}
$$

这句话的意思就非常直白了：

> 预测先给你一个“如果未来加速度还没考虑完全时”的落点；校正再根据真正的 $a^{t+1}$ 把它推到最终位置。

这就是“预测-校正结构”的来源。

#### 0.3.3 一个最小直觉例子

假设某个一维质点在时刻 $t$ 的状态是

$$
x^t=0,\qquad v^t=1,\qquad a^t=2,
$$

取

$$
h=0.1,\qquad \beta=\frac14.
$$

那么预测位置是

$$
\hat{x}_{\mathrm{NM},0}
=
0 + 0.1\times 1 + 0.1^2\left(\frac12-\frac14\right)\times 2
=
0.105.
$$

如果随后通过隐式方程求得

$$
a^{t+1}=6,
$$

那么校正量就是

$$
\beta h^2 a^{t+1}
=
\frac14\times 0.01\times 6
=
0.015.
$$

于是最终位置变成

$$
x^{t+1}=0.105+0.015=0.12.
$$

这个例子里最重要的不是数字本身，而是结构：

- `0.105` 来自已知旧信息，所以可以先算
- `0.015` 来自未知新加速度，所以必须和隐式力平衡一起求

#### 0.3.4 它的原理到底是什么

从本质上说，Newmark 是在假设：**在一个时间步内，速度和位置可以由某种“平均加速度”规律来近似更新。**

参数 $\beta,\gamma$ 就是在指定这种平均规则：

- $\beta$ 控制加速度如何进入位置更新
- $\gamma$ 控制加速度如何进入速度更新

也因此，Newmark 不是某条神秘公式，而是一族方法。不同的 $(\beta,\gamma)$ 选择，会带来不同的稳定性、精度和数值阻尼。

最常见的平均加速度格式是

$$
\beta=\frac14,\qquad \gamma=\frac12,
$$

它在结构动力学里非常经典，因为它兼顾了稳定性和相对自然的物理行为。

#### 0.3.5 它和 Backward Euler 有什么不同

Backward Euler 也能做隐式推进，但它更像是先更新速度，再由

$$
x^{t+1}=x^t+h v^{t+1}
$$

把位置带出来。这样做简单、稳定，但数值耗散通常更强。

Newmark 更细一点，它显式地保留了：

- 旧速度 $v^t$
- 旧加速度 $a^t$
- 新加速度 $a^{t+1}$

三者在位置更新中的不同角色，因此给了我们一个更灵活的二阶系统积分框架。

对 IPC / 隐式 FEM 来说，你现在最需要抓住的不是所有稳定性定理，而是下面这句：

> Newmark 的位置方程把未知的 $a^{t+1}$ 线性地放进了 $x^{t+1}$，因此可以把动力学残差改写成“位置偏离预测值”的优化项。

这正是后面会出现 $\beta h^2$ 的原因。

你也可以把它和 Backward Euler 做一个最短对比：

- 在 Backward Euler 里，惯性项对应的预测位置主要来自

$$
\hat{x}_{\mathrm{BE}} \approx x^t + h v^t,
$$

也就是“当前位置 + 速度外推”的一阶预测

- 在 Newmark 里，预测位置变成

$$
\hat{x}_{\mathrm{NM},0}
=
x^t + h v^t + h^2\left(\frac{1}{2}-\beta\right)a^t,
$$

因此它显式加入了旧加速度 $a^t$，也就是二阶信息

所以可以把两者的区别粗略记成：

> Backward Euler 的惯性参考点主要是一阶外推；  
> Newmark 的惯性参考点在此基础上加入了加速度修正，因此更像二阶预测。

不过还要注意，Newmark 不是“只多加了一个二阶项”这么简单。它还保留了未知的新加速度：

$$
x^{t+1}-\hat{x}_{\mathrm{NM},0}=\beta h^2 a^{t+1},
$$

因此最终仍然是一个隐式方法，而不是纯显式外推。

Newmark 方法的位移更新写成

$$
x^{t+1}=x^t + h v^t + h^2\left(\frac{1}{2}-\beta\right)a^t + \beta h^2 a^{t+1}.
$$

定义预测位置

$$
\hat{x}_{\mathrm{NM},0}
=x^t + h v^t + h^2\left(\frac{1}{2}-\beta\right)a^t,
$$

则有

$$
\boxed{
x^{t+1}-\hat{x}_{\mathrm{NM},0}=\beta h^2 a^{t+1}
}
$$

这说明：

- $\beta$ 决定“当前位置偏离预测位置”与加速度之间的比例
- 因此 $\beta$ 会直接进入位置优化问题

而速度更新则是

$$
v^{t+1}=v^t + h\big((1-\gamma)a^t + \gamma a^{t+1}\big),
$$

因此 $\gamma$ 主要控制的是**速度后处理**与数值阻尼，而不是位置优化目标本身。

### 0.4 公式速查表

本讲最常用的三个式子是：

$$
\boxed{
\nabla_x \frac{1}{2}(x-\hat{x})^T M(x-\hat{x}) = M(x-\hat{x})
}
$$

$$
\boxed{
x^\tau = (1-\tau)x^t + \tau x^{t+1}
}
$$

$$
\boxed{
x^{t+1}-\hat{x}_{\mathrm{NM},0}=\beta h^2 a^{t+1}
}
$$

它们会分别在 §1.3 的 Backward Euler 推导、§1.4 的 Newmark 推导、§1.7 的 admissible set，以及 §2.3–§2.7 的代码分析里反复出现。

---

## 一、理论讲解

这一节只讲数学与物理，不谈代码。目标是把“动力学方程”和“优化目标”之间的桥梁搭起来。

本节路线如下：

1. 统一内部力与弹性能的符号
2. 从 Backward Euler 推导增量势能
3. 从 Newmark 推导 $\beta h^2$ 加权的势能
4. 解释稳定性、数值耗散与 $\beta,\gamma$ 的角色
5. 理解 admissible set 与约束时间步
6. 从 constrained IP 过渡到 barrier-augmented IP

### 1.1 运动方程与内部力约定

上一讲我们已经得到空间离散后的总弹性能

$$
\Psi_h(x).
$$

这一讲采用以下记号约定：

$$
\boxed{
f_{\mathrm{int}}(x) = -\nabla_x \Psi_h(x)
}
$$

也就是说，内部力是弹性能梯度的负号。于是离散动力学方程写成

$$
\boxed{
M\ddot{x} = f_{\mathrm{int}}(x) + f_{\mathrm{ext}}(t)
}
$$

其中：

- $x\in\mathbb{R}^{3n}$ 是所有节点位置组成的向量
- $M$ 是质量矩阵
- $f_{\mathrm{ext}}$ 可以包括重力、外载、边界力等

这样写的好处是力平衡形式直观；而一旦需要进入优化推导，我们再把 $f_{\mathrm{int}}(x)$ 换回 $-\nabla_x\Psi_h(x)$ 即可。

### 1.2 为什么要用隐式时间积分

如果用显式方法，时间步长必须受到 CFL 约束。对于刚材料、细网格或高频接触，显式步长会非常小。

隐式时间积分的核心思想是：把下一时刻的未知量放到右端力里一起求解。代价是每一步要解一个非线性系统；回报是更好的稳定性和更大的时间步长。

IPC 选择进一步把这个非线性系统写成一个最小化问题。这样做的好处至少有三个：

1. 可以直接使用 Newton、线搜索、Hessian 投影等优化工具
2. 接触障碍函数可以自然地加到总目标里
3. “惯性 + 弹性 + 接触”都变成同一目标函数中的项，推导和实现都更统一

### 1.3 Backward Euler：从时间离散到增量势能

Backward Euler（BE）写成速度-位置形式是

$$
v^{t+1}=v^t + h M^{-1}\big(f_{\mathrm{int}}(x^{t+1}) + f_{\mathrm{ext}}^{t+1}\big),
$$

$$
x^{t+1}=x^t + h v^{t+1}.
$$

把第一式代入第二式，并把 $f_{\mathrm{int}}(x)=-\nabla_x \Psi_h(x)$ 代回去：

$$
x^{t+1}
= x^t + h v^t + h^2 M^{-1}\big(-\nabla_x\Psi_h(x^{t+1}) + f_{\mathrm{ext}}^{t+1}\big).
$$

两边同乘 $M$ 并整理：

$$
M\big(x^{t+1} - x^t - h v^t\big)
+ h^2 \nabla_x \Psi_h(x^{t+1})
- h^2 f_{\mathrm{ext}}^{t+1}
= 0.
$$

先定义一个不含外力的纯惯性预测位置

$$
\hat{x}_0 = x^t + h v^t.
$$

则上式变成

$$
M(x^{t+1}-\hat{x}_0)
+ h^2 \nabla_x\Psi_h(x^{t+1})
- h^2 f_{\mathrm{ext}}^{t+1}
=0.
$$

现在利用 §0.1 的二次型梯度公式，就能识别出它是下面目标函数的一阶最优性条件：

$$
\boxed{
E_{\mathrm{BE}}(x)
= \frac{1}{2}(x-\hat{x}_0)^T M(x-\hat{x}_0)
+ h^2 \Psi_h(x)
- h^2 x^T f_{\mathrm{ext}}^{t+1}
}
$$

对它求导：

$$
\nabla_x E_{\mathrm{BE}}(x)
= M(x-\hat{x}_0) + h^2\nabla_x\Psi_h(x) - h^2 f_{\mathrm{ext}}^{t+1}.
$$

令梯度为零，就回到了 Backward Euler 的离散平衡方程。

#### 1.3.1 与论文 Eq. 1 的关系

论文 Eq. 1 写成

$$
E(x, x^t, v^t)
= \frac{1}{2}(x-\hat{x})^T M(x-\hat{x})
- h^2 x^T f_d
+ h^2 \Psi_h(x),
$$

其中

$$
\hat{x}=x^t + h v^t + h^2 M^{-1} f_e.
$$

这里把外力拆成了：

- $f_e$：可吸收到预测位置中的保守外力
- $f_d$：仍然显式保留的耗散项

两种写法其实只是**记账方式不同**。因为

$$
\frac{1}{2}(x-\hat{x})^T M(x-\hat{x})
= \frac{1}{2}(x-\hat{x}_0)^T M(x-\hat{x}_0) - h^2 x^T f_e + C,
$$

其中 $C$ 是与 $x$ 无关的常数。最小化问题不受常数项影响，所以：

- 把外力写进 $-h^2 x^T f_{\mathrm{ext}}$ 可以
- 把保守外力吸收到 $\hat{x}$ 里也可以

这正是 syllabus 写法和论文写法可以并存的原因。

### 1.4 Newmark：为什么会出现 $\beta h^2$

Newmark 位置与速度更新公式为

$$
x^{t+1}=x^t + h v^t + h^2\left(\frac{1}{2}-\beta\right)a^t + \beta h^2 a^{t+1},
$$

$$
v^{t+1}=v^t + h\big((1-\gamma)a^t + \gamma a^{t+1}\big).
$$

将动力学方程

$$
M a^{t+1}= -\nabla_x \Psi_h(x^{t+1}) + f_{\mathrm{ext}}^{t+1}
$$

代回位置更新式，得到

$$
x^{t+1}
= x^t + h v^t + h^2\left(\frac{1}{2}-\beta\right)a^t
+ \beta h^2 M^{-1}\big(-\nabla_x\Psi_h(x^{t+1}) + f_{\mathrm{ext}}^{t+1}\big).
$$

定义不吸收外力时的预测位置

$$
\hat{x}_{\mathrm{NM},0}
= x^t + h v^t + h^2\left(\frac{1}{2}-\beta\right)a^t,
$$

则可改写成

$$
M(x^{t+1}-\hat{x}_{\mathrm{NM},0})
+ \beta h^2 \nabla_x\Psi_h(x^{t+1})
- \beta h^2 f_{\mathrm{ext}}^{t+1}
=0.
$$

于是对应的增量势能是

$$
\boxed{
E_{\mathrm{NM}}(x)
= \frac{1}{2}(x-\hat{x}_{\mathrm{NM},0})^T M(x-\hat{x}_{\mathrm{NM},0})
+ \beta h^2 \Psi_h(x)
- \beta h^2 x^T f_{\mathrm{ext}}^{t+1}
}
$$

这条式子解释了为什么代码里 Newmark 分支会把弹性能项乘以 $\beta h^2$。

如果像论文那样把保守外力吸收到预测位置里，再定义

$$
\hat{x}_{\mathrm{NM}}
= x^t + h v^t + h^2\left(\frac{1}{2}-\beta\right)a^t + \beta h^2 M^{-1}f_e^{t+1},
$$

则也可以写成

$$
E_{\mathrm{NM}}(x)
= \frac{1}{2}(x-\hat{x}_{\mathrm{NM}})^T M(x-\hat{x}_{\mathrm{NM}})
+ \beta h^2 \Psi_h(x)
- \beta h^2 x^T f_d.
$$

#### 1.4.1 为什么 $\gamma$ 不在位置势能里

$\gamma$ 出现在速度更新：

$$
v^{t+1}=v^t + h\big((1-\gamma)a^t + \gamma a^{t+1}\big).
$$

而位置优化只需要通过

$$
x^{t+1}-\hat{x}_{\mathrm{NM},0}=\beta h^2 a^{t+1}
$$

把未知加速度写成未知位置的函数。因此：

- $\beta$ 决定位置方程的尺度，进入增量势能
- $\gamma$ 决定速度如何由旧/新加速度混合更新，主要影响数值耗散和动量历史

这是第 5 讲里最容易混淆、但也是最值得记住的一点。

### 1.5 稳定性、精度与数值耗散

Backward Euler 的特征是：

1. 一阶精度
2. 对线性系统无条件稳定
3. 数值耗散明显，尤其会衰减高频模式

Newmark 的特征更灵活：

1. $\beta,\gamma$ 控制稳定性与耗散
2. 经典平均加速度格式 $\beta=\frac{1}{4},\gamma=\frac{1}{2}$ 对线性系统无条件稳定，并具有较好的精度
3. 当 $\gamma>\frac{1}{2}$ 时，常会带来额外算法阻尼

因此从仿真的角度看：

- BE 更“稳重”，但更黏、更耗散
- NM 更“灵活”，更能保留动态细节，但参数理解门槛更高

### 1.6 增量势能的物理直觉

把时间步写成势能最小化，并不是纯代数技巧，它有很强的物理解释：

$$
\frac{1}{2}(x-\hat{x})^T M(x-\hat{x})
$$

表示“不要离无受力自由飞行预测太远”，而且这种“远近”是按质量加权的。

$$
\Psi_h(x)
$$

表示“不要把材料拉到高弹性能状态”。

$$
-x^T f_{\mathrm{ext}}
$$

表示“外力会把势能地形向受力方向倾斜”。

于是，一个时间步并不是“先算力，再算位移”的流水账，而是在所有可能的下一时刻构形里，选一个综合代价最低的状态。

这就是“物理仿真 = 每步求解一个最小化问题”的真正含义。

### 1.7 admissible set：为什么 Eq. 2 约束的是轨迹

论文 Eq. 2 写的是

$$
\boxed{
x^{t+1} = \arg\min_x E(x, x^t, v^t),\quad x^\tau \in A
}
$$

其中 $A$ 是 admissible set，$x^\tau$ 是整段时间步上的线性轨迹。

这句话有三个层次：

1. 约束对象不是“单个点 $x^{t+1}$”，而是整条轨迹 $x^\tau$
2. admissible 不是单纯的“距离非负”，而是“可以由无交轨迹极限逼近”
3. 对体网格而言，还必须同时保证不穿透与不反转

如果只要求终点合法而忽略中间轨迹，就可能出现：

- 终点无穿透，但中途穿过障碍
- 终点体积为正，但中途发生单元翻转

这也是为什么 IPC 需要 barrier 和 CCD，而不仅仅是一个末端投影。

### 1.8 从 constrained IP 到 barrier-augmented IP

直接处理 Eq. 2 的轨迹约束很难，因此 IPC 采用障碍方法，把约束优化改写成无约束优化：

$$
\boxed{
B_t(x)=E(x, x^t, v^t) + \kappa \sum_{k\in\mathcal{C}} b(d_k(x))
}
$$

这里：

- $E(x)$ 负责惯性、弹性和外力
- $d_k(x)$ 是表面原语对之间的距离
- $b(\cdot)$ 是接近碰撞时快速增大的屏障
- $\kappa$ 控制屏障刚度

从这一刻起，时间积分和接触处理就真正耦合在一个总目标函数里了。第 6 讲会专门展开 $d_k(x)$ 与 admissibility 的几何含义。

---

## 二、代码架构与公式对应

如果说上一讲的 `Mesh` 和 `Energy` 负责空间离散，那么这一讲的 `Optimizer` 负责时间离散。可以把它看成下面这条链：

```text
Config(timeIntegration, beta, gamma, dt)
    -> Optimizer state (V_prev, velocity, acceleration, xTilta)
    -> computeXTilta() 生成预测位置
    -> computeEnergyVal()/computeGradient()/computePrecondMtr()
         = 惯性项 + 时间积分加权的弹性能 + 外力项
         + (solveIP 时) barrier / friction
    -> Newton / line search 求 x^{t+1}
    -> 用 beta/gamma 更新 acceleration 和 velocity
```

### 2.1 配置与状态变量：`Config` 决定积分器，`Optimizer` 持有时间状态

时间积分类型和参数在 `Config` 里定义：

```cpp
// src/Config.hpp
29  enum TimeIntegrationType {
30      TIT_BE,
31      TIT_NM
32  };
95  TimeIntegrationType timeIntegrationType = TIT_BE;
96  double beta = 0.25, gamma = 0.5;
```

字符串解析在 `Config.cpp` 中：

```cpp
// src/Config.cpp
26  const std::vector<std::string> Config::timeIntegrationTypeStrs = {
27      "BE", "NM"
28  };
112 else if (token == "timeIntegration") {
113     std::string type;
114     ss >> type;
115     if (type == "NM") {
116         ss >> beta >> gamma;
117     }
118     timeIntegrationType = getTimeIntegrationTypeByStr(type);
```

而 `Optimizer` 保存真正参与时间推进的动态量：

```cpp
// src/TimeStepper/Optimizer.hpp
108  Eigen::VectorXd velocity;
109  Eigen::MatrixXd xTilta, dx_Elastic, acceleration;
110  double dt, dtSq;
117  double beta_NM;  // 对应 §1.4 的 beta
118  double gamma_NM; // 对应 §1.4.1 的 gamma
```

这里有一个代码命名细节：`xTilta` 显然是历史拼写，实际应理解成“预测位置” $\hat{x}$。读代码时要自动把它翻译成“x-hat”。

### 2.2 `computeXTilta()`：BE 与 NM 的预测位置

预测位置的核心实现在 `computeXTilta()`：

```cpp
// src/TimeStepper/Optimizer.cpp
1236 void Optimizer<dim>::computeXTilta(void)
1238     xTilta.conservativeResize(result.V.rows(), dim);
1239     switch (animConfig.timeIntegrationType) {
1240     case TIT_BE:
1247         if (result.isDBCVertex(vI)) {
1248             xTilta.row(vI) = result.V_prev.row(vI);
1249         }
1250         else {
1251             xTilta.row(vI) =
1252                 result.V_prev.row(vI)
1253                 + (velocity.segment<dim>(vI * dim) * dt + gravityDtSq).transpose();
1254             // 对应 §1.3: xHat_BE = x^t + h v^t + h^2 M^{-1} f_ext
1255         }

1259     case TIT_NM:
1266         if (result.isDBCVertex(vI)) {
1267             xTilta.row(vI) = result.V_prev.row(vI);
1268         }
1269         else {
1270             xTilta.row(vI) =
1271                 result.V_prev.row(vI)
1272                 + (velocity.segment<dim>(vI * dim) * dt
1273                 + beta_NM * gravityDtSq
1274                 + (0.5 - beta_NM)
1275                   * (dtSq * acceleration.row(vI).transpose())).transpose();
1276             // 对应 §1.4: xHat_NM = x^t + h v^t + beta h^2 M^{-1} f_ext
1277             //                + (1/2 - beta) h^2 a^t
1278         }
```

这段代码有四个关键信息：

1. **BE 分支**：预测位置就是上一帧位置加上速度和重力的自由飞行结果。
2. **NM 分支**：多出 $(1/2-\beta)h^2 a^t$ 这一项，正对应 §0.3 和 §1.4 的推导。
3. **Dirichlet 顶点**：直接把预测位置设为上一帧位置，说明被固定的点不参与自由飞行。
4. **重力的处理方式**：这里把重力作为加速度直接吸收到 `xTilta` 中，这正是“把保守外力吸收到 $\hat{x}$ 里”的代码版本。

### 2.3 一步时间步的总能量：`computeEnergyVal()`

时间步目标函数在 `computeEnergyVal()` 中组装：

```cpp
// src/TimeStepper/Optimizer.cpp
3203 switch (animConfig.timeIntegrationType) {
3204 case TIT_BE: {
3205     energyTerms[0]->computeEnergyVal(...,
3206         dtSq * energyParams[0], energyVal_ET[0]);
3209     energyTerms[eI]->computeEnergyVal(...,
3210         dtSq * energyParams[eI], energyVal_ET[eI]);
3216 case TIT_NM: {
3217     energyTerms[0]->computeEnergyVal(...,
3218         dtSq * beta_NM * energyParams[0], energyVal_ET[0]);
3220     energyTerms[eI]->computeEnergyVal(...,
3221         dtSq * beta_NM * energyParams[eI], energyVal_ET[eI]);
3227 Eigen::VectorXd energyVals(data.V.rows());
3234 energyVals[vI] =
3235     (data.V.row(vI) - xTilta.row(vI)).squaredNorm()
3236     * data.massMatrix.coeff(vI, vI) / 2.0;
3239 energyVal += energyVals.sum();
3246 energyVal -= dtSq * data.massMatrix.coeff(vI, vI)
3247     * data.V.row(vI).dot(NBC.force.transpose());
3353 energyVal += kappa * bVals.sum();
```

逐项翻译成数学：

- 第 3205–3210 行：BE 时弹性能系数是 $h^2$
- 第 3217–3221 行：NM 时弹性能系数是 $\beta h^2$
- 第 3234 行：惯性二次型 $\frac{1}{2}\|x-\hat{x}\|_M^2$
- 第 3246 行：显式保留的线性外力项
- 第 3353 行：若 `solveIP == true`，再加上 barrier energy

这段代码直接把 §1.3、§1.4、§1.8 连接起来了。

#### 2.3.1 一个容易混淆但必须看懂的细节

这里你会看到一种“混合记账”：

1. 重力已经被吸收到 `xTilta`
2. 一些 Neumann 边界力仍然以 $-x^T f$ 形式显式保留

这里最容易让人困惑的问题就是：**外力到底应该放进 $\hat{x}$，还是应该单独保留成线性项？**

答案是：**两种都可以，但前提是这个外力在当前时间步里被当作已知、且不依赖未知位置 $x$。**

因为如果某个外力 $f$ 与 $x$ 无关，那么

$$
\frac{1}{2}(x-\hat{x})^T M(x-\hat{x}) - \alpha h^2 x^T f
$$

总可以通过重新定义预测位置改写成“新的二次型 + 与 $x$ 无关的常数”。也就是说：

- 你可以把它吸收到 $\hat{x}$ 里
- 也可以把它显式写成 $-x^T f$

在优化上，这两种写法给出的梯度是等价的，只差一个与 $x$ 无关的常数项。

这个仓库采取的是一种工程上很常见的混合策略：

- **重力**：直接吸收到 `xTilta` 中  
  因为它像一个全局、恒定、方向固定的体力，加到预测位置里最自然

- **Neumann 边界力**：显式保留成线性项  
  因为它通常只施加在一部分顶点上，写成 $-x^T f$ 更直接，也更容易按边界条件开关

所以你看到的并不是“前后矛盾”，而是：

> 对于已知外力，数学上既可以吸收到 $\hat{x}$，也可以单独留成线性项；代码按外力类型选了最方便实现的写法。

如果一定要问“哪一种是这份代码里的主 case”，答案是：

- **重力 case**：放进 `xTilta`
- **Neumann / 施加边界载荷 case**：保留为显式线性项

这说明仓库实现并没有拘泥于论文单一写法，而是根据力的来源选择更方便的放置位置。只要梯度一致、常数项被正确忽略，这两种放法在优化上就是等价的。

### 2.4 梯度与 Hessian：时间积分如何进入 Newton 系统

梯度实现：

```cpp
// src/TimeStepper/Optimizer.cpp
3414 switch (animConfig.timeIntegrationType) {
3415 case TIT_BE: {
3416     energyTerms[0]->computeGradient(..., dtSq * energyParams[0], ...);
3420     energyTerms[eI]->computeGradient(..., dtSq * energyParams[eI], ...);
3427 case TIT_NM: {
3428     energyTerms[0]->computeGradient(..., dtSq * beta_NM * energyParams[0], ...);
3431     energyTerms[eI]->computeGradient(..., dtSq * beta_NM * energyParams[eI], ...);
3445     gradient.segment<dim>(vI * dim) +=
3446         data.massMatrix.coeff(vI, vI)
3447         * (data.V.row(vI) - xTilta.row(vI)).transpose();
3457     gradient.segment<dim>(vI * dim) -=
3458         dtSq * data.massMatrix.coeff(vI, vI) * NBC.force;
```

这就是

$$
\nabla_x E(x)=M(x-\hat{x}) + \alpha h^2 \nabla_x \Psi_h(x) - \alpha h^2 f_{\mathrm{ext}},
$$

其中：

- BE 时 $\alpha = 1$
- NM 时 $\alpha = \beta$

Hessian / 预条件矩阵实现：

```cpp
// src/TimeStepper/Optimizer.cpp
3617 switch (animConfig.timeIntegrationType) {
3618 case TIT_BE: {
3620     energyTerms[eI]->computeHessian(...,
3621         energyParams[eI] * dtSq, ...);
3627 case TIT_NM: {
3628     energyTerms[eI]->computeHessian(...,
3629         energyParams[eI] * dtSq * beta_NM, ...);
3643 if (!data.isProjectDBCVertex(vI, projectDBC)) {
3644     double massI = data.massMatrix.coeff(vI, vI);
3647     p_linSysSolver->addCoeff(ind0, ind0, massI);
3648     p_linSysSolver->addCoeff(ind1, ind1, massI);
3650     p_linSysSolver->addCoeff(ind2, ind2, massI);
```

这意味着总 Hessian 的结构是

$$
\boxed{
\nabla_x^2 E(x)
= M + \alpha h^2 \nabla_x^2 \Psi_h(x) + \text{(可能的 barrier / damping 项)}
}
$$

因此从 Newton 角度看，时间积分只做了两件事：

1. 给弹性能 Hessian 加上时间积分系数
2. 在对角线上加入质量项 $M$

这也解释了为什么隐式步会比上一讲的纯静态弹性能优化更稳定：质量项让系统更像一个强凸的二次势阱。

### 2.5 barrier-augmented IP：代码里怎样体现 Eq. 2 与 Section 4.1

只要 `solveIP` 为真，`computeEnergyVal()` 就会在基本增量势能上叠加障碍项：

```cpp
// src/TimeStepper/Optimizer.cpp
3252 if (solveIP) {
3256     collisionObjects[coI]->evaluateConstraints(data, activeSet[coI], constraintVals);
3258     for (int cI = startCI; cI < constraintVals.size(); ++cI) {
3259         if (constraintVals[cI] <= 0.0) {
3260             spdlog::error("constraintVal = {:g} when evaluating constraints", constraintVals[cI]);
3263         else {
3264             compute_b(constraintVals[cI], dHat, bVals[cI]);
3265         }
3353     energyVal += kappa * bVals.sum();
```

这段代码对应的是

$$
B_t(x)=E(x)+\kappa\sum_{k\in\mathcal{C}} b(d_k(x)).
$$

要点有三个：

1. 代码里没有直接存一个集合 $A$，而是存约束值 `constraintVals`
2. 一旦某个约束值非正，系统就认为当前构形已经越界
3. `compute_b()` 把距离约束变成 barrier energy，从而把 constrained IP 变成 unconstrained optimization

这里的 `constraintVals` 不是 DBC，也不是一个“真/假标签”，而是一组**具体的几何约束数值**。更接近数学记号地说，可以把它理解成

$$
\texttt{constraintVals}[k]\approx d_k(x),
$$

其中 $d_k(x)$ 是第 $k$ 个活跃接触原语对的安全距离函数或 barrier 输入值。

这些约束值通常来自：

- 点-三角形距离
- 边-边距离
- 物体与障碍物的接触距离
- 自碰撞中的点-三角形 / 边-边距离

所以它和 DBC 的区别很明确：

- `DBC`：固定某些节点自由度，不让它们移动
- `constraintVals`：检查当前几何构形是否还处在“无穿透的可行域”里

一个最小例子是点-三角形接触。假设某个点在三角形上方，沿法向的安全间隔是

$$
d(x)=0.01.
$$

那么代码里就可以把它记成

$$
\texttt{constraintVals}[0]=0.01>0.
$$

这表示：这个接触对仍然安全，barrier 项可以正常计算。

如果点刚好压到三角形上，可能有

$$
d(x)=0,
$$

这时就已经到了 barrier 的边界；如果点继续穿过去一点，比如

$$
d(x)=-0.002,
$$

那么

$$
\texttt{constraintVals}[0]=-0.002<0,
$$

代码就会触发

```cpp
if (constraintVals[cI] <= 0.0) {
```

并报错退出。原因不是“某个边界条件坏了”，而是：

- 当前几何构形已经进入了 barrier 不允许的区域
- 对应的距离约束不再为正
- 此时 `b(d)` 已经离开了它的合法定义域

所以最直观地理解：

> `constraintVals` 存的就是“每个活跃接触对距离穿透边界还有多远”。

距离越大，barrier 越弱；距离越接近 0，barrier 越强；一旦不再为正，就说明当前状态已经不 admissible。

这正是论文从 Eq. 2 走到 Section 4.1 的工程实现。

### 2.6 为什么 $\gamma$ 只在后处理里出现

求解器接受一个时间步之后，BE 和 NM 会分别更新速度与加速度：

```cpp
// src/TimeStepper/Optimizer.cpp
572 switch (animConfig.timeIntegrationType) {
573 case TIT_BE: {
574     dx_Elastic = result.V - xTilta;
576     velocity = (result.V - result.V_prev) / dt;
577     acceleration = (velocity - velocity_prev) / dt;
579     computeXTilta();
582 case TIT_NM:
583     dx_Elastic = result.V - xTilta;
584     velocity = velocity + dt * (1 - gamma_NM) * acceleration;
585     acceleration = (result.V - xTilta) / (dtSq * beta_NM);
586     acceleration.rowwise() += gravity.transpose();
587     velocity += dt * gamma_NM * acceleration;
589     computeXTilta();
```

这段代码把 §1.4.1 的结论写得非常直白：

- `beta_NM` 出现在第 585 行，因为它控制 $x^{t+1}$ 与 $a^{t+1}$ 的关系
- `gamma_NM` 出现在第 584、587 行，因为它控制速度如何混合旧/新加速度

换句话说，**位置求解靠 $\beta$，速度回写靠 $\gamma$**。这是理解 Newmark 代码的最短路径。

### 2.7 输入文件与实验：BE 默认，NM 显式声明

仓库里的高级示例正好给了一个最小对比：

```txt
// input/tutorialExamples/advanced/2cubesFall_BE.txt
1  shapes input 2
5  ground 0 0
7  stiffness 1e6 0.4
9  time 5 0.005

// input/tutorialExamples/advanced/2cubesFall_NM.txt
1   shapes input 2
5   ground 0 0
7   stiffness 1e6 0.4
9   time 5 0.005
11  timeIntegration NM
12  dampingRatio 0.1
```

这里可以直接看出：

1. BE 文件没有写 `timeIntegration`，因为 `Config` 默认就是 `TIT_BE`
2. NM 文件显式切换到 `NM`
3. 这个示例没有额外给出 `beta gamma`，因此会沿用默认值 $\beta=0.25,\gamma=0.5$
4. NM 示例额外引入 `dampingRatio 0.1`，用于观察较少数值耗散时的动力学表现

做实验时，你最值得观察的是：

- 两个立方体落地后的回弹是否更“硬”
- 高频振动被抹平的速度
- 同样时间步下，哪一种积分更保留细节

### 2.8 有限差分验证：这次要检查的是“整个时间步目标”

本讲的有限差分检查不是只测弹性能，而是测**时间步总目标**。`Optimizer` 已经提供了现成入口：

```cpp
// src/TimeStepper/Optimizer.cpp
3786 computeConstraintSets(result);
3787 computeEnergyVal(result, true, energyVal0);
3789 const double h = 1.0e-6 * igl::avg_edge_length(result.V, result.F);
3798 computeConstraintSets(perturbed);
3799 computeEnergyVal(perturbed, true, energyVal_perturbed);
3812 computeConstraintSets(result);
3813 computeGradient(result, true, gradient_symbolic);
```

Hessian 检查则更微妙：

```cpp
// src/TimeStepper/Optimizer.cpp
3835 computeConstraintSets(result);
3836 computeGradient(result, true, gradient0);
3855 // computeConstraintSets(perturbed); // the transition is only C1 continuous
3856 computeGradient(perturbed, true, gradient_perturbed);
3875 computeConstraintSets(result);
3876 computePrecondMtr(result, true, linSysSolver);
3879 Eigen::SparseMatrix<double> difMtrPK = hessian_symbolicPK - hessian_finiteDiff;
```

这里有一个非常关键的工程注释：

```cpp
// the transition is only C1 continuous
```

意思是：当 active set / barrier set 发生切换时，总目标函数在一些位置附近并不是全局光滑到 $C^2$。所以：

- 梯度有限差分通常可靠
- Hessian 有限差分在接触切换附近会更敏感
- 做这类验证时，最好选择远离碰撞切换的状态

这比上一讲的纯弹性能 Hessian 检查更接近真实求解器处境。

---

## 三、论文精读

本讲要读懂的不是“论文又发明了一种时间积分器”，而是：它把**时间离散后的动力学问题**直接写成了带 admissibility 约束的最优化问题。

### 3.1 admissible trajectories 与 admissible set $A$

#### 中文转述

论文首先把接触动力学写在一组 admissible trajectories 上。作者把所有时刻都严格无交的轨迹记作 $A_I$。由于严格不等式定义的是开集，优化问题不一定在这个集合里有解，因此论文进一步把 $A$ 定义为 $A_I$ 的闭包：也就是说，一条轨迹只要本身无交，或者可以被任意接近的无交轨迹逼近，就被认为是 admissible。

作者特别强调：这个闭包定义并不等价于简单地把距离约束从 $d(p,q)>0$ 改成 $d(p,q)\ge 0$。后者对 unsigned distance 来说几乎总是成立，会把所有轨迹都误判为 admissible。真正重要的是“是否能被无交轨迹逼近”，而不是某个瞬时距离表达式是否非负。

接着论文把 admissibility 具体化到表面原语对：只要对所有非相邻 point-triangle 与 edge-edge 对，沿整个轨迹都有正距离，就可以保证无交。

#### 阅读笔记

1. 这里的 $A$ 是**轨迹集合**，不是单帧构形集合。
2. 这一定义解释了为什么 Eq. 2 约束的是 $x^\tau$，而不是只约束 $x^{t+1}$。
3. 论文把复杂的几何 admissibility 转换成表面原语距离约束，这正是后面 IPC barrier 的基础。
4. 这部分和第 6 讲会直接连上：第 6 讲会回答“这些距离 $d_k(x)$ 到底怎样定义得足够平滑又足够准确？”

### 3.2 Time discretization：Eq. 1 和 Eq. 2

#### 中文转述

论文接着指出：时间离散后，可以直接构造离散能量，其驻点给出一个无约束时间步方法的更新。给定时刻 $t$ 的节点位置 $x^t$ 和速度 $v^t$，新的位置 $x^{t+1}$ 可以写成对增量势能 $E(x, x^t, v^t)$ 的最小化。对 implicit Euler，这个增量势能正是

$$
E(x, x^t, v^t)
= \frac{1}{2}(x-\hat{x})^T M(x-\hat{x})
- h^2 x^T f_d
+ h^2 \Psi(x).
$$

其中 $\hat{x}=x^t + h v^t + h^2 M^{-1} f_e$。在加上接触约束后，时间步问题变成

$$
x^{t+1} = \arg\min_x E(x, x^t, v^t),
\qquad x^\tau \in A.
$$

也就是说，求一个下一时刻位置，其线性轨迹在 admissible set 中，同时使增量势能最小。

#### 阅读笔记

1. 论文中的 $\Psi(x)$ 已经是空间离散后的总弹性能，不再是连续体积分形式。
2. 论文把保守外力吸收到 $\hat{x}$，而把耗散项显式保留；这正是 §1.3.1 讲过的“记账方式差异”。
3. 这里已经提前说明：implicit Newmark 也能放进同一个 IP 框架。代码正是通过把弹性能项乘上 $\beta h^2$ 来实现这一点。
4. 如果你把 Eq. 1 看成“预测位置附近的质量加权二次惩罚 + 弹性能”，它的物理图像会非常清晰。

### 3.3 Section 4.1 前半段：Barrier-augmented incremental potential

#### 中文转述

为了强制所有接触对 $k\in\mathcal{C}$ 的距离约束 $d_k(x)>0$，论文构造了一个连续的 barrier energy $b(d_k(x))$。这个屏障只在原语接近碰撞时才产生显著排斥，在距离足够大时完全为零。于是时间步势能 $E(x)$ 被增强为

$$
B_t(x)=E(x, x^t, v^t)+\kappa\sum_{k\in\mathcal{C}} b(d_k(x)).
$$

其中 $\kappa>0$ 是自适应的条件数控制参数。最小化这个 barrier-augmented IP，就能把带接触约束的动力学问题转化为一个无约束优化问题。

#### 阅读笔记

1. Eq. 2 里的 admissible set 并没有在代码里显式存成一个集合，而是被 barrier + CCD + active set 机制替代。
2. 这一段是第 5 讲和第 6 讲的分界线：第 5 讲负责解释为什么有一个 IP；第 6 讲负责解释 barrier 用的距离函数 $d_k(x)$。
3. `Optimizer::computeEnergyVal()` 中 `solveIP` 分支正是在实现这个增强后的总势能。

### 3.4 结构化提取补充：Eq. (1) 与 Eq. (2) 的 paper 记号

根据 `paper.extract/document.md`，Section 2 的两条核心式子可以更接近论文记号地写成：

$$
E(x,x^t,v^t)
=
\frac{1}{2}(x-\hat{x})^T M (x-\hat{x})
- h^2 x^T f_d
+ h^2 \Psi(x),
\qquad
\hat{x}=x^t+h v^t+h^2 M^{-1}f_e,
$$

以及

$$
x^{t+1}
=
\arg\min_x E(x,x^t,v^t),
\qquad
x^\tau\in A.
$$

这里最值得补的一句是：论文把 contact time step 先写成“约束下的 IP 最小化”，然后才在 Section 4.1 改写成 barrier 版本。也就是说，IPC 的出发点并不是“凭空发明一个新能量”，而是先承认真实问题就是

$$
\min E
\quad \text{subject to admissible trajectories},
$$

再设计一个数值上可解的替身去逼近它。

---

## 四、课后练习

1. **概念题**：解释为什么 $\gamma$ 不直接出现在位置增量势能中，却会影响 Newmark 的数值耗散和速度更新。

2. **推导题**：从
   $$
   v^{t+1}=v^t + h M^{-1}(f_{\mathrm{int}}(x^{t+1}) + f_{\mathrm{ext}}^{t+1}),
   \qquad
   x^{t+1}=x^t + h v^{t+1}
   $$
   推导 Backward Euler 的增量势能 $E_{\mathrm{BE}}(x)$。

3. **推导题**：从 Newmark 公式出发，证明
   $$
   x^{t+1} - \hat{x}_{\mathrm{NM},0} = \beta h^2 a^{t+1},
   $$
   并写出对应的 $E_{\mathrm{NM}}(x)$。

4. **代码阅读题**：依次追踪 `Config -> Optimizer::computeXTilta() -> computeEnergyVal() -> computePrecondMtr()`，说明 `beta_NM`、`gamma_NM`、`xTilta`、质量矩阵这四个对象分别在哪里首次出现、在哪里被消费。

5. **实验题**：运行 `input/tutorialExamples/advanced/2cubesFall_BE.txt` 和 `input/tutorialExamples/advanced/2cubesFall_NM.txt`，比较：
   - 两个立方体落地后的振动衰减速度
   - 速度峰值或反弹高度
   - 加入 `dampingRatio 0.1` 后的额外耗散

   可直接使用下面的命令：

   ```bash
   # 首次运行前先编译
   ./build_local.sh

   # 离线运行 Backward Euler 示例
   ./build/IPC_bin 100 input/tutorialExamples/advanced/2cubesFall_BE.txt

   # 离线运行 Newmark 示例
   ./build/IPC_bin 100 input/tutorialExamples/advanced/2cubesFall_NM.txt
   ```

   如果你想打开 viewer 而不是离线跑，把 `100` 改成 `10` 即可：

   ```bash
   ./build/IPC_bin 10 input/tutorialExamples/advanced/2cubesFall_BE.txt
   ./build/IPC_bin 10 input/tutorialExamples/advanced/2cubesFall_NM.txt
   ```

---

## 五、术语表

| 英文 | 中文 | 首次出现 |
|------|------|----------|
| Backward Euler | 反向欧拉 / 后向欧拉 | §1.3 |
| Newmark method | Newmark 方法 | §0.3 |
| predictor position | 预测位置 | §0.1 |
| incremental potential | 增量势能 | §1.3 |
| admissible set | 可接受集合 / 合法轨迹集合 | §0.2 |
| admissible trajectory | 合法轨迹 | §1.7 |
| mass-weighted norm | 质量加权范数 | §1.6 |
| numerical dissipation | 数值耗散 | §1.5 |
| unconditional stability | 无条件稳定 | §1.5 |
| average acceleration scheme | 平均加速度格式 | §1.5 |
| barrier-augmented incremental potential | 障碍增强增量势能 | §1.8 |
| continuous collision detection | 连续碰撞检测 | §0.2 |

---

## 六、下节预告

这一讲我们已经把时间步写成了一个最小化问题，也知道了为什么约束对象其实是整条线性轨迹 $x^\tau$。下一讲会继续回答一个更尖锐的问题：**既然 admissible set 如此几何化，IPC 到底用什么距离函数 $d_k(x)$ 来既表达“不穿透”，又让 Newton 法还能工作？**

到那时，增量势能不再只是“惯性 + 弹性”的问题，而会真正进入无符号距离、表面原语对和轨迹精度的几何世界。
