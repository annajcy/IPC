# Lecture 8：光滑截断障碍函数——Eq. 6 的逐项推导

> **所属部分**：第二部分 · IPC 核心算法深度剖析
> **关键文件**：`src/Utils/BarrierFunctions.hpp`, `src/TimeStepper/Optimizer.cpp`
> **论文对应**：Section 4.2 (Smoothly clamped barriers)，Equation 6，Figure 3
> **目标**：理解 IPC 为什么不满足于“raw log barrier + 硬截断”，而要专门设计一个 $C^2$ 的光滑截断 barrier；同时看懂 Eq. (6) 的一阶导、二阶导、渐近行为、连续性证明，以及它在代码里的准确实现。

---

## 零、数学前置

第 7 讲已经回答了“为什么需要 barrier”。第 8 讲要回答的是一个更细、但也更关键的问题：

> 如果目标只是“距离趋于零时发散”，那直接用 $-\log(d)$ 不就够了吗？为什么 IPC 还要特地构造
> $$
> -(d-\hat{d})^2 \log(d/\hat{d})
> $$
> 这种看起来更复杂的形式？

这背后真正的难点不在“发散”，而在“拼接”：

- barrier 要在 $d \to 0^+$ 时发散
- barrier 要在 $d \ge \hat{d}$ 时严格为零
- barrier 还要在拼接点 $d=\hat{d}$ 足够光滑

所以这一节先把后面推导中必需的三个工具讲清楚：

1. 什么叫 $C^0/C^1/C^2$ 连续
2. 为什么乘上 $(d-\hat{d})$ 或 $(d-\hat{d})^2$ 会提高拼接光滑性
3. 如何判断一个函数在 $d\to 0^+$ 时的主导发散行为

### 0.1 分段函数在拼接点上的光滑性

第 8 讲里的 barrier 本质上是一个分段函数：

$$
b(d,\hat{d})
=
\begin{cases}
b_-(d,\hat{d}), & 0 < d < \hat{d}, \\
0, & d \ge \hat{d}.
\end{cases}
$$

真正的技术问题是：在拼接点

$$
d=\hat{d}
$$

处，它到底有多光滑。

#### 0.1.1 什么叫 $C^0$

$C^0$ 连续只要求函数值连续，也就是左右极限和函数值一致：

$$
\lim_{d\to \hat{d}^-} b_-(d,\hat{d}) = 0.
$$

因为右侧分支本来就是 $0$，所以只要左侧极限也走到 $0$，函数值就接上了。

#### 0.1.2 什么叫 $C^1$

$C^1$ 比 $C^0$ 更强，除了函数值连续，还要求一阶导数连续。

由于右侧分支恒为零，它的一阶导数也是零，因此 $C^1$ 的条件等价于

$$
\lim_{d\to \hat{d}^-} b_-'(d,\hat{d}) = 0.
$$

这句话的直觉很重要：

> 如果你想把一个“内部公式”光滑地拼到“外面全零”的分支上，那么在拼接点，内部公式的一阶导必须也自己降到零。

#### 0.1.3 什么叫 $C^2$

同理，$C^2$ 要求二阶导数也连续。

因为外侧仍然是常数零，所以右侧二阶导也是零，于是条件变成

$$
\lim_{d\to \hat{d}^-} b_-''(d,\hat{d}) = 0.
$$

因此，第 8 讲其实可以压缩成一句话：

> 设计一个内部 barrier 公式，使得它在拼接点不仅函数值为零，而且一阶导和二阶导也一起为零。

这就是为什么 Eq. (6) 会带有 $(d-\hat{d})^2$ 这个因子。

### 0.2 一个最小类比：为什么多乘一个幂次会多消掉一阶导

先看三个简单分段函数：

$$
f_0(t)=
\begin{cases}
-t, & t<0, \\
0, & t\ge 0,
\end{cases}
$$

$$
f_1(t)=
\begin{cases}
t^2, & t<0, \\
0, & t\ge 0,
\end{cases}
$$

$$
f_2(t)=
\begin{cases}
-t^3, & t<0, \\
0, & t\ge 0.
\end{cases}
$$

把拼接点放在 $t=0$ 来看：

1. $f_0$ 在 $t=0$ 处函数值连续，但左导数是 $-1$，右导数是 $0$，所以它只有 $C^0$

2. $f_1$ 在 $t=0$ 处函数值连续，一阶导左右都为 $0$，但二阶导左侧是 $2$、右侧是 $0$，所以它是 $C^1$ 但不是 $C^2$

3. $f_2$ 在 $t=0$ 处函数值、一阶导、二阶导都能接上，所以它是 $C^2$

这给了我们一个非常有用的直觉：

> 当你把某个分段函数乘上一个高阶零点时，它在拼接点能自动消掉更多阶的导数不匹配。

在 barrier 设计里，那个高阶零点正是

$$
d-\hat{d}.
$$

### 0.3 对数项的导数为什么这么简单

第 8 讲所有推导都绕不开

$$
\log(d/\hat{d}).
$$

这里最容易卡住的点不是计算，而是把它看得太复杂。因为 $\hat{d}$ 对当前求导变量 $d$ 来说是常数，所以

$$
\log(d/\hat{d})=\log d-\log \hat{d}.
$$

于是立刻得到

$$
\boxed{
\frac{d}{dd}\log(d/\hat{d})=\frac{1}{d}.
}
$$

这条式子是后面所有一阶导、二阶导推导的核心。

### 0.4 怎样描述 $d\to 0^+$ 时的主导行为

第 8 讲不只关心拼接点 $d=\hat{d}$，还关心另一端：

$$
d\to 0^+.
$$

因为 barrier 必须在这里发散，才能防穿透。

判断一个函数在某个极限下“主要像谁”，最常见的方法是比较主导项。例如如果

$$
\lim_{d\to 0^+}\frac{f(d)}{g(d)}=1,
$$

我们就说

$$
f(d)\sim g(d),\qquad d\to 0^+.
$$

这表示两者在这个极限下有相同的主导量级。

后面我们会看到，IPC 的 $C^2$ barrier 虽然多乘了一个 $(d-\hat{d})^2$，但在 $d\to 0^+$ 时它的主导发散仍然是对数型：

$$
b(d,\hat{d})\sim \hat{d}^2 \log(\hat{d}/d).
$$

严格证明只需要比较比值，后文 §1.8 会把这一步完整写出来。

这说明它仍然保留了“log barrier 的墙”，只是把靠近 $\hat{d}$ 的拼接做得更光滑。

### 0.5 公式速查表

本节最重要的四条公式是：

1. 若外侧分支恒为零，则 $C^1$ 拼接要求
   $$
   \lim_{d\to \hat{d}^-} b_-'(d,\hat{d})=0
   $$
   对应后文 §1.4, §1.6

2. 若外侧分支恒为零，则 $C^2$ 拼接要求
   $$
   \lim_{d\to \hat{d}^-} b_-''(d,\hat{d})=0
   $$
   对应后文 §1.5, §1.7

3. 对数导数
   $$
   \frac{d}{dd}\log(d/\hat{d})=\frac{1}{d}
   $$
   对应后文 §1.3, §1.5, §1.6

4. 主导行为比较
   $$
   f(d)\sim g(d)
   \iff
   \lim_{d\to 0^+}\frac{f(d)}{g(d)}=1
   $$
   对应后文 §1.8

---

## 一、理论讲解

这一讲只做一件事：

> 把论文中的 Eq. (6) 从“看起来像经验公式”变成“你能自己从设计要求一步步推出来的函数”。

### 1.1 本讲路线

这一节按下面六步展开：

1. 先从最原始的 log barrier 出发，说明它虽然会发散，但直接截断只得到 $C^0$
2. 再构造 $C^1$ 版本，解释为什么多乘一个 $(d-\hat{d})$ 就能让一阶导在拼接点消失
3. 然后继续推进到论文采用的 $C^2$ 版本，也就是 Eq. (6)
4. 逐步推导它的一阶导和二阶导，并验证在 $d=\hat{d}$ 处的光滑性
5. 分析它在 $d\to 0^+$ 时的渐近行为，确认它仍然保留 barrier 的“无限墙”特性
6. 最后解释为什么 IPC 选择 $C^2$ 而不是停在 $C^0$ 或 $C^1$

### 1.2 设计目标：IPC 真正想要的 barrier 长什么样

第 7 讲已经说过，IPC 需要的不是任意 barrier，而是一个同时满足下面三条性质的局部 barrier：

1. 当 $d\to 0^+$ 时，
   $$
   b(d,\hat{d})\to +\infty
   $$
   这样才能阻止距离走到零

2. 当
   $$
   d\ge \hat{d}
   $$
   时，
   $$
   b(d,\hat{d})=0
   $$
   这样 barrier 才具有局部支撑，远处 pair 完全不参与

3. 在拼接点
   $$
   d=\hat{d}
   $$
   附近，函数要足够光滑，这样 Newton 法看到的梯度和 Hessian 才不会突然跳变

因此我们真正要解决的不是“找一个会发散的函数”，而是：

> 找一个既能在零附近像 barrier，又能在 $\hat{d}$ 处平滑接到零分支上的函数。

### 1.3 从最原始的 log barrier 开始：为什么简单截断只得到 $C^0$

最自然的起点是标准 log barrier：

$$
\tilde{b}(d,\hat{d})=-\log(d/\hat{d}),
\qquad
0<d<\hat{d}.
$$

它有两个非常好的性质：

1. 当 $d\to 0^+$ 时，
   $$
   -\log(d/\hat{d})\to +\infty
   $$

2. 当 $d=\hat{d}$ 时，
   $$
   -\log(\hat{d}/\hat{d})=0
   $$

所以你很容易想到一个“最朴素的截断版”：

$$
b_{C0}(d,\hat{d})
=
\begin{cases}
-\log(d/\hat{d}), & 0<d<\hat{d},\\
0, & d\ge \hat{d}.
\end{cases}
$$

这在函数值上确实接上了，所以它是 $C^0$。但问题出在导数。

对内部公式求导：

$$
b_{C0}'(d,\hat{d})=-\frac{1}{d}.
$$

于是从左侧逼近拼接点时，

$$
\lim_{d\to \hat{d}^-} b_{C0}'(d,\hat{d})
=
-\frac{1}{\hat{d}}.
$$

而右侧分支恒为零，所以右导数是

$$
\lim_{d\to \hat{d}^+} b_{C0}'(d,\hat{d})=0.
$$

左右导数不一致，因此：

$$
\boxed{
b_{C0}\ \text{只有}\ C^0,\ \text{不是}\ C^1.
}
$$

这件事为什么严重？因为一旦梯度在拼接点跳变，Newton 法在 barrier 刚好开关的位置就会看到一个不光滑目标，这会明显破坏它对局部二次模型的信任。

### 1.4 再进一步：乘一个 $(d-\hat{d})$ 得到 $C^1$

既然 raw log barrier 的问题在于它在 $d=\hat{d}$ 处一阶导不为零，那最自然的修补思路就是：

> 强行给内部公式乘上一个在 $d=\hat{d}$ 处为零的因子，把一阶导也压下去。

于是考虑

$$
b_{C1}(d,\hat{d})
=
\begin{cases}
(d-\hat{d})\log(d/\hat{d}), & 0<d<\hat{d},\\
0, & d\ge \hat{d}.
\end{cases}
$$

先看它为什么仍然是 barrier：

- 对于 $0<d<\hat{d}$，有 $d-\hat{d}<0$
- 同时 $\log(d/\hat{d})<0$

所以它们乘起来是正的。也就是说，内部 barrier 仍然是一个正能量。

再求一阶导：

$$
\begin{aligned}
b_{C1}'(d,\hat{d})
&=
\frac{d}{dd}\Big[(d-\hat{d})\log(d/\hat{d})\Big] \\
&=
1\cdot \log(d/\hat{d})

+ (d-\hat{d})\cdot \frac{1}{d}.
\end{aligned}
$$

因此

$$
\boxed{
b_{C1}'(d,\hat{d})
=
\log(d/\hat{d})+\frac{d-\hat{d}}{d}.
}
$$

把 $d=\hat{d}$ 代进去，两项都变成零，于是

$$
\lim_{d\to \hat{d}^-} b_{C1}'(d,\hat{d})=0.
$$

这说明它已经能和右侧的零分支在一阶导上接起来了，所以它至少是 $C^1$。

但再求一次导数：

$$
\begin{aligned}
b_{C1}''(d,\hat{d})
&=
\frac{1}{d}+\frac{d-(d-\hat{d})}{d^2} \\
&=
\frac{1}{d}+\frac{\hat{d}}{d^2}.
\end{aligned}
$$

如果把同一结果整理成更紧凑的等价形式，就是

$$
\boxed{
b_{C1}''(d,\hat{d})
=
\frac{2}{d}-\frac{d-\hat{d}}{d^2}.
}
$$

这时在拼接点左侧极限为

$$
\lim_{d\to \hat{d}^-} b_{C1}''(d,\hat{d})
=
\frac{2}{\hat{d}},
$$

而右侧二阶导仍然是 $0$，所以它不是 $C^2$。

因此：

$$
\boxed{
b_{C1}\ \text{是}\ C^1\ \text{但不是}\ C^2.
}
$$

### 1.5 IPC 采用的 Eq. (6)：为什么要乘上 $(d-\hat{d})^2$

现在逻辑就很清楚了。

- raw log barrier 的截断版只有 $C^0$
- 乘一个 $(d-\hat{d})$ 可以把它提高到 $C^1$
- 如果还希望二阶导在拼接点也消失，那就必须再多一个零点

于是自然得到

$$
\boxed{
b(d,\hat{d})
=
\begin{cases}
-(d-\hat{d})^2\log(d/\hat{d}), & 0<d<\hat{d},\\
0, & d\ge \hat{d}.
\end{cases}
}
$$

这就是论文 Eq. (6)。

这里前面的负号不是装饰，而是为了让内部 barrier 保持正值。因为在

$$
0<d<\hat{d}
$$

时：

- $(d-\hat{d})^2>0$
- $\log(d/\hat{d})<0$

所以

$$
-(d-\hat{d})^2\log(d/\hat{d})>0.
$$

这意味着 barrier 仍然是一个正能量墙，而不是在接近接触时变成负值。

### 1.6 Eq. (6) 的一阶导：为什么 $b'(\hat{d})=0$

为了推导简洁，先记

$$
t=d-\hat{d}.
$$

那么内部 barrier 写成

$$
b(d,\hat{d})=-t^2\log(d/\hat{d}).
$$

现在对 $d$ 求导。由于 $t$ 对 $d$ 的导数是 $1$，乘积法则给出

$$
\begin{aligned}
b'(d,\hat{d})
&=
-\frac{d}{dd}\Big[t^2\log(d/\hat{d})\Big] \\
&=
-\Big(2t\log(d/\hat{d}) + t^2 \cdot \frac{1}{d}\Big).
\end{aligned}
$$

因此

$$
\boxed{
b'(d,\hat{d})
=
-2(d-\hat{d})\log(d/\hat{d})
-\frac{(d-\hat{d})^2}{d}.
}
$$

这就是后面真正要使用的一阶导公式。

#### 1.6.1 为什么它在内部始终为负

这一点非常重要，因为第 7 讲已经解释过：

> barrier 对应的接触力大小本质上和 $-b'(d)$ 成正比。

若 $0<d<\hat{d}$，则：

- $d-\hat{d}<0$
- $\log(d/\hat{d})<0$

所以第一项

$$
-2(d-\hat{d})\log(d/\hat{d})
$$

是负的。

第二项

$$
-\frac{(d-\hat{d})^2}{d}
$$

显然也是负的。

因此

$$
\boxed{
b'(d,\hat{d})<0,\qquad 0<d<\hat{d}.
}
$$

这说明 barrier 随距离增大而减小，完全符合“距离越小，排斥越强”的直觉。

#### 1.6.2 为什么 $b'(\hat{d})=0$

把 $d=\hat{d}$ 代入上式：

$$
d-\hat{d}=0,
\qquad
\log(\hat{d}/\hat{d})=0.
$$

于是两项都消失，因此

$$
\boxed{
\lim_{d\to \hat{d}^-} b'(d,\hat{d})=0.
}
$$

而右侧零分支的一阶导本来就是零，所以 barrier 在拼接点至少达到了 $C^1$。

### 1.7 Eq. (6) 的二阶导：为什么它真的是 $C^2$

从一阶导开始继续求导：

$$
b'(d,\hat{d})
=
-2(d-\hat{d})\log(d/\hat{d})
-\frac{(d-\hat{d})^2}{d}.
$$

先对第一项求导：

$$
\begin{aligned}
\frac{d}{dd}\Big[-2(d-\hat{d})\log(d/\hat{d})\Big]
&=
-2\log(d/\hat{d})
-2\frac{d-\hat{d}}{d}.
\end{aligned}
$$

再对第二项求导：

$$
\begin{aligned}
\frac{d}{dd}\Big[-\frac{(d-\hat{d})^2}{d}\Big]
&=
-\frac{2(d-\hat{d})d-(d-\hat{d})^2}{d^2} \\
&=
-\frac{2(d-\hat{d})}{d}
+\frac{(d-\hat{d})^2}{d^2}.
\end{aligned}
$$

把两部分相加，得到

$$
\boxed{
b''(d,\hat{d})
=
-2\log(d/\hat{d})
-\frac{4(d-\hat{d})}{d}
+\frac{(d-\hat{d})^2}{d^2}.
}
$$

这就是后面真正要使用的二阶导公式。

#### 1.7.1 为什么它在拼接点也变成零

仍然令 $d\to \hat{d}^-$。此时：

$$
\log(\hat{d}/\hat{d})=0,
\qquad
d-\hat{d}=0.
$$

因此三项全部消失，得到

$$
\boxed{
\lim_{d\to \hat{d}^-} b''(d,\hat{d})=0.
}
$$

右侧零分支的二阶导同样是零，所以

$$
\boxed{
b(d,\hat{d})\ \text{在}\ d=\hat{d}\ \text{处是}\ C^2.
}
$$

这就是 Eq. (6) 最关键的性质，也是它被第 9 讲的 Newton Hessian 直接消费的原因。

### 1.8 $d\to 0^+$ 时它仍然像一个 log barrier 吗

现在看另一端。

把 Eq. (6) 改写成

$$
b(d,\hat{d})=(d-\hat{d})^2 \log(\hat{d}/d).
$$

当 $d\to 0^+$ 时，

$$
(d-\hat{d})^2 \to \hat{d}^2,
$$

但如果想严格地写成

$$
b(d,\hat{d})\sim \hat{d}^2 \log(\hat{d}/d),
$$

最好还是直接按“渐近等价”的定义去验算比值：

$$
\frac{b(d,\hat{d})}{\hat{d}^2 \log(\hat{d}/d)}
=
\frac{(d-\hat{d})^2 \log(\hat{d}/d)}
{\hat{d}^2 \log(\hat{d}/d)}
=
\frac{(d-\hat{d})^2}{\hat{d}^2}
=
\left(1-\frac{d}{\hat{d}}\right)^2.
$$

当 $d\to 0^+$ 时，

$$
\left(1-\frac{d}{\hat{d}}\right)^2 \to 1.
$$

因此按照 §0.4 的定义，确实有

$$
\lim_{d\to 0^+}
\frac{b(d,\hat{d})}{\hat{d}^2 \log(\hat{d}/d)}
=1,
$$

所以 barrier 的主导行为就是

$$
\boxed{
b(d,\hat{d})\sim \hat{d}^2 \log(\hat{d}/d),
\qquad d\to 0^+.
}
$$

如果你更喜欢“主导项展开”的看法，也可以把平方项写开：

$$
(d-\hat{d})^2=\hat{d}^2-2\hat{d}d+d^2.
$$

于是

$$
b(d,\hat{d})
=
\hat{d}^2 \log(\hat{d}/d)
+
(-2\hat{d}d+d^2)\log(\hat{d}/d).
$$

后面那一坨只相当于 $d\log(1/d)$ 和 $d^2\log(1/d)$ 量级，而它们在
$d\to 0^+$ 时都趋于零，所以不会改变主导发散类型。

这说明两件事：

1. 它确实仍然发散到 $+\infty$
2. 它的主导发散仍然是对数型，而不是被那个平方因子“钝化掉”

这点很重要，因为 IPC 不是想把 barrier 的墙磨平，而只是想把它在

$$
d=\hat{d}
$$

那一端接得更光滑。

如果再往下看导数尺度，也能得到直觉：

$$
b'(d,\hat{d}) \sim -\frac{\hat{d}^2}{d},
\qquad
b''(d,\hat{d}) \sim \frac{\hat{d}^2}{d^2},
\qquad
d\to 0^+.
$$

这意味着越接近碰撞，barrier 的斜率和曲率会爆炸性增大，从而迅速形成强排斥。

### 1.9 为什么 IPC 停在 $C^2$，而不是继续往更高阶做

从数学上说，当然还可以继续构造更高阶连续的 clamped barrier。例如再乘更多个 $(d-\hat{d})$ 因子，就有机会让更高阶导在拼接点消失。

但 IPC 没有这样做，原因在于它要平衡三件事：

1. **足够光滑**
   Newton 法至少希望一阶导连续，而当你真正显式组装 Hessian 时，$C^2$ 会更舒服。

2. **不要离 raw barrier 太远**
   如果为了高阶连续性不断乘更多因子，那么 barrier 在激活区内部会被改得越来越“软”，对原始 log barrier 的近似也会变差。

3. **计算不要过重**
   更高阶连续通常意味着更复杂的导数表达式和更重的数值代价。

因此 Figure 3 想表达的不是“C2 是神奇常数”，而是：

> 在 barrier 逼近质量、Newton 友好性和计算开销之间，$C^2$ 是一个非常合理的折中点。

### 1.10 $\hat{d}$ 应该怎么取

$\hat{d}$ 作为几何精度阈值，会直接决定：

- 多远之外 barrier 完全不工作
- 多远之内原语对开始进入 culled constraint set

一个常见的尺度化选法，是把它设成包围盒对角线长度的一个小比例，典型量级是

$$
\boxed{
\hat{d}_{\text{phys}} \approx 10^{-3}\times \text{bbox diagonal}.
}
$$

这样选的直觉是：

1. 它会随问题整体尺寸缩放，不必为每个场景都用绝对米制长度手调
2. 它足够小，不会让远处 pair 提前产生不必要的 barrier
3. 它又不至于小到让 barrier 只在“几乎碰上了”的极窄区域里突然变得极端非线性

如果 $\hat{d}$ 取太大，contact band 会过宽，额外约束太多。

如果 $\hat{d}$ 取太小，active set 变少，但 barrier 会更尖、更难优化。

所以它不是“越小越好”的神秘精度参数，而是一个几何局部化和数值稳定性之间的折中尺度。

### 1.11 本讲结论

第 8 讲最终要记住的是下面五句话：

1. raw log barrier 本身没问题，问题出在把它拼接到“外侧全零”后只有 $C^0$
2. 乘一个 $(d-\hat{d})$，可以把拼接提高到 $C^1$
3. 乘一个 $(d-\hat{d})^2$，可以把拼接提高到 $C^2$
4. IPC 的 Eq. (6) 在 $d\to 0^+$ 时仍然保留对数发散，因此 barrier 的“无限墙”没有丢
5. IPC 选择 $C^2$ 是为了让 Hessian 在拼接点连续，从而更适合 Newton 型求解

---

## 二、代码架构与公式对应

这一节只干一件事：

> 把你在 §一 推出来的 $b(d,\hat{d})$、$b'(d,\hat{d})$、$b''(d,\hat{d})$ 逐项对到 `BarrierFunctions.hpp` 和 `Optimizer.cpp` 上。

### 2.1 系统架构总览

第 8 讲相关代码路径可以压缩成下面这张图：

```text
paper Eq. (6)
  b(d, dHat), b'(d, dHat), b''(d, dHat)
        |
        v
BarrierFunctions.hpp
  b_C0 / b_C1 / b_C2
  g_bC0 / g_bC1 / g_bC2
  H_bC0 / H_bC1 / H_bC2
        |
        v
compute_b / compute_g_b / compute_H_b
        |
        v
Optimizer.cpp
  dHat initialization
  evaluateConstraints(...)
  compute_b(...)
  compute_g_b(...)
  compute_H_b(...)
        |
        v
energy / gradient / Hessian assembly
```

这一讲还要特别记住一个和论文记号有关的“坑”：

> 论文里的 Eq. (6) 用的 $d$ 是真实距离，而仓库主路径里流经 barrier 的标量经常是**平方距离**。

所以这一节我会明确区分：

- 论文记号：$d_{\text{phys}}$
- 代码标量：$s=d_{\text{phys}}^2$

### 2.2 `BarrierFunctions.hpp`：C0、C1、C2 三个版本都写在一个文件里

先看三个 barrier 本体：

```cpp
10 inline void b_C0(double d, double dHat, double& b)
11 {
12     b = -log(d / dHat);                     // 对应 §1.3: raw log barrier 的内部公式
13 }

33 inline void b_C1(double d, double dHat, double& b)
34 {
35     b = (d - dHat) * log(d / dHat);        // 对应 §1.4: C1 clamped barrier
36 }

56 inline void b_C2(double d, double dHat, double& b)
57 {
58     b = -(d - dHat) * (d - dHat) * log(d / dHat); // 对应 §1.5: Eq. (6)
59 }
```

这三段代码和 §一 的三步理论推导是一一对应的：

1. `b_C0`
   就是“直接把 raw log barrier 作为内部公式”

2. `b_C1`
   就是在 raw log barrier 前面乘一个 $(d-\hat{d})$

3. `b_C2`
   就是在 raw log barrier 前面乘一个 $-(d-\hat{d})^2$

所以这里不是“作者拍脑袋尝试了三种函数”，而是：

> BarrierFunctions.hpp 把从 $C^0 \to C^1 \to C^2$ 的整条设计演化路径直接编码出来了。

### 2.3 `g_bC2`：代码里的一阶导和纸面推导完全一致

再看 $C^2$ barrier 的一阶导：

```cpp
61 inline void g_bC2(double d1, double dHat1, double& g)
62 {
63     double t2;
69     t2 = d1 - dHat1;                                  // 对应 §1.6: t = d - dHat
70     g = t2 * std::log(d1 / dHat1) * -2.0
71       - (t2 * t2) / d1;                              // 对应 §1.6: b'(d, dHat)
72 }
```

把 §1.6 的公式再写一次：

$$
b'(d,\hat{d})
=
-2(d-\hat{d})\log(d/\hat{d})
-\frac{(d-\hat{d})^2}{d}.
$$

代码变量对应关系是：

- `d1` 对应标量自变量
- `dHat1` 对应阈值
- `t2 = d1 - dHat1` 对应 $(d-\hat{d})$
- `g` 对应一阶导值

因此第 70 行不是“某个自动生成的黑盒表达式”，而是把理论公式几乎原样抄进了代码。

### 2.4 `H_bC2`：二阶导也和 §1.7 一字不差

同样看 Hessian 标量项：

```cpp
73 inline void H_bC2(double d1, double dHat1, double& H)
74 {
75     double t2;
81     t2 = d1 - dHat1;                                  // 对应 §1.7: t = d - dHat
82     H = (std::log(d1 / dHat1) * -2.0 - t2 * 4.0 / d1)
83       + 1.0 / (d1 * d1) * (t2 * t2);                 // 对应 §1.7: b''(d, dHat)
84 }
```

和 §1.7 的纸面公式对照：

$$
b''(d,\hat{d})
=
-2\log(d/\hat{d})
-\frac{4(d-\hat{d})}{d}
+\frac{(d-\hat{d})^2}{d^2}.
$$

逐项对应如下：

- `std::log(d1 / dHat1) * -2.0`
  对应 $-2\log(d/\hat{d})$

- `- t2 * 4.0 / d1`
  对应 $-4(d-\hat{d})/d$

- `1.0 / (d1 * d1) * (t2 * t2)`
  对应 $(d-\hat{d})^2/d^2$

因此，如果你在纸上推导正确，就应该能逐项解释这三块，而不只是“看懂大概长得像”。

### 2.5 `compute_b / compute_g_b / compute_H_b`：统一分发接口

这些本体和导数最后由统一接口分发：

```cpp
85  inline void compute_b(double d, double dHat, double& b)
86  {
87      if constexpr (BARRIER_FUNC_TYPE == 0) {
88          b_C0(d, dHat, b);
89      }
90      else if (BARRIER_FUNC_TYPE == 1) {
91          b_C1(d, dHat, b);
92      }
93      else if (BARRIER_FUNC_TYPE == 2) {
94          b_C2(d, dHat, b);                            // 对应 §1.5: 默认采用 C2
95      }
96  }
101 inline void compute_g_b(double d, double dHat, double& g)
117 inline void compute_H_b(double d, double dHat, double& H)
```

而当前仓库默认选择的类型在另一个编译期宏里给出：

```cpp
25 #define HOMOTOPY_VAR 1 // 0: kappa, 1: dHat
26 #define BARRIER_FUNC_TYPE 2 // 0: C0 clamped log, 2: C2 clamped log
```

所以当前实现的默认行为非常明确：

$$
\boxed{
\text{仓库默认走的是}\ C^2\ \text{clamped barrier}.
}
$$

这也正好对应论文 Figure 3 里的结论：$C^2$ 是作者认为最合适的折中。

再往前走一步，就能看到这三个统一接口是怎样进入总能量、总梯度、总 Hessian 的。

先看能量装配：

```cpp
3261 animConfig.collisionObjects[coI]->evaluateConstraints(data, activeSet[coI], constraintVals);
3269 compute_b(constraintVals[cI], dHat, bVals[cI]);
```

这里的对应关系是：

- `constraintVals[cI]` 对应第 $i$ 个约束标量 $s_i$
- `compute_b(...)` 返回 $b(s_i,\hat{s})$
- 所有 `bVals` 之后会被乘上 $\kappa$ 并累加进 barrier energy

也就是说，这里实现的正是

$$
E_{\mathrm{IP}}=\kappa \sum_i b(s_i,\hat{s}).
$$

再看梯度装配：

```cpp
3472 animConfig.collisionObjects[coI]->evaluateConstraints(data, activeSet[coI], constraintVal);
3474 compute_g_b(constraintVal[cI], dHat, constraintVal[cI]);
3476 animConfig.collisionObjects[coI]->leftMultiplyConstraintJacobianT(
3477     data, activeSet[coI], constraintVal.segment(startCI, activeSet[coI].size()), gradient, kappa);
```

这里第 3474 行做的事非常关键：它把原本存放约束标量 $s_i$ 的数组，原地改写成了对应的 scalar derivative

$$
b'(s_i,\hat{s}).
$$

而后面的 `leftMultiplyConstraintJacobianT(...)` 则把这些标量权重左乘约束 Jacobian 的转置，所以整体上得到

$$
\nabla E_{\mathrm{IP}}
=
\kappa \sum_i b'(s_i,\hat{s}) \nabla s_i.
$$

最后看 Hessian 的真正装配位置。`Optimizer.cpp` 只负责把工作分发给各类 collision object：

```cpp
3679 animConfig.collisionObjects[coI]->augmentIPHessian(data,
3680     activeSet[coI], p_linSysSolver, dHat, kappa, projectDBC);
3691 animConfig.meshCollisionObjects[coI]->augmentIPHessian(data, MMActiveSet[coI], p_linSysSolver, dHat, kappa, projectDBC);
```

其中一个最直接的实现就写在 `MeshCO.cpp` 里：

```cpp
433 double g_b, H_b;
434 compute_g_b(d, dHat, g_b);
435 compute_H_b(d, dHat, H_b);
437 IPHessian[cI] = ((coef * H_b) * g) * g.transpose() + (coef * g_b) * H;
```

这四行和链式法则的对应关系必须完全看懂：

- `d` 对应当前 primitive pair 的标量距离量
- `g` 对应该标量对自由度的梯度，也就是 $\nabla d$
- `H` 对应该标量对自由度的 Hessian，也就是 $\nabla^2 d$
- `g_b` 对应 $b'(d,\hat{d})$
- `H_b` 对应 $b''(d,\hat{d})$
- `coef` 对应全局系数 $\kappa$

因此第 437 行其实就是

$$
\boxed{
\nabla^2 E_i
=
\kappa\left[
b''(d_i,\hat{d})\,\nabla d_i \nabla d_i^T
+
b'(d_i,\hat{d})\,\nabla^2 d_i
\right].
}
$$

这条式子正是下一讲要系统展开的 Eq. (7) 结构。第 8 讲先把它记成一句话就够了：

> `BarrierFunctions.hpp` 提供的是 barrier 对“标量距离变量”的导数；真正把它抬到全局自由度空间里的，是各个 collision object 里的链式法则装配。

### 2.6 一个必须写清楚的记号差异：论文里的 $d$，代码里经常是平方距离

这是第 8 讲代码部分最重要的细节。

#### 2.6.1 `dHat` 在优化器里被平方存储

先看初始化：

```cpp
275 dHatEps = 1.0e-3;
276 if (animConfig.tuning.size() > 1) {
277     dHatEps = animConfig.tuning[1];
278 }
279 dHat = dHatEps * dHatEps;
280 if (!animConfig.useAbsParameters) {
281     dHat *= bboxDiagSize2;
282 }
```

再看状态导出：

```cpp
3125 json << "\"dhat_squared\":" << dHat << ",\n";
```

这说明代码中的 `dHat` 不是论文里直接写的物理距离阈值 $\hat{d}_{\text{phys}}$，而是它的平方版本：

$$
\boxed{
\hat{s}=dHat=\hat{d}_{\text{phys}}^2.
}
$$

如果使用相对参数模式，它还会再乘上包围盒对角线平方。

#### 2.6.2 barrier 内核接收的标量也是平方距离

看 barrier 能量装配：

```cpp
3261 animConfig.collisionObjects[coI]->evaluateConstraints(data, activeSet[coI], constraintVals);
3269 compute_b(constraintVals[cI], dHat, bVals[cI]);
3275 animConfig.meshCollisionObjects[coI]->evaluateConstraints(data, MMActiveSet[coI], constraintVals);
3283 compute_b(constraintVals[cI], dHat, bVals[cI]);
```

`evaluateConstraints(...)` 返回的 `constraintVals[cI]` 在主路径上对应的是平方距离，因此这里真正计算的是

$$
b(s,\hat{s}),
\qquad
s=d_{\text{phys}}^2.
$$

于是，论文 Eq. (6) 和代码 Eq. (6) 的关系应该明确写成：

$$
\boxed{
b_{\text{paper}}(d_{\text{phys}},\hat{d}_{\text{phys}})
=
-(d_{\text{phys}}-\hat{d}_{\text{phys}})^2
\log(d_{\text{phys}}/\hat{d}_{\text{phys}})
}
$$

而代码实际使用的同族函数是

$$
\boxed{
b_{\text{code}}(s,\hat{s})
=
-(s-\hat{s})^2 \log(s/\hat{s}),
\qquad
s=d_{\text{phys}}^2.
}
$$

这也是为什么 `BarrierFunctions.hpp` 里的参数名虽然写成 `d`，但在实际优化路径里经常承载的是平方距离标量。

### 2.7 手算样例：你应该能和代码导数对到同一组数字

取

$$
\hat{d}=1,
$$

分别在

$$
d=0.25,\quad 0.5,\quad 0.9
$$

处计算三种 barrier 的值、一阶导、二阶导，可以得到下面这组数：

| $d$ | 类型 | $b(d)$ | $b'(d)$ | $b''(d)$ |
|---|---|---:|---:|---:|
| 0.25 | C0 | 1.386294 | -4.000000 | 16.000000 |
| 0.25 | C1 | 1.039721 | -4.386294 | 20.000000 |
| 0.25 | C2 | 0.779791 | -4.329442 | 23.772589 |
| 0.50 | C0 | 0.693147 | -2.000000 | 4.000000 |
| 0.50 | C1 | 0.346574 | -1.693147 | 6.000000 |
| 0.50 | C2 | 0.173287 | -1.193147 | 6.386294 |
| 0.90 | C0 | 0.105361 | -1.111111 | 1.234568 |
| 0.90 | C1 | 0.010536 | -0.216472 | 2.345679 |
| 0.90 | C2 | 0.001054 | -0.032183 | 0.667511 |

这张表非常值得读出两个趋势：

1. 越靠近拼接点 $d=\hat{d}$，C2 的值和导数衰减得最快，这正是“更光滑地接到零分支”的数值体现。

2. 在更深的激活区内部，C2 仍然保持明显的负导数和正二阶导，说明 barrier 仍然在提供有效排斥和明显曲率。

如果你用同样的参数把这些值送进 `BarrierFunctions.hpp` 的对应函数，得到的应该就是这组数。

### 2.8 有限差分验证：如何确认 `g_bC2` 和 `H_bC2` 没写错

第 8 讲的 barrier 是一元标量函数，所以最直接的检查方式是标量有限差分。

若把

$$
f(d)=b(d,\hat{d})
$$

看成一元函数，那么：

一阶导可用中心差分验证

$$
\boxed{
f'(d)\approx \frac{f(d+h)-f(d-h)}{2h}.
}
$$

二阶导可用二阶中心差分验证

$$
\boxed{
f''(d)\approx \frac{f(d+h)-2f(d)+f(d-h)}{h^2}.
}
$$

做这个检查时有两个注意点：

1. 选点要满足
   $$
   0<d<\hat{d}
   $$
   且不要太贴近 $0$ 或 $\hat{d}$，否则舍入误差或分段切换误差都会放大。

2. 如果你想专门检查拼接点附近的连续性，最好做**单侧验证**：
   - 从左侧看 $d\to \hat{d}^-$ 是否逼近零
   - 从右侧直接利用零分支知道导数就是零

对于第 8 讲这种标量 barrier，真正应该先验证的是“标量一元导数对不对”；而不是一上来就把所有误差都推给后面的高维 Hessian 装配。

---

## 三、论文精读

这一节按 syllabus 要求，精读 Section 4.2。和前几讲一样，这里采用“中文转述 + 阅读笔记”的组织方式。

### 3.1 Section 4.2 第一段：为什么一定要 local barrier

#### 中文转述

论文一开始就强调，它要定义的是一种由许多局部项组成的光滑 barrier。每个原语对对应一项，而且这项在两个原语离得足够远时必须精确为零。这样做的直接目的，是让远处原语对根本不进入计算，从而能够可靠而高效地裁剪约束集合。

#### 阅读笔记

1. 这一段和第 7 讲完全接上。第 7 讲说“局部支撑”是 IPC 的关键，这一段就是在具体说明为什么 barrier 必须从定义上支持 pruning，而不是事后靠启发式删约束。

2. 这里的“local”不是几何局部参数化的意思，而是“在配置空间里只有一小段距离带上非零支撑”的意思。

### 3.2 Section 4.2 第二段：$\hat{d}$ 到底是什么

#### 中文转述

论文接着定义了一个计算上的距离精度目标

$$
\hat{d}>0,
$$

它对应 Section 2 里的 $\epsilon$。这个量表示：接触排斥最远能作用到多大距离。论文要求 barrier 在零距离时发散，在距离小于 $\hat{d}$ 时开始施力，而在距离大于等于 $\hat{d}$ 时完全不施力。

#### 阅读笔记

1. 这段非常重要，因为它把 $\hat{d}$ 的角色说得很准确：它不是“碰撞判定阈值”那么简单，而是 barrier 支撑半径和几何精度目标。

2. 第 8 讲理论部分里关于“拼接到零分支”的所有讨论，都是在为这段服务。因为只要你要求 $d\ge \hat{d}$ 时严格为零，就必然要面对拼接点的光滑性问题。

### 3.3 Section 4.2 第三段：为什么“直接截断 log barrier”不够

#### 中文转述

论文随后说，若直接采用优化里常见的 log barrier

$$
\ln(d/\hat{d}),
$$

然后简单在 $\hat{d}$ 处把它截成零，会得到一个不可接受地不光滑的能量。这样的函数不适合高效优化，本质上和“直接丢弃约束”没有本质上的数值优势。于是作者提出了一个 smoothly clamped barrier，也就是 Eq. (6)，来重新获得适合 Newton 型方法的超线性收敛条件。

#### 阅读笔记

1. 这一段就是第 8 讲的中心。论文没有只说“我们用了一个更平滑的函数”，而是明确说简单 truncation 太不光滑。

2. 第 8 讲里从 C0 推到 C1 再推到 C2，正是在把这句“too non-smooth”拆成可计算的数学条件。

### 3.4 Section 4.2 第四段：Eq. (6) 之后为什么就可以安全 cull

#### 中文转述

论文接着指出，一旦 barrier 在拼接点达到了 $C^2$，并且在 $d\ge \hat{d}$ 时严格为零，那么在任意配置上，只需要对

$$
\hat{C}(x)=\{k\in C\mid d_k(x)\le \hat{d}\}
$$

中的原语对计算 barrier 项即可。随着 $\hat{d}$ 变小，需要显式计算的 barrier 数量会更少，但问题也会变得更非线性。

#### 阅读笔记

1. 这句话说明 culling 不是 heuristic，而是 barrier 定义的一部分。

2. 它还说明了一个很实用的 tradeoff：更小的 $\hat{d}$ 会减少 pair 数，但会让 barrier 更尖、更难解。

### 3.5 Section 4.2 最后一段：为什么论文还要提 parallel edge-edge

#### 中文转述

论文最后提醒，尽管 barrier 函数本身在拼接点已经做到 $C^2$，但它所依赖的 primitive-pair distance 在某些不可避免的退化几何里仍然可能只有较低阶光滑性，比如近似平行的 edge-edge 情况。因此作者随后又引入了 mollifier，让 edge-edge barrier 至少达到 $C^1$。

#### 阅读笔记

1. 这一段很容易被忽略，但它非常关键：Eq. (6) 把 barrier 自己做成了 $C^2$，并不自动意味着“整个 barrier-augmented energy”在所有几何情况下都是 $C^2$。

2. 这也解释了课程为什么要分几讲来讲。第 8 讲只负责把 barrier 本体讲明白，第 9 讲和后面 parallel EE 相关内容才会继续处理“距离函数自身的非光滑性”。

### 3.6 结构化提取补充：Figure 3 与 Eq. (6)

`paper.extract/document.md` 给出的 Eq. (6) 干净版就是

$$
b(d,\hat{d})
=
\begin{cases}
-(d-\hat{d})^2 \ln(d/\hat{d}), & 0<d<\hat{d},\\
0, & d\ge \hat{d}.
\end{cases}
$$

![Figure 3：Smoothly clamped barriers](paper.extract/assets/paper/auto/images/0d826bc806075d85f1fe1a35cf6e53b77177509f64e7ff858d5a541515e61b49.jpg)

Figure 3 左边把不同连续阶数的 clamped barrier 画在一起，右边则强调：当 $\hat{d}$ 继续减小时，这个 $C^2$ barrier 会越来越接近“零外支持、近接触急剧上升”的理想不连续障碍。

从课程角度看，这张图把第 8 讲最核心的 tradeoff 画得很清楚：

1. 连续性太低，Newton 不好用。
2. 连续性继续往更高阶推，可以做到，但会增加实现和导数代价。
3. IPC 选 $C^2$，是因为它正好足够支撑 Hessian 级 Newton，又不把 barrier 本身做得过度复杂。

---

## 四、课后练习

1. **概念题**：解释“clamped barrier”中的 clamped 到底是什么意思。你的回答至少要覆盖“外侧为零”“拼接点连续性”“为什么这不是随便截断一下就行”三点。

2. **推导题**：从
   $$
   b(d,\hat{d})=-(d-\hat{d})^2\log(d/\hat{d})
   $$
   出发，完整推导它的一阶导和二阶导，并验证在 $d=\hat{d}$ 处它们都等于零。

3. **数值题**：取 $\hat{d}=1$，分别计算 $d=0.5$ 和 $d=0.9$ 时的 C0、C1、C2 barrier 的值、一阶导、二阶导，并解释为什么这些数值支持“C2 在拼接点附近更光滑”这个判断。

4. **代码阅读题**：指出 `BarrierFunctions.hpp` 中哪些行分别对应 C0、C1、C2 的函数本体、一阶导和二阶导；再指出 `Optimizer.cpp` 中哪些行表明代码里的 `dHat` 实际上存的是平方阈值。

5. **实现题**：用任意你熟悉的脚本语言，画出 $\hat{d}=1$ 时 C0、C1、C2 三个 barrier 在区间 $d\in(0,1]$ 上的曲线，并在图上标出它们在 $d=1$ 附近的一阶导趋势。写一段观察，说明为什么 IPC 最终选择 C2。

---

## 五、术语表

| 英文 | 中文 | 首次出现 |
|------|------|----------|
| clamp / clamping | 截断 / 钳制 | §0 |
| splice point | 拼接点 | §0.1 |
| one-sided limit | 单侧极限 | §0.1 |
| continuity class | 连续性阶 / 光滑性阶 | §0.1 |
| raw log barrier | 原始 log 障碍 | §1.3 |
| smoothly clamped barrier | 光滑截断障碍函数 | §1.5 |
| asymptotic behavior | 渐近行为 | §0.4 |
| local support | 局部支撑 | §1.2 |
| geometric accuracy target | 几何精度阈值 | §1.10 |
| squared distance | 平方距离 | §2.6 |
| dispatch | 分发 | §2.5 |
| pruning / culling | 裁剪 / 剔除 | §3.4 |
| superlinear convergence | 超线性收敛 | §3.3 |
| mollifier | 光滑化因子 / mollifier | §3.5 |

---

## 六、下节预告

这一讲我们已经把 barrier 本体彻底拆开了：为什么是 Eq. (6)，为什么它是 $C^2$，以及代码里的一元导数、二元导数为什么恰好长成现在这样。下一讲要把它真正接回 Newton 法：

> 当我们把这个 scalar barrier 套到每个 primitive-pair 距离上时，整体 Hessian 为什么会长成
> $$
> b''(d)\nabla d \nabla d^T + b'(d)\nabla^2 d
> $$
> 这样的结构？又为什么这里会冒出非正定性和 PSD 投影的问题？

到那时，Eq. (6) 就不再只是一个“光滑函数”，而会变成真正进入线性系统的接触二阶模型。
