# Elastic Hessian Kernels: `kron` 和 `gop` 实现说明

这份文档说明 IPC 里 3D 四面体弹性 Hessian 的三种几何组装路径中，`gop` 和 `kron` 是如何实现的，它们和数学公式如何一一对应，以及它们和旧的 `legacy` 路径在数学上为什么是等价的。

文档对应的关键代码位置：

- kernel 选择入口：`src/main.cpp:788-856`
- 单元 Hessian 分发：`src/Energy/Energy.cpp:380-428`
- 材料导数 `wdP_div_dF` 构造：`src/Energy/Energy.cpp:480-594`
- `G` operator / `J` / `gop` / `kron` 实现：`src/Utils/IglUtils.hpp:434-537`
- `legacy` 梯度乘法实现：`src/Utils/IglUtils.cpp:635-669`

## 1. 先说结论

`gop` 和 `kron` 只是在做同一件事的两种写法：

- `kron` 是显式构造
  $$
  J = \frac{\partial \operatorname{vec}(F)}{\partial x}
  $$
  然后直接算
  $$
  g = J^T \operatorname{vec}(P), \qquad
  H = J^T \frac{\partial \operatorname{vec}(P)}{\partial \operatorname{vec}(F)} J.
  $$
- `gop` 不显式构造大矩阵 `J`，而是利用 `F = XG` 的块结构，直接按顶点和坐标轴做小块收缩。

所以：

- `kron` 更像“参考实现”，公式最直接；
- `gop` 更像“结构化实现”，数学完全一样，但避免显式的大矩阵乘法；
- `legacy` 也是同一个链式法则，只是通过手写展开的 `dF_div_dx_mult(...)` 实现。

## 2. 单元几何与记号

以下只讨论 3D 四面体单元。设单元四个顶点位置为

$$
x_0, x_1, x_2, x_3 \in \mathbb{R}^3.
$$

代码里先构造边矩阵

$$
X_t = [x_1 - x_0,\ x_2 - x_0,\ x_3 - x_0] \in \mathbb{R}^{3 \times 3},
$$

然后

$$
F = X_t A,
$$

其中

$$
A = D_m^{-1}
$$

就是参考构形边矩阵的逆。对应代码：

- `src/Energy/Energy.cpp:358-367`
- `src/Energy/Energy.cpp:395-402`

也就是：

```cpp
Xt.col(0) = x1 - x0;
Xt.col(1) = x2 - x0;
Xt.col(2) = x3 - x0;
F = Xt * A;
```

这里 `A` 在代码里是 `data.restTriInv[elemI]`。

## 3. 从 `F = X_t A` 到 `F = X G`

为了让链式法则更规整，代码引入了一个 `G` 矩阵。先定义

$$
X = [x_0,\ x_1,\ x_2,\ x_3] \in \mathbb{R}^{3 \times 4}.
$$

然后定义

$$
G =
\begin{bmatrix}
-\mathbf{1}^T A \\
A
\end{bmatrix}
\in \mathbb{R}^{4 \times 3}.
$$

展开后，

$$
XG
= x_0 \left(-\sum_{k=1}^3 A_{k:}\right)
+ x_1 A_{1:}
+ x_2 A_{2:}
+ x_3 A_{3:}
= [x_1-x_0,\ x_2-x_0,\ x_3-x_0]A
= X_t A
= F.
$$

这正是 `computeDeformationGradientOperator(...)` 在做的事：

```cpp
G.block<3, 3>(1, 0) = A;
G.row(0) = -A.colwise().sum();
```

对应代码：`src/Utils/IglUtils.hpp:434-440`

可以把 `G` 的每一行看成对应顶点形函数的梯度：

$$
g_i^T = G_{i,:}, \quad i = 0,1,2,3.
$$

于是

$$
F = \sum_{i=0}^3 x_i g_i^T.
$$

这个式子是后面 `gop` 和 `kron` 的核心。

## 4. 代码里的向量化顺序

这里非常关键，因为 `kron` / `gop` 的块索引都依赖这个约定。

代码使用的是“按行展开”的 `vec` 顺序，也就是

$$
\operatorname{vec}_r(F)
=
[F_{00}, F_{01}, F_{02}, F_{10}, F_{11}, F_{12}, F_{20}, F_{21}, F_{22}]^T.
$$

证据有两处：

1. `compute_dP_div_dF(...)` 里用
   $$
   ij = i \cdot 3 + j
   $$
   给 `F_{ij}` 编号，对应代码 `src/Energy/Energy.cpp:567-585`。

2. `assembleElasticityGradientKronecker(...)` 把 `right.row(rowI).transpose()` 填入
   `rightVec.segment<3>(rowI * 3)`，也就是按行拼接：

```cpp
for (int rowI = 0; rowI < localDim; ++rowI) {
    rightVec.segment<localDim>(rowI * localDim) = right.row(rowI).transpose();
}
```

对应代码：`src/Utils/IglUtils.hpp:482-494`

单元自由度向量则是按“每个顶点一个 3 维块”排列：

$$
x_e = [x_0^T,\ x_1^T,\ x_2^T,\ x_3^T]^T \in \mathbb{R}^{12}.
$$

这和 `gradient.segment<3>(vertexI * 3)`、`hessian(rowVertexI * 3 + rowAxisI, ...)` 的访问方式一致。

## 5. 材料部分：`wdP_div_dF` 是什么

`kron` 和 `gop` 都不改变材料导数本身。它们只改变“怎样把材料导数从 `F` 空间组装到顶点自由度空间”。

代码先在 SVD 空间中构造

$$
\frac{\partial P}{\partial F}
$$

的加权版本

$$
w \frac{\partial P}{\partial F},
$$

这里 `w = coef * data.triArea[elemI]`。对应代码：

- `src/Energy/Energy.cpp:405-408`
- `src/Energy/Energy.cpp:480-594`

更具体地：

1. 对 `F = U \Sigma V^T` 的奇异值 `sigma` 计算
   $$
   \frac{\partial E}{\partial \sigma}, \qquad
   \frac{\partial^2 E}{\partial \sigma^2}.
   $$
   对应 `src/Energy/Energy.cpp:485-497`。

2. 构造用于非对角奇异方向耦合的 `B` 块。对应 `src/Energy/Energy.cpp:499-523`。

3. 把这些谱空间块组装成一个 `9 x 9` 的 `M`。对应 `src/Energy/Energy.cpp:525-561`。

4. 再通过 `U` / `V` 把 `M` 变回世界坐标系中的
   $$
   wdP\_div\_dF = w \frac{\partial \operatorname{vec}_r(P)}{\partial \operatorname{vec}_r(F)}.
   $$
   对应 `src/Energy/Energy.cpp:563-594`。

所以：

- `wdP_div_dF` 是材料模型给出的“局部 9x9 Hessian”；
- `gop` / `kron` / `legacy` 做的是相同的几何链式法则；
- 性能差别主要来自几何组装方式，而不是材料导数不同。

## 6. 梯度的链式法则

设加权一阶 Piola 应力为

$$
\widetilde{P} = w P.
$$

那么单元梯度是

$$
g_e = \frac{\partial \Psi_e}{\partial x_e}
= J^T \operatorname{vec}_r(\widetilde{P}),
$$

其中

$$
J = \frac{\partial \operatorname{vec}_r(F)}{\partial x_e} \in \mathbb{R}^{9 \times 12}.
$$

因为

$$
F = \sum_{i=0}^3 x_i g_i^T,
$$

于是逐分量有

$$
\frac{\partial F_{ab}}{\partial x_{i,c}} = \delta_{ac} G_{ib}.
$$

因此第 `i` 个顶点对应的 3 维梯度块就是

$$
f_i = \widetilde{P} g_i.
$$

这正是 `gop` 梯度实现：

```cpp
result.segment<localDim>(vertexI * localDim)
    = right * G.row(vertexI).transpose();
```

对应代码：`src/Utils/IglUtils.hpp:442-450`

这里 `right` 就是 `\widetilde{P}`。

### 6.1 `legacy` 梯度为什么等价

生产路径里的梯度目前还走 `legacy`：

```cpp
IglUtils::assembleElasticityGradientLegacy<dim>(P, A, gradient);
```

对应代码：`src/Energy/Energy.cpp:370-377`

3D 下 `legacy` 的 `dF_div_dx_mult(...)` 写成了手工展开：

```cpp
result[3] = A.row(0).dot(right.row(0));
result[4] = A.row(0).dot(right.row(1));
...
result[0] = -result[3] - result[6] - result[9];
...
```

对应代码：`src/Utils/IglUtils.cpp:635-669`

这实际上就是在算：

$$
f_1 = \widetilde{P} A_{1:}^T,\quad
f_2 = \widetilde{P} A_{2:}^T,\quad
f_3 = \widetilde{P} A_{3:}^T,\quad
f_0 = -f_1 - f_2 - f_3.
$$

而这正好就是 `G` 的四行，所以 `legacy` 和 `gop` 梯度数学上完全一样。

### 6.2 `kron` 梯度实现

`kron` 梯度走的是显式 Jacobian：

```cpp
buildElasticHessianJacobian(G, J);
rightVec = vec_r(right);
gradient = J.transpose() * rightVec;
```

对应代码：`src/Utils/IglUtils.hpp:469-494`

也就是说它严格对应公式

$$
g_e = J^T \operatorname{vec}_r(\widetilde{P}).
$$

它是最直观的“教科书写法”，但因为显式构造了 `J` 并做矩阵乘法，通常会比 `gop` 慢。

## 7. Hessian 的链式法则

在单元自由度空间里，Hessian 是

$$
H_e = J^T
\left(
w \frac{\partial \operatorname{vec}_r(P)}{\partial \operatorname{vec}_r(F)}
\right)
J
= J^T \, wdP\_div\_dF \, J.
$$

这就是 `kron` 的实现：

```cpp
buildElasticHessianJacobian(G, J);
hessian = J.transpose() * wdP_div_dF * J;
```

对应代码：`src/Utils/IglUtils.hpp:529-537`

### 7.1 `J` 是怎么构造出来的

`buildElasticHessianJacobian(...)` 的写法：

```cpp
for (int vertexI = 0; vertexI < 4; ++vertexI) {
    g = G.row(vertexI).transpose();
    for (int axisI = 0; axisI < 3; ++axisI) {
        J.block<3, 1>(axisI * 3, vertexI * 3 + axisI) = g;
    }
}
```

对应代码：`src/Utils/IglUtils.hpp:469-480`

这和前面的分量公式

$$
\frac{\partial F_{ab}}{\partial x_{i,c}} = \delta_{ac} G_{ib}
$$

完全一致：

- `axisI` 对应输出里的 `a`
- 这个 `3x1` 小列向量 `g` 对应 `b = 0,1,2`
- `vertexI * 3 + axisI` 对应输入自由度 `x_{i,a}`

所以 `buildElasticHessianJacobian(...)` 实际上就是把

$$
J = \frac{\partial \operatorname{vec}_r(F)}{\partial x_e}
$$

按代码采用的索引顺序显式写出来。

## 8. `gop` Hessian 的块公式

`gop` 不显式构造 `J`，而是直接把 `J^T wdP_div_dF J` 写成按顶点块和坐标轴块的收缩：

```cpp
hessian(rowVertexI * 3 + rowAxisI,
        colVertexI * 3 + colAxisI)
    = rowG.dot(
        wdP_div_dF.block<3, 3>(rowAxisI * 3, colAxisI * 3) * colG);
```

对应代码：`src/Utils/IglUtils.hpp:506-527`

这个式子的数学形式是

$$
H_{(i,a),(j,c)}
= g_i^T \, \mathcal{H}_{ac} \, g_j,
$$

其中

$$
\mathcal{H}_{ac}
= wdP\_div\_dF[a*3:(a+1)*3,\ c*3:(c+1)*3] \in \mathbb{R}^{3 \times 3}.
$$

把它展开就是

$$
H_{(i,a),(j,c)}
= \sum_{b=0}^2 \sum_{d=0}^2
G_{ib}
\frac{\partial (wP_{ab})}{\partial F_{cd}}
G_{jd}.
$$

这正好是链式法则：

$$
\frac{\partial}{\partial x_{j,c}}
\left(
\frac{\partial \Psi_e}{\partial x_{i,a}}
\right)
=
\sum_{b,d}
\frac{\partial F_{ab}}{\partial x_{i,a}}
\frac{\partial (wP_{ab})}{\partial F_{cd}}
\frac{\partial F_{cd}}{\partial x_{j,c}}.
$$

所以 `gop` 不是“另一种近似”，而是对同一公式的结构化实现。

## 9. `kron` 和 `gop` 的关系

两者严格等价。

如果把 `J` 展开来看，`kron` 是：

$$
H = J^T wdP\_div\_dF J.
$$

而 `gop` 只是把这个乘法按块写开。对任意两个自由度 `(i,a)` 和 `(j,c)`，

$$
e_{i,a}^T H e_{j,c}
=
(J e_{i,a})^T wdP\_div\_dF (J e_{j,c})
=
g_i^T \mathcal{H}_{ac} g_j.
$$

因此：

- `kron` 是“整体矩阵视角”；
- `gop` 是“块收缩视角”；
- 数值结果应该一致到浮点误差。

这一点也被 benchmark 文档验证了：`benchmark-elastic-hessian-kernels-report.md` 里记录了 `gop` 和 `kron` 与 `legacy` 的数值一致性都在机器精度附近。

## 10. 运行时到底切换了什么

命令行参数 `--elasticKernel` 只切换 3D tet 的单元 Hessian 几何组装路径。入口是：

- `src/main.cpp:788-856`

枚举定义在：

- `src/Energy/Energy.hpp:19-40`

真正分发发生在：

- `src/Energy/Energy.cpp:405-428`

也就是说目前生产路径里：

- `legacy` / `gop` / `kron` 只影响 Hessian 组装；
- 梯度的生产路径仍然固定使用 `legacy`：
  `src/Energy/Energy.cpp:370-377`

这点也和 benchmark 报告中的说明一致。

## 11. 为什么 `gop` 通常比 `kron` 更适合生产

从实现形态上看：

- `kron`
  - 显式构造 `J (9x12)`
  - 计算 `J^T * wdP_div_dF * J`
  - 逻辑清楚，但矩阵乘法和临时量更多

- `gop`
  - 不构造 `J`
  - 直接做 `3x3` 小块与 `g_i, g_j` 的收缩
  - 更贴合这个问题的张量结构

因此 `gop` 在“几何组装本身”上更容易跑得快，而 `kron` 更适合作为：

- 数学参考实现
- correctness baseline
- 调试时验证 `gop` / `legacy` 的对照实现

## 12. 一张总表：数学对象和代码对象如何对应

| 数学对象 | 含义 | 代码对象 | 位置 |
|---|---|---|---|
| \(A = D_m^{-1}\) | 参考构形边矩阵逆 | `data.restTriInv[elemI]` | `src/Energy/Energy.cpp:353`, `392` |
| \(F = X_t A\) | 变形梯度 | `F = Xt * A` | `src/Energy/Energy.cpp:365`, `401` |
| \(G\) | 顶点形函数梯度矩阵 | `computeDeformationGradientOperator(A, G)` | `src/Utils/IglUtils.hpp:434-440` |
| \(g_i^T\) | `G` 的第 `i` 行 | `G.row(vertexI)` | `src/Utils/IglUtils.hpp:447-449`, `513-514` |
| \(\widetilde{P} = wP\) | 加权 Piola 应力 | `P *= w` / `weightedP` | `src/Energy/Energy.cpp:374-375`, `Diagnostic.cpp:897-899` |
| \(wdP\_div\_dF\) | \(w \partial vec(P) / \partial vec(F)\) | `wdP_div_dF` | `src/Energy/Energy.cpp:405-408`, `480-594` |
| \(J\) | \(\partial vec(F)/\partial x\) | `buildElasticHessianJacobian(G, J)` | `src/Utils/IglUtils.hpp:469-480` |
| \(g = J^T vec(\widetilde{P})\) | 单元梯度 | `assembleElasticityGradientKronecker` | `src/Utils/IglUtils.hpp:482-494` |
| \(f_i = \widetilde{P} g_i\) | `gop` 梯度块公式 | `dF_div_dx_mult_goperator` | `src/Utils/IglUtils.hpp:442-450` |
| \(H = J^T wdP\_div\_dF J\) | 单元 Hessian | `assembleElasticityHessianKronecker` | `src/Utils/IglUtils.hpp:529-537` |
| \(H_{(i,a),(j,c)} = g_i^T \mathcal{H}_{ac} g_j\) | `gop` Hessian 块公式 | `assembleElasticityHessianGOperator` | `src/Utils/IglUtils.hpp:506-527` |

## 13. 如果你要继续改这部分代码，最稳妥的理解方式

可以把这部分分成两层：

1. 材料层
   $$
   wdP\_div\_dF
   $$
   是材料模型在 `F` 空间里的局部 Hessian，这部分由 `compute_dP_div_dF(...)` 决定。

2. 几何层
   $$
   F = XG
   $$
   决定了怎么把 `F` 空间的导数拉回到顶点自由度空间。

`legacy`、`gop`、`kron` 只是在第二层使用了不同的实现方式：

- `legacy`: 手工展开乘法
- `gop`: 用 `G` 的块结构直接收缩
- `kron`: 显式 `J^T H_F J`

只要这两层分开看，代码就会非常清楚。
