# `IsotropicEnergy` 分层重构说明

这份文档记录本次把各向同性谱材料链路从 `Energy` 中抽离出来、下沉到新中间层 `IsotropicEnergy` 的重构设计、具体改动、兼容性处理和后续扩展边界。

---

## 1. 背景与目标

重构前，`Energy<dim>` 同时承担了两类职责：

1. **真正通用的能量接口职责**
   - `computeEnergyVal`
   - `computeGradient`
   - `computeHessian`
   - `checkGradient`
   - `checkHessian`
   - `filterStepSize`

2. **只适用于各向同性谱材料的职责**
   - SVD 驱动的单元遍历
   - `dE/dsigma -> dE/dF`
   - A+B 分解构造 `dP/dF`
   - elastic Hessian kernel 选择
   - 谱导数 unit test

这会带来三个问题：

- 抽象层次混杂：`Energy` 名义上像通用基类，但实现上已经默认“材料是各向同性谱函数”。
- 子类重复：`NeoHookeanEnergy` 和 `FixedCoRotEnergy` 都要重复写一份 `compute_dE_div_dF(...)`，但数学上它们都满足同一条谱函数公式。
- anisotropic 扩展口不清晰：未来如果加入各向异性材料，很难判断应该复用哪些接口、绕开哪些接口。

本次重构的目标就是把这两层拆开：

- `Energy<dim>` 回到真正通用的顶层抽象；
- `IsotropicEnergy<dim>` 统一承接各向同性谱材料链路；
- 具体材料子类只保留谱空间里的材料定律实现；
- 调用侧继续用 `Energy*` 持有对象，但只在需要谱特性时才显式识别 `IsotropicEnergy`。

---

## 2. 重构前后的类层次

### 2.1 重构前

```text
Energy<dim>
├── 通用总能量 / 全局梯度 / 全局 Hessian 接口
├── SVD / PK / A+B / kernel 选择
├── dE/dF 默认接口（子类各自实现）
├── dP/dF 统一实现
└── 谱导数 unit test

NeoHookeanEnergy<dim>
FixedCoRotEnergy<dim>
```

### 2.2 重构后

```text
Energy<dim>
├── computeEnergyVal / computeGradient / computeHessian
├── checkEnergyVal / checkGradient / checkHessian
└── filterStepSize

IsotropicEnergy<dim> : Energy<dim>
├── ElasticHessianKernel
├── getEnergyValPerElemBySVD / computeEnergyValBySVD
├── computeGradientByPK / computeHessianByPK
├── compute_dE_div_dF   (默认谱函数旋回)
├── compute_dP_div_dF   (A+B 分解)
└── 谱导数 unit test

NeoHookeanEnergy<dim> : IsotropicEnergy<dim>
FixedCoRotEnergy<dim> : IsotropicEnergy<dim>
├── compute_E
├── compute_dE_div_dsigma
├── compute_d2E_div_dsigma2
└── compute_BLeftCoef
```

这次重构的核心不是“新增一个 helper 类”，而是明确把
$$
\sigma \to F \to x
$$
这条谱材料链路从通用层中剥离出来。

---

## 3. 设计原则

### 3.1 `Energy` 只保留通用契约

`Energy<dim>` 现在只表达“一个能量项”最基本的外部能力：

- 给定 `Mesh`，返回总能量；
- 给定 `Mesh`，返回全局梯度；
- 给定 `Mesh`，返回全局 Hessian；
- 用有限差分做通用导数校验；
- 在需要时过滤步长。

这层不再包含任何关于 SVD、奇异值、谱 Hessian、PK1 应力的假设。

### 3.2 `IsotropicEnergy` 承担谱材料的默认 convention

对各向同性谱材料
$$
E(F) = \phi(\sigma(F)),
\qquad
F = U \Sigma V^T,
$$
默认一阶导统一写成
$$
\frac{\partial E}{\partial F}
=
U \, \operatorname{diag}\!\left(\frac{\partial E}{\partial \sigma}\right) V^T.
$$

因此对当前这两个材料：

- `NeoHookeanEnergy`
- `FixedCoRotEnergy`

子类不再手写 `compute_dE_div_dF(...)`，而是只负责提供
$$
\frac{\partial E}{\partial \sigma},
\qquad
\frac{\partial^2 E}{\partial \sigma^2},
\qquad
\alpha_{ij}.
$$

### 3.3 anisotropic 走另一条链路

这次重构没有实现 anisotropic energy，但已经把边界切清楚：

- **isotropic spectral**：继承 `IsotropicEnergy`
- **anisotropic / non-spectral**：直接继承 `Energy`，自己实现 `computeEnergyVal / computeGradient / computeHessian`

也就是说，未来 anisotropic 不需要再“假装适配” `dE/dsigma`、`BLeftCoef` 或 `ElasticHessianKernel`。

---

## 4. 迁移清单

### 4.1 从 `Energy` 迁到 `IsotropicEnergy` 的接口

以下内容已从 `Energy` 挪到 `IsotropicEnergy`：

| 接口/对象 | 迁移原因 |
|---|---|
| `ElasticHessianKernel` | 只属于谱 Hessian 组装 |
| `elasticHessianKernelName(...)` | 同上 |
| `setElasticHessianKernel(...)` / `getElasticHessianKernel(...)` | 同上 |
| `getEnergyValPerElemBySVD(...)` | 明确依赖 SVD |
| `computeEnergyValBySVD(...)` | 明确依赖 SVD |
| `computeGradientByPK(...)` | 明确依赖 PK / SVD |
| `computeHessianByPK(...)` | 明确依赖 PK / A+B |
| `compute_E(...)` | 谱材料接口 |
| `compute_dE_div_dsigma(...)` | 谱材料接口 |
| `compute_d2E_div_dsigma2(...)` | 谱材料接口 |
| `compute_BLeftCoef(...)` | 谱材料接口 |
| `compute_dE_div_dF(...)` | 只对谱材料存在统一默认公式 |
| `compute_dP_div_dF(...)` | A+B 分解只适用于谱 Hessian |
| `unitTest_dE_div_dsigma(...)` 等谱导数单测 | 不属于通用 `Energy` |

### 4.2 留在 `Energy` 中的接口

以下内容仍保留在 `Energy`：

| 接口/对象 | 原因 |
|---|---|
| `computeEnergyVal(...)` | 通用顶层接口 |
| `computeGradient(...)` | 通用顶层接口 |
| `computeHessian(...)` | 通用顶层接口 |
| `checkEnergyVal(...)` | 通用校验 |
| `checkGradient(...)` | 通用校验 |
| `checkHessian(...)` | 通用校验 |
| `filterStepSize(...)` | 和材料是否谱函数无关 |
| `needElemInvSafeGuard` | 这是能量项的一般属性，不是谱链路特性 |

---

## 5. 关键实现改动

### 5.1 新增 `IsotropicEnergy`

新增文件：

- `src/Energy/IsotropicEnergy.hpp`
- `src/Energy/IsotropicEnergy.cpp`

其中主要实现了：

- SVD 驱动的单元能量、梯度、Hessian 管线；
- 默认 `compute_dE_div_dF(...)`；
- A+B 分解 `compute_dP_div_dF(...)`；
- `legacy / gop / kron` kernel 分发；
- 谱导数 unit test。

### 5.2 `Energy` 变回通用基类

`src/Energy/Energy.hpp` 和 `src/Energy/Energy.cpp` 里已经移除了谱材料专属逻辑。

特别需要强调的是：

- `checkGradient()` 继续只依赖公开的 `computeEnergyVal()` / `computeGradient()`；
- `checkHessian()` 也改成只依赖公开的 `computeGradient()` / `computeHessian()` 做有限差分。

这意味着 future anisotropic energy 也可以直接复用这两套通用校验。

### 5.3 具体材料子类简化

`NeoHookeanEnergy` 和 `FixedCoRotEnergy` 现在都只保留材料专属谱接口：

- `compute_E(...)`
- `compute_dE_div_dsigma(...)`
- `compute_d2E_div_dsigma2(...)`
- `compute_BLeftCoef(...)`

被删除的重复内容包括：

- `compute_dE_div_dF(...)`
- 纯转发到旧基类的 `computeEnergyVal(...)`
- 纯转发到旧基类的 `computeGradient(...)`
- 纯转发到旧基类的 `computeHessian(...)`
- `getEnergyValPerElem(...)` 的简单转发

### 5.4 `dE/dF` 默认实现统一化

旧结构下，两个材料子类各自给出一份闭式 PK1 应力实现；新结构下改为统一默认公式：

$$
\frac{\partial E}{\partial F}
=
U \, \operatorname{diag}\!\left(\frac{\partial E}{\partial \sigma}\right) V^T.
$$

这并没有改变数学结果，只是把重复实现收回中间层。

对 Neo-Hookean，它仍然会恢复为
$$
P
=
\mu(F - F^{-T}) + \lambda \ln J \, F^{-T}.
$$

对 Fixed Co-rotational，它仍然会恢复为
$$
P
=
2\mu(F - R) + \lambda(J-1)J F^{-T}.
$$

所以这一步是**实现层统一**，不是**公式层改变**。

---

## 6. 新的调用链

### 6.1 能量

对 isotropic energy：

```text
Energy::computeEnergyVal (动态派发)
    ↓
IsotropicEnergy::computeEnergyVal
    ↓
IsotropicEnergy::computeEnergyValBySVD
    ↓
子类::compute_E
```

### 6.2 梯度

```text
Energy::computeGradient (动态派发)
    ↓
IsotropicEnergy::computeGradient
    ↓
IsotropicEnergy::computeGradientByPK
    ↓
子类::compute_dE_div_dsigma
    ↓
IsotropicEnergy::compute_dE_div_dF
    ↓
IglUtils::dF_div_dx_mult
```

### 6.3 Hessian

```text
Energy::computeHessian (动态派发)
    ↓
IsotropicEnergy::computeHessian
    ↓
IsotropicEnergy::computeHessianByPK
    ↓
子类::compute_dE_div_dsigma
子类::compute_d2E_div_dsigma2
子类::compute_BLeftCoef
    ↓
IsotropicEnergy::compute_dP_div_dF
    ↓
legacy / gop / kron
```

这三条链的层次关系因此变得非常清楚：

- `Energy`：只定义“求总量”的公共接口；
- `IsotropicEnergy`：负责 `sigma -> F -> x`；
- 具体材料：只负责 `sigma` 空间公式。

---

## 7. 调用侧兼容性处理

### 7.1 `main.cpp`

运行时仍然使用 `Energy*` 容器持有能量项，但 kernel 配置已经收窄为：

```cpp
if (auto* isotropicEnergy = dynamic_cast<IPC::IsotropicEnergy<DIM>*>(energyTerm)) {
    isotropicEnergy->setElasticHessianKernel(elasticKernel);
}
```

含义是：

- isotropic energy 支持 elastic Hessian kernel 配置；
- 非 isotropic energy 不参与这套配置。

### 7.2 `Diagnostic.cpp`

诊断模式 `case 11` 现在显式以 `IsotropicEnergy<DIM>*` 组织测试对象，因为它需要调用的内容包括：

- `unitTest_dE_div_dsigma()`
- `unitTest_d2E_div_dsigma2()`
- `unitTest_BLeftCoef()`
- `unitTest_dE_div_dF()`
- `unitTest_dP_div_dF()`

这些都已经不再属于通用 `Energy`。

### 7.3 `Optimizer.cpp`

`Optimizer` 里有几处为了输出线搜索的逐单元能量，会直接调用
`getEnergyValPerElemBySVD(...)`。这些路径现在都显式写成：

```cpp
const auto* isotropicEnergy = dynamic_cast<const IsotropicEnergy<dim>*>(energyTerms[0]);
assert(isotropicEnergy && "line search per-element energy output requires isotropic energy");
```

这表示：

- 当前这条“逐单元 SVD 能量输出”路径仍然是 isotropic-only；
- 未来如果 anisotropic 也需要同类输出，需要单独给它设计新的接口。

这次没有把它强行泛化，因为那会把 `Energy` 再次拖回“半通用半谱特化”的状态。

---

## 8. 行为保持与不变式

这次重构的目标是**结构重组**，不是**物理模型改写**。以下行为保持不变：

- `NeoHookeanEnergy` 与 `FixedCoRotEnergy` 的能量、梯度、Hessian 数值语义不变；
- `legacy / gop / kron` 的 kernel 选择语义不变；
- `needElemInvSafeGuard` 的行为不变；
- 诊断模式与有限差分测试入口不变；
- 调用方仍然可以统一持有 `Energy*`。

变化只在于：

- 抽象边界更清楚；
- 重复实现更少；
- future anisotropic 扩展口更明确。

---

## 9. 验证

本次重构后已验证：

### 9.1 编译

重新配置并构建成功。  
注意：仓库当前的 `CMakeLists.txt` 通过 `file(GLOB ...)` 收集源码，因此新增 `IsotropicEnergy.cpp` 后需要重新跑一次 `cmake -S . -B build` 才会被纳入构建。

### 9.2 单元测试

运行：

```bash
./build/tests/IPC_tests
```

结果：

```text
All tests passed (110 assertions in 3 test cases)
```

### 9.3 诊断入口

运行：

```bash
./src/Projects/Diagnostic/diagnostic x 11
```

结果：退出码为 `0`。

需要说明的是，诊断输出里在恒等态或零矩阵附近的若干有限差分相对误差大项是原有测试在奇异点附近的老现象，这次重构没有改变这一数值特征。

---

## 10. 对课程文档的同步

为了让代码结构和讲义保持一致，以下文档也同步更新了术语归属：

- `course/lecture02.md`
- `course/lecture03.md`
- `course/note_matrix_perturbation.md`

现在文档中的表述已经统一为：

- `Energy`：通用能量基类；
- `IsotropicEnergy`：各向同性谱材料中间层；
- A+B 分解、`compute_dP_div_dF(...)`、默认 `compute_dE_div_dF(...)`：都属于 `IsotropicEnergy`；
- 材料子类只负责谱空间材料定律。

---

## 11. 后续扩展建议

### 11.1 anisotropic material 的推荐接入方式

如果以后增加 anisotropic energy，建议直接继承 `Energy<dim>`，并自行实现：

- `computeEnergyVal(...)`
- `computeGradient(...)`
- `computeHessian(...)`

不要为了复用 `IsotropicEnergy` 而去伪造 `dE/dsigma`、`BLeftCoef` 或 `ElasticHessianKernel`。

### 11.2 如果 anisotropic 也需要逐单元能量输出

当前 `Optimizer` 里的逐单元线搜索输出仍假定 isotropic。若未来 anisotropic 需要同类能力，更合理的做法是二选一：

1. 在 `Energy` 上新增一个更通用的 per-element energy query 接口；
2. 或者给 line-search debug 输出单独做一个 capability 层。

这件事不应该反过来把 SVD-only 接口重新挂回 `Energy`。

### 11.3 如果以后出现更多谱材料

新的各向同性谱材料只需要继承 `IsotropicEnergy` 并实现：

- `compute_E`
- `compute_dE_div_dsigma`
- `compute_d2E_div_dsigma2`
- `compute_BLeftCoef`

这样就能自动接入：

- 默认 `dE/dF`
- A+B 分解 `dP/dF`
- `legacy / gop / kron`
- 公共 finite-difference 检查
- 现有诊断工具

---

## 12. 一句话总结

这次重构的本质是：

$$
\boxed{
\text{把“通用能量接口”和“各向同性谱材料实现细节”彻底分层。}
}
$$

更具体地说：

- `Energy` 只回答“这是一个能量项吗”；
- `IsotropicEnergy` 回答“它是不是一个各向同性谱材料”；
- 具体材料子类只回答“这个材料的 $\Psi(\sigma)$ 到底是什么”。

这正是本次重构想建立的长期边界。
