# 第 1 课：课程概览与问题动机——为什么接触问题难？

> **所属部分**：第一部分 · 问题定义与连续介质力学基础
> **关键文件**：`CMakeLists.txt`, `src/main.cpp`, `input/tutorialExamples/2cubesFall.txt`
> **论文对应**：Section 1 (Introduction), Section 1.1 (Contributions)

---

## 一、理论讲解

### 1.1 物理仿真中的接触问题

在物理世界中，接触无处不在——从日用品的堆叠到机械零件的装配。在计算机图形学和工程仿真中，我们需要在计算机上准确模拟这些接触行为。

接触问题的核心挑战在于：**它是一个带不等式约束的非线性优化问题**。

具体而言，我们需要同时满足：
1. **运动方程**（Newton 第二定律）：$M\ddot{x} = f_{int}(x) + f_{ext} + f_{contact}$
2. **不穿透约束**：任意两个表面基元之间的距离 $d(p, q) > 0$
3. **不反转约束**：每个有限元单元的体积 $> 0$（$\det(\mathbf{F}) > 0$）

这三个条件的**同时满足**是极其困难的。

### 1.2 朴素方法的失败模式

在 IPC 出现之前，现有方法各有致命缺陷：

#### 失败模式 1：穿透（Intersection）

**罚函数法**（Penalty Method）是最直觉的方法：当两个物体穿透时，施加一个正比于穿透深度的排斥力。

$$f_{penalty} = k \cdot \max(0, -d(x))$$

问题在于：
- $k$ 太小 → 仍有穿透残留
- $k$ 太大 → 线性系统病态，时间步必须极小
- **无论 $k$ 取多大，有限步长下总可能越过罚函数的有限"墙"**

这是一个根本性矛盾：罚函数的梯度是有限的，但穿透速度可以任意大。

#### 失败模式 2：反转（Inversion）

当接触力过强时，有限元单元可能被"压扁"甚至反转（$\det(\mathbf{F}) < 0$）：
- 四面体的四个顶点变成共面甚至"翻面"
- 物理上意味着物质密度变为负值——完全不合理
- 数值上导致能量函数出现奇异点，仿真崩溃

#### 失败模式 3：不稳定跳跃

约束方法（如 Lagrange 乘子法）在活跃约束集变化时可能产生不连续的力跳跃：
- 接触点从一个三角形"跳"到相邻三角形
- 粘滑（stick-slip）摩擦的突变
- 导致迭代不收敛或非物理的振荡行为

#### 失败模式 4：轨迹穿透

即使每个时间步的**终态**没有穿透，物体在时间步**中间**可能已经穿透并穿过了另一个物体：

```
t=0: ●                    ▬▬▬   (球在墙左侧)
t=1: ●→→→→→→→→→→→→→→→→→→  ▬▬▬   (球到达墙位置，但终态在墙右侧)
                                   仅检查终态：无穿透！
                                   实际轨迹：完全穿过了墙！
```

这就是为什么需要**连续碰撞检测**（CCD）而不仅仅是离散碰撞检测。

### 1.3 IPC 的核心思想

IPC 的核心洞察是：**将带约束的优化问题转化为无约束优化问题**，通过精心设计的障碍函数（barrier function）。

传统约束优化：
$$x^{t+1} = \arg\min_x E(x), \quad \text{s.t.} \quad d_k(x) > 0, \; \forall k \in C$$

IPC 的障碍方法：
$$x^{t+1} = \arg\min_x \underbrace{E(x)}_{\text{增量势能}} + \underbrace{\kappa \sum_{k \in C} b(d_k(x), \hat{d})}_{\text{障碍势能}}$$

其中障碍函数 $b(d, \hat{d})$ 满足：
- 当 $d \to 0^+$ 时，$b \to +\infty$（无穷大的"墙"，绝对防止穿透）
- 当 $d \geq \hat{d}$ 时，$b = 0$（远处完全不影响，局部支撑）
- $C^2$ 连续（可以用 Newton 法高效求解）

**关键区别**：与罚函数不同，障碍函数在 $d \to 0$ 时趋于**无穷大**，理论上完全杜绝穿透。

同时，IPC 在 Newton 法的线搜索中嵌入 CCD，保证每一步搜索方向上不会越过碰撞点：

```
Newton 方向: p
最大安全步长: α_CCD = CCD 找到的第一次碰撞时间
实际步长: α ≤ 0.9 × α_CCD  (留余量)
→ 保证永远不穿透！
```

### 1.4 从约束优化到势能最小化的思路演变

这一方法论的演变脉络：

```
运动方程 (PDE)
    ↓ 时间离散化 (Backward Euler)
增量势能最小化 (无约束)     [Eq. 1]
    ↓ 加入接触约束
约束优化问题               [Eq. 2]
    ↓ 障碍方法
无约束优化问题（带障碍项）   [Eq. 5] ← IPC 的核心
    ↓ 加入摩擦
完整的 IPC 时间步           [Eq. 16]
```

这条线索将贯穿整个课程。

### 1.5 论文的五大贡献

根据论文 Section 1.1，IPC 的技术贡献包括：

1. **基于无符号距离的接触模型** — 使用表面基元对（点-三角形、边-边）之间的无符号距离定义约束
2. **几乎处处 $C^2$、$C^1$ 连续的障碍函数** — 局部支撑，使得远离接触区域的计算不受影响
3. **交叉感知线搜索** — 在 CCD 保证下进行安全的梯度下降，永不穿透
4. **光滑化变分摩擦模型** — 将摩擦力表述为滞后耗散势能的梯度，可以直接用 Newton 法求解
5. **全面的基准测试套件** — 与图形学方法（Houdini, SOFA）和工程方法（COMSOL）的系统对比

---

## 二、论文精读

### 2.1 Section 1: Introduction

**阅读重点**：

论文开篇指出接触问题的核心矛盾（第 1 段）：

> "Contact is ubiquitous and often unavoidable and yet modeling contacting systems continues to stretch the limits of available computational tools."

接触的困难在于多个因素的**交织**（第 2 段）：
- 接触力和摩擦力**不连续**（effectively discontinuous）
- 精确执行约束导致**刚性**（very stiff）时间步问题
- 微小的约束违反就可能导致**不可恢复的几何纠缠**

论文的目标（第 3 段）：**鲁棒性**（robustness）——即使在最恶劣的情况下也不崩溃、不穿透、不反转。

**关键句**（建议标注）：

> "A key principle we follow is that while the physics and shape can be approximated arbitrarily coarsely, the geometric constraints (absence of intersections of the approximate geometry and inversions of elements) are maintained exactly at all times."

这句话揭示了 IPC 的核心哲学：**物理精度可以调节，但几何约束必须严格满足**。

### 2.2 论文翻译：Section 1 Introduction

> **译注**：以下为论文 Section 1 及 Section 1.1 的完整中文翻译，供精读对照。方括号 [...] 内为译者补充说明。

---

#### Section 1: 引言

接触渗透在我们物理世界的方方面面，从日常家务到自然现象。对固体力学中这些现象进行建模和预测性计算，对于涉及机械系统运动的每一个学科都至关重要，包括工程和动画领域。然而，对真实世界接触弹性体进行高效、准确且一致的时间步进仿真，至今仍是一个突出的计算挑战。为了模拟接触中变形固体的复杂交互，我们提出了增量势能接触（Incremental Potential Contact, IPC）——一种用于变分求解隐式时间步进非线性弹性动力学的新模型和算法。

接触是无处不在的、往往无法避免的，然而建模接触系统仍在不断挑战现有计算工具的极限。这部分原因在于接触问题带来的独特困难。有几个紧密交织的物理和几何因素使接触计算变得困难，特别是在存在摩擦和非线性弹性的情况下。

真实世界的接触力和摩擦力实际上是**不连续的**，这立即使时间步进问题变得非常**刚性（stiff）**，尤其当接触约束被精确执行时。另一方面，即使对精确接触约束的微小违反（而这些约束是非凸的），也可能导致无法解开的几何纠缠，直接影响物理精度和稳定性。此外，刚性的接触力常常导致基于网格的离散化中出现极端变形，从而导致**单元反转**（element inversions）。摩擦建模则进一步引入了不对称的力耦合和粘滞-滑动模式之间的快速切换等挑战。

在本文中，我们的目标是实现非常高的**鲁棒性**（robustness）——我们指的是即使面对最具挑战性的弹性动力学接触问题（含摩擦），也不会发生灾难性失败或停滞。鲁棒性应当独立于用户可控的精度设定，包括时间步进、空间离散化和接触分辨率，同时保持求解大规模问题所需的效率。与此同时，我们也希望确保所有精度指标——全面地——在需要时都能以合理的额外计算代价高效地获得。

带着这些目标，我们从零开始重新审视了接触问题的公式化、离散化和数值方法，同时借鉴了前人工作中的众多思想和观察。

我们的增量势能接触（IPC）求解器是为非线性体积弹性的基于网格的离散化而构建的，支持大的非线性变形、带接触和摩擦的隐式时间步进，以及任意共维度的边界（点、曲线、曲面和体积）。**我们遵循的一个关键原则是：虽然物理和形状可以被任意粗略地近似，但几何约束（近似几何体不发生穿透以及单元不发生反转）在任何时刻都必须被精确保持。** 我们在本质上任意的目标时间步长和空间离散化分辨率下实现了这一点。

我们方法的关键要素是接触问题的公式化以及为求解它而定制的数值方法。作为起点，我们使用一个精确的接触约束公式，用**无符号距离函数**（unsigned distance function）和基于速率的最大耗散（rate-based maximal dissipation）来描述摩擦。

在每个时间步中，我们使用一个光滑的**障碍方法**（barrier method）以给定的容差求解离散的非线性接触问题，确保解在所有中间步骤中保持无穿透。我们使用一个同样光滑的、可任意接近静摩擦的近似来处理 Coulomb 约束，并在每个时间步中以交替更新的滞后公式将摩擦力转化为耗散势能的形式。所有的力都可以通过无约束最小化来求解。

我们的接触障碍公式具有几个重要性质：1）它是网格单元间**无符号距离**的几乎处处 $C^2$ 的函数，在零测度的构型集上 $C^1$ 连续；2）它的支撑被局部化在构型空间中接近接触的一小部分区域。前一个性质使得可以使用快速收敛的 Newton 型无约束优化方法来求解问题的障碍近似，后一个性质确保了额外的接触力仅被高度局部地施加，**而且**在优化过程中只需要显式计算障碍函数中很少的项。两者共同实现了稳定的、贴合几何的接触。

为了保证每个时间步中的无碰撞状态，可行性在我们定制的 Newton 求解器的所有非线性迭代中都得到维持：线搜索通过高效的、经过滤波的**连续碰撞检测**（CCD）来增强，并通过一个保守的、受 CFL 条件启发的接触专用步长上界来加速。摩擦力通过我们的滞后势能和交替更新的方式直接在同一个求解器中解决，几何精度也因此得到改善。

#### Section 1.1: 贡献

总结来说，IPC 求解非线性弹性动力学轨迹，这些轨迹是无穿透和无反转的、高效的、准确的（求解到用户指定的精度），同时能够处理与非光滑和共维障碍物之间的碰撞。据我们所知，这是第一个跨工程和图形学文献的、具有这些性质的隐式时间步进方法。

我们通过包含大变形、大量接触基元对、大摩擦、紧密碰撞以及尖锐和共维障碍物的压力测试，展示了 IPC 的效果。我们的技术贡献包括：

- **基于无符号距离函数的接触模型**；
- **一个几乎处处 $C^2$、$C^1$ 连续的障碍函数公式**，以任意精度近似接触问题，且障碍支撑被局部化在构型空间中，实现高效的时间步进；
- **交叉感知线搜索**（contact-aware line search），通过 CCD 评估持续保证无穿透的下降步，并通过保守的、接触专用的 CFL 型滤波器加速；
- **一种新的变分摩擦力模型**，将光滑化的静摩擦表述为滞后耗散势能（lagged dissipative potential），鲁棒地处理摩擦接触行为；
- **一套新的仿真基准测试集**，对约束和时间步进公式进行了仔细评估，并对现有接触求解器进行了广泛对比。

---

**数学概念补充：理解"几乎处处 $C^2$"和"局部支撑"**

论文中说障碍函数"是几乎处处 $C^2$ 的函数，在零测度的构型集上 $C^1$ 连续；支撑被局部化"。这句话包含两个核心数学概念：

**概念 1：几乎处处 $C^2$，零测度集上 $C^1$**

先理解 $C^k$ 的含义：
- $C^0$：函数连续（没有跳跃）
- $C^1$：函数的一阶导数也连续（没有尖角）
- $C^2$：函数的二阶导数也连续（曲率平滑变化）

Newton 法需要 Hessian（二阶导数），因此希望目标函数至少 $C^2$。但 IPC 的距离函数存在一个问题——

以点到三角形的距离为例，随着点的位置移动，"最近点"可能从三角形内部跳到边上、再跳到顶点上：

```
情况 A: 最近点在面内        情况 B: 最近点在边上        情况 C: 最近点在顶点上

    ●(查询点)                  ●                          ●
    |                         /                          /
    ↓                        ↓                          ↓
  ┌────┐                  ──┐                          ●(顶点)
  │ ×  │  ← 最近点        × │  ← 最近点在边上
  └────┘                  ──┘
```

在情况 A→B 的**切换边界**上，距离的计算公式发生跳变（从面距离公式切换到边距离公式）。在这个切换边界上，距离函数仍然是 $C^1$ 的（值和一阶导连续），但**二阶导数可能不连续**（$C^2$ 被破坏）。

**"几乎处处"（almost everywhere）** 的意思是：这些切换边界在整个构型空间中是一些"线"或"面"——它们的"体积"为零（零测度）。

打个比方：在一张纸上画几条线，线占的面积为零，但纸的面积不为零。函数在"纸上"（几乎处处）是 $C^2$ 光滑的，只在"线上"（零测度集）降为 $C^1$。

**为什么这对 Newton 法够用？** 因为 Newton 迭代中，当前点恰好落在切换边界上的概率为零——就像随机往纸上扔飞镖，扎到线上的概率是零。实践中 Newton 法几乎不会遇到 $C^2$ 被破坏的情况。

**概念 2：支撑被局部化（localized support）**

函数的**支撑**（support）= 函数值不为零的区域。

IPC 的障碍函数 $b(d, \hat{d})$ 具有**局部支撑**：

```
b(d)
  ∞ ┤
     │╲
     │ ╲
     │  ╲
     │   ╲
     │    ╲___________
  0  ┤         ↑
     └────┬────┬──────→ d
          0   d̂

     ← 激活区 →← 零区域 →
     (d < d̂)   (d ≥ d̂)
```

- 当两个表面基元的距离 $d \geq \hat{d}$ 时，$b = 0$（**完全不影响**，不产生任何力）
- 只有 $d < \hat{d}$ 时，$b > 0$（激活障碍力，防止穿透）

对比经典的对数障碍函数 $-\log(d)$，它在 $d$ 从 0 到 $+\infty$ 的整个范围内都不为零——这意味着**所有**基元对（即使相距很远）都会贡献障碍力，计算代价巨大。

IPC 的局部支撑意味着：
- 只需要检查距离小于 $\hat{d}$ 的基元对（**活跃集**，通常很小）
- 远处的基元对完全不参与计算
- 大幅降低了从 $O(n^2)$ 到近似 $O(n)$ 的计算复杂度

**一句话总结**：障碍函数在绝大多数地方足够光滑，可以用 Newton 法高效求解；同时只在"快要碰上"的地方才起作用，节省计算量。

---

**阅读建议**：第一遍通读时不必纠结每个技术术语，重点把握以下三点：
1. 现有方法的**核心困难**是什么？（穿透、反转、不连续力、非凸约束）
2. IPC 的**核心哲学**是什么？（物理可近似，几何必须精确）
3. 五大贡献各自解决什么问题？（后续课程逐一展开）

### 2.3 Figure 1

论文首页的 Figure 1 展示了一个极端场景：
- 一块板将多个复杂软体模型（181K 四面体，Neo-Hookean 材料）压缩通过一个狭窄的管道
- 时间步 $h = 0.01s$
- 全程无穿透、无反转

**思考**：这个场景为什么难？
- 大变形（物体被严重压缩）
- 大量接触（多个物体相互挤压）
- 包含自碰撞（软体自身折叠）
- 包含共维接触（薄管道壁）

### 2.4 结构化提取补充：Figure 1 与整门课主线

![Figure 1：Squeeze out stress test](paper.extract/assets/paper/auto/images/b8002639398e9a38ab7e5182a74fa261ee9fc4e9b0b24ce4bb4c09675ced9f39.jpg)

这张图直接来自 `paper.extract/document.md` 对论文 Figure 1 的结构化提取。原文 caption 的关键信息是：一块板把多件复杂软体模型挤进一根薄的共维管道，穿过之后它们还能重新分离。

把它放回课程主线，这张图其实同时暴露了后面所有 lecture 的问题来源：

1. 第 5 讲的时间离散必须允许大步长，否则这种长时程压缩过程根本跑不动。
2. 第 6 讲的 admissible trajectory 与 CCD 是必要的，否则“进入细管前后都合法，中间却穿透”的情况会直接发生。
3. 第 7 到第 9 讲的 barrier 与 projected Newton 必须同时处理极强接触和强非线性，否则狭窄通道内的大量近接触会让求解器失稳。
4. 第 10 到第 12 讲的线搜索、约束集更新、组合距离与近平行 edge-edge 处理，都是这类高接触密度场景下真正会被频繁触发的机制。

---

## 三、代码实践

### 3.1 编译项目

#### 3.1.1 理解构建系统

打开 `CMakeLists.txt`（项目根目录，320 行），关注以下关键信息：

**项目基本信息**（第 30 行）：
```cmake
project(IPC DESCRIPTION "Incremental Potential Contact (IPC)" LANGUAGES CXX)
```

**构建选项**（第 35–51 行）：
```cmake
option(IPC_WITH_OPENGL  "Use libgil viewer for preview and output"    ON)
option(IPC_WITH_AMGCL   "Enable AMGCL linear system solver"           ON)
option(IPC_WITH_CHOLMOD  "Enable CHOLMOD linear system solver"         ON)
set(IPC_DEFAULT_LINSYSSOLVER "CHOLMOD" CACHE STRING "...")
option(IPC_WITH_GUROBI  "Enable Gurobi QP solver for SQP method"      OFF)
option(IPC_WITH_EXACT_CCD "Use exact CCD as a verification"           OFF)
option(IPC_WITH_TESTS   "Build unit tests using Catch2"                ON)
```

**关键理解**：
- `IPC_WITH_OPENGL`：是否编译可视化查看器（需要 GLFW）
- `IPC_DEFAULT_LINSYSSOLVER`：默认线性求解器，推荐 CHOLMOD（直接法）
- `IPC_WITH_EXACT_CCD`：是否使用精确 CCD 验证（运行更慢，用于调试）

**源码组织**（第 67–79 行）：
```cmake
file(GLOB SRCFILES
  "src/*.cpp"
  "src/Energy/*.cpp"                     # 弹性能量
  "src/Energy/Physics_Elasticity/*.cpp"  # 材料模型
  "src/CollisionObject/*.cpp"            # 碰撞处理
  "src/Utils/*.cpp"                      # 工具函数
  "src/LinSysSolver/*.cpp"               # 线性求解器
  "src/TimeStepper/*.cpp"                # 优化器
)
```

这个 glob 揭示了代码的**模块化组织**——每个子目录对应一个功能模块。

**依赖库**（第 112–179 行）：

| 依赖 | 用途 | 必需? |
|------|------|-------|
| Eigen | 线性代数（矩阵/向量运算） | 是 |
| libigl | 几何处理（网格 I/O, 质量矩阵） | 是 |
| TBB | 并行计算 | 是 |
| OSQP | 二次规划求解器（用于 SQP 方法） | 是 |
| spdlog | 日志输出 | 是 |
| CCD-Wrapper | 连续碰撞检测 | 是 |
| MshIO | MSH 网格文件读写 | 是 |
| SuiteSparse (CHOLMOD) | 直接稀疏线性求解器 | 推荐 |
| AMGCL | 代数多重网格迭代求解器 | 可选 |
| Gurobi | 商业 QP 求解器 | 可选 |

**编译器设置**（第 238–268 行）：
```cmake
target_compile_features(${PROJECT_NAME}_dev PUBLIC cxx_std_17)  # C++17
target_compile_definitions(${PROJECT_NAME}_dev PUBLIC DIM=3)    # 仅支持 3D
```

注意：代码**硬编码为 3D**（`DIM=3`），虽然代码中有 `DIM==2` 的分支，但构建系统只编译 3D 版本。

#### 3.1.2 编译步骤

```bash
# 方法 1：使用项目自带的构建脚本（如果存在）
python build.py

# 方法 2：手动 CMake 构建
mkdir -p build && cd build
cmake -DCMAKE_BUILD_TYPE=Release \
      -DIPC_WITH_OPENGL=ON \
      -DIPC_WITH_CHOLMOD=ON \
      ..
make -j$(nproc)
```

编译成功后生成的可执行文件：
- `IPC_bin`：主仿真程序
- `diagnostic`（可选）：诊断工具
- `meshprocessing`（可选）：网格处理工具

### 3.2 运行教程示例

#### 3.2.1 理解输入配置文件

查看 `input/tutorialExamples/2cubesFall.txt`：

```
shapes input 2
input/tetMeshes/cube.msh 0 3 0  0 0 0  1 1 1
input/tetMeshes/cube.msh 0 1 0  0 0 0  1 1 1

selfFric 0.1

ground 0.1 0
```

逐行解析：

| 行 | 含义 |
|----|------|
| `shapes input 2` | 加载 2 个形状 |
| 第 2 行 | 第 1 个立方体：网格文件 `cube.msh`，位移 `(0, 3, 0)`，旋转 `(0, 0, 0)`，缩放 `(1, 1, 1)` |
| 第 3 行 | 第 2 个立方体：网格文件 `cube.msh`，位移 `(0, 1, 0)`，旋转 `(0, 0, 0)`，缩放 `(1, 1, 1)` |
| `selfFric 0.1` | 自碰撞摩擦系数 $\mu = 0.1$ |
| `ground 0.1 0` | 地面（半空间碰撞对象），摩擦系数 0.1，高度 0 |

**物理场景**：两个相同的立方体，一个在 $y=3$ 处，一个在 $y=1$ 处，在重力作用下下落到地面上。

#### 3.2.2 运行仿真

```bash
# 带可视化（Mode 10 = 自动开始 + GUI）
./build/IPC_bin 10 input/tutorialExamples/2cubesFall.txt

# 或无头模式（Mode 100 = 离线计算，无 GUI）
./build/IPC_bin 100 input/tutorialExamples/2cubesFall.txt
```

**观察要点**：
- 上方立方体下落，撞击下方立方体
- 两个立方体一起下落到地面
- 全程**无穿透**：立方体之间、立方体与地面之间
- 接触时有轻微变形（弹性体）
- 终端日志显示每个时间步的 Newton 迭代次数（通常 2–5 次）

### 3.3 浏览主程序结构

#### 3.3.1 `main.cpp` 的整体架构

`main.cpp` 约 1300 行，是整个仿真的入口点。它的结构可以概括为：

```
main.cpp 结构：
├── 全局变量声明 (1-100 行)
│   ├── Config config              — 配置参数
│   ├── Optimizer<DIM>* optimizer  — 优化器（核心求解器）
│   ├── vector<Energy<DIM>*> energyTerms  — 能量项列表
│   └── 可视化相关变量
│
├── 辅助函数 (100-730 行)
│   ├── proceedOptimization()      — 推进一个时间步 ★
│   ├── updateViewerData()         — 更新可视化
│   ├── saveInfo() / saveScreenshot()  — 保存结果
│   ├── toggleOptimization()       — 开始/暂停仿真
│   ├── key_down()                 — 键盘交互
│   └── preDrawFunc() / postDrawFunc()  — 渲染回调
│
├── CLIArgs 结构体 (728-809 行)
│   └── 命令行参数解析
│
└── main() 函数 (811 行起)
    ├── 1. 解析命令行参数
    ├── 2. 加载配置文件 (config.loadFromFile)
    ├── 3. 加载网格 (.msh / .obj / .seg / .pt)
    ├── 4. 构建 Mesh 数据结构
    ├── 5. 初始化 CCD 方法
    ├── 6. 构建能量项 (NeoHookean / FixedCoRot)
    ├── 7. 创建 Optimizer
    └── 8. 启动仿真循环（GUI 或离线）
```

#### 3.3.2 核心函数 `proceedOptimization()`

这是最核心的函数（第 136–181 行），每次调用推进一个时间步：

```cpp
void proceedOptimization(int proceedNum = 1)
{
    for (int proceedI = 0; (proceedI < proceedNum) && (!converged); proceedI++) {
        // 保存当前状态
        saveInfo(...);

        // 设置收敛容差
        if (iterNum < config.tol.size()) {
            optimizer->setRelGL2Tol(config.tol[iterNum]);
        }

        // ★ 核心：调用优化器求解一个时间步
        converged = optimizer->solve(1);

        // 处理未收敛的情况
        if (converged == 2) {
            // maxIter 达到但未收敛
            converged = 0;
        }

        iterNum = optimizer->getIterNum();
    }
}
```

关键理解：
- `optimizer->solve(1)` 是整个 IPC 算法的入口——它执行一个时间步的 Newton 迭代
- 返回值 `1` = 仿真结束（所有时间步完成），`2` = 当前步未收敛，`0` = 正常
- 每个时间步内部会进行多次 Newton 迭代（通常 2–5 次）

#### 3.3.3 `main()` 函数的初始化流程

`main()` 函数从第 811 行开始，关键步骤：

**Step 1：解析命令行**（818 行）
```cpp
CLIArgs args(argc, argv);
```

支持的运行模式：
| 模式 | 值 | 含义 |
|------|-----|------|
| `gui` | 0 | GUI 模式，手动触发仿真 |
| `gui_play` | 10 | GUI 模式，自动开始仿真 |
| `gui_play_save_png` | 11 | GUI + 自动保存截图 |
| `offline` | 100 | 无头离线模式 |

**Step 2：加载配置与网格**（864–1193 行）

```cpp
// 从 .txt 配置文件加载参数
loadSucceed = !config.loadFromFile(meshFilePath);

// 遍历所有输入形状，加载网格
for (int i = 0; i < config.inputShapePaths.size(); ++i) {
    // 支持格式：
    //   .msh / .ele → 四面体体积网格 (codim=3)，参与弹性 FEM 求解
    //   .obj        → 三角面网格 (codim=2)，仅作为刚性碰撞障碍物
    //   .seg        → 线段网格 (codim=1)，仅作为刚性碰撞障碍物
    //   .pt         → 点云 (codim=0)，仅作为刚性碰撞障碍物
    // 注意：.obj/.seg/.pt 不会自动转为四面体！
    //       它们不参与弹性计算，仅提供碰撞几何。
    //       如需可变形体，必须提前用 TetGen/fTetWild 等工具生成 .msh 文件。
    // 应用平移、旋转、缩放变换
    // 设置 Dirichlet BC (位移约束) 和 Neumann BC (力约束)
}
```

**深入理解：共维度（Codimension）与对象角色**

IPC 中不同网格格式对应不同的**共维度**（codimension），决定了它们在仿真中的角色：

| 格式 | 共维度 | 角色 | 弹性计算 | 运动方式 |
|------|--------|------|----------|----------|
| `.msh` / `.ele` | 3（体积） | **可变形体** | 参与 FEM 求解 | 受力驱动（物理仿真） |
| `.obj` | 2（表面） | **刚性碰撞障碍物** | 不参与 | 由 `AnimScripter` 脚本驱动 |
| `.seg` | 1（线段） | **刚性碰撞障碍物** | 不参与 | 由 `AnimScripter` 脚本驱动 |
| `.pt` | 0（点） | **刚性碰撞障碍物** | 不参与 | 由 `AnimScripter` 脚本驱动 |

**常见误解**：`.obj` 三角面网格**不是布料**，也不会自动转为四面体。它在 IPC 中的角色是**运动预设的刚性壁/板/管**（kinematic obstacle）——类比论文 Figure 1 中压缩软体的那块板和管道壁。

碰撞检测代码（`SelfCollisionHandler.cpp`）中明确跳过两个非体积对象之间的碰撞约束：

```cpp
// 当两个碰撞对象都是 codim < 3（即非体积对象）时，跳过
if (vICoDim < 3 && mesh.vICoDim(vJ) < 3) {
    continue;  // 两个障碍物之间不产生碰撞力
}
```

这意味着碰撞力**只在体积体（codim=3）与其他对象之间**产生，障碍物之间互不干涉。

> **注意**：如果你需要模拟布料（可变形薄壳），IPC 原始代码不直接支持——布料需要薄壳力学（shell mechanics），而本仓库只实现了体积弹性。后续的 **IPC-Toolkit** 项目才扩展了对布料/薄壳的支持。

**Step 3：构建 Mesh 数据结构**（1196–1200 行）
```cpp
IPC::Mesh<DIM>* temp = new IPC::Mesh<DIM>(V, F, SF, E, UV,
    componentNodeRange, componentSFRange, componentCERange, componentCoDim,
    componentMaterial, componentLVels, componentAVels, componentInitVels,
    DirichletBCs, NeumannBCs, ...);
```

这里的参数含义：
- `V`：顶点坐标矩阵 $n \times 3$
- `F`：四面体单元 $m \times 4$
- `SF`：表面三角形（用于碰撞检测和可视化）
- `E`：共维边段（codimensional edges）
- `componentNodeRange`：多体节点范围（区分不同物体）

**深入理解：多体网格的装配过程**

IPC 将场景中**所有物体的网格拼接到同一组全局矩阵**中，通过 `componentNodeRange` 等数组记录每个物体的节点范围，从而区分不同物体。

装配流程（`main.cpp` 第 886–1113 行）：

```
初始状态：
  V  = [] (0×3)     — 空矩阵
  F  = [] (0×4)
  SF = [] (0×3)
  E  = [] (0×2)
  componentNodeRange = [0]

加载第 1 个形状 (cube.msh, 位移=(0,3,0))：
  读取 → newV (8×3), newF (12×4), newSF (24×3)
  变换 → newV 的每个顶点：p = rotate * (p · scale) + translate
  偏移 → newF += 0, newSF += 0  (第一个物体无需偏移)
  拼接 → V = [newV],  F = [newF],  SF = [newSF]
  记录 → componentNodeRange = [0, 8]
                                ↑  ↑
                              起始  第1个物体结束

加载第 2 个形状 (cube.msh, 位移=(0,1,0))：
  读取 → newV (8×3), newF (12×4), newSF (24×3)
  变换 → newV 的每个顶点应用平移/旋转/缩放
  偏移 → existVrt = 8 (当前V的行数)
         newF += 8, newSF += 8  (★ 关键：索引偏移，避免冲突)
  拼接 → V = [V; newV],  F = [F; newF],  SF = [SF; newSF]
  记录 → componentNodeRange = [0, 8, 16]
                                ↑  ↑   ↑
                              起始 物体1 物体2结束
```

对应的代码核心逻辑：

```cpp
int existVrt = (int)V.rows();  // 当前已有的顶点数

// 1. 对新网格的顶点施加几何变换
for (int i = 0; i < newV.rows(); ++i) {
    Eigen::Vector3d p = newV.row(i).transpose();
    newV.row(i) = (rotate * p.cwiseProduct(scale) + translate).transpose();
}

// 2. ★ 索引偏移：新单元的顶点编号加上已有顶点数
if (newF.rows())  newF.array()  += existVrt;
if (newSF.rows()) newSF.array() += existVrt;
if (newE.rows())  newE.array()  += existVrt;

// 3. 拼接到全局矩阵
append(V, newV);     // V 的行数增长
append(F, newF);     // F 中新增的行引用的是偏移后的全局顶点编号
append(SF, newSF);
append(E, newE);

// 4. 记录边界
componentNodeRange.emplace_back(V.rows());  // 该物体的节点范围 [上一个值, V.rows())
```

最终效果（以 `2cubesFall.txt` 为例）：

```
全局顶点矩阵 V (16×3):
  行 0–7:   第1个立方体的顶点（位移后在 y=3 附近）
  行 8–15:  第2个立方体的顶点（位移后在 y=1 附近）

全局四面体矩阵 F (24×4):
  行 0–11:  第1个立方体的四面体（顶点编号 0–7）
  行 12–23: 第2个立方体的四面体（顶点编号 8–15）  ← 已偏移！

componentNodeRange = [0, 8, 16]
  → 物体0的节点：V[0..7]
  → 物体1的节点：V[8..15]

componentSFRange = [0, 24, 48]
  → 物体0的表面三角形：SF[0..23]
  → 物体1的表面三角形：SF[24..47]
```

**为什么这样设计？** 将所有物体放入同一个全局矩阵有两大好处：
1. **统一求解**：优化器只需操作一个大向量 $x$（所有物体的顶点位置），一次 Newton 迭代同时更新所有物体
2. **自然处理多体碰撞**：碰撞检测在全局表面三角形 `SF` 上统一进行，无需区分"物体内碰撞"和"物体间碰撞"——`componentNodeRange` 仅在需要区分物体时（如施加边界条件、计算材料属性）才使用

**Step 4：初始化 CCD**（1207–1224 行）
```cpp
if (config.ccdMethod == ccd::CCDMethod::TIGHT_INCLUSION) {
    computeTightInclusionError(*temp, config.meshCollisionObjects);
}
```

根据配置选择 CCD 方法：Tight Inclusion（保守）或 FPRP（快速）。

#### 3.3.4 数据流总结

```
配置文件 (.txt)
     │
     ├─→ Config  ──→ 材料参数、时间步、摩擦系数、CCD 方法...
     │
     └─→ 网格文件 (.msh)
              │
              └─→ Mesh<3>  ──→ V, F, SF, 质量矩阵, 边界条件...
                     │
                     ├─→ Energy (NeoHookean / FixedCoRot)
                     │
                     └─→ Optimizer
                            │
                            └─→ solve(1)  ──→  每个时间步：
                                   │          1. 计算惯性预测 x̂
                                   │          2. Newton 循环：
                                   │             a. 组装 Hessian + 障碍项
                                   │             b. 解线性系统 → 搜索方向
                                   │             c. CCD 线搜索 → 安全步长
                                   │             d. 更新位置
                                   │             e. 更新约束集
                                   │          3. 更新 κ
                                   └─→  输出网格/截图
```

---

## 四、课后思考

1. **为什么罚函数法不能保证无穿透？** 从数学角度解释罚函数梯度有限性与障碍函数梯度无穷性的本质区别。

2. **仅检查终态不够**——设计一个具体场景：两个物体在时间步终态没有穿透，但中间轨迹穿过了对方。这说明了什么？

3. **浏览配置文件** `input/tutorialExamples/2cubesFall_stiffer.txt` 和 `input/tutorialExamples/2cubesFall_smallerDt.txt`，对比默认参数，理解：
   - 材料刚度如何影响变形程度？
   - 时间步大小如何影响仿真精度和稳定性？

4. **运行并对比**：分别运行 `2cubesFall.txt` 和 `2cubesFall_stiffer.txt`，观察：
   - 变形量的差异
   - Newton 迭代次数的差异
   - 运行时间的差异

---

## 五、术语表

| 术语 | 英文 | 定义 |
|------|------|------|
| 穿透 | Intersection / Penetration | 两个物体的表面互相穿过，违反物理约束 |
| 反转 | Inversion | 有限元单元的体积变为负值（$\det(\mathbf{F}) < 0$） |
| 障碍函数 | Barrier Function | 在约束边界处趋于无穷大的函数，将约束问题转化为无约束问题 |
| 增量势能 | Incremental Potential | 将时间步的运动方程转化为最小化问题的能量函数 |
| 连续碰撞检测 | Continuous Collision Detection (CCD) | 检测物体在连续运动过程中（不仅是终态）是否发生碰撞 |
| 线搜索 | Line Search | 沿搜索方向寻找合适步长的一维优化过程 |
| 接触基元对 | Contact Primitive Pair | 参与碰撞检测的基本几何元素对（点-三角形或边-边） |
| 活跃集 | Active Set | 当前距离小于阈值 $\hat{d}$ 的接触基元对集合 |

---

## 六、下节预告

**第 2 课：连续介质力学基础——变形、应变与应力**

我们将学习 IPC 背后的物理基础：如何用数学语言描述物体的变形？什么是变形梯度 $\mathbf{F}$？什么是超弹性材料？这些概念将直接对应代码中 `Energy` 模块的实现。
