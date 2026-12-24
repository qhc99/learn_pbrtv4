# Ch 07. Primitives and Intersection Acceleration — 全章无损高密度笔记

> **核心主线**：解决几何形体（`Shape`）上升至亿级面片生产场景时的两大系统级瓶颈：**① 几何与外观解耦及海量实例化内存爆炸**（通过 6 类型 `TaggedPointer` 构建 `Primitive` 组合树，引入 `16 Bytes` `SimplePrimitive` 削减 67% 图元包装开销，并以 `TransformedPrimitive / AnimatedPrimitive` 实现共享局部空间底层 BVH 的双层加速结构 TLAS/BLAS）；**② 射线求交复杂度从 $O(N)$ 降至 $O(\log N)$ 的空间索引构建与缓存友好遍历**（涵盖基于 Crofton 几何概率模型的 12 桶正反向线性扫描 SAH、30 位莫顿码基数排序 + 无锁二分位跳变的并行 HLBVH、`32 Bytes` 缓存行对齐无左指针 `LinearBVHNode` 与防 `NaN` 漏交快速平板求交，以及 `8 Bytes` 位压缩 `KdTreeAggregate` 的 $2N$ 边界扫描与区间裁剪遍历）。
> **对应源码**：[cpu/primitive.h](../pbrt-v4/src/pbrt/cpu/primitive.h) · [cpu/primitive.cpp](../pbrt-v4/src/pbrt/cpu/primitive.cpp) · [cpu/aggregates.h](../pbrt-v4/src/pbrt/cpu/aggregates.h) · [cpu/aggregates.cpp](../pbrt-v4/src/pbrt/cpu/aggregates.cpp) · [util/vecmath.h](../pbrt-v4/src/pbrt/util/vecmath.h) · [util/math.h](../pbrt-v4/src/pbrt/util/math.h) · [scene.cpp](../pbrt-v4/src/pbrt/scene.cpp)

---

## 7.1 `Primitive` 几何-材质桥接层、随机 Alpha 裁剪与双层实例化

![双层加速结构实例化架构与对象/空间划分范式对比](assets/ch07_instancing_and_bvh_vs_kdtree.png)

### 1. `SimplePrimitive` vs `GeometricPrimitive`：亿级面片下的图元内存分流
源码位置：[cpu/primitive.h (L35-L82)](../pbrt-v4/src/pbrt/cpu/primitive.h#L35) · [cpu/primitive.cpp (L19-L110)](../pbrt-v4/src/pbrt/cpu/primitive.cpp#L19) · [scene.cpp (L1432-L1438)](../pbrt-v4/src/pbrt/scene.cpp#L1432)

- **真实问题与失效症状（Why）**：
  - 第 6 章 `Shape` 仅包含纯粹几何定义；渲染器在击中表面后还需获取材质 `Material`、面光源发光体 `Light`、内外参与介质分界面 `MediumInterface` 以及镂空遮罩纹理 `alpha`。若将这些字段直接塞入 `Shape`，同一个几何网格无法以不同材质复用；
  - 反之，在 PBRT v3 中所有几何图元统一由完整 `GeometricPrimitive` 包装，包含 `Shape`、`Material`、`Light`、`MediumInterface`（内含 `inside/outside` 双指针）与 `FloatTexture alpha` 共 6 个 64 位标记指针，单对象体积达 **`48 Bytes`**。对于含 $10^8$（1 亿）个普通不透明、不发光三角形的大场景，仅外层包装器就会消耗 `4.8 GB` 内存，其中后 4 个空指针产生 `3.2 GB` 纯无效开销。
- **核心架构机制（How）**：
  1. **组合模式（Composite Pattern）与 `TaggedPointer` 静态多态**：`Primitive` 定义为涵盖 `SimplePrimitive`、`GeometricPrimitive`、`TransformedPrimitive`、`AnimatedPrimitive`、`BVHAggregate`、`KdTreeAggregate` 六种具体类型的 `TaggedPointer`（`8 Bytes`）。由于加速结构本身也是 `Primitive`，顶层加速结构（TLAS）的叶节点可直接嵌套底层加速结构（BLAS），天然构成多级场景图。
  2. **`v3 -> v4` 冷热属性剥离**：在场景构建阶段（`scene.cpp:1432`），系统检查每个形体是否具备附加属性：
     - 当满足 `!area && !mi.IsMediumTransition() && !alphaTex`（覆盖场景中 99% 以上的普通不透明几何面）时，自动分配 **`SimplePrimitive`（仅含 `Shape + Material`，`16 Bytes`）**，`Intersect` 命中后直接向 `SetIntersectionProperties` 传入空光源与空介质接口，单图元立省 `32 Bytes`（内存直降 66.7%）；
     - 仅当图元同时充当面光源、介质边界或携带 `alpha` 镂空贴图时，才分配完整 **`GeometricPrimitive`（`48 Bytes`）**。

| `Primitive` 具体类型 | `sizeof` 字节数 | 内部核心成员 | 适用场景与构建期自动选型边界 |
| :--- | :--- | :--- | :--- |
| `SimplePrimitive` (`v4` 新增) | `16 Bytes` | `Shape` + `Material` | 不发光、无内外介质跳变、无 `alpha` 遮罩的常规几何体（占比 >99%） |
| `GeometricPrimitive` | `48 Bytes` | `Shape` + `Material` + `Light` + `MediumInterface` + `FloatTexture alpha` | 面光源几何体、烟雾/水体介质边界面、树叶/铁丝网镂空贴图面片 |
| `TransformedPrimitive` | `16 Bytes` | `Primitive` (常指向共享 BLAS) + `const Transform *renderFromPrimitive` | 静态刚体/仿射实例化（变换矩阵在变换池驻留去重，实例本身仅占双指针） |
| `AnimatedPrimitive` | `208 Bytes` | `Primitive` + 值语义 `AnimatedTransform` | 具备帧间刚体/仿射关键帧插值运动模糊的动态实例 |

---

### 2. 确定性空间哈希随机 Alpha 裁剪（Stochastic Alpha Testing）
源码位置：[cpu/primitive.cpp (L56-L84)](../pbrt-v4/src/pbrt/cpu/primitive.cpp#L56)

- **真实问题与失效症状（Why）**：
  - 植被叶片与镂空织物常采用低多边形面片配合 `alpha` 纹理裁剪。当纹理经过滤波在边缘处产生 $0 < \alpha < 1$ 的半透明过渡值时，若用固定阈值（如 $\alpha < 0.5$ 丢弃）会导致严重边缘锯齿；
  - 若改用蒙特卡洛随机丢弃，却在 `Primitive::Intersect` 内部调用 `Sampler` 抽取随机数，会产生两类系统性故障：① 求交接口本身不携带 `Sampler`，且一条射线在 BVH 遍历中碰到的候选包围盒数量随视角剧烈波动，中途消耗样本会彻底打乱后续路径追踪在 Sobol/Halton 低差异序列上的**样本维度对齐**；② 若阴影遮挡快路径 `IntersectP` 直接调用底层 `shape.IntersectP` 跳过 `alpha` 评估，镂空树叶会投射出完全不透光的实心矩形黑影。
- **核心几何与统计机制（How）**：
  - 前置符号定义：记当前交点处纹理评估得到的透明度为 $a = \alpha(\mathbf{p}_{\mathrm{hit}}) \in [0, 1]$，入射射线为 $\mathbf{r} = (\mathbf{o}, \mathbf{d})$，命中参数为 $t_{\mathrm{hit}}$，无符号整数转 $[0,1)$ 浮点哈希算子为 $H(\cdot)$。
  1. **零样本消耗确定性伪随机判据**：当 $a < 1$ 时，计算：
     $$u = \begin{cases} 1, & a \le 0 \\ \operatorname{HashFloat}(\mathbf{o},\ \mathbf{d},\ t_{\mathrm{hit}}), & 0 < a < 1 \end{cases}$$
     若 $u > a$，判定本次交点被透明镂空穿透。
  2. **同图元偏移续追与距离还原**：一旦判定穿透，绝不能简单返回“未命中”——若当前 `Shape` 是双面闭合的球体、圆柱或自交双线性面片，射线穿透前表面后仍可能击中**同一形体的后表面**。因此源码调用 `rNext = si->intr.SpawnRay(r.d)`（利用第 6.8 节 `pError` 法向逃逸偏移起点防止在原表面原地自交），递归调用**当前 `GeometricPrimitive` 自身**的 `this->Intersect(rNext, tMax - si->tHit)`，并在命中后表面时执行 `siNext->tHit += si->tHit` 还原相对原始起点 $\mathbf{o}$ 的总参数距离；若当前图元无后续交点则返回空，交由上层 BVH 继续测试其余图元。
  3. **阴影快路径一致性委托**：`GeometricPrimitive::IntersectP`（`primitive.cpp:79-84`）严格特判 `if (alpha) return Intersect(r, tMax).has_value();`，确保存在遮罩时阴影测试与主射线执行完全相同的 UV 求解与纹理哈希裁剪。
- **实际工程决策与代码审计判据**：
  - **二值掩膜与半透明随机性的视角行为边界**：当 $a \in \{0, 1\}$（二值硬裁剪贴图）时，`a <= 0` 恒穿透、`a >= 1` 不进分支恒命中，主射线与任意方向发射的阴影射线 100% 几何一致；当 $0 < a < 1$ 时，由于哈希输入是射线参数 $(\mathbf{o}, \mathbf{d}, t_{\mathrm{hit}})$ 而非表面三维坐标，**同一条射线重复求交绝对确定**，但从不同起点射向同一半透明点的相机射线与阴影射线各自构成通过概率为 $1-a$ 的独立伯努利试验——其期望透射率严格等于 $(1-a)$（统计无偏），而无需承担三维浮点坐标哈希因数值抖动产生摩尔纹的代价。
  - **续追距离上限防越界**：递归调用时必须传入缩减后的 `tMax - si->tHit` 而非原始 `tMax`；若误传原始 `tMax`，穿透镂空面后的续追射线将越过阴影光源终点误击光源背后的遮挡物，造成错误阴影。

---

### 3. 双层加速结构实例化（TLAS / BLAS）：`TransformedPrimitive` 与 `AnimatedPrimitive`
源码位置：[cpu/primitive.h (L85-L119)](../pbrt-v4/src/pbrt/cpu/primitive.h#L85) · [cpu/primitive.cpp (L111-L158)](../pbrt-v4/src/pbrt/cpu/primitive.cpp#L111)

- **真实问题与失效症状（Why）**：
  森林场景含 50,000 棵树，源自 5 种单棵含 $2\times 10^6$ 个三角形的植物高模。若将所有实例顶点变换至渲染空间展开存储，总面片数高达 $10^{11}$（1000 亿），内存占用超 TB 级而直接崩溃。
- **核心几何变换机制（How）**：
  1. **底层共享与顶层封装（图 a）**：每种高模在自身局部坐标系下仅构建 **1 棵底层 `BVHAggregate`（BLAS）**；场景中每棵树仅创建一个 `16 Bytes` 的 `TransformedPrimitive`，内部持有指向该共享 BLAS 的 `Primitive` 句柄与指向变换池（`TransformCache`）中 `renderFromPrimitive` 矩阵 $\mathbf{M}$ 的指针。50,000 个实例封装器连同顶层 `BVHAggregate`（TLAS）总共仅额外消耗约 `2.4 MB` 内存。
  2. **射线逆变换求交与微分几何正变换还原**：
     - `TransformedPrimitive::Intersect(r, tMax)` 调用 `Ray ray = renderFromPrimitive->ApplyInverse(r, &tMax)` 将渲染空间射线变换入实例局部空间（对 `AnimatedPrimitive`，先按射线时间戳 `r.time` 极分解插值出瞬时矩阵 $\mathbf{M}(t)$，其构建期包围盒则调用第 3.10 节导数求根 `MotionBounds` 包络全快门轨迹）；
     - 在局部空间 BLAS 求交命中后，执行 `si->intr = (*renderFromPrimitive)(si->intr)`，将局部交点坐标、`pError` 误差盒、偏导切向量与法线（按逆转置矩阵 $\mathbf{M}^{-\top}$）统一映射回渲染空间。
- **代码审计高频静默缺陷（Code Audit Pitfalls）**：
  1. **非刚体缩放实例遗漏 `&tMax` 同步缩放（致命截断/穿透 Bug）**：
     - 当实例变换 $\mathbf{M}$ 含非单位缩放（例如将局部树模型放大 10 倍）时，`ApplyInverse` 算出的局部射线方向 $\mathbf{d}_{\mathrm{local}} = \mathbf{M}^{-1}\mathbf{d}$ **故意不归一化**，从而维持局部空间参数 $t$ 与渲染空间参数 $t$ 数值相等；
     - **但若自定义实现或 LLM 生成代码在逆变换后手动对 $\mathbf{d}_{\mathrm{local}}$ 做了 `Normalize()`，却忘记按相同比例缩放传入的 `tMax` 并在返回时反缩放 `si->tHit`**（或者在 `ApplyInverse` 因起点 `OffsetRayOrigin` 裁剪微调时未传入 `&tMax` 指针），会导致阴影射线提前截断漏光，以及 TLAS 多实例近远排序错乱。
  2. **非均匀缩放破坏着色法线半球一致性**：源码在正变换 `SurfaceInteraction` 后强制断言 `CHECK_GE(Dot(si->intr.n, si->intr.shading.n), 0)`（`primitive.cpp:123`），审计自定义变换代码时须确保几何法线与插值着色法线均使用逆转置变换，防止极端切变将两者翻折至相反半球。
  3. **`v3 -> v4` CPU 与 GPU 实例化分治架构**：上述 `Primitive` 组合树仅位于 `src/pbrt/cpu/`；在第 15 章 GPU Wavefront 渲染管线中，软件 `BVHAggregate` 与 `TransformedPrimitive` 被完全替换为 NVIDIA OptiX 硬件光线追踪管线的 **GAS（Geometry Acceleration Structure，对应 BLAS）+ IAS（Instance Acceleration Structure，对应 TLAS）** 双层硬件加速结构，由 RT Core 固化电路直接执行射线逆变换与平板遍历。

---

## 7.2 `Aggregate` 加速结构抽象：对象划分（BVH）vs 空间划分（Kd-Tree）

- **真实问题与失效症状（Why）**：
  无空间索引时，每条射线需与场景全部 $N$ 个图元逐一求交，时间复杂度 $O(N)$；百万面片场景在 $1920\times 1080 \times 256\text{ spp}$ 路径追踪（约 $3\times 10^9$ 条射线）下需要 $3\times 10^{15}$ 次求交测试，单帧耗时数周。加速结构通过层次化剪枝将单射线期望求交次数压至 $O(\log N)$，工业界围绕**“切分图元集合”**还是**“切分三维空间”**演化出两大正交范式（见上图 b）。
- **核心几何机制与系统权衡（How & Actionable Selection）**：
  1. **对象划分（Object Subdivision —— BVH 包围体层次结构）**：
     - **核心不变量**：递归将**图元集合**划分为互不相交的子集，再分别计算包裹各子集的紧致轴对齐包围盒（AABB）。**每个图元全局仅在唯一叶节点中出现一次**，整棵二叉树节点总数严格有上界 $\le 2N - 1$，内存开销在构建前完全确定；
     - **代价**：左右子节点的 AABB 在三维空间中**允许互相重叠**——当射线穿过重叠区时必须把两个子节点都遍历一遍，且即便在近侧子节点命中了图元，只要命中的 $t_{\mathrm{hit}}$ 仍大于远侧兄弟节点 AABB 的入射参数 $t_{\min}$，就无法提前终止，仍须继续检查远侧兄弟节点。
  2. **空间划分（Spatial Subdivision —— Kd-Tree / BSP）**：
     - **核心不变量**：递归用轴对齐超平面将**三维空间本身**切分为严格互不重叠的两个半空间。射线可按空间先后顺序**严格由近及远遍历**：一旦在前序子空间内命中图元且交点落在该子空间边界内（`rayTMax < nextNode.tMin`），遍历**立即全局终止**，无需触碰后方任何节点；
     - **代价**：任何横跨分割平面的图元（如图 b 右侧红色大三角形）必须**同时复制引用至左右两个子节点**，最坏情况下图元引用数与构建内存呈超线性膨胀，构建耗时高出 BVH 数倍至十余倍，且动态变形几何无法原地更新包围盒（Refit）。

| 架构评估维度 | `BVHAggregate`（对象划分，PBRT v4 默认首选） | `KdTreeAggregate`（空间划分，对照基准） |
| :--- | :--- | :--- |
| 图元归属与内存上界 | 每个图元唯一归属单叶节点；节点数严格不超过 `2N - 1`，内存完全可控 | 跨分割面图元被多处重复引用；总叶引用数无紧致常数上界，内存占用偏大 |
| 空间重叠与提前退出 | 兄弟 AABB 可重叠；命中后只能收缩 `tMax` 剪枝更远盒子，重叠区仍需双访 | 半空间严格互斥；严格由近及远访问，满足 `rayTMax < tMin` 即刻全局终止 |
| 构建速度与并行性 | 快（分桶 SAH 为 `O(N log N)`，莫顿码 HLBVH 接近 `O(N)` 且高度无锁并行） | 慢（每层 `2N` 边界事件排序扫描，PBRT 实现为单线程递归构建） |
| 数值稳健性（零漏交） | AABB 直接由图元顶点极值并集生成，配合 `1 + 2*gamma(3)` 平板膨胀极度稳健 | 平面裁剪参数 `tSplit` 对共面零厚度轴对齐三角形极度敏感，易因序关系错误漏面 |
| GPU 硬件加速亲和性 | 现代 GPU RT Core（OptiX / DXR / Vulkan RT）原生硬件固化加速 BVH 遍历 | 无主流商用 GPU 硬件固定功能单元支持，寄存器与栈状态开销高 |

> **工程选型结论**：在一切现代生产环境（CPU 离线渲染、动态变形网格、GPU 光线追踪）中，**无条件首选 BVH**（静态高质渲染用 Binned SAH，亿级面片或每帧重建动态几何用 HLBVH）；Kd-Tree 仅在纯静态、几何高度规整且单次图元求交开销极高但构建时间完全不敏感的特定学术基准测试中保留参考价值。

---

## 7.3 `BVHAggregate`：分桶 SAH、莫顿码 HLBVH 与 32 字节无指针遍历

### 1. 构建期内存模型与两道退化几何防死循环护栏
源码位置：[cpu/aggregates.cpp (L137-L266)](../pbrt-v4/src/pbrt/cpu/aggregates.cpp#L137) · [util/vecmath.h (L1306-L1330)](../pbrt-v4/src/pbrt/util/vecmath.h#L1306)

![同质心几何成因、缺失护栏时的 SAH 爆栈链路与 HLBVH 量化坍缩溢出](assets/ch07_cocentric_aabb_pitfall.png)

- **真实问题与失效症状（Why）**：
  多线程递归建树期间频繁分配数千万个指针式临时节点 `BVHBuildNode`，若走全局堆分配器（`new/malloc`）会引发严重的多核锁竞争与内存碎片；此外，生产场景普遍存在大量**不同图元共享同一个 AABB 中心点（同质心）**的几何构型——例如轴对齐矩形沿对角线剖分的两个三角形（各自几何重心不同，但 AABB 均为整张矩形，中心 100% 重合）、双层玻璃/双面贴花、十字交叉植被广告牌以及同心多层壳体（如上图 a）。若分割逻辑在质心完全重合且 $N > \mathrm{maxPrimsInNode}$ 时未能优雅退出或强制均分，将恒产生 `(N, 0)` 空切分，导致递归无限深入直至爆栈崩溃（Stack Overflow）。
- **核心架构与防护机制（How & Code Audit）**：
  1. **线程局部单调内存池（`ThreadLocal<Allocator>`）+ 叶图元连续重排（`orderedPrims`）**：
     - 每个工作线程持有独立的 `pstd::pmr::monotonic_buffer_resource` 线性指针碰撞分配器（`aggregates.cpp:157-164`），建树期零锁分配 `BVHBuildNode`；拍平为紧凑 `LinearBVHNode[]` 数组后，随栈帧析构一次性整块回收全部临时节点内存；
     - 建立叶子节点时，通过 `std::atomic<int> orderedPrimsOffset` 原子申请连续槽位（`fetch_add(n)`），将同一叶节点的图元紧凑排列进 `orderedPrims` 并最终 `primitives.swap(orderedPrims)`——使叶节点仅需记录 `firstPrimOffset` 与 `nPrimitives` 即可顺序预取，省去二级索引数组。
  2. **代码审计必查的两道死循环护栏**：
     - **护栏一（同质心早退，`aggregates.cpp:229`）**：选定质心包围盒跨度最大的主轴 `dim = centroidBounds.MaxDimension()` 后，立即检查 `if (centroidBounds.pMax[dim] == centroidBounds.pMin[dim])`（最大跨度轴为 0 意味着三维质心全部坍缩于单点 $\mathbf{c}^*$）。若缺失此护栏（见上图 b）：`Bounds3::Offset` 跳过除法返回 `0`，所有 $N$ 个图元全部落入 `buckets[0]`；尽管 `minCost > leafCost`，但因 $N > \mathrm{maxPrimsInNode}$ 仍强制进入 `std::partition`，谓词 `b <= 0` 对所有图元恒为真，切出左子树 $N$ 个、右子树 $0$ 个图元的死循环。PBRT v4 检出该条件后**直接放弃空间划分，将全部 $N$ 个图元打包为单个叶节点返回**（注意：当极端资产出现 $N \ge 65536$ 个同心图元时，单叶打包会溢出 `LinearBVHNode::nPrimitives` 的 `uint16_t` 上界，工业级渲染器在 $N > \mathrm{maxPrimsInNode}$ 且同质心时应改按数组下标 `mid = N / 2` 对半硬切）。
     - **护栏二（`Middle` 中点切分失败直落 `EqualCounts`，`aggregates.cpp:242-254`）**：`SplitMethod::Middle` 取轴中点 `pmid` 调用 `std::partition`；当浮点舍入使全部质心满足 `c >= pmid` 导致 `midIter == begin || midIter == end` 时，源码**故意不执行 `break`，直接顺延落入（Fall-through）下一个 `case SplitMethod::EqualCounts`**，用 `std::nth_element` 强制对半切分，彻底根除空子集递归。

---

### 2. 表面积启发式（SAH）几何概率模型与 `v4` 正反向 $O(B)$ 线性扫描
源码位置：[cpu/aggregates.cpp (L267-L379)](../pbrt-v4/src/pbrt/cpu/aggregates.cpp#L267)

![12 桶均匀质心投影与正反向线性扫描计算的 11 个候选切分面 SAH 代价曲线](assets/ch07_sah_binning_and_cost_curve.png)

- **真实问题与失效症状（Why）**：
  如上图 (a) 所示，假设左侧聚集 16 个微小高密碎片，中间隔着宽阔空白走廊，右侧散布 4 个大面片：
  - 若采用 **`EqualCounts`（等数量切分）**，分割线强行劈开左侧密集簇，导致右侧子节点不得不把右侧 4 个大面片与左侧剩余碎片一起包进一个横跨整个空白走廊的巨型 AABB——任何穿过中间空白走廊的射线都会误击该巨型盒子并被迫做昂贵求交；
  - 若采用 **`Middle`（几何中点切分）**，分割线悬停在走廊中央，虽分开了左右两侧，但在更复杂的非对称分布下无法贴紧几何簇边界最大化剥离空白区。
  我们需要一个在建树期直接最小化**“随机射线期望求交总耗时”**的概率目标函数。
- **核心几何概率机制与结论级公式（How）**：
  - 前置符号定义：记父节点凸包围盒为 $A$，表面积为 $S(A)$；候选切分 $s_i$ 将图元划分为左子集（含 $N_{\mathrm{below}}(i)$ 个图元，包围盒 $B_{\mathrm{below}}(i)$）与右子集（含 $N_{\mathrm{above}}(i)$ 个图元，包围盒 $B_{\mathrm{above}}(i)$）；单次节点遍历开销为 $C_{\mathrm{trav}}$，单次图元求交开销为 $C_{\mathrm{isect}}$。
  1. **Crofton 积分几何定理（凸体条件击中概率）**：对于空间中均匀各向同性分布的随机直线（无穷远包围球均匀采样弦），在已知直线击中外部凸体 $A$ 的条件下，该直线同时击中内部凸子体 $B \subseteq A$ 的条件概率**严格等于两者表面积之比**（与体积无关）：
     $$P(\text{hit } B \mid \text{hit } A) = \frac{S(B)}{S(A)}$$
  2. **PBRT v4 归一化分桶 SAH 代价方程**：
     PBRT 将单个图元求交代价归一化为单位基准 $C_{\mathrm{isect}} = 1$，设内部节点平板测试开销 $C_{\mathrm{trav}} = \frac{1}{2}$；不切分直接建立叶节点的基准代价为 $\mathrm{leafCost} = N$，在桶 $i \in \{0, \dots, B-2\}$ 右侧切分的期望代价为：
     $$C(s_i) = \frac{1}{2} + \frac{N_{\mathrm{below}}(i)\,S\big(B_{\mathrm{below}}(i)\big) + N_{\mathrm{above}}(i)\,S\big(B_{\mathrm{above}}(i)\big)}{S(A)}$$
     如上图 (b) 实测曲线所示，当切分点恰好贴紧左侧密集簇右缘（`B2|B3`）时，左右子盒总表面积骤降，空白走廊被彻底暴露给父级排除，$\min C(s_i) \ll N$。
  3. **`v3 -> v4` 算法复杂度优化（双趟前缀/后缀扫描取代 $O(B^2)$ 嵌套循环，`aggregates.cpp:292-312`）**：
     - 沿主轴 `dim` 将 `centroidBounds` 均分为 `nBuckets = 12` 个桶；每个图元按质心相对偏移 `b = nBuckets * centroidBounds.Offset(c)[dim]` 投桶（**边界特判**：质心恰落在右端点 `Offset == 1.0` 时 `b == 12`，必须夹紧为 `b = nBuckets - 1 = 11` 防数组越界）；
     - 针对 `nSplits = 11` 个候选切分面，PBRT v4 先做**一趟正向扫描**（$i = 0 \to 10$）递推累加前缀盒 `boundBelow` 与 `countBelow` 写入 `costs[i]`，再做**一趟反向扫描**（$i = 11 \to 1$）递推累加后缀盒 `boundAbove` 与 `countAbove` 叠加至 `costs[i - 1]`，以严格 $O(B)$ 线性时间求得全局最优桶 `minCostSplitBucket`；
     - **停止切分判据**：仅当 `bvhPrimitives.size() > maxPrimsInNode || minCost < leafCost` 时执行 `std::partition` 递归，否则直接原地建叶节点（工厂函数 `BVHAggregate::Create` 默认传入 `maxPrimsInNode = 4`，构造函数上限夹紧为 `255`）；当子树图元数 `> 128 * 1024` 时启动 `ParallelFor(0, 2, ...)` 双路任务并行递归（`aggregates.cpp:355`）。

---

### 3. 层次线性包围盒（HLBVH）：30 位莫顿曲线分簇与无锁并行建树
源码位置：[cpu/aggregates.cpp (L47-L85, L382-L492, L626-L702)](../pbrt-v4/src/pbrt/cpu/aggregates.cpp#L47) · [util/math.h (L98-L120)](../pbrt-v4/src/pbrt/util/math.h#L98)

![HLBVH 莫顿编码空间分簇与 32 字节缓存行对齐线性节点布局](assets/ch07_hlbvh_morton_and_linear_node.png)

- **真实问题与失效症状（Why）**：
  自顶向下 SAH 在树的前几层（如根节点含 $10^8$ 个图元时）必须先由少数线程反复遍历整块数 GB 的图元数组做分桶与 `std::partition`，受限于内存带宽墙，多核 CPU 与 GPU 在建树初期处于严重饥饿状态，难以支撑亿级几何快速加载或每帧变形网格重建。
- **核心空间填充曲线机制（How，见上图 a）**：
  1. **`3 × 10 bit` 莫顿码（Morton Code / Z-Order Curve）位交错编码**：
     - 并行将每个图元质心在全局质心盒内的归一化坐标 $[0, 1]^3$ 乘以 $2^{10} = 1024$ 量化为 10 位整数（`LeftShift3` 特判 `if (x == 1024) --x;` 夹紧上界至 `1023`）；
     - 利用 4 步二分位扩张掩码将 10 位整数每隔 2 位摊开，按 `(LeftShift3(z) << 2) | (LeftShift3(y) << 1) | LeftShift3(x)` 交错拼接为 **30 位莫顿码** $m \in [0, 2^{30}-1]$：莫顿码相邻的图元在三维空间中天然沿 Z 字形分形曲线高度聚拢，且最高位至最低位依次对应空间沿 **Z（位 29）$\to$ Y（位 28）$\to$ X（位 27）$\to \cdots$** 的递归二分。
  2. **5 趟确定性 LSD 基数排序（`RadixSort`，`aggregates.cpp:47-85`）**：
     每次取 `bitsPerPass = 6` 位（$2^6 = 64$ 个计数桶），在原数组与临时乒乓缓冲区之间做 $30 / 6 = 5$ 趟线性扫描，无比较分支、严格 $O(N)$ 完成全图元空间排序。
  3. **两级混合并行建树（下层无锁 LBVH Treelets + 上层 SAH）**：
     - **空间体素分簇**：扫描排好序的莫顿数组，利用高 12 位掩码 `mask = 0b00111111111111000000000000000000`（对应每个轴高 4 位，即空间均匀划分为 $16^3 = 4096$ 个粗体素）将共享相同高 12 位前缀的连续区间切分为独立的 `LBVHTreelet`，并为其预先一次性分配上界 `2 * nPrimitives - 1` 个节点槽位；
     - **下层多线程无锁 `emitLBVH`（`aggregates.cpp:436-492`）**：对所有 Treelet 启动 `ParallelFor` 并行建树，从第 `firstBitIndex = 29 - 12 = 17` 位向第 `0` 位递归：
       - 若当前区间首尾图元在该位值相同（`(m[0] & mask) == (m[n-1] & mask)`），直接跳过该层测试 `bitIndex - 1`（零空节点浪费）；
       - 否则由于数组已按莫顿码升序排列，该位必在区间内单调从 `0` 跳变为 `1`，调用二分查找 `FindInterval` 在 $O(\log n)$ 时间内精确定位跳变点 `splitOffset`，按 `axis = bitIndex % 3`（`0->X, 1->Y, 2->Z`）一分为二；
     - **上层 `buildUpperSAH`（`aggregates.cpp:626-702`）**：纯莫顿中点切分在粗尺度上不感知大跨度空白走廊，因此收集所有已建好的数千个 `LBVHTreelet` 根节点，在顶层运行 12 桶分桶 SAH 将它们组装成高质量顶层树（此处遍历代价系数降为 `0.125f`，因为遍历一个顶层节点的代价远小于其下方整棵 Treelet 子树的求交代价）。
- **源码边界深度审计（`buildUpperSAH` 单调分离不变量 vs `emitLBVH` 量化同质心 `uint16_t` 溢出）**：
  1. **为什么 `buildUpperSAH`（`aggregates.cpp:652`）的 `CHECK_NE` 在正常有限浮点坐标下不会触发**：官方源码在此处留有 `// FIXME` 与 `CHECK_NE(centroidBounds.pMax[dim], centroidBounds.pMin[dim])`。由代数单调性可严格证明：任意两个不同的 12 位莫顿 `LBVHTreelet` $U \neq V$ 必在至少一个坐标轴 $d$ 上分属不同粗体素（设 $\forall i \in U, \forall j \in V,\ c_{i,d} < c_{j,d}$）；在 $U$ 中取达到右极值 $B_U = \max_{i\in U} p_{\max,i,d}$ 的图元 $j^*$，因并集左界 $A_U \le p_{\min,j^*,d}$ 且 IEEE 754 浮点加法保单调，必有外包盒中心 $C_{U,d} = \frac{1}{2}(A_U + B_U) \le c_{j^*,d} < c_{k^*,d} \le C_{V,d}$，故不同 Treelet 的外包 AABB 中心在分界轴上严格分离。
  2. **HLBVH 真正的生产级隐患——大场景微小高模“量化同质心”溢出（`aggregates.cpp:443, 500`）**：HLBVH 将全局场景按每轴 $2^{10} = 1024$ 格均匀量化。若在 $10\,\mathrm{km}$ 大地形中放置一块含 $80,000$ 个三角形的 $5\,\mathrm{cm}$ 精细怀表，单格莫顿体素宽达 $9.76\,\mathrm{m}$，整块怀表的 $80,000$ 个三角形将量化为**完全相同的 30 位莫顿码**；`emitLBVH` 一路递归跳过 30 层至 `bitIndex == -1` 后，直接生成 `nPrimitives = 80,000` 的巨型单叶节点，在 `flattenBVH` 中触发 `CHECK_LT(node->nPrimitives, 65536)` 崩溃（Release 模式下 `uint16_t` 静默截断回绕丢失 65,536 个面片）。工业级修复同样是在 `bitIndex == -1 && nPrimitives > maxPrimsInNode` 时改按数组下标 `nPrimitives / 2` 对半切分。

---

### 4. `32 Bytes` 缓存行对齐线性节点与无分支防 `NaN` 快速平板遍历
源码位置：[cpu/aggregates.cpp (L126-L135, L494-L620)](../pbrt-v4/src/pbrt/cpu/aggregates.cpp#L126) · [util/vecmath.h (L1573-L1607)](../pbrt-v4/src/pbrt/util/vecmath.h#L1573)

- **真实问题与失效症状（Why）**：
  求交阶段 70% 以上的耗时花费在遍历加速结构节点产生的内存延迟（Memory Stall）。若直接遍历指针式 `BVHBuildNode`（含 24B 包围盒 + 两个 8B 子指针 + 3 个 4B 整型 $\approx 56\text{ B}$ 且地址散乱），每次顺指针跳转都会触发 L1/L2 Cache Miss；同时，常规射线-AABB 平板求交每次包含 6 次浮点除法与方向正负分支预测，且当射线平行并贴在包围盒边界面上时会产生 IEEE 754 `0 * Inf = NaN` 导致静默漏交。
- **核心硬件亲和与数值稳健机制（How，见上图 b）**：
  1. **`alignas(32) LinearBVHNode` 精确 32 字节布局（单条 64B CPU 缓存行恰好容纳 2 个节点）**：
     - `Bounds3f bounds`（`24 Bytes`）+ `union { int primitivesOffset; int secondChildOffset; }`（`4 Bytes`）+ `uint16_t nPrimitives`（`2 Bytes`，`0` 标识内部节点，`> 0` 标识叶节点）+ `uint8_t axis`（`1 Byte`，记录构建期分割轴 `0/1/2`）+ `1 Byte` 尾部对齐填充 = **`32 Bytes`**；
     - **DFS 前序线性拍平省去左孩子指针（`flattenBVH`）**：按深度优先前序顺序写入数组后，任意内部节点 `idx` 的**第一个（左）子节点恒紧邻存放于 `idx + 1`**，无需消耗 4 字节存储左指针，且访问完父节点后左子节点大概率已在同一或相邻缓存行就绪；`union` 仅需存储右子树的数组下标 `secondChildOffset`。
  2. **预计算倒数无分支且防 `NaN` 漏交的 5 参数 `Bounds3::IntersectP`（`vecmath.h:1573-1607`）**：
     - 遍历入口处每条射线仅做 **1 次**倒数预计算 $\mathbf{d}_{\mathrm{inv}} = (1/d_x, 1/d_y, 1/d_z)$ 与方向符号布尔索引 `dirIsNeg[3] = {invDir.x < 0, invDir.y < 0, invDir.z < 0}`；
     - 在每个节点内通过下标直接取近远平面：`tMin = (bounds[dirIsNeg[0]].x - o.x) * invDir.x`，**全程零浮点除法、零方向符号 `if` 分支**；
     - **`1 + 2 * gamma(3)` 舍入膨胀与 IEEE 754 `NaN` 安全比较序**：对所有远端出射参数执行 `tMax *= 1 + 2 * gamma(3)`（第 3.7 / 6.8 节证明该因子严格覆盖减法与乘法累积浮点误差上界，杜绝擦边射线漏交）；更关键的是区间失配判据写作 `if (tMin > tyMax || tyMin > tMax) return false;`——当射线平行且恰好躺在某平板平面上时，分子 `bounds - o == 0` 乘以 `invDir == Inf` 产生 `NaN`，而 IEEE 754 规定**任何涉及 `NaN` 的大于比较（`>`）结果恒为 `false`**，从而保证擦面平行射线绝不会被误判丢弃。
  3. **方向自适应近侧优先遍历（Front-to-Back Heuristic）与动态 `tMax` 收缩**：
     - 维护固定大小栈 `int nodesToVisit[64]`（足以支撑深度 $\le 64$ 的非退化树）；
     - 击中内部节点时读取 `dirIsNeg[node->axis]`：若射线沿分割轴正向传播（`dirIsNeg == 0`），则坐标较小的左孩子 `currentNodeIndex + 1` 更靠近射线起点，立即前进访问左孩子并将远侧 `secondChildOffset` 压栈；若反向传播（`dirIsNeg == 1`），则反过来**优先跳往 `secondChildOffset` 并将 `currentNodeIndex + 1` 压栈**；
     - 每次叶节点图元命中立即更新收缩 `tMax = si->tHit`，使栈中后续弹出的远侧节点在 `Bounds3::IntersectP` 入口处因 `tMin >= tMax` 被整棵剪枝；阴影遮挡 `BVHAggregate::IntersectP` 则在命中任意首个有效遮挡图元时**即刻 `return true` 短路退出**。

---

## 7.4 `KdTreeAggregate`：8 字节位压缩节点、$2N$ 边界扫描与区间裁剪遍历

源码位置：[cpu/aggregates.h (L74-L105)](../pbrt-v4/src/pbrt/cpu/aggregates.h#L74) · [cpu/aggregates.cpp (L735-L1165)](../pbrt-v4/src/pbrt/cpu/aggregates.cpp#L735)

- **真实问题与失效症状（Why）**：
  空间划分树因跨面图元复制导致节点总数远多于 BVH（可达图元数的数倍），若单节点仍占 32 字节会严重挤占高速缓存；同时，Kd-Tree 子空间本身即为轴对齐长方体，无需在每个节点内重复存储 24 字节的 `Bounds3f`，而只需存储 **1 个分割面标量位置 `split`** 并在遍历时动态裁剪射线参数区间 $[t_{\min}, t_{\max}]$。
- **核心压缩结构、扫描构建与遍历机制（How）**：
  1. **`alignas(8) KdTreeNode` 极致 8 字节位域打包（单条 64B 缓存行容纳 8 个节点，`aggregates.cpp:742-768`）**：
     - 前 4 字节为 `union { Float split; int onePrimitiveIndex; int primitiveIndicesOffset; }`；
     - 后 4 字节 `uint32_t flags`：低 2 位（`flags & 3`）编码节点类型——`0, 1, 2` 分别代表 X/Y/Z 轴分割内部节点，`3` 代表叶节点；高 30 位（`flags >> 2`）在内部节点中存储右孩子下标 `aboveChild`（左孩子同样固定位于 `node + 1`），在叶节点中存储 `nPrimitives`；
     - **单图元叶节点内联优化**：当叶节点仅含 1 个图元（`maxPrims` 默认为 `1`）时，直接把图元下标存入 `onePrimitiveIndex`，完全省去向外部 `primitiveIndices` 数组的间接寻址。
  2. **$2N$ `BoundEdge` 精确扫描线 SAH 构建与三项启发式调节（`aggregates.cpp:855-975`）**：
     - 最大递归深度经验上界设为 $D_{\max} = \operatorname{round}(8 + 1.3\lfloor\log_2 N\rfloor)$；
     - 不同于 BVH 的 12 桶近似，Kd-Tree 沿主轴提取所有 $N$ 个图元包围盒的起止端点构成 $2N$ 个 `BoundEdge(t, primNum, EdgeType)` 并按 `(t, type)` 升序排序；扫描过程中动态维护分割面两侧精确图元数（遇 `End` 先 `--nAbove`，评估严格位于 `nodeBounds` 内部的切分代价，遇 `Start` 再 `++nBelow`）：
       $$C_{\mathrm{kd}}(t_{\mathrm{edge}}) = C_{\mathrm{trav}} + C_{\mathrm{isect}}\,(1 - b_{\mathrm{empty}})\,\frac{N_{\mathrm{below}}\,S(B_{\mathrm{below}}) + N_{\mathrm{above}}\,S(B_{\mathrm{above}})}{S(A)}$$
     - **`emptyBonus` 空空间剥离奖励**（默认 $b_{\mathrm{empty}} = 0.5$，当 $N_{\mathrm{below}}=0$ 或 $N_{\mathrm{above}}=0$ 时激活，否则为 $0$）：主动鼓励贴着几何外缘切出大片完全不含图元的空叶节点，使射线零求交直接飞跃空白区；
     - **换轴重试与 `badRefines` 容忍机制**：若最长轴所有边界均贴在 `nodeBounds` 外壁导致 `bestAxis == -1`，循环尝试另外两个坐标轴（`retries < 2`）；即便单步最优切分代价略高于 `leafCost`（常见于需要连切两刀才能剥离出空盒子），只要未达到 `bestCost > 4 * leafCost && nPrimitives < 16`，允许在一条递归链上最多容忍 **`badRefines == 3`** 次局部劣质切分以换取深层全局收益（工厂函数 `Create` 默认 $C_{\mathrm{isect}} = 5, C_{\mathrm{trav}} = 1$）。
  3. **参数区间 $[t_{\min}, t_{\max}]$ 三分支裁剪遍历（`aggregates.cpp:977-1065`）**：
     先与根节点总包围盒求交初始化射线有效区间 $[t_{\min}, t_{\max}]$；每到内部节点计算射线与分割平面的交点参数 $t_{\mathrm{split}} = (\mathrm{split} - o_{\mathrm{axis}}) \cdot d_{\mathrm{inv, axis}}$，并根据起点位于分割面哪一侧确定近侧 `firstChild` 与远侧 `secondChild`：
     - 若 $t_{\mathrm{split}} > t_{\max}$ 或 $t_{\mathrm{split}} \le 0$：分割面在当前段终点之后或射线起点背后，**仅访问 `firstChild`**；
     - 若 $t_{\mathrm{split}} < t_{\min}$：分割面在当前段起点之前，当前段完全落于远侧，**仅访问 `secondChild`**；
     - 若 $t_{\min} \le t_{\mathrm{split}} \le t_{\max}$：射线穿过分割面，将 `{secondChild, tSplit, tMax}` 压入待访栈，收紧当前区间上限 `tMax = tSplit` 并优先进入 `firstChild`。

---

## 7.5 全章核心工程决策与代码审计判据汇总（Actionable Audit Checklist）

| 审计模块与典型故障现象 | 底层几何或数值根因 | 工程修复准则与源码对齐判据 |
| :--- | :--- | :--- |
| **缩放实例阴影漏光或遮挡错位**<br>（含非 1 缩放的 `TransformedPrimitive` 求交结果距离错误） | 逆变换射线进入局部空间后对方向向量做了归一化，或遗漏同步变换距离上限 `tMax` | 保持局部射线方向 `M_inv * d` 不归一化以维持局部与渲染空间参数 `t` 等价，且必须传指针 `ApplyInverse(r, &tMax)` 同步裁剪微调上限 |
| **镂空贴图投下实心矩形黑影或产生噪点闪烁**<br>（树叶遮罩主视图正确但阴影全黑，或帧间采样失步） | `IntersectP` 跳过 `alpha` 纹理评估，或在 `Intersect` 中违规调用 `Sampler` 消耗随机维度 | `IntersectP` 在 `alpha != nullptr` 时必须委托 `Intersect`；随机裁剪统一用无状态 `HashFloat(r.o, r.d, tHit)` 并用 `SpawnRay` 同图元续追 |
| **BVH 建树栈溢出崩溃（Stack Overflow）**<br>（导入含重合双面贴花或同心几何体的模型时递归死循环） | 所有图元质心重合导致切分恒产生 `(0, N)` 空子集，或 `Middle` 分区在一侧为空时未兜底 | 分割前必查 `centroidBounds.pMax[dim] == centroidBounds.pMin[dim]` 成立即强制建多图元叶节点；`Middle` 失败必须直落 `EqualCounts` |
| **轴向平行射线擦过包围盒边缘时模型出现像素级黑洞**<br>（正交相机或轴对齐墙壁接缝处周期性漏交） | 平板求交出现 `0 * Inf = NaN`，使用 `<` 或 `<=` 判定命中时 `NaN` 返回 `false` 误判失配 | 远端平板乘 `1 + 2 * gamma(3)` 覆盖舍入误差，且失配判据必须用大于号检测（`tMin > tyMax` 或 `tyMin > tMax` 时返回 `false`），令 `NaN` 保守归入相交分支 |
| **Kd-Tree 轴对齐共面墙壁整块消失（丢面 Bug）**<br>（完全躺在轴对齐平面上的零厚度三角形无法被击中） | 当 `pMin == pMax == tSplit` 时，若 `BoundEdge` 排序把 `End` 排在 `Start` 之前，左右子集分类循环会同时漏掉该图元 | 枚举定义必须保证 `EdgeType::Start < EdgeType::End`（同坐标下 `Start` 先于 `End`），确保共面零厚度图元至少归入一侧子节点 |
| **Kd-Tree 跨分割面大三角形导致近处小物体被遮挡穿透**<br>（命中近侧叶节点中的跨界图元后直接 `break` 退出遍历） | 叶节点虽对应区间 `[tMin, tSplit]`，但跨界三角形的真实交点 `tHit` 可能落在分割面后方（`tHit > tSplit`），而后方半空间内存在更近的遮挡物 | 叶节点命中后仅允许更新 `rayTMax = si->tHit` 并继续弹栈，由循环顶部 `if (rayTMax < tMin) break;` 严格验证交点位于后续半空间之前方可全局终止 |
