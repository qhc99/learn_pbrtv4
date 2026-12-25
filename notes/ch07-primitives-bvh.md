# Ch 07. Primitives and Intersection Acceleration — 全章无损高密度笔记

> **核心主线**：解决几何形体（`Shape`）扩展至亿级面片生产场景时的两大系统瓶颈：**① 几何与材质解耦及海量实例化内存膨胀**（以 6 类型 `TaggedPointer` 构建 `Primitive` 组合树，引入 `16B` `SimplePrimitive` 削减 67% 包装内存，并以 `TransformedPrimitive / AnimatedPrimitive` 构成共享底层 BLAS 的双层实例化树）；**② 求交复杂度从 $O(N)$ 降至 $O(\log N)$ 的空间索引与硬件亲和遍历**（基于 Crofton 面积比概率的 12 桶双趟前缀/后缀 SAH、30 位莫顿码分簇无锁并行 HLBVH、`32B` 缓存行对齐免左指针 `LinearBVHNode` 与防 `NaN` 平板求交，以及 `8B` 位域压缩 `KdTreeAggregate`）。
> **对应源码**：[cpu/primitive.h](../pbrt-v4/src/pbrt/cpu/primitive.h) · [cpu/primitive.cpp](../pbrt-v4/src/pbrt/cpu/primitive.cpp) · [cpu/aggregates.h](../pbrt-v4/src/pbrt/cpu/aggregates.h) · [cpu/aggregates.cpp](../pbrt-v4/src/pbrt/cpu/aggregates.cpp) · [util/vecmath.h](../pbrt-v4/src/pbrt/util/vecmath.h) · [util/math.h](../pbrt-v4/src/pbrt/util/math.h) · [scene.cpp](../pbrt-v4/src/pbrt/scene.cpp)

---

## 7.1 `Primitive` 几何-材质桥接层、随机 Alpha 裁剪与双层实例化

![双层加速结构实例化架构与对象/空间划分范式对比](assets/ch07_instancing_and_bvh_vs_kdtree.png)

### 1. 冷热属性剥离：`SimplePrimitive` (16B) vs `GeometricPrimitive` (48B)
源码位置：[cpu/primitive.h (L35-L82)](../pbrt-v4/src/pbrt/cpu/primitive.h#L35) · [scene.cpp (L1432-L1438)](../pbrt-v4/src/pbrt/scene.cpp#L1432)

- **设计意图（Why）**：`Shape` 仅含纯几何以支持同网格复用不同材质；但若像 PBRT v3 那样让所有图元统一携带面光源、内外介质与遮罩贴图指针（`48 Bytes`），1 亿个普通不透明三角形会为空指针白白消耗 `3.2 GB` 内存。
- **核心架构机制（How）**：
  - **组合模式（Composite Pattern）**：`Primitive` 是涵盖下表 4 类叶包装器与 2 类加速结构（`BVHAggregate / KdTreeAggregate`）的 `8B` `TaggedPointer`；加速结构自身也是 `Primitive`，天然支持顶层树（TLAS）嵌套底层树（BLAS）。
  - **构建期自动降级**：满足 `!area && !mi.IsMediumTransition() && !alphaTex` 时自动分配 `SimplePrimitive`，内存占用直降 $2/3$。

| `Primitive` 具体类型 | `sizeof` | 成员构成 | 场景占比与职责 |
| :--- | :--- | :--- | :--- |
| `SimplePrimitive` (`v4` 新增) | `16 Bytes` | `Shape` + `Material` | 占比 >99%：普通不发光、无介质界面、无镂空的几何面 |
| `GeometricPrimitive` | `48 Bytes` | `Shape` + `Material` + `Light` + `MediumInterface` + `alpha` | 面光源、烟雾/水体介质分界面、树叶/织物镂空贴图面 |
| `TransformedPrimitive` | `16 Bytes` | `Primitive` (共享 BLAS) + `const Transform *` (变换池去重) | 静态刚体/仿射实例，万级高模实例仅占数 MB |
| `AnimatedPrimitive` | `208 Bytes` | `Primitive` + 值对象 `AnimatedTransform` | 含帧间刚体/仿射插值运动模糊的动态实例 |

---

### 2. 无状态随机 Alpha 裁剪（Stochastic Alpha Testing）
源码位置：[cpu/primitive.cpp (L56-L84)](../pbrt-v4/src/pbrt/cpu/primitive.cpp#L56)

- **设计意图（Why）**：半透明边缘（$0 < \alpha < 1$）用硬阈值裁剪会产生锯齿；但求交函数处于 BVH 遍历深处，既不能消耗 `Sampler` 随机数（会随候选包围盒数量波动打乱全局 Sobol/Halton 样本维度对齐），也不能让阴影快路径 `IntersectP` 跳过裁剪（否则镂空树叶会投下实心矩形黑影）。
- **核心机制与提纯代码骨架（How）**：
  直接以射线参数哈希充当确定性伪随机数，并在穿透时对**当前图元自身**偏移续追：
  ```cpp
  // GeometricPrimitive::Intersect 核心裁剪骨架 (primitive.cpp:56-71)
  Float a = alpha.Evaluate(si->intr);
  if (a < 1) {
      // 1. 零样本消耗：同一条射线重复测试绝对确定；不同起点射线构成期望为 a 的无偏独立伯努利试验
      Float u = (a <= 0) ? 1.f : HashFloat(r.o, r.d, si->tHit);
      if (u > a) {
          // 2. 闭合曲面防漏后壁：若当前 Shape 是球/柱，穿透前壁后仍可能击中同一图元的后壁
          Ray rNext = si->intr.SpawnRay(r.d);                     // pError 法向偏移防原地自交
          auto siNext = this->Intersect(rNext, tMax - si->tHit);  // 必须缩减剩余距离上限防越过阴影光源
          if (siNext) siNext->tHit += si->tHit;                   // 累加还原相对原始起点的总参数 t
          return siNext;
      }
  }
  // GeometricPrimitive::IntersectP (primitive.cpp:79)：存在 alpha 时强制委托完整 Intersect
  if (alpha) return Intersect(r, tMax).has_value();
  ```

---

### 3. 双层实例化（TLAS / BLAS）：参数 $t$ 跨空间等价不变量
源码位置：[cpu/primitive.cpp (L111-L158)](../pbrt-v4/src/pbrt/cpu/primitive.cpp#L111)

- **设计意图（Why）**：5 万棵各含 200 万面片的植物若烘焙至渲染空间需存储 $10^{11}$ 个三角形（TB 级内存崩溃）；必须在局部空间仅建 **1 棵共享 BLAS**，外层套 5 万个 `16B` 的实例变换壳组成顶层 TLAS（见首图 a）。
- **核心空间变换不变量（How）**：
  - **方向向量不归一化铁律**：记实例变换为 $\mathbf{M}$（`renderFromPrimitive`），求交入口调用 `Ray ray = M->ApplyInverse(r, &tMax)` 将射线逆变换入局部空间。此时局部方向 $\mathbf{d}_{\mathrm{local}} = \mathbf{M}^{-1}\mathbf{d}$ **严禁归一化**——唯有保留 $\mathbf{M}^{-1}$ 施加在方向长度上的缩放，才能使局部交点 $\mathbf{o}_{\mathrm{local}} + t\,\mathbf{d}_{\mathrm{local}}$ 与渲染空间交点 $\mathbf{M}(\mathbf{o}_{\mathrm{local}} + t\,\mathbf{d}_{\mathrm{local}}) = \mathbf{o} + t\,\mathbf{d}$ **共享完全相同的标量参数 $t$**，且必须传指针 `&tMax` 同步微调起点误差偏移后的距离上限。
  - **动态实例包围盒**：`AnimatedPrimitive::Bounds()` 调用 `MotionBounds` 包络全快门轨迹，求交时先按 `r.time` 极分解插值出瞬时矩阵 $\mathbf{M}(t)$。
  - **`v3 -> v4` CPU / GPU 架构分离**：上述软件实例树仅用于 CPU；第 15 章 GPU 管线整体移交 OptiX 硬件 **IAS（顶层实例树）+ GAS（底层几何树）** 由 RT Core 电路执行。

---

## 7.2 加速结构两大范式对偶：对象划分（BVH）vs 空间划分（Kd-Tree）

- **设计意图（Why）**：将单射线求交从 $O(N)$ 压至 $O(\log N)$ 存在两条根本对立的分割路线（见首图 b），其一切工程特性均由**“保证图元不重叠”还是“保证空间不重叠”**这一对偶不变量唯一决定：
  - **BVH（切分图元集合）**：不变量是**每个图元全局仅出现 1 次**（节点数严格 $\le 2N - 1$，内存恒定可控）$\implies$ 代价是左右子集外包 AABB **空间允许重叠**，射线穿过重叠带时两侧子树均需访问。
  - **Kd-Tree（切分三维空间）**：不变量是**左右半空间严格互斥**（支持严格由近及远遍历，满足 `rayTMax < nextNode.tMin` 即刻全局终止）$\implies$ 代价是**横跨分割平面的图元必须同时复制进左右子节点**，内存与建树耗时无紧致上界。

| 核心评估维度 | `BVHAggregate`（对象划分，现代渲染标准） | `KdTreeAggregate`（空间划分，对照基准） |
| :--- | :--- | :--- |
| 图元引用与内存上界 | 零复制，节点数严格不超过 `2N - 1` | 跨面图元重复引用，叶索引总数可膨胀数倍 |
| 遍历提前退出能力 | 命中后仅收缩 `tMax` 剪枝更远盒，重叠区仍须双访 | 子空间不重叠，交点落于当前半空间内即可全局立即退出 |
| 建树复杂度与并行度 | 分桶 SAH `O(N log N)`，莫顿 HLBVH 近 `O(N)` 无锁并行 | 每层 `2N` 边界排序扫描，构建慢数倍且难并行 |
| 动态变形与硬件支持 | 支持原地更新包围盒（Refit）；GPU RT Core 原生固化支持 | 不支持 Refit；无商用 GPU 硬件固定单元支持 |

---

## 7.3 `BVHAggregate`：SAH、莫顿码 HLBVH 与 32B 缓存行遍历

### 1. 构建内存模型与退化几何防爆栈双护栏
源码位置：[cpu/aggregates.cpp (L137-L266)](../pbrt-v4/src/pbrt/cpu/aggregates.cpp#L137) · [util/vecmath.h (L1306-L1330)](../pbrt-v4/src/pbrt/util/vecmath.h#L1306)

![同质心几何成因、缺失护栏时的 SAH 爆栈链路与 HLBVH 量化坍缩溢出](assets/ch07_cocentric_aabb_pitfall.png)

- **设计意图与内存设计（Why & How）**：
  - **建树期零锁内存 + 遍历期零间接索引**：各线程从各自的 `ThreadLocal<Allocator>`（单调线性缓冲）无锁分配临时 `BVHBuildNode`，拍平后整块释放；建叶节点时用 `atomic<int> orderedPrimsOffset` 将同叶图元紧凑重排进 `orderedPrims`，使叶节点仅存 `{firstPrimOffset, nPrimitives}` 即可顺序预取。
  - **同质心几何盲区（上图 a）**：BVH 切分用的是图元 **AABB 中心** $\mathbf{c}_k = \frac{1}{2}(\mathbf{p}_{\min,k} + \mathbf{p}_{\max,k})$ 而非三角形重心。**矩形对角剖分双三角形**（AABB 同为整张矩形）、双层玻璃、十字植被面片会出现 $N > \mathrm{maxPrimsInNode}\ (4)$ 个图元的 $\mathbf{c}_k$ 精确重合，此时任何基于质心坐标的比较必然输出 `(N, 0)` 空切分导致无限递归爆栈（上图 b）。
  ```cpp
  // buildRecursive 防死循环双护栏骨架 (aggregates.cpp:226-265)
  int dim = centroidBounds.MaxDimension();
  // 护栏 1：最长轴跨度为 0 => 所有图元质心坍缩于同一点，放弃空间切分直接建单叶节点
  // (注：工业级若遇 N >= 65536 须改按下标 mid = N / 2 硬切，防溢出 LinearBVHNode 的 uint16_t)
  if (centroidBounds.pMax[dim] == centroidBounds.pMin[dim]) {
      node->InitLeaf(firstPrimOffset, bvhPrimitives.size(), bounds);
      return node;
  }
  switch (splitMethod) {
  case SplitMethod::Middle:
      midIter = std::partition(..., [dim, pmid](auto &pi) { return pi.Centroid()[dim] < pmid; });
      if (midIter != begin && midIter != end) break;
      // 护栏 2：故意不写 break —— 浮点偏斜致一侧为空时，顺延直落 EqualCounts 强制按位置均分
  case SplitMethod::EqualCounts:
      std::nth_element(begin, begin + mid, end, ...); break;
  }
  ```

---

### 2. 分桶表面积启发式（Binned SAH）与 `v4` 双趟线性扫描
源码位置：[cpu/aggregates.cpp (L267-L379)](../pbrt-v4/src/pbrt/cpu/aggregates.cpp#L267)

![12 桶均匀质心投影与正反向线性扫描计算的 11 个候选切分面 SAH 代价曲线](assets/ch07_sah_binning_and_cost_curve.png)

- **设计意图（Why）**：如上图 (a)，等数量切分（`EqualCounts`）会劈开左侧密集簇并把右侧远端图元连同空白走廊一起包进巨型 AABB，导致穿过走廊的空射线频繁误触发求交。建树目标应直接最小化**随机射线的期望求交代价**。
- **核心几何概率公式与 $O(B)$ 扫描机制（How）**：
  - 前置符号定义：父包围盒为 $A$，第 $i$ 个候选切分将图元分为左子集（数量 $N_{\mathrm{below}}(i)$，包围盒 $B_{\mathrm{below}}(i)$）与右子集（数量 $N_{\mathrm{above}}(i)$，包围盒 $B_{\mathrm{above}}(i)$），表面积记为 $S(\cdot)$。
  - **Crofton 定理直觉桥梁**：空间均匀随机直线在已知穿过外凸体 $A$ 的条件下，击中内凸体 $B \subseteq A$ 的条件概率**严格等于表面积之比** $P(B \mid A) = S(B)/S(A)$。设平板遍历与图元求交耗时比为 $C_{\mathrm{trav}} : C_{\mathrm{isect}} = \frac{1}{2} : 1$，对比不切分建叶代价 $\mathrm{leafCost} = N$，切分 $s_i$ 的归一化期望代价为：
    $$C(s_i) = \frac{1}{2} + \frac{N_{\mathrm{below}}(i)\,S\big(B_{\mathrm{below}}(i)\big) + N_{\mathrm{above}}(i)\,S\big(B_{\mathrm{above}}(i)\big)}{S(A)}$$
  - **`v3 -> v4` 前缀/后缀双趟预处理（$O(B^2) \to O(B)$）**：沿最长轴均分 `B = 12` 桶（右端点 `Offset == 1.0` 算出的 `b == 12` 须夹紧至 `11`）；正向递推一趟前缀并集盒累加左半项 $N_{\mathrm{below}}S(B_{\mathrm{below}})$，反向递推一趟后缀并集盒叠加右半项 $N_{\mathrm{above}}S(B_{\mathrm{above}})$，仅扫 22 次 `Union` 即得全部 11 个切分代价（上图 b）；子树规模 `> 128 * 1024` 时派生双线程任务并行。

---

### 3. 层次线性包围盒（HLBVH）：30 位莫顿位段分工与无锁建树
源码位置：[cpu/aggregates.cpp (L47-L85, L382-L492, L626-L702)](../pbrt-v4/src/pbrt/cpu/aggregates.cpp#L47) · [util/math.h (L98-L120)](../pbrt-v4/src/pbrt/util/math.h#L98)

![HLBVH 莫顿编码空间分簇与 32 字节缓存行对齐线性节点布局](assets/ch07_hlbvh_morton_and_linear_node.png)

- **设计意图（Why）**：自顶向下 SAH 在顶层需要单线程/少数线程反复全量扫描数 GB 图元数组，受限于内存带宽墙难以扩展至多核或支撑动态网格快速重建。HLBVH 利用**莫顿空间填充曲线（Z-Order）将三维空间邻近性转化为一维有序整数位前缀**，把海量下层子树变为零通信无锁并行构建。
- **30-bit 莫顿码位段架构与三阶段流水线（How，对照上图 a）**：
  将归一化质心乘 $2^{10}=1024$（夹紧至 `1023`），经 `LeftShift3` 位扩张交错拼接为 `(z << 2) | (y << 1) | x` 共 **30 位莫顿码**，经 **5 趟 × 6-bit（64 桶）LSD 基数排序** 在严格 $O(N)$ 时间内排成空间连续序列后，按位段一分为二协同建树：

| 莫顿码位段区间 | 空间几何含义 | 并行策略与切分算法 |
| :--- | :--- | :--- |
| **高 12 位 `[29 .. 18]`**<br>（每轴高 4 位） | 全局划分为 `16 × 16 × 16 = 4096` 个粗体素，同前缀连续段聚为一个 `LBVHTreelet` | 顶层调用 **`buildUpperSAH`**（遍历权重降为 `0.125f`），弥补纯莫顿中点切分在宏观尺度不感知空白走廊的短板 |
| **低 18 位 `[17 .. 0]`**<br>（每轴低 6 位） | 每个粗体素内部继续递归二分 18 层（`bitIndex % 3` 自动轮转 `X/Y/Z` 轴） | 数千个 Treelet **`ParallelFor` 完全无锁并行**运行 `emitLBVH`：因数组已有序，直接用 `FindInterval` $O(\log n)$ 二分定位当前位 `0 -> 1` 跳变点（无跳变层直接跳过） |

- **两项源码边界结论**：
  1. **顶层 `buildUpperSAH` 外包盒中心保序分离（[aggregates.cpp#L652](../pbrt-v4/src/pbrt/cpu/aggregates.cpp#L652)）**：不同 Treelet $U \neq V$ 在分界轴 $d$ 上满足全员质心保序 $c_{i,d} < c_{j,d}$；由浮点加法单调性，在 $U$ 中取右极值图元 $j^*$ 有外包并集盒中心 $\frac{1}{2}(A_U + B_U) \le c_{j^*,d} < c_{k^*,d} \le \frac{1}{2}(A_V + B_V)$，故不同 Treelet 外包盒中心在正常有限坐标下严格不重合。
  2. **下层 `emitLBVH` 量化同质心 `uint16_t` 溢出隐患（见前图 c）**：大场景（如 $10\,\mathrm{km}$ 地形，单莫顿格宽 $9.76\,\mathrm{m}$）内的微小高模（如 $80,000$ 面怀表）会全员坍缩为同一莫顿码，耗尽至 `bitIndex == -1` 生成 `80,000` 图元单叶节点，触发 `flattenBVH` 中 `uint16_t`（上限 `65,535`）断言崩溃或截断丢面；工程移植时应在 `bitIndex == -1 && N > maxPrims` 处按 `N / 2` 下标硬切。

---

### 4. `32B` 缓存行对齐节点与无分支防 `NaN` 平板遍历
源码位置：[cpu/aggregates.cpp (L126-L135, L494-L620)](../pbrt-v4/src/pbrt/cpu/aggregates.cpp#L126) · [util/vecmath.h (L1573-L1607)](../pbrt-v4/src/pbrt/util/vecmath.h#L1573)

- **设计意图（Why）**：射线遍历耗时主要由缓存未命中（指针跳转）、平板浮点除法、正负方向分支预测失败，以及擦边平行射线 `0 * Inf = NaN` 漏交四项开销决定。
- **核心结构不变量与提纯遍历代码（How，对照上图 b）**：
  - **DFS 前序免左指针压缩（`alignas(32) LinearBVHNode`）**：`Bounds3f (24B) + union offset (4B) + uint16_t nPrimitives (2B) + uint8_t axis (1B) + pad (1B) = 32 Bytes`（单条 64B CPU 缓存行恰好预取 2 个相邻节点）；按前序 DFS 拍平后，**左孩子恒位于 `idx + 1`**（零指针开销且紧贴父节点缓存行），`union` 仅存右孩子下标 `secondChildOffset`（`nPrimitives == 0` 标识内部节点）。
  ```cpp
  // 1. 预计算 invDir 与符号下标 dirIsNeg[3] 后的零除法、零分支、防 NaN 平板求交 (vecmath.h:1573)
  Float tMin  = (bounds[dirIsNeg[0]].x - o.x) * invDir.x;
  Float tMax  = (bounds[1 - dirIsNeg[0]].x - o.x) * invDir.x * (1 + 2 * gamma(3)); // 远端膨胀防舍入漏交
  Float tyMin = (bounds[dirIsNeg[1]].y - o.y) * invDir.y;
  Float tyMax = (bounds[1 - dirIsNeg[1]].y - o.y) * invDir.y * (1 + 2 * gamma(3));
  // 关键比较序：擦面平行射线出现 0 * Inf = NaN 时，IEEE 754 规定任何涉及 NaN 的 > 比较恒为 false，保守进入相交分支
  if (tMin > tyMax || tyMin > tMax) return false;

  // 2. BVHAggregate::Intersect 方向自适应近侧优先压栈 (aggregates.cpp:552)
  if (dirIsNeg[node->axis]) {                           // 射线沿负向飞：坐标更大的右子树更近
      nodesToVisit[toVisitOffset++] = currentNodeIndex + 1; // 远侧（左孩子）压栈延后
      currentNodeIndex = node->secondChildOffset;           // 立即访问近侧（右孩子），尽快收缩 tMax
  } else {
      nodesToVisit[toVisitOffset++] = node->secondChildOffset;
      currentNodeIndex = currentNodeIndex + 1;
  }
  ```

---

## 7.4 `KdTreeAggregate`：8B 位域节点、扫描线 SAH 与区间裁剪

源码位置：[cpu/aggregates.cpp (L735-L1165)](../pbrt-v4/src/pbrt/cpu/aggregates.cpp#L735)

- **设计意图（Why）**：Kd-Tree 因跨面图元复制导致节点数远多于 BVH，但轴对齐子空间仅由单个标量平面分割，无需在节点内重复存储 `24B` 的三维包围盒，可极致压缩至 **`8 Bytes`**（单条 64B 缓存行装入 **8 个节点**），改为在遍历栈上动态裁剪射线的参数线段 $[t_{\min}, t_{\max}]$。
- **核心结构与构建/遍历不变量（How）**：
  1. **`alignas(8) KdTreeNode` 位域复用**：
     - 前 `4B` `union`：内部节点存分割面坐标 `Float split`；**单图元叶节点直接原地内联 `onePrimitiveIndex`**（省去一次二级数组内存跳转）；多图元叶节点存 `primitiveIndicesOffset`。
     - 后 `4B` `uint32_t flags`：低 2 位 `flags & 3` 编码 `X(0) / Y(1) / Z(2) / Leaf(3)`；高 30 位 `flags >> 2` 复用存储右孩子下标 `aboveChild`（左孩子同为 `node + 1`）或叶图元数 `nPrimitives`。
  2. **$2N$ `BoundEdge` 精确扫描与两项启发修正**：沿主轴提取所有图元起止端点排序扫描精确 SAH 代价：
     $$C_{\mathrm{kd}}(t_{\mathrm{edge}}) = C_{\mathrm{trav}} + C_{\mathrm{isect}}\,(1 - b_{\mathrm{empty}})\,\frac{N_{\mathrm{below}}\,S(B_{\mathrm{below}}) + N_{\mathrm{above}}\,S(B_{\mathrm{above}})}{S(A)}$$
     - **`emptyBonus`（当一侧图元数为 0 时 $b_{\mathrm{empty}} = 0.5$）**：主动奖励贴着几何外轮廓一刀剥离出大片空叶节点；
     - **`badRefines == 3` 延迟终止**：单刀往往切不出空盒（需沿 X、Y、Z 连切两三刀才能把角落空白剥离），故每条递归链允许最多容忍 3 次局部 `bestCost > leafCost` 的铺垫切分。
  3. **参数区间 $[t_{\min}, t_{\max}]$ 与分割面交点 $t_{\mathrm{split}}$ 的三态几何裁剪**：

| 分割面交点 `tSplit` 与当前有效段 `[tMin, tMax]` 的几何关系 | 射线跨越了哪些半空间 | 遍历动作（确定近侧 `firstChild` 与远侧 `secondChild` 后） |
| :--- | :--- | :--- |
| `tSplit > tMax` 或 `tSplit <= 0`（分割面在终点前方或起点背后） | 整段仅位于近侧半空间 | 直接令 `node = firstChild`，不压栈 |
| `tSplit < tMin`（射线在进入当前节点前早已跨过分割面） | 整段仅位于远侧半空间 | 直接令 `node = secondChild`，不压栈 |
| `tMin <= tSplit <= tMax`（分割面把当前有效线段一分为二） | 先穿近侧、再穿远侧 | 远侧段 `{secondChild, tSplit, tMax}` 压栈；收紧 `tMax = tSplit` 进入 `firstChild` |

---

## 7.5 直觉盲区与静默缺陷速查表（Intuitive Pitfall & Invariant Audit）

| 故障表象 | 直觉盲区（为什么容易想当然写错） | 核心不变量与源码判据 |
| :--- | :--- | :--- |
| **含缩放的实例模型阴影漏光、多实例遮挡前后错乱** | 习惯性对逆变换后的局部射线方向 `d_local` 调了 `Normalize()`，导致局部参数 `t` 与外部渲染空间 `t` 比例尺脱节 | 保持 `d_local = M_inv * d` **不归一化**以锁死内外参数 `t` 数值恒等，且必传 `ApplyInverse(r, &tMax)` 同步微调上限 |
| **镂空树叶主画面正常，但地上投出实心矩形黑影** | 以为阴影射线 `IntersectP` 只测几何相交即可跳过材质纹理，导致未评估 `alpha` 遮罩 | `alpha != nullptr` 时 `IntersectP` 必须委托完整 `Intersect`；穿透续追必须传 `tMax - tHit` 防穿透后误击光源背后的墙 |
| **普通双层窗户或十字草丛导入即触发建树爆栈崩溃** | 误把“BVH 质心”当成三角形重心，没意识到矩形对角双三角形的 **AABB 中心 100% 重合**，触发 `SAH` 全落 0 号桶切出 `(N, 0)` | 切分前必查 `centroidBounds.pMax[dim] == pMin[dim]`；且当同质心或莫顿位耗尽遇 `N >= 65536` 时须按下标 `N / 2` 硬切防 `uint16_t` 溢出 |
| **正交视图或轴对齐墙角缝隙出现周期性黑色漏交像素** | 平板求交写成了“满足 `tMin <= tyMax` 则命中”；未考虑平行擦边射线 `0 * Inf = NaN` 会令 `<=` 恒返 `false` | 远端平板乘 `1 + 2 * gamma(3)`，且**必须反写失配条件**（`tMin > tyMax` 时返 `false`），利用 `NaN > x == false` 保守保留相交 |
| **Kd-Tree 中完全平贴在坐标轴平面上的墙壁整块消失** | 图元零厚度 `pMin == pMax == tSplit` 时，若边界排序令 `End` 先于 `Start`，左右分类循环 `< bestOffset` 与 `> bestOffset` 会同时漏掉它 | 枚举序必须满足 `EdgeType::Start < EdgeType::End`（同坐标下先入后出），确保零厚度共面图元必归入一侧子节点 |
| **Kd-Tree 命中近侧节点后立即 `break`，结果远端大面遮住近处小物** | 误以为“近侧叶节点里的交点一定也在近侧区间内”——跨分割面的大三角形虽挂在近侧叶，真实交点 `tHit` 却可能落在 `tSplit` 后方 | 叶节点命中仅允许收紧 `rayTMax = tHit` 并继续弹栈，必须由循环顶部 `rayTMax < nextNode.tMin` 确认交点不越界方可全局终止 |
