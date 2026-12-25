# Ch 07. Primitives and Intersection Acceleration — 全章无损高密度笔记

> **核心主线**：解决几何形体（`Shape`）上升至亿级面片生产场景时的两大系统级瓶颈：**① 几何与外观解耦及海量实例化内存膨胀**（以 6 类型 `TaggedPointer` 构建 `Primitive` 组合树，引入 `16 Bytes` `SimplePrimitive` 削减 67% 图元包装开销，并以 `TransformedPrimitive / AnimatedPrimitive` 构成共享局部空间底层 BLAS 的双层加速结构 TLAS/BLAS）；**② 射线求交复杂度从 $O(N)$ 降至 $O(\log N)$ 的空间索引构建与硬件亲和遍历**（打通从 Cauchy–Crofton 投影面积几何概率定理到 12 桶正反向双趟 $O(B)$ 扫描 SAH、30 位莫顿空间填充曲线分簇无锁并行 HLBVH、`32 Bytes` 缓存行对齐免左指针 `LinearBVHNode` 与防 `NaN` 平板求交，以及 `8 Bytes` 位域压缩 `KdTreeAggregate` 的完整链路）。
> **对应源码**：[cpu/primitive.h](../pbrt-v4/src/pbrt/cpu/primitive.h) · [cpu/primitive.cpp](../pbrt-v4/src/pbrt/cpu/primitive.cpp) · [cpu/aggregates.h](../pbrt-v4/src/pbrt/cpu/aggregates.h) · [cpu/aggregates.cpp](../pbrt-v4/src/pbrt/cpu/aggregates.cpp) · [util/vecmath.h](../pbrt-v4/src/pbrt/util/vecmath.h) · [util/transform.h](../pbrt-v4/src/pbrt/util/transform.h) · [util/math.h](../pbrt-v4/src/pbrt/util/math.h) · [scene.cpp](../pbrt-v4/src/pbrt/scene.cpp)

---

## 7.1 `Primitive` 几何-材质桥接层、随机 Alpha 裁剪与双层实例化

![双层加速结构实例化架构与对象/空间划分范式对比](assets/ch07_instancing_and_bvh_vs_kdtree.png)

### 1. 为什么拆出 `Primitive` 层，且在 `v4` 进一步拆分为 `SimplePrimitive` 与 `GeometricPrimitive`？
源码位置：[cpu/primitive.h (L35-L82)](../pbrt-v4/src/pbrt/cpu/primitive.h#L35) · [cpu/primitive.cpp (L19-L110)](../pbrt-v4/src/pbrt/cpu/primitive.cpp#L19) · [scene.cpp (L1432-L1438)](../pbrt-v4/src/pbrt/scene.cpp#L1432)

- **设计意图（Why）**：
  1. **几何与外观复用矛盾**：第 6 章 `Shape` 仅封装纯几何求交与表面采样；渲染器在击中表面后还需获取材质 `Material`、面光源发光属性 `Light`、内外参与介质分界面 `MediumInterface` 以及镂空遮罩纹理 `alpha`。若把这些外观字段直接塞进 `Shape`，同一份网格顶点缓冲就无法以不同材质或不同发光属性在场景中多处复用。
  2. **亿级面片的空指针内存灾难（`v3 -> v4` 演进动因）**：在 PBRT v3 中，所有几何图元统一由 `GeometricPrimitive` 包装，内部持有 `Shape`、`Material`、`Light`、`MediumInterface`（含 `inside` 与 `outside` 两个介质标记指针，占 `16 Bytes`）以及 `FloatTexture alpha`，共 6 个 64 位标记指针 = **`48 Bytes`**。然而在真实生产场景中，超过 99% 的三角面片只是普通的不透明、不发光固体表面，后 4 个指针全为空（`nullptr`）——若场景含 $10^8$（1 亿）个三角形，仅这 4 个空指针就会白白耗费 **`3.2 GB`** 内存并污染 CPU 缓存带宽。
- **核心架构机制（How）**：
  1. **组合模式（Composite Pattern）实现透明多级嵌套**：`Primitive` 定义为涵盖 4 类图元包装器与 2 类加速结构（`BVHAggregate / KdTreeAggregate`）的 `8 Bytes` `TaggedPointer`，统一暴露 `Bounds()`、`Intersect(r, tMax)` 与 `IntersectP(r, tMax)` 三个接口。**将加速结构自身也视为一种 `Primitive`** 是实现多级场景图的关键——顶层加速结构（TLAS）的叶节点无需任何特殊分支即可直接指向另一棵底层加速结构（BLAS），积分器只需调用 `agg.Intersect(r, tMax)` 即可穿透任意层级的实例树。
  2. **构建期冷热属性自动分流**（`scene.cpp:1432`）：场景加载器逐个检查形体的绑定状态，只要同时满足 `!area && !mi.IsMediumTransition() && !alphaTex`，自动降级分配仅占 **`16 Bytes` 的 `SimplePrimitive`**（命中后向 `SurfaceInteraction::SetIntersectionProperties` 直接传入空光源与空介质指针），单图元立省 `32 Bytes`（包装内存直降 66.7%）。

| `Primitive` 具体类型 | `sizeof` | 内部成员构成 | 构建期选型边界与架构职责 |
| :--- | :--- | :--- | :--- |
| `SimplePrimitive` (`v4` 新增) | `16 Bytes` | `Shape` + `Material` | 占比 >99%：不发光、无内外介质跳变、无 `alpha` 遮罩的常规不透明几何体 |
| `GeometricPrimitive` | `48 Bytes` | `Shape` + `Material` + `Light` + `MediumInterface` + `alpha` | 面光源几何体、烟雾/水体介质分界面、带 `alpha` 镂空遮罩的叶片/铁丝网面片 |
| `TransformedPrimitive` | `16 Bytes` | `Primitive` (常指向共享 BLAS) + `const Transform *` | 静态刚体/仿射实例化；变换矩阵在全局 `TransformCache` 驻留去重，实例本身仅双指针 |
| `AnimatedPrimitive` | `208 Bytes` | `Primitive` + 值对象 `AnimatedTransform` | 具备快门时间内关键帧刚体/仿射插值运动模糊的动态实例 |

---

### 2. 确定性空间哈希随机 Alpha 裁剪（Stochastic Alpha Testing）
源码位置：[cpu/primitive.cpp (L56-L84)](../pbrt-v4/src/pbrt/cpu/primitive.cpp#L56)

- **设计意图（Why）**：
  植被叶片与镂空织物常采用低多边形面片配合 `alpha` 贴图裁剪。当贴图经滤波在边缘产生 $0 < \alpha < 1$ 的半透明过渡值时，固定阈值裁剪（如 $\alpha < 0.5$ 丢弃）会产生硬锯齿；但若改用随机概率丢弃，在光线求交阶段会遭遇**三个结构性冲突**：
  1. **不能消耗 `Sampler` 样本维度**：`Primitive::Intersect` 处于 BVH 遍历内部，一条射线沿途碰到的镂空候选图元数量随视角剧烈变化；若在此调用 `sampler.Get1D()`，会彻底打乱同一像素不同样本路径在后续弹射上的低差异序列维度对齐（第 8.3 节维度对齐铁律）。
  2. **不能直接对三维浮点交点 `pHit` 做哈希**：主射线从相机射向表面算出的浮点坐标 `pHit_cam`，与从该点出发（或从光源射来）的阴影射线算出的 `pHit_shadow` 存在末位 ULP 舍入差异；对三维坐标敏感哈希会导致相邻像素产生高频闪烁与摩尔纹。
  3. **阴影快路径 `IntersectP` 不能跳过 `alpha` 纹理**：若 `IntersectP` 直接调底层 `shape.IntersectP` 只测几何相交，镂空树叶会在地面投下完全不透光的实心矩形黑影。
- **核心统计与几何续追机制（How）**：
  1. **射线参数确定性哈希 `HashFloat(r.o, r.d, si->tHit)` 的无偏权衡**：
     - 对二值硬裁剪贴图（$\alpha \in \{0, 1\}$）：源码特判 `a <= 0` 时令 $u = 1 > a$ 恒穿透，`a >= 1` 时跳过分支恒命中——任意视角的主射线与阴影射线 100% 几何一致；
     - 对半透明边缘（$0 < \alpha < 1$）：**同一条射线 `(o, d)` 重复求交结果绝对确定**；而从不同起点射向同一半透明点的相机射线与阴影射线获得各自独立的哈希值，分别构成拦截概率为 $\alpha$、穿透概率为 $1 - \alpha$ 的独立伯努利试验——在蒙特卡洛期望下透射率严格等于 $1 - \alpha$（统计零偏差），同时规避了三维坐标哈希的浮点抖动伪影。
  2. **同图元偏移续追与距离还原**：判定穿透（$u > a$）后，若当前 `Shape` 是双面闭合的球体、圆柱或弯曲马鞍面片，射线穿透前表面后仍可能击中**同一图元的后表面**。因此必须从交点沿原方向生成逃逸自交误差层的续追射线 `rNext`，对**当前 `GeometricPrimitive` 自身**递归求交：
     ```cpp
     // GeometricPrimitive::Intersect & IntersectP 核心实现 (primitive.cpp:56-84)
     if (Float a = alpha.Evaluate(si->intr); a < 1) {
         Float u = (a <= 0) ? 1.f : HashFloat(r.o, r.d, si->tHit);
         if (u > a) {
             Ray rNext = si->intr.SpawnRay(r.d);                    // 利用 pError 法向偏移逃逸前壁防原地自交
             auto siNext = this->Intersect(rNext, tMax - si->tHit); // 必须缩减上限防阴影射线越过光源误击后墙
             if (siNext) siNext->tHit += si->tHit;                  // 累加还原相对原始起点 r.o 的总参数 t
             return siNext;                                         // 若无后壁交点则返回空，交由上层 BVH 续测其它图元
         }
     }
     // 阴影射线一致性保护：只要绑定了 alpha 贴图，IntersectP 强制委托完整 Intersect 求 UV 与哈希
     bool GeometricPrimitive::IntersectP(const Ray &r, Float tMax) const {
         return alpha ? Intersect(r, tMax).has_value() : shape.IntersectP(r, tMax);
     }
     ```

---

### 3. 双层加速结构实例化（TLAS / BLAS）：参数 $t$ 等价不变量与起点误差补偿
源码位置：[cpu/primitive.h (L85-L119)](../pbrt-v4/src/pbrt/cpu/primitive.h#L85) · [cpu/primitive.cpp (L111-L158)](../pbrt-v4/src/pbrt/cpu/primitive.cpp#L111) · [util/transform.h (L416-L429)](../pbrt-v4/src/pbrt/util/transform.h#L416)

- **设计意图与内存定量收益（Why）**：
  生态场景含 50,000 棵树，源自 5 种单棵 200 万面片的植物高模。若全部烘焙至渲染空间展开存储，总三角形达 $10^{11}$（1000 亿），需数 TB 内存而直接崩溃。采用双层架构（首图 a）后：5 种植物在各自局部空间仅建 **5 棵底层 `BVHAggregate`（BLAS）**；渲染空间用 50,000 个 `16 Bytes` 的 `TransformedPrimitive` 引用共享 BLAS 并构建 **1 棵顶层 `BVHAggregate`（TLAS）**，实例化总内存增量仅约 **`2.4 MB`**。
- **跨空间求交的两大核心数学与数值机制（How）**：
  1. **为什么逆变换后的局部射线方向 $\mathbf{d}_{\mathrm{local}} = \mathbf{M}^{-1}\mathbf{d}$ 严禁归一化？**
     记实例变换矩阵 `renderFromPrimitive` 为 $\mathbf{M}$（可能含任意非均匀缩放、旋转与平移）。将渲染空间射线 $\mathbf{r}(t) = \mathbf{o} + t\,\mathbf{d}$ 代入线性逆变换，保持 $\mathbf{d}_{\mathrm{local}} = \mathbf{M}^{-1}\mathbf{d}$ **不归一化**：
     $$\mathbf{p}_{\mathrm{local}}(t) = \mathbf{o}_{\mathrm{local}} + t\,\mathbf{d}_{\mathrm{local}} = \mathbf{M}^{-1}\mathbf{o} + t\big(\mathbf{M}^{-1}\mathbf{d}\big) \quad \Longrightarrow \quad \mathbf{M}\,\mathbf{p}_{\mathrm{local}}(t) = \mathbf{o} + t\,\mathbf{d} = \mathbf{r}(t)$$
     **核心收益**：不归一化使得 $\mathbf{M}^{-1}$ 施加在空间尺度上的伸缩比例原封不动地编码进了方向向量 $\mathbf{d}_{\mathrm{local}}$ 的模长里，从而保证**局部空间算出的参数 $t_{\mathrm{hit}}$ 与外部渲染空间的参数 $t_{\mathrm{hit}}$ 在数值上严格 1:1 相等**，多实例在 TLAS 中可直接比较 `tHit` 远近而无需任何比例换算。
  2. **既然参数 $t$ 比例严格 1:1，为什么 `ApplyInverse(r, &tMax)` 仍必须传入 `&tMax` 指针并修改它？**
     查阅 [util/transform.h#L416-L429](../pbrt-v4/src/pbrt/util/transform.h#L416) 可见底层数值原因：将起点 `r.o` 乘以逆矩阵 $\mathbf{M}^{-1}$ 时，浮点矩阵乘加会在局部起点周围产生舍入误差包围盒 $\mathbf{o}_{\mathrm{err}}$。若某条次级散射光线刚刚从该实例表面发出，矩阵逆变换的舍入误差可能把局部起点拉回表面内侧引发伪自交；因此 `ApplyInverse` 会自动将局部起点沿 $\mathbf{d}_{\mathrm{local}}$ 向前推开逃逸步长：
     $$\Delta t = \frac{|\mathbf{d}_{\mathrm{local}}|\cdot\mathbf{o}_{\mathrm{err}}}{\|\mathbf{d}_{\mathrm{local}}\|^2}, \qquad \mathbf{o}'_{\mathrm{local}} = \mathbf{o}_{\mathrm{local}} + \Delta t\,\mathbf{d}_{\mathrm{local}}, \qquad t'_{\max} = t_{\max} - \Delta t$$
     因为局部起点已经提前向前走了 $\Delta t$，**剩余允许飞行的最大参数距离 `*tMax` 必须同步减去 $\Delta t$**，否则阴影射线在实例内部会越过 `tMax` 终点发生误遮挡。
  3. **微分几何正变换还原与动态运动模糊**：
     - 局部 BLAS 命中后，调用 `si->intr = (*renderFromPrimitive)(si->intr)` 将交点坐标、`pError` 误差盒、切向量（乘 $\mathbf{M}$）与表面法线（乘逆转置 $\mathbf{M}^{-\top}$）统一映射回渲染空间，并断言 `CHECK_GE(Dot(si->intr.n, si->intr.shading.n), 0)` 确保极端仿射切变未将着色法线翻折至几何背面；
     - `AnimatedPrimitive` 在建树期调用第 3.10 节导数求根 `MotionBounds` 包络整个快门区间内的扫掠轨迹，求交期按 `r.time` 极分解插值出瞬时刚体/仿射矩阵 $\mathbf{M}(t)$；
     - **`v3 -> v4` CPU / GPU 分治**：第 15 章 GPU 渲染器不再运行上述软件组合树，而是映射为 NVIDIA OptiX 硬件 **IAS（顶层实例树）+ GAS（底层几何树）** 交由 RT Core 固化电路执行。

---

## 7.2 加速结构两大范式对偶：对象划分（BVH）vs 空间划分（Kd-Tree）

- **设计意图（Why）**：暴力遍历全部 $N$ 个图元的时间复杂度为 $O(N)$，百万面片场景单帧路径追踪需 $10^{15}$ 量级求交测试而算力不可行。要将单射线期望求交次数压至对数级 $O(\log N)$，工业界围绕**“切分图元集合”**还是**“切分三维空间”**演化出两条对立路线（首图 b），其全部工程优劣均由下述**单一对偶不变量**严格导出：
  1. **对象划分（BVH —— 切分图元集合，保证图元不重复）**：
     - **核心机理**：每次把当前节点的**图元数组**一分为二，再各自计算紧包左右子集图元的外包 AABB。因为每个图元严格只归属唯一一个叶节点，整棵二叉树最多只有 $N$ 个叶节点与 $N - 1$ 个内部节点（总节点数恒 $\le 2N - 1$），**内存上界在建树前 100% 确定，且天然支持变形网格原地更新包围盒（BVH Refit）**。
     - **固有代价**：不同图元集的外包 AABB 在三维空间中**允许互相重叠**（首图 b 左侧黄色重叠带）。当射线穿过重叠带时两侧子树都必须进入；且即便在近侧子树命中了图元，只要命中的 $t_{\mathrm{hit}}$ 仍大于远侧兄弟盒的入射参数 $t_{\min}$，就无法立即终止，只能收紧 `tMax = tHit` 继续排查远侧盒的重叠部分。
  2. **空间划分（Kd-Tree —— 切分三维空间，保证半空间不重叠）**：
     - **核心机理**：每次用一张轴对齐平面把**空间长方体**切为严格互斥的左右两个半空间。射线沿传播方向可**严格按空间由近及远顺序访问半空间**：一旦在前序半空间命中图元且真实交点确实落在该半空间内部（`rayTMax < nextNode.tMin`），后方所有半空间被 100% 遮挡，遍历**即刻全局终止**。
     - **固有代价**：任何横跨分割平面的图元（首图 b 右侧红色大三角形）都必须**同时复制引用进左右两个子节点**。复杂交错网格中单个大三角形可能被切碎复制进数十个叶节点，导致节点数与索引内存无紧致上界、建树耗时比 BVH 慢数倍至十余倍，且无法支持动态几何 Refit 与现代 GPU RT Core 硬件加速。

| 核心评估维度 | `BVHAggregate`（对象划分，现代渲染标准） | `KdTreeAggregate`（空间划分，对照基准） |
| :--- | :--- | :--- |
| 图元引用与内存上界 | 零复制，节点总数严格不超过 `2N - 1`，内存恒定可控 | 跨分割面图元被多处重复引用，叶索引数组可膨胀数倍 |
| 遍历提前退出能力 | 命中后通过收缩 `tMax` 剪枝更远包围盒，空间重叠带仍需双访 | 半空间严格互斥，交点确认落于当前半空间内即可全局立即退出 |
| 建树复杂度与并行度 | 分桶 SAH 为 `O(N log N)`，莫顿 HLBVH 接近 `O(N)` 且高度无锁并行 | 每层需对 `2N` 边界事件排序扫描，构建慢且并行化复杂 |
| 动态变形与硬件亲和 | 支持网格变形原地 `Refit`；OptiX / DXR / Vulkan RT 硬件固化支持 | 不支持 `Refit`；无主流商用 GPU 硬件固定求交单元支持 |

---

## 7.3 `BVHAggregate`：分桶 SAH、莫顿码 HLBVH 与 32B 缓存行遍历

### 1. 构建期无锁内存模型与同质心退化几何防爆栈双护栏
源码位置：[cpu/aggregates.cpp (L137-L266)](../pbrt-v4/src/pbrt/cpu/aggregates.cpp#L137) · [util/vecmath.h (L1306-L1330)](../pbrt-v4/src/pbrt/util/vecmath.h#L1306)

![同质心几何成因、缺失护栏时的 SAH 爆栈链路与 HLBVH 量化坍缩溢出](assets/ch07_cocentric_aabb_pitfall.png)

- **设计意图（Why）**：
  1. **建树内存锁争用与叶节点间接寻址开销**：多线程建树需动态分配数千万个指针式临时节点 `BVHBuildNode`，直接调系统堆 `new` 会引发严重锁竞争；同时若叶节点图元散落在原始数组各处，每个叶节点还需额外查一次间接索引表。
  2. **普遍存在的“同质心”几何盲区（上图 a）**：BVH 划分图元时使用的是**图元 AABB 的中心点** $\mathbf{c}_k = \frac{1}{2}(\mathbf{p}_{\min,k} + \mathbf{p}_{\max,k})$，而非三角形自身的几何重心 $\mathbf{g}_k = \frac{1}{3}(\mathbf{v}_0+\mathbf{v}_1+\mathbf{v}_2)$。一张普通的轴对齐矩形窗户沿对角线剖分成两个三角形 $T_1, T_2$ 后，**两者的 AABB 都是整张矩形本身**，故 AABB 中心 100% 重合（$\mathbf{c}_1 = \mathbf{c}_2$）。只要遇到双层玻璃窗（4~8 个对角三角形）、正反双面贴花或十字交叉植被面片，就会出现 $N > \mathrm{maxPrimsInNode}\ (4)$ 个图元的质心精确坍缩于同一点 $\mathbf{c}^*$——若无前置护栏，SAH 会把全部 $N$ 个图元投入 0 号桶并因 $N > 4$ 强行按 `b <= 0` 切出 **`(N, 0)` 空切分**，左子树原样递归导致瞬间爆栈崩溃（上图 b）。
- **核心架构与双护栏实现（How）**：
  - **线程局部单调池 + `orderedPrims` 原子连续重排**：各工作线程从独占的 `ThreadLocal<Allocator>`（底层为 `monotonic_buffer_resource` 指针碰撞分配器）无锁分配临时节点，拍平为 `LinearBVHNode[]` 后随作用域一次性整块销毁；建叶节点时通过 `orderedPrimsOffset->fetch_add(n)` 原子预留连续区间并将同叶图元搬移至 `orderedPrims`（建树末尾 `primitives.swap(orderedPrims)`），使叶节点仅存 `{firstPrimOffset, nPrimitives}` 即可连续顺序访存。
  ```cpp
  // buildRecursive 退化几何防爆栈双护栏 (aggregates.cpp:226-265)
  int dim = centroidBounds.MaxDimension();
  // 护栏 1：最长轴跨度为 0 => 三维质心全部坍缩于同一点 c*，任何基于质心坐标的空间切分均不可能分开它们，
  // 立即放弃切分打包为单叶节点返回 (工业级移植若遇 N >= 65536 须改按下标 mid = N / 2 硬切防 uint16_t 溢出)
  if (centroidBounds.pMax[dim] == centroidBounds.pMin[dim]) {
      node->InitLeaf(firstPrimOffset, bvhPrimitives.size(), bounds);
      return node;
  }
  switch (splitMethod) {
  case SplitMethod::Middle:
      midIter = std::partition(..., [dim, pmid](auto &pi) { return pi.Centroid()[dim] < pmid; });
      if (midIter != begin && midIter != end) break;
      // 护栏 2：此处故意不写 break —— 当浮点舍入或重叠偏斜导致 Middle 切出一侧为空时，
      // 直接顺延落入 EqualCounts，由 nth_element 按数组元素位置强制对半切开
  case SplitMethod::EqualCounts:
      std::nth_element(begin, begin + mid, end, ...); break;
  }
  ```

---

### 2. 表面积启发式（SAH）：从 Cauchy–Crofton 投影面积定理到 `v4` 双趟线性扫描
源码位置：[cpu/aggregates.cpp (L267-L379)](../pbrt-v4/src/pbrt/cpu/aggregates.cpp#L267)

![12 桶均匀质心投影与正反向线性扫描计算的 11 个候选切分面 SAH 代价曲线](assets/ch07_sah_binning_and_cost_curve.png)

- **设计意图（Why）**：
  对照上图 (a) 左侧 16 个高密小碎片、中间宽阔空白走廊、右侧 4 个大面片的典型非对称场景：**`EqualCounts`（等数量切分）**强行在左侧簇内部劈开，迫使右子节点把左侧剩余碎片连同整个空白走廊和右侧大面片包进一个巨型 AABB，任何穿过空白走廊的光线都会误撞该盒并付出高昂求交代价；**`Middle`（轴中点切分）**同样无法贴紧几何簇边缘剥离空白。理想切分应在建树期直接最小化**随机射线的期望求交总耗时**。
- **核心几何概率桥梁与结论级公式（How）**：
  - **为什么子盒被击中的条件概率严格等于“表面积之比 $S(B)/S(A)$”，而不是体积比或横截面积比？（Cauchy–Crofton 几何桥梁）**：
    1. 先固定任意一个平行入射方向 $\omega$：均匀随机平行直线击中三维凸体 $B$ 的概率，显然正比于 $B$ 垂直于方向 $\omega$ 的**二维正交投影轮廓面积** $A_\perp(B, \omega)$；
    2. 由积分几何 **Cauchy 表面积定理**，任意三维凸体在单位球面所有方向 $\omega \in \mathcal{S}^2$ 上的平均正交投影面积，**恒等于其三维总表面积的四分之一**（与它是扁平、细长还是球形完全无关）：
       $$\bar{A}_\perp(B) = \frac{1}{4\pi}\int_{\mathcal{S}^2} A_\perp(B, \omega)\,\mathrm{d}\omega = \frac{1}{4}\,S(B)$$
    3. 因此，对于空间中均匀各向同性分布的随机直线（不穿过物体内部起点的外部弦），在已知击中父凸包围盒 $A$ 的条件下，同时击中内部子凸盒 $B \subseteq A$ 的条件概率即为两者平均投影面积之比，常数 $\frac{1}{4}$ 精确约消（**Crofton 定理**）：
       $$P(\text{hit } B \mid \text{hit } A) = \frac{\bar{A}_\perp(B)}{\bar{A}_\perp(A)} = \frac{S(B)}{S(A)}$$
  - **归一化分桶 SAH 代价方程**：
    记父节点包围盒表面积为 $S(A)$，候选切分 $s_i$ 划分出的左右子集图元数与包围盒分别为 $(N_{\mathrm{below}}(i), B_{\mathrm{below}}(i))$ 与 $(N_{\mathrm{above}}(i), B_{\mathrm{above}}(i))$。PBRT 将单个图元求交耗时设为基准单位 $C_{\mathrm{isect}} = 1$，将内部节点平板测试开销设为 $C_{\mathrm{trav}} = \frac{1}{2}$；对比不切分直接建叶节点的代价 $\mathrm{leafCost} = N$，切分后的期望求交代价为：
    $$C(s_i) = \frac{1}{2} + \frac{N_{\mathrm{below}}(i)\,S\big(B_{\mathrm{below}}(i)\big) + N_{\mathrm{above}}(i)\,S\big(B_{\mathrm{above}}(i)\big)}{S(A)}$$
    如上图 (b) 所示，切分面紧贴左簇右边界（`B2|B3`）时左右子盒总表面积骤降，中间空白走廊被彻底暴露在两个子盒外部免测通行，$\min C(s_i) \ll N$。
  - **12 桶均匀量化与 `v3 -> v4` 双趟前缀/后缀 $O(B)$ 扫描优化**：
    - 若对全部 $N$ 个图元精确排序求 $N-1$ 个切分点需 $O(N\log N)$；分桶 SAH 沿最长轴将 `centroidBounds` 均分为固定的 `B = 12` 个桶（一次 $O(N)$ 扫描按 `b = 12 * Offset(c)[dim]` 投桶，**右端点 `Offset == 1.0` 算出的 `b == 12` 须夹紧为 `11` 防越界**），仅评估桶间的 `11` 个候选切分面；
    - PBRT v3 对每个切分面嵌套内层循环重算左右并集盒（$O(B^2)$）；**PBRT v4 改为一趟正向递推前缀并集盒 `boundBelow` 写入左半代价，再一趟反向递推后缀并集盒 `boundAbove` 累加右半代价**，仅需 $2(B-1) = 22$ 次包围盒 `Union` 即在严格 $O(B)$ 时间内定位最优桶；
    - **停止切分与并行粒度**：仅当 `N > maxPrimsInNode || minCost < leafCost` 时执行切分（`Create` 默认设 `maxPrimsInNode = 4` 以摊销叶节点跳转开销，构造函数夹紧上限 `<= 255`）；当当前子树图元数 `> 128 * 1024` 时派生 `ParallelFor(0, 2, ...)` 双线程并行递归，小于该阈值则转入单线程递归避免任务调度开销反超计算本身。

---

### 3. 层次线性包围盒（HLBVH）：莫顿空间填充曲线与两级协同并行建树
源码位置：[cpu/aggregates.cpp (L47-L85, L382-L492, L626-L702)](../pbrt-v4/src/pbrt/cpu/aggregates.cpp#L47) · [util/math.h (L98-L120)](../pbrt-v4/src/pbrt/util/math.h#L98)

![HLBVH 莫顿编码空间分簇与 32 字节缓存行对齐线性节点布局](assets/ch07_hlbvh_morton_and_linear_node.png)

- **设计意图（Why）**：
  自顶向下分桶 SAH 在树的前几层（如根节点面对 $10^8$ 个图元时）必须由极少数线程反复全量读写数 GB 图元数组做投桶与 `std::partition`，受制于主存带宽墙，多核 CPU 与 GPU 在建树初期大量核心闲置，无法满足亿级几何秒级加载或动态变形网格每帧重建。
- **核心空间填充曲线机理与两级建树分工（How，对照上图 a）**：
  1. **为什么 `3 × 10 bit` 位交错莫顿码等价于一棵隐式空间二分层次树？**
     - 将每个图元质心在全局质心盒内的归一化坐标 $[0, 1]^3$ 乘以 $2^{10} = 1024$ 量化为 10 位整数 $x, y, z \in [0, 1023]$（`LeftShift3` 特判 `x == 1024` 减 1 夹紧），通过 4 步位掩码扩张把每个坐标的 10 个比特每隔 2 位摊开，按 `(LeftShift3(z) << 2) | (LeftShift3(y) << 1) | LeftShift3(x)` 交错拼成 **30 位莫顿码**：
       $$m = (z_9 y_9 x_9\ z_8 y_8 x_8\ \dots\ z_0 y_0 x_0)_2 \in [0, 2^{30}-1]$$
     - **几何直觉桥梁**：从最高位第 29 位（$z_9$）向最低位第 0 位（$x_0$）逐位观察，**第 `bitIndex` 位的 `0` 与 `1` 恰好对应将空间沿 `axis = bitIndex % 3`（`2->Z, 1->Y, 0->X`）做一次精确的中点二分**。因此，只要把所有图元按 `mortonCode` 排成一维升序（源码用 **5 趟 × 6-bit = 64 桶的乒乓缓冲 LSD 基数排序 `RadixSort`**，零比较分支、严格 $O(N)$ 完成排序），三维空间中相邻的图元就自动沿 Z 字形分形曲线聚拢为连续数组区间。
  2. **高 12 位与低 18 位的两级混合架构（兼顾并行吞吐与空白剥离质量）**：
     若整棵树从顶到底全按莫顿码中点切分（纯 LBVH），在粗尺度上面对大面积空白走廊时退化为与 `Middle` 相同的低质量包围盒。因此 HLBVH 将 30 位莫顿码切为上下两段分治：

| 莫顿码位段区间 | 空间几何尺度与物理分工 | 构建算法与关键参数设计依据 |
| :--- | :--- | :--- |
| **高 12 位 `[29 .. 18]`**<br>（每轴高 4 位：`z9..x6`） | 将全局空间划分为 `16 × 16 × 16 = 4096` 个粗体素；前缀相同的连续图元段打包为一个独立 `LBVHTreelet` | 收集所有已建好的数千个 Treelet 根节点，在顶层运行 **`buildUpperSAH`**；此处遍历代价从 `0.5f` 调低至 **`0.125f`**——因为顶层树的“叶节点”不再是单个三角形，而是整棵 Treelet 子树，测一次顶层盒相对遍历整棵子树便宜约 8 倍 |
| **低 18 位 `[17 .. 0]`**<br>（每轴低 6 位：`z5..x0`） | 每个粗体素内部继续做最多 18 层轴轮转二分（预先为每个 Treelet 一次性批分配 `2*n - 1` 个节点槽位） | 数千个 Treelet 启动 **`ParallelFor` 完全无锁并行**运行 `emitLBVH`：因数组已按莫顿码排好序，当前位若首尾相同则无空节点直接跳过，若首尾不同则必单调从 `0` 变 `1`，直接用 `FindInterval` 在 $O(\log n)$ 内二分定位跳变分割点 |

- **两项源码边界深度审计**：
  1. **为什么 `buildUpperSAH`（[aggregates.cpp#L652](../pbrt-v4/src/pbrt/cpu/aggregates.cpp#L652)）的 `CHECK_NE` 在正常有限浮点坐标下不会触发**：官方源码在此留有 `// FIXME` 与 `CHECK_NE(centroidBounds.pMax[dim], centroidBounds.pMin[dim])`。由浮点单调性可证：任意两个不同 12 位莫顿前缀的 Treelet $U \neq V$ 必在某轴 $d$ 上分属不同粗体素（$\forall i \in U, \forall j \in V,\ c_{i,d} < c_{j,d}$）；在 $U$ 中取达到右边界 $B_U = \max_{i\in U} p_{\max,i,d}$ 的图元 $j^*$，因并集左界 $A_U \le p_{\min,j^*,d}$ 且浮点加法保单调，必有外包并集盒中心 $\frac{1}{2}(A_U + B_U) \le c_{j^*,d} < c_{k^*,d} \le \frac{1}{2}(A_V + B_V)$，故不同 Treelet 外包 AABB 中心在分界轴上严格分离。
  2. **大场景微小高模“量化同质心”导致 `uint16_t` 叶节点溢出（见图 2c，[aggregates.cpp#L443, L500](../pbrt-v4/src/pbrt/cpu/aggregates.cpp#L443)）**：全局 $1024^3$ 均匀网格在 $10\,\mathrm{km}$ 地形中的单格物理宽度达 $9.76\,\mathrm{m}$；若格内放有一块 $5\,\mathrm{cm}$、含 $80,000$ 个三角形的精细怀表，全部 $80,000$ 个面片会量化出完全相同的 30 位莫顿码，使 `emitLBVH` 耗尽至 `bitIndex == -1` 强行生成 `nPrimitives = 80,000` 的单叶节点，在 `flattenBVH` 中触发 `uint16_t`（上限 `65,535`）断言崩溃或截断丢面。工程实现应在 `bitIndex == -1 && N > maxPrimsInNode` 时改按数组下标 `N / 2` 对半硬切。

---

### 4. `32B` 缓存行对齐线性节点与无分支防 `NaN` 平板遍历
源码位置：[cpu/aggregates.cpp (L126-L135, L494-L620)](../pbrt-v4/src/pbrt/cpu/aggregates.cpp#L126) · [util/vecmath.h (L1573-L1607)](../pbrt-v4/src/pbrt/util/vecmath.h#L1573)

- **设计意图（Why）**：
  光线追踪 70% 以上的算力消耗在 BVH 节点遍历的内存停顿与平板求交指令上：指针式树节点（~`56 Bytes` 且堆地址散乱）每次顺指针跳转都会引发缓存未命中（Cache Miss）；朴素平板求交每个节点需做 6 次慢速浮点除法与 3 次方向正负 `if-swap` 分支；且当轴向平行射线恰好贴在包围盒边界面上时，会出现 `0 * Inf = NaN` 导致静默漏交。
- **三大硬件亲和与数值稳健设计机理（How，对照前图 3b）**：
  1. **DFS 前序免左指针拍平与 64B 缓存行双节点对齐（`alignas(32) LinearBVHNode`）**：
     - 精确压入 `32 Bytes`：`Bounds3f bounds (24B)` + `union { primitivesOffset; secondChildOffset; } (4B)` + `uint16_t nPrimitives (2B，0 标识内部节点，>0 标识叶节点)` + `uint8_t axis (1B)` + `1B 对齐填充`；
     - 按**深度优先前序（Pre-Order DFS）**顺序写入连续数组后，任意内部节点 `idx` 的**左子节点恒紧邻存放于 `idx + 1`**——不仅省去 4 字节左指针，更让 CPU 读取 `nodes[idx]` 所在的 64B 缓存行时，高概率已将左子节点 `nodes[idx + 1]` 一并预取入 L1 Cache；`union` 仅需存储右子树跳转下标 `secondChildOffset`。
  2. **Kay–Kajiya 平板求交的三项无分支与防 `NaN` 改造**：
     - **几何充要条件**：三维 AABB 是 X、Y、Z 三对平行平板区间的交集；射线与盒子相交当且仅当三个轴的**最大进入参数不超过最小离开参数**（$\max(t_{x,\min}, t_{y,\min}, t_{z,\min}) \le \min(t_{x,\max}, t_{y,\max}, t_{z,\max})$），且区间与 $[0, t_{\max})$ 重叠；
     - **预计算倒数与符号下标消除除法和分支**：在遍历循环外每条射线仅算一次 `invDir = 1 / ray.d` 与布尔符号下标 `dirIsNeg[3] = {invDir < 0}`。在节点内直接用 `bounds[dirIsNeg[axis]]` 取出射线最先碰到的近端平面、`bounds[1 - dirIsNeg[axis]]` 取出远端平面，**零浮点除法、零方向 `if` 分支**；
     - **`1 + 2 * gamma(3)` 远端膨胀与反写 `>` 规避 `NaN` 漏交**：远端离开参数乘上误差上界因子 `1 + 2 * gamma(3)` 防止薄盒擦边射线因浮点舍入导致 $t_{\min} > t_{\max}$ 漏交；同时**故意反写失配条件为大于号 `>`**——当射线平行并贴在某边界面上时（`bounds - o == 0` 且 `invDir == Inf`），乘法产出 `NaN`，而 IEEE 754 规定 `NaN > anything` 恒返回 `false`，使该边界射线安全留在相交分支内。
  3. **方向自适应近侧优先遍历（Front-to-Back）与动态 `tMax` 收缩剪枝**：
     内部节点读取构建期记录的分割轴 `axis` 与射线符号 `dirIsNeg[axis]`，始终**立即迈向空间上更靠近射线起点的那个子节点，而把较远的兄弟节点压入固定栈 `nodesToVisit[64]`**。一旦近侧叶节点命中图元，立刻收缩射线距离上限 `tMax = si->tHit`——此后栈中弹出的远侧子树若整体位于新 `tMax` 之后，在平板测试入口即被整棵剪除（阴影遮挡 `IntersectP` 则无需找最近点，任意首次命中立即 `return true` 短路返回）。

  ```cpp
  // 5 参数无分支防 NaN 平板求交 (vecmath.h:1573) 与近侧优先压栈核心片段 (aggregates.cpp:552)
  Float tMin  = (bounds[dirIsNeg[0]].x - o.x) * invDir.x;
  Float tMax  = (bounds[1 - dirIsNeg[0]].x - o.x) * invDir.x * (1 + 2 * gamma(3));
  Float tyMin = (bounds[dirIsNeg[1]].y - o.y) * invDir.y;
  Float tyMax = (bounds[1 - dirIsNeg[1]].y - o.y) * invDir.y * (1 + 2 * gamma(3));
  if (tMin > tyMax || tyMin > tMax) return false; // 0 * Inf = NaN 时 > 恒为 false，保守不漏交

  // 内部节点按射线沿分割轴正负方向决定先访左孩子(idx+1)还是先跳右孩子(secondChildOffset)
  if (dirIsNeg[node->axis]) {
      nodesToVisit[toVisitOffset++] = currentNodeIndex + 1; // 远侧左孩子压栈延后
      currentNodeIndex = node->secondChildOffset;           // 优先进入近侧右孩子以尽早收缩 ray.tMax
  } else {
      nodesToVisit[toVisitOffset++] = node->secondChildOffset;
      currentNodeIndex = currentNodeIndex + 1;
  }
  ```

---

## 7.4 `KdTreeAggregate`：8B 位域节点、$2N$ 扫描线 SAH 与区间裁剪

源码位置：[cpu/aggregates.h (L74-L105)](../pbrt-v4/src/pbrt/cpu/aggregates.h#L74) · [cpu/aggregates.cpp (L735-L1165)](../pbrt-v4/src/pbrt/cpu/aggregates.cpp#L735)

- **设计意图（Why）**：
  Kd-Tree 因跨分割面图元复制导致节点总数远多于 BVH；但它的每个子空间均由轴对齐超平面切出，**无需像 BVH 那样在每个节点里耗费 24 字节存储三维包围盒**，而只需存储 **1 个标量切分坐标 `split`**，改为在遍历栈上动态维护射线在当前半空间内的参数区间 $[t_{\min}, t_{\max}]$。这使单节点可极致压缩至 **`8 Bytes`（单条 64B 缓存行一次容纳 8 个节点）**。
- **三大核心构建与遍历机制（How）**：
  1. **`alignas(8) KdTreeNode` 极致位域复用与单图元原地内联**：
     - 前 `4 Bytes` 为三态 `union`：内部节点存切分面位置 `Float split`；**当叶节点仅含 1 个图元时（默认 `maxPrims = 1`），直接把图元序号原地存入 `onePrimitiveIndex`**，彻底省去向外部 `primitiveIndices` 数组的二次内存寻址；多图元叶节点才存偏移 `primitiveIndicesOffset`。
     - 后 `4 Bytes` `uint32_t flags`：低 2 位 `flags & 3` 编码 `X(0) / Y(1) / Z(2) / Leaf(3)`；高 30 位 `flags >> 2` 在内部节点存右孩子下标 `aboveChild`（左孩子同为 `node + 1`），在叶节点存 `nPrimitives`。
  2. **$2N$ `BoundEdge` 扫描线如何自动惩罚跨面复制 + 两项深层启发修正**：
     - **扫描线双计数机理**：最大深度限制为经验界 $D_{\max} = \operatorname{round}(8 + 1.3\lfloor\log_2 N\rfloor)$。沿当前轴提取所有 $N$ 个图元包围盒的左端点 `Start(pMin)` 与右端点 `End(pMax)` 共 $2N$ 个边界事件并按 `(t, type)` 排序（其中枚举序强制 `EdgeType::Start < EdgeType::End`）。初始化 `nBelow = 0, nAbove = N`，扫描面从左向右推进至事件 `edgeT` 时：**遇 `End` 先令 `--nAbove` $\to$ 评估切分代价 $\to$ 遇 `Start` 再令 `++nBelow`**。如此，任何横跨 `edgeT` 的图元（`pMin < edgeT < pMax`）其左端早已使 `nBelow` 加 1，而右端尚未使 `nAbove` 减 1，**天然同时计入 `nBelow` 与 `nAbove` 两侧**，在 SAH 公式中精确反映了跨面重复存储的真实求交惩罚：
       $$C_{\mathrm{kd}}(t_{\mathrm{edge}}) = C_{\mathrm{trav}} + C_{\mathrm{isect}}\,(1 - b_{\mathrm{empty}})\,\frac{N_{\mathrm{below}}\,S(B_{\mathrm{below}}) + N_{\mathrm{above}}\,S(B_{\mathrm{above}})}{S(A)}$$
     - **`emptyBonus` 空空间剥离奖励**（默认当 `nBelow == 0 || nAbove == 0` 时 $b_{\mathrm{empty}} = 0.5$，否则为 $0$）：主动将贴着几何外缘一刀切出大片零图元空叶节点的代价打对折，让射线零求交飞跃空白区；
     - **换轴重试与 `badRefines == 3` 延迟终止**：若最长轴上所有图元均顶满父盒外壁找不到内部切点（`bestAxis == -1`），轮换另外两轴重试（`retries < 2`）；更关键的是，三维角落的空白往往需要沿 X、Y、Z **连切两到三刀**才能真正剥离出空盒（前两刀单独看因跨面复制可能导致局部 `bestCost > leafCost`），因此只要未劣化至 `bestCost > 4 * leafCost && N < 16`，每条递归链允许最多容忍 **3 次** `badRefines` 铺垫切分。
  3. **射线参数区间 $[t_{\min}, t_{\max}]$ 的三态平面裁剪遍历**：
     先与根节点总包围盒求交得出初始段 $[t_{\min}, t_{\max}]$；每到内部节点算出射线与分割面的交点参数 $t_{\mathrm{split}} = (\mathrm{split} - o_{\mathrm{axis}})\cdot d_{\mathrm{inv,axis}}$，按起点所在侧定出近侧 `firstChild` 与远侧 `secondChild` 后，按 $t_{\mathrm{split}}$ 落点直接分流（且每轮循环顶部检查 `if (rayTMax < tMin) break;` 实现严格由近及远提前退出）：

| 分割面交点 `tSplit` 与当前有效段 `[tMin, tMax]` 的几何位置 | 射线在当前节点内穿过的半空间 | 遍历动作（零多余压栈） |
| :--- | :--- | :--- |
| `tSplit > tMax` 或 `tSplit <= 0`（分割面在当前段终点前方，或在射线起点背后） | 整段有效射线全部落在近侧半空间 | 直接令 `node = firstChild`，远侧半空间被完全排除 |
| `tSplit < tMin`（射线在进入当前节点之前早已跨过了该分割面） | 整段有效射线全部落在远侧半空间 | 直接令 `node = secondChild`，近侧半空间被完全跳过 |
| `tMin <= tSplit <= tMax`（分割面把当前有效线段一分为二） | 先穿近侧 `[tMin, tSplit]`，后穿远侧 `[tSplit, tMax]` | 远侧段 `{secondChild, tSplit, tMax}` 压栈待访；收紧当前 `tMax = tSplit` 立即进入 `firstChild` |

---

## 7.5 直觉盲区与静默缺陷速查表（Intuitive Pitfall & Invariant Audit）

| 故障表象 | 直觉盲区（为什么容易想当然写错） | 核心不变量与源码判据 |
| :--- | :--- | :--- |
| **含缩放的实例模型阴影漏光、多实例前后遮挡错乱** | 习惯性对逆变换后的局部射线方向 `d_local` 调了 `Normalize()`，破坏了内外参数 `t` 的比例等价；或未传 `&tMax` 扣除局部起点误差逃逸步长 `dt` | 保持 `d_local = M_inv * d` **不归一化**以锁死内外参数 `t` 数值 1:1 相等，且必须调 `ApplyInverse(r, &tMax)` 同步扣减 `*tMax -= dt` |
| **镂空树叶主视图正常，但地面投出实心矩形黑影** | 以为阴影射线 `IntersectP` 只测几何遮挡即可跳过材质贴图，未评估 `alpha` 遮罩；或穿透续追时仍传原始 `tMax` | `alpha != nullptr` 时 `IntersectP` 必须委托完整 `Intersect`；同图元穿透续追必须传缩减上限 `tMax - tHit` 防越过光源误击后墙 |
| **普通双层玻璃窗或十字草丛导入即触发建树爆栈崩溃** | 误把“BVH 质心”当成三角形重心，没意识到矩形对角剖分双三角形的 **AABB 中心 100% 重合**，触发 SAH 全落 0 号桶切出 `(N, 0)` | 切分前必查 `centroidBounds.pMax[dim] == pMin[dim]`；且当同质心或莫顿位耗尽遇 `N >= 65536` 时须按下标 `N / 2` 硬切防 `uint16_t` 溢出 |
| **正交视图或轴对齐墙角接缝处出现周期性黑色漏交像素** | 平板求交正向写成了“满足 `tMin <= tyMax` 则命中”；未考虑擦面平行射线 `0 * Inf = NaN` 会令 `<=` 恒返 `false` | 远端平板乘 `1 + 2 * gamma(3)` 覆盖舍入误差，且**必须反写失配条件**（`tMin > tyMax` 时返 `false`），利用 `NaN > x == false` 保守保留相交 |
| **Kd-Tree 中完全平贴在坐标轴平面上的零厚度墙壁整块消失** | 图元 `pMin == pMax == tSplit` 时，若边界排序令 `End` 排在 `Start` 前，左右分类循环 `< bestOffset` 与 `> bestOffset` 会同时漏掉它 | 枚举定义必须保证 `EdgeType::Start < EdgeType::End`（同坐标下先入后出），确保零厚度共面图元必归入其中一侧子节点 |
| **Kd-Tree 命中近侧叶节点后立即 `break`，导致远处大面遮住近处小物** | 误以为“挂在近侧叶节点里的图元，其交点也一定在近侧半空间内”——跨分割面的大三角形虽被复制进近侧叶，真实交点 `tHit` 却可能落在 `tSplit` 后方 | 叶节点命中后仅允许收紧 `rayTMax = tHit` 并继续弹栈，必须由循环顶部 `rayTMax < nextNode.tMin` 验证交点确实不越界方可全局终止 |
