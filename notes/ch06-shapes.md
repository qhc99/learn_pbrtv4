# Ch 06. Shapes — 全章无损高密度笔记

> **核心主线**：以 `TaggedPointer` 零虚表多态构建六类核心几何形体（`Sphere / Cylinder / Disk / Triangle / BilinearPatch / Curve`），解决三大底层几何计算难题：**① 数值稳健求交**（二次曲面切向距离判别式防大坐标相消、Woop 2013 射线空间水密三角形求交、双线性曲面直纹共面二次方程、Wang 定理自适应细分毛发求交）；**② 低方差面光源立体角采样**（球体张角圆锥与小角泰勒展开、Arvo 球面三角形 + 余弦双线性预扭曲、Ureña 球面矩形采样）；**③ 严格 IEEE 754 浮点舍入误差管理**（$\gamma_n$ 误差上界、`Interval` 定向舍入区间算术、逐形体 `pError` 误差包围盒与法向逃逸 `OffsetRayOrigin` 自交防护，彻底淘汰魔法常数 `tMin = 1e-4`）。
> **对应源码**：[base/shape.h](../pbrt-v4/src/pbrt/base/shape.h) · [shapes.h](../pbrt-v4/src/pbrt/shapes.h) · [shapes.cpp](../pbrt-v4/src/pbrt/shapes.cpp) · [util/float.h](../pbrt-v4/src/pbrt/util/float.h) · [util/math.h](../pbrt-v4/src/pbrt/util/math.h) · [ray.h](../pbrt-v4/src/pbrt/ray.h) · [util/splines.h](../pbrt-v4/src/pbrt/util/splines.h) · [util/sampling.cpp](../pbrt-v4/src/pbrt/util/sampling.cpp) · [util/mesh.h](../pbrt-v4/src/pbrt/util/mesh.h)

---

## 6.1 `Shape` 抽象接口、坐标空间权衡与双重采样契约

### 1. 局部物体空间 vs 渲染空间存储权衡与法线手性异或法则
源码位置：[base/shape.h (L32-L65)](../pbrt-v4/src/pbrt/base/shape.h#L32) · [shapes.h (L27-L98)](../pbrt-v4/src/pbrt/shapes.h#L27)

- **设计意图（Why）**：
  - `Shape` 仅封装纯粹的**几何定义与采样运算**（不含材质与发光属性，材质绑定由第 7 章 `GeometricPrimitive` 完成），在 PBRT v4 中以 6 类型 `TaggedPointer` 取代 v3 虚基类（**v4 架构变更**：新增原生四角面片 **`BilinearPatch`** 消除非平面四边形剖分折痕，移除极少使用的 v3 `Cone / Paraboloid / Hyperboloid`）。
  - 几何图元在哪个坐标系下求交面临“内存开销 vs 每次求交矩阵乘法开销”的直接冲突：解析二次曲面只有中心在原点、轴对齐时才满足最简方程 $x^2+y^2+z^2=r^2$；而一个网格含数千万个三角形，若每次射线求交都做一次矩阵逆变换，ALU 开销将不可接受。
- **核心架构选型与法线翻转准则（How & Where）**：
  1. **两类坐标存储策略**：
     - **解析形体与曲线（`Sphere / Cylinder / Disk / Curve`）**：内部持有 `renderFromObject` 与 `objectFromRender` 变换指针；求交时将射线从渲染空间逆变换至**物体局部空间（Object Space）**求解标准方程，再把交点 `SurfaceInteraction` 正变换回渲染空间。
     - **高密网格形体（`Triangle / BilinearPatch`）**：在加载 `TriangleMesh / BilinearPatchMesh` 时，**一次性将所有顶点预变换至渲染空间（`CameraWorld`）**！求交全程直接在渲染空间运行，零矩阵变换开销（场景级网格实例化复用则交由第 7 章 `TransformedPrimitive` 在 BVH 上层拦截处理）。
  2. **法线朝向异或铁律 `flipNormal = reverseOrientation ^ transformSwapsHandedness`**：
     - PBRT 默认由参数偏导叉积 $\mathbf{n} = \operatorname{Normalize}(\partial\mathbf{p}/\partial u \times \partial\mathbf{p}/\partial v)$ 定义左手系外法线（面光源仅沿外法线半球发光）。
     - 用户可通过 `ReverseOrientation` 显式要求翻转内外侧；同时，若物体变换矩阵含镜像反射（$\det(M_{3\times 3}) < 0$，`SwapsHandedness() == true`），将局部空间算出的切向量 $\partial\mathbf{p}/\partial u, \partial\mathbf{p}/\partial v$ 变换到渲染空间后，其叉积方向会被镜像反转一次！
     - 因此当且仅当两者**异或为真**（只有一个翻转生效）时对法线乘 `-1`；若同时开启反向且含镜像变换，两次反转负负得正。
  3. **核心接口全集**：
     - `Bounds()`（渲染空间 AABB，供 BVH 构建）与 **`NormalBounds()`**（**v4 新增**：返回 `DirectionCone` 法线方向包围锥，供第 12 章 `BVHLightSampler` 构建空间+方向感知光源树剪枝背向光源！）；
     - `Intersect(ray, tMax)`（返回完整微分几何 `ShapeIntersection`）与 `IntersectP(ray, tMax)`（阴影遮挡快路径，跳过偏导与纹理坐标计算）；
     - **双模式采样与 PDF 接口**（供 `DiffuseAreaLight` 直接光照 NEE 调用）：
       - **无上下文均匀面积采样** `Sample(Point2f u)`：在形体表面按恒定面积密度 $p_A(\mathbf{p}) = \frac{1}{\mathrm{Area}}$ 抽样（用于光子发射 `SampleLe`）；
       - **带着色参考点的立体角采样** `Sample(const ShapeSampleContext &ctx, Point2f u)`：站在待着色点 `ctx.p()` 视角，直接对光源张开的**有效立体角**重要性采样，返回转换至立体角测度下的 $p_\omega(\omega_{\mathrm{i}})$！若某形体退化回面积采样兜底，统一按雅可比公式转换密度（当分母点积为 $0$ 导致 `IsInf(pdf)` 时严格返回空/零防 `NaN`）：
         $$p_\omega(\omega_{\mathrm{i}}) = p_A(\mathbf{p}_{\mathrm{light}})\,\frac{\|\mathbf{p}_{\mathrm{light}} - \mathbf{p}_{\mathrm{ctx}}\|^2}{|\mathbf{n}_{\mathrm{light}}\cdot(-\omega_{\mathrm{i}})|}$$

---

## 6.2–6.4 二次曲面族（`Sphere / Cylinder / Disk`）与 Weingarten 法线微分

源码位置：[shapes.h (L107-L812)](../pbrt-v4/src/pbrt/shapes.h#L107) · [shapes.cpp (L33-L142)](../pbrt-v4/src/pbrt/shapes.cpp#L33)

### 1. 为什么经典判别式 $b^2 - 4ac$ 在远景小物体求交时会彻底失效？—— 切向最近点判别式
- **问题瓶颈（Why）**：
  将射线 $\mathbf{o} + t\mathbf{d}$ 代入球面 $x^2+y^2+z^2=r^2$ 得 $a t^2 + b t + c = 0$，其中 $a = \|\mathbf{d}\|^2$，$b = 2(\mathbf{o}\cdot\mathbf{d})$，$c = \|\mathbf{o}\|^2 - r^2$。
  假设相机距离一颗半径 $r = 0.01\,\mathrm{m}$ 的小球 $\|\mathbf{o}\| = 1000\,\mathrm{m}$（比值 $10^5$）：此时 $\|\mathbf{o}\|^2 = 10^6$，而 $r^2 = 10^{-4}$——在 32 位单精度 `float`（约 7 位十进制有效数字）下计算 $c = 10^6 - 10^{-4}$，**球半径信息 $10^{-4}$ 在减法中直接丢失殆尽**！紧接着计算 $b^2 - 4ac$ 是两个高达 $4\times 10^6$ 的近似相等大数相减（灾难性相消），求出的小球边缘呈锯齿阶梯状碎裂甚至整颗球漏交消失！
- **核心数值重构机制（How）**（Hearn & Baker 切向投影法，`shapes.h:161-180, 621-642`）：
  1. **先消去大距离再平方**：射线距离原点（球心）最近点的参数为 $t_{\mathrm{proj}} = -\frac{\mathbf{o}\cdot\mathbf{d}}{\|\mathbf{d}\|^2} = -\frac{b}{2a}$。在一次线性向量减法中直接算出球心到射线的**垂直距离向量** $\mathbf{v} = \mathbf{o} - \frac{b}{2a}\mathbf{d}$：此时 $1000\,\mathrm{m}$ 的巨大轴向距离在线性减法中已被精确抵消，$\|\mathbf{v}\|$ 的量级与微小的半径 $r = 0.01\,\mathrm{m}$ 同处于 $10^{-2}$ 量级！利用平方差公式恒等变形判别式：
     $$\Delta = b^2 - 4ac \equiv 4 a \big(r^2 - \|\mathbf{v}\|^2\big) = 4 a \big(r + \|\mathbf{v}\|\big)\big(r - \|\mathbf{v}\|\big)$$
     全过程采用追踪舍入上下界的区间类型 `Interval` 求值；若 `discrim.LowerBound() < 0` 则严格无交点。
  2. **防相消韦达定理求根**：禁止同时使用 $-b \pm \sqrt{\Delta}$（当 $b > 0$ 时 $-b + \sqrt{\Delta}$ 再次大数相消），统一先计算同号相加的辅助量 $q$，再用韦达定理求另一根：
     $$q = -\frac{1}{2}\Big(b + \operatorname{sign}(b)\sqrt{\Delta}\Big), \qquad t_0 = \frac{q}{a}, \qquad t_1 = \frac{c}{q}$$
  3. **交点径向重投影精化（Intersection Refinement）**：用浮点 `o + t * d` 算出的初始交点受 $t$ 误差影响可能轻微偏离球面，源码立即执行一步 `pHit *= radius / Distance(pHit, (0,0,0))`（柱面同理对 $(x,y)$ 重投影，`Disk` 直接赋值 `pHit.z = height`），将交点强行拉回精确曲面流形上，使残余误差界从与射线距离挂钩骤降为仅与物体半径成正比的紧致上界（球面 $\gamma_5|\mathbf{p}_{\mathrm{hit}}|$、柱面 $\gamma_3(|x|, |y|, 0)$、圆盘严格 `0`）！

---

### 2. 参数化曲面法线偏导通用公式：第一/第二基本形式与 Weingarten 方程
源码位置：[shapes.h (L254-L271)](../pbrt-v4/src/pbrt/shapes.h#L254)

- **设计意图（Why）**：第 3.11 节与第 10 章计算曲面上反射/折射后光线微分（`RayDifferential`）的发散度（如凸面镜发散、凹面镜汇聚纹理滤波核）必须知道单位法线随参数 $(u, v)$ 的变化率 $(\partial\mathbf{n}/\partial u, \partial\mathbf{n}/\partial v)$。直接对带根号归一化的 $\mathbf{n}(u,v) = \frac{\mathbf{p}_u \times \mathbf{p}_v}{\|\mathbf{p}_u \times \mathbf{p}_v\|}$ 硬求偏导极其繁琐且易出错；微分几何 **Weingarten 方程**给出了适用于任意二阶可微参数曲面（`Sphere / Cylinder / BilinearPatch` 全部复用）的统一矩阵闭式解。
- **核心推导（How）**：
  记一阶切向量为 $\mathbf{p}_u = \frac{\partial\mathbf{p}}{\partial u}, \mathbf{p}_v = \frac{\partial\mathbf{p}}{\partial v}$，二阶偏导为 $\mathbf{p}_{uu}, \mathbf{p}_{uv}, \mathbf{p}_{vv}$，单位法线为 $\mathbf{n} = \operatorname{Normalize}(\mathbf{p}_u \times \mathbf{p}_v)$。
  - 因为 $\mathbf{n}\cdot\mathbf{n} \equiv 1$，两边对 $u$ 求导得 $2\,\mathbf{n}\cdot\mathbf{n}_u = 0 \implies$ **$\mathbf{n}_u$ 和 $\mathbf{n}_v$ 严格躺在该点切平面 $\operatorname{span}\{\mathbf{p}_u, \mathbf{p}_v\}$ 内**，必可写为切向量的线性组合！
  - 又因为 $\mathbf{n}\cdot\mathbf{p}_u \equiv 0$，两边对 $u$ 求导得 $\mathbf{n}_u\cdot\mathbf{p}_u = -\mathbf{n}\cdot\mathbf{p}_{uu}$。定义曲面**第一基本形式（度量张量）系数** $E, F, G$ 与**第二基本形式（曲率投影）系数** $e, f, g$：
    $$E = \mathbf{p}_u\cdot\mathbf{p}_u, \quad F = \mathbf{p}_u\cdot\mathbf{p}_v, \quad G = \mathbf{p}_v\cdot\mathbf{p}_v$$
    $$e = \mathbf{n}\cdot\mathbf{p}_{uu}, \quad f = \mathbf{n}\cdot\mathbf{p}_{uv}, \quad g = \mathbf{n}\cdot\mathbf{p}_{vv}$$
  - 联立 $2\times 2$ 线性方程组并用克拉默法则求逆（分母 $EG - F^2 = \|\mathbf{p}_u \times \mathbf{p}_v\|^2$ 在源码中用 FMA `DifferenceOfProducts(E, G, F, F)` 防相消，并在球极点 `EGF2 == 0` 时特判 `invEGF2 = 0` 防除零），即得 Weingarten 公式：
    $$\frac{\partial\mathbf{n}}{\partial u} = \frac{f F - e G}{E G - F^2}\,\mathbf{p}_u + \frac{e F - f E}{E G - F^2}\,\mathbf{p}_v, \qquad \frac{\partial\mathbf{n}}{\partial v} = \frac{g F - f G}{E G - F^2}\,\mathbf{p}_u + \frac{f F - g E}{E G - F^2}\,\mathbf{p}_v$$

| 二次曲面类 | 裁剪参数与定义域 | 精确表面积 `Area()` | 关键求交与采样边界特判 |
| :--- | :--- | :--- | :--- |
| `Sphere` | `zMin, zMax` 截球冠/球带；`phiMax` 截经度楔形 | `phiMax * r * (zMax - zMin)`（阿基米德球带定理：等于等高外接圆柱侧面积！） | 极点 `(x=0, y=0)` 处特判 `pHit.x = 1e-5 * r` 防 `atan2(0,0)` 与 `zRadius` 除零；近根 `t0` 被裁剪掉时必须继续尝试远根 `t1`（光线穿过切口击中球内壁） |
| `Cylinder` | `zMin, zMax` 高度；`phiMax` 角度 | `phiMax * r * (zMax - zMin)` | `di.x == 0 && di.y == 0`（平行于柱轴）时 $a=0$ 自动无解返回；二阶导 $\mathbf{p}_{uv} = \mathbf{p}_{vv} = \mathbf{0} \implies f=g=0, \mathbf{n}_v = \mathbf{0}$ |
| `Disk` | 高度 `height`；外径 `radius`、内径 `innerRadius`（圆环）；`phiMax` | `0.5 * phiMax * (r^2 - r_in^2)` | 平面法线恒定 $\mathbf{n}_u = \mathbf{n}_v = \mathbf{0}$；**源码实现局限提示**（`shapes.h:510`）：`Disk::Sample(u)` 直接对整圆 `radius` 做同心采样，未裁剪 `innerRadius > 0` 或 `phiMax < 2*Pi`（仅未裁剪完整圆盘用作面光源时严格精确） |

---

### 3. `Sphere` 球体立体角圆锥重要性采样与小角度泰勒防下溢
源码位置：[shapes.h (L293-L392)](../pbrt-v4/src/pbrt/shapes.h#L293)

- **设计意图（Why）**：球形光源（太阳、灯泡）若按整个球面 $4\pi$ 均匀采面积，背向着色点 $\mathbf{p}_{\mathrm{ref}}$ 的后半球（超过 $50\%$ 样本）100% 自遮挡作废！从球外一点 $\mathbf{p}_{\mathrm{ref}}$ 看去，半径为 $r$、球心距为 $d = \|\mathbf{p}_c - \mathbf{p}_{\mathrm{ref}}\|$ 的球体恰好张开一个**半顶角满足 $\sin\theta_{\max} = \frac{r}{d}$ 的正圆锥**——只需在该立体角圆锥内均匀采样方向即可实现 100% 命中可见前半球。
- **核心几何定位与小角泰勒级数防下溢（How）**：
  1. **球内点前置特判**：先沿指向球心方向调用 `pOrigin = ctx.OffsetRayOrigin(pCenter)`（防止表面刚位于球壳外侧的着色点因浮点误差误判进球内），若 $\|\mathbf{p}_{\mathrm{origin}} - \mathbf{p}_c\|^2 \le r^2$，球体包围了整个 $4\pi$ 视野，回退至均匀球面积采样并乘雅可比。
  2. **远距离小张角泰勒展开（防 $1 - \cos\theta_{\max} == 0$ 致命下溢）**：
     标准均匀圆锥采样令 $\cos\theta = 1 - u_0(1 - \cos\theta_{\max})$，立体角 PDF 为 $\frac{1}{2\pi(1 - \cos\theta_{\max})}$。但当球很远（如模拟太阳，$\theta_{\max} \approx 0.26^\circ$）时，$\sin^2\theta_{\max} \approx 2\times 10^{-5}$，单精度下 $\cos\theta_{\max} = \sqrt{1 - \sin^2\theta_{\max}}$ 精度严重损失，$1 - \cos\theta_{\max}$ 甚至下溢归零引发除零 `Inf`！
     源码在 $\theta_{\max} < 1.5^\circ$（`sin2ThetaMax < 0.00068523f`）时切换为二阶泰勒展开 $1 - \cos\theta \approx \frac{1}{2}\sin^2\theta$：
     $$1 - \cos\theta_{\max} \approx \frac{1}{2}\sin^2\theta_{\max}, \qquad \sin^2\theta = u_0\,\sin^2\theta_{\max}, \qquad \cos\theta = \sqrt{1 - \sin^2\theta}$$
  3. **免求交余弦定理闭式定位球面点**：
     抽得视线偏移角 $\theta$ 与方位角 $\phi = 2\pi u_1$ 后，无需发射射线做二次方程求交——在由“参考点 $\mathbf{p}_{\mathrm{ref}}$、球心 $\mathbf{p}_c$（边长 $d$）、球面交点 $\mathbf{p}$（对边 $r$）”构成的平面三角形中，直接解算球心角 $\alpha$（球心指向参考点轴与球面外法线的夹角）：
     $$\cos\alpha = \frac{\sin^2\theta}{\sin\theta_{\max}} + \cos\theta\sqrt{1 - \frac{\sin^2\theta}{\sin^2\theta_{\max}}}$$
     （推导：由正弦定理 $\sin(\alpha + \theta) = \frac{d}{r}\sin\theta = \frac{\sin\theta}{\sin\theta_{\max}}$，因近侧交点 $\alpha + \theta \ge \frac{\pi}{2}$ 故 $\cos(\alpha + \theta) = -\sqrt{1 - \sin^2\theta/\sin^2\theta_{\max}}$，展开 $\cos\alpha = \cos((\alpha+\theta) - \theta)$ 即得上式！）从而一步写出球面点 $\mathbf{p} = \mathbf{p}_c + r\,\mathbf{n}$。

---

## 6.5 三角形网格、Woop 水密求交与球面三角形乘积采样

源码位置：[util/mesh.h (L24-L47)](../pbrt-v4/src/pbrt/util/mesh.h#L24) · [shapes.h (L819-L1192)](../pbrt-v4/src/pbrt/shapes.h#L819) · [shapes.cpp (L168-L438)](../pbrt-v4/src/pbrt/shapes.cpp#L168) · [util/sampling.cpp (L28-L161)](../pbrt-v4/src/pbrt/util/sampling.cpp#L28)

![水密三角形求交与参考点球面三角形立体角采样](assets/ch06_watertight_triangle_and_solid_angle.png)

### 1. 极致紧凑存储（8 字节 `Triangle`）与无裂缝置换细分
- **设计意图（Why）**：现代生产场景常含数千万至上亿个三角形。若每个 `Triangle` 对象各自拷贝 3 个顶点坐标、法线、UV 和变换指针（百余字节），内存与缓存带宽将瞬间耗尽。
- **架构机制**：
  - 共享网格数据统一存于 `TriangleMesh`（顶点数组经全局 `BufferCache` 哈希去重，相同缓冲在内存中仅存一份），而进入 BVH 叶节点的单个 **`Triangle` 仅占 `8 Bytes`**（两个 32 位整数 `meshIndex` 与 `triIndex`）。
  - **无裂缝置换贴图细分 `TriQuadMesh::Displace`**（`util/mesh.h:91-170`, `shapes.cpp:1422-1455`）：当 PLY 网格挂载 `displacement` 贴图时，递归将**渲染空间最长边**二分，直到所有边长 `< maxDist`；通过哈希表 `HashMap<std::pair<int, int>, int> edgeSplit` 缓存已切分边的中点顶点索引，确保相邻三角形在共享边上同步分裂，绝不产生 T 型裂缝（T-Junctions），最后并行沿顶点法线偏移 `p[i] += d * n[i]` 并重算法线。

---

### 2. 水密射线-三角形求交算法（Woop, Benthin & Wald 2013）
- **问题瓶颈（为什么不用经典的 Möller–Trumbore 算法？）**：
  Möller–Trumbore 算法通过计算 $\mathbf{d} \times (\mathbf{p}_2 - \mathbf{p}_0)$ 等混合积直接解重心坐标。对于共享同一条边 $(\mathbf{p}_1, \mathbf{p}_2)$ 的两个相邻三角形 $A=(\mathbf{p}_0, \mathbf{p}_1, \mathbf{p}_2)$ 与 $B=(\mathbf{p}_3, \mathbf{p}_2, \mathbf{p}_1)$，算法在判断射线落在该共享边的哪一侧时，分别混入了各自不共享的第三个顶点 $\mathbf{p}_0$ 和 $\mathbf{p}_3$ 参与浮点叉乘！由于浮点乘法与减法不满足结合律，当一条光线精确打在共享边上时，完全可能对三角形 $A$ 算出 $b_0 = -10^{-8} < 0$（判在界外）、同时对三角形 $B$ 也算出 $b'_0 = -10^{-8} < 0$（也判在界外）——**光线直接从封闭网格的接缝处漏穿过去**，造成暗室漏光白点或黑色像素裂缝！
- **核心机制：射线空间三步变换 + 二维有向边函数（How，对照上图 a）**（`IntersectTriangle`，`shapes.cpp:168-269`）：
  核心思想是：**先用仅依赖射线 $(\mathbf{o}, \mathbf{d})$ 本身的仿射变换，把射线变换成局部空间的 $+Z$ 轴（起点在原点 $(0,0,0)$，方向为 $(0,0,1)$）**；于是三维射线-三角形求交退化为**二维平面上判断原点 $(0, 0)$ 是否落在投影三角形内部**！
  1. **第 1 步（平移至射线起点）**：$\mathbf{p}_{it} = \mathbf{p}_i - \mathbf{o}$（$i=0,1,2$）。
  2. **第 2 步（主轴循环置换防除零与大斜率）**：找出射线方向绝对值最大的分量下标 $k_z = \arg\max_{k\in\{0,1,2\}} |d_k|$（只要 $\mathbf{d}\neq \mathbf{0}$，必有 $|d_{k_z}| > 0$，彻底杜绝平行除零，且保证后续剪切斜率 $|d_{k_x}/d_{k_z}| \le 1$ 数值最稳！），按循环顺序令 $k_x = (k_z+1)\bmod 3,\ k_y = (k_x+1)\bmod 3$ 置换 $\mathbf{d}$ 与三个顶点（循环置换行列式为 $+1$，保持三角形环绕正负号不变）。
  3. **第 3 步（剪切对齐至 $+Z$ 轴）**：记 $S_x = -d_x/d_z,\ S_y = -d_y/d_z,\ S_z = 1/d_z$，对顶点横向施加剪切（延后 $Z$ 缩放以省去未命中时的 3 次乘法）：
     $$x'_i = p_{it,x} + S_x\,p_{it,z}, \qquad y'_i = p_{it,y} + S_y\,p_{it,z}$$
  4. **第 4 步（2D 有向边函数与双精度决断——100% 水密的数学根源）**：
     计算原点 $(0, 0)$ 与三条有向边围成的有向二倍面积（利用 FMA `DifferenceOfProducts`）：
     $$e_0 = x'_1 y'_2 - y'_1 x'_2, \qquad e_1 = x'_2 y'_0 - y'_2 x'_0, \qquad e_2 = x'_0 y'_1 - y'_0 x'_1$$
     - **水密性严格证明**：注意 $x'_1, y'_1, x'_2, y'_2$ **只取决于射线 $(\mathbf{o}, \mathbf{d})$ 和共享边的两个端点 $(\mathbf{p}_1, \mathbf{p}_2)$，与第三个顶点 $\mathbf{p}_0$ 毫无关系**！在相邻三角形 $B$ 中，该共享边方向相反 $(\mathbf{p}_2 \to \mathbf{p}_1)$，算出的边函数为 $x'_2 y'_1 - y'_2 x'_1 \equiv -e_0$（IEEE 754 浮点数满足 $a - b = -(b - a)$ 比特级精确反号！）。若单精度下恰好出现 `e0 == 0 || e1 == 0 || e2 == 0`，源码第 `211-221` 行立即升级为 `double` 重新计算叉差，彻底消除单精度下溢导致的符号模糊！
     - **同号内外判定**：若 $(e_0, e_1, e_2)$ 既有负数又有正数，则 $(0,0)$ 在三角形外，立即剔除；同为非负（正面击中）或同为非正（背面击中）且行列式 $\det = e_0 + e_1 + e_2 \neq 0$ 时命中！
  5. **第 5 步（重心坐标、免除法前置范围裁剪与保守正距离误差界 $\delta_t$）**：
     - 令 $z'_i = S_z\,p_{it,z}$，缩放距离 `tScaled` $= e_0 z'_0 + e_1 z'_1 + e_2 z'_2$。在执行昂贵的 `1 / det` 除法前，先按 `det` 正负号直接测试 `tScaled` 是否落在 $(0, t_{\max}\cdot\det)$ 内以快速淘汰区间外三角形；
     - 通过后计算 $\mathrm{invDet} = 1 / \det$，重心坐标即为面积比 $b_i = e_i \cdot \mathrm{invDet}$（天然满足 $b_i \in [0, 1]$），命中距离 $t = \mathrm{tScaled} \cdot \mathrm{invDet}$；
     - **保守正值门限 `t <= deltaT`**（`shapes.cpp:248-265`）：推导 $t$ 在平移、剪切与内积中的最坏累积浮点误差上界 $\delta_t$，若 $t \le \delta_t$（无法 100% 确信真实 $t_{\mathrm{true}} > 0$）则拒绝该交点，配合 `OffsetRayOrigin` 实现双重防自交。
     - **交点重心插值精化**（`shapes.h:922, 929`）：最终三维交点**不用 `ray(t)` 计算**，而用顶点凸组合 **`pHit = b0 * p0 + b1 * p1 + b2 * p2`** 计算！这不仅保证交点严格锁死在三角形平面包络内，更让交点误差界 $\mathbf{p}_{\mathrm{error}} = \gamma_7(|b_0\mathbf{p}_0| + |b_1\mathbf{p}_1| + |b_2\mathbf{p}_2|)$ 与射线飞行距离 $t$ 完全脱钩！

---

### 3. 三角形 UV 偏导退化保护与球面三角形立体角 + 余弦双线性扭曲采样
- **偏导解算与退化兜底**（`shapes.h:899-1007`）：
  由 $\mathbf{p}_i - \mathbf{p}_2 = (u_i - u_2)\frac{\partial\mathbf{p}}{\partial u} + (v_i - v_2)\frac{\partial\mathbf{p}}{\partial v}$（$i=0,1$）建立 $2\times 2$ 矩阵求逆解出 $\frac{\partial\mathbf{p}}{\partial u}, \frac{\partial\mathbf{p}}{\partial v}$（若提供了逐顶点插值法线 `mesh->n`，同样用该矩阵解出着色法线偏导 $\frac{\partial\mathbf{n}_s}{\partial u}, \frac{\partial\mathbf{n}_s}{\partial v}$）。当美术 UV 重叠退化导致 $|\det| < 10^{-9}$ 或切向量共线时，源码绝不放弃赋零，而是对几何法线（必要时转 `double` 算叉积防极细三角形下溢）与法线差向量调用 `CoordinateSystem` 构造合法正交切标架，确保反射光线的光线微分依然有界可用。
- **球面三角形立体角采样 + v4 双线性余弦乘积扭曲**（`shapes.h:1053-1174`, `sampling.cpp:28-107`，见前图 b）：
  - **意图**：倾斜或距着色点很近的大三角形面光源，近端张开的立体角比远端大数十倍；按平面面积均匀采样会在远端浪费大量样本并在近端产生剧烈火萤噪点。
  - **机制**：
    1. **数值稳定区间门控**：先调用第 3.8 节 Girard 定理求三角形对参考点张开的立体角 $\Omega = \mathrm{SolidAngle}(\mathbf{p}_{\mathrm{ref}})$；当 $\Omega < 3\times 10^{-4}\,\mathrm{sr}$（极小远处三角形，球面三角函数易精度退化且平面近似已极准）或 $\Omega > 6.22\,\mathrm{sr}$（几乎盖满整个半球）时，安全回退至均匀面积采样 `SampleUniformTriangle(u)`。
    2. **PBRT v4 新增余弦乘积预扭曲（Warp Product Sampling）**：被积函数不仅含光源立体角，还含着色点接收面的朗伯余弦 $|\mathbf{n}_s \cdot \omega_{\mathrm{i}}|$！源码在将随机数 $\mathbf{u} \in [0,1)^2$ 送入 Arvo 球面采样前，先检查 Arvo 映射的四个参数角点 $(0,0),(1,0),(0,1),(1,1)$ 分别对应球面三角形顶点 $(\mathbf{p}_1, \mathbf{p}_1, \mathbf{p}_0, \mathbf{p}_2)$，算出四个角点处的接收余弦权重 $w_k = \max(0.01, |\mathbf{n}_s \cdot \omega_k|)$（`0.01` 保底防止掠射零概率死区），先通过 `u = SampleBilinear(u, w)` 将均匀样本扭曲向接收余弦更大的顶点一侧，并将 PDF 乘上 `BilinearPDF(u, w)`！
    3. **Arvo (1995) 保立体角采样**：利用 Girard 角盈公式 $\Omega = \alpha + \beta + \gamma - \pi$，令子球面三角形目标面积为 $\Omega' = u_0 \Omega$，由球面余弦定理解出边 $\widehat{\mathbf{a}\mathbf{c}}$ 上的分割点 $\mathbf{c}'$，再沿大圆弧 $\widehat{\mathbf{b}\mathbf{c}'}$ 均匀插值余弦 $\cos\theta = 1 - u_1(1 - \mathbf{c}'\cdot\mathbf{b})$ 得到精确出射方向 $\omega$，最后与原平面三角形求重心坐标还原交点。

---

## 6.6 双线性曲面片（`BilinearPatch` — PBRT v4 新增原生四边形图元）

源码位置：[shapes.h (L1271-L1539)](../pbrt-v4/src/pbrt/shapes.h#L1271) · [shapes.cpp (L906-L1374)](../pbrt-v4/src/pbrt/shapes.cpp#L906) · [util/sampling.cpp (L163-L220)](../pbrt-v4/src/pbrt/util/sampling.cpp#L163)

- **设计意图（Why）**：影视工业建模（Maya / Pixar SubD / 四边面拓扑）大量使用非共面的空间四边形网格。若强行沿某条对角线（`p00-p11` 或 `p10-p01`）将其拆成两个平面三角形，不仅破坏了模型对称性，还会在高光与阴影终止线上暴露出明显的硬折痕伪影。PBRT v4 原生引入双线性曲面：
  $$P(u, v) = (1 - u)(1 - v)\mathbf{p}_{00} + u(1 - v)\mathbf{p}_{10} + (1 - u)v\mathbf{p}_{01} + u v\,\mathbf{p}_{11}, \qquad (u, v) \in [0, 1]^2$$
  （几何本质：当四点不共面时，它是**双曲抛物面 / 马鞍面**，属于**双重直纹面**——固定任意 $u$，随 $v$ 变化的等参线是一条三维直线；固定任意 $v$，随 $u$ 变化的等参线也是一条三维直线！）。
- **直纹共面二次方程求交机制（GARP / Ramsey et al. 2004，`IntersectBilinearPatch`）**：
  1. **消去 $v$ 化为关于 $u$ 的一元二次方程**：
     固定参数 $u$，对应的 $u$-等参直线起点为 $\mathbf{p}_{u0} = \operatorname{Lerp}(u, \mathbf{p}_{00}, \mathbf{p}_{10})$，方向向量为 $\mathbf{d}_u = \operatorname{Lerp}(u, \mathbf{p}_{01}, \mathbf{p}_{11}) - \mathbf{p}_{u0}$。
     射线 $\mathbf{o} + t\mathbf{d}$ 与该三维直线相交的充要条件是**两直线共面**，即起点差向量与两方向向量的混合积为零：
     $$(\mathbf{p}_{u0} - \mathbf{o}) \cdot (\mathbf{d} \times \mathbf{d}_u) = 0$$
     由于 $\mathbf{p}_{u0}$ 和 $\mathbf{d}_u$ 都是关于 $u$ 的一次线性函数，该混合积展开后**恰好是关于 $u$ 的一元二次方程 $a u^2 + b u + c = 0$**（当四边形退化为平面梯形/矩形时 $a = 0$，`Quadratic` 自动退化求解一次方程 $-c/b$）！源码中巧妙利用端点值整理系数以减少误差：
     $$a = \big((\mathbf{p}_{10} - \mathbf{p}_{00}) \times (\mathbf{p}_{01} - \mathbf{p}_{11})\big)\cdot\mathbf{d}, \quad c = \big((\mathbf{p}_{00} - \mathbf{o}) \times \mathbf{d}\big)\cdot(\mathbf{p}_{01} - \mathbf{p}_{00})$$
     $$b = \big((\mathbf{p}_{10} - \mathbf{o}) \times \mathbf{d}\big)\cdot(\mathbf{p}_{11} - \mathbf{p}_{10}) - (a + c)$$
  2. **三维行列式反解 $(v, t)$**：
     对落入 $u_k \in [0, 1]$ 的每个实根（马鞍面最多可能被同一条射线刺穿 **2 次**，故需同时检验 $u_1, u_2$ 取最近合法 $t$！），令公垂向量 $\mathbf{n}_\perp = \mathbf{d} \times \mathbf{d}_u$，在正交补充基 $\{\mathbf{d}, \mathbf{d}_u, \mathbf{n}_\perp\}$ 下用 $3\times 3$ 行列式（克拉默法则）直接解两直线最近点对应的 $v$ 与 $t$，并用自适应阈值 `eps = gamma(30) * (...)` 过滤 $t \le \mathrm{eps}$ 的近零伪自交。
- **三路自适应采样选型（When & Where）**：
  1. 若挂载了二维发光贴图 `emissionfilename`（如窗外城市夜景灯箱） $\to$ 直接由 `PiecewiseConstant2D` 按贴图亮度采样 $(u, v)$；
  2. 若为平面矩形（`IsRectangle(mesh) == true`，四点共面且到中心距离相等） $\to$ 立体角采样调用 **Ureña et al. (2013) 球面矩形解析采样 `SampleSphericalRectangle`** 并叠加双线性接收余弦扭曲；
  3. 若为扭曲非矩形马鞍面 $\to$ 用四角面积雅可比 $\|\mathbf{p}_u \times \mathbf{p}_v\|$ 构造 `SampleBilinear` 近似均匀面积采样，最后除以真实局部雅可比 $\|\mathbf{p}_u \times \mathbf{p}_v\|$ 保证严格无偏。

---

## 6.7 毛发与草叶曲线（`Curve`：三次 Bézier 极花表示与 Wang 定理递归求交）

源码位置：[util/splines.h (L18-L109)](../pbrt-v4/src/pbrt/util/splines.h#L18) · [shapes.h (L1195-L1264)](../pbrt-v4/src/pbrt/shapes.h#L1195) · [shapes.cpp (L460-L900)](../pbrt-v4/src/pbrt/shapes.cpp#L460)

![Curve 毛发射线正交平面投影递归细分与三类截面法线](assets/ch06_curve_recursive_intersection.png)

### 1. 为什么不能用三角网格建毛发？—— 极花（Blossoming）统一表示与预分段 BVH
- **设计意图（Why）**：一颗人类头颅约有 $10$ 万根头发、一片草地有数百万片草叶。若把每根弯曲细长发丝三角化成圆柱管，不仅产生上亿个狭长退化三角形，而且单根斜向长发丝的轴对齐包围盒（AABB）体积巨大且绝大部分为空腔，导致无数无关光线频繁进入叶节点测试。
- **核心机制（How）**：
  1. **三次 Bézier 极花（Blossoming, $b(u_0, u_1, u_2)$）统一转换**（`util/splines.h:18-109`）：
     三次 Bézier 曲线 $p(u) = (1-u)^3\mathbf{p}_0 + 3(1-u)^2 u\mathbf{p}_1 + 3(1-u)u^2\mathbf{p}_2 + u^3\mathbf{p}_3$ 的三线性对称**极花算子** $b(u_0, u_1, u_2)$ 依次用 $u_0, u_1, u_2$ 做三层 de Casteljau 线性插值，满足对角还原性质 $b(u, u, u) = p(u)$。利用极花算子可一行代码完成：
     - **任意子区间 $[u_{\min}, u_{\max}]$ 的精确控制点提取**：四个新控制点即为 $b(u_{\min}, u_{\min}, u_{\min})$、$b(u_{\min}, u_{\min}, u_{\max})$、$b(u_{\min}, u_{\max}, u_{\max})$、$b(u_{\max}, u_{\max}, u_{\max})$；
     - **B 样条转 Bézier 与二次升阶**：在 `Curve::Create` 中将输入的二次曲线或均匀 B 样条全部无损统一为 4 控制点三次 Bézier。
  2. **`CurveCommon` 共享 + 预切分紧致包围盒**：
     每段完整曲线共享一份 `CurveCommon`（4 个控制点与首尾宽度 `width[0..1]`），CPU 端默认按 `splitdepth = 3` 均分为 $2^3 = 8$ 个仅占 `16 Bytes`（`common*` + `uMin, uMax`）的 `Curve` 子段送入 BVH，使轴对齐包围盒紧贴弯曲轨迹（注：GPU 模式下 `sd = 0`，交由 OptiX 硬件曲线单元直接切分）。

---

### 2. 射线正交平面投影与 Wang 定理闭式深度递归求交（对照上图 a、b）
源码位置：[shapes.cpp (L552-L734)](../pbrt-v4/src/pbrt/shapes.cpp#L552)

1. **射线局部空间最优旋转对齐（最小化 2D 包围盒空腔）**：
   通过 `LookAt(ray.o, ray.o + ray.d, dx)` 将控制点变换到以射线为 $+Z$ 轴的坐标系（射线在 XY 投影平面上坍缩为原点 $(0, 0)$）。**关键细节**：这里“向上参考轴”专门选为 `dx = Cross(ray.d, cpObj[3] - cpObj[0])`（垂直于曲线首尾弦线）！这迫使投影后的曲线首尾连线严格沿着 $Y_{\mathrm{ray}}$ 轴竖直摆放（而非斜向 $45^\circ$ 对角线摆放），使投影 2D AABB 的宽度缩至极限，大幅提升首轮 `Overlaps(rayBounds, curveBounds)` 的早期剔除率！
2. **Wang 定理预先锁定递归深度 `maxDepth`（消除运行时弯曲度检测）**：
   如果每次递归都现场测算曲线平直度，分支与浮点开销很大。**Wang's Theorem** 证明：对控制点二阶差分曲率上界 $L_0 = \max_{i\in\{0,1\}} \|\mathbf{p}_i - 2\mathbf{p}_{i+1} + \mathbf{p}_{i+2}\|_\infty$，每做一次中点二分，控制多边形与真实三次曲线的最大偏差缩小为原来的 $\frac{1}{4}$！因此只需在入口处按容差 $\epsilon = \frac{\max(w_0, w_1)}{20}$ 一次性算出精确细分深度（限制在 `[0, 10]` 层）：
   $$r_0 = \left\lfloor \frac{1}{2}\log_2\!\left(\frac{6\sqrt{2}\,L_0}{8\,\epsilon}\right) \right\rfloor = \left\lfloor \log_4\!\left(\frac{3\sqrt{2}\,L_0}{4\,\epsilon}\right) \right\rfloor$$
3. **递归剪枝与叶节点圆盘距离判定**：
   - `depth > 0`：调用 `SubdivideCubicBezier` 中点二分，仅对膨胀半宽后仍包含射线 $(0, 0) \times [0, \|\mathbf{d}\| t_{\max}]$ 的子段递归；
   - `depth == 0`：叶节点已近似直线段。先用起点切线 $\mathbf{p}_1 - \mathbf{p}_0$ 与终点切线 $\mathbf{p}_3 - \mathbf{p}_2$ 做半平面点积裁剪端盖外侧点；再将原点 $(0, 0)$ 正交投影到弦 $\mathbf{p}_0 \to \mathbf{p}_3$ 上求得局部归一化参数 $w \in [0, 1]$，精确求值曲线点 $\mathbf{p}_c = p(w)$，当且仅当横向距离平方 $p_{c,x}^2 + p_{c,y}^2 \le \left(\frac{w_{\mathrm{hit}}}{2}\right)^2$ 且 $p_{c,z} \in [0, \|\mathbf{d}\| t_{\max}]$ 时命中！
4. **三类曲线截面模式选型（见上图 b）**：
   - **`Flat`**：扁平广告牌条带，始终正对入射光线，渲染最快，适合远景密集毛发（配合第 9.9 章 `HairBxDF` 内部自行积分方位角 $h \in [-1, 1]$，此时必须选 `Flat`！）；
   - **`Cylinder`**：在命中点将横向切线 `dpdvPlane` 按横向坐标 $v \in [0, 1]$ 绕曲线切向旋转 $\theta \in [-90^\circ, +90^\circ]$，伪造出完整的半圆柱法线渐变，适合使用普通塑料/漫反射 BSDF 的特写管状物体；
   - **`Ribbon`**：由端点法线球面线性插值（SLERP）决定真实三维丝带朝向 $\mathbf{n}_{\mathrm{hit}}$，表观有效碰撞宽度按视角倾角余弦缩窄为 $w_{\mathrm{hit}}\frac{|\mathbf{n}_{\mathrm{hit}}\cdot\mathbf{d}|}{\|\mathbf{d}\|}$，适合扁平草叶与羽毛。

---

## 6.8 浮点舍入误差严格管理（IEEE 754、$\gamma_n$、`Interval` 与 `OffsetRayOrigin`）

源码位置：[util/float.h (L40-L356)](../pbrt-v4/src/pbrt/util/float.h#L40) · [util/math.h (L818-L984)](../pbrt-v4/src/pbrt/util/math.h#L818) · [ray.h (L75-L108)](../pbrt-v4/src/pbrt/ray.h#L75) · [util/transform.cpp (L271-L303)](../pbrt-v4/src/pbrt/util/transform.cpp#L271)

![浮点误差包围盒 pError 与 OffsetRayOrigin 自交逃逸几何证明](assets/ch06_fp_error_and_ray_offset.png)

### 1. 为什么传统光追里的魔法常数 `tMin = 1e-4` 必然顾此失彼？（对照上图 a、b）
- **问题瓶颈（Why）**：
  光线击中表面算出浮点交点 $\mathbf{p}$ 后，由于舍入误差，$\mathbf{p}$ 往往略微沉在真实几何表面**下方**。发射阴影光线或次级散射光线时，若不处理起点，光线会在 $t \approx 0$ 处再次击中刚刚离开的同一个图元（产生满屏黑色斑点，即**阴影粉刺 Shadow Acne**）。
  传统玩具渲染器用固定截断阈值 `t > tMin`（如 `1e-4`）硬跳过近处交点，在工程生产中存在**两个无解死穴**：
  1. **尺度失配（见上图 b）**：IEEE 754 浮点绝对误差正比于坐标量级 $\|\mathbf{p}\|$。在亚毫米精细结构（珠宝、发丝间隙 $< 0.1\,\mathrm{mm}$）处，`1e-4 m` 比整个几何厚度还大，阴影光线直接跳过遮挡物造成**接缝漏光**；而在百米远景（$\|\mathbf{p}\| > 100\,\mathrm{m}$）处，1 个 ULP 的误差已超过 `1e-4`，黑斑重新爆发。
  2. **掠射角斜穿放大（见上图 a 橙色虚线）**：当出射光线 $\mathbf{w}$ 几乎贴着表面切向掠射（与法线夹角 $\theta \to 89^\circ$）时，即便交点仅下沉了微小的垂直厚度 $d$，射线在误差层内部斜向穿行的路径长度也会按 **$\frac{d}{\cos\theta}$ 放大数十至数百倍**！任何固定 `tMin` 在掠射边缘都会崩溃。

---

### 2. IEEE 754 相对误差公理与 Higham $\gamma_n$ 累积误差代数
- **机器精度 $\varepsilon_{\mathrm{m}}$（`MachineEpsilon`）**：
  IEEE 754 单精度 `float` 含 1 位符号、8 位指数、23 位显式尾数（加上隐含前导 `1` 共 24 位有效二进制位）。标准默认“向最近偶数舍入（Round to Nearest Even）”保证任意基本四则与开方运算 $\circledast \in \{\oplus, \ominus, \otimes, \oslash, \sqrt{\cdot}\}$ 的结果等于**精确数学结果乘上相对扰动 $(1 + \delta)$**：
  $$x \circledast y = (x * y)(1 + \delta), \qquad |\delta| \le \varepsilon_{\mathrm{m}}$$
  其中 **`MachineEpsilon`** $\varepsilon_{\mathrm{m}}$ 为 $1.0$ 处半个 ULP 的宽度（注意 `std::numeric_limits<float>::epsilon()` 定义为 $1.0$ 到下一个浮点数的整步间距 $2^{-23}$，故源码第 `43` 行必须乘 `0.5`！）：
  $$\varepsilon_{\mathrm{m}} = \frac{1}{2} \times 2^{-23} = 2^{-24} \approx 5.9604645 \times 10^{-8}$$
- **$\gamma_n$ 累积上界推导（`gamma(n)`，`util/float.h:195-197`）**：
  当一个表达式连续经历 $n$ 次浮点舍入时，累积扰动因子形如 $\prod_{i=1}^n (1 + \delta_i)^{\pm 1}$（其中 $|\delta_i| \le \varepsilon_{\mathrm{m}}$）。由 Higham (2002) 引理（前提 $n \varepsilon_{\mathrm{m}} < 1$），存在 $\theta_n$ 使得 $\prod_{i=1}^n (1 + \delta_i)^{\pm 1} = 1 + \theta_n$，其绝对值严格有上界 $\gamma_n$：
  $$|\theta_n| \le \gamma_n \triangleq \frac{n\,\varepsilon_{\mathrm{m}}}{1 - n\,\varepsilon_{\mathrm{m}}}$$
  - **区间包含传递律**（推导任意表达式 `pError` 的四条代数积木）：
    1. $(1 \pm \gamma_i)(1 \pm \gamma_j) \subseteq (1 \pm \gamma_{i+j})$；
    2. 两个近似值相加：$\big(a(1 \pm \gamma_i)\big) \oplus \big(b(1 \pm \gamma_j)\big) \in (a + b) \pm \gamma_{\max(i,j)+1}(|a| + |b|)$（注意误差项必须取**绝对值之和 $|a| + |b|$**，这也是为何三角形重心插值 `pError` 写作 `gamma(7) * (|b0*p0| + |b1*p1| + |b2*p2|)`！）。

---

### 3. 定向舍入位运算（`NextFloatUp / Down`）与 `Interval` 保守区间算术
- **设计意图（Why）**：二次曲面求交或运动包围盒求根中可能出现复杂的非线性相消，手工逐项推导 $\gamma_n$ 过于繁琐；需要一套通用的 **`Interval` `[low, high]` 类型**，在每一步加减乘除开方中保证精确真值 $x_{\mathrm{true}} \in [\mathrm{low}, \mathrm{high}]$ 恒成立。
- **跨 CPU / GPU 定向舍入实现机制（How）**（`util/float.h:164-328`）：
  - **GPU 端**：直接调用 CUDA 硬件原生定向舍入指令 `__fadd_rd / __fadd_ru`、`__fmul_rd / __fmul_ru`、`__fsqrt_rd / __fsqrt_ru`（零状态切换开销，紧致到单个 ULP）。
  - **CPU 端**：修改 x86 MXCSR 浮点控制寄存器改变全局舍入模式会阻塞 CPU 乱序流水线、开销极高且破坏编译器优化！因此 PBRT 在默认最近舍入算完 `a + b` 后，直接调用位级函数 **`NextFloatUp` / `NextFloatDown`** 向外推开 1 个 ULP：
    - IEEE 754 二进制编码具有精妙的**字典序单调性**：对于正有限浮点数，将 32 位比特视作无符号整数 `uint32_t ui` 直接 **`++ui`**，恰好跳到严格更大的下一个相邻浮点数（甚至自动无缝进位跨越指数阶梯！）；对于负浮点数则相反（`--ui` 变大，`++ui` 变小）。
    - **两处极易遗漏的边界特判**：① `IsInf(v)` 时直接原样返回，防止 `++ui` 把 `+Inf` 溢出成 `NaN`；② **`-0.0f` 与 `+0.0f` 符号统一**：`NextFloatUp` 首行必须将 `-0.f` 归一化为 `+0.f`（否则对 `-0.f` 即 `0x80000000` 执行 `--ui` 会变成 `0x7fffffff` `NaN` 或跳错方向！）。

---

### 4. 逐形体 `pError` 传播与法向逃逸偏移 `OffsetRayOrigin` / `SpawnRayTo`

| 形体或操作阶段 | 误差包围盒半宽 `pError` 公式 | 误差紧致化的核心几何原因 |
| :--- | :--- | :--- |
| `Disk` 求交 | `(0, 0, 0)` | 局部平面直接赋值精确常数 `pHit.z = height` |
| `Cylinder` 求交 / 采样 | `gamma(3) * (abs(x), abs(y), 0)` | 命中后向半径为 `r` 的精确圆周做径向重投影，消除了射线距离 $t$ 误差 |
| `Sphere` 求交 / 采样 | `gamma(5) * abs(pHit)` | 命中后向半径为 `r` 的精确球面重投影，仅保留三维距离开方与缩放的 5 步舍入 |
| `BilinearPatch` 求交 / 采样 | `gamma(6) * (abs(p00) + abs(p01) + abs(p10) + abs(p11))` | 由 $(u, v) \in [0,1]^2$ 对四个顶点做三次 `Lerp` 凸组合插值生成交点 |
| `Triangle` 求交 | `gamma(7) * (abs(b0*p0) + abs(b1*p1) + abs(b2*p2))` | 不用 `o + t*d`，改用重心坐标凸组合插值顶点，误差与射线飞行距离 $t$ 彻底脱钩 |
| `Curve` 求交 | `(hitWidth, hitWidth, hitWidth)` | 曲线表面本身在中心线周围半径 `hitWidth / 2` 内近似，直接以线宽保守包络 |
| `Transform` 空间变换 | `(gamma(3)+1) * abs(M) * errIn + gamma(3) * (abs(M*p) + abs(T))` | 局部空间算出的 `Point3fi` 变换回渲染空间时，线性叠加传入误差与矩阵乘加自身误差 |

- **`OffsetRayOrigin(pi, n, w)` 几何完备性证明（对照前图 a）**（`ray.h:75-92`）：
  已知计算的浮点交点为 $\mathbf{p}$，真实精确交点 $\mathbf{p}_{\mathrm{true}}$ 必位于三维轴对齐误差盒 $[\mathbf{p} - \boldsymbol{\delta}, \mathbf{p} + \boldsymbol{\delta}]$（其中 $\boldsymbol{\delta} = \text{pi.Error()} \ge \mathbf{0}$）内部某处，且真实表面在局部与法线为 $\mathbf{n}$（单位向量）的切平面重合。
  - **问：沿着法线 $\mathbf{n}$ 方向，误差盒内任意一点相对中心 $\mathbf{p}$ 的最大有向垂直距离 $d$ 是多少？**
    对任意误差偏移 $\mathbf{e} \in [-\delta_x, \delta_x] \times [-\delta_y, \delta_y] \times [-\delta_z, \delta_z]$，由绝对值不等式：
    $$\mathbf{n} \cdot \mathbf{e} = n_x e_x + n_y e_y + n_z e_z \le |n_x|\delta_x + |n_y|\delta_y + |n_z|\delta_z = \operatorname{Dot}\!\big(\operatorname{Abs}(\mathbf{n}),\ \boldsymbol{\delta}\big) \triangleq d$$
    （该上界在误差盒的极值角点 $e_k = \operatorname{sign}(n_k)\delta_k$ 处精确取到！）
  - **两步逃逸操作**：
    1. 根据出射光线 $\mathbf{w}$ 射向表面外侧（$\mathbf{w}\cdot\mathbf{n} > 0$）还是穿透进内侧（$\mathbf{w}\cdot\mathbf{n} < 0$），取 $\mathbf{offset} = \pm d\,\mathbf{n}$，计算 $\mathbf{p}_o = \mathbf{p} \oplus \mathbf{offset}$；
    2. **防加法向内舍入的最后 1-ULP 推进**：因为浮点加法 $\mathbf{p} \oplus \mathbf{offset}$ 自身可能向零侧舍入半个 ULP 导致刚刚踩在极值切平面内侧，源码对三个分量判断：若 `offset[i] > 0` 则调用 `NextFloatUp(po[i])`，若 `offset[i] < 0` 则调用 `NextFloatDown(po[i])`！
    由此保证新起点 $\mathbf{p}_o$ **严格越过最坏切平面之外**——无论出射光线 $\mathbf{w}$ 的掠射角多么极端，射线永远背离误差层向外飞行，零伪自交且偏移量紧贴局部 ULP（在近景处仅为 $10^{-7}\,\mathrm{m}$ 量级，零漏光）！
- **双端阴影连接光线防护 `SpawnRayTo`**（`ray.h:103-108`）：
  当从表面点 `pFrom` 向面积光源上的采样点 `pTo` 发射阴影测试射线时，不仅起点可能自交着色表面，**终点也可能提前撞上面光源表面自身而被误判为“被遮挡”**！因此 `SpawnRayTo(pFrom, nFrom, time, pTo, nTo)` 同时将 `pFrom` 朝终点侧调用 `OffsetRayOrigin` 推出至 `pf`、并将终点 `pTo` 朝起点侧推出至 `pt`，构造射线 `Ray(pf, pt - pf)`，且在求交时测试区间上限设为 `tMax = 1 - ShadowEpsilon`（`ShadowEpsilon = 0.0001f`），双端闭环杜绝伪阴影。

---

## 全章核心知识链路总结（架构心智地图）

1. **多态与空间解耦**：6 类 `Shape` 通过 `TaggedPointer` 静态分发；高频网格（8 字节 `Triangle`、`BilinearPatch`）预变换至 `CameraWorld` 渲染空间换取零矩阵开销求交，解析二次曲面与 `Curve` 逆变换射线至局部空间求交。
2. **四大求交算法核心**：二次曲面用**切向距离平方差 $4a(r+L)(r-L)$ + 重投影**消除远距离相消；`Triangle` 用 **Woop 射线空间剪切 2D 边函数 + `double` 零点决断**保证共享边 100% 水密无裂缝；`BilinearPatch` 利用**直纹面共面混合积二次方程**直接求交非平面四边形；`Curve` 利用**极花算子 + 射线正交投影 + Wang 定理闭式细分深度**高效求交亚像素发丝。
3. **面光源低方差采样**：全部升级为面向参考点 `ctx` 的**立体角测度重要性采样**（球体圆锥 + $1.5^\circ$ 泰勒展开、Arvo 球面三角形 + 余弦双线性预扭曲、Ureña 球面矩形）。
4. **严谨浮点误差闭环**：以 IEEE 754 $\varepsilon_{\mathrm{m}} = 2^{-24}$、$\gamma_n$ 界与 `NextFloatUp/Down` 定向舍入 `Interval` 为数学地基，每个交点携带精确误差盒 `pError`，通过 `OffsetRayOrigin` 沿法线推出极值支撑距离 $|\mathbf{n}|\cdot\boldsymbol{\delta}$ 加 1 ULP，在任意场景尺度与掠射角下同时根除自交黑斑与薄壁漏光。
