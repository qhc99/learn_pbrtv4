# Ch 03. Geometry and Transformations — 全章无损高密度笔记

> **核心主线**：以**编译期类型安全**（隔离点、向量、法线与区间误差）、**浮点数值稳定性**（FMA 差补偿、弦长求角、区间膨胀）和**微分几何一致性**（矩阵极分解、切平面光线微分传播）构建几何计算底座。
> **对应源码**：[util/vecmath.h](../pbrt-v4/src/pbrt/util/vecmath.h) · [util/math.h](../pbrt-v4/src/pbrt/util/math.h) · [ray.h](../pbrt-v4/src/pbrt/ray.h) · [util/transform.h](../pbrt-v4/src/pbrt/util/transform.h) · [util/transform.cpp](../pbrt-v4/src/pbrt/util/transform.cpp) · [interaction.h](../pbrt-v4/src/pbrt/interaction.h) · [interaction.cpp](../pbrt-v4/src/pbrt/interaction.cpp)

---

## 3.1 坐标系与局部正交标架（Coordinate Systems & `Frame`）

### 1. 全局手性约定
- **设计意图（Intent）**：三维叉积 $\mathbf{a} \times \mathbf{b}$ 的方向与绕轴旋转正方向依赖坐标系手性；若相机空间、世界空间与局部着色空间手性不一致，会导致法线朝向反转、背面剔除错误及旋转方向颠倒。
- **PBRT 约定**：全局统一采用**左手坐标系**（以屏幕空间为例：$+X$ 向右、$+Y$ 向上、$+Z$ 垂直屏幕朝向远方，满足 $\hat{\mathbf{x}} \times \hat{\mathbf{y}} = \hat{\mathbf{z}}$）。

### 2. 单向量无奇点构建正交基 `CoordinateSystem` 与 `Frame`
源码位置：[util/vecmath.h (L1007-L1022)](../pbrt-v4/src/pbrt/util/vecmath.h#L1007) · [util/vecmath.h (L1853-L1936)](../pbrt-v4/src/pbrt/util/vecmath.h#L1853)

- **设计意图（Intent）**：表面散射（BSDF）公式均定义在“表面法线对齐 $+Z$ 轴”的局部坐标系中，求交后通常只握有**单个**单位法线向量 $\mathbf{v}_1$，需现场构造另外两个两两正交的单位切向量 $\mathbf{v}_2, \mathbf{v}_3$：
  - 若采用朴素做法“任选固定轴 $\mathbf{u}=(0,0,1)$ 算 $\mathbf{v}_1 \times \mathbf{u}$”，当 $\mathbf{v}_1 \to (0,0,\pm 1)$ 时叉积退化为零向量，归一化直接除零产生 `NaN`；
  - 若用多分支切换分量（如 `if (|x| > |y|)`），不仅需要额外开根号 `sqrt`，且在切换边界处切向量方向会发生跳变。
- **Duff et al. (2017) 无开方构造法**：
  几何本质是构造将单位向量 $(0, 0, s)$（其中 $s = \operatorname{copysign}(1, v_{1z}) \in \{-1, +1\}$）镜面反射至 $\mathbf{v}_1$ 的 $3\times 3$ Householder 正交反射矩阵 $H = I - \frac{2}{\mathbf{h}\cdot\mathbf{h}}\mathbf{h}\mathbf{h}^T$（$\mathbf{h} = \mathbf{v}_1 + (0,0,s)$），直接提取 $H$ 的前两列作为正交基：
  ```cpp
  Float sign = pstd::copysign(Float(1), v1.z); // 注意：v1.z == 0 时 copysign(+1, +0.0) 返回 +1，绝不返回 0
  Float a = -1 / (sign + v1.z);
  Float b = v1.x * v1.y * a;
  *v2 = Vector3<T>(1 + sign * Sqr(v1.x) * a, sign * b, -sign * v1.x);
  *v3 = Vector3<T>(b, sign + Sqr(v1.y) * a, -v1.y);
  ```
  - **数值安全性证明**：由于 `sign` 与 $v_{1z}$ 同号，分母 $|s + v_{1z}| = 1 + |v_{1z}| \in [1, 2]$，**恒不小于 `1`**，彻底消除了零分母奇点与 `sqrt` 开销。
- **`Frame` 局部标架封装**：持有三个单位正交基 `x, y, z`（调试模式下构造时断言模长与两两内积误差 $< 10^{-4}$）：
  - 世界 $\to$ 局部 `ToLocal(v)`：分别与三轴做点积投影 `(Dot(v, x), Dot(v, y), Dot(v, z))`（等价于乘以正交阵的逆＝转置）；
  - 局部 $\to$ 世界 `FromLocal(v)`：三轴线性组合 `v.x * x + v.y * y + v.z * z`。

---

## 3.2–3.5 `Tuple` 静态复用、强类型几何隔离与补偿浮点精度

### 1. CRTP 基类 `Tuple2 / Tuple3` 与几何强类型隔离
源码位置：[util/vecmath.h (L69-L174)](../pbrt-v4/src/pbrt/util/vecmath.h#L69) · [util/vecmath.h (L655-L825)](../pbrt-v4/src/pbrt/util/vecmath.h#L655)

- **设计意图（Intent）**：
  1. **防物理语义混淆 Bug**：点（`Point3`，空间位置）、向量（`Vector3`，位移与方向）和法线（`Normal3`，切平面的垂直余向量）虽然底层都是 3 个浮点数，但在空间变换下遵循完全不同的代数规则。若像 GLSL `vec3` 那样混用极易写出“把法线按普通向量变换”或“把两个点相加未归一化”的隐蔽错误。
  2. **零开销代码复用与区间算术扩展**：需要同时支持 `Float`、`int`、`double` 以及追踪舍入误差的区间类型 `Interval`（派生出 `Point3fi`、`Vector3fi`），且在 Debug 构建下对每一次赋值与运算自动拦截 `NaN`。
- **架构机制**：
  - 采用 **CRTP（奇异递归模板模式）** `template <template <typename> class Child, typename T> class Tuple3` 统一实现分量存储、`HasNaN()` 断言与基础逐分量运算，无任何虚表开销。
  - **编译期代数约束**：
    - `Point3` 仅通过 `using` 暴露合法操作：定义 `Point - Point -> Vector`、`Point ± Vector -> Point`；**故意屏蔽通用 `Point + Point`**（仅在重心插值 `b0*p0 + b1*p1 + b2*p2` 场景下才允许缩放求和）。
    - `Normal3` 与 `Vector3` 之间**禁止隐式转换**（构造函数声明为 `explicit`），禁止对法线直接取叉积作为新法线（`Cross(Vector3, Normal3)` 返回的是切空间 `Vector3`）。
    - **`FaceForward(n, v)`**（[L1101](../pbrt-v4/src/pbrt/util/vecmath.h#L1101)）：若 $\mathbf{n} \cdot \mathbf{v} < 0$ 则返回 $-\mathbf{n}$，用于将几何或着色法线统一翻转至与参考向量同侧半球。

### 2. 浮点灾难性相消防护：`DifferenceOfProducts` 与 `AngleBetween`
源码位置：[util/math.h (L569-L582)](../pbrt-v4/src/pbrt/util/math.h#L569) · [util/vecmath.h (L971-L1004)](../pbrt-v4/src/pbrt/util/vecmath.h#L971)

#### ① 乘积差 `DifferenceOfProducts(a, b, c, d)`（用于叉积、$2\times 2$ / $3\times 3$ 行列式、二次方程判别式 $b^2 - 4ac$）
- **设计意图（Intent）**：计算 $ab - cd$（例如叉积每个分量 $v_y w_z - v_z w_y$）时，若两向量接近平行，则 $ab \approx cd$。常规写法 `a * b - c * d` 先将 $ab$ 与 $cd$ 各自舍入到 24 位 `float` 再相减，高位有效数字全部抵消，剩下的全是低位舍入垃圾，导致算出的叉积方向剧烈偏转甚至反向。
- **基于硬件 FMA 的 Kahan 误差补偿推导**：
  现代 CPU/GPU 的融合乘加指令 `FMA(x, y, z)` 计算 $\operatorname{fl}(xy + z)$ 时，**内部对乘积 $xy$ 保留完整双倍精度，仅在最后加 $z$ 时做唯一一次舍入**。源码仅用 4 行彻底消除第一次乘法的舍入误差：
  ```cpp
  auto cd = c * d;                              // 记浮点结果 cd = c*d + err（含舍入误差 err）
  auto differenceOfProducts = FMA(a, b, -cd);   // 精确计算 a*b - (c*d + err) = (a*b - c*d) - err
  auto error = FMA(-c, d, cd);                  // 精确计算 -c*d + (c*d + err) = +err（把刚才丢掉的误差精确抓回来）
  return differenceOfProducts + error;          // 相加抵消 err，总误差严格控制在 1.5 ULP 以内
  ```
  同理 `SumOfProducts(a, b, c, d)` 调用 `DifferenceOfProducts(a, b, -c, d)` 用于高精度二维/三维点积。

#### ② 单位向量夹角 `AngleBetween(v1, v2)`
- **设计意图（Intent）**：教科书公式 $\theta = \arccos(\mathbf{v}_1 \cdot \mathbf{v}_2)$ 在两向量接近同向（$\theta \to 0$）或反向（$\theta \to \pi$）时数值严重退化——因为 $\cos\theta \approx 1 - \theta^2/2$，当 $\theta = 10^{-4}$ 时，$\theta^2/2 = 5\times 10^{-9}$ 小于 `1.0f` 的单精度浮点间距（$\text{ULP} \approx 1.2\times 10^{-7}$），点积直接被吞成 `1.0f`，算出夹角恒为 `0`（有效精度损失过半）。
- **弦长正弦替代公式**（[util/vecmath.h (L972-L977)](../pbrt-v4/src/pbrt/util/vecmath.h#L972)）：
  利用单位圆上等腰三角形半角弦长关系 $\|\mathbf{v}_2 - \mathbf{v}_1\| = 2\sin(\theta / 2)$：
  $$\theta = \begin{cases} 2\arcsin\!\left(\dfrac{\|\mathbf{v}_2 - \mathbf{v}_1\|}{2}\right), & \mathbf{v}_1 \cdot \mathbf{v}_2 \ge 0 \\ \pi - 2\arcsin\!\left(\dfrac{\|\mathbf{v}_1 + \mathbf{v}_2\|}{2}\right), & \mathbf{v}_1 \cdot \mathbf{v}_2 < 0 \end{cases}$$
  在 $\theta \to 0$ 处 $\|\mathbf{v}_2 - \mathbf{v}_1\|$ 与 $\theta$ 呈一阶线性关系且 $\arcsin'(0) = 1$，全角度区间保持机器精度（外层包 `SafeASin` 将参数钳制在 $[-1, 1]$ 防越界）。

---

## 3.6 光线表示（`Ray` & `RayDifferential`）
源码位置：[ray.h (L18-L72)](../pbrt-v4/src/pbrt/ray.h#L18)

- **设计意图（Intent）**：
  1. 表示半直线 $\mathbf{r}(t) = \mathbf{o} + t\mathbf{d}\ (t > 0)$，同时携带快门时刻 `time`（供 `AnimatedTransform` 插值运动位置）与当前所在介质句柄 `Medium`（追踪跨越物体边界时的内外体积散射）；
  2. **v3 $\to$ v4 接口不可变性重构**：v3 将最大求交距离 `tMax` 作为 `mutable Float tMax` 存在 `Ray` 内部，求交过程中不断原地改写光线对象，易引发状态污染；**v4 将 `tMax` 移出 `Ray`，作为只读求交参数 `Intersect(const Ray &ray, Float tMax = Infinity)` 显式传递**；
  3. 派生类 `RayDifferential` 附加 `hasDifferentials` 标志及 `x+1`、`y+1` 两条屏幕邻域辅助光线（详见第 1 章问答与本章 `3.11` 节偏导求解）。

---

## 3.7 轴对齐包围盒（`Bounds2` & `Bounds3`）
源码位置：[util/vecmath.h (L1154-L1635)](../pbrt-v4/src/pbrt/util/vecmath.h#L1154)

- **设计意图（Intent）**：复杂网格求交开销高昂；用轴对齐包围盒（AABB，仅存对角极值点 `pMin, pMax`）包裹图元或子树，可用极廉价的 6 次平面裁剪提前排除未命中的海量几何体，同时统一管理二维图像分块（Tile）裁剪区间。
- **三个关键工程契约与边界特判**：
  1. **空包围盒的反转初始化**：默认构造函数令 `pMin = (+Max, +Max, +Max)`、`pMax = (-Max, -Max, -Max)`。这样在循环累加 `box = Union(box, p)` 时，首元素无需 `if (first)` 分支即可将 `pMin, pMax` 自动收敛为 `[p, p]`；同时任何 `pMin.x > pMax.x` 的空盒在做求交或判内时天然失效。
  2. **整数像素包围盒 `Bounds2i` 的左闭右开约定 `[pMin, pMax)`**（[L1610-L1626](../pbrt-v4/src/pbrt/util/vecmath.h#L1610)）：包含 `pMin` 但不包含 `pMax` 边界行/列，确保像素面积恰为 `(pMax.x - pMin.x) * (pMax.y - pMin.y)`，且相邻分块拼接零重叠；范围 `for (Point2i p : tileBounds)` 的 `end()` 迭代器对退化空盒特判直接返回 `pMin` 防止死循环。
  3. **射线-AABB 平板求交（Slab Method）与舍入误差保守膨胀**（[L1547-L1608](../pbrt-v4/src/pbrt/util/vecmath.h#L1547)）：
     - **原理**：AABB 是三组轴向平行平板区间的交集。对第 $i \in \{x,y,z\}$ 轴，射线进入与离开平板的参数为 $t_{\text{near},i}$ 与 $t_{\text{far},i}$，维护全局交集 $[t_{\min}, t_{\max}] = \bigcap_i [t_{\text{near},i}, t_{\text{far},i}]$；任一轴出现 $t_{\min} > t_{\max}$ 即判定未命中。
     - **两处底层优化与防漏交修正**：
       - **免除零分支与免交换优化**：高速版 `IntersectP` 接收预计算的 `invDir = 1 / d` 与符号位 `dirIsNeg[3]`，直接索引 `bounds[dirIsNeg[i]]` 取近端面、免去 `swap`；当 `d[i] == 0` 时，利用 IEEE 754 `±Inf` 算术规则自动得出正确区间边界（仅当起点恰在平板边界 `pMin[i] == o[i]` 且 `d[i] == 0` 时产生 `0 * Inf = NaN`，由比较条件 `NaN` 恒为 `false` 安全吞掉）。
       - **防零厚度薄盒漏交 `1 + 2 * gamma(3)`**（[L1584-L1598](../pbrt-v4/src/pbrt/util/vecmath.h#L1584)）：当轴对齐平面三角形贴在零厚度 AABB 上且光线擦边穿过时，浮点减法与乘法的舍入误差可能令算出的 $t_{\min}$ 比 $t_{\max}$ 大出 1~2 个 ULP 从而误判未命中（产生网格裂缝黑点）。源码将各轴远端统一放大 `tMax *= 1 + 2 * gamma(3)`（第 6.8 节导出其为 3 次浮点运算的严格相对误差上界），保证**绝不发生假阴性漏交**。

---

## 3.8 球面几何（Spherical Geometry）

### 1. 立体角、局部三角函数直读与球面多边形精确面积
源码位置：[util/vecmath.h (L1638-L1730)](../pbrt-v4/src/pbrt/util/vecmath.h#L1638)

- **立体角（Solid Angle）定义**：三维空间中物体投影到以观测点为中心、半径为 $1$ 的单位球面上的面积（无量纲，单位为球面度 `sr`，整球总面积为 $4\pi\text{ sr}$）。
- **局部标架免反三角函数直读**（[L1683-L1721](../pbrt-v4/src/pbrt/util/vecmath.h#L1683)）：在法线为 $(0,0,1)$ 的 BSDF 局部坐标系内，单位向量 $\boldsymbol{\omega} = (\sin\theta\cos\phi, \sin\theta\sin\phi, \cos\theta)$ 的所有三角函数均通过代数运算直接提取，彻底规避慢速 `acos/atan2/sin/cos`：
  - $\cos\theta = \omega_z$，$\sin^2\theta = \max(0, 1 - \omega_z^2)$，$\tan\theta = \sin\theta / \cos\theta$；
  - $\cos\phi = \operatorname{Clamp}(\omega_x / \sin\theta, -1, 1)$（**特判极点 $\sin\theta == 0$ 时返回 $\cos\phi = 1, \sin\phi = 0$ 防 `0/0`**）。
- **球面三角形与球面四边形面积**（`SphericalTriangleArea` & `SphericalQuadArea`）：
  - **设计意图（Intent）**：对三角形或矩形面光源采样时，直接在平面面积上均匀采点会因距离与倾角变化产生很大的立体角 PDF 方差；若将面光源顶点投影至以着色点 $\mathbf{p}$ 为球心的**单位球面**，所得球面多边形的面积即为光源对 $\mathbf{p}$ 张开的精确立体角 $\Omega$，从而实现零几何方差的均匀立体角采样（$p(\omega) = 1/\Omega$）。
  - **Girard 球面角盈定理的 4 个严格前提**：
    1. **单位球面（半径 $R=1$，角度取弧度制）**：若半径为 $R$，面积须乘 $R^2$；
    2. **边必须是大圆劣弧（Great-Circle Arcs）**：即过球心 $\mathbf{O}$ 的平面与球面的交线（空间直线段从球心 $\mathbf{p}$ 投影到单位球面上天然是大圆弧；地球纬线圈这类不过球心的“小圆弧”不成立）；
    3. **内角是球面切线夹角（二面角），而非原三维平面三角形内角**：例如顶点 $\mathbf{a}$ 处的球面内角 $\alpha$，严格定义为过球心的两个大圆平面 $\operatorname{Plane}(\mathbf{O},\mathbf{a},\mathbf{b})$ 与 $\operatorname{Plane}(\mathbf{O},\mathbf{a},\mathbf{c})$ 的二面角；
    4. **无自交且严格位于同一半球内**（不退化共线，每条边跨度 $< \pi$）。
  - **四步“月牙双瓣（Lune）”容斥证明**：
    1. 两条夹角为 $\alpha$ 的大圆在球面交于正反两极点，夹出一瓣月牙形区域（球面二角形），按整圈 $2\pi$ 占整球面积 $4\pi$ 的比例，单瓣面积为 $\frac{\alpha}{2\pi}\cdot 4\pi = 2\alpha$；正反**对顶双瓣**面积为 $4\alpha$；
    2. 将球面三角形三条边所在大圆全部延长绕球一周，得到 $\alpha, \beta, \gamma$ 三对对顶双瓣，面积总和为 $4\alpha + 4\beta + 4\gamma$；
    3. 这三对双瓣恰好把整个单位球面（面积 $4\pi$）完整覆盖，其中空白区仅被覆盖 **1 次**，唯独正面球面三角形 $\Delta$（面积 $\Omega$）和球背面对顶三角形 $-\Delta$（面积 $\Omega$）同时落入全部三对双瓣中，各被覆盖了 **3 次**（即每个多算了 **2 次**）；
    4. 列面积守恒式：$4\alpha + 4\beta + 4\gamma = 4\pi + 2\Omega + 2\Omega \implies \Omega = \alpha + \beta + \gamma - \pi$。（球面 $N$ 边形可沿大圆对角线剖分为 $N-2$ 个球面三角形，累加得 $\Omega = \sum_{i=1}^N \theta_i - (N - 2)\pi$）。
  - **数值实现**：
    - `SphericalQuadArea`：由相邻边叉积归一化得到四个大圆截面法线，求四个二面角之和减 $2\pi$；
    - `SphericalTriangleArea`：直接求三个二面角再减 $\pi$ 在远距小光源（$\alpha+\beta+\gamma \approx \pi$）下会发生严重浮点相消，源码改用 **Eriksson (1990) 数值稳定闭式公式**（[L1638-L1641](../pbrt-v4/src/pbrt/util/vecmath.h#L1638)）：
      $$\Omega = \left| 2 \operatorname{atan2}\!\big(\mathbf{a} \cdot (\mathbf{b} \times \mathbf{c}),\ 1 + \mathbf{a}\cdot\mathbf{b} + \mathbf{a}\cdot\mathbf{c} + \mathbf{b}\cdot\mathbf{c}\big) \right|$$

### 2. 八面体等面积方向压缩 `OctahedralVector`（v4 新增）
源码位置：[util/vecmath.h (L1733-L1782)](../pbrt-v4/src/pbrt/util/vecmath.h#L1733)

- **设计意图（Intent）**：存储一个单位方向向量若用 `Vector3f` 需 **12 字节**；在大规模光源树节点、缓存网格法线或 GPU 工作队列中内存带宽开销过大。若改用球坐标 $(\theta, \phi)$ 量化为两个 16 位整数，球面两极处样本极度拥挤而赤道分辨率不足。八面体映射可将任意三维单位向量以**近似均匀的角度分辨率无奇点地压缩为 4 字节**（两个 `uint16_t`）。
- **三步几何折叠映射机制（为什么那两行公式就是“折纸展开”？）**：
  1. **$L_1$ 归一化（从圆球收缩到内接正八面体表面）**：
     单位球面满足 $L_2$ 范数 $v_x^2 + v_y^2 + v_z^2 = 1$；将其除以 $L_1$ 范数计算 $\mathbf{v}' = \dfrac{\mathbf{v}}{|v_x| + |v_y| + |v_z|}$，所得新点满足 $|v'_x| + |v'_y| + |v'_z| = 1$。在每个卦限内这都是一个连接三个坐标轴单位顶点的正三角形平面（如第一卦限 $x'+y'+z'=1$），8 个卦限恰好拼成一颗正八面体；几何上 $\mathbf{v}'$ 就是射线 $\mathbf{O}\to\mathbf{v}$ 刺穿内接正八面体表面的交点。
  2. **俯视拍扁与下半球镜面外翻（摊平至 $[-1, 1]^2$ 正方形）**：
     从 $+Z$ 往下俯视 $XY$ 平面，正八面体的赤道腰线（$z'=0$）是斜放的菱形 $|x'| + |y'| = 1$：
     - **上半球（$v'_z \ge 0$）**：直接垂直拍扁取 $(u, w) = (v'_x, v'_y)$，恰好填满中间的菱形 $|u| + |w| \le 1$（北极 $+Z$ 落在中心 $(0,0)$）；
     - **下半球（$v'_z < 0$）**：若直接拍扁会与上半球重叠。将南极点 $(0,0,-1)$ 十字剪开，把下半部 4 个三角形面**沿着赤道菱形的 4 条斜边 $|x|+|y|=1$ 向外翻折摊平**，正好填满正方形 $[-1, 1]^2$ 剩下的四个外角三角形！
     - **为什么外翻公式是 `(1 - |y'|) * sign(x')`？** 以第一象限（$x' \ge 0, y' \ge 0$）为例，赤道铰链边是直线 $x + y = 1$（即 $x = 1 - y,\ y = 1 - x$）。平面上任意点 $(x', y')$ **关于斜线 $x + y = 1$ 的镜面对称点坐标正是 $(1 - y', 1 - x')$**（例如南极点 $(0,0)$ 翻折后飞到右上顶点 $(1,1)$，而赤道线上的点满足 $x'+y'=1$ 翻折后原地不动，保证跨越赤道时编码连续无跳变）。推广到四个象限乘上各自符号即得：
       $$(u, w) = \Big((1 - |v'_y|)\operatorname{sign}(v'_x),\ (1 - |v'_x|)\operatorname{sign}(v'_y)\Big)$$
  3. **16 位线性量化与对称逆解码**：将 $u, w \in [-1, 1]$ 线性映射为两个 `uint16_t`（`[0, 65535]`，合计 4 字节）；解码时先算 $v'_z = 1 - |u| - |w|$——若 $v'_z < 0$（落在外侧四个角），用完全相同的镜面对称公式把 $(u, w)$ 折回菱形内部，最后 `Normalize` 投回单位球面，全方向最大量化误差不足 $0.02^\circ$。

### 3. 方向包围锥 `DirectionCone`（v4 新增）
源码位置：[util/vecmath.h (L1785-L1850)](../pbrt-v4/src/pbrt/util/vecmath.h#L1785) · [util/vecmath.cpp (L56-L83)](../pbrt-v4/src/pbrt/util/vecmath.cpp#L56)

- **设计意图（Intent）**：如同 AABB 在三维空间中包住一簇点以加速射线求交剪枝，`DirectionCone` 在单位球面上用一个圆锥包住**一簇方向向量**（例如第 12 章 `BVHLightSampler` 光源树节点内所有发光面片的法线朝向，或着色点看向整个光源簇包围盒的视线范围），用于批量估算整簇光源对某点的最大可能角度贡献或直接整簇背面剔除。
- **表示与核心运算**：
  - 由中心轴单位向量 `w` 与半张角余弦 `cosTheta` 定义（特殊状态约定：`cosTheta = +Infinity` 代表空锥；`cosTheta = -1` 代表 $\theta = \pi$ 覆盖整个球面）。
  - **点在锥内测试 `Inside(cone, v)`**：单次点积 $\mathbf{w} \cdot \hat{\mathbf{v}} \ge \cos\theta$（角度越小余弦越大，无需反三角函数）。
  - **空间包围盒对观测点张开的视线锥 `BoundSubtendedDirections(bounds, p)`**（[L1815-L1828](../pbrt-v4/src/pbrt/util/vecmath.h#L1815)）：先求 `bounds` 的外接球（球心 $\mathbf{c}$，半径 $r$）；若点 $\mathbf{p}$ 在外接球内部（$\|\mathbf{p} - \mathbf{c}\|^2 < r^2$）直接返回 `EntireSphere()`；否则相切视线构成圆锥，轴向为 $\widehat{\mathbf{c} - \mathbf{p}}$，直角三角形给出 $\sin^2\theta_{\max} = \dfrac{r^2}{\|\mathbf{c} - \mathbf{p}\|^2} \implies \cos\theta_{\max} = \operatorname{SafeSqrt}(1 - \sin^2\theta_{\max})$。
  - **两圆锥合并 `Union(a, b)`**（[util/vecmath.cpp (L56-L83)](../pbrt-v4/src/pbrt/util/vecmath.cpp#L56)）：记两轴夹角为 $\theta_d = \operatorname{AngleBetween}(\mathbf{w}_a, \mathbf{w}_b)$：
    1. 若 $\min(\theta_d + \theta_b, \pi) \le \theta_a$，说明锥 `b` 已完全包含在锥 `a` 内部，直接返回 `a`（反之对称）；
    2. 否则合并后的最小覆盖半张角为 $\theta_o = \frac{\theta_a + \theta_d + \theta_b}{2}$（若 $\theta_o \ge \pi$ 返回 `EntireSphere()`），新中心轴只需将 $\mathbf{w}_a$ 绕 $\mathbf{w}_a \times \mathbf{w}_b$ 向 $\mathbf{w}_b$ 旋转 $\theta_o - \theta_a$。

---

## 3.9 & 3.10 齐次变换、伴随法线变换与运动模糊极分解

### 1. 齐次坐标 `Transform` 设计意图与 `targetFromSource` 命名法
源码位置：[util/transform.h (L26-L186)](../pbrt-v4/src/pbrt/util/transform.h#L26)

- **设计意图（Intent）**：
  1. $3\times 3$ 线性矩阵只能表示旋转、缩放与错切，无法将平移与透视投影纳入矩阵乘法；扩充至 $4\times 4$ **齐次坐标**（点表示为 $[x, y, z, 1]^T$，方向向量表示为 $[x, y, z, 0]^T$）后，任意长度的“平移 + 旋转 + 缩放 + 透视”变换链均可预先离线相乘折叠为单个 $4\times 4$ 矩阵。
  2. **同步缓存正逆双矩阵 `(m, mInv)`**：场景中大量实例化图元需将光线由渲染空间**逆变换**至局部物体空间求交（使用 `mInv`），再将局部交点变回渲染空间（使用 `m`），且法线正向变换恰好依赖 `(mInv)^T`。在 `Transform` 构造时一次性求逆并同存 `m` 与 `mInv`（若不可逆则填入 `NaN`），避免光线追踪热循环中出现任何运行时矩阵求逆。
- **v4 坐标系变换命名约定 `targetFromSource`**：
  为彻底消除传统 `ObjectToWorld` 左乘/右乘顺序易写反的问题，PBRT v4 统一命名为 `renderFromObject`、`cameraFromRender`。组合矩阵 `A * B` 时，只需检查**中间坐标系名称是否首尾相接消去**：
  $$\underbrace{\text{cameraFromObject}}_{T_{c \leftarrow o}} = \underbrace{\text{cameraFromRender}}_{T_{c \leftarrow r}} * \underbrace{\text{renderFromObject}}_{T_{r \leftarrow o}}$$

### 2. 特殊旋转构造：`RotateFromTo` 的无奇点双镜面反射法
源码位置：[util/transform.h (L220-L270)](../pbrt-v4/src/pbrt/util/transform.h#L220) · [util/transform.cpp (L81-L113)](../pbrt-v4/src/pbrt/util/transform.cpp#L81)

- **任意轴旋转 `Rotate(theta, axis)`**：采用标准 Rodrigues 公式，将向量分解为轴向平行分量 $(\mathbf{v}\cdot\mathbf{a})\mathbf{a}$ 与正交平面旋转分量；正交阵的逆直接传入 `Transpose(m)` 免除求逆误差。
- **两单位向量对齐旋转 `RotateFromTo(from, to)`**（[L249-L270](../pbrt-v4/src/pbrt/util/transform.h#L249)）：
  - **设计意图（Intent）**：将局部 $+Z$ 轴或某方向对齐到另一向量时，若按常规做法取旋转轴 $\mathbf{a} = \text{from} \times \text{to}$，当两向量接近同向（$0^\circ$）或恰好反向（$180^\circ$）时叉积为零向量，归一化直接产生 `NaN`。
  - **Möller & Hughes (1999) 双 Householder 反射法**：三维空间中**任意两次镜面反射的复合必为纯旋转**（行列式 $(-1)\times(-1) = +1$）。先挑一个与 `from`、`to` 均不共线的坐标轴单位向量 `refl`（取分量绝对值 $< 0.72 \approx \cos 45^\circ$ 的轴），构造第一次镜面反射将 `from` 映射到 `refl`（法向量 $\mathbf{u} = \text{refl} - \text{from}$），再构造第二次镜面反射将 `refl` 映射到 `to`（法向量 $\mathbf{v} = \text{refl} - \text{to}$），两反射矩阵相乘展开为：
    $$R = \left(I - \frac{2}{\mathbf{v}\cdot\mathbf{v}}\mathbf{v}\mathbf{v}^T\right)\left(I - \frac{2}{\mathbf{u}\cdot\mathbf{u}}\mathbf{u}\mathbf{u}^T\right)$$
    全程仅含加减乘除，无叉积、无 `sqrt`、无三角函数，在 $0^\circ$ 与 $180^\circ$ 处均完全平滑无奇点。
- **相机视图矩阵 `LookAt(pos, look, up)`**（[util/transform.cpp (L81-L113)](../pbrt-v4/src/pbrt/util/transform.cpp#L81)）：按“列向量即局部坐标轴在世界空间中的表示”直接写出 `worldFromCamera` 的 4 列：`[right, newUp, dir, pos]`（其中左手系下 `right = Normalize(Cross(Normalize(up), dir))`，若 `up` 与视线 `dir` 共线则直接报错终止），求逆后返回 `Transform(cameraFromWorld, worldFromCamera)`。

### 3. 变换在各类几何图元上的作用规则与误差防护
源码位置：[util/transform.h (L133-L176)](../pbrt-v4/src/pbrt/util/transform.h#L133) · [util/transform.h (L310-L360)](../pbrt-v4/src/pbrt/util/transform.h#L310) · [util/transform.cpp (L134-L152)](../pbrt-v4/src/pbrt/util/transform.cpp#L134)

- **点 `Point3` vs 向量 `Vector3`**：点隐含 $w=1$，乘前 3 列并加第 4 列平移（仅当第 4 行算出的齐次权重 $w_p \neq 1$ 时才执行除法 `/ wp`）；向量隐含 $w=0$，仅乘左上 $3\times 3$ 子矩阵。
- **法线 `Normal3` 的逆转置规则**：设表面切向量变换为 $\mathbf{t}' = M\mathbf{t}$，要求法线经矩阵 $S$ 变换后仍与切向量正交：
  $$0 = (\mathbf{n}')^T \mathbf{t}' = (S\mathbf{n})^T (M\mathbf{t}) = \mathbf{n}^T (S^T M)\mathbf{t} \implies S^T M = I \implies S = (M^{-1})^T$$
  代码直接取 `mInv` 左上 $3\times 3$ 的转置（按列读取 `mInv[0..2][j]`）与法线相乘，**不加第 4 列平移项**。
- **光线 `Ray` 变换的起点推离补偿**（[util/transform.h (L336-L348)](../pbrt-v4/src/pbrt/util/transform.h#L336)）：
  - **设计意图（Intent）**：当表面刚生成的次级光线（起点已在世界空间做过防自交微偏移）通过 `ApplyInverse` 变换进实例化图元的局部空间求交时，$4\times 4$ 矩阵乘法的浮点舍入误差可能把起点往回拉，重新落到表面内侧引发自交黑斑。
  - **做法**：用区间点 `Point3fi` 计算变换后起点的绝对误差半宽 $\mathbf{e} = \text{o.Error()}$，沿变换后的光线方向 $\mathbf{d}$ 将起点向前推进 $dt = \dfrac{|\mathbf{d}| \cdot \mathbf{e}}{\|\mathbf{d}\|^2}$ 以越过新误差盒，并同步将求交上限修正为 `*tMax -= dt`（注意变换后的 `r.d` **故意不做归一化**，使局部空间求交得出的参数 $t$ 与原空间参数 $t$ 完全一致）。
- **手性翻转检测 `SwapsHandedness()`**（[util/transform.cpp (L145-L152)](../pbrt-v4/src/pbrt/util/transform.cpp#L145)）：计算左上 $3\times 3$ 子矩阵行列式，若 `< 0`（如含奇数个负轴镜像缩放 `Scale(-1, 1, 1)`），叉积算出的几何外法线会指向物体内部。图元通过布尔异或 `reverseOrientation ^ transformSwapsHandedness` 决定是否将法线取反。

### 4. 运动模糊动画变换 `AnimatedTransform`（极分解与导数轨迹包围盒）
源码位置：[util/transform.h (L444-L536)](../pbrt-v4/src/pbrt/util/transform.h#L444) · [util/transform.cpp (L191-L227)](../pbrt-v4/src/pbrt/util/transform.cpp#L191) · [util/transform.cpp (L1062-L1164)](../pbrt-v4/src/pbrt/util/transform.cpp#L1062)

#### ① 矩阵极分解 $M = T \cdot R \cdot S$ 与四元数球面插值 `Slerp`
- **设计意图（Intent）**：已知快门开启时刻变换 $M_0$ 与关闭时刻变换 $M_1$，不能直接对矩阵元素做线性插值 $(1-t)M_0 + t M_1$——两个正交旋转矩阵的线性组合不再是正交阵，会导致刚体在旋转中途**体积收缩变形**（极端如旋转 $180^\circ$ 时，在 $t=0.5$ 时刻矩阵退化奇异，刚体被彻底压扁成零体积平面）。
- **极分解（Polar Decomposition）步骤**（`Transform::Decompose`）：
  1. 提取第 4 列平移向量 $\mathbf{T}$，将原矩阵平移清零得线性部分 $M$；
  2. 迭代提取最接近的正交旋转矩阵 $R$：令 $R_0 = M$，反复执行牛顿极分解迭代
     $$R_{i+1} = \frac{1}{2}\Big(R_i + (R_i^T)^{-1}\Big)$$
     直至相邻两步矩阵范数差 $< 10^{-4}$（纯正交阵满足 $(R^T)^{-1} = R$，为该迭代的不动点，通常数次迭代即收敛）；
  3. 剥离旋转后得到广义缩放/错切矩阵 $S = R^{-1} M$；并将旋转矩阵 $R$ 转换为单位四元数 $\mathbf{q} = (\mathbf{v}, w)$（若起止四元数 $\mathbf{q}_0 \cdot \mathbf{q}_1 < 0$，将 $\mathbf{q}_1$ 取负以选取球面小于 $180^\circ$ 的最短旋转弧，因 $\mathbf{q}$ 与 $-\mathbf{q}$ 代表同一三维旋转）。
  4. **任意时刻 $t \in [0, 1]$ 插值**：平移 $\mathbf{T}(t)$ 与缩放 $S(t)$ 做线性插值，旋转四元数做恒角速度球面线性插值 `Slerp`（[util/vecmath.h (L1146-L1151)](../pbrt-v4/src/pbrt/util/vecmath.h#L1146)，借助 `SinXOverX` 函数规避夹角 $\theta \to 0$ 时 $\frac{\sin((1-t)\theta)}{\sin\theta}$ 的 `0/0` 奇点），最后合成为 $T(t) R(t) S(t)$。

#### ② 旋转弧线轨迹的精确包围盒 `MotionBounds`（解析导数 + 区间二分 + 牛顿求根）
源码位置：[util/transform.cpp (L394-L460)](../pbrt-v4/src/pbrt/util/transform.cpp#L394) · [util/transform.cpp (L1083-L1164)](../pbrt-v4/src/pbrt/util/transform.cpp#L1083) · [util/math.h (L818-L875, L1183-L1196)](../pbrt-v4/src/pbrt/util/math.h#L818)

- **设计意图（Intent）—— 为什么常规做法全部失效？**
  构建 BVH 需要一个静态 AABB，100% 包住运动物体在归一化时间 $t \in [0, 1]$ 内扫过的全部空间：
  1. **只合并起止时刻 `Union(M(0)b, M(1)b)` 会削掉圆弧鼓出部**：例如点 $(1, 0)$ 从 $-45^\circ$ 旋转至 $+45^\circ$，起止时刻 $x$ 坐标均为 $\cos 45^\circ \approx 0.707$，但中途 $t=0.5$（$0^\circ$）时 $x$ 达到极值 `1.0`；只取两端并集会导致 $[0.707, 1.0]$ 区间的几何体被 BVH 漏交切掉。
  2. **离散采样几十个时间步**：开销高且仍可能漏掉两采样点之间的真实波峰。
  3. **直接解析解或裸跑牛顿法**：下面导出的速度方程是“$t$ 的一次项 $\times$ 三角函数”的超越方程，无初等闭式解；且在 $[0, 1]$ 内可能同时存在波峰与波谷多个极值点，单次牛顿法会漏根或飞出区间。

- **前置定理：为什么只需追踪局部 AABB 的 8 个角点就足以包住整个物体？**
  在任意固定时刻 $t$，插值变换 $M(t) = T(t)R(t)S(t)$ 是**仿射变换**。局部盒内任意点 $\mathbf{p}$ 均为 8 个角点 $\mathbf{v}_0 \dots \mathbf{v}_7$ 的凸组合（$\mathbf{p} = \sum_{k=0}^7 \lambda_k \mathbf{v}_k,\ \lambda_k \ge 0,\ \sum \lambda_k = 1$），仿射变换保持凸组合不变：$M(t)\mathbf{p} = \sum_{k=0}^7 \lambda_k M(t)\mathbf{v}_k$。因此在任意时刻 $t$，盒内所有点的各轴坐标必介于 8 个角点坐标的最小/最大值之间；只要精确包住 8 个角点在 $t \in [0, 1]$ 上的极值，就严格包住了盒内一切几何体。

- **第一步：轨迹速度方程是怎么推出来的？（为什么会出现二倍角 $2\theta t$？）**
  固定一个局部角点 $\mathbf{p} = (p_x, p_y, p_z)$，其时刻 $t \in [0, 1]$ 的轨迹为 $\mathbf{p}'(t) = \mathbf{T}(t) + R(t)S(t)\mathbf{p}$：
  1. **平移与缩放是 $t$ 的一次线性函数**：$\mathbf{T}(t) = (1-t)\mathbf{T}_0 + t\mathbf{T}_1$，$S(t)\mathbf{p} = \mathbf{u} + \mathbf{v}t$。
  2. **四元数转矩阵产生 $2\theta t$**：设起止四元数 $\mathbf{q}_0, \mathbf{q}_1$ 夹角为 $\theta = \arccos(\mathbf{q}_0 \cdot \mathbf{q}_1) \in [0, \pi/2]$（构造时已将点积为负的 $\mathbf{q}_1$ 取反）。构造与 $\mathbf{q}_0$ 正交的单位四元数 $\mathbf{q}_\perp = \operatorname{Normalize}(\mathbf{q}_1 - (\mathbf{q}_0\cdot\mathbf{q}_1)\mathbf{q}_0)$，则 `Slerp` 化为圆周参数式：
     $$\mathbf{q}(t) = \mathbf{q}_0 \cos(\theta t) + \mathbf{q}_\perp \sin(\theta t)$$
     四元数转 $3\times 3$ 旋转矩阵 $R(\mathbf{q})$ 时（[transform.h (L368-L383)](../pbrt-v4/src/pbrt/util/transform.h#L368)），矩阵每个元素都是四元数分量的**二次乘积**（如 $q_x^2, q_x q_y, q_w q_z$），代入 $\mathbf{q}(t)$ 后全部展开为 $\cos^2(\theta t)$、$\sin^2(\theta t)$、$\sin(\theta t)\cos(\theta t)$ 的线性组合。由二倍角降幂公式（$\cos^2(\theta t) = \frac{1+\cos(2\theta t)}{2}$、$\sin(\theta t)\cos(\theta t) = \frac{\sin(2\theta t)}{2}$），$R(t)$ 每个元素均化为 `常数 + cos(2θt) + sin(2θt)`。
  3. **乘上一次项 $S(t)\mathbf{p}$ 并对 $t$ 求导**：将 $R(t)$ 乘以 $(\mathbf{u} + \mathbf{v}t)$ 再加 $\mathbf{T}(t)$，各轴坐标 $p'_c(t)$ 形如 $k_0 + k_1 t + (k_2 + k_3 t)\cos(2\theta t) + (k_4 + k_5 t)\sin(2\theta t)$。对 $t$ 求一阶导数，轨迹在某轴达到极值的必要条件为该轴速度 $f(t) = 0$：
     $$f(t) = \frac{\mathrm{d}p'_c(t)}{\mathrm{d}t} = c_1 + (c_2 + c_3 t)\cos(2\theta t) + (c_4 + c_5 t)\sin(2\theta t) = 0$$
  4. **构造期系数预计算 `DerivativeTerm`**：因 $\mathbf{p}'(t)$ 对局部坐标 $(p_x, p_y, p_z)$ 是仿射的，系数 $c_1 \dots c_5$ 均为 $\mathbf{p}$ 的一次函数 `kc + kx*p.x + ky*p.y + kz*p.z`（[transform.h (L526-L535)](../pbrt-v4/src/pbrt/util/transform.h#L526)）。`AnimatedTransform` 在构造时预先算好这组系数结构体；查询任意角点 $\mathbf{p}$ 时仅需 3 次乘加即可求得标量 $c_1 \dots c_5$。

- **第二步：区间算术二分筛查 + 牛顿精修（`FindZeros` 三阶段流程）**
  为了在 $t \in [0, 1]$ 内**一个不漏**地找出 $f(t) = 0$ 的所有根：
  1. **用区间算术（`Interval`）做整段无根剪枝**（[transform.cpp (L1124-L1130)](../pbrt-v4/src/pbrt/util/transform.cpp#L1124)）：
     把一整段时间范围 $I_t = [t_a, t_b]$ 作为 `Interval` 代入 $f(I_t)$，每步运算严格跟踪函数值可能落入的**保证包络上下界** $[f_{\text{low}}, f_{\text{high}}]$（例如 `Cos(Interval)` [math.h (L1183-L1196)](../pbrt-v4/src/pbrt/util/math.h#L1183) 除了计算两端点余弦，还会检查波谷 $\pi$ 是否落在角度区间内，若是则强制下界 `low = -1`，确保绝不低估极值）。
     - **剪枝判据**：若算出的导数值域满足 $f_{\text{low}} > 0$（该时段内速度恒正，单调递增）或 $f_{\text{high}} < 0$（速度恒负，单调递减），则 `0` 必不在值域内，该时段**绝对无极值点**，直接 `return` 丢弃整段。
  2. **跨零区间递归二分（隔离多个极值点）**（[transform.cpp (L1133-L1140)](../pbrt-v4/src/pbrt/util/transform.cpp#L1133)）：
     若 $0 \in [f_{\text{low}}, f_{\text{high}}]$，且当前递归深度 `depth > 0`（初值 8）同时值域宽度 `dadt.Width() > 1e-3`，则将时间区间对半劈为 $[t_a, t_{\text{mid}}]$ 与 $[t_{\text{mid}}, t_b]$ 分别递归——最多细分至 $1/256$ 宽度，将可能共存的波峰和波谷拆分到不同的单根小区间内。
  3. **窄区间内 4 步牛顿迭代精修与假阳性剔除**（[transform.cpp (L1142-L1163)](../pbrt-v4/src/pbrt/util/transform.cpp#L1142)）：
     区间足够窄后，以区间中点 `tNewton` 为初值，利用一阶导 $f(t)$ 与二阶导 $f'(t)$ 执行 4 步牛顿切线迭代 $t \leftarrow t - f(t)/f'(t)$ 收敛至精确根 $t^*$：
     - **剔除区间相关性高估产生的假根**：区间算术把公式中多次出现的同一变量 $I_t$ 当作独立区间运算，有时会高估上下界宽度（导致原本无根的小区间也跨零）；此时牛顿法求出的 $t^*$ 会飞出当前子区间 `[LowerBound - 1e-3, UpperBound + 1e-3]`，代码直接判断越界将其滤除；
     - 对落在子区间内的真实极值时刻 $t^*$，插值求出该时刻角点的空间位置 $\mathbf{p}'(t^*)$ 并 `Union` 进包围盒，从而无遗漏地包住整条旋转圆弧。

---

## 3.11 局部交点抽象与双套微分几何（`Interaction`）
源码位置：[interaction.h (L26-L265)](../pbrt-v4/src/pbrt/interaction.h#L26) · [interaction.cpp (L41-L157)](../pbrt-v4/src/pbrt/interaction.cpp#L41)

### 1. `Interaction` 体系解耦意图与跨越介质追踪
- **设计意图（Intent）**：隔离“几何求交”与“物理材质/光照积分”——积分器不需要知道光线打中的是三角形、球面还是参数曲线，也不需要区分次级光线是在真空还是在烟雾内部传递，统一通过 `Interaction` 读取局部位置、法线、UV 偏导与介质边界。
- **核心字段与职责**：
  - `Interaction`（基类）：存储带浮点误差界的交点 `Point3fi pi`、法线 `n`（`MediumInteraction` 体积散射点无表面法线，`n == (0,0,0)`，借此 `IsSurfaceInteraction()` 直接判别类型）、出射方向 `wo = -ray.d`、时刻 `time` 及表面内外介质指针 `MediumInterface *mediumInterface`。
  - **跨越边界自动切换介质 `GetMedium(w)`**（[interaction.h (L117-L121)](../pbrt-v4/src/pbrt/interaction.h#L117)）：从交点发射新光线 `SpawnRay(d)` 时，根据 `Dot(d, n) > 0` 判断新光线是飞向法线正侧（自动绑定 `mediumInterface->outside`）还是穿透进入背面（自动绑定 `mediumInterface->inside`，如光线射入水中）。

### 2. `SurfaceInteraction` 为什么必须同时维护“真实几何”与“着色几何（`shading`）”？
源码位置：[interaction.h (L158-L214)](../pbrt-v4/src/pbrt/interaction.h#L158)

- **设计意图（Intent）**：渲染低多边形网格时，美术通过逐顶点插值法线以及法线贴图/凹凸贴图来模拟光滑高模的光照外观（即偏转后的着色法线 $\mathbf{n}_s$）。**但如果把真实几何法线直接覆盖掉，会引发两个严重几何错误**：
  1. **防自交光线偏移失效**：从三角形表面发射阴影光线或反射光线时，若沿着偏转后的伪造法线 $\mathbf{n}_s$ 推离起点，在掠射角下极易把起点反而推到**真实三角形平面的背面内侧**，导致光线立刻与自身三角形求交产生大片黑斑（Shadow Terminator / 自交伪影）；
  2. **内外介质误判**：折射光线究竟是穿入玻璃内部还是反射回空气，物理上只取决于真实几何表面边界。
- **双套微分几何机制**：
  - 主结构保存真实曲面偏导 `n, dpdu, dpdv, dndu, dndv`（用于 `OffsetRayOrigin` 与内外侧判定）；
  - 嵌套子结构 `shading` 保存插值或凹凸贴图扰动后的 `shading.n, shading.dpdu, shading.dpdv, shading.dndu, shading.dndv`（专供 BSDF 材质着色计算）；
  - `SetShadingGeometry(...)` 调用 `FaceForward` 强制保证 `n` 与 `shading.n` 指向同一半球（由布尔参数 `orientationIsAuthoritative` 决定当网格顶点法线方向与面片绕序不一致时以哪一方为准）。

### 3. 光线微分切平面投影与最小二乘纹理偏导 `ComputeDifferentials`
源码位置：[interaction.cpp (L41-L157)](../pbrt-v4/src/pbrt/interaction.cpp#L41)

- **设计意图（Intent）**：纹理抗锯齿（Mipmap / 各向异性 EWA 滤波）需要知道“屏幕像素每移动 1 格，交点处的纹理坐标 $(u, v)$ 变化多少”，即求四个偏导数 $\frac{\partial u}{\partial x}, \frac{\partial v}{\partial x}, \frac{\partial u}{\partial y}, \frac{\partial v}{\partial y}$。
- **三步求解与传播链路**：
  1. **切平面近似求空间位移 $\frac{\partial\mathbf{p}}{\partial x}, \frac{\partial\mathbf{p}}{\partial y}$**（[L48-L66](../pbrt-v4/src/pbrt/interaction.cpp#L48)）：
     将交点局部表面近似为过 $\mathbf{p}$、法线为 $\mathbf{n}$ 的切平面 $\mathbf{n}\cdot\mathbf{x} + d = 0$（其中 $d = -\mathbf{n}\cdot\mathbf{p}$），直接求 `x+1` 辅助光线 $\mathbf{o}_x + t_x\mathbf{d}_x$ 与切平面的解析交点 $\mathbf{p}_x$：
     $$t_x = -\frac{\mathbf{n}\cdot\mathbf{o}_x + d}{\mathbf{n}\cdot\mathbf{d}_x}, \quad \frac{\partial\mathbf{p}}{\partial x} \approx \mathbf{p}_x - \mathbf{p}$$
     （若辅助光线与切平面平行或 `hasDifferentials == false`，回退至 `camera.Approximate_dp_dxy` 按相机投影焦距近似估算）。
  2. **超定线性方程组最小二乘解 $(u, v)$ 偏导**（[L68-L89](../pbrt-v4/src/pbrt/interaction.cpp#L68)）：
     由一阶链式法则，三维空间位移满足：
     $$\frac{\partial\mathbf{p}}{\partial x} = \frac{\partial\mathbf{p}}{\partial u}\frac{\partial u}{\partial x} + \frac{\partial\mathbf{p}}{\partial v}\frac{\partial v}{\partial x} \iff \underbrace{\begin{bmatrix} \frac{\partial\mathbf{p}}{\partial u} & \frac{\partial\mathbf{p}}{\partial v} \end{bmatrix}}_{A \in \mathbb{R}^{3\times 2}} \begin{bmatrix} \frac{\partial u}{\partial x} \\ \frac{\partial v}{\partial x} \end{bmatrix} = \frac{\partial\mathbf{p}}{\partial x}$$
     这是 3 个坐标方程解 2 个未知数的超定系统。**v4 改进了 v3 丢弃最大法线分量轴的做法，直接左乘 $A^T$ 构造 $2\times 2$ 正规方程 $(A^T A)\mathbf{u}_x = A^T \mathbf{b}_x$**，用 `DifferenceOfProducts` 精确求 $2\times 2$ 矩阵逆（若 UV 退化导致行列式为 0 或溢出，将偏导安全归零或钳制于 $[-10^8, 10^8]$）。
  3. **镜面反射与折射的光线微分传播（Igehy 1999）**（[L99-L157](../pbrt-v4/src/pbrt/interaction.cpp#L99)）：
     主光线经理想镜面反射或折射生成次级光线时，新辅助光线起点直接设为 $\mathbf{p} + \frac{\partial\mathbf{p}}{\partial x}$；新辅助光线方向则对反射公式 $\boldsymbol{\omega}_i = -\boldsymbol{\omega}_o + 2(\boldsymbol{\omega}_o \cdot \mathbf{n})\mathbf{n}$（或斯涅尔折射公式）关于屏幕 $x, y$ 求全导数——其中表面法线随屏幕的变化率由 $\frac{\partial\mathbf{n}}{\partial x} = \frac{\partial\mathbf{n}}{\partial u}\frac{\partial u}{\partial x} + \frac{\partial\mathbf{n}}{\partial v}\frac{\partial v}{\partial x}$ 给出。这使得凸面镜发散、凹面镜汇聚及曲面玻璃球折射后的贴图均能获得精确的滤波采样范围。

---

## 本章核心检查点

- [x] `CoordinateSystem`（Duff 2017）如何利用 `copysign` 与 Householder 反射避免固定轴叉积的零分母奇点。
- [x] `Point3 / Vector3 / Normal3` 的类型隔离目的，以及 `DifferenceOfProducts`（FMA 误差提取）和 `AngleBetween`（半角弦长公式）各自消除的灾难性相消场景。
- [x] `Bounds3::IntersectP` 平板求交中 `tMax *= 1 + 2 * gamma(3)` 防零厚度薄盒漏交的原因。
- [x] v4 新增的 `OctahedralVector`（4 字节球面等面积折叠）与 `DirectionCone`（方向簇剪枝与两锥合并）的设计意图与机制。
- [x] `Transform` 的 `targetFromSource` 链接规则、`RotateFromTo` 双镜面反射无奇点原理、法线逆转置 $(M^{-1})^T$、手性翻转异或修正，以及 `AnimatedTransform` 极分解 $M = TRS$ 与旋转弧线导数求根包围盒 `MotionBounds`。
- [x] `SurfaceInteraction` 区分真实几何法线与 `shading` 着色法线的必要性，以及 `ComputeDifferentials` 切平面投影 + $2\times 2$ 正规方程求 UV 偏导的完整链路。
