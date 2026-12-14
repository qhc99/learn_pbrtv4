# Ch 05. Cameras and Film — 全章无损高密度笔记

> **核心主线**：围绕**测量方程（Measurement Equation）与传感器重要性 $W_{\mathrm{e}}$** 统一描述物理成像积分；通过 **`CameraWorld` 渲染空间**消除大世界坐标浮点精度灾难；打通从**投影相机（正交/透视/薄透镜景深与 $\cos^4\theta$ 雅可比推导）**、**球面等面积相机**到**`RealisticCamera` 多镜片球面追迹、厚透镜主平面自动对焦与出瞳（Exit Pupil）旋转包围盒采样**的几何光学链路；最后落地于 **`PixelSensor` 24 色卡最小二乘色度标定**与 PBRT v4 **滤波器重要性采样（彻底消除 v3 `FilmTile` 多线程写争用）**的 `RGBFilm / GBufferFilm / SpectralFilm` 胶片管线。
> **对应源码**：[base/camera.h](../pbrt-v4/src/pbrt/base/camera.h) · [cameras.h](../pbrt-v4/src/pbrt/cameras.h) · [cameras.cpp](../pbrt-v4/src/pbrt/cameras.cpp) · [base/film.h](../pbrt-v4/src/pbrt/base/film.h) · [film.h](../pbrt-v4/src/pbrt/film.h) · [film.cpp](../pbrt-v4/src/pbrt/film.cpp) · [samplers.h](../pbrt-v4/src/pbrt/samplers.h)

---

## 5.1 相机抽象接口、`CameraTransform` 渲染空间与测量方程

### 1. 为什么不直接在世界空间（World Space）渲染？—— `CameraTransform` 与 `CameraWorld` 空间
源码位置：[cameras.h (L27-L98)](../pbrt-v4/src/pbrt/cameras.h#L27) · [cameras.cpp (L27-L57, L102-L114)](../pbrt-v4/src/pbrt/cameras.cpp#L27)

- **问题瓶颈与设计意图（Why）**：
  1. **纯 `World` 空间的浮点有效数字灾难**：IEEE 754 单精度 `float` 仅有 24 位尾数（十进制约 7 位有效数字）。若大型室外场景中相机位于世界坐标 $(10^6, 0, 10^6)\,\mathrm{m}$ 处，相机前方 $0.1\,\mathrm{m}$ 处的精细模型顶点在世界空间下的最低有效位（ULP）已粗糙至 $\sim 0.06\,\mathrm{m}$，射线求交与法线偏移会出现严重的数值抖动与自交黑斑。
  2. **纯 `Camera` 空间的动态 BVH 退化**：若将所有场景几何直接变换进相机局部空间（以相机为原点、光轴为 $+Z$），一旦相机自身带有旋转或平移运动模糊（`AnimatedTransform worldFromCamera`），原本静止的整座城市几何体在相机空间里都会变成高速旋转运动图元，迫使静态 BVH 退化为高开销的动态运动包围盒！
- **核心机制：两段式空间拆分（How）**：
  `CameraTransform` 引入中间基准——**渲染空间（Rendering Space）**，将原始动态变换拆解为 `worldFromCamera(t) = worldFromRender * renderFromCamera(t)`（其中 `worldFromRender` 为静态刚体变换，`renderFromCamera` 为残余动画变换），提供三种策略（默认采用 **`CameraWorld`**）：
  1. **`CameraWorld`（PBRT v4 默认最优选）**：
     取快门中点时刻 $t_{\mathrm{mid}} = \frac{1}{2}(t_{\mathrm{start}} + t_{\mathrm{end}})$ 的相机世界位置 $\mathbf{p}_{\mathrm{cam}} = \mathrm{worldFromCamera}((0,0,0), t_{\mathrm{mid}})$，令 **`worldFromRender = Translate(pCamera)`**：
     - **收益 1（满精度）**：渲染空间原点直接钉在相机位置附近，近景物体的坐标绝对值趋近于 $0$，完整保留 24 位浮点尾数精度；
     - **收益 2（静态轴对齐）**：**只剥离平移、不跟随相机旋转**！世界中的静止物体在 `CameraWorld` 下依然完全静止，相机自身的旋转运动模糊仅保留在极轻量的 `renderFromCamera` 动画矩阵中。
  2. **`Camera`**：`worldFromRender = worldFromCamera.Interpolate(tMid)`（仅用于调试或要求渲染空间严格对齐相机坐标轴的场景）。
  3. **`World`**：`worldFromRender = Transform()`（恒等变换，仅用于小型原点附近场景对比验证）。
- **源码边界契约（禁止缩放约束）**：`CameraBase` 构造函数（`cameras.cpp:108`）专门检查 `if (cameraTransform.CameraFromRenderHasScale()) Warning(...)`——相机空间到渲染空间只允许刚体旋转与平移，严禁掺入缩放因子（否则光线方向模长、传播距离 $t$、立体角微元与微表面法线都会发生失真）。

---

### 2. 物理测量方程（Measurement Equation）与传感器重要性 $W_{\mathrm{e}}$
源码位置：[base/camera.h (L34-L75)](../pbrt-v4/src/pbrt/base/camera.h#L34) · [cameras.h (L101-L126)](../pbrt-v4/src/pbrt/cameras.h#L101)

- **设计意图（Why）**：
  - 真实相机第 $j$ 个像素记录的响应值 $I_j$ 并非单条几何射线的点采样，而是入射光谱辐射度 $L_{\mathrm{i}}$ 在**透镜孔径面积 $A_{\mathrm{lens}}$（2D 景深）**、**入射方向半球 $\mathcal{H}^2$（2D 像素滤波视野）**、**快门曝光时间 $[t_{\mathrm{open}}, t_{\mathrm{close}}]$（1D 运动模糊）**与**波长 $\Lambda$（1D 光谱响应）**上的 **6 维定积分**。
  - 更关键的是：在单向路径追踪中只需从像素向外发射光线 `GenerateRay`；但在双向路径追踪（BDPT）或光子映射/MLT 中，光线**从光源出发在场景中弹射后主动连向相机透镜**，此时必须定量回答“从空间点 $\mathbf{p}_{\mathrm{ref}}$ 射向透镜点 $\mathbf{p}_{\mathrm{lens}}$ 的单位辐射度对像素 $j$ 贡献多少响应？”——这要求将相机严格建模为**光源的对偶体**，定义与自发光辐射度 $L_{\mathrm{e}}(\mathbf{p}, \omega)$ 完全对称的**传感器重要性函数（Sensor Importance, $W_{\mathrm{e}}$）**。
- **核心公式与蒙特卡洛权重映射（How）**：
  忽略波长维度（由第 4 章 `SampledWavelengths` + `PixelSensor` 承载）后，传感器响应的**测量方程**为：
  $$I_j = \int_{A_{\mathrm{lens}}} \int_{\mathcal{H}^2(\mathbf{n}_{\mathrm{lens}})} \int_{t_{\mathrm{open}}}^{t_{\mathrm{close}}} W_{\mathrm{e}}^{(j)}(\mathbf{p}_{\mathrm{lens}}, \omega, t)\,L_{\mathrm{i}}(\mathbf{p}_{\mathrm{lens}}, -\omega, t)\,|\cos\theta|\,\mathrm{d}t\,\mathrm{d}\omega\,\mathrm{d}A(\mathbf{p}_{\mathrm{lens}})$$
  其中 $\omega$ 从透镜点 $\mathbf{p}_{\mathrm{lens}}$ 指向场景，$\theta$ 为 $\omega$ 与镜头平面外法线 $\mathbf{n}_{\mathrm{lens}}$ 的夹角。
  - **单向相机光线采样（`GenerateRay`）的权重 `CameraRay::weight`**：
    当采样器按联合概率密度 $p(\mathbf{p}_{\mathrm{lens}}, \omega, t)$ 生成一条相机光线时，单样本蒙特卡洛估计量为 $\hat{I}_j = \text{weight} \cdot L_{\mathrm{i}}$，因此返回的光线吞吐权重满足：
    $$\mathrm{weight} = \frac{W_{\mathrm{e}}^{(j)}(\mathbf{p}_{\mathrm{lens}}, \omega, t)\,|\cos\theta|}{p(\mathbf{p}_{\mathrm{lens}}, \omega, t)}$$
    对于理想针孔与薄透镜投影相机，`GenerateRay` 的采样分布恰好与 $W_{\mathrm{e}}|\cos\theta|$ 成正比，故 **`weight` 恒为 `1`**；而对于 `RealisticCamera`，我们在后镜片包围盒均匀采样面积，必须显式返回包含 $\cos^4\theta$ 的物理雅可比权重（详见 5.3 节严格推导）。
  - **双向光源连相机接口三件套**：
    - `We(ray, lambda, *pRasterOut)`：直接求值射线对应的 $W_{\mathrm{e}}(\mathbf{p}_{\mathrm{lens}}, \omega)$ 并反解落点光栅坐标 `pRasterOut`；
    - `PDF_We(ray, *pdfPos, *pdfDir)`：返回相机生成该射线的透镜面积 PDF $p_A(\mathbf{p}_{\mathrm{lens}})$ 与立体角方向 PDF $p_\omega(\omega)$（供 BDPT 计算多重重要性采样 MIS 权重）；
    - `SampleWi(ref, u, lambda)`：给定场景着色点 `ref`，在透镜孔径上采样一点连线构造阴影连接射线（与直接光照对面积光源做 `Light::SampleLi` 严格对偶）。

---

### 3. 数值差分光线微分与 `Approximate_dp_dxy` 退化兜底机制
源码位置：[cameras.h (L155-L183)](../pbrt-v4/src/pbrt/cameras.h#L155) · [cameras.cpp (L116-L200)](../pbrt-v4/src/pbrt/cameras.cpp#L116) · [cpu/integrators.cpp (L250-L255)](../pbrt-v4/src/pbrt/cpu/integrators.cpp#L250)

- **问题瓶颈与设计意图（Why）**：
  第 10 章纹理抗锯齿（MIPMap / EWA 各向异性滤波）强依赖主光线在相邻 1 个像素偏移时的表面足迹偏导 $(\partial\mathbf{p}/\partial x, \partial\mathbf{p}/\partial y)$，工程中存在两处解析断链：
  1. `RealisticCamera`（多镜片连续斯涅尔折射）和 `SphericalCamera` 难以手写闭合解析微分光线，且在真实镜头出瞳边缘向 $+x$ 偏移可能刚好撞上镜筒光阑被截断（返回空 `optional`）！
  2. 光线在场景中经历漫反射、粗糙微表面反射，或由双向路径追踪 `SampleWi` 直接连接时，无法继续沿整条随机路径传播 `RayDifferential`；若没有局部偏导近似值，纹理采样器只能退化为读取第 0 层最高分辨率原图，引发严重的远处摩尔纹走样与纹理缓存抖动。
- **核心机制（How & Where）**：
  1. **双向容错有限差分 `CameraBase::GenerateRayDifferential`**（`cameras.cpp:116-152`）：
     对 `sample.pFilm.x`（及 `y`）先尝试正向微扰 $\epsilon = +0.05$ 像素调用 `GenerateRay`；**若因刚好跨出镜头出瞳渐晕边界而失败，自动回退尝试反向微扰 $\epsilon = -0.05$ 像素**！成功后按一阶线性外推还原完整 1 像素步长的辅助射线：
     $$\mathbf{o}_x = \mathbf{o} + \frac{\mathbf{o}(\mathbf{p}_{\mathrm{film}} + (\epsilon, 0)) - \mathbf{o}}{\epsilon}, \qquad \mathbf{d}_x = \mathbf{d} + \frac{\mathbf{d}(\mathbf{p}_{\mathrm{film}} + (\epsilon, 0)) - \mathbf{d}}{\epsilon}$$
  2. **最窄微分预计算 `FindMinimumDifferentials` 与局部切平面兜底 `Approximate_dp_dxy`**：
     - 相机初始化时沿胶片对角线均匀抽取 `512` 个样本点，记录整个视野内模长最小（最保守、防止过模糊）的位置微分 `minPosDifferentialX/Y` 与局部正交标架下的方向微分 `minDirDifferentialX/Y`。
     - 渲染期任意着色点 $(\mathbf{p}, \mathbf{n})$ 需要兜底估算 `dpdx, dpdy` 时，`Approximate_dp_dxy`（`cameras.h:155-183`）先将 $\mathbf{p}, \mathbf{n}$ 转回相机空间，利用第 3 章无奇点旋转 `RotateFromTo(Normalize(Vector3f(pCamera)), (0,0,1))` 将视线方向旋至 $+Z$ 轴，把预存的最小微分射线 `(minPosDiff, (0,0,1) + minDirDiff)` 与该点切平面求交得到偏移点 $\mathbf{p}_x, \mathbf{p}_y$，最后乘上**超采样缩放因子**：
       $$s_{\mathrm{spp}} = \max\!\left(0.125,\ \frac{1}{\sqrt{\mathrm{SPP}}}\right)$$
       *为什么要乘 $1/\sqrt{\mathrm{SPP}}$ 并设下限 $0.125$？* 当每像素发射 $\mathrm{SPP}$ 条光线时，像素内的平均采样间距缩小为 $1/\sqrt{\mathrm{SPP}}$ 像素，缩小纹理滤波核可显著提升超采样下的纹理锐度；同时以 `0.125`（对应 64 SPP 间距）封底下限，防止极高 SPP（如 4096 SPP）把纹理滤波核缩成针尖而破坏纹理缓存局部性。

---

## 5.2 投影相机模型、薄透镜景深与 $W_{\mathrm{e}}$ 的 $\cos^4\theta$ 严格推导

### 1. 投影相机四级坐标空间链（`ProjectiveCamera`）
源码位置：[cameras.h (L246-L280)](../pbrt-v4/src/pbrt/cameras.h#L246) · [util/transform.cpp (L115-L131)](../pbrt-v4/src/pbrt/util/transform.cpp#L115)

- **设计意图（Why）**：将三维相机空间与最终二维像素网格解耦为 4 个标准空间，使裁剪窗口（`screenWindow`）、非正方形画幅宽高比、正交/透视投影矩阵能复用完全相同的光栅到相机逆映射 `cameraFromRaster`。
- **空间变换流水线与左手系 $Y$ 轴翻转细节（How）**：
  1. **相机空间（Camera Space）**：相机位于原点，视线朝 $+Z$，$+X$ 向右，$+Y$ **向上**。
  2. **屏幕空间（Screen Space，`screenFromCamera`）**：经正交矩阵 `Orthographic(0, 1)` 或透视矩阵 `Perspective(fov, 1e-2, 1000)`（齐次除法 $w' = z$，将 $z \in [n, f]$ 映射至 $[0, 1]$，横向纵向乘 $\cot(\mathrm{fov}/2)$）变换后，可见画幅对应二维矩形 `screenWindow` $[x_{\min}, x_{\max}] \times [y_{\min}, y_{\max}]$（默认短边为 $[-1, 1]$，长边按宽高比放缩），此时 $+Y$ 依然向上。
  3. **归一化设备空间（NDC Space，$[0, 1]^2$）与光栅空间（Raster Space，$[0, W] \times [0, H]$）**：
     图像文件的像素坐标约定左上角为 $(0, 0)$、**$+Y$ 向下**！因此源码先平移 `( -pMin.x, -pMax.y, 0 )` 把左上角移到原点（此时原屏幕底边 $y_{\min}$ 变为负数 $-(y_{\max}-y_{\min})$），在 `rasterFromNDC` 中再施加**负向缩放 `Scale(res.x, -res.y, 1)`** 翻转 $Y$ 轴符号，最终组合出一条矩阵乘法即可从任意亚像素采样点 $(x_{\mathrm{film}}, y_{\mathrm{film}}, 0)$ 直达相机空间虚拟成像点：
     $$\mathbf{p}_{\mathrm{camera}} = M_{\mathrm{camera\leftarrow raster}} \begin{pmatrix} x_{\mathrm{film}} \\ y_{\mathrm{film}} \\ 0 \\ 1 \end{pmatrix}, \qquad M_{\mathrm{camera\leftarrow raster}} = M_{\mathrm{screen\leftarrow camera}}^{-1}\,M_{\mathrm{raster\leftarrow screen}}^{-1}$$

---

### 2. 正交相机、透视相机与薄透镜景深（Thin Lens & Circle of Confusion）
源码位置：[cameras.cpp (L284-L528)](../pbrt-v4/src/pbrt/cameras.cpp#L284)

![薄透镜景深光线构造与失焦弥散圆定量曲线](assets/ch05_thin_lens_and_coc.png)

- **设计意图（Why）**：
  - 针孔相机（`lensRadius == 0`）光圈无限小，所有深度的物体均无限清晰，缺乏真实摄影中突出主体、柔化前景与背景的**有限景深（Depth of Field）**与散景光斑（Bokeh）。
  - 完整模拟多片厚玻璃折射计算量较大；**薄透镜近似（Thin Lens Approximation）**忽略透镜厚度与像差，假设平行于光轴的光线穿过半径为 $R_{\mathrm{lens}}$ 的理想无限薄圆盘后精确汇聚于焦点 $f$，仅用两次向量减法即可高效生成物理正确的景深模糊锥。
- **高斯薄透镜方程、弥散圆公式推导与三步光线构造（How）**：
  1. **高斯薄透镜成像公式与弥散圆（CoC）直径推导**：
     设透镜焦距为 $f$，场景物点深度为 $z > f$，其穿过薄透镜后在透镜后方共轭汇聚的像距绝对值为 $z' > 0$，满足高斯薄透镜公式：
     $$\frac{1}{z'} + \frac{1}{z} = \frac{1}{f} \implies z'(z) = \frac{f\,z}{z - f}$$
     当相机调焦于场景对焦平面 $z_{\mathrm{focus}}$ 时，传感器胶片被固定放置在共轭像距 $z'_{\mathrm{focus}} = \frac{f\,z_{\mathrm{focus}}}{z_{\mathrm{focus}} - f}$ 处。此时位于另一深度 $z \neq z_{\mathrm{focus}}$ 的物点，其光线锥汇聚在 $z'(z)$ 处，被位于 $z'_{\mathrm{focus}}$ 的传感器平面截出一个直径为 $|c(z)|$ 的**弥散圆（Circle of Confusion）**。由透镜直径 $d_{\mathrm{lens}} = 2 R_{\mathrm{lens}} = f / N_{\mathrm{f}}$（$N_{\mathrm{f}}$ 为光圈 $f$ 值）与相似三角形比例：
     $$\frac{|c(z)|}{d_{\mathrm{lens}}} = \frac{|z'(z) - z'_{\mathrm{focus}}|}{z'(z)} \implies |c(z)| = d_{\mathrm{lens}}\,\frac{f}{z_{\mathrm{focus}} - f}\cdot\frac{|z - z_{\mathrm{focus}}|}{z}$$
     *物理推论（对照上图 b）*：
     - **前景发散 vs 背景有界不对称性**：当物点逼近镜头（$z \to 0$）时，$|c(z)| \propto 1/z$ 急剧发散至无穷大；而当物点退向无穷远背景（$z \to \infty$）时，$\frac{|z - z_{\mathrm{focus}}|}{z} \to 1$，弥散圆收敛至有限渐近上限 $c(\infty) = d_{\mathrm{lens}}\frac{f}{z_{\mathrm{focus}} - f}$（这也是摄影“超焦距”现象的精确数学根源）。
     - 光圈半径 $R_{\mathrm{lens}}$ 越大，模糊圆直径线性放大，清晰景深区间越窄。
  2. **PBRT 薄透镜光线三步构造法（无需显式设定焦距 $f$，直接参数化 `lensRadius` 与 `focalDistance`，见上图 a）**：
     - **第 1 步（先算针孔主光线）**：由光栅点算出针孔射线 $\mathbf{r}_{\mathrm{pinhole}}$：
       - 正交相机：$\mathbf{o}_0 = \mathbf{p}_{\mathrm{camera}},\ \mathbf{d}_0 = (0, 0, 1)$；
       - 透视相机：$\mathbf{o}_0 = (0, 0, 0),\ \mathbf{d}_0 = \operatorname{Normalize}(\mathbf{p}_{\mathrm{camera}})$。
     - **第 2 步（定位对焦平面唯一汇聚点 $\mathbf{p}_{\mathrm{focus}}$）**：根据薄透镜光学性质，**穿过透镜光心 $(0,0,0)$ 的主光线方向不发生偏折**，且来自胶片同一点的所有光线穿过薄透镜任意位置后**必然相交于对焦平面 $z = z_{\mathrm{focus}}$（`focalDistance`）上的同一点**！解 $z$ 分量方程 $o_{0,z} + t_{\mathrm{f}} d_{0,z} = z_{\mathrm{focus}}$（两种相机均有 $o_{0,z} = 0$）：
       $$t_{\mathrm{f}} = \frac{z_{\mathrm{focus}}}{d_{0,z}}, \qquad \mathbf{p}_{\mathrm{focus}} = \mathbf{r}_{\mathrm{pinhole}}(t_{\mathrm{f}})$$
     - **第 3 步（同心圆盘采样透镜点并连线）**：调用第 2 章保面积低畸变映射 $\mathbf{p}_{\mathrm{lens}} = R_{\mathrm{lens}} \cdot \operatorname{SampleUniformDiskConcentric}(\mathbf{u}_{\mathrm{lens}})$，更新光线起点与方向：
       $$\mathbf{o} = (p_{\mathrm{lens},x},\ p_{\mathrm{lens},y},\ 0), \qquad \mathbf{d} = \operatorname{Normalize}(\mathbf{p}_{\mathrm{focus}} - \mathbf{o})$$
     - **薄透镜光线微分处理**（`cameras.cpp:331-345, 451-469`）：X/Y 辅助微分光线**复用同一个透镜采样点 $\mathbf{p}_{\mathrm{lens}}$**，仅将像素位置偏移 `dxCamera / dyCamera` 重新计算对焦面交点 $\mathbf{p}_{\mathrm{focus}, x}, \mathbf{p}_{\mathrm{focus}, y}$——因为评估的是“固定当前透镜孔径位置下，相邻像素对应的空间足迹变化”。

---

### 3. `PerspectiveCamera::We`、`PDF_We` 与 `SampleWi`：为什么 $p_\omega$ 是 $\cos^3\theta$ 而 $W_{\mathrm{e}}$ 是 $\cos^4\theta$？
源码位置：[cameras.h (L353-L367)](../pbrt-v4/src/pbrt/cameras.h#L353) · [cameras.cpp (L530-L607)](../pbrt-v4/src/pbrt/cameras.cpp#L530)

- **设计意图（Why）**：双向路径追踪需要把任意世界空间射线 $\mathbf{r} = (\mathbf{p}_{\mathrm{lens}}, \omega)$ 反投影回透视相机像素平面，精确计算其方向采样概率密度 `pdfDir` 与重要性 `We`。源码中 `PDF_We` 分母出现 `Pow<3>(cosTheta)`，而 `We` 分母出现 `Pow<4>(cosTheta)`，若跳过测度雅可比推导极易混淆幂次。
- **无跳步测度变换推导（How）**：
  1. **归一化虚拟成像平面面积 $A$**（`cameras.h:360-367`）：
     将光栅四角 `(0, 0)` 与 `(res.x, res.y)` 变换至相机空间并除以各自的 $z$ 坐标，投影到 **$z = 1$ 平面**上，围成的矩形物理面积记为 $A = |x_{\max} - x_{\min}|\cdot|y_{\max} - y_{\min}|$。由于像素在光栅上均匀分布，`GenerateRay` 等价于在 $z = 1$ 平面上按恒定面积密度 $p_{A_{\mathrm{img}}}(\mathbf{p}_{\mathrm{img}}) = \frac{1}{A}$ 均匀抽样一点 $\mathbf{p}_{\mathrm{img}} = (x, y, 1)$，并在透镜圆盘上按恒定面积密度 `pdfPos` $= p_{A_{\mathrm{lens}}}(\mathbf{p}_{\mathrm{lens}}) = \frac{1}{A_{\mathrm{lens}}}$（针孔时记 $A_{\mathrm{lens}} = 1$）独立抽样。
  2. **从 $z = 1$ 平面面积微元 $\mathrm{d}A_{\mathrm{img}}$ 到立体角微元 $\mathrm{d}\omega$ 的 $\cos^3\theta$ 雅可比**：
     设射线方向 $\omega$ 与相机光轴 $(0, 0, 1)$ 夹角为 $\theta$（$\cos\theta = \omega_z > 0$）。从原点（或经薄透镜平移至主光线）到 $z = 1$ 平面交点 $\mathbf{p}_{\mathrm{img}}$ 的斜距为：
     $$r = \frac{1}{\cos\theta}$$
     同时，$z = 1$ 平面的法线就是 $(0, 0, 1)$，故射线与 $z = 1$ 平面法线的夹角同样是 $\theta$！代入立体角定义式：
     $$\mathrm{d}\omega = \frac{\mathrm{d}A_{\mathrm{img}}\,\cos\theta}{r^2} = \frac{\mathrm{d}A_{\mathrm{img}}\,\cos\theta}{(1 / \cos\theta)^2} = \mathrm{d}A_{\mathrm{img}}\,\cos^3\theta$$
     由微元概率守恒 $p_\omega(\omega)\,\mathrm{d}\omega = p_{A_{\mathrm{img}}}(\mathbf{p}_{\mathrm{img}})\,\mathrm{d}A_{\mathrm{img}}$，立得 `PDF_We` 中的立体角密度（`cameras.cpp:581`）：
     $$\mathrm{pdfDir} = p_\omega(\omega) = \frac{1}{A}\,\frac{\mathrm{d}A_{\mathrm{img}}}{\mathrm{d}\omega} = \frac{1}{A\,\cos^3\theta}$$
  3. **从 `weight == 1` 反解出 $W_{\mathrm{e}}$ 的 $\cos^4\theta$**：
     前面 5.1 节已证，`PerspectiveCamera::GenerateRay` 返回的光线权重恒为 $\mathrm{weight} = \frac{W_{\mathrm{e}}(\mathbf{p}_{\mathrm{lens}}, \omega)\cos\theta}{p_{A_{\mathrm{lens}}}(\mathbf{p}_{\mathrm{lens}})\,p_\omega(\omega)} \equiv 1$（这里测量方程自带一个透镜面法线余弦因子 $|\mathbf{n}_{\mathrm{lens}}\cdot\omega| = \cos\theta$！）。移项解出 `We`（`cameras.cpp:555`）：
     $$W_{\mathrm{e}}(\mathbf{p}_{\mathrm{lens}}, \omega) = \frac{p_{A_{\mathrm{lens}}}(\mathbf{p}_{\mathrm{lens}})\,p_\omega(\omega)}{\cos\theta} = \frac{1}{A_{\mathrm{lens}}} \cdot \frac{1}{A\,\cos^3\theta} \cdot \frac{1}{\cos\theta} = \frac{1}{A \cdot A_{\mathrm{lens}} \cdot \cos^4\theta}$$
- **边界剪枝与 `SampleWi` 立体角转换（When & Where）**：
  - **外扩视野锥快速剪枝 `cosTotalWidth`**（`cameras.h:354-358`, `cameras.cpp:533-535`）：由于像素重构滤波器半径 `filter.Radius()` 会越出光栅 `[0, res]` 边界，构造函数专门取外扩后的最外角 `(-radius.x, -radius.y)` 预计算最小余弦阈值 `cosTotalWidth`。当输入射线 `cosTheta <= cosTotalWidth`（包括背向相机的 `cosTheta <= 0`）时，直接 `O(1)` 提前返回 `0`，既免去矩阵反投影，又彻底避免了 `cosTheta == 0` 时的除零崩溃！
  - **`SampleWi` 测度转换**（`cameras.cpp:584-607`）：在透镜圆盘均匀采样一点 $\mathbf{p}_{\mathrm{lens}}$ 后，从场景点 `ref` 看向透镜点的立体角采样密度需乘距离平方除透镜余弦：$\mathrm{pdf}_\omega = \frac{\|\mathbf{p}_{\mathrm{lens}} - \mathbf{p}_{\mathrm{ref}}\|^2}{|\mathbf{n}_{\mathrm{lens}}\cdot\omega_{\mathrm{i}}|\,A_{\mathrm{lens}}}$。

---

## 5.3 全景球面相机与真实多镜片光学相机（`SphericalCamera` & `RealisticCamera`）

### 1. 球面相机：`EquiRectangular` vs 无分支等面积映射 `EqualArea`
源码位置：[cameras.h (L406-L457)](../pbrt-v4/src/pbrt/cameras.h#L406) · [cameras.cpp (L610-L692)](../pbrt-v4/src/pbrt/cameras.cpp#L610) · [util/math.cpp (L292-L375)](../pbrt-v4/src/pbrt/util/math.cpp#L292)

- **设计意图（Why）**：渲染 $360^\circ \times 180^\circ$ 全景环境贴图（HDRI Light Probe）或 VR 全景视频时，平面透视投影最大视场角无法达到或超过 $180^\circ$。
  - 传统经纬映射（`EquiRectangular`：$\theta = \pi v,\ \phi = 2\pi u$）的立体角雅可比为 $\frac{\mathrm{d}\omega}{\mathrm{d}u\,\mathrm{d}v} = 2\pi^2\sin\theta$：在南北两极（$\theta \to 0, \pi$）$\sin\theta \to 0$，大量像素挤在极点无限小的立体角内造成严重采样浪费，而赤道分辨率相对不足。
  - **PBRT v4 新增默认 `EqualArea` 模式**：基于 Clarberg (2008) 正八面体保面积球面映射（第 3.8 节 `OctahedralVector` 的保面积升级版），使图像平面上**每一个像素覆盖完全相等的球面立体角**（恒定雅可比 $\frac{\mathrm{d}\omega}{\mathrm{d}u\,\mathrm{d}v} = 4\pi$），存储效率与采样均匀度全面优于经纬图。
- **核心机制与跨界镜像折叠边界处理（How & Where）**：
  - `EqualAreaSquareToSphere(uv)` 将 $[0,1]^2$ 先线性变换至 $[-1,1]^2$，按与八面体对角线 $|u| + |v| = 1$ 的有符号距离 $d = 1 - (|u| + |v|)$ 确定极半径 $r = 1 - |d|$ 与高度 $z = \operatorname{copysign}(1 - r^2, d)$，保证南北半球在 $|u|+|v|=1$ 菱形赤道处连续拼接且雅可比行列式处处恒定。
  - **跨界滤波包装 `WrapEqualAreaSquare(uv)`**（`math.cpp:363-380`）：当边缘像素的滤波器抖动使 $u < 0$ 或 $u > 1$ 时，不能简单做周期取模 `frac(u)`（因为八面体展开正方形的左边界在三维球面上贴合的并非右边界，而是**左边界关于 $v = 0.5$ 上下翻转后的自身**！）。因此 `WrapEqualAreaSquare` 对越界坐标同时执行边界镜像与对轴中心翻转（如 $u < 0 \implies u \leftarrow -u,\ v \leftarrow 1 - v$），确保跨边界滤波采样在球面上严丝合缝。
  - 最后执行 `pstd::swap(dir.y, dir.z)`：将球面公式中“$+Z$ 朝天顶”的数学约定翻转为相机空间“$+Y$ 朝上、$+Z$ 朝正前方”的观察约定。

---

### 2. 真实透镜组相机 `RealisticCamera`（多镜片追迹、厚透镜对焦与出瞳重要性采样）
源码位置：[cameras.h (L466-L585)](../pbrt-v4/src/pbrt/cameras.h#L466) · [cameras.cpp (L695-L1007, L1324-L1441)](../pbrt-v4/src/pbrt/cameras.cpp#L695)

![RealisticCamera 双高斯透镜组光线追迹与出瞳收缩旋转采样](assets/ch05_realistic_camera_optics.png)

- **设计意图（Why）**：薄透镜模型无法模拟真实摄影光学镜头（如双高斯 50mm、鱼眼、广角镜头）的四大标志性物理特征：① **桶形/枕形几何畸变**；② **球差、彗差与场曲（焦平面弯曲）**；③ **离轴机械渐晕导致的“猫眼散景（Cat's-Eye Bokeh）”与自然边缘暗角**；④ **多边形光圈叶片衍生的星芒/五边形弥散光斑**。`RealisticCamera` 直接按光学专利参数表对每一片球面玻璃与光阑做精确斯涅尔折射光线追迹。

#### (1) 透镜组局部坐标翻转与球面求交根选择异或准则
- **双坐标系符号翻转暗坑**：
  - **PBRT 相机空间**：胶片在 $z = 0$，镜头与场景朝 **$+Z$** 延伸。
  - **光学镜头表空间（Lens Space，见上图 a）**：胶片在 $z = 0$，从后镜片到前镜片沿 **$-Z$** 排列（`elementZ -= element.thickness`），场景位于 $z < -z_{\mathrm{front}}$。因此 `TraceLensesFromFilm` 进出时均施加 `Scale(1, 1, -1)` 翻转 $Z$ 分量。
  - **为什么 `GenerateRay` 中胶片坐标写作 `Point3f pFilm(-pFilm2.x, pFilm2.y, 0)`（只取反 $X$、不取反 $Y$，`cameras.cpp:925`）？**
    真实凸透镜组在胶片上成的是**上下颠倒、左右反转的倒立实像**。在把光栅坐标 `s = sample.pFilm / FullResolution` 映射到物理胶片尺寸 `physicalExtent` 时：光栅 $+X$ 向右，映射后 `pFilm2.x` 从负到正（向右），必须加负号 `-pFilm2.x` 才能抵消镜头左右反转；而光栅 **$+Y$ 本身朝下**，`physicalExtent.Lerp(s.y)` 把图像顶部（$s_y = 0$）映射到了物理胶片下方 $-y/2$、把图像底部（$s_y = 1$）映射到了上方 $+y/2$——**光栅坐标向下的约定恰好已经替 $Y$ 轴做过一次上下颠倒**，与透镜物理倒像负负得正，故 $Y$ 轴严禁再加负号！
- **球面镜片求交根选择异或公式**（`IntersectSphericalElement`，`cameras.h:538-560`）：
  球心位于 $z_{\mathrm{center}} = z_{\mathrm{elem}} + R$（$R > 0$ 表示从镜头前方看去向外凸，球心在界面右侧 $+Z$；$R < 0$ 表示向内凹，球心在界面左侧 $-Z$）。一条射线与完整球面相交解出两个根 $t_0 \le t_1$，哪一个才是实际镜片表面？
  - 当光线向右走（`ray.d.z > 0`）且 $R > 0$（球面左半弧）时，先碰到左半弧，选**近根 $\min(t_0, t_1)$**；若 $R < 0$（球面右半弧），则需穿过球心选**远根 $\max(t_0, t_1)$**。
  - 当光线向左走（`ray.d.z < 0`，从胶片射向场景）时，关系恰好全部反转！
  四种组合压缩为一行无分支布尔异或：`bool useCloserT = (ray.d.z > 0) ^ (radius < 0);`。
- **异形光圈叶片曝光归一化**（`cameras.cpp:1351-1436`）：支持五边形、星形或任意灰度图作为光阑遮罩 `apertureImage`；初始化时将遮罩图像平均值缩放至 `Pi / 4`（直径为 $2$ 的内切圆占 $2\times 2$ 正方形的面积比 $\frac{\pi \cdot 1^2}{4} = \frac{\pi}{4}$），保证切换异形光圈时不改变画面的整体曝光亮度。

#### (2) 厚透镜高斯光学近似与自动调焦（`FocusThickLens`）
源码位置：[cameras.cpp (L815-L859)](../pbrt-v4/src/pbrt/cameras.cpp#L815)
- **意图**：复合镜头总长数十毫米，不能直接套用薄透镜公式定胶片间距；当用户指定对焦距离 `focusDistance` 时，必须自动算出**最后一片后镜片到胶片的精确间距 `thickness`**。
- **机制**：任意轴对称复合透镜组在近轴（Paraxial）区均可等效为一对**主平面（Principal Planes $p, p'$）**与**焦点（Focal Points $f, f'$）**：
  1. 从场景平行于光轴（高度 $x = 0.001 \cdot \text{diagonal}$）正向追迹一条近轴光线至胶片侧，其出射延长线与光轴交点即为像方焦点 $f_z'$，与入射平行线高度 $x$ 的交点即为像方主平面 $p_z'$，等效焦距为 $f_{\mathrm{eff}} = f_z' - p_z'$；反向从胶片侧发射平行光同理求得物方焦点 $f_z$ 与物方主平面 $p_z$。
  2. 将物方对焦位置 $z = -\text{focusDistance}$ 代入厚透镜共轭高斯方程 $\frac{1}{p_z' + \delta - z_{\mathrm{film}}} - \frac{1}{z - (p_z + \delta)} = \frac{1}{f_{\mathrm{eff}}}$（将整组镜头相对胶片平移 $\delta$），化为一元二次方程解出平移量：
     $$c = (p_z - z - p_z')(p_z - z - 4 f_{\mathrm{eff}} - p_z'), \qquad \delta = \frac{p_z - z + p_z' - \sqrt{c}}{2}$$
     *物理边界拦截*：当对焦距离过近导致 $c \le 0$（物像间距小于实像最小极限距离 $4 f_{\mathrm{eff}}$）时，`ErrorExit` 直接报错提示该镜头无法在如此近的距离合焦。

#### (3) 出瞳（Exit Pupil）径向预计算与旋转采样 + $\frac{\cos^4\theta}{p_{\mathrm{pupil}}\,z_{\mathrm{rear}}^2}$ 权重严格证明
源码位置：[cameras.cpp (L736-L744, L861-L949)](../pbrt-v4/src/pbrt/cameras.cpp#L861)

- **设计意图（Why）**：
  从胶片上一点 $\mathbf{p}_{\mathrm{film}}$ 向后镜片发射光线时，由于内部孔径光阑（Stop）和各镜片口径的层层遮挡，只有后镜片上一小块子区域内的光线能成功穿出镜头——这块有效透光区域称为该胶片点看到的**出瞳（Exit Pupil，见前图 b 绿色散点）**。特别在小光圈或胶片边角处，出瞳面积可能不足后镜片物理面积的 $5\%\text{–}20\%$；若盲目在整个后镜片圆盘上均匀采样，$80\%\text{–}95\%$ 的光线都会在镜筒内撞墙作废！
- **旋转对称一维分桶预计算机制（How）**：
  由于球面透镜组绕光轴 $Z$ 旋转对称，出瞳的形状和大小**仅取决于胶片点到中心的径向距离 $r_{\mathrm{film}} = \sqrt{x_{\mathrm{film}}^2 + y_{\mathrm{film}}^2}$**：
  1. **离线 64 桶预计算 `BoundExitPupil`**：将半对角线 $[0, \text{diag}/2]$ 均分为 `64` 个径向区间 $[r_0, r_1]$，并行在每个区间内用低差异 Halton 序列（`RadicalInverse(0, i)`, `RadicalInverse(1, i)`）在后镜片 $[-1.5 R_{\mathrm{rear}}, 1.5 R_{\mathrm{rear}}]^2$ 上发射 $1024^2 \approx 10^6$ 条探测光线；凡是 `TraceLensesFromFilm` 成功穿出的点，并入二维轴对齐包围盒 `exitPupilBounds[i]`，最后向外膨胀 $2 \cdot \frac{\text{diag}_{\mathrm{proj}}}{\sqrt{10^6}}$ 的安全裕量防止漏采边缘。
  2. **运行时极角旋转采样 `SampleExitPupil`**：对任意胶片点 $(x_{\mathrm{film}}, y_{\mathrm{film}})$，先算半径 $r_{\mathrm{film}}$ 查出对应桶的包围盒，在盒内均匀采样二维点 $\mathbf{p}_{\mathrm{box}}$（面积采样密度 $p_{\mathrm{pupil}} = \frac{1}{\mathrm{Area}(\mathrm{pupilBounds})}$），再按胶片点的极角 $(\cos\phi, \sin\phi) = (x_{\mathrm{film}}/r_{\mathrm{film}}, y_{\mathrm{film}}/r_{\mathrm{film}})$ 做二维旋转对齐真实出瞳方位（前图 b 橙色虚线框；在中心点 $r_{\mathrm{film}} == 0$ 时特判 $\cos\phi = 1, \sin\phi = 0$ 防 `0/0`）。
- **`RealisticCamera` 光线权重 $\mathrm{weight} = \frac{\cos^4\theta}{p_{\mathrm{pupil}}\,z_{\mathrm{rear}}^2}$ 的无跳步辐射度量学证明**：
  为什么真实镜头光线不能像透视相机那样返回 `weight = 1`，而必须乘以 $\frac{\cos^4\theta}{p_{\mathrm{pupil}}\,z_{\mathrm{rear}}^2}$（`cameras.cpp:945-946`）？
  1. 真实相机传感器测量的是落入单个像素面积 $A_{\mathrm{pix}}$ 的**平均辐照度 $E_{\mathrm{pix}}$**（单位 $\mathrm{W/m^2}$，乘以曝光时间与感光灵敏度即为像素响应）：
     $$E_{\mathrm{pix}} = \frac{\Phi_{\mathrm{pix}}}{A_{\mathrm{pix}}} = \frac{1}{A_{\mathrm{pix}}} \int_{A_{\mathrm{pix}}} \left(\int_{\mathcal{H}^2} L_{\mathrm{i}}(\mathbf{p}_{\mathrm{film}}, \omega)\,\cos\theta\,\mathrm{d}\omega\right)\mathrm{d}A(\mathbf{p}_{\mathrm{film}})$$
     （注：根据折射辐射度守恒定理 $L / \eta^2 = \text{const}$，空气进入镜头再到胶片前空气间隙折射率均为 $\eta = 1$，故无镀膜反射损耗时胶片处接收的 $L_{\mathrm{i}}(\mathbf{p}_{\mathrm{film}}, \omega)$ 严格等于镜头外场景沿出射折射光线射入的辐射度 $L_{\mathrm{scene}}$！）
  2. 将半球立体角积分变量 $\mathrm{d}\omega$ 替换为**后镜片采样平面**（位于 $z = z_{\mathrm{rear}}$，法线平行于胶片法线 $(0,0,1)$）上的面积微元 $\mathrm{d}A(\mathbf{p}_{\mathrm{pupil}})$：
     设胶片点 $\mathbf{p}_{\mathrm{film}}$ 到后镜片采样点 $\mathbf{p}_{\mathrm{pupil}}$ 的连线与光轴夹角为 $\theta$（$\cos\theta = \operatorname{Normalize}(\mathbf{p}_{\mathrm{pupil}} - \mathbf{p}_{\mathrm{film}})_z$），则两点距离为 $r = \frac{|z_{\mathrm{rear}}|}{\cos\theta}$，且后镜片采样平面的倾角余弦同样为 $\cos\theta$！代入面积-立体角转换公式 $\mathrm{d}\omega = \frac{\mathrm{d}A(\mathbf{p}_{\mathrm{pupil}})\,\cos\theta}{r^2}$：
     $$\cos\theta\,\mathrm{d}\omega = \cos\theta \cdot \frac{\mathrm{d}A(\mathbf{p}_{\mathrm{pupil}})\,\cos\theta}{(|z_{\mathrm{rear}}| / \cos\theta)^2} = \frac{\cos^4\theta}{z_{\mathrm{rear}}^2}\,\mathrm{d}A(\mathbf{p}_{\mathrm{pupil}})$$
  3. 代回像素平均辐照度积分：
     $$E_{\mathrm{pix}} = \int_{A_{\mathrm{pix}}} \int_{A_{\mathrm{pupil}}} L_{\mathrm{scene}}(\mathbf{p}_{\mathrm{film}}, \mathbf{p}_{\mathrm{pupil}})\,\frac{\cos^4\theta}{z_{\mathrm{rear}}^2}\,\mathrm{d}A(\mathbf{p}_{\mathrm{pupil}})\,\frac{\mathrm{d}A(\mathbf{p}_{\mathrm{film}})}{A_{\mathrm{pix}}}$$
  4. 像素内位置采样密度恰好为 $\frac{1}{A_{\mathrm{pix}}}$（约去外层 $A_{\mathrm{pix}}$），后镜片包围盒采样密度为 $p_{\mathrm{pupil}}$，被镜筒挡住的光线记指示函数 $V \in \{0, 1\}$（若带光圈灰度贴图则为透射率 $w_{\mathrm{stop}}$），故单样本无偏蒙特卡洛估计权重严格为：
     $$\mathrm{weight} = w_{\mathrm{stop}}\,\frac{\cos^4\theta}{p_{\mathrm{pupil}}\,z_{\mathrm{rear}}^2}$$
  - **自然渐晕（Vignetting）闭环验证**（`cpu/integrators.cpp:244-288`）：当采样点落在橙色包围盒内但未落入绿色真实出瞳时，`GenerateRay` 返回空 `{}`；外层积分器保持 `L = SampledSpectrum(0.)` **并照常调用 `Film::AddSample` 将 `filterWeight` 累加进分母 `weightSum`**！这既在数学上等价于指示函数 $V = 0$ 的蒙特卡洛样本，又自然而然地让离轴边角像素呈现出**余弦四次方定律衰减 + 机械遮挡猫眼暗角**的双重真实物理渐晕！

---

## 5.4 像素传感器色度标定与胶片重构管线（`PixelSensor` & `Film`）

![PixelSensor 相机光谱响应最小二乘标定与胶片滤波器重要性采样演进](assets/ch05_sensor_and_film_pipeline.png)

### 1. `PixelSensor`：真实相机 CMOS 光谱响应与 24 色卡最小二乘矩阵标定
源码位置：[film.h (L36-L131)](../pbrt-v4/src/pbrt/film.h#L36) · [film.cpp (L213-L280)](../pbrt-v4/src/pbrt/film.cpp#L213) · [util/math.h (L702-L718)](../pbrt-v4/src/pbrt/util/math.h#L702)

- **问题瓶颈与设计意图（Why）**：
  - 真实数码相机（如 Sony $\alpha$7R III、Canon EOS、Nikon D850）CMOS 拜耳滤色片的光谱灵敏度曲线 $(\bar{r}(\lambda), \bar{g}(\lambda), \bar{b}(\lambda))$ 由有机染料化学特性与红外截止滤镜决定，**违背色度学 Luther–Ives 条件**——即它们**不是**人眼 CIE 1931 $(\bar{x}(\lambda), \bar{y}(\lambda), \bar{z}(\lambda))$ 的精确线性组合（见上图 a 实线与虚线的波形错位）。
  - 若直接把相机传感器积分出的原始 `Sensor RGB` 当作 `sRGB` 显示，画面会出现严重的绿偏和色彩失真。必须复现真实相机 ISP（图像信号处理器）中的**色彩校正矩阵（Color Matrix `XYZFromSensorRGB`）**，将相机原始响应最优映射到标准 CIE XYZ 空间并完成跨光源白平衡。
- **核心机制（How）**：
  1. **传感器光电响应蒙特卡洛积分 `ToSensorRGB`**（`film.h:95-100`）：
     给定快门曝光时间 $t_{\mathrm{exp}}$ 与感光度 $\mathrm{ISO}$，定义成像增益比 `imagingRatio = exposureTime * ISO / 100`（默认 `1.0 * 100 / 100 = 1.0` 无感直通），对光线携带的 4 个波长做重要性加权均值：
     $$\mathrm{RGB}_{\mathrm{sensor}} = \mathrm{imagingRatio} \cdot \frac{1}{4}\sum_{i=0}^{3} \frac{L(\lambda_i)}{p(\lambda_i)} \begin{pmatrix} \bar{r}(\lambda_i) \\ \bar{g}(\lambda_i) \\ \bar{b}(\lambda_i) \end{pmatrix}$$
  2. **两条标定路径构造 `XYZFromSensorRGB`**：
     - **默认理想观察者路径（`sensor == "cie1931"`）**：令 $(\bar{r}, \bar{g}, \bar{b}) = (\bar{x}, \bar{y}, \bar{z})$，若指定了 `whitebalance` 色温，则直接设 `XYZFromSensorRGB = WhiteBalance(sourceWhite, targetWhite)`（Bradford LMS 白平衡矩阵）；未指定时为单位阵。
     - **真实相机传感器 24 色卡线性最小二乘拟合路径**（`film.h:45-78`）：
       内置实测的 **24 块麦克贝斯标准色卡（Macbeth ColorChecker `swatchReflectances[24]`）**全谱反射率 $R_k(\lambda)$（$k = 0 \dots 23$）：
       - 计算在传感器白平衡参考光源 $I_{\mathrm{sensor}}(\lambda)$（默认 $6500\,\mathrm{K}$ 日光）照射下，24 块色卡激发的归一化相机响应，组成 $24 \times 3$ 输入矩阵 $A$；
       - 计算在目标输出色彩空间白点光源 $I_{\mathrm{out}}(\lambda)$ 照射下，24 块色卡对应的真值 CIE XYZ（乘上绿通道能量对齐因子 $\frac{\int I_{\mathrm{sensor}}\bar{y}}{\int I_{\mathrm{sensor}}\bar{g}}$），组成 $24 \times 3$ 目标矩阵 $B$；
       - 求解超定线性最小二乘问题 $\min_{M} \|A M^T - B\|_F^2$，通过正规方程（`LinearLeastSquares`）解得 $3\times 3$ 标定矩阵：
         $$M_{\mathrm{XYZ\leftarrow Sensor}} = \big((A^T A)^{-1} A^T B\big)^T$$
       - 胶片初始化时将其与目标色彩空间矩阵合并为单步矩阵 `outputRGBFromSensorRGB = colorSpace->RGBFromXYZ * sensor->XYZFromSensorRGB`。

---

### 2. `Film` 架构与 `v3 -> v4` 滤波器重要性采样（彻底移除 `FilmTile`）
源码位置：[film.h (L180-L541)](../pbrt-v4/src/pbrt/film.h#L180) · [film.cpp (L484-L1067)](../pbrt-v4/src/pbrt/film.cpp#L484) · [samplers.h (L797-L814)](../pbrt-v4/src/pbrt/samplers.h#L797)

- **问题瓶颈与 `v3 -> v4` 架构跃迁（Why，对照上图 b）**：
  - **PBRT v3 的多像素溅射痛点**：像素重构公式为卷积 $I(x_i, y_i) = \frac{\sum_k f(x_k - x_i, y_k - y_i) L_k}{\sum_k f(x_k - x_i, y_k - y_i)}$。当滤波器支撑半径 $R > 0.5$（如 Gaussian $R=1.5$、Mitchell $R=2.0$）时，v3 在每个像素 `[i, i+1)` 内均匀采样，然后把 1 个样本广播累加到周围 $(2\lceil R\rceil)^2$ 个邻居像素上。这导致相邻线程写同一像素产生**严重数据竞争**，迫使 CPU 端为每个线程分配独立的 `FilmTile` 局部缓冲并在渲染完分块后加互斥锁 `MergeFilmTile`；搬到 GPU Wavefront（百万线程并发随机像素队列）上则会退化为每次写胶片发起十几次全局原子浮点加法！
  - **PBRT v4 破局机制：滤波器重要性采样（Filter Importance Sampling, Ernst et al. 2006）**：
    转换视角——不再“均匀采点、广播权重”，而在生成相机样本 `GetCameraSample`（`samplers.h:799`）时，直接以当前像素中心 $(i + 0.5, j + 0.5)$ 为原点，**按正比于滤波器绝对值 $|f(\Delta x, \Delta y)|$ 的概率密度跨出像素边界在 $[-R, R]^2$ 内重要性采样偏移量 $(\Delta x, \Delta y)$**！
    - 采样权重变为 $w_k = \frac{f(\Delta x_k, \Delta y_k)}{p(\Delta x_k, \Delta y_k)}$（对于处处非负的高斯/盒式/三角滤波器，$p = f / \int f \implies w_k$ 恒为正常数 `1`；对于带负旁瓣的 Mitchell / LanczosSinc 滤波器，$w_k \in \{-1, +1\}$ 仅保留符号！）。
    - **决定性架构收益**：第 $(i, j)$ 号像素自己主动跨界去收集属于它卷积核内的所有光线，**`AddSample(Point2i pFilm, ...)` 永远只写当前线程独占的唯一整数像素 `pixels[pFilm]`**！零锁、零原子操作、零 `FilmTile` 内存开销，CPU 多线程与 GPU Wavefront 完全同构！

- **双累加通道（`rgbSum` vs `rgbSplat`）与数值防护细节（How & Where）**：
  1. **`RGBFilm::Pixel` 内存布局**（`film.h:302-307`）：
     - **独占相机路径累加器 `double rgbSum[3]` 与 `double weightSum`**：必须采用 **64 位 `double`**！若用 32 位 `float`，在高采样数（如 $> 4096$ SPP）下累加和远大于单次增量，会发生“大数吃小数”尾数截断停滞。
     - **双向光源逆向溅射通道 `AtomicDouble rgbSplat[3]`**：当使用双向路径追踪（BDPT）从光源发射光线通过 `Camera::SampleWi` 随机连回胶片连续坐标 `Point2f p` 时，无法提前控制它落在哪个像素的滤波核里，此时只能走传统广播路径 `AddSplat(p, L, lambda)`（`film.cpp:499-525`）：遍历 `splatBounds` 内所有受影响像素评估 `filter.Evaluate`，通过 CAS 原子浮点加法写入 `rgbSplat`（注意光栅离散中心在 `(pi.x + 0.5, pi.y + 0.5)`，故偏移量为 `p - pi - (0.5, 0.5)`）。
     - **最终像素合成公式 `GetPixelRGB`**（`film.h:258-274`）：
       $$\mathrm{RGB}_{\mathrm{out}} = M_{\mathrm{out\leftarrow sensor}} \left( \frac{\sum w_k\,\mathrm{RGB}_k}{\sum w_k} + \frac{s_{\mathrm{splat}}}{\iint f(x,y)\,\mathrm{d}x\,\mathrm{d}y}\sum f(\mathbf{p}_m - \mathbf{p}_{\mathrm{center}})\,\mathrm{RGB}_{\mathrm{splat}, m} \right)$$
  2. **保色相萤火虫钳制与 FP16 溢出保护**：
     - **保色相高光钳制 `maxComponentValue`**（`film.h:245-247`）：为抑制极端低概率焦散路径产生的单像素高亮噪点（Fireflies），不直接独立截断超过阈值的单个通道（独立 `min(r, maxVal)` 会把亮橙色 `(100, 30, 5)` 截成纯黄色 `(10, 10, 5)` 导致严重色相失真！），而是取最大分量 $m = \max(r, g, b)$，按比例整体等比缩放 `rgb *= maxComponentValue / m`，100% 保持色相与饱和度不变。
     - **OpenEXR 半精度 `65504` 防溢出截断**（`film.cpp:543-551`）：默认 `writeFP16 = true` 保存 16-bit Half OpenEXR 以节省一半磁盘体积；IEEE 754 `half` 的最大有限正数为 `65504`，超出即变为 `Inf`（后期合成模糊时一个 `Inf` 像素会污染整块光晕），故导出前显式将 `> 65504` 的通道钳制到 `65504` 并统计告警。

---

### 3. 三类具体胶片实现选型边界：`RGBFilm` / `GBufferFilm` / `SpectralFilm`

| 胶片类型 | 波长采样策略 | 输出通道与核心附加数据 | 典型工程应用场景与关键边界处理 |
| :--- | :--- | :--- | :--- |
| `RGBFilm` | `SampleVisible`（双曲正割重要性采样） | 3 通道线性 `R, G, B` | 标准物理渲染输出，内存占用最小（每像素 `56 Bytes`） |
| `GBufferFilm` | `SampleVisible` | 25 通道 EXR：`R,G,B`、白点照明 `Albedo`、相机/世界坐标 `P`、深度梯度 `dzdx, dzdy`、几何与着色法线 `N, Ns`、`u, v`、在线 Welford `Variance` 与 `RelativeVariance` | 对接 AI / 时空降噪器（OIDN / OptiX / SVGF）或重光照合成管线；**独立维护 `gBufferWeightSum`**——未击中几何体的天空背景射线或镜头渐晕废射线不累加进 `gBufferWeightSum`，防止背景 `(0,0,0)` 把物体边缘几何位置与 UV 拉偏！ |
| `SpectralFilm` | `SampleUniform`（区间 `[lambdaMin, lambdaMax]` 均匀分层） | `R, G, B` 预览层 + `nBuckets` 个等宽光谱分箱通道 `S0.<lambda>nm`（Fichet et al. 2021 标准光谱 EXR 格式） | 光学仿真、跨照明重渲染与科学测光；**色散边界特判**（`film.h:453-460`）：当检测到 `lambda.SecondaryTerminated()` 时，仅将 `lambda[0]` 投入对应分箱，并将辐射度与权重同时乘上 `NSpectrumSamples`（`4` 倍）以匹配未终止样本的分箱权重基准 |

---

## 全章核心知识链路总结（架构心智地图）

1. **空间与积分基准**：`CameraTransform` 默认以仅含平移的 **`CameraWorld` 空间**兼顾近景满精度浮点求交与静态世界 BVH 不变性；所有相机均是**测量方程** $I = \iiint W_{\mathrm{e}}\,L_{\mathrm{i}}|\cos\theta|\,\mathrm{d}t\,\mathrm{d}\omega\,\mathrm{d}A$ 的物理采样器。
2. **四类相机选型与光学机制**：
   - `Orthographic / Perspective`：四级矩阵链直达相机空间，通过“主光线交对焦面 $\mathbf{p}_{\mathrm{focus}}$ + 同心圆盘采透镜点 $\mathbf{p}_{\mathrm{lens}}$”三步构造薄透镜景深；透视投影在 $z=1$ 平面均匀采样导出 $p_\omega = \frac{1}{A\cos^3\theta}$ 与 $W_{\mathrm{e}} = \frac{1}{A\,A_{\mathrm{lens}}\cos^4\theta}$。
   - `SphericalCamera`：默认采用 Clarberg 正八面体保面积映射 + 跨界镜像折叠 `WrapEqualAreaSquare` 实现 $4\pi$ 球面无极点畸变全景采集。
   - `RealisticCamera`：沿 $-Z$ 逐片追迹球面玻璃与异形光阑，利用近轴光线提取厚透镜主平面自动解算合焦胶片距，通过 64 桶径向出瞳预计算 `exitPupilBounds` + 极角旋转采样消除 $>80\%$ 镜筒废光线，并以严格辐射度雅可比权重 $\frac{\cos^4\theta}{p_{\mathrm{pupil}}\,z_{\mathrm{rear}}^2}$ 与废光线零辐射累加自然复现猫眼散景及边缘渐晕。
3. **传感器与胶片重构**：`PixelSensor` 用 24 色卡最小二乘矩阵消除真实 CMOS 滤色片对 Luther–Ives 条件的偏离；`Film` 通过 **滤波器重要性采样** 将主路径变为零争用单像素双精度累加 `AddSample(Point2i)`，仅对双向光源连接保留原子广播 `AddSplat(Point2f)`。
