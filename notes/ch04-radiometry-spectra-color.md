# Ch 04. Radiometry, Spectra, and Color — 全章无损高密度笔记

> **核心主线**：建立光能传输的物理度量基准（证明**辐射度 Radiance $L$** 为何是光线追踪唯一追踪的核心守恒量），剖析 PBRT v3 $\to$ v4 从三通道 RGB 转向**四波长分层重要性采样 + 英雄波长（Hero Wavelength）全光谱渲染管线**的架构变革，并打通色度学投影（CIE XYZ / `RGBColorSpace`）与 **Jakob–Hanika (2019) `RGBSigmoidPolynomial` 光谱提升**的完整闭环。
> **对应源码**：[util/spectrum.h](../pbrt-v4/src/pbrt/util/spectrum.h) · [util/spectrum.cpp](../pbrt-v4/src/pbrt/util/spectrum.cpp) · [util/color.h](../pbrt-v4/src/pbrt/util/color.h) · [util/color.cpp](../pbrt-v4/src/pbrt/util/color.cpp) · [util/colorspace.h](../pbrt-v4/src/pbrt/util/colorspace.h) · [util/colorspace.cpp](../pbrt-v4/src/pbrt/util/colorspace.cpp) · [util/sampling.h](../pbrt-v4/src/pbrt/util/sampling.h)

---

## 4.1 辐射度量学与光度学（Radiometry & Photometry）

### 1. 几何光学物理前提（PBRT 渲染管线适用边界）
- **设计意图（Why）**：完整求解电磁波麦克斯韦方程组（衍射、干涉、偏振耦合）在大规模三维场景中的计算代价不可承受。渲染器必须明确划定宏观几何光学近似的物理假设边界，以确定哪些光学现象可纳入线性标量路径积分，哪些现象被排除在外。
- **五大前提条件与失效边界**：
  1. **线性性（Linearity）**：两束光同时照射系统的输出等于各自单独照射输出之和（排除了超高光强下的非线性光学效应）。
  2. **能量守恒（Energy Conservation）**：无源散射界面出射总能量不超过入射总能量。
  3. **忽略偏振（No Polarization）**：仅追踪光强的标量功率密度，不追踪电场振动方向（Stokes 向量与 Mueller 矩阵）。*失效边界*：多次镜面/水面布儒斯特角反射或双折射晶体的偏振衰减在标量模型下存在微小偏差。
  4. **无荧光与磷光（No Fluorescence / Phosphorescence）**：光子在散射前后波长 $\lambda$ 严格保持不变（无跨波长能量转移），且无时间延迟。该假设使得**不同波长的光传输方程彼此解耦**，可独立对有限个波长做蒙特卡洛采样（第 14 章体积光谱 MIS 与色散除外）。
  5. **稳态平衡（Steady State）**：光速 $c$ 远大于场景动态变化速度，光能在瞬间达到稳态分布（排除了飞秒瞬态成像 Time-of-Flight）。

---

### 2. 辐射度量四级阶梯与辐射度（Radiance）沿射线守恒定理

![辐射度投影几何与真空沿射线守恒](assets/ch04_radiometry_geometry.png)

- **设计意图（Why）**：
  - 光源发射的总能量（焦耳 $Q$）或总功率（瓦特 $\Phi$）是全局累积量。若光线追踪直接追踪通量 $\Phi$ 或辐照度 $E$，它们在自由空间传播时会随距离平方 $1/r^2$ 衰减，导致每走一步都必须显式耦合距离因子，且相机像素传感器的响应也不与总通量直接成正比。
  - 渲染器需要一个**对空间位置和传播方向同时取极限导数**的密度量，使得它在真空中沿任意几何射线传播时**数值恒定不变**，且像素感光响应恰好与它成正比——这就是**辐射度（Radiance, $L$）**存在的根本原因。
- **核心机制与四级导数推导（How）**：
  前置符号定义：设 $Q$ 为辐射能量（单位 $\mathrm{J}$），$t$ 为时间（单位 $\mathrm{s}$），$\mathrm{d}A$ 为空间表面微元面积（单位 $\mathrm{m^2}$），$\mathbf{n}$ 为微元单位法线，$\omega$ 为单位方向向量，$\theta$ 为 $\omega$ 与 $\mathbf{n}$ 的夹角，$\mathrm{d}\omega$ 为微分立体角（单位球面上的投影面积微元，单位 $\mathrm{sr}$，球面总立体角为 $4\pi\,\mathrm{sr}$），$\mathrm{d}A^\perp = \mathrm{d}A\,|\cos\theta|$ 为微元 $\mathrm{d}A$ 垂直于方向 $\omega$ 的**投影面积**（见上图 a）。
  1. **辐射通量 / 功率（Radiant Flux / Power, $\Phi$）**：单位时间内流过的辐射能量：
     $$\Phi = \frac{\mathrm{d}Q}{\mathrm{d}t} \quad [\mathrm{W} = \mathrm{J/s}]$$
  2. **辐射强度（Radiant Intensity, $I$）**：点光源在单位立体角内发射的通量密度（**仅适用于无面积点光源**，因为点光源面积 $\mathrm{d}A = 0$，无法对面积求导）：
     $$I(\omega) = \frac{\mathrm{d}\Phi}{\mathrm{d}\omega} \quad [\mathrm{W\cdot sr^{-1}}]$$
  3. **辐照度（Irradiance, $E$）与辐射出射度（Radiant Exitance, $M$）**：单位表面积接收（$E$）或发射（$M$）的通量密度（不区分方向，对整个半球方向积分后的面密度）：
     $$E(\mathbf{p}) = \frac{\mathrm{d}\Phi_{\mathrm{i}}(\mathbf{p})}{\mathrm{d}A}, \qquad M(\mathbf{p}) = \frac{\mathrm{d}\Phi_{\mathrm{o}}(\mathbf{p})}{\mathrm{d}A} \quad [\mathrm{W\cdot m^{-2}}]$$
     *朗伯余弦定律与距离平方反比律直接推论*：点光源（均匀强度 $I = \Phi / (4\pi)$）在距离 $r$、入射倾角 $\theta$ 的微元 $\mathrm{d}A$ 上张开的立体角为 $\mathrm{d}\omega = \frac{\mathrm{d}A\cos\theta}{r^2}$，故接收辐照度为 $E = \frac{I\,\mathrm{d}\omega}{\mathrm{d}A} = \frac{\Phi\cos\theta}{4\pi r^2}$。
  4. **辐射度（Radiance, $L$）**：单位立体角、**单位垂直投影面积**上的通量二阶导数：
     $$L(\mathbf{p}, \omega) = \frac{\mathrm{d}^2\Phi(\mathbf{p}, \omega)}{\mathrm{d}\omega\,\mathrm{d}A^\perp} = \frac{\mathrm{d}^2\Phi(\mathbf{p}, \omega)}{\mathrm{d}\omega\,\mathrm{d}A\,|\cos\theta|} \quad [\mathrm{W\cdot m^{-2}\cdot sr^{-1}}]$$
     *为何必须除以投影面积 $\mathrm{d}A|\cos\theta|$ 而非原始面积 $\mathrm{d}A$*：以掠射角观察均匀发光面时，同一视角立体角 $\mathrm{d}\omega$ 覆盖的表面原始面积按 $1/\cos\theta$ 放大，进入瞳孔的光子数与垂直观察时相同；除以 $\mathrm{d}A|\cos\theta|$ 消除了观察倾角造成的几何面积膨胀，使理想漫反射面在各观察方向上的表观亮度 $L$ 恒定。

- **真空沿射线辐射度守恒严格证明（见上图 b）**：
  设真空中（无吸收与散射介质）有两个彼此可见的表面微元 $\mathrm{d}A_1$（中心 $\mathbf{p}_1$，法线 $\mathbf{n}_1$）与 $\mathrm{d}A_2$（中心 $\mathbf{p}_2$，法线 $\mathbf{n}_2$），两者距离为 $r = \|\mathbf{p}_2 - \mathbf{p}_1\|$，连线方向与 $\mathbf{n}_1, \mathbf{n}_2$ 的夹角分别为 $\theta_1, \theta_2$。
  - 从 $\mathbf{p}_1$ 看到的 $\mathrm{d}A_2$ 所张立体角为 $\mathrm{d}\omega_{1\to 2} = \frac{\mathrm{d}A_2\cos\theta_2}{r^2}$；由辐射度定义，$\mathrm{d}A_1$ 向 $\mathrm{d}A_2$ 发射的微元通量为：
    $$\mathrm{d}^2\Phi_{1\to 2} = L_1(\mathbf{p}_1, \omega)\,\mathrm{d}\omega_{1\to 2}\,\mathrm{d}A_1\cos\theta_1 = L_1(\mathbf{p}_1, \omega)\frac{\mathrm{d}A_1\cos\theta_1\,\mathrm{d}A_2\cos\theta_2}{r^2}$$
  - 对称地，从 $\mathbf{p}_2$ 看到的 $\mathrm{d}A_1$ 所张立体角为 $\mathrm{d}\omega_{2\to 1} = \frac{\mathrm{d}A_1\cos\theta_1}{r^2}$，$\mathrm{d}A_2$ 从该立体角接收的微元通量为：
    $$\mathrm{d}^2\Phi_{2\leftarrow 1} = L_2(\mathbf{p}_2, \omega)\,\mathrm{d}\omega_{2\to 1}\,\mathrm{d}A_2\cos\theta_2 = L_2(\mathbf{p}_2, \omega)\frac{\mathrm{d}A_1\cos\theta_1\,\mathrm{d}A_2\cos\theta_2}{r^2}$$
  - 真空中无能量损耗，$\mathrm{d}^2\Phi_{1\to 2} = \mathrm{d}^2\Phi_{2\leftarrow 1}$，约去两侧完全对称的几何吞吐因子（Throughput）$\frac{\mathrm{d}A_1\cos\theta_1\,\mathrm{d}A_2\cos\theta_2}{r^2}$，即得：
    $$L_1(\mathbf{p}_1, \omega) = L_2(\mathbf{p}_2, \omega)$$

- **表面两侧极限不连续与 PBRT 方向向量全局约定（When & Where）**：
  - **边界问题**：在非透明表面点 $\mathbf{p}$ 处，辐射度沿法线正侧极限 $L^+(\mathbf{p}, \omega)$ 与负侧极限 $L^-(\mathbf{p}, \omega)$ 不连续。
  - **PBRT 全局约定（源码极易踩坑点）**：定义到达表面的**入射辐射度 $L_{\mathrm{i}}(\mathbf{p}, \omega)$** 与离开表面的**出射辐射度 $L_{\mathrm{o}}(\mathbf{p}, \omega)$** 时，**所有方向参数 $\omega$ 一律定义为从着色点 $\mathbf{p}$ 出发指向外部（Pointing Away from $\mathbf{p}$）**！
    - 原因：如此约定后，入射方向 $\omega_{\mathrm{i}}$ 与出射方向 $\omega_{\mathrm{o}}$ 在同一侧半球都有 $\mathbf{n}\cdot\omega > 0$，计算余弦因子与局部球坐标 $(\theta, \phi)$ 时无需反复对入射向量取负号。
    - 在此约定下，若单位向量 $\omega = \frac{\mathbf{p}_2 - \mathbf{p}_1}{\|\mathbf{p}_2 - \mathbf{p}_1\|}$ 从 $\mathbf{p}_1$ 指向 $\mathbf{p}_2$，真空辐射度守恒写作：
      $$L_{\mathrm{i}}(\mathbf{p}_2, -\omega) = L_{\mathrm{o}}(\mathbf{p}_1, \omega)$$

---

### 3. 光谱辐射量与光度学（Spectral Radiometry & Photometry）
源码位置：[util/spectrum.h (L86)](../pbrt-v4/src/pbrt/util/spectrum.h#L86) · [util/spectrum.cpp (L37-L47)](../pbrt-v4/src/pbrt/util/spectrum.cpp#L37) · [lights.cpp (L196-L206)](../pbrt-v4/src/pbrt/lights.cpp#L196)

- **设计意图（Why）**：
  1. 材质反射率与折射率随波长 $\lambda$ 剧烈变化，必须对波长再求一阶导数得到**光谱辐射度** $L_\lambda = \frac{\mathrm{d}L}{\mathrm{d}\lambda}$（单位 $\mathrm{W\cdot m^{-2}\cdot sr^{-1}\cdot nm^{-1}}$；在不致混淆时简记为 $L(\mathbf{p}, \omega, \lambda)$）。
  2. 真实工业灯光资产（IES 测光文件、灯泡流明标定、摄影曝光）均按**人眼感知亮度（光度学 Photometry）**而非物理瓦特标定：同样 $1\,\mathrm{W}$ 的 $555\,\mathrm{nm}$ 绿光在人眼看来极亮，而 $1\,\mathrm{W}$ 的 $780\,\mathrm{nm}$ 近红外光在人眼看来几乎全黑。渲染器必须提供物理光谱功率到人眼光度学单位的归一化转换桥梁。
- **核心机制（How）**：
  CIE 标准明视觉（Photopic）光谱光视效率函数 $V(\lambda)$（在 CIE 1931 体系中定义为等于色匹配函数 $\bar{y}(\lambda)$，峰值位于 $555\,\mathrm{nm}$，最大光视效能常数 $K_{\mathrm{m}} \approx 683\,\mathrm{lm/W}$）将任意光谱辐射量 $X_\lambda(\lambda)$ 积分映射为对应的光度学量：
  $$X_{\mathrm{v}} = 683 \int_{\lambda_{\min}}^{\lambda_{\max}} X_\lambda(\lambda)\,V(\lambda)\,\mathrm{d}\lambda$$

| 辐射度量学物理量 | 辐射单位 | 对应光度学物理量 | 光度学单位 |
| :--- | :--- | :--- | :--- |
| 辐射功率 Radiant Flux | 瓦特 W | 光通量 Luminous Flux | 流明 lm |
| 辐射强度 Radiant Intensity | W / sr | 发光强度 Luminous Intensity | 坎德拉 cd (= lm / sr) |
| 辐照度 Irradiance | W / m² | 照度 Illuminance | 勒克斯 lx (= lm / m²) |
| 辐射度 Radiance | W / (m² · sr) | 亮度 Luminance | 尼特 nit (= cd / m²) |

- **工程落点与源码特判（When & Where）**：
  - 在 `PointLight::Create` 等光源初始化路径中（`lights.cpp:196-206`），用户常传入任意未归一化的发射光谱形状 `I` 并通过光度学参数 `power`（光通量 $\Phi_{\mathrm{v}}$）指定总流明。PBRT 调用 `sc /= SpectrumToPhotometric(I)` 除以该光谱与 $\bar{y}(\lambda)$ 的内积 $\int I(\lambda)\bar{y}(\lambda)\,\mathrm{d}\lambda$，将任意形状的光谱统一锚定到相同的光度学基准，再乘上目标功率。
  - **`RGBIlluminantSpectrum` 边界特判**（`spectrum.cpp:43-45`）：
    ```cpp
    if (s.Is<RGBIlluminantSpectrum>())
        s = s.Cast<RGBIlluminantSpectrum>()->Illuminant();
    return InnerProduct(&Spectra::Y(), s);
    ```
    *原因*：`RGBIlluminantSpectrum` 由“色彩空间白点基准照明体光谱（如 D65）”乘以“RGB 反射率调制曲线”构成。若直接对乘积积分做归一化，输入纯蓝光 `RGB(0, 0, 1)` 会因 $\bar{y}(\lambda)$ 在蓝光区权重极小而被异常放大数十倍（破坏用户指定的 RGB 相对色彩比例）。因此 `SpectrumToPhotometric` 特判提取底层白点基准照明体 `Illuminant()` 计算归一化分母，保留 RGB 自身的亮度权重。

---

## 4.2 辐射度量积分变换（Working with Radiometric Integrals）

- **设计意图（Why）**：渲染方程本质上是在半球方向空间 $\mathcal{H}^2(\mathbf{n})$ 上对入射辐射度做积分，但场景中的面光源定义在三维几何表面 $A'$ 上，而采样算法运行在二维参数域 $(\theta, \phi)$ 或 $[0,1)^2$ 上。若缺少各测度空间之间的精确雅可比（Jacobian）行列式转换，直接套用错误微元会导致严重的能量偏差（如漏乘 $\sin\theta$ 或距离平方雅可比）。
- **三大核心积分恒等式与推导（How）**：
  1. **投影立体角（Projected Solid Angle）与球坐标展开**：
     定义投影立体角微元 $\mathrm{d}\omega^\perp = |\cos\theta|\,\mathrm{d}\omega$（几何意义：将单位球面上的微元立体角 $\mathrm{d}\omega$ 垂直正交投影到切平面单位圆盘上的面积微元）。结合球坐标立体角微元 $\mathrm{d}\omega = \sin\theta\,\mathrm{d}\theta\,\mathrm{d}\phi$，表面点 $\mathbf{p}$ 的辐照度积分为：
     $$E(\mathbf{p}) = \int_{\mathcal{H}^2(\mathbf{n})} L_{\mathrm{i}}(\mathbf{p}, \omega)\,\mathrm{d}\omega^\perp = \int_{\mathcal{H}^2(\mathbf{n})} L_{\mathrm{i}}(\mathbf{p}, \omega)|\cos\theta|\,\mathrm{d}\omega = \int_0^{2\pi}\int_0^{\pi/2} L_{\mathrm{i}}(\mathbf{p}, \theta, \phi)\cos\theta\sin\theta\,\mathrm{d}\theta\,\mathrm{d}\phi$$
     - **各向同性常量辐射度积分基准（$\pi$ 因子来源）**：当半球各方向入射辐射度恒为常数 $L_{\mathrm{i}}(\mathbf{p}, \omega) = L_0$ 时：
       $$E(\mathbf{p}) = L_0 \int_0^{2\pi}\mathrm{d}\phi \int_0^{\pi/2}\cos\theta\sin\theta\,\mathrm{d}\theta = L_0 \cdot (2\pi) \cdot \left[\frac{1}{2}\sin^2\theta\right]_0^{\pi/2} = \pi L_0$$
       注意结果是 **$\pi L_0$ 而非半球表面积 $2\pi L_0$**（因为投影立体角把单位半球正交投影成了面积为 $\pi$ 的单位圆盘）。
  2. **方向立体角测度 $\leftrightarrow$ 发射面面积测度转换（直接光照 NEE 理论基石）**：
     设着色点 $\mathbf{p}$ 接收来自面积光源表面 $A'$ 上点 $\mathbf{p}'$（单位法线 $\mathbf{n}'$）的辐射，令距离 $r = \|\mathbf{p} - \mathbf{p}'\|$，$\omega = \frac{\mathbf{p}' - \mathbf{p}}{r}$，$\theta$ 为 $\omega$ 与 $\mathbf{p}$ 处法线 $\mathbf{n}$ 的夹角，$\theta'$ 为 $-\omega$ 与光源法线 $\mathbf{n}'$ 的夹角，则 $\mathrm{d}\omega = \frac{\mathrm{d}A'\,|\cos\theta'|}{r^2}$，方向积分严格等价于光源表面面积积分：
     $$E(\mathbf{p}) = \int_{A'} L_{\mathrm{o}}(\mathbf{p}', -\omega)\,V(\mathbf{p}\leftrightarrow\mathbf{p}')\,\frac{|\cos\theta|\,|\cos\theta'|}{r^2}\,\mathrm{d}A'$$
     其中 $V(\mathbf{p}\leftrightarrow\mathbf{p}') \in \{0, 1\}$ 为两点间可见性示性函数。
  3. **面光源总发射功率积分**：
     $$\Phi = \int_A M(\mathbf{p})\,\mathrm{d}A = \int_A \int_{\mathcal{H}^2(\mathbf{n})} L_{\mathrm{o}}(\mathbf{p}, \omega)|\cos\theta|\,\mathrm{d}\omega\,\mathrm{d}A$$
     若面积为 $A$ 的漫反射面光源向半球均匀发射恒定辐射度 $L_{\mathrm{e}}$，则其出射度 $M = \pi L_{\mathrm{e}}$，总功率 $\Phi = \pi A L_{\mathrm{e}}$（对应 `DiffuseAreaLight::Phi`）。

---

## 4.3 表面反射与次表面散射函数（BRDF / BTDF / BSDF & BSSRDF）

### 1. BRDF、BTDF 与统一 BSDF
- **设计意图（Why）**：
  我们需要一个仅由材质本征物理属性决定的四维响应函数，用来刻画来自方向 $\omega_{\mathrm{i}}$ 的入射光在表面点 $\mathbf{p}$ 处向观察方向 $\omega_{\mathrm{o}}$ 散射的比例。
  - **关键设计抉择——为何定义 $\mathrm{d}L_{\mathrm{o}} / \mathrm{d}E$ 而非 $\mathrm{d}L_{\mathrm{o}} / \mathrm{d}L_{\mathrm{i}}$？**
    一束立体角为 $\mathrm{d}\omega_{\mathrm{i}}$、辐射度为 $L_{\mathrm{i}}$ 的平行光斜射到理想漫反射表面上，单位面积截获的实际能量是微分辐照度 $\mathrm{d}E(\mathbf{p}, \omega_{\mathrm{i}}) = L_{\mathrm{i}}(\mathbf{p}, \omega_{\mathrm{i}})|\cos\theta_{\mathrm{i}}|\,\mathrm{d}\omega_{\mathrm{i}}$，因此散射出的表观亮度 $\mathrm{d}L_{\mathrm{o}}$ 正比于 $\mathrm{d}E$ 而非 $L_{\mathrm{i}}$。将分母定义为 $\mathrm{d}E$ 带来两个决定性数学性质：① 理想漫反射材质的反射函数成为与角度无关的**常数**；② 入射方向与出射方向满足完全对称的**亥姆霍兹互易性**（若分母不带 $|\cos\theta_{\mathrm{i}}|$，互易性就会破坏不对称）。
- **核心定义与物理约束定律（How）**：
  1. **双向反射分布函数（BRDF, $f_{\mathrm{r}}$）**：反射同一侧半球（$\omega_{\mathrm{i}}, \omega_{\mathrm{o}} \in \mathcal{H}^2(\mathbf{n})$）微分出射辐射度与微分入射辐照度之比：
     $$f_{\mathrm{r}}(\mathbf{p}, \omega_{\mathrm{o}}, \omega_{\mathrm{i}}) = \frac{\mathrm{d}L_{\mathrm{o}}(\mathbf{p}, \omega_{\mathrm{o}})}{\mathrm{d}E(\mathbf{p}, \omega_{\mathrm{i}})} = \frac{\mathrm{d}L_{\mathrm{o}}(\mathbf{p}, \omega_{\mathrm{o}})}{L_{\mathrm{i}}(\mathbf{p}, \omega_{\mathrm{i}})|\cos\theta_{\mathrm{i}}|\,\mathrm{d}\omega_{\mathrm{i}}} \quad [\mathrm{sr^{-1}}]$$
     对整个入射半球积分即得**表面反射方程**：
     $$L_{\mathrm{o}}(\mathbf{p}, \omega_{\mathrm{o}}) = \int_{\mathcal{H}^2(\mathbf{n})} f_{\mathrm{r}}(\mathbf{p}, \omega_{\mathrm{o}}, \omega_{\mathrm{i}})\,L_{\mathrm{i}}(\mathbf{p}, \omega_{\mathrm{i}})|\cos\theta_{\mathrm{i}}|\,\mathrm{d}\omega_{\mathrm{i}}$$
  2. **BRDF 两大物理公理**：
     - **亥姆霍兹互易性（Helmholtz Reciprocity）**：对调入射与出射方向，BRDF 值严格相等：
       $$f_{\mathrm{r}}(\mathbf{p}, \omega_{\mathrm{i}}, \omega_{\mathrm{o}}) = f_{\mathrm{r}}(\mathbf{p}, \omega_{\mathrm{o}}, \omega_{\mathrm{i}})$$
       （该性质是双向路径追踪 BDPT 与光子映射连接相机路径与光源路径的合法性前提）。
     - **能量守恒（Energy Conservation）与两类反射率**：
       - **方向-半球反射率（Directional-Hemispherical Reflectance, $\rho_{\mathrm{hd}}$）**：给定单一方向入射通量，向整个半球反射的总能量比例（由互易性，等价于均匀半球光照 $L_{\mathrm{i}}=1$ 下沿 $\omega_{\mathrm{o}}$ 观察到的辐射度），必须满足 $0 \le \rho_{\mathrm{hd}}(\omega_{\mathrm{o}}) \le 1$：
         $$\rho_{\mathrm{hd}}(\omega_{\mathrm{o}}) = \int_{\mathcal{H}^2(\mathbf{n})} f_{\mathrm{r}}(\mathbf{p}, \omega_{\mathrm{o}}, \omega_{\mathrm{i}})|\cos\theta_{\mathrm{i}}|\,\mathrm{d}\omega_{\mathrm{i}} \le 1$$
         *推论*：若理想朗伯漫反射体的总反照率为 $R \in [0, 1]$ 且 $f_{\mathrm{r}} = c$ 为常数，代入得 $\rho_{\mathrm{hd}} = c \int_{\mathcal{H}^2}|\cos\theta_{\mathrm{i}}|\,\mathrm{d}\omega_{\mathrm{i}} = \pi c = R \implies f_{\mathrm{r}} = \frac{R}{\pi}$。
       - **半球-半球反射率（Hemispherical-Hemispherical Reflectance, $\rho_{\mathrm{hh}}$）**：各向同性漫射光照下表面反射总通量与入射总通量之比：
         $$\rho_{\mathrm{hh}} = \frac{1}{\pi}\int_{\mathcal{H}^2(\mathbf{n})}\int_{\mathcal{H}^2(\mathbf{n})} f_{\mathrm{r}}(\mathbf{p}, \omega_{\mathrm{o}}, \omega_{\mathrm{i}})|\cos\theta_{\mathrm{o}}|\,|\cos\theta_{\mathrm{i}}|\,\mathrm{d}\omega_{\mathrm{i}}\,\mathrm{d}\omega_{\mathrm{o}} \in [0, 1]$$
  3. **双向透射分布函数（BTDF, $f_{\mathrm{t}}$）与双向散射分布函数（BSDF, $f$）**：
     - 当光线穿透界面进入另一侧半球（$\omega_{\mathrm{i}}$ 与 $\omega_{\mathrm{o}}$ 分处表面两侧）时，用 $f_{\mathrm{t}}(\mathbf{p}, \omega_{\mathrm{o}}, \omega_{\mathrm{i}})$ 描述透射分布。**注意非对称折射缩放边界**：当两侧介质折射率不同（$\eta_{\mathrm{i}} \neq \eta_{\mathrm{o}}$）时，斯涅尔折射会压缩或扩张光束立体角，使辐射度发生 $L_{\mathrm{o}} / \eta_{\mathrm{o}}^2 = L_{\mathrm{i}} / \eta_{\mathrm{i}}^2$ 缩放，因此 BTDF **不直接满足字面对称**，而是满足 $\frac{f_{\mathrm{t}}(\mathbf{p}, \omega_{\mathrm{o}}, \omega_{\mathrm{i}})}{\eta_{\mathrm{o}}^2} = \frac{f_{\mathrm{t}}(\mathbf{p}, \omega_{\mathrm{i}}, \omega_{\mathrm{o}})}{\eta_{\mathrm{i}}^2}$（第 9 章 `TransportMode::Radiance` vs `Importance` 将专门处理该伴随因子）。
     - **BSDF 统一形式**：合并反射与透射为定义在整个单位球面 $\mathcal{S}^2$ 上的 $f(\mathbf{p}, \omega_{\mathrm{o}}, \omega_{\mathrm{i}})$，散射方程统一写作：
       $$L_{\mathrm{o}}(\mathbf{p}, \omega_{\mathrm{o}}) = \int_{\mathcal{S}^2} f(\mathbf{p}, \omega_{\mathrm{o}}, \omega_{\mathrm{i}})\,L_{\mathrm{i}}(\mathbf{p}, \omega_{\mathrm{i}})|\cos\theta_{\mathrm{i}}|\,\mathrm{d}\omega_{\mathrm{i}}$$

---

### 2. 次表面散射分布函数（BSSRDF）
- **设计意图（Why）**：BSDF 隐含了**局部性假设**——光子在点 $\mathbf{p}$ 入射后仍在同一点 $\mathbf{p}$ 出射。对于金属或粗糙塑料，光子在界面微米级深度内即完成散射，小于像素覆盖尺度，BSDF 假设完全成立；但对于人类皮肤、蜡烛、玉石、牛奶等半透明高散射介质，光子进入内部经历成百上千次体积散射后，从距离入射点 $\mathbf{p}_{\mathrm{i}}$ 数毫米外的另一位置 $\mathbf{p}_{\mathrm{o}}$ 穿出。若强行用 BSDF 渲染，会丢失标志性的阴影边缘柔化、薄耳廓透光与曲率红移现象。
- **核心机制（How）**：
  将单点响应升级为双点八维函数 **BSSRDF** $S(\mathbf{p}_{\mathrm{o}}, \omega_{\mathrm{o}}, \mathbf{p}_{\mathrm{i}}, \omega_{\mathrm{i}})$，定义为出射点 $\mathbf{p}_{\mathrm{o}}$ 的微分出射辐射度与入射点 $\mathbf{p}_{\mathrm{i}}$ 的**微分入射通量** $\mathrm{d}\Phi_{\mathrm{i}}(\mathbf{p}_{\mathrm{i}}, \omega_{\mathrm{i}}) = L_{\mathrm{i}}(\mathbf{p}_{\mathrm{i}}, \omega_{\mathrm{i}})|\cos\theta_{\mathrm{i}}|\,\mathrm{d}\omega_{\mathrm{i}}\,\mathrm{d}A(\mathbf{p}_{\mathrm{i}})$ 之比：
  $$S(\mathbf{p}_{\mathrm{o}}, \omega_{\mathrm{o}}, \mathbf{p}_{\mathrm{i}}, \omega_{\mathrm{i}}) = \frac{\mathrm{d}L_{\mathrm{o}}(\mathbf{p}_{\mathrm{o}}, \omega_{\mathrm{o}})}{\mathrm{d}\Phi_{\mathrm{i}}(\mathbf{p}_{\mathrm{i}}, \omega_{\mathrm{i}})} \quad [\mathrm{m^{-2}\cdot sr^{-1}}]$$
  出射辐射度需要对**整个物体表面积 $A$** 和**入射方向半球 $\mathcal{H}^2(\mathbf{n}_{\mathrm{i}})$** 做双重积分：
  $$L_{\mathrm{o}}(\mathbf{p}_{\mathrm{o}}, \omega_{\mathrm{o}}) = \int_A \int_{\mathcal{H}^2(\mathbf{n}_{\mathrm{i}})} S(\mathbf{p}_{\mathrm{o}}, \omega_{\mathrm{o}}, \mathbf{p}_{\mathrm{i}}, \omega_{\mathrm{i}})\,L_{\mathrm{i}}(\mathbf{p}_{\mathrm{i}}, \omega_{\mathrm{i}})|\cos\theta_{\mathrm{i}}|\,\mathrm{d}\omega_{\mathrm{i}}\,\mathrm{d}A(\mathbf{p}_{\mathrm{i}})$$
  - *退化一致性验证*：当介质平均自由程趋近于 $0$ 时，$S(\mathbf{p}_{\mathrm{o}}, \omega_{\mathrm{o}}, \mathbf{p}_{\mathrm{i}}, \omega_{\mathrm{i}}) \to \delta(\mathbf{p}_{\mathrm{o}} - \mathbf{p}_{\mathrm{i}})\,f(\mathbf{p}_{\mathrm{o}}, \omega_{\mathrm{o}}, \omega_{\mathrm{i}})$，面积积分被狄拉克 $\delta$ 消去，严格退化回 BSDF 散射方程。
- **选型判据（When & Where）**：
  - 均匀/非均匀大体积烟雾、云层、带内部精细结构的水体 $\to$ 直接用第 11/14 章 `Medium` + `VolPathIntegrator` 显式追踪内部散射路径；
  - 高反照率、极短平均自由程的致密半透明固体（皮肤、大理石、蜡） $\to$ 显式随机游走步数过多，改用第 11.5 / 14.4 章 `TabulatedBSSRDF` 预积分径向扩散剖面 + 三轴表面探测光线一步跨过内部多次散射。

---

## 4.4 热辐射发光与标准照明体（Blackbody Radiation & Standard Illuminants）
源码位置：[util/spectrum.h (L69-L84)](../pbrt-v4/src/pbrt/util/spectrum.h#L69) · [util/spectrum.h (L497-L529)](../pbrt-v4/src/pbrt/util/spectrum.h#L497) · [util/spectrum.cpp (L2533-L2566)](../pbrt-v4/src/pbrt/util/spectrum.cpp#L2533)

![黑体辐射与可见光四波长分层重要性采样](assets/ch04_blackbody_and_wavelength_sampling.png)

### 1. 普朗克黑体辐射定律与维恩峰值归一化
- **设计意图（Why）**：白炽钨丝灯、烛火、熔岩、恒星等热光源的连续光谱形状完全由绝对温度 $T$（单位开尔文 $\mathrm{K}$）决定，手工指定几百个波长采样点既繁琐又不精确。然而，**原始普朗克黑体辐射的能量随温度呈极端幂律暴涨**（总出射度按 $T^4$ 增长，峰值光谱辐射度按 $T^5$ 增长）：若场景设计师将灯光色温从暖黄 $2700\,\mathrm{K}$ 调整为日光 $6500\,\mathrm{K}$，原始物理辐射度会暴涨约 $(6500/2700)^5 \approx 80$ 倍，导致画面瞬间严重过曝。因此工程上必须将**色温决定的相对光谱形状**与**灯光亮度功率**彻底解耦。
- **核心机制与物理公式（How）**：
  1. **普朗克定律（Planck's Law）**（`Blackbody(lambda, T)`，`spectrum.h:69-80`）：
     理想黑体（吸收率 $\equiv 1$、反射率 $\equiv 0$）在绝对温度 $T$、真空波长 $l = \lambda \times 10^{-9}\,\mathrm{m}$（注意输入参数 `lambda` 单位为 $\mathrm{nm}$，必须先乘 $10^{-9}$ 转为国际单位米！）下发射的光谱辐射度为：
     $$L_{\mathrm{e}}(l, T) = \frac{2 h c^2}{l^5 \left(\exp\!\left(\frac{h c}{l k_{\mathrm{B}} T}\right) - 1\right)}$$
     其中光速 $c = 2.99792458 \times 10^8\,\mathrm{m/s}$，普朗克常数 $h = 6.62606957 \times 10^{-34}\,\mathrm{J\cdot s}$，玻尔兹曼常数 $k_{\mathrm{B}} = 1.3806488 \times 10^{-23}\,\mathrm{J/K}$。
     - *基尔霍夫热辐射定律（非理想灰体/选择性热发射体）*：对于方向-半球反射率为 $\rho_{\mathrm{hd}}(\omega, \lambda)$ 的实际不透明物体，其热发射率 $\varepsilon(\omega, \lambda) = 1 - \rho_{\mathrm{hd}}(\omega, \lambda)$，实际发射光谱为 $\varepsilon(\omega, \lambda) L_{\mathrm{e}}(\lambda, T)$。
  2. **斯忒藩-玻尔兹曼定律（Stefan–Boltzmann Law）**：对全半球与全波长 $[0, \infty)$ 积分得到黑体表面总辐射出射度：
     $$M(T) = \pi \int_0^\infty L_{\mathrm{e}}(l, T)\,\mathrm{d}l = \sigma T^4, \qquad \sigma \approx 5.67037 \times 10^{-8}\,\mathrm{W\cdot m^{-2}\cdot K^{-4}}$$
  3. **维恩位移定律（Wien's Displacement Law）与 `BlackbodySpectrum` 峰值归一化**（见上图 a）：
     对 $L_{\mathrm{e}}(l, T)$ 关于 $l$ 求导令 $\partial L_{\mathrm{e}}/\partial l = 0$，解得辐射峰值波长 $\lambda_{\max}$ 与温度 $T$ 严格成反比：
     $$\lambda_{\max} = \frac{b}{T}, \qquad b = 2.8977721 \times 10^{-3}\,\mathrm{m\cdot K}$$
     `BlackbodySpectrum` 构造函数（`spectrum.h:501-505`）直接利用 $\lambda_{\max}$ 计算峰值倒数作为归一化系数：
     ```cpp
     Float lambdaMax = 2.8977721e-3f / T;
     normalizationFactor = 1 / Blackbody(lambdaMax * 1e9f, T); // 将米转回纳米求峰值
     ```
     由此保证任意温度下 `BlackbodySpectrum(T)` 的全谱最大值恒为 `1.0`（`MaxValue()` 直接返回 `1.f`），设计师调色温时仅平滑改变光谱色彩分布而不破坏场景曝光。
- **边界特判**：`Blackbody(lambda, T)` 首行特判 `if (T <= 0) return 0;`，防止绝对零度或非法负温度导致指数除零与 `NaN`；计算采用 `FastExp` 并在返回前执行 `CHECK(!IsNaN(Le))`。

---

### 2. CIE 标准照明体（Standard Illuminants A / D / F）
- **设计意图（Why）**：自然界与人造光源并非都是理想黑体——地球大气对太阳黑体辐射存在臭氧、水汽与瑞利散射的选择性吸收凹陷；荧光灯与 LED 则在连续荧光粉基底上叠加了极窄的汞蒸气原子发射尖峰。色彩空间白点定义与真实照明仿真需要标准化测光基准。
- **三类标准光谱与 `Spectra::D` 源码细节（How & Where）**：
  1. **`stdillum-A`**：模拟色温约 $2856\,\mathrm{K}$ 的家用白炽钨丝灯（平滑偏红黄）。
  2. **CIE D 系列日光（`Spectra::D(temperature, alloc)`，`spectrum.cpp:2533-2566`）**：
     - **历史辐射常数修正**：CIE 制定 D65 标准时采用的旧辐射常数 $c_2 = hc/k_{\mathrm{B}} = 1.4380 \times 10^{-2}\,\mathrm{m\cdot K}$，现代精确值为 $1.4388 \times 10^{-2}\,\mathrm{m\cdot K}$。因此源码首行执行 `Float cct = temperature * 1.4388f / 1.4380f;`（这就是为何标称 $6500\,\mathrm{K}$ 的 **D65** 实际相关色温为 $6500 \times \frac{1.4388}{1.4380} \approx 6503.6\,\mathrm{K}$）。
     - **低温回退特判**：CIE 日光经验公式仅在 $[4000\,\mathrm{K}, 25000\,\mathrm{K}]$ 有定义；源码特判 `if (cct < 4000)` 时自动退化为采样 `BlackbodySpectrum(cct)`。
     - **三基函数线性重构**：将 `cct` 映射为日光轨迹色度坐标 $(x, y)$（以 $7000\,\mathrm{K}$ 为界分段计算 $1/\mathrm{cct}$ 的三次多项式求 $x$，再由抛物线 $y = -3x^2 + 2.870x - 0.275$ 求 $y$），最后对 107 个实测日光特征向量基底做线性组合 $S(\lambda) = 0.01\times\big(S_0(\lambda) + M_1(x,y) S_1(\lambda) + M_2(x,y) S_2(\lambda)\big)$。
  3. **`stdillum-F1` ~ `F12`**：12 种标准商业荧光灯光谱，具有剧烈窄带发射尖峰，专门用于检验光谱渲染下**同色异谱失效（Metameric Failure）**（在日光下看似同色的两块颜料，在荧光灯尖峰照射下呈现明显色差）。

---

## 4.5 光谱分布表示与蒙特卡洛波长传输（`v3 -> v4` 核心架构跃迁）
源码位置：[util/spectrum.h (L34-L495)](../pbrt-v4/src/pbrt/util/spectrum.h#L34) · [util/sampling.h (L163-L171)](../pbrt-v4/src/pbrt/util/sampling.h#L163) · [util/spectrum.cpp (L64-L159)](../pbrt-v4/src/pbrt/util/spectrum.cpp#L64)

### 1. 为什么 PBRT v4 彻底废弃 RGB 传输、全面转向蒙特卡洛全光谱管线？
- **问题瓶颈（PBRT v3 默认 `RGBSpectrum` 管线的三大物理缺陷）**：
  1. **积分与乘法不可交换导致的多次弹射色偏**：
     设光源发射光谱为 $L_{\mathrm{e}}(\lambda)$，光线经历 $K$ 次表面反射（各表面光谱反射率为 $R_1(\lambda), \dots, R_K(\lambda)$），相机第 $m$ 个通道响应曲线为 $\bar{m}(\lambda)$。物理真值是**先逐波长连乘、最后做一次积分**：
     $$C_m^{\mathrm{true}} = \int_{\lambda_{\min}}^{\lambda_{\max}} \bar{m}(\lambda)\,L_{\mathrm{e}}(\lambda)\prod_{k=1}^K R_k(\lambda)\,\mathrm{d}\lambda$$
     而 RGB 渲染器提前把光源和每块材质各自积分成 3 个分量，在路径追踪中直接计算分量乘积 $C_m^{\mathrm{RGB}} \approx L_{\mathrm{e}, m} \prod_{k=1}^K R_{k, m}$。根据积分不等式，**乘积的积分绝不等于积分的乘积**！弹射次数 $K$ 越大（如洞穴/室内多次间接光、金色金属空腔互反射、有色玻璃体吸收 $\exp(-\sigma_{\mathrm{a}}(\lambda) d)$），RGB 管线的色相漂移与饱和度失真越严重。
  2. **无法表达波长耦合几何光学**：棱镜/钻石色散（折射率 $\eta(\lambda)$ 随波长变化导致折射方向分离）、金属复折射率 $\eta(\lambda) + i k(\lambda)$ 菲涅尔曲线、薄膜干涉均强依赖精确波长 $\lambda$。
  3. **全谱稠密传输的带宽灾难**：若像 PBRT v3 的 `SampledSpectrum` 编译选项那样，让每根光线携带 `[360, 830] nm` 共 471 个 `float`（每个光谱对象高达 `1884 Bytes`），GPU 寄存器与 L1 Cache 会瞬间溢出。

- **PBRT v4 双层解耦光谱架构（Core Design）**：
  将**场景静态光谱资产存储**与**单根光线动态传输负载**彻底分离：
  - **静态资产层（`Spectrum` `TaggedPointer`）**：以任意精度（1 nm 稠密表、非均匀折线、解析黑体或 3 系数多项式）只读常驻内存，精确描述全谱函数 $S(\lambda)$；
  - **动态光线传输层（`SampledWavelengths` + `SampledSpectrum`）**：每根相机光线仅随机抽取 `NSpectrumSamples = 4` 个离散波长 $\boldsymbol{\lambda} = (\lambda_0, \lambda_1, \lambda_2, \lambda_3)$（`16 Bytes`，完美对齐 128-bit SIMD / GPU `float4` 寄存器），沿整条光路只采样并累乘这 4 个波长处的物理量，最终落回胶片时通过蒙特卡洛重要性加权无偏投影回 CIE XYZ！

```mermaid
flowchart LR
    subgraph StaticAssets ["静态场景资产层 Spectrum (TaggedPointer)"]
        direction TB
        S1["ConstantSpectrum / BlackbodySpectrum"]
        S2["DenselySampledSpectrum (1nm O(1) 查表)"]
        S3["PiecewiseLinearSpectrum (二分查找 + Lerp)"]
        S4["RGBAlbedo / Unbounded / Illuminant (3系数 Sigmoid 多项式)"]
    end

    subgraph RayTransport ["动态每光线传输层 (NSpectrumSamples = 4)"]
        direction TB
        U["单随机数 u ∈ [0,1)"] -->|"SampleVisible(u) 分层逆双曲正切"| SWL["SampledWavelengths (λ₀..λ₃, pdf₀..pdf₃)"]
        SWL -->|"s.Sample(swl)"| SS["SampledSpectrum (4 × Float 吞吐量累乘)"]
        SWL -.->|"遇到色散材质: TerminateSecondary()"| HERO["仅保留英雄波长 λ₀, pdf₀ /= 4, pdf₁..₃ = 0"]
    end

    subgraph FilmProjection ["成像传感器色度投影层"]
        SS -->|"ToXYZ(swl): SafeDiv(CIE * L, pdf).Average()"| XYZ["CIE 1931 XYZ"]
        XYZ -->|"cs.ToRGB(xyz)"| RGB["目标 RGBColorSpace 线性像素值"]
    end

    StaticAssets -->|"按 4 个波长点现场求值"| SS
```

- **为什么单条光线默认捆绑 `NSpectrumSamples = 4` 个波长？（原书 `4.6.6` 选型判据：蒙特卡洛效率甜点 + 硬件 128-bit 对齐）**
  源码位置：[util/spectrum.h (L36)](../pbrt-v4/src/pbrt/util/spectrum.h#L36) · [util/soa.h (L51-L98)](../pbrt-v4/src/pbrt/util/soa.h#L51)
  - **概念边界澄清**：`4` 指的是**单条几何光线（1 Ray）一次求交顺带打包计算的波长通道数 $N$**，而非发射 4 条几何光线（像素采样光线数 SPP 可取任意正整数；数学上编译期常量 $N$ 也可改为 $1, 2, 3, 8\dots$，均严格无偏）。
  - **主因（摊销 BVH 求交开销 vs 降噪边际收益递减）**：单条光线耗时 $T(N) = T_{\mathrm{geom}} + N \cdot T_{\mathrm{spec}}$ 中，与波长无关的 BVH 遍历和几何求交 $T_{\mathrm{geom}}$ 占 $70\%\text{–}85\%$ 大头，而像素总方差 $\sigma_{\mathrm{total}}^2 = \sigma_{\mathrm{path}}^2 + \sigma_{\mathrm{spec}}^2(N)$ 由几何路径方差与光谱采样方差叠加而成：
    - 若取 $N = 1$：每次昂贵的 BVH 求交仅算 1 个单色波长，画面充满严重彩色噪点，需多发 $3\sim 4$ 倍几何光线才能抹平，单位时间蒙特卡洛效率 $\epsilon = (\sigma^2 T)^{-1}$ 极低；
    - 从 $N = 1 \to 4$：总耗时仅增加约 $5\%\text{–}15\%$，但 1D 分层采样的 4 个波长已几乎彻底消灭彩色噪点（此时 $\sigma_{\mathrm{spec}}^2(4) \ll \sigma_{\mathrm{path}}^2$，剩余噪点由阴影/间接反弹等几何路径方差主导）；
    - 若取 $N = 8$ 或 $16$：几何路径只采了 1 条，$\sigma_{\mathrm{path}}^2$ 丝毫不减（总噪点几乎不再下降），但寄存器压力、光谱查表开销和色散时丢弃的伴随槽位翻倍，单位时间效率反而倒退。
  - **次因（硬件 SIMD 与 GPU `float4` 向量化对齐，决定为何在甜点区间选 `4` 而非 `3`）**：
    - **CPU 128-bit SIMD**：4 个 32 位 `float` 恰好为 `16 Bytes`，`SampledSpectrum` 的四则运算循环被自动向量化为单条 SSE/NEON 指令，计算 4 通道与计算 3 通道耗时相同且无结构体对齐空洞。
    - **GPU 128-bit 合并访存**：在 `SOA<SampledSpectrum>` 与 `SOA<SampledWavelengths>`（`util/soa.h:51, 133`）中，源码专门通过编译期分支 `if constexpr ((NSpectrumSamples % 4) == 0)` 启用 `Float4`（CUDA 原生 `make_float4` 单条 128-bit 宽读写指令 `Load4`/`Store4`）；若改为非 4 倍数（如 `3`），则会回退到 `else` 标量分支分 3 次发起 32-bit 访存，带宽利用率显著下降。

---

### 2. 静态光谱资产层 `Spectrum` 实现与选型边界
`Spectrum`（`spectrum.h:49-66`）继承自 7 类型 `TaggedPointer`，无虚表开销，核心接口仅三个：`operator()(Float lambda)`（单波长求值）、`Sample(const SampledWavelengths &)`（4 波长批量采样）、`MaxValue()`（全谱上界，供光源重要性采样与体积零散射主控上界 Majorant 使用）。内置常量限定可见光积分域为 `Lambda_min = 360` 至 `Lambda_max = 830`（单位 $\mathrm{nm}$）。

| 具体光谱类 | 底层内存布局 | 单次采样复杂度 | 典型工程调用场景与选型判据 |
| :--- | :--- | :--- | :--- |
| `ConstantSpectrum` | 单个 `Float c` | $O(1)$ | 波长无关标量（灰阶吸收系数、均匀消光介质） |
| `DenselySampledSpectrum` | `[lambda_min, lambda_max]` 整数步长 `1 nm` 数组（默认 471 个 `Float`） | $O(1)$ 零分支偏移 | 高频频繁查询的全局基准光谱（CIE `X/Y/Z`、色彩空间白点照明体 `cs.illuminant`、日光 `Spectra::D`），用 ~1.88 KB 换取极致查表速度 |
| `PiecewiseLinearSpectrum` | 两个等长升序 `vector<Float>`: `lambdas` 与 `values` | $O(\log M)$ 二分查找 + 线性插值 | 外部实测 `.spd` 文件、采样间距不均匀或带极窄原子发射尖峰的光谱（如荧光灯 `F1-F12`、实测金属复折射率 `Au_eta/k`、光学玻璃色散表 `glass-BK7`） |
| `BlackbodySpectrum` | `Float T` + `normalizationFactor` | $O(1)$ 解析 `FastExp` | 按色温参数化定义的物理热辐射光源 |
| `RGBAlbedo / Unbounded / Illuminant` | 3 个多项式系数 `(c0, c1, c2)` (+ `scale` / `illuminant*`) | $O(1)$ 3 次 FMA + 开方 | 海量 RGB 贴图纹素与材质参数运行时现场提升为连续光滑光谱（详见 4.6 节） |

- **源码关键边界特判**：
  1. **`DenselySampledSpectrum` 四舍五入最近邻索引与越界清零**（`spectrum.h:387-397`）：
     `int offset = std::lround(lambda[i]) - lambda_min;`——因为步长恰好是 $1\,\mathrm{nm}$，直接四舍五入转整数做数组下标，省去了浮点区间定位与线性插值；若 `offset < 0 || offset >= values.size()` 严格返回 `0`。此外特化了 `std::hash`（对 `values` 内存块做 `HashBuffer`），支持场景加载时相同光谱实例去重。
  2. **`PiecewiseLinearSpectrum` 区间外延展与边界截断**（`spectrum.cpp:64-74, 129-159`）：
     - `operator()(lambda)`：若 `lambdas.empty() || lambda < lambdas.front() || lambda > lambdas.back()` 直接返回 `0`；否则调用二分查找 `FindInterval(lambdas.size(), [&](int i) { return lambdas[i] <= lambda; })` 定位左端点后做 `Lerp`。
     - `FromInterleaved(samples, normalize, alloc)`：许多实测材质光谱仅测到 `[380, 780] nm`，若在 `[360, 380)` 直接掉成 `0` 会引发紫光/红光端伪影。因此 `FromInterleaved` 检查若首波长 `> 360`，自动在 `359 nm` 插入首值实现常数平坦外延；若末波长 `< 830`，自动在 `831 nm` 插入末值外延。当 `normalize == true` 时，执行 `spec->Scale(CIE_Y_integral / InnerProduct(spec, &Spectra::Y()))` 将其归一化为单位亮度（$Y = 1$）。

---

### 3. 动态波长采样 `SampledWavelengths`：可见光分层重要性采样与英雄波长（Hero Wavelength）

#### (1) 均匀分层采样 `SampleUniform` vs 可见光重要性采样 `SampleVisible`（见前图 b）
- **设计意图（Why）**：
  - 若 4 个波长独立随机抽取，可能全部扎堆在红光区而漏掉蓝绿光；采用 **1D 周期分层采样（Stratified Sampling）**，仅消耗 **1 个**随机数 $u \in [0, 1)$ 即可生成等间距覆盖全谱的 4 个耦合样本 $u_i = (u + i / 4) \bmod 1$（$i = 0,1,2,3$），方差显著低于独立采样。
  - 更进一步：人眼 CIE 色匹配函数 $\bar{x}(\lambda), \bar{y}(\lambda), \bar{z}(\lambda)$ 在可见光两端（$[360, 400]\,\mathrm{nm}$ 近紫外与 $[720, 830]\,\mathrm{nm}$ 近红外）趋近于 $0$。若使用均匀采样 `SampleUniform`（$p(\lambda) = \frac{1}{830 - 360} = \frac{1}{470}$），超过 $35\%$ 的光线波长样本落在人眼几乎看不见的边缘废区，导致最终合成 RGB 像素出现严重的**彩色噪点（Chromatic Noise）**。
- **核心机制与无跳步反演推导（How）**（`sampling.h:163-171`, `spectrum.h:331-343`）：
  PBRT v4 采用以 $538\,\mathrm{nm}$ 为中心的**双曲正割平方分布**拟合人眼三刺激响应包络曲线，既高度集中于人眼敏感的 $430\text{–}650\,\mathrm{nm}$ 核心波段，又在 $[360, 830]\,\mathrm{nm}$ 全区间保持严格 $p_{\mathrm{vis}}(\lambda) > 0$（支撑集全覆盖，保证无偏性）：
  1. **PDF 定义与归一化常数推导**：
     设未归一化密度为 $\tilde{p}(\lambda) = \frac{1}{\cosh^2(a(\lambda - \lambda_c))} = \operatorname{sech}^2(a(\lambda - \lambda_c))$，其中中心波长 $\lambda_c = 538\,\mathrm{nm}$，展宽系数 $a = 0.0072\,\mathrm{nm}^{-1}$（其倒数 $1/a = 138.888889\,\mathrm{nm}$）。
     利用基本微积分公式 $\frac{\mathrm{d}}{\mathrm{d}\lambda}\tanh(a(\lambda - \lambda_c)) = a\operatorname{sech}^2(a(\lambda - \lambda_c))$，在 $[360, 830]$ 上积分为：
     $$Z = \int_{360}^{830} \operatorname{sech}^2\big(0.0072(\lambda - 538)\big)\,\mathrm{d}\lambda = \frac{1}{0.0072}\Big[\tanh\big(0.0072(830 - 538)\big) - \tanh\big(0.0072(360 - 538)\big)\Big]$$
     代入数值：$0.0072 \times 292 = 2.1024 \implies \tanh(2.1024) \approx 0.97059135$；$0.0072 \times (-178) = -1.2816 \implies \tanh(-1.2816) \approx -0.85691062$。括号差值为 $0.97059135 - (-0.85691062) = 1.82750197$，故归一化常数 $c = 1/Z = \frac{0.0072}{1.82750197} \approx 0.0039398042\,\mathrm{nm}^{-1}$，完全对齐 `VisibleWavelengthsPDF` 源码：
     $$p_{\mathrm{vis}}(\lambda) = \frac{0.0039398042}{\cosh^2\big(0.0072(\lambda - 538)\big)}, \qquad \lambda \in [360, 830]$$
  2. **解析逆变换采样公式推导**：
     累积分布函数 $F(\lambda)$ 为：
     $$F(\lambda) = \int_{360}^{\lambda} p_{\mathrm{vis}}(t)\,\mathrm{d}t = \frac{\tanh\big(0.0072(\lambda - 538)\big) - (-0.85691062)}{1.82750197}$$
     令 $F(\lambda) = 1 - u$（与令 $F(\lambda) = u$ 同分布，用 $1 - u$ 可将双曲正切内的正负号化为源码的无前导负号形式）：
     $$\tanh\big(0.0072(\lambda - 538)\big) = 1.82750197(1 - u) - 0.85691062 = 0.97059135 - 1.82750197\,u$$
     若直接令 $F(\lambda) = u$ 并利用奇函数性质 $-\operatorname{atanh}(-x) = \operatorname{atanh}(x)$：
     $$\tanh\big(0.0072(\lambda - 538)\big) = 1.82750197\,u - 0.85691062 = -\big(0.85691062 - 1.82750197\,u\big)$$
     两边取反双曲正切 $\operatorname{atanh}$，移项即得 `SampleVisibleWavelengths(u)` 的精确源码常数（无需任何查表或迭代）：
     $$\lambda(u) = 538 - 138.888889\,\operatorname{atanh}\!\big(0.85691062 - 1.82750197\,u\big)$$
     *单调性核验*：当 $u = 0 \to 1$ 时，括号内参数从 $+0.85691062$ 单调递减至 $-0.97059135$，前方的负号使其反双曲正切单调递增，输出 $\lambda$ 严格从 $360\,\mathrm{nm}$ 单调递增至 $830\,\mathrm{nm}$，完美保持 4 个分层样本的空间间隔！
- **选型判据（When & Where）**：
  - 常规人眼视觉成像（`RGBFilm` 使用 CIE XYZ / 标准相机传感器响应） $\to$ 一律调用 **`SampleVisible(u)`**；
  - 光谱辐射计仿真或需要跨越近紫外/近红外自定义波段 `[lambda_min, lambda_max]` 的科学传感器测量 $\to$ 调用 **`SampleUniform(u, lambda_min, lambda_max)`**。

#### (2) 英雄波长（Hero Wavelength, $\lambda_0$）与色散终止机制 `TerminateSecondary()`：为何零色偏？
源码位置：[util/spectrum.h (L313-L328)](../pbrt-v4/src/pbrt/util/spectrum.h#L313) · [materials.h (L185-L188)](../pbrt-v4/src/pbrt/materials.h#L185)

![英雄波长圆周循环分层、色散权重补偿与零色偏收敛验证](assets/ch04_hero_wavelength_unbiased.png)

- **设计意图（Why）**：
  4 个波长共享同一条几何光线路径的前提是**散射方向分布与波长无关**。一旦光线击中**色散电介质**（如棱镜或钻石，`!eta.Is<ConstantSpectrum>()`，折射率 $\eta(\lambda)$ 随波长变化，由斯涅尔定律 $\eta_1\sin\theta_1 = \eta_2(\lambda)\sin\theta_2(\lambda)$ 知 4 个波长的折射光线会分裂成 4 个不同的空间方向）！若在每次色散界面真的分裂出 4 条子光线，经历 $D$ 次内部反射/折射的钻石会产生 $4^D$ 指数级光线爆炸，并彻底破坏 GPU Wavefront 线程束一致性。
- **核心机制与“为何不偏色”的三重防线（How）**：
  Wilkie et al. (2014) **Hero Wavelength Spectral Sampling** 指定第 0 号槽位的波长 **$\lambda_0$ 为“英雄波长”**，整条光线的几何折射方向决策**永远只由 $\lambda_0$ 决定**（`Float sampledEta = eta(lambda[0]);`）。当检测到色散材质时，立即调用 `lambda.TerminateSecondary()` 终止后 3 个伴随波长 $\lambda_1, \lambda_2, \lambda_3$：
  ```cpp
  void TerminateSecondary() {
      if (SecondaryTerminated())
          return;
      for (int i = 1; i < NSpectrumSamples; ++i)
          pdf[i] = 0;
      pdf[0] /= NSpectrumSamples;
  }
  ```
  直觉上最容易产生三个疑问：**① 砍掉 $\lambda_1, \lambda_2, \lambda_3$ 只留 $\lambda_0$，会不会只剩蓝紫光而丢掉红绿光？② 丢掉 $3/4$ 的波长通道，总能量会不会变暗为原来的 $1/4$？③ 未触发色散时，后 3 个波长硬跟着 $\lambda_0$ 的路径走会不会偏色？** 以下逐一拆解：

  1. **防线一：圆周循环分层 $u_i = (u + i/4) \bmod 1$ 保证 $\lambda_0$ 遍历全谱（消除色相偏差，见上图 a）**：
     - **反例警示**：若采用固定格分层（令 0 号样本固定抽第一格 $u_0 \in [0, 0.25)$，对应 $360\text{–}490\,\mathrm{nm}$），则 $\lambda_0$ 永远被困在蓝紫光区——此时一旦杀掉 $\lambda_1..\lambda_3$，所有色散玻璃都会彻底变成纯蓝色（上图 c 蓝色点线反例 2）！
     - **PBRT v4 机制**：输入的单一随机数 $u$ 取遍**完整区间 $[0, 1)$**，4 个槽位通过模 1 加法在首尾相接的圆环上等距旋转（Cranley–Patterson Rotation）：
       - 光线 1（$u = 0.12$）：$\lambda_0 = 433\,\mathrm{nm}$（**蓝光当英雄**），按大折射角追踪蓝光路径；
       - 光线 2（$u = 0.52$）：$\lambda_0 = 551\,\mathrm{nm}$（**绿光当英雄**，$\lambda_2, \lambda_3$ 自动模 1 绕回紫/青光区），按中折射角追踪绿光路径；
       - 光线 3（$u = 0.86$）：$\lambda_0 = 663\,\mathrm{nm}$（**红光当英雄**，$\lambda_1, \lambda_2, \lambda_3$ 绕回蓝/绿/黄光区），按小折射角追踪红光路径。
     - **双重收益**：对**单根非色散光线**，4 个波长依然严格落入 4 个等概率四分位区间（1 蓝、1 绿、1 黄、1 红），保持分层降噪；对**跨多根光线的 0 号槽位**，由于 $u \sim \mathcal{U}[0, 1)$，$\lambda_0$ 的边缘概率密度严格等于完整的 $p_{\mathrm{vis}}(\lambda)$，红橙黄绿青蓝紫每个波段当选“英雄”的概率与全谱重要性分布分毫不差。

  2. **防线二：`pdf[0] /= 4` 俄罗斯轮盘赌权重补偿（消除亮度衰减偏差，见上图 b）**：
     考察胶片端 `SampledSpectrum::ToXYZ`（`spectrum.cpp:213-215`）写死的 4 槽位算术平均估计量（记被积函数为 $g(\lambda) = \bar{m}(\lambda) L(\lambda)$，$N = 4$）：
     - **未终止时**：4 个槽位均是对全谱积分 $I = \int_{360}^{830} g(\lambda)\,\mathrm{d}\lambda$ 的无偏估计，`.Average()` 求和再除以 $4$：
       $$\hat{I}_{\mathrm{full}} = \frac{1}{4}\sum_{i=0}^{3} \frac{g(\lambda_i)}{p(\lambda_i)} \implies \mathbb{E}[\hat{I}_{\mathrm{full}}] = \frac{1}{4}\cdot 4 I = I$$
     - **触发 `TerminateSecondary()` 后**：槽位 $1, 2, 3$ 的 `pdf[i] = 0`，`SafeDiv(a, 0)` 返回 `0`；若不修改 `pdf[0]`，`.Average()` 除以 `4` 会导致色散物体亮度暴跌至物理真值的 $\frac{1}{4}$（上图 c 紫色点划线反例 1）。将 0 号概率密度更新为 $p'(\lambda_0) = p(\lambda_0) / 4$，相当于给以 $1/4$ 份额存活下来的 $\lambda_0$ 乘上 **$4$ 倍存活补偿权重**，恰好抵消 `.Average()` 的 $\frac{1}{4}$：
       $$\hat{I}_{\mathrm{term}} = \frac{1}{4}\left(\frac{g(\lambda_0)}{p(\lambda_0) / 4} + 0 + 0 + 0\right) = \frac{g(\lambda_0)}{p(\lambda_0)} \implies \mathbb{E}[\hat{I}_{\mathrm{term}}] = \int_{360}^{830} \frac{g(\lambda_0)}{p(\lambda_0)} p(\lambda_0)\,\mathrm{d}\lambda_0 = I$$
     - **方差（彩色噪点）$\neq$ 色偏（Bias）（见上图 c）**：单根色散光线退化为只采样 1 个单色波长，因此在 1~16 SPP 低采样数下像素会出现红绿蓝颗粒闪烁（**高方差 Variance**）；但随着同一像素累积多根光线（SPP 增加），估计均值严格贴合理论真值虚线收敛，**数学期望色偏恒等于 $0$**。
     - **幂等性边界防护**：首行 `if (SecondaryTerminated()) return;` 确保光线在钻石内部连续经历多次色散反射/折射时，只会在**第一次**色散界面将 `pdf[0]` 除以 `4`，绝不重复放大能量。

  3. **防线三：非色散有色材质 vs 色散材质 vs 有色体积介质的路径共享边界（When & Where）**：
     - **非色散有色表面（如漫反射贴图、黄金导体 `ConductorBxDF`、常数折射率有色玻璃）**：**不需要也不调用 `TerminateSecondary()`**！因为微表面半程法线分布 $D(\omega_{\mathrm{m}})$ 或余弦半球采样仅取决于几何粗糙度与法线，**方向采样 PDF $p(\omega_{\mathrm{i}})$ 与波长完全无关**——4 个波长走同一方向具有完全相同的几何路径 PDF，而黄金“红黄反射高、蓝光反射低”的光谱差异全部由 4 通道吞吐量向量 `SampledSpectrum beta` 逐分量各自相乘承载，零近似、零色偏。
     - **色散电介质界面（`DielectricMaterial` / `ThinDielectricMaterial`，`materials.h:186, 231`）**：不仅折射角 $\theta_t(\eta(\lambda))$ 随波长分叉，连菲涅尔反射/透射分支选择概率 $F(\eta(\lambda))$ 也依赖波长。因此只要 `!eta.Is<ConstantSpectrum>()`，立即调用 `TerminateSecondary()` 退化为单英雄波长追踪，彻底规避跨波长路径 PDF 不一致。
     - **有色非均匀体积散射（第 14.2 章 `VolPathIntegrator`）**：自由程距离采样 PDF 依赖波长相关的消光系数 $\sigma_{\mathrm{t}}(\lambda_0)$，但空间射线仍是同一直线无需分裂。届时 PBRT v4 不杀死伴随波长，而是采用**单路径四波长平衡启发式 MIS**（用 4 个波长路径概率的算术平均 $\frac{1}{4}\sum_{j=0}^3 p_j(\text{path})$ 作为分母），在保留全部 4 个波长降噪优势的同时严格维持零色偏。

---

## 4.6 色彩科学、线性色彩空间与 RGB 光谱提升（Color Science & Spectral Uplifting）
源码位置：[util/color.h](../pbrt-v4/src/pbrt/util/color.h) · [util/color.cpp](../pbrt-v4/src/pbrt/util/color.cpp) · [util/colorspace.h](../pbrt-v4/src/pbrt/util/colorspace.h) · [util/colorspace.cpp](../pbrt-v4/src/pbrt/util/colorspace.cpp) · [util/spectrum.cpp (L205-L248)](../pbrt-v4/src/pbrt/util/spectrum.cpp#L205)

![RGBSigmoidPolynomial 光谱提升与 CIE 1931 色域对比](assets/ch04_rgb_spectral_uplifting.png)

### 1. 三刺激值理论、同色异谱与 CIE 1931 XYZ / xyY 投影
- **设计意图（Why）**：物理光谱 $L(\lambda)$ 是无穷维连续函数空间中的元素，而人类视网膜仅含长波（L）、中波（M）、短波（S）三种视锥细胞，所有显示设备也仅存储 3 通道像素。渲染器在光传输结束写入图像前，必须将无穷维光谱无偏线性投影至设备无关的三维感知基准空间——**CIE 1931 XYZ**。
  - **同色异谱（Metamerism）的本质**：无穷维光谱空间线性投影到三维向量空间 $\mathbb{R}^3$ 存在巨大的零空间（Null Space）——无数条截然不同的物理光谱 $L_1(\lambda) \neq L_2(\lambda)$ 会积分出完全相同的 $(X, Y, Z)$ 三刺激值，在人眼看来颜色完全一致。这既是三原色显示器能够重现自然界色彩的生理基础，也是“将三维 RGB 逆向还原为无穷维光谱”成为欠定病态逆问题的根源。
- **核心机制（How）**：
  1. **连续光谱与四波长蒙特卡洛 XYZ 投影**：
     CIE 定义三条处处非负的标准观察者色匹配函数 $\bar{x}(\lambda), \bar{y}(\lambda), \bar{z}(\lambda)$（其中 $\bar{y}(\lambda) \equiv V(\lambda)$ 同时编码亮度），并以常数 `CIE_Y_integral` $= \int_{360}^{830} \bar{y}(\lambda)\,\mathrm{d}\lambda \approx 106.856895$ 做归一化（使得反射率恒为 $1$ 的理想漫反射白板在单位等能光谱照射下恰好满足 $Y = 1$）：
     $$X = \frac{1}{\int \bar{y}(\lambda)\,\mathrm{d}\lambda}\int_{360}^{830} L(\lambda)\bar{x}(\lambda)\,\mathrm{d}\lambda, \quad Y = \frac{1}{\int \bar{y}(\lambda)\,\mathrm{d}\lambda}\int_{360}^{830} L(\lambda)\bar{y}(\lambda)\,\mathrm{d}\lambda, \quad Z = \frac{1}{\int \bar{y}(\lambda)\,\mathrm{d}\lambda}\int_{360}^{830} L(\lambda)\bar{z}(\lambda)\,\mathrm{d}\lambda$$
     对于携带 4 个随机波长的 `SampledSpectrum`，`ToXYZ`（`spectrum.cpp:205-216`）用蒙特卡洛估计量直接替代定积分：
     $$\hat{X} = \frac{1}{106.856895} \cdot \frac{1}{4}\sum_{i=0}^{3} \operatorname{SafeDiv}\!\big(\bar{x}(\lambda_i) L(\lambda_i),\ p(\lambda_i)\big)$$
  2. **色度坐标投影 `(x, y, Y)`**（`XYZ::xy()` 与 `XYZ::FromxyY()`，`color.h:186-194`）：
     为剥离总亮度 $Y$、单独在二维平面上可视化色相与饱和度（见上图 b 马蹄形光谱轨迹），做透视归一化投影：
     $$x = \frac{X}{X + Y + Z}, \qquad y = \frac{Y}{X + Y + Z}, \qquad z = 1 - x - y = \frac{Z}{X + Y + Z}$$
     逆变换给定色度 $(x, y)$ 与目标亮度 $Y$（默认 $Y = 1$）：
     $$X = \frac{x\,Y}{y}, \qquad Y = Y, \qquad Z = \frac{(1 - x - y)\,Y}{y}$$
     *边界特判*：`FromxyY` 首行检查 `if (xy.y == 0) return XYZ(0, 0, 0);`，防止纯黑退化色度引发除零 `NaN`。

---

### 2. `RGBColorSpace` 转换矩阵严格推导、四大色域选型与色适应白平衡
- **设计意图（Why）**：单纯一组浮点数 `RGB(0.8, 0.2, 0.1)` 没有绝对物理色彩意义——同一组数值在窄色域 `sRGB` 与超广色域 `Rec.2020` / `ACES2065-1` 下对应的物理光谱与视觉饱和度截然不同。渲染器必须根据任一线性 RGB 色彩空间的**三原色色度坐标**与**参考白点照明体**，自动推导出精确的 $3\times 3$ `XYZFromRGB` 与 `RGBFromXYZ` 双向转换矩阵。
- **核心机制：`XYZFromRGB` 矩阵线性代数无跳步推导（How）**（`colorspace.cpp:22-35`）：
  已知三原色色度坐标 $\mathbf{r} = (x_r, y_r), \mathbf{g} = (x_g, y_g), \mathbf{b} = (x_b, y_b)$ 以及参考白点光谱 $I_W(\lambda)$：
  1. 先计算白点光谱的归一化三刺激向量 $\mathbf{W} = \operatorname{SpectrumToXYZ}(I_W) = (X_W, Y_W, Z_W)^T$（其色度即为 $\mathbf{w} = \mathbf{W}.\mathrm{xy}()$）。
  2. 对红、绿、蓝三原色分别固定单位亮度 $Y = 1$ 调用 `FromxyY`，得到未确定绝对比例尺的三原色方向基向量：
     $$\tilde{\mathbf{R}} = \begin{pmatrix} x_r / y_r \\ 1 \\ (1 - x_r - y_r)/y_r \end{pmatrix}, \quad \tilde{\mathbf{G}} = \begin{pmatrix} x_g / y_g \\ 1 \\ (1 - x_g - y_g)/y_g \end{pmatrix}, \quad \tilde{\mathbf{B}} = \begin{pmatrix} x_b / y_b \\ 1 \\ (1 - x_b - y_b)/y_b \end{pmatrix}$$
     拼成 $3\times 3$ 基列矩阵 $M_{\mathrm{prim}} = [\tilde{\mathbf{R}}\ \ \tilde{\mathbf{G}}\ \ \tilde{\mathbf{B}}]$。
  3. 设三原色真实的亮度缩放系数分别为 $C_r, C_g, C_b$，则线性组合矩阵为：
     $$M_{\mathrm{XYZ\leftarrow RGB}} = M_{\mathrm{prim}} \begin{pmatrix} C_r & 0 & 0 \\ 0 & C_g & 0 \\ 0 & 0 & C_b \end{pmatrix}$$
  4. **施加白点对齐约束**：当输入纯白 $\mathrm{RGB} = (1, 1, 1)^T$ 时，输出的 XYZ 必须严格等于白点 $\mathbf{W}$：
     $$M_{\mathrm{XYZ\leftarrow RGB}} \begin{pmatrix} 1 \\ 1 \\ 1 \end{pmatrix} = M_{\mathrm{prim}} \begin{pmatrix} C_r \\ C_g \\ C_b \end{pmatrix} = \mathbf{W} \implies \begin{pmatrix} C_r \\ C_g \\ C_b \end{pmatrix} = M_{\mathrm{prim}}^{-1}\mathbf{W}$$
  5. 解出 $(C_r, C_g, C_b)^T$ 后右乘对角阵即得 `XYZFromRGB`，再对其求逆即得 `RGBFromXYZ = InvertOrExit(XYZFromRGB)`。矩阵 `XYZFromRGB` 的**第二行** `(XYZFromRGB[1][0], XYZFromRGB[1][1], XYZFromRGB[1][2])` 即为该色彩空间的亮度权重向量 `LuminanceVector()`（例如 sRGB 下即熟知的 `(0.2126, 0.7152, 0.0722)`）。

- **PBRT v4 内置四大线性色彩空间与选型边界（When & Where，见上图 b）**：
  1. **`sRGB`**（白点 D65，Rec.709 原色）：最窄色域（仅覆盖约 $35.9\%$ 人眼可见色度），Web 与传统 SDR 显示器及绝大多数 8-bit PNG/JPG 贴图的默认输入输出空间。*局限*：高饱和霓虹光或激光投影到 sRGB 时会出现负分量（Out-of-Gamut），截断后丢失饱和度。
  2. **`DCI-P3`**（白点 D65）：数字影院与现代广色域显示器（Apple Display P3 / 手机 OLED）标准，绿原色与红原色显著外扩。
  3. **`Rec2020`**（白点 D65）：UHDTV / HDR 广电标准，三原色全部落在单色激光光谱轨迹边界上，是物理真实三原色能达到的极限广色域，但在做光谱提升时靠近边界的极高饱和色对应极窄带光谱。
  4. **`ACES2065-1`**（白点 ACES D60，**AP0 虚拟原色**）：电影工业学院色彩编码归档交换标准。注意其蓝原色 $y_b = -0.077 < 0$、绿原色 $(0, 1)$ 均位于马蹄形物理光谱轨迹**外部**（物理上不存在对应光源的虚拟数学原色），从而用一个大三角形**100% 包围了整个人眼可见光谱色度马蹄铁**，确保任何极端单色激光转换进 `ACES2065-1` 都绝不会产生负的 RGB 分量！

- **跨白点色适应（Bradford LMS 白平衡）与源码行为核查**：
  - 当源与目标白点不同（如从 D60 图像转到 D65 显示器）时，人眼视觉系统会对环境白光发生生理色适应。`WhiteBalance(srcWhite, targetWhite)`（`color.h:548-565`）通过 **Bradford 变换矩阵 `LMSFromXYZ`** 先将 XYZ 变换到更贴近人眼视锥细胞响应的锐化 LMS 空间，在 LMS 空间按目标白点与源白点的通道比值做对角缩放（Von Kries 对角适应法则），再乘 `XYZFromLMS` 变回 XYZ：
    $$M_{\mathrm{WB}} = M_{\mathrm{XYZ\leftarrow LMS}}\,\operatorname{Diag}\!\left(\frac{L_{\mathrm{dst}}}{L_{\mathrm{src}}},\ \frac{M_{\mathrm{dst}}}{M_{\mathrm{src}}},\ \frac{S_{\mathrm{dst}}}{S_{\mathrm{src}}}\right) M_{\mathrm{LMS\leftarrow XYZ}}$$
  - **源码精确行为提示**：`ConvertRGBColorSpace(from, to)`（`colorspace.cpp:37-41`）仅计算绝对色度矩阵乘积 `to.RGBFromXYZ * from.XYZFromRGB`，**并未自动乘入 `WhiteBalance` 矩阵**；白平衡矩阵在 `PixelSensor`（第 5/8 章相机传感器）中当指定了传感器参考白温时才显式乘入。

- **非线性光电编码（OETF / EOTF `ColorEncoding`）**（`color.h:407-543`）：
  - **意图**：人眼对暗部亮度变化的敏感度远高于亮部（近似幂律感知）。若在 8-bit（`0~255`）整数图像中直接均匀量化线性辐射亮度，暗部会出现严重的色带断层（Banding），而亮部浪费大量编码位。
  - **机制与优化细节**：`sRGB` 标准采用分段编码——极暗部 $v \le 0.0031308$ 用线性斜率 $12.92\,v$ 避免幂函数在 $0$ 处导数无穷大放大暗噪声，其余区间为 $1.055\,v^{1/2.4} - 0.055$。在 PBRT v4 源码中，为彻底消除昂贵的 `std::pow` 超越函数调用：
    - 8-bit 解码 `SRGB8ToLinear(uint8_t)` 直接查 256 项常量表 `SRGBToLinearLUT[256]`（$O(1)$ 零计算）；
    - 浮点编码 `LinearToSRGB(Float)` 采用关于 $\sqrt{v}$ 的 5 阶有理极小极大（Minimax）多项式逼近 `p(sqrt(v)) / q(sqrt(v)) * v`；
    - 量化输出 `LinearToSRGB8(value, dither)` 支持在 `round` 前叠加抖动噪声 `dither`，消除渐变天空的 8-bit 量化条带。

---

### 3. Jakob & Hanika (2019) `RGBSigmoidPolynomial` 光谱提升与三类 RGB 光谱严格选型

#### (1) 为什么需要平滑有界多项式光谱提升？（见前图 a）
- **问题瓶颈（Why）**：
  全光谱渲染器面临的最大工程现实矛盾是：**内部传输要求连续物理光谱 $S(\lambda)$，但 99% 的工业纹理贴图与美术材质资产都是三维 RGB**。将一个 3 维向量 $(R, G, B)$ 提升为连续函数 $f(\lambda)$（要求 $f(\lambda)$ 在参考白点照明下积分回完全相同的 $(R, G, B)$，即寻找一个同色异谱体）有无穷多解：
  - 若像早期光谱渲染器那样用“红绿蓝三段方波阶梯基函数线性相加”，不仅光谱含有非物理垂直跳变（多次弹射或色散下出现明显色块断层），而且对于高饱和色彩，组合系数会超出 $[0, 1]$，**直接违反表面反射率能量守恒 $0 \le f(\lambda) \le 1$**（前图 a 红色虚线所示尖刺同色异谱体：虽然在 D65 单次照射下与光滑曲线呈现完全相同的 sRGB 颜色，但峰值突破 `1.3` 违反能量守恒，且在暖钨丝灯或二次弹射下颜色发生严重偏移）。
  - 自然界真实颜料与物体的光谱反射率绝大多数是**光滑且严格有界于 $[0, 1]$** 的低频曲线。

#### (2) 核心机制：二次多项式 + 代数 Sigmoid 映射与三维查找表（How）
源码位置：[util/color.h (L332-L400)](../pbrt-v4/src/pbrt/util/color.h#L332) · [util/color.cpp (L31-L68)](../pbrt-v4/src/pbrt/util/color.cpp#L31)

1. **三自由度精确匹配**：由于约束条件恰好有 3 个（匹配目标 $R, G, B$ 三通道积分），Jakob & Hanika (2019) 用 **3 个实系数 $(c_0, c_1, c_2)$ 的二次多项式**嵌套进严格有界于 $(0, 1)$ 的**代数 Sigmoid 函数 $s(x)$**：
   $$f(\lambda) = s(c_0\lambda^2 + c_1\lambda + c_2), \qquad s(x) = \frac{1}{2} + \frac{x}{2\sqrt{1 + x^2}} \in (0, 1)$$
   - *几何直观*：二次抛物线 $P(\lambda) = c_0\lambda^2 + c_1\lambda + c_2$ 在可见光域内至多有一个波峰（低通/带通，如绿色树叶）或一个波谷（带阻，如品红颜料）或单调升降（红/蓝颜料），天然排除了非物理高频振荡；外层代数 Sigmoid $s(x)$ 无需调用慢速 `exp`，仅需一次平方与一次 `sqrt` 即可把 $(-\infty, +\infty)$ 光滑压缩进 $(0, 1)$，**从数学结构上 100% 保证了能量守恒 $0 \le f(\lambda) \le 1$**！
   - **解析求全局最大值 `MaxValue()`**（`color.h:346-352`）：由于 $s(x)$ 严格单调递增，$f(\lambda)$ 在 $[360, 830]$ 上的最大值只可能出现在区间两端点 $360, 830$ 或二次抛物线顶点 $\lambda^* = -\frac{c_1}{2c_0}$ 处（当 $\lambda^* \in [360, 830]$ 时），仅需最多 3 次函数求值即可得到精确解析上界。
2. **预计算三维查找表 `RGBToSpectrumTable`（$3 \times 64^3 \times 3$）与运行时三线性插值**：
   在渲染期现场跑高斯-牛顿非线性优化求解 $(c_0, c_1, c_2)$ 太慢，PBRT 为四大内置色彩空间各离线预计算了一张分辨率 `res = 64` 的系数表（每张表 $3 \times 64^3 \times 3 \times 4\,\mathrm{Bytes} \approx 9.0\,\mathrm{MB}$）：
   - **按主导通道分块与局部坐标重映射**（`color.cpp:41-50`）：先找出 `rgb` 中最大分量下标 `maxc` $\in \{0, 1, 2\}$，令最大分量值 $z = \mathrm{rgb}[\mathrm{maxc}] \in (0, 1]$，其余两个次要分量按 $z$ 归一化映射至 $[0, 63]$：$x = \mathrm{rgb}[(\mathrm{maxc}+1)\bmod 3] \cdot \frac{63}{z}$，$y = \mathrm{rgb}[(\mathrm{maxc}+2)\bmod 3] \cdot \frac{63}{z}$。由于当 $z \to 0$ 或 $z \to 1$ 时 Sigmoid 系数变化剧烈，$z$ 轴采用非均匀网格节点 `zNodes[64]`（通过二分查找 `FindInterval` 定位区间），最后对 8 个网格顶点的系数做标准三线性插值。
   - **中性灰阶解析捷径与 `±Inf` 边界防护**（`color.cpp:36-38`, `color.h:357-361`）：
     当 `rgb[0] == rgb[1] == rgb[2] == v`（纯灰/纯黑/纯白）时，平坦常数光谱 $f(\lambda) \equiv v$ 在白点照明下天然还原出精确的 $(v, v, v)$！解代数方程 $s(c_2) = \frac{1}{2} + \frac{c_2}{2\sqrt{1 + c_2^2}} = v$ 得显式闭式解：
     $$c_0 = 0, \qquad c_1 = 0, \qquad c_2 = \frac{v - 0.5}{\sqrt{v(1 - v)}}$$
     源码直接跳过 3D 查表返回该解析系数！
     *极端边界精妙闭环*：当输入纯黑 $v = 0$ 或纯白 $v = 1$ 时，分母 $\sqrt{v(1-v)} = +0.0$，浮点除法产出 $c_2 = -\infty$ 或 $+\infty$；霍纳求值 `FMA(lambda, FMA(lambda, 0, 0), ±Inf)` 保持 `±Inf` 不产生 `NaN`，紧接着 `s(x)` 首行 `if (IsInf(x)) return x > 0 ? 1 : 0;` 精准拦截无穷大并返回严格的 `0` 或 `1`（若无此 `IsInf` 特判，`±Inf / sqrt(1 + Inf)` 将产生 `Inf / Inf = NaN` 污染整张画面）！

#### (3) 三大 RGB 提升光谱类的物理语义与严格选型判据（When & Where）
源码位置：[util/spectrum.h (L531-L628)](../pbrt-v4/src/pbrt/util/spectrum.h#L531) · [util/spectrum.cpp (L230-L248)](../pbrt-v4/src/pbrt/util/spectrum.cpp#L230)

同样输入一个 `RGB` 值，在物理场景中可能代表**表面反射率**、**无界物理系数**或**自发光光源**。PBRT v4 强制通过三个独立类型加以区分（解析场景参数时由 `SpectrumType::Albedo / Unbounded / Illuminant` 静态路由）：

1. **`RGBAlbedoSpectrum`（有界表面反照率，$\mathrm{rgb} \in [0, 1]^3$）**：
   - **适用场景**：漫反射反照率 `Kd`、微表面镜面反射率、次表面散射单次反照率等受能量守恒约束的反射比例。
   - **实现机制**：调试断言所有分量属于 $[0, 1]$，直接查表求值 $f(\lambda) = s(c_0\lambda^2 + c_1\lambda + c_2) \in [0, 1]$。
2. **`RGBUnboundedSpectrum`（无上界非发光光谱，$\mathrm{rgb} \in [0, \infty)^3$）**：
   - **适用场景**：金属导体折射率 $\eta$ 与消光系数 $k$（可远大于 `1`）、参与介质体积消光/散射系数 $\sigma_{\mathrm{t}}, \sigma_{\mathrm{s}}$、未标定无上界缩放纹理。
   - **实现机制与 `2 * m` 缩放技巧**（`spectrum.cpp:236-240`）：
     `RGBToSpectrumTable` 仅支持 $[0, 1]^3$ 输入，且当输入分量接近 `1.0` 时 Sigmoid 趋于饱和，多项式系数趋向无穷大、插值数值条件变差。因此源码取最大分量 $m = \max(r, g, b)$，令 **`scale = 2 * m`**，把 `rgb / (2 * m)` 送入查表——此时送入查表的最大分量恒为 **`0.5`**（恰好位于 Sigmoid 线性度最好、拟合精度最高的中心区间！），求值时再乘回 `scale`：$f(\lambda) = 2m \cdot s(\dots)$（当 $m = 0$ 时三元运算符保护避免 `0/0`）。
3. **`RGBIlluminantSpectrum`（RGB 光源与自发光 HDR 环境贴图，$\mathrm{rgb} \in [0, \infty)^3$）**：
   - **为什么光源绝不能直接用 `RGBUnboundedSpectrum`？（白平衡闭环核心矛盾）**：
     假设色彩空间为 `sRGB`（参考白点为 **D65 日光光谱** $I_{\mathrm{D65}}(\lambda)$，蓝绿波段能量高于红光波段）。`RGBToSpectrumTable` 在离线拟合反照率光谱 $R(\lambda)$ 时，优化的目标方程是“**在 $I_{\mathrm{D65}}(\lambda)$ 照明下**，$R(\lambda) \cdot I_{\mathrm{D65}}(\lambda)$ 积分出目标 RGB”。如果用户放置一盏纯白 RGB 光源 `(1, 1, 1)`，却用 `RGBUnboundedSpectrum` 把它提升为平坦等能光谱 $L_{\mathrm{e}}(\lambda) \equiv 1$，那么这盏“白灯”照在反照率为 `(r, g, b)` 的物体上时，缺少了 $I_{\mathrm{D65}}(\lambda)$ 因子，渲染出的物体颜色就会整体偏黄红（偏离输入贴图原色）！
   - **实现机制**（`spectrum.h:595-619`, `spectrum.cpp:242-247`）：
     同样采用 `scale = 2 * m` 查表得到平滑调制曲线，但在求值时**额外乘上所属色彩空间的基准白点照明体稠密光谱 `cs.illuminant`**：
     $$L_{\mathrm{e}}(\lambda) = \mathrm{scale} \cdot s(c_0\lambda^2 + c_1\lambda + c_2) \cdot I_{\mathrm{white}}(\lambda)$$
     由此形成严丝合缝的物理闭环：当 `RGBIlluminantSpectrum` 输入 `(1, 1, 1)` 时，$2m \cdot s(0) = 2 \times 1 \times 0.5 = 1$，发射光谱**精确还原为白点照明体光谱 $I_{\mathrm{D65}}(\lambda)$**；它照射到 `RGBAlbedoSpectrum(r, g, b)` 表面上经一次直接反射后，相机积分还原出的线性 RGB 像素值与原始贴图 `(r, g, b)` 分毫不差！

---

## 全章核心知识链路总结（架构心智地图）

1. **物理传输层**：真空中沿几何射线唯一守恒且直接正比于传感器响应的物理量是**辐射度 $L(\mathbf{p}, \omega, \lambda)$**；方向立体角与表面积测度通过雅可比 $\mathrm{d}\omega = \frac{\mathrm{d}A'|\cos\theta'|}{r^2}$ 自由切换，局部散射由满足互易性与半球能量守恒的 **BSDF** 描述，非局部半透明散射升级为双点面积积分 **BSSRDF**。
2. **光谱采样层（`v3 -> v4`）**：静态资产通过 `Spectrum` `TaggedPointer` 按需保持连续或 1 nm 精度；每条光线通过 `SampleVisible(u)`（双曲正割平方逆变换分层采样）仅携带 **4 个波长**以匹配 SIMD 宽度并消除边缘废区色彩噪点；遭遇色散折射时调用 `TerminateSecondary()` 仅保留英雄波长 $\lambda_0$ 并将 `pdf[0] /= 4`，以零额外分支实现无偏单路径色散追踪。
3. **色彩输入/输出层**：输入端通过 `RGBSigmoidPolynomial` 将三维 RGB 资产按物理语义（`Albedo` / `Unbounded` / `Illuminant`）无损提升为有界光滑光谱并与色彩空间白点照明体对齐；输出端通过 `SampledSpectrum::ToXYZ` 蒙特卡洛估计投影回 CIE 1931 XYZ，再经 `RGBColorSpace::RGBFromXYZ` 与非线性 `ColorEncoding` 输出目标色域像素。
