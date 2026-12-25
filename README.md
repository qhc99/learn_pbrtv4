# PBRT v4 无损高密度学习库 (`learn_pbrtv4`)

> **目标定位**：基于 [Physically Based Rendering, 4th Edition](https://pbr-book.org/4ed/contents)，以 **“零知识点遗漏 + 零废话冗余”** 的双主线（**数学物理推导 + PBRT v4 C++ 架构实现**）完成全书系统掌握。

---

## 仓库用法与源码跳转配置（Usage）

- **子模块设计意图（Intent）**：`notes/*.md` 中的源码链接均采用相对路径与精确行号（如 `../pbrt-v4/src/pbrt/...#L123`）。通过 Git Submodule 将官方 `mmp/pbrt-v4` 锁定在固定 commit（`20e41fd`），既保证主仓库仅包含轻量笔记与规则文件，又确保任意机器检出后行号绝对对齐、不因上游更新发生偏移。
- **克隆与源码拉取（推荐轻量模式，仅拉取约 24 MB 核心源码，跳过数 GB 第三方编译依赖）**：
  ```bash
  git clone <本仓库地址>
  cd learn_pbrtv4
  # 注意：不要加 --recursive，否则会递归拉取 pbrt-v4/src/ext 下数 GB 的第三方库
  git submodule update --init --depth 1 pbrt-v4
  ```
- **若需在本地实际编译运行 `pbrt-v4`**：再在 `pbrt-v4` 内按需初始化其第三方依赖子模块：
  ```bash
  git -C pbrt-v4 submodule update --init --recursive
  ```
- **阅读环境说明**：GitHub 网页端 Markdown 渲染器不支持跨 Submodule 边界点击相对路径；克隆并执行上述子模块初始化后，在本地 VS Code / Antigravity IDE 或支持工作区相对路径的编辑器中打开 `notes/*.md` 即可直接点击跳转至对应源码行。

---

## 一、 无损压缩原则（过滤什么 vs 保留什么）

### 1. 坚决剔除的内容（约占原书 45%~55% 篇幅）
- **文学编程（Literate Programming）胶水文本**：如 `<<Fragment Name>>=` 的展开过渡句、“接下来我们定义某某类的成员变量”等口水话。
- **动机与历史闲聊**：冗长的电影工业背景介绍、重复性的直觉铺垫。
- **基础语法与大一常识**：基础向量加减点叉乘定义、基础 C++ 类构造样板、命令行字符串解析/报错打印等非核心胶水代码。

### 2. 100% 保留的内容（核心硬核资产）
- **完整数学链路**：所有物理量定义（含量纲）、积分方程、测度转换 Jacobian、采样 PDF/CDF 推导、无偏性与方差缩减证明。
- **全部算法分支与边界条件**：退化几何处理、狄拉克 $\delta$ 分布特判、全反射（TIR）与能量补偿、色散与英雄波长（Hero Wavelength）MIS。
- **PBRT v4 工程精髓与暗坑**：浮点舍入误差上界 $\gamma_n$、区间算术、`pError` 自交防护、光线微分（`RayDifferential`）、内存池（`Allocator`）、`TaggedPtr` 静态多态、GPU Wavefront SOA 队列架构。
- **v3 $\rightarrow$ v4 关键架构演进**：全光谱管线前置、移除虚函数改用 `TaggedPtr`、随机游走 `LayeredBxDF`、零散射体积路径追踪与光谱 MIS、`LightBVH` 光源树、第 15 章 GPU Wavefront 渲染器。

---

## 二、 学习者基线画像与讲解准则（工程师定制版）

- **已有背景**：GAMES101 / GAMES202、《Ray Tracing in One Weekend》系列、阅读过部分 PBRT v3 / Mitsuba / Falcor 源码。
- **技术基线**：
  - 熟悉 C++ 模板、Arena 内存池、矩阵正交性与浮点数相对/绝对误差概念。
  - 倾向工程实现视角，需要补齐“从物理定义推导至代码公式”的完整链路（如测度转换 Jacobian、狄拉克 $\delta$ 分布与 MIS、粗糙折射分母与多次散射能量损失）。
- **编写规范**：
  1. **意图先行闭环（Intent $\rightarrow$ Math $\rightarrow$ Code）**：任何概念、公式或类设计**必须先交代 Intent（解决了什么核心矛盾/不用它会出什么问题）**，禁止只罗列“它是什么”的静态定义；随后给出推导步骤与几何意义，最后对齐 `pbrt-v4` 源码实现与边界特判。
  2. **通俗且略严谨，低噪音不重复**：使用准确的技术术语并配直白定义，不用未解释的圈内黑话，也不用口语化俚语或冗余比喻；同一逻辑单次讲清，避免同义反复解释。
  3. **表格排版限制**：不在 Markdown 表格中放置复杂公式或含竖线 `|` 的数学符号，公式统一独立成段展示。
  4. **中立克制文风**：对话与文档保持客观、平实的技术表述，无迎合、夸赞、感叹号堆砌或夸张修辞。
  5. **源码直接跳转**：官方源码位于本地 [pbrt-v4/src/pbrt/](./pbrt-v4/src/pbrt/)，核心结构与算法附带文件与行号链接。

---

## 三、 全书章节无损进度清单（16 章 + 3 附录）

> 状态标记：`[ ]` 待学 · `[~]` 进行中 · `[x]` 已完成笔记归档

### Part I: 基础架构与核心数学 (Foundations)
- [x] **Ch 01. Introduction** — [notes/ch01-introduction.md](./notes/ch01-introduction.md)
  - `1.1` Literate Programming · `1.2` Ray-Tracing Algorithm · `1.3` System Overview (`BasicScene` / `RenderCPU` / `CameraWorld` 坐标空间 / `RandomWalkIntegrator`) · `1.4–1.6` 跨 CPU-GPU 宏、`TaggedPointer` 57 位指针多态、`pstd::pmr` + `ScratchBuffer` 双层内存模型与光追演进史
- [x] **Ch 02. Monte Carlo Integration** — [notes/ch02-monte-carlo.md](./notes/ch02-monte-carlo.md)
  - `2.1` 期望/方差/无偏与一致性估计、`OneMinusEpsilon` 与 Welford 方差 · `2.2` 方差缩减（分层、重要性采样、MIS Balance/Power Heuristic、俄罗斯轮盘赌与分裂） · `2.3` 逆变换采样（`SampleDiscrete` 的 `uRemapped` 复用、`SampleLinear` 分子有理化、指数/逻辑斯蒂/牛顿求逆） · `2.4` 分布间变换（微元概率守恒与 Jacobian、边缘+条件法、同心圆盘、球面/圆锥、Malley 余弦半球、v4 Heitz 无开方三角形采样）
- [x] **Ch 03. Geometry and Transformations** — [notes/ch03-geometry-transforms.md](./notes/ch03-geometry-transforms.md)
  - `3.1` 左手系与 Duff 2017 无奇点正交基 `Frame` · `3.2–3.5` CRTP `Tuple`、`Point/Vector/Normal` 类型隔离、FMA `DifferenceOfProducts` 与弦长 `AngleBetween` · `3.6` 只读 `Ray` 与 `RayDifferential` · `3.7` `Bounds` 半开区间与 `1+2γ₃` 防漏交平板求交 · `3.8` 球面多边形 Girard/Eriksson 面积、v4 `OctahedralVector` 4 字节方向压缩与 `DirectionCone` 方向包围锥 · `3.9–3.10` `Transform` 正逆双矩阵、`RotateFromTo` 双反射、法线逆转置、`AnimatedTransform` 极分解与导数求根运动包围盒 · `3.11` `SurfaceInteraction` 双套微分几何与正规方程 UV 偏导传播
- [x] **Ch 04. Radiometry, Spectra, and Color** — [notes/ch04-radiometry-spectra-color.md](./notes/ch04-radiometry-spectra-color.md)
  - `4.1–4.2` 辐射度量四级导数 ($\Phi, I, E/M, L$)、真空辐射度沿射线守恒证明、光度学 $V(\lambda)$ 归一化与面积-立体角雅可比 · `4.3` BRDF/BTDF/BSDF 互易性与能量守恒及 BSSRDF 八维扩展 · `4.4` 普朗克黑体定律、维恩峰值归一化与 CIE 标准日光 `Spectra::D` · `4.5` v4 双层全光谱架构（`Spectrum` `TaggedPointer`、4 波长双曲正割分层采样 `SampleVisible`、英雄波长色散终止 `TerminateSecondary` 无偏证明） · `4.6` CIE 1931 XYZ、`RGBColorSpace` 原色矩阵推导、四大色域与 Bradford 白平衡、Jakob–Hanika `RGBSigmoidPolynomial` 光谱提升与三类 RGB 光谱选型

### Part II: 几何、采样与成像管线 (Rays, Shapes & Sampling)
- [x] **Ch 05. Cameras and Film** — [notes/ch05-cameras-film.md](./notes/ch05-cameras-film.md)
  - `5.1` `CameraTransform`（`CameraWorld` 防浮点精度退化）、测量方程 $W_{\mathrm{e}}$、双向容错数值光线微分与 `Approximate_dp_dxy` 超采样兜底 · `5.2` 四级投影坐标链、正交/透视矩阵、薄透镜景深与弥散圆推导、`PerspectiveCamera::We` 的 $\cos^4\theta$ 雅可比严格证明 · `5.3` `SphericalCamera` 八面体等面积全景与跨界镜像折叠、`RealisticCamera` 球面透镜组追迹、厚透镜主平面自动调焦、64 桶径向出瞳旋转采样与 $\frac{\cos^4\theta}{p_{\mathrm{pupil}} z_{\mathrm{rear}}^2}$ 渐晕权重证明 · `5.4` `PixelSensor` 24 色卡最小二乘标定、v4 滤波器重要性采样（无锁单像素 `AddSample` vs 原子 `AddSplat`）及 `RGBFilm / GBufferFilm / SpectralFilm`
- [x] **Ch 06. Shapes** — [notes/ch06-shapes.md](./notes/ch06-shapes.md)
  - `6.1` `Shape` `TaggedPointer` 接口、局部/渲染空间存储权衡、法线手性异或准则与面积/立体角双采样契约 · `6.2–6.4` 二次曲面（`Sphere / Cylinder / Disk` 切向距离判别式防大数相消、重投影精化、Weingarten 法线偏导方程与球体小张角泰勒圆锥采样） · `6.5` 8 字节 `Triangle`、无裂缝置换细分、**Woop 2013 水密射线空间三角形求交**与 Arvo 球面三角形 + 余弦双线性扭曲采样 · `6.6` v4 原生 `BilinearPatch` 直纹共面二次方程求交与 Ureña 球面矩形采样 · `6.7` `Curve` 三次 Bézier 极花转换、射线正交投影与 Wang 定理自适应递归求交 · `6.8` **IEEE 754 浮点误差严格管理**（$\varepsilon_{\mathrm{m}}$、`γ_n` 累积界、`NextFloatUp/Down` 定向舍入 `Interval`、`pError` 误差盒与 `OffsetRayOrigin` 法向逃逸证明）
- [x] **Ch 07. Primitives and Intersection Acceleration** — [notes/ch07-primitives-bvh.md](./notes/ch07-primitives-bvh.md)
  - `7.1` `Primitive` 6 类型 `TaggedPointer`、`SimplePrimitive` (16B) vs `GeometricPrimitive` (48B) 分流、确定性 `HashFloat` 随机 Alpha 裁剪与 TLAS/BLAS 双层实例化 (`TransformedPrimitive / AnimatedPrimitive`) · `7.2` 对象划分 (BVH) vs 空间划分 (Kd-Tree) 范式权衡 · `7.3` `BVHAggregate`（Crofton 定理与 12 桶正反向 $O(B)$ 扫描 SAH、30 位莫顿码基数排序 + 无锁位跳变并行 HLBVH、`32 Bytes` 缓存行对齐无左指针 `LinearBVHNode` 与防 `NaN` 快速平板遍历） · `7.4` `KdTreeAggregate`（`8 Bytes` 位压缩节点、$2N$ `BoundEdge` 扫描线与 `emptyBonus / badRefines`、参数区间裁剪遍历与跨界图元早退审计）
- [x] **Ch 08. Sampling and Reconstruction** — [notes/ch08-sampling-reconstruction.md](./notes/ch08-sampling-reconstruction.md)
  - `8.1` 傅里叶狄拉克梳状采样、超奈奎斯特频谱折叠走样与非均匀采样破局 · `8.2` 星差异度 $D_N^*$、Koksma–Hlawka 界、$(t, m, d)$-Net 多长宽比基本区间与 `FastOwen` 位反转单向进位置乱 · `8.3` 无状态 `StartPixelSample` 随机寻址接口与样本维度对齐铁律 · `8.4–8.5` `Independent`、Kensler $O(1)$ 环游双射 `PermutationElement` 无数组 `Stratified` 与 `PMJ02BN` · `8.6` `HaltonSampler`（自由基逆、置乱零尾数饱和循环与中国剩余定理 CRT 跨像素反演） · `8.7` Sobol' 族（$\mathbb{F}_2$ 生成矩阵、`PaddedSobol`、`Sobol` 与 **`ZSobolSampler` 莫顿四叉树高通蓝噪声机制**） · `8.8` 五大重构滤波器（`Box / Triangle / Gaussian` 减基座归零 / `Mitchell` $B+2C=1$ / `LanczosSinc`）与 `FilterSampler` 绝对值采样符号权重

### Part III: 散射材质、纹理、介质与光源 (Appearance & Media)
- [ ] **Ch 09. Reflection Models** — [notes/ch09-reflection-models.md](notes/ch09-reflection-models.md)
  - `9.1` `BxDF` / `BSDF` 局部坐标系、互易性、能量守恒与伴随传输（Adjoint BSDF 折射缩放因子 $\eta^2$） · `9.2` `DiffuseBxDF` · `9.3` 理想镜面与 Fresnel 方程（实数与复折射率） · `9.4` `ConductorBxDF` · `9.5` `DielectricBxDF` · `9.6` 微表面理论（Trowbridge–Reitz/GGX、各向异性、Smith $G_1/G$、Heitz VNDF 采样） · `9.7` `DielectricBxDF` 粗糙透射（广义半程向量与非对称 Jacobian） · `9.8` `MeasuredBxDF` · `9.9` `HairBxDF`（d'Eon / Chiang $R, TT, TRT$ 纵向 $M_p$ 与方位角 $N_p$ 散射及采样）
- [ ] **Ch 10. Textures and Materials** — [notes/ch10-textures-materials.md](notes/ch10-textures-materials.md)
  - `10.1` 纹理抗锯齿与滤波理论（屏幕空间偏导传播） · `10.2` UV/球面/柱面/3D 纹理坐标生成 · `10.3` `Texture` 接口与程序化噪声（Perlin/FBM） · `10.4` `ImageTexture`（`MIPMap` 三线性与各向异性 EWA 椭圆加权平均滤波） · `10.5` `Material` 接口、法线/凹凸贴图（Bump Mapping 偏导修正）与各类材质实现（`CoatedDiffuse` / `Mix` 等）
- [ ] **Ch 11. Volume Scattering** — [notes/ch11-volume-scattering.md](notes/ch11-volume-scattering.md)
  - `11.1` 吸收 $\sigma_a$、散射 $\sigma_s$、消光 $\sigma_t$ 与发光 · `11.2` 透射率 $T_r$ 与 **零散射（Null-Scattering）形式化 / Ratio Tracking** · `11.3` 相位函数（Henyey–Greenstein） · `11.4` `Medium` 实现（均匀介质、`GridMedium` / `NanoVDBMedium`、`RayMajorantIterator` DDA 局部上界遍历） · `11.5` `BSSRDF` 接口与 `TabulatedBSSRDF` 样条插值剖面
- [ ] **Ch 12. Light Sources** — [notes/ch12-light-sources.md](notes/ch12-light-sources.md)
  - `12.1` `Light` 类型分类（DeltaPos / DeltaDir / Area / Infinite）与采样接口 · `12.2` 点光/聚光/投影光/Goniometric · `12.3` 平行光（方向光包围球处理） · `12.4` `DiffuseAreaLight` · `12.5` `InfiniteAreaLight`（等距柱状/八面体环境贴图 2D 分段常数重要性采样与立体角变换） · `12.6` **大场景光源采样器**（`UniformLightSampler`、`PowerLightSampler`、**`BVHLightSampler` 空间+方向感知光源树**）

### Part IV: 光传输积分器与 GPU Wavefront 架构 (Light Transport & GPUs)
- [ ] **Ch 13. Light Transport I: Surface Reflection** — [notes/ch13-surface-light-transport.md](notes/ch13-surface-light-transport.md)
  - `13.1` 光传输方程（LTE 表面形式与路径积分形式 Path Integral Formulation） · `13.2` 路径追踪理论（增量路径构建、直接光照 NEE + BSDF MIS、俄罗斯轮盘赌） · `13.3` `SimplePathIntegrator` · `13.4` `PathIntegrator`（光源采样器集成、正则化 `Regularize()` 降噪火萤抑制）
- [ ] **Ch 14. Light Transport II: Volume Rendering** — [notes/ch14-volume-light-transport.md](notes/ch14-volume-light-transport.md)
  - `14.1` 辐射传输方程（RTE 积分形式与零散射扩展方程） · `14.2` **`VolPathIntegrator`**（Delta Tracking 与 **多波长单路径光谱 MIS / Hero Wavelength 权重推导**） · `14.3` **`LayeredBxDF`**（层间一维蒙特卡洛随机游走评估、采样与单侧反照率拟合） · `14.4` **次表面散射求解**（`SeparableBSSRDF` 局部正交三轴光线探测 `BSSRDFProbeSegment`、储层采样选交点与 MIS 权重）
- [ ] **Ch 15. Wavefront Rendering on GPUs** — [notes/ch15-gpu-wavefront.md](notes/ch15-gpu-wavefront.md)
  - `15.1` Megakernel vs Wavefront 架构权衡（SIMT 分支发散与寄存器压力） · `15.2` GPU 基础设施（CUDA 内存模型、**SOA 结构体数组代码生成**、原子无锁工作队列 `WorkQueue`、`TaggedPtr` 跨设备分发） · `15.3` `WavefrontPathIntegrator` 完整管线（光线生成 $\rightarrow$ OptiX 硬件求交 $\rightarrow$ 按材质分桶评估 $\rightarrow$ 介质步进 $\rightarrow$ 阴影光线队列 $\rightarrow$ 胶片累加）
- [ ] **Ch 16. Retrospective and the Future** — [notes/ch16-retrospective.md](notes/ch16-retrospective.md)
  - `16.1–16.5` PBRT 二十年架构演进反思、未采纳的设计替代方案、可微渲染/神经渲染与未来趋势（附带在线增补章节：双向路径追踪 BDPT / 光子映射 SPPM / MLT 知识速览）

### Appendices: 采样基础组件与系统底座
- [ ] **Appendix A. Sampling Algorithms** — [notes/appA-sampling-algorithms.md](notes/appA-sampling-algorithms.md)
  - `A.1` Alias Method ($O(1)$ 离散采样表构建) · `A.2` 加权储层采样（Weighted Reservoir Sampling，ReSTIR 基础） · `A.3` 拒绝采样 · `A.4–A.5` 1D/2D 分段常数分布 (`PiecewiseConstant1D/2D`) 与双线性分布采样
- [ ] **Appendix B. Utilities** — [notes/appB-utilities.md](notes/appB-utilities.md)
  - `B.1` 启动与配置 · `B.2` 数学底座（`FastExp`、多项式求值 FMA/Estrin、安全开方/反三角、矩阵求逆） · `B.3` 日志与断言 · `B.4` `pstd::pmr::polymorphic_allocator` 内存池与缓存友好容器 · `B.5` 图像编码与 OpenEXR/MIP · `B.6` 任务并行 `ParallelFor` 线程池 · `B.7` 零开销统计系统
- [ ] **Appendix C. Processing the Scene Description** — [notes/appC-scene-parsing.md](notes/appC-scene-parsing.md)
  - `C.1` 词法/语法零拷贝解析与 UTF-8 处理 · `C.2` 渲染状态机（图形状态栈、命名参数字典 `ParameterDictionary`、延迟并发场景构建）
