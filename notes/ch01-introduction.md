# Ch 01. Introduction — 全章无损高密度笔记

> **压缩比**：原书约 45 页文字与胶水铺垫 $\rightarrow$ 浓缩为 **7 个工程核心模块（0 知识点遗漏）**。

---

## 1.1 & 1.6 文学编程与离线渲染演进脉络（极速滤除废话版）

- **文学编程（Literate Programming）**：原书正文采用 Knuth 的代码片段宏（如 `<<Fragment>>=`）把代码拆碎讲故事，**实际仓库源码是标准现代 C++17**（位于 `pbrt-v4/src/pbrt/`），阅读时直接看真实 `.h/.cpp` 远比看书里的碎片清晰。
- **物理渲染四代里程碑**（理解每代到底补上了渲染方程的哪一块）：
  1. **Ray Casting (Appel, 1968)**：只从相机打主光线求最近交点 + 直接连光源测阴影（无递归反射）。
  2. **Recursive Ray Tracing (Whitted, 1980)**：加入**理想镜面反射/折射**递归分支（只能处理狄拉克 $\delta$ 方向，无法算毛玻璃、软阴影、漫反射间接光）。
  3. **Distributed Ray Tracing (Cook et al., 1984)**：对像素面积、快门时间、透镜光圈、粗糙反射锥、面光源做**随机多维分布采样**，首次统一出抗锯齿、运动模糊、景深、模糊反射和软阴影。
  4. **Rendering Equation & Path Tracing (Kajiya, 1986) + Veach (1997)**：把光传输严格建模为积分方程（LTE），用蒙特卡洛路径追踪求解；Veach 随后确立了 **MIS（多重重要性采样）**、**路径积分形式（Path Integral Formulation）**、**BDPT** 与 **MLT**，奠定现代离线渲染器的数学骨架。

---

## 1.2 光线追踪物理闭环（7 大核心组件职责边界）

物理渲染器本质上只做一件事：**计算落到每个像素传感器上的光谱辐射能量积分**。因为光在真空中沿直线传播且互不干扰（线性叠加），逆向从相机追踪光路在数学上完全等价：

| 物理/数学环节 | PBRT v4 对应核心抽象 | 核心职责（契约） |
| :--- | :--- | :--- |
| **1. 光线与光谱采样** | `Camera` + `Sampler` + `SampledWavelengths` | 把像素坐标 `(x, y)`、时间 `t`、透镜采样点 `(u, v)` 和波长 `λ` 映射为世界/渲染空间的一条带微分光线 `CameraRayDifferential`。 |
| **2. 最近表面求交** | `Shape` + `Primitive` + `BVHAggregate` | 在 `[0, tMax)` 内找到最近几何交点，填充局部微分几何 `SurfaceInteraction`（位置 `p`、误差界 `pError`、法线 `n`、UV 偏导等）。 |
| **3. 光源辐射分布** | `Light` + `LightSampler` | 描述几何发光面或环境光在空间与方向上的辐射度（Radiance），支持按重要性随机挑选光源并向着色点采样入射光。 |
| **4. 可见性与透射率** | `Integrator::Unoccluded` / `Tr` | 发射阴影光线（`ShadowEpsilon` 防自交），若无介质返回二值 `0/1`，若有参与介质则计算沿途衰减透射率 $T_r \in [0, 1]$。 |
| **5. 表面散射** | `Material` $\rightarrow$ `BSDF` / `BxDF` (+ `BSSRDF`) | 绑定纹理求值后在交点处实例化 `BSDF`，描述入射方向 $\omega_i$ 能量有多少比例散射到出射方向 $\omega_o$。 |
| **6. 体积散射** | `Medium` + `PhaseFunction` | 处理烟雾、云、次表面内部的光吸收 $\sigma_a$、外散射 $\sigma_s$ 与方向分布 $p(\omega, \omega')$。 |
| **7. 胶片成像重构** | `Film` + `Filter` + `PixelSensor` | 用重构滤波器加权累加各采样点的光谱能量，经传感器响应曲线转换为 XYZ 再转目标色彩空间（如 sRGB / ACES）落盘。 |

---

## 1.3 PBRT v4 系统总览与执行管线

### 1. 两阶段解耦架构：`main()` 流程
源码入口：[cmd/pbrt.cpp (L272-L293)](../pbrt-v4/src/pbrt/cmd/pbrt.cpp#L272)

```
命令行解析 (PBRTOptions)
   └── InitPBRT(options)                 // 初始化线程池、光谱表、RGB->光谱查找表、GPU 上下文
   └── ParseFiles(&builder, filenames)   // 阶段 1：解析 .pbrt 文件填入中间表示 BasicScene
   └── 分发渲染后端                       // 阶段 2：实例化具体对象并执行渲染主循环
         ├── RenderCPU(scene)            // 传统多线程 Tile 递归/迭代积分器 (Ch 1–14)
         └── RenderWavefront(scene)      // SOA 队列式 Wavefront 积分器，支持 CPU 或 CUDA/OptiX GPU (Ch 15)
   └── CleanupPBRT()                     // 输出统计指标、清理资源
```

> **v3 $\rightarrow$ v4 架构关键变化**：v3 是一边解析文件一边直接 `new` 几何体和材质；v4 引入了中间层 `BasicScene`（[scene.h](../pbrt-v4/src/pbrt/scene.h)），先把场景描述全收进来，再由 `RenderCPU` 或 `RenderWavefront` 按需异步并行构建纹理、网格和加速结构（避免 CPU/GPU 内存布局耦合）。

### 2. 渲染坐标系选择：`CameraWorld` 空间
源码位置：[cmd/pbrt.cpp (L73-L75)](../pbrt-v4/src/pbrt/cmd/pbrt.cpp#L73)、[cmd/pbrt.cpp (L230-L237)](../pbrt-v4/src/pbrt/cmd/pbrt.cpp#L230)

PBRT v4 默认不在 `World`（世界空间）也不在 `Camera`（相机局部空间）求交，而是默认采用 **`CameraWorld` 空间**：
- **做法**：保持世界坐标系的旋转轴向不变（方便环境光、法线贴图和世界轴对齐包围盒），但**把坐标原点平移到相机位置**（动画相机则平移到快门开启时刻位置）。
- **解决的精度问题**：假设大世界场景相机在 `(100000.0f, 0.0f, 50000.0f)`，32 位 `float` 只有 24 bit 尾数（在该量级下相邻两个浮点数间隔 `ULP ≈ 0.008` 米 = 8 毫米），近处毫米级几何细节会出现精度丢失和自交。平移原点到相机后，近处物体坐标接近 `(0,0,0)`，浮点绝对精度最高；远处物体虽然坐标大、精度粗，但投影到屏幕上不足半个像素，刚好匹配透视投影的精度需求。

### 3. `RenderCPU` 对象构建依赖序
源码位置：[cpu/render.cpp (L24-L59)](../pbrt-v4/src/pbrt/cpu/render.cpp#L24)

构建顺序严格受引用依赖约束：
1. `CreateMedia()`（最先创建，因为相机本身可能泡在雾/水等介质里）
2. `CreateTextures()`
3. `CreateLights(textures, &shapeIndexToAreaLights)`（提取面光源映射表）
4. `CreateMaterials(textures, ...)`
5. `CreateAggregate(...)`（把 `Shape` + `Material` + `AreaLight` + 内外 `Medium` 打包成 `Primitive` 并构建 BVH）
6. `GetCamera()` / `GetFilm()` / `GetSampler()`
7. `CreateIntegrator(...)` $\rightarrow$ 调用 `integrator->Render()`

---

## 1.3.4 CPU 积分器四层继承骨架与第 1 个完整积分器

> 注意：`Integrator` 是全系统**极少数保留 C++ `virtual` 虚函数**的类（仅在 CPU 顶层每个像素采样调用一次，不在 GPU 内核或高频求交内层循环中使用）。

源码位置：[cpu/integrators.h (L34-L180)](../pbrt-v4/src/pbrt/cpu/integrators.h#L34) 与 [cpu/integrators.cpp (L66-L289)](../pbrt-v4/src/pbrt/cpu/integrators.cpp#L66)

### 1. 四层职责拆分
1. **`Integrator`（基类）**：持有场景 BVH `aggregate`、光源数组 `lights` 以及单独拎出来的无穷远环境光 `infiniteLights`（方便光线没打中任何物体时直接遍历累加背景光）。封装 `Intersect()`、`IntersectP()`（阴影测试布尔求交）、`Unoccluded()`（终点截断在 `1 - ShadowEpsilon` 防打中光源自身表面）。
2. **`ImageTileIntegrator`（并行分块与渐进波次调度）**：
   - **渐进波次（Waves）渲染**（[cpu/integrators.cpp (L162-L195)](../pbrt-v4/src/pbrt/cpu/integrators.cpp#L162)）：不把一个像素的一千个 `spp` 一口气算完，而是按波次 `[0,1), [1,2), [2,4), [4,8) ...`（步长倍增封顶 64）推进全图 `ParallelFor2D(pixelBounds, ...)`。好处：接预览窗口（`--display-server`）时立刻能看到全图渐进收敛，也能定期存盘中间结果。
   - **线程局部资源**：通过 `ThreadLocal<ScratchBuffer>` 和 `ThreadLocal<Sampler>` 为每个工作线程分配无锁独立实例；**每算完 1 个像素样本立即调用 `scratchBuffer.Reset()`**（[cpu/integrators.cpp (L179)](../pbrt-v4/src/pbrt/cpu/integrators.cpp#L179)）。
   - **单样本精准复现（`--debugstart x,y,sampleIdx`）**（[cpu/integrators.cpp (L68-L96)](../pbrt-v4/src/pbrt/cpu/integrators.cpp#L68)）：用 `thread_local` 记录当前线程正在算的像素与样本号，一旦触发断言崩溃，`CheckCallbackScope` 自动打印 `--debugstart x,y,s`，下次启动单线程直接跳到崩溃的那一条光线单步调试。
3. **`RayIntegrator`（单样本相机光线发射与胶片写入）**（[cpu/integrators.cpp (L227-L289)](../pbrt-v4/src/pbrt/cpu/integrators.cpp#L227)）：
   - 采样一组波长 `lambda` $\rightarrow$ 生成 `CameraSample` $\rightarrow$ 生成主光线与光线微分 `GenerateRayDifferential` $\rightarrow$ 按 $\max(0.125, 1/\sqrt{\text{spp}})$ 缩放光线微分间距 $\rightarrow$ 调子类 `Li(...)` 求入射辐射度 $\rightarrow$ **拦截 `NaN` / `Inf` 置零报警（防止单个脏样本通过重构滤波器污染周围一整圈像素变成黑洞/亮斑！）** $\rightarrow$ `film.AddSample(...)`。
4. **`RandomWalkIntegrator`（第 1 章教学原型积分器）**（[cpu/integrators.h (L136-L176)](../pbrt-v4/src/pbrt/cpu/integrators.h#L136)）：
   - 逻辑极简：未命中返回 `infiniteLights` 背景辐射；命中表面先取自发光 $L_e$，若未达 `maxDepth`，在**整个单位球面均匀随机采一个方向** $\omega' = \text{SampleUniformSphere}(u)$（其概率密度恒为 $\frac{1}{4\pi}$），递归追踪：
     $$L_o(\mathbf{p}, \omega_o) \approx L_e(\mathbf{p}, \omega_o) + \frac{f(\mathbf{p}, \omega_o, \omega')\, |\omega' \cdot \mathbf{n}_s|\, L_i(\mathbf{p}, \omega')}{1 / (4\pi)}$$
   - **为什么它只是玩具（引出第 2 章）**：① 整个球面有一半方向往表面内部钻（直接浪费 50% 样本）；② 不主动连光源（小光源几乎永远撞不上，满屏噪点）；③ 硬截断 `maxDepth` 会凭空丢掉高次弹射能量（**有偏 Biased**）。

---

## 1.4 & 1.5 PBRT v4 核心 C++ 架构基建（必读工程精髓）

在阅读后续任何源码前，必须先吃透 PBRT v4 的 **三大底层基础设施**：

### 1. 跨 CPU / CUDA 编译宏与基础类型
源码位置：[pbrt.h (L20-L107)](../pbrt-v4/src/pbrt/pbrt.h#L20)
- `PBRT_CPU_GPU`：开启 GPU 编译时展开为 `__host__ __device__`，纯 CPU 编译为空；同理 `PBRT_CONST` 在设备端展开为 `__device__ const`。
- `PBRT_CPU_GPU_LAMBDA(...)`：解决 Windows MSVC 下 CUDA 设备端 Lambda 捕获成员指针的坑（Windows 强制 `[=, *this] ... mutable` 按值拷贝当前对象）。
- `Float`：默认 `float`（编译宏 `PBRT_FLOAT_AS_DOUBLE` 可切 `double`），配套同宽整型 `FloatBits`（`uint32_t` / `uint64_t`）用于直接按位操控 IEEE 754 浮点数。
- `pstd::*`（[util/pstd.h](../pbrt-v4/src/pbrt/util/pstd.h)）：因为标准库 `std::optional` / `std::span` / `std::complex` / `std::vector` 成员函数没有标 `__host__ __device__` 无法在 CUDA 核函数里调，PBRT 自己实现了一套完全兼容 GPU 的轻量 `pstd` 子集。

### 2. 零虚函数多态：`TaggedPointer`（57 位指针高位压缩）
源码位置：[util/taggedptr.h (L751-L870)](../pbrt-v4/src/pbrt/util/taggedptr.h#L751)，典型应用见 [base/shape.h (L32-L65)](../pbrt-v4/src/pbrt/base/shape.h#L32)

- **为什么要干掉 `virtual` 虚函数？**
  1. **GPU 兼容性死穴**：在 CPU 上 `new` 出来的对象，其隐藏的 `vptr`（虚表指针）指向主机端代码段地址，拷到 GPU 显存里解引用直接非法访存崩溃。
  2. **性能与内联**：虚函数间接跳转阻碍编译器内联，且在 GPU SIMT 线程束（Warp）中会导致严重指令发散；此外每个小对象还得额外浪费 8 字节存 `vptr`。
- **`TaggedPointer<T0, T1, ...>` 是怎么工作的？**
  - **硬件前提**：现代 64 位架构（x86-64 / ARM64 / CUDA 64-bit）虚拟地址实际只使用低 48 位（即使开启 Intel 5 级页表也只用低 57 位），**高 7 位（bit 57..63）在合法用户态指针里恒为 0**！
  - **位布局**（[util/taggedptr.h (L865-L869)](../pbrt-v4/src/pbrt/util/taggedptr.h#L865)）：
    ```
    63        57 56                                                 0
    +-----------+----------------------------------------------------+
    |  7-bit Tag|               57-bit Raw Object Pointer            |
    +-----------+----------------------------------------------------+
    tagShift = 57,  tagMask = 0xFE00000000000000,  ptrMask = ~tagMask
    ```
    - `Tag == 0` 表示空指针 `nullptr`；`Tag == 1..N` 对应模板参数列表 `Ts...` 中的第 `0..N-1` 个具体类型（最多支持 127 种派生类，编译期 `TypeIndex<T>()` 静态算出）。
  - **零开销分发 `Dispatch`**：
    调用 `shape.Intersect(ray)` 时，内部调用 `Dispatch([&](auto ptr) { return ptr->Intersect(ray); })`，模板自动展开为一个紧凑的 `if-else` / `switch (Tag() - 1)`（[util/taggedptr.h (L34-L200)](../pbrt-v4/src/pbrt/util/taggedptr.h#L34)），把低 57 位强转回具体类型指针（如 `(const Sphere *)ptr`）调用同名方法！
  - **工程收益**：所有句柄类（`Shape`、`Material`、`Texture`、`Light`、`Medium`、`BxDF`、`Camera`、`Sampler`、`Filter`）**本身大小只有 8 字节**，代码里一律**按值传递**（如 `Shape shape` 而不是 `Shape *shape`），既无虚表开销又能被编译器跨层内联！

### 3. 双层内存架构：什么是 `PMR`？以及 `ScratchBuffer`
源码位置：[util/pstd.h (L481-L600)](../pbrt-v4/src/pbrt/util/pstd.h#L481)、[util/memory.h (L26-L153)](../pbrt-v4/src/pbrt/util/memory.h#L26)、[pbrt.cpp (L99-L104)](../pbrt-v4/src/pbrt/pbrt.cpp#L99)

#### ① 解答你的疑问：既然 Arena 很简单，为什么要有 `PMR`（Polymorphic Memory Resource）？
- **传统 C++ 模板分配器的痛点**：在 C++17 之前，`Allocator` 是容器的模板参数——`std::vector<Triangle, HeapAlloc>` 和 `std::vector<Triangle, ArenaAlloc>` 是**两个完全不兼容的 C++ 类型**，函数签名根本没法统一传参！
- **C++17 `pmr`（PBRT 重写为 `pstd::pmr`）的解法**：把“怎么分配内存”抽象成基类 `pmr::memory_resource`，然后定义一个统一的值类型句柄 `using Allocator = pstd::pmr::polymorphic_allocator<std::byte>;`（内部只包了一个 `memory_resource*` 指针，[pbrt.h (L180)](../pbrt-v4/src/pbrt/pbrt.h#L180)）。
- **在 PBRT v4 里的威力**（看 [pbrt.cpp (L99-L123)](../pbrt-v4/src/pbrt/pbrt.cpp#L99) 一眼秒懂）：
  - **CPU 模式**：传入默认 `Allocator{}`，底层走普通堆或 `monotonic_buffer_resource`（**这就是标准化的 Arena 线性缓冲池**：只移动指针分配大块内存，析构时一次性整块释放）。
  - **GPU 模式**：把 `monotonic_buffer_resource` 的上游（`upstream`）插上 `CUDATrackedMemoryResource`（底层调 `cudaMallocManaged` 分配 CPU/GPU 统一寻址显存），再把同一个 `Allocator` 类型传给 `Spectra::Init(alloc)`、`Triangle::Init(alloc)`——**业务代码一行不用改，容器类型完全不变，数据就自动建在了 GPU 可访问的 Arena 显存池里！**

#### ② 光线级超高速临时分配：`ScratchBuffer`
- **场景构建期**用 `Allocator`（PMR）；但在**光线追踪期**，每打中一个交点都要动态构建 `BSDF` / `BSSRDF` 里的若干个 `BxDF` 对象，每秒上亿次，哪怕走 PMR 虚函数或原子计数也太慢。
- **解法**：`ScratchBuffer`（[util/memory.h (L72-L153)](../pbrt-v4/src/pbrt/util/memory.h#L72)）是按缓存行对齐（CPU 64B / GPU 128B，`alignas(PBRT_L1_CACHE_LINE_SIZE)`）的纯指针递增（Bump-Pointer）预分配缓冲区：
  - `Alloc<T>(args...)` 只做对齐 + `offset += sizeof(T)` + placement `new`，**耗时仅需几条汇编指令、零锁竞争**（每线程独享一个 `ScratchBuffer`）。
  - 注意它**不调用析构函数**（因此塞进 `ScratchBuffer` 的 `BxDF` 必须是平凡析构类型，内部不能持有堆内存），每条像素样本算完后一句 `scratchBuffer.Reset()` 把 `offset = 0` 归零复用！

---

## 本章核心检查点（自检无遗漏）

- [x] 知道 `CameraWorld` 为什么是默认渲染空间（防大坐标远距离下的 32-bit 浮点精度灾难）。
- [x] 知道 `BasicScene` 两阶段解耦的目的，以及 `Integrator -> ImageTileIntegrator -> RayIntegrator -> RandomWalkIntegrator` 四层分工。
- [x] 知道 `TaggedPointer` 如何利用 64 位地址的高 7 位（bit 57..63）在无虚表情况下实现跨 CPU/GPU 的 8 字节按值多态。
- [x] 知道 `pstd::pmr::Allocator`（运行期切换 CPU 堆 / Arena / CUDA 统一显存而不改变容器类型）与 `ScratchBuffer`（每线程每样本 `offset = 0` 的极速 Bump Allocator）的职责边界。
