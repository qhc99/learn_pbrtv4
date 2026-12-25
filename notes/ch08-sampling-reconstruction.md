# Ch 08. Sampling and Reconstruction — 全章无损高密度笔记

> **核心主线**：解决连续高维光传输积分投影为离散像素网格时的两大核心问题：**① 频域混叠（Aliasing）向低方差非相干蓝噪声的转化**（以傅里叶卷积与狄拉克梳状采样阐明锯齿与摩尔纹成因，通过 Koksma–Hlawka 差异度界与 $(t, m, d)$-Net 基本区间理论，构建无状态随机寻址的 `Stratified`、`Halton`、`PaddedSobol`、`Sobol`、**`ZSobol`（莫顿四叉树蓝噪声）**及 `PMJ02BN` 采样器族）；**② 离散样本的无锁抗走样连续重构**（对比五大可分离空间滤波核 `Box / Triangle / Gaussian / Mitchell / LanczosSinc` 的通带锐度、阻带混叠泄漏与负旁瓣振铃权衡，并以 `FilterSampler` 绝对值重要性采样配合正负符号权重闭环第 5 章胶片管线）。
> **对应源码**：[base/sampler.h](../pbrt-v4/src/pbrt/base/sampler.h) · [samplers.h](../pbrt-v4/src/pbrt/samplers.h) · [samplers.cpp](../pbrt-v4/src/pbrt/samplers.cpp) · [util/lowdiscrepancy.h](../pbrt-v4/src/pbrt/util/lowdiscrepancy.h) · [util/math.h](../pbrt-v4/src/pbrt/util/math.h) · [util/primes.h](../pbrt-v4/src/pbrt/util/primes.h) · [util/sobolmatrices.h](../pbrt-v4/src/pbrt/util/sobolmatrices.h) · [base/filter.h](../pbrt-v4/src/pbrt/base/filter.h) · [filters.h](../pbrt-v4/src/pbrt/filters.h) · [filters.cpp](../pbrt-v4/src/pbrt/filters.cpp) · [util/sampling.h](../pbrt-v4/src/pbrt/util/sampling.h)

---

## 8.1 傅里叶采样理论、频谱折叠走样与渲染特殊边界

![频域梳状采样混叠折叠与屏幕空间白噪声/蓝噪声误差功率谱对比](assets/ch08_fourier_aliasing_and_blue_noise.png)

### 1. 均匀采样的频域延拓与走样（Aliasing）成因
- **真实问题与失效症状（Why）**：
  胶片平面上的连续辐射度分布 $f(x)$ 在几何轮廓边缘、硬阴影分界和远处微纹理处包含任意高的空间频率。若直接在每个像素中心发射规则网格光线，画面会出现阶梯状边缘锯齿、周期性彩色摩尔纹以及动画帧间闪烁。
- **核心频域机制与结论级关系式（How，对照上图 a）**：
  - 前置符号定义：空间信号 $f(x)$ 与频域谱 $F(\omega)$ 满足傅里叶变换对 $F(\omega) = \int_{-\infty}^{\infty} f(x)\,\mathrm{e}^{-\mathrm{i} 2\pi\omega x}\,\mathrm{d}x$；空间周期为 $T$ 的狄拉克梳状采样算子为 $Ш_T(x) = T\sum_{n=-\infty}^{\infty}\delta(x - nT)$，其傅里叶变换仍为梳状函数 $Ш_{1/T}(\omega) = \sum_{k=-\infty}^{\infty}\delta(\omega - k/T)$（**空域采样越密 $T\downarrow \iff$ 频域副本间距越宽 $1/T\uparrow$**）。
  1. **采样的频谱周期延拓**：空域乘以采样梳等价于频域与频域梳做卷积，使原始频谱以 $1/T$ 为周期无限复制叠加：
     $$\tilde{f}(x) = f(x)\cdot Ш_T(x) \quad \Longleftrightarrow \quad \tilde{F}(\omega) = F(\omega) * Ш_{1/T}(\omega) = \sum_{k=-\infty}^{\infty} F\!\left(\omega - \frac{k}{T}\right)$$
  2. **奈奎斯特–香农准则与混叠折叠**：设信号最高截止频率为 $\omega_{\max}$，奈奎斯特频率定义为 $\omega_{\mathrm{N}} = \frac{1}{2T}$。仅当 $\frac{1}{T} > 2\omega_{\max}$（即 $\omega_{\max} < \omega_{\mathrm{N}}$）时各周期副本互不重叠，频域乘理想矩形低通窗 $\Pi_{2\omega_{\mathrm{N}}}(\omega)$（对应空域卷积理想核 $\operatorname{sinc}(x/T) = \frac{\sin(\pi x/T)}{\pi x/T}$）即可零误差还原 $f(x)$；反之当 $\omega_{\max} \ge \omega_{\mathrm{N}}$ 时，相邻副本的高频尾部折叠闯入基带 $[-\omega_{\mathrm{N}}, \omega_{\mathrm{N}}]$ **冒充低频信号**（上图 a 橙色阴影区），采样完成后任何后置滤波均无法再将其剥离。

### 2. 光线追踪与传统数字信号处理的两处根本差异（Pre-aliasing vs Post-aliasing）
1. **无法执行解析预滤波（Pre-filtering）**：阶跃几何轮廓的频谱按 $1/\omega$ 缓慢衰减，带宽严格无穷（$\omega_{\max} = \infty$）；而在发射射线求交前，连续函数 $L(x, y)$ 根本未知，无法在采样前先与低通核做解析卷积砍掉超奈奎斯特高频。由此产生两阶段走样区分：
   - **采样前混叠（Pre-aliasing）**：采样阶段欠采样导致高频副本折叠闯入基带 $[-\omega_{\mathrm{N}}, \omega_{\mathrm{N}}]$；
   - **重构后混叠（Post-aliasing）**：重构滤波核的频域响应未能在 $|\omega| > \omega_{\mathrm{N}}$ 处完全归零（如 `BoxFilter` 的宽 $\operatorname{sinc}$ 旁瓣），导致基带外的周期延拓副本残余漏入最终图像。
2. **破局路线（非均匀随机采样 + 紧支撑重构核）**：打破规则网格周期性（引入抖动或低差异置乱），破坏 $Ш_{1/T}(\omega)$ 的离散相干尖峰，**将结构化高频混叠摩尔纹打散为人眼视觉容忍度极高的非相干宽带噪声**；再用高阻带抑制的有限半径重构核压低 Post-aliasing。

---

## 8.2 差异度（Discrepancy）、$(t, m, d)$-Net、Owen 置乱与蓝噪声

![(0,4,2)-Net 多长宽比基本区间分层、高维 Halton 置乱与实测 RMSE 收敛阶](assets/ch08_qmc_nets_and_scrambling.png)

### 1. 星差异度、Koksma–Hlawka 误差界与渲染有效收敛阶
- **真实问题与失效症状（Why）**：
  纯独立伪随机采样（`Independent`）存在严重的局部扎堆与空白空洞（上图 a 橙色叉号），均方根误差（RMSE）被中心极限定理锁定在 $O(N^{-1/2})$——噪点减半必须付出 **4 倍**算力。准蒙特卡洛（QMC）用确定性低差异点集均匀铺满超立方体 $[0, 1)^d$ 以突破 $N^{-1/2}$ 瓶颈。
- **核心数学定义与边界直觉（How）**：
  - 前置符号定义：设 $P = \{\mathbf{x}_1, \dots, \mathbf{x}_N\} \subset [0, 1)^d$；锚定原点的轴对齐超长方体族为 $\mathcal{B}^* = \{[0, v_1)\times\dots\times[0, v_d)\}$，体积 $\operatorname{Vol}(B) = \prod_{j=1}^d v_j$。
  1. **星差异度（Star Discrepancy）**：衡量任意原点锚定盒内的“实际样本占比”与“理想几何体积”之间的最坏偏差（1D 下 $N$ 点理论下界为中点均匀网格 $x_i = \frac{i - 1/2}{N}$ 达到的 $D_N^* = \frac{1}{2N}$）：
     $$D_N^*(P) = \sup_{B \in \mathcal{B}^*} \left| \frac{\#\{\mathbf{x}_i \in P : \mathbf{x}_i \in B\}}{N} - \operatorname{Vol}(B) \right|$$
  2. **Koksma–Hlawka 不等式**：对 Hardy–Krause 有界变差 $V_{\mathrm{HK}}(f) < \infty$ 的被积函数，QMC 确定性积分误差上界由函数粗糙度与点集差异度解耦相乘决定：
     $$\left| \frac{1}{N}\sum_{i=1}^N f(\mathbf{x}_i) - \int_{[0,1)^d} f(\mathbf{x})\,\mathrm{d}\mathbf{x} \right| \le V_{\mathrm{HK}}(f)\,D_N^*(P)$$
  - **渲染实测收敛率桥梁（上图 c）**：低差异序列满足渐近最优界 $D_N^*(P) = O\!\left(\frac{(\log N)^d}{N}\right)$，结合随机置乱（RQMC）在光滑函数上实测可达 **$O(N^{-3/2})$**；但渲染积分含硬可见性阶跃边界（严格意义下 $V_{\mathrm{HK}} = \infty$）及高维弹射路径，在硬阴影轮廓处收敛阶回落至 **$O(N^{-3/4})$** 左右，仍显著快于伪随机 $O(N^{-1/2})$，且对前几维（像素、透镜、直接光、首次散射）降噪收益最大。

### 2. $(t, m, d)$-Net 基本区间与四类随机置乱策略（`RandomizeStrategy`）
源码位置：[util/lowdiscrepancy.h (L77-L81, L201-L252)](../pbrt-v4/src/pbrt/util/lowdiscrepancy.h#L77)

- **$(t, m, d)$-Net 的核心几何不变量（上图 a）**：
  在整数基底 $b \ge 2$ 下，形如 $E = \prod_{j=1}^d \left[\frac{a_j}{b^{k_j}}, \frac{a_j + 1}{b^{k_j}}\right)$（体积 $b^{-\sum k_j}$）的盒子称为 **$b$ 进制基本区间**。含 $N = b^m$ 个点的点集若满足**每一个体积为 $b^{t-m}$ 的基本区间都精确包含 $b^t$ 个点**，则称为 $(t, m, d)$-Net（若序列任意前缀块 $[k b^m, (k+1)b^m)$ 均满足，则称 $(t, d)$-Sequence）。
  - **$t = 0$ 的直觉威力**：普通 $4\times 4$ 网格分层仅保证正方形小格各有 1 点，但投影到单轴可能 4 点共线重叠；而 **`(0, 4, 2)`-Net（$N=16, b=2$）同时在 `16×1` 竖条、`8×2`、`4×4`、`2×8`、`1×16` 横条全部 5 种长宽比的二进基本区间内精确各含 1 点**，无论被积函数对哪一维敏感都不会退化。
- **为什么确定性 QMC 必须做随机置乱（RQMC）？**
  未置乱的确定性点集在所有像素重复相同样本图案会产生结构化走样条纹，且无法统计多次独立实验估计方差。PBRT v4 提供四种策略（再加上其它采样器使用的 Cranley–Patterson 旋转）：

| 置乱策略 | 核心运算机制 | 是否保持 `(0, m, d)`-Net 基本区间 | 性能与工程选型定位 |
| :--- | :--- | :--- | :--- |
| `None` (`NoRandomizer`) | 恒等直通 `v` | 保持，但有确定性走样条纹且有偏 | 仅用于调试或全局 `Sobol` 屏幕前两维反演 |
| Cranley–Patterson 旋转 | 模 1 平移 `(x + delta) mod 1` | **破坏**（跨边界折叠会打破二进区间计数） | 仅用于 `PMJ02BN` 高维蓝噪声平移 |
| `PermuteDigits` | 每位独立查置换表；二进制下退化为全局异或 `v ^ hash` | 保持基本区间，但高位翻转同步联动，残留二维块状相关性 | `HaltonSampler` 默认策略（素数基底开销低） |
| `Owen` (`OwenScrambler`) | 第 `k` 位的随机置换由**更高位完整前缀 `(d_1..d_{k-1})` 的哈希**决定 | **严格保持**全部基本区间，且彻底消除线性相关性，光滑函数达 `O(N^{-3/2})` | 理论最优基准；逐位循环 31 次 `MixBits` 算力开销偏高 |
| **`FastOwen`** (`v4` 默认) | 位反转后做整数偶乘异或与加法混淆，再位反转还原 | **严格保持**（利用算术进位单向性模拟前缀树） | **6 条指令零循环**达到与完整 `Owen` 等价质量，Sobol 族默认首选 |

```cpp
// FastOwenScrambler (lowdiscrepancy.h:212-226) —— 为什么 6 条整数指令等价于 32 层 Owen 前缀树？
// 桥梁：普通整数加法(+)与乘法(*)的算术进位严格只从低位(LSB)向高位(MSB)单向传播，绝不反向污染低位；
// 先 ReverseBits32 把原样本最高位(MSB)翻到最低位(LSB)，经偶常数自乘异或与奇乘混淆后再翻转回来，
// 即保证输出第 b 位严格只依赖原样本更高前缀位 [0 .. b-1]，零循环实现精确的二进树叶置换。
uint32_t operator()(uint32_t v) const {
    v = ReverseBits32(v);
    v ^= v * 0x3d20adea;         // 偶常数：最低位不变，低位向高位单向扩散
    v += seed;                   // 注入随机种子并触发单向进位链
    v *= (seed >> 16) | 1;       // 乘奇数(| 1)：保持最低位双射可逆
    v ^= v * 0x05526c56;
    v ^= v * 0x53a22864;
    return ReverseBits32(v);
}
```

---

## 8.3 `Sampler` 无状态随机寻址接口与样本维度对齐契约

源码位置：[base/sampler.h (L19-L65)](../pbrt-v4/src/pbrt/base/sampler.h#L19) · [samplers.h (L797-L814)](../pbrt-v4/src/pbrt/samplers.h#L797)

- **真实问题与 `v3 -> v4` 架构变革（Why）**：
  PBRT v3 的采样器依赖顺序状态推进（`StartPixel` $\to$ `StartNextSample`），每个像素必须驻留大块样本数组。在 **GPU Wavefront 架构**（第 15 章）中，百万条光线在不同材质队列间乱序异步重排，线程必须在**零每像素内存状态**下，随时根据 `(pixel, sampleIndex, dimension)` 三元组 $O(1)$ 原地重建出完全一致的样本流。
- **核心接口分工与前 5 维固定消费序（How）**：
  1. **`StartPixelSample(Point2i p, int sampleIndex, int dimension = 0)`**：直接空降定位至像素 `p` 第 `sampleIndex` 条路径的第 `dimension` 维起点。
  2. **`GetPixel2D()` vs `Get2D()` 职责分离**：全局低差异采样器（`Halton / Sobol`）将第 `0, 1` 维铺满整张画幅以维持跨像素均匀性，`GetPixel2D()` 专门提取并缩放回当前像素内的亚像素偏移 $[0, 1)^2$，而后续路径决策统一从 `dimension >= 2` 起调 `Get1D() / Get2D()`。
  3. **`GetCameraSample` 固定消费前 5 维**（`samplers.h:797-814`）：
     - 维度 `0, 1`：`fs = filter.Sample(sampler.GetPixel2D())`，生成胶片连续坐标 `cs.pFilm = pPixel + fs.p + Vector2f(0.5f, 0.5f)`（**`+0.5` 将原点对齐离散像素中心**）；
     - 维度 `2`：`cs.time = sampler.Get1D()`（快门时刻）；
     - 维度 `3, 4`：`cs.pLens = sampler.Get2D()`（薄透镜/出瞳孔径）；第 `5` 维起交由波长采样 `SampleVisible` 与积分器弹射消费。

---

## 8.4–8.5 局部像素采样器：`Independent`、`Stratified` 与 `PMJ02BN`

源码位置：[samplers.h (L318-L433, L521-L572)](../pbrt-v4/src/pbrt/samplers.h#L318) · [util/math.h (L727-L754)](../pbrt-v4/src/pbrt/util/math.h#L727)

- **设计意图与演进矛盾（Why）**：
  - `IndependentSampler`（基于 PCG32，每次 `StartPixelSample` 按 `sampleIndex * 65536ull + dimension` 跨步定位流）完全无视维度诅咒，是排查低差异相关性伪影的黄金无偏基准，但收敛最慢。
  - `StratifiedSampler` 将 1D 均分为 $N$ 格、2D 均分为 $N_x \times N_y$ 格并在格内抖动 `delta`，消除局部团簇；但在 PBRT v3 中需预先分配全维度数组跑 `std::shuffle`，遇到深层弹射即退化回纯随机。
- **PBRT v4 无数组 $O(1)$ 随机置换破局：Kensler 环游双射 `PermutationElement`（How）**：
  `StratifiedSampler`（及 `PaddedSobol`、`PMJ02BN`）直接用一行 `stratum = PermutationElement(sampleIndex, N, Hash(pixel, dimension, seed))` 在**零内存占用**下把 `sampleIndex` 映射为 $[0, N-1]$ 上无碰撞的随机格子编号：
  - **数学不变量**：将 $N - 1$ 向上取整为位掩码 $w = 2^k - 1$（$< 2N$）；循环体内串联异或、模 $2^k$ 乘奇数与右移自异或——**每一步在有限集 $[0, 2^k - 1]$ 上都是严格可逆的一一双射**。在有限双射置换环上顺着环游走（`do { ... } while (i >= N)`）直至落回 $[0, N - 1]$，数学上严格等价于将原双射限制在子集上的无碰撞真排列，且期望迭代次数 $< 2$ 次。
- **维度诅咒与 `PMJ02BNSampler` 进阶补位**：
  - `StratifiedSampler` 仅能在单次 `Get1D()` 或 `Get2D()` 内部做网格分层（若强行在 $d$ 维联合分层需 $m^d$ 个样本，指数爆炸），不同维度间仅靠独立哈希随机配对（拉丁超立方填充），不具备跨维基本区间保证。
  - **`PMJ02BNSampler`**（Christensen et al. 2018，`samplers.h:318`）：离线预计算兼具二维多级抖动分层、`(0, 2)` 基本区间性质与跨像素蓝噪声平铺（`pixelTileSize`）的样本表（样本数取 $4^k$ 如 `1, 4, 16, 64` 时最优，上限 `nPMJ02bnSamples = 65536`），高维通过 `BlueNoise(dimension, pixel)` 做蓝噪声 Cranley–Patterson 旋转。

---

## 8.6 `HaltonSampler`：自由基逆、高位尾数陷阱与 CRT 跨像素反演

源码位置：[samplers.h (L35-L138)](../pbrt-v4/src/pbrt/samplers.h#L35) · [samplers.cpp (L31-L53)](../pbrt-v4/src/pbrt/samplers.cpp#L31) · [util/lowdiscrepancy.h (L83-L152)](../pbrt-v4/src/pbrt/util/lowdiscrepancy.h#L83)

- **设计意图（Why）**：Sobol' 与分层采样均要求样本数 $N$ 为 $2^k$（或矩形乘积）方能填满分层格；渐进式交互预览或自适应采样常需在**任意非 2 幂次样本数 $N$** 下随时停止且保持全维度低差异均匀性。
- **核心数学机制与两项关键工程细节（How）**：
  1. **自由基逆 $\Phi_b(a)$ 与大素数置乱**：将全局样本序号 $a$ 展开为素数基底 $b$（第 $0 \dots d-1$ 维分别取互素素数表 `Primes[0..999] = {2, 3, 5, 7, ...}`）的数位 $a = \sum_{i=0}^k d_i(a) b^i$，以小数点为镜面翻转至 $[0, 1)$：
     $$\Phi_b(a) = \sum_{i=0}^k d_i(a)\,b^{-i-1}$$
     当维度升高、素数 $b$ 变大（如 $b = 17, 19$）时，连续序号的数位呈单调递增阶梯，二维投影退化为强斜线伪影（见图 2b 橙色方块），因此默认启用每位独立查表置换 `PermuteDigits`（或可选 `Owen`）。
  2. **极易写错的 `a == 0` 置乱尾数陷阱**（对比 `RadicalInverse` 与 `ScrambledRadicalInverse`，`lowdiscrepancy.h:89 vs 119`）：
     ```cpp
     // 未置乱 RadicalInverse：高位全为 0 对小数无贡献，a == 0 即可立刻停机
     while (a && reversedDigits < limit) { ... }
     // 置乱 ScrambledRadicalInverse：绝不能在 a == 0 时停机 —— 因为置换表可能把数位 0 映射为非零数 perm(0) > 0，
     // 提前停机会砍掉后续所有非零小数位导致均值严重偏向 0；必须一直迭代到浮点精度饱和 1 - (base-1)*invBaseM == 1
     while (1 - (base - 1) * invBaseM < 1 && reversedDigits < limit) { ... }
     ```
  3. **中国剩余定理（CRT）$O(1)$ 反解跨像素全局序号**（`samplers.h:51-69`）：
     - 为使相邻像素共享同一条全局低差异序列，前两维分别放大 $S_0 = 2^{j_0} \ge \min(W, 128)$ 与 $S_1 = 3^{j_1} \ge \min(H, 128)$ 倍铺满 $128\times 128$ 像素砖块（限制 `MaxHaltonResolution = 128` 是因为单精度浮点仅 24 位有效二进制位，若在大分辨率下无上限放大，减去整数像素坐标后剩余给像素内部的小数有效位会严重不足而发生网格量子化）。
     - **位翻转到同余方程的直觉桥梁**：将二进制小数 $\Phi_2(a) = 0.d_0 d_1 \dots d_{j_0-1}\dots$ 乘以 $2^{j_0}$ 后，其整数部分 $(d_0 d_1 \dots d_{j_0-1})_2 = p_x \bmod 128$ 恰好是由 $a$ 的最低 $j_0$ 个二进制位**镜像翻转**拼成的。因此调用 `x_0 = InverseRadicalInverse(pm.x, 2, j_0)`（及 3 进制 `x_1`）把这 $j_0, j_1$ 位重新镜面翻转回来，就得到了 $a$ 除以 $S_0 = 2^{j_0}$ 和 $S_1 = 3^{j_1}$ 必须满足的精确余数：
       $$a \equiv x_0 \pmod{S_0}, \qquad a \equiv x_1 \pmod{S_1}$$
     - 因 $\gcd(2^{j_0}, 3^{j_1}) = 1$，初始化期用扩展欧几里得算法预计算乘法逆元 $M_0 = S_1^{-1} \bmod S_0$ 与 $M_1 = S_0^{-1} \bmod S_1$（`multInverse[0..1]`），由中国剩余定理闭式解出落入该像素的首个全局序号（注意第一项含因子 $S_1$ 故模 $S_1$ 为 $0$，模 $S_0$ 则因 $S_1 M_0 \equiv 1$ 恰好还原 $x_0$，第二项对称）：
       $$a_0 = \big(x_0 \cdot S_1 \cdot M_0 + x_1 \cdot S_0 \cdot M_1\big) \bmod (S_0 S_1)$$
       同像素第 $k$ 个样本直接跨步 $a_k = a_0 + k\cdot(S_0 S_1)$；`GetPixel2D()` 通过 `haltonIndex >> j_0` 与 `haltonIndex / S_1` 剥离已被像素整数坐标占用的低位，直接还原无精度损失的亚像素偏移。

---

## 8.7 Sobol' 采样器族：$\mathbb{F}_2$ 生成矩阵与 `ZSobolSampler` 蓝噪声机制

源码位置：[samplers.h (L141-L315, L436-L518)](../pbrt-v4/src/pbrt/samplers.h#L141) · [util/lowdiscrepancy.h (L162-L175, L254-L275)](../pbrt-v4/src/pbrt/util/lowdiscrepancy.h#L162) · [util/sobolmatrices.h](../pbrt-v4/src/pbrt/util/sobolmatrices.h)

- **真实问题与设计演进（Why）**：
  Halton 采样器依赖高开销的任意素数整数除法/取模，且高维大素数基底的基本区间体积 $b^m$ 极其粗糙。Sobol' 序列**全维度统一采用二进制基底 $b = 2$**（支持 `NSobolDimensions = 1024` 维、最大序号 $2^{52}$），所有算术在二元有限域 $\mathbb{F}_2$ 上退化为单周期**按位异或（XOR）**，且可无缝接入 `FastOwenScrambler`。
- **$\mathbb{F}_2$ 生成矩阵核心公式（How）**：
  将样本序号 $a$ 视作二进制列向量，与第 $d$ 维预计算的 $32\times 52$ 生成矩阵 $C^{(d)}$（`SobolMatrices32`）在 $\mathbb{F}_2$ 上相乘，即把 $a$ 中比特为 `1` 对应列的方向数按位异或，再经置乱器映射至 $[0, 1)$：
  $$v = \bigoplus_{i : a_i = 1} C_i^{(d)}, \qquad x = \min\!\big(\operatorname{Scramble}(v)\cdot 2^{-32},\ \mathrm{FloatOneMinusEpsilon}\big)$$

### PBRT v4 三大 Sobol' 采样器架构演进与 `ZSobolSampler` 蓝噪声原理

PBRT v4 同时内置三代 Sobol' 采样器，其中 **`ZSobolSampler` 是全系统的默认采样器**：

1. **`SobolSampler`（全局屏幕空间 $\mathbb{F}_2$ 矩阵求逆版，`lowdiscrepancy.h:254-275`）**：
   类似 Halton，将第 `0, 1` 维放大至 2 幂次画幅 `scale = 2^m >= max(W, H)`。因为 Sobol' 前两维的最高 $m$ 个小数位（即整数像素坐标 $(p_x, p_y)$）是由全局序号 $a$ 的低 $2m$ 位经 $\mathbb{F}_2$ 线性矩阵变换生成的，当固定像素内第 `frame` 个样本时，反解全局序号等价于在 $\mathbb{F}_2$ 上求解一个 $2m \times 2m$ 满秩线性方程组——`SobolIntervalToIndex` 直接乘预求逆矩阵 `VdCSobolMatricesInv` 在 $O(m)$ 次异或内一步解出全局 `sobolIndex`。*短板*：为维持线性可逆性，第 `0, 1` 维无法在反演前施加非线性 Owen 置乱，且高维全局矩阵偶发跨像素结构伪影。（注：`samplers.h:575` 还包含专供 CPU 马尔可夫链蒙特卡洛主样本空间大步重置/小步正态扰动延迟同步的 `MLTSampler`，属第 16 章扩展积分器组件。）
2. **`PaddedSobolSampler`（逐像素独立填充版）**：
   彻底抛弃跨像素全局索引——每个像素每一对 2D（或 1D）调用都只用质量最优的前两维 Sobol' 矩阵（`dim 0, 1`），靠 `PermutationElement(sampleIndex, SPP, Hash(pixel, dim, seed))` 在各维度间独立随机打乱序号配对。*短板*：像素与相邻像素之间完全独立哈希，屏幕空间误差呈**平坦白噪声频谱**（见图 1b 橙色虚线与左插图，低频斑块明显）。
3. **`ZSobolSampler`（莫顿曲线四叉树索引版 —— PBRT v4 默认首选，`samplers.h:218-315`）**：
   - **破局直觉（为什么用二维莫顿码索引一维 Sobol' 序列能凭空造出屏幕蓝噪声？）**：
     将像素二维莫顿码左移腾出样本位，拼接成全局连续索引：
     `mortonIndex = (EncodeMorton2(p.x, p.y) << log2SPP) | sampleIndex`
     由于莫顿曲线将屏幕上任意对齐的 $2\times 2$ 像素块（共 $4\cdot\mathrm{SPP}$ 个连续序号）、$4\times 4$ 像素块（共 $16\cdot\mathrm{SPP}$ 个连续序号）严格映射为 Sobol' $(0, 2)$-序列的一个**二进对齐前缀块 $[k\cdot 2^r, (k+1)\cdot 2^r)$**，根据 $(0, m, d)$-Net 不变量：
     - 不仅**单个像素内部**的 $\mathrm{SPP}$ 个样本构成均匀分层网；
     - **任意相邻 $2\times 2$ 像素组成的整体也严格构成更高阶的均匀分层网**——若像素 $(0,0)$ 随机抽到了偏亮的区间，它的三个莫顿邻居 $(1,0), (0,1), (1,1)$ 必然被迫抽取互补的偏暗区间，相邻像素误差在局部均值上互相抵消，从而大幅压制人眼敏感的低频斑块，呈现出完美的**高通蓝噪声功率谱**（见图 1b 蓝线与右插图，极度契合 OIDN/OptiX 降噪器输入特性）。
   - **四叉树 4 进制数位分层随机置换（`GetSampleIndex`）**：为使不同采样维度去相关同时**不破坏上述莫顿四叉树二进块连续性**，源码不打乱单个像素，而是自顶向下对 `mortonIndex` 的每一个 **4 进制位**（恰好对应四叉树某层的 $2\times 2$ 子象限）根据 `(更高位前缀, dimension)` 哈希从全部 $4! = 24$ 种排列中选一种做象限重排（当 $\mathrm{SPP}$ 为 $2, 8, 32$ 等奇次幂时末位补 1 比特异或），再用全局维度哈希做 `FastOwen` 置乱。

| 采样器类 | `SPP` 约束 | 跨维分层保证 | 屏幕空间误差频谱 | 核心适用场景与选型结论 |
| :--- | :--- | :--- | :--- | :--- |
| `ZSobolSampler` (`v4` 默认) | 须为 `2^k`（非 2 幂次退化告警） | 2D 对内 `(0, m, 2)`-Net + 跨维四叉树去相关 | **高通蓝噪声**（低频噪点最少） | **绝大多数离线与降噪管线首选**（低至中 SPP 视觉最干净） |
| `PaddedSobolSampler` | 须为 `2^k` | 1D/2D 内部 `(0, m, 2)`-Net + 跨维随机配对 | 平坦白噪声 | 实现极简、完全无视分辨率大小的高质量 RQMC 基准 |
| `PMJ02BNSampler` | `4^k` 最优（上限 `65536`） | 2D `(0, 2)` 渐进多级抖动表 | 高通蓝噪声 | 查表式 2D 蓝噪声对照（受预计算表容量限制） |
| `SobolSampler` | 须为 `2^k` | 全维度 `1024` 维联合全局 Sobol' 网 | 结构化准周期谱 | 需要严格超过 2 维高阶联合净分层的特殊高维积分 |
| `HaltonSampler` | **任意正整数** | 全维度 `1000` 个素数基底低差异 | 准周期谱（`128×128` 砖块周期） | **非 `2^k` 任意样本数**渲染或逐样本连续渐进预览 |
| `StratifiedSampler` | `xSamples * ySamples` | 仅单次 1D/2D 网格抖动分层 | 白噪声 | 教学对照与传统两维分层基准 |
| `IndependentSampler` | 任意正整数 | 无分层（纯独立均匀随机） | 白噪声 | 验证其它采样器是否存在相关性偏差的黄金无偏基线 |

---

## 8.8 图像重构滤波器与 `FilterSampler` 含负旁瓣重要性采样

源码位置：[base/filter.h](../pbrt-v4/src/pbrt/base/filter.h) · [filters.h (L22-L234)](../pbrt-v4/src/pbrt/filters.h#L22) · [filters.cpp (L65-L147)](../pbrt-v4/src/pbrt/filters.cpp#L65) · [util/sampling.h (L625-L648)](../pbrt-v4/src/pbrt/util/sampling.h#L625)

![五大重构滤波器一维空间核函数与归一化频域幅频响应对比](assets/ch08_reconstruction_filters_and_sampling.png)

### 1. 五大可分离重构核 $f(x, y) = f_1(x) f_1(y)$ 的空频域权衡
- **真实问题与三难折衷（Why，对照上图 a、b）**：
  有限支撑半径 $[-r_x, r_x]\times[-r_y, r_y]$ 的重构滤波器无法在频域同时做到“通带 $|\omega| < 0.5$ 完全平坦不衰减”与“阻带 $|\omega| > 0.5$ 瞬间归零无泄漏”，任何实用核都在 **① 模糊（Blurring，通带过早衰减）**、**② 残留走样（Aliasing，阻带旁瓣泄漏）**、**③ 振铃伪影（Ringing，空域负旁瓣在亮暗交界处减出黑边）** 之间取折衷：

1. **`BoxFilter`（默认 $r = 0.5$）**：像素内等权平均 $f_1(x) = 1$；频谱为宽旁瓣 $\operatorname{sinc}(\omega)$，超奈奎斯特高频混叠泄漏最严重（上图 b 灰虚线），仅用于极低开销测试或特殊像素对齐需求。
2. **`TriangleFilter`（默认 $r = 2.0$）**：线性帐篷核 $f_1(x) = \max(0, r - |x|)$，调用解析反演 `SampleTent` 精确采样；频谱为 $\operatorname{sinc}^2$，无负旁瓣但默认 $r=2$ 通带衰减过早导致画面偏糊。
3. **`GaussianFilter`（默认 $r = 1.5, \sigma = 0.5$ —— PBRT v4 默认滤波器）**：
   $$f_1(x) = \max\!\Big(0,\ \mathrm{e}^{-x^2 / (2\sigma^2)} - \mathrm{e}^{-r^2 / (2\sigma^2)}\Big)$$
   - **减基座归零细节（`expX = Gaussian(r, 0, sigma)`，`filters.h:90, 104`）**：纯高斯在 $|x| = r$ 处非零；显式减去边缘基座 `expX` 使核函数在截断边界连续归零（上图 a 绿框标注），消除亚像素亮点滑过滤波边界时的阶跃跳变条带。无任何负旁瓣，高动态范围（HDR）强光边缘绝不产生黑边振铃。
4. **`MitchellFilter`（Mitchell–Netravali 1988，默认 $r = 2.0, B = \frac{1}{3}, C = \frac{1}{3}$）**：
   在归一化区间 $u = |2x/r| \in [0, 2]$ 上拼接两段三次多项式，施加 $C^0, C^1$ 连续性与零频守恒（任意 $B, C$ 下二维定积分恒为闭式解 `radius.x * radius.y / 4`）后保留两个自由度 $(B, C)$：
   $$f_{\mathrm{M}}(u) = \frac{1}{6}\begin{cases} (12 - 9B - 6C)u^3 + (-18 + 12B + 6C)u^2 + (6 - 2B), & 0 \le u \le 1 \\ (-B - 6C)u^3 + (6B + 30C)u^2 + (-12B - 48C)u + (8B + 24C), & 1 < u \le 2 \\ 0, & u > 2 \end{cases}$$
   主观感知实验表明模糊（$B$ 偏大，如 $B=1,C=0$ 三次 B 样条）与振铃（$C$ 偏大，如 $B=0,C=0.5$ Catmull–Rom 插值样条）的最优平衡线为 **$B + 2C = 1$**，取 $(1/3, 1/3)$ 时兼具高锐度与温和负旁瓣。
5. **`LanczosSincFilter`（默认 $r = 4.0, \tau = 3.0$）**：
   加窗截断核 $f_1(x) = \operatorname{sinc}(x)\operatorname{sinc}(x/\tau)$（$|x| \le r$，底层用 `SinXOverX(Pi * x)` 防 $x=0$ 除零，定积分用 $64\times 64$ 分层采样数值预估）。频域截止最陡峭、纹理细节最锐利（上图 b 橙红线），但强负旁瓣在太阳或高光焦散边缘易产生暗环振铃甚至负像素值。

---

### 2. `FilterSampler`：含负值核函数的绝对值重要性采样与符号翻转权重
源码位置：[filters.h (L28-L46)](../pbrt-v4/src/pbrt/filters.h#L28) · [filters.cpp (L133-L147)](../pbrt-v4/src/pbrt/filters.cpp#L133) · [util/sampling.h (L625-L648)](../pbrt-v4/src/pbrt/util/sampling.h#L625)

- **真实问题与设计闭环（Why）**：
  第 5.4 节为彻底消除多线程写 `FilmTile` 的锁争用，要求每个像素以自身中心为原点按滤波核分布重要性采样偏移量 `fs.p`，从而只写自身独占像素；但 `Mitchell` 与 `LanczosSinc` 在旁瓣区存在 **$f(x, y) < 0$**，而概率密度函数 PDF 必须处处非负。
- **核心代数抵消机制（How）**：
  - `FilterSampler` 在 $[-r_x, r_x]\times[-r_y, r_y]$ 上以每单位半径 `32` 格的分辨率离散化保存**带符号原值数组 `f[pi]`**，传入 `PiecewiseConstant2D`；
  - `PiecewiseConstant1D` 构造时自动对函数值取绝对值 **`std::abs(f)`**（`sampling.h:630`），令采样概率密度严格正比于绝对值：
    $$p(\mathbf{p}_i) = \frac{|f(\mathbf{p}_i)|}{\iint |f(x, y)|\,\mathrm{d}x\,\mathrm{d}y}$$
  - 采样命中离散格 `pi` 后，`FilterSampler::Sample` 返回比率权重 `weight = f[pi] / pdf`：
    $$w(\mathbf{p}_i) = \frac{f(\mathbf{p}_i)}{p(\mathbf{p}_i)} = \operatorname{sign}\!\big(f(\mathbf{p}_i)\big)\cdot\iint |f(x,y)|\,\mathrm{d}x\,\mathrm{d}y$$
  - **两项直接推论**：
    1. 对非负滤波器（`Gaussian`），$w$ 为恒定正常数，在胶片归一化比率 $\frac{\sum w_k L_k}{\sum w_k}$ 中上下完全约消，零额外权重方差；
    2. 对含负旁瓣滤波器（`Mitchell / LanczosSinc`），$|w|$ 幅值依然恒定，落在负旁瓣区的光线返回**负权重 $-|w|$**——在胶片累加中主动从当前像素**减去**距离 $1\sim 2$ 像素外的邻近高亮能量以锐化边缘对比度，代价是蒙特卡洛方差按 $\left(\frac{\iint |f|}{\iint f}\right)^2 > 1$ 轻微放大。

---

## 8.9 直觉盲区与静默缺陷速查表（Intuitive Pitfall & Invariant Audit）

| 故障表象 | 直觉盲区（为什么容易想当然写错） | 核心不变量与源码判据 |
| :--- | :--- | :--- |
| **开启 `ZSobol / Halton` 后间接光噪点反而退化成粗颗粒白噪声** | 在 `if (hitGlass)` 等部分光线才走的条件分支里随手多调了一次 `sampler.Get1D()`，导致同像素不同 `sampleIndex` 后续弹射读取的维度编号错位 | **样本维度对齐铁律**：同一像素内所有样本路径在同一物理决策点（如第 `b` 次直接光采样）必须对应相同的 `dimension` 编号 |
| **自定义置乱版 Halton 序列在所有维度上整体偏向 `0`（画面变暗或偏移）** | 照搬未置乱 `RadicalInverse` 的循环条件 `while (a > 0)`，以为高位整数 `a` 除成 `0` 后就可以停止翻转 | 置乱表可能将数位 `0` 映射为非零数 `perm(0) > 0`；置乱版必须循环至单精度尾数饱和 `1 - (base - 1) * invBaseM == 1` 方可停机 |
| **使用 `ZSobol / Sobol` 设 `SPP = 10` 或 `12` 时降噪效果明显劣于 `8` 和 `16`** | 把低差异二进网当成任意数量都能均匀填格的普通随机数 | 二进 `(0, m, d)`-Net 仅在前缀长度 `N = 2^m` 时恰好填满每一个基本区间；非 2 幂次样本数会留下未配平的残缺区间（源码构造函数显式告警） |
| **自定义高斯重构滤波在细亮线缓慢移动时出现周期性网格明暗闪烁** | 在 `[-r, r]` 截断高斯函数时只写了 `abs(x) <= r ? exp(...) : 0`，忘了高斯在边界 `r` 处仍有非零尾巴 | 必须执行**减基座归零** `max(0, Gaussian(x) - Gaussian(r))`（并在 `Integral()` 中同步减去 `2 * r * expX`），保证截断边界处连续归零 |
| **换用 `LanczosSinc` 或 `Mitchell` 后太阳高光周围出现纯黑死环或后处理 `NaN`** | 默认渲染器输出的线性 RGB 像素值永远非负，后处理直接喂给 `pow(c, 1/2.2)` | 负旁瓣采样在强对比边缘加权求和后完全可能产出**负线性 RGB**；进非线性伽马幂运算或 SDR 量化前必须显式 `max(0, c)` 钳制 |
| **所有渲染输出与参考图相比整体向左上角平移了半个像素** | 以为整数像素 `(i, j)` 的中心就是浮点坐标 `(i, j)`，直接把双边滤波偏移 `fs.p` 加到了 `pPixel` 上 | PBRT 光栅约定像素 `(i, j)` 占据 `[i, i+1) × [j, j+1)`，中心位于 `(i + 0.5, j + 0.5)`，`GetCameraSample` 必须加 `Vector2f(0.5f, 0.5f)` |
