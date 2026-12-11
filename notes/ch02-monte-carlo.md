# Ch 02. Monte Carlo Integration — 全章无损高密度笔记

> **核心主线**：所有采样与加权公式均由**期望的线性性**与**概率质量守恒**（$p_y\,\mathrm{d}y = p_x\,\mathrm{d}x$）导出。
> **对应源码**：[util/rng.h](../pbrt-v4/src/pbrt/util/rng.h) · [util/sampling.h](../pbrt-v4/src/pbrt/util/sampling.h)

---

## 2.1 蒙特卡洛基础（Monte Carlo: Basics）

### 1. 高维积分与收敛率
一条弹射 5 次的光路积分涉及 16 个自由度：像素位置 2D + 光圈位置 2D + 时间 1D + 波长 1D + 5 次散射方向 10D。
- **确定性求积（黎曼网格）的维度灾难**：在 $d$ 维空间取 $n$ 个网格点（每维 $n^{1/d}$ 个点），计算量随维度指数爆炸（如 $4^{16} \approx 4.3 \times 10^9$），误差收敛率退化为 $O(n^{-1/d})$。
- **蒙特卡洛积分**：随机采样求均值，无论被积函数维度多高、是否包含阴影硬边界等不连续跳变，**标准差收敛速度恒为 $O(n^{-1/2})$，与维度 $d$ 无关**。
- **代价**：标准差 $\sigma \propto 1/\sqrt{n}$，因此噪点幅度减半需要每像素样本数（`spp`）增加至 **4 倍**。

### 2. 伪随机数发生器 `RNG` 与右开区间保护 `OneMinusEpsilon`
源码位置：[util/rng.h (L30-L136)](../pbrt-v4/src/pbrt/util/rng.h#L30)

- **PCG32 算法**：维护两个 64 位无符号整数状态，单步通过线性同余乘加与高比特随机旋转输出 `uint32_t`；支持 `Advance(delta)` 利用倍增法在 $O(\log \Delta)$ 时间内快进任意步，便于多线程确定性复现。
- **`[0, 1)` 边界截断**（[util/rng.h (L128-L130)](../pbrt-v4/src/pbrt/util/rng.h#L128)）：
  ```cpp
  // float 下 OneMinusEpsilon = 0x1.fffffep-1 (0.99999994f，严格小于 1 的最大单精度浮点数)
  return std::min<float>(OneMinusEpsilon, Uniform<uint32_t>() * 0x1p-32f);
  ```
  `float` 仅有 24 位有效尾数，接近 `0xFFFFFFFF` 的整数乘以 $2^{-32}$ 会向上舍入为 `1.0f`。若 $u = 1.0$，离散索引 `int(u * N)` 会产生下标 `N` 越界，`std::log(1 - u)` 会产生 `-Inf`。因此所有均匀随机数出口均须用 `OneMinusEpsilon` 钳制在严格左闭右开区间 `[0, 1)`。

### 3. PMF、CDF、PDF 与狄拉克 $\delta$ 分布
- **设计意图（Intent）**：渲染器需要用同一套积分框架同时处理三类性质迥异的随机事件——**离散选择**（从 $N$ 盏灯中选一盏）、**连续分布**（在半球无数个方向中选一条光线，单个精确方向的命中概率恒为 `0`，必须改用“单位立体角内的概率密度”度量）以及**奇异脉冲**（点光源或完美镜面把有限能量集中在零体积/单一方向上，需用 $\delta$ 分布统一进连续积分而不必拆分渲染方程）。
- **离散随机变量（PMF）**：各离散取值概率质量满足 $p_i \ge 0$ 且 $\sum_i p_i = 1$。
- **连续随机变量（CDF / PDF）**：
  - **累积分布函数（CDF）**：$P(x) = \Pr\{X \le x\} \in [0, 1]$，单调不减，$P(-\infty)=0,\ P(+\infty)=1$。
  - **概率密度函数（PDF）**：$p(x) = \frac{\mathrm{d}P(x)}{\mathrm{d}x} \ge 0$，满足 $\int_{-\infty}^{+\infty} p(x)\,\mathrm{d}x = 1$，变量落在微元 $[x, x+\mathrm{d}x]$ 的概率为 $p(x)\,\mathrm{d}x$。**注意**：概率不超过 `1`，但密度 $p(x)$ 可以远大于 `1`（例如 `[0, 0.01]` 上的均匀分布 $p(x) = 100$）。
  - **狄拉克 $\delta(x - x_0)$ 分布**：当 $x \neq x_0$ 时为 `0`，且满足筛选性质 $\int \delta(x - x_0) f(x)\,\mathrm{d}x = f(x_0)$。浮点数无法存储无穷密度，代码中通过 `IsDelta` 标志位单独走解析求值分支。

### 4. 期望、方差与 Welford 在线方差算法
- **设计意图（Intent）**：每次采样输出都是随机波动的近似值——**期望 $E[F]$ 用于在数学上判定算法是否收敛到真实物理亮度（检验有无偏差）**，**方差 $V[F]$ 用于定量度量画面噪点强度并指导自适应采样预算分配**。
- **期望**：$E[f(X)] = \int_D f(x) p(x)\,\mathrm{d}x$。核心性质为**无条件线性**：$E[aX + bY] = aE[X] + bE[Y]$（无论 $X, Y$ 是否独立均成立）。
- **方差**：$V[Y] = E[(Y - E[Y])^2] = E[Y^2] - (E[Y])^2$，满足 $V[aY] = a^2 V[Y]$。当 $Y_1, \dots, Y_n$ **相互独立**时方差可加，故独立同分布样本均值 $\bar{Y} = \frac{1}{n}\sum_{i=1}^n Y_i$ 的方差为：
  $$V[\bar{Y}] = \frac{1}{n^2} \cdot n V[Y] = \frac{V[Y]}{n}$$
- **数值稳定实现 `VarianceEstimator`**（[util/sampling.h (L484-L520)](../pbrt-v4/src/pbrt/util/sampling.h#L484)）：为在渲染过程中实时统计单像素噪点方差，不能直接套 `E[Y^2] - E[Y]^2`（均值大、方差小时会因相近大浮点数相减丢失有效数字甚至得出负值）。PBRT 使用 Welford 增量递推（仅累加新样本与当前均值的差值 `delta`），并支持多线程统计块合并 `Merge()`。

### 5. 蒙特卡洛基本估计量、无偏性与一致性
求积分 $I = \int_D f(x)\,\mathrm{d}x$ 时，任选满足“凡 $f(x) \neq 0$ 处必有 $p(x) > 0$”的采样密度 $p(x)$，独立抽取 $X_1, \dots, X_n \sim p(x)$，定义估计量：
$$F_n = \frac{1}{n} \sum_{i=1}^n \frac{f(X_i)}{p(X_i)}$$
- **除以 $p(X_i)$ 的原因**：采样密度更高的区域获得了更多样本，必须按密度反比加权以抵消采样偏置。对其取期望可直接验证：
  $$E[F_n] = \frac{1}{n} \sum_{i=1}^n \int_D \frac{f(x)}{p(x)} p(x)\,\mathrm{d}x = \int_D f(x)\,\mathrm{d}x = I$$
- **无偏（Unbiased）vs 一致（Consistent）**：
  - **无偏**：对任意有限样本数 $n$（含 $n=1$），偏差 $\beta = E[F_n] - I = 0$。多张独立的低采样无偏图像直接求像素平均，严格等价于一张高采样图像。
  - **有偏但一致**：有限 $n$ 下 $\beta \neq 0$，但 $\lim_{n \to \infty} (F_n - I) = 0$（偏差与方差均随 $n \to \infty$ 归零）。
  - **有偏且不一致**：如固定最大弹射深度 `maxDepth` 直接截断而不做补偿，即使 $n \to \infty$ 结果仍系统性偏暗。

---

## 2.2 方差缩减与计算效率（Improving Efficiency）

评估采样算法的综合效率指标为 $\epsilon = \dfrac{1}{V[F] \cdot T}$（$V[F]$ 为方差，$T$ 为运行时间），优化的目标是最小化 $V[F] \cdot T$。

### 2.2.1 分层采样（Stratified Sampling）
- **机制**：将定义域 $[0, 1]^d$ 划分为 $n$ 个体积均为 $1/n$ 的无重叠子区域（Strata），强制每个子区域内独立均匀抽取 1 个样本，避免纯随机采样的局部扎堆与空白。
- **方差收益**：设第 $i$ 个子区域内均值为 $\mu_i$、方差为 $\sigma_i^2$，全局均值为 $\mu$，全方差分解满足：
  $$V[F_{\text{unstrat}}] = \underbrace{\frac{1}{n^2}\sum_{i=1}^n \sigma_i^2}_{V[F_{\text{strat}}]} + \frac{1}{n^2}\sum_{i=1}^n (\mu_i - \mu)^2$$
  分层采样消除了第二项“各子区域落入样本数波动引起的均值差”，因此**方差恒不大于纯随机采样**。
- **高维瓶颈**：$d$ 维空间每维划分 $k$ 段需 $k^d$ 个样本，高维情形需改用第 8 章的低差异序列。

### 2.2.2 重要性采样（Importance Sampling）
单样本估计量方差为：
$$V\left[\frac{f(X)}{p(X)}\right] = \int_D \frac{f^2(x)}{p(x)}\,\mathrm{d}x - I^2$$
- **选型原则**：使 $p(x)$ 的形状尽可能正比于 $|f(x)|$（理想情况 $p(x) = |f(x)| / \int |f(x)|\,\mathrm{d}x$ 且 $f \ge 0$ 时方差为 `0`）。实践中通常令 $p(x)$ 匹配被积函数中可解析积分的主导因子（如余弦项、微表面法线分布或光源亮度分布）。
- **异常亮噪点（Fireflies）成因**：若在 $f(x)$ 较大的区域分配了极小的 $p(x)$（如 $10^{-6}$），一旦偶然命中，比值 $f(X)/p(X)$ 会被放大 $10^6$ 倍，在图像上形成极难靠平均消除的孤立刺眼白点。因此**必须避免在 $f(x)$ 显著非零处令 $p(x) \to 0$**。

### 2.2.3 多重重要性采样（MIS）
源码位置：[util/sampling.h (L68-L77)](../pbrt-v4/src/pbrt/util/sampling.h#L68)

- **问题背景**：直接光照被积函数形如 $h(\omega) = f_r(\omega) L_i(\omega) |\cos\theta|$（材质项 $\times$ 光源项）。近镜面材质配大面积光时仅适合按 BSDF 采样，漫反射材质配极小强光源时仅适合按光源采样。若将两种策略简单取算术平均 $\frac{1}{2}(F_1 + F_2)$，由于方差满足 $V = \frac{1}{4}V_1 + \frac{1}{4}V_2$，任一策略产生极亮噪点都会保留在最终图像中。
- **多样本 MIS 估计量**：从分布 $p_f, p_g$ 分别抽取 $n_f, n_g$ 个样本，引入位置相关的权重函数 $w_f(x), w_g(x)$：
  $$F_{\text{MIS}} = \frac{1}{n_f}\sum_{i=1}^{n_f} w_f(X_i)\frac{h(X_i)}{p_f(X_i)} + \frac{1}{n_g}\sum_{j=1}^{n_g} w_g(Y_j)\frac{h(Y_j)}{p_g(Y_j)}$$
  **无偏条件**：在所有 $h(x) \neq 0$ 处满足 $w_f(x) + w_g(x) = 1$（且当 $p_s(x) = 0$ 时 $w_s(x) = 0$）。
- **启发式权重与源码实现**：
  1. **平衡启发式 `BalanceHeuristic`**（[util/sampling.h (L68-L70)](../pbrt-v4/src/pbrt/util/sampling.h#L68)）：
     $$w_f(x) = \frac{n_f\, p_f(x)}{n_f\, p_f(x) + n_g\, p_g(x)}$$
     代回估计量后分子分母的 $n_f p_f(X_i)$ 抵消，单样本项变为 $\dfrac{h(X_i)}{n_f p_f(X_i) + n_g p_g(X_i)}$。分母成为**所有策略在该点的有效采样密度之和**：即便当前策略 $p_f(X_i)$ 极小，只要另一策略 $p_g(X_i)$ 较大，分母就不会趋近于 `0`，从而消除极亮噪点。
  2. **幂启发式 `PowerHeuristic`（默认指数 $\beta = 2$）**（[util/sampling.h (L72-L77)](../pbrt-v4/src/pbrt/util/sampling.h#L72)）：
     $$w_f(x) = \frac{(n_f\, p_f(x))^2}{(n_f\, p_f(x))^2 + (n_g\, p_g(x))^2}$$
     通过平方进一步压低低密度策略的权重。源码第 74 行包含上溢保护：
     ```cpp
     Float f = nf * fPdf, g = ng * gPdf;
     if (IsInf(Sqr(f))) return 1; // 防止极窄高光 fPdf > 1e19 平方溢出为 Inf，引发 Inf / Inf = NaN
     return Sqr(f) / (Sqr(f) + Sqr(g));
     ```
  3. **单样本模型（One-Sample MIS）**：每次以固定概率 $q_1, q_2$ ($q_1+q_2=1$) 随机选择一种策略采样（如多层复合材质每次抽一个反射层），应用平衡启发式后等价于直接除以混合密度 $p_{\text{mix}}(x) = q_1 p_1(x) + q_2 p_2(x)$。

### 2.2.4 俄罗斯轮盘赌（Russian Roulette）与 2.2.5 分裂（Splitting）
- **俄罗斯轮盘赌**：用于无偏终止长路径递归。给定终止概率 $q \in [0, 1)$ 与终止常数值 $c$（通常取 $c = 0$），抽取 $\xi \sim U[0, 1)$：
  $$F_{\text{RR}} = \begin{cases} c, & \xi < q \quad (\text{终止追踪}) \\ \dfrac{F - q c}{1 - q}, & \xi \ge q \quad (\text{继续追踪并放大权重}) \end{cases}$$
  由 $E[F_{\text{RR}}] = q c + (1 - q)\frac{E[F] - qc}{1 - q} = E[F]$ 知其严格无偏。注意该操作**一定会增大单样本方差**，其收益来自提前跳过低贡献暗路径的求交耗时 $T$；因此仅在路径累积衰减权重已经较低时启用（高能量路径取 $q = 0$）。
- **分裂（Splitting）**：在单条主光线到达高方差节点（如复杂反射面或多光源）时分裂出 $k$ 个子样本（各乘权重 $1/k$），以复用前半段主光线求交结果。

---

## 2.3 逆变换采样（Sampling Using the Inversion Method）

- **设计意图（Intent）**：底层硬件与伪随机数发生器只能生成 `[0, 1)` 上的**均匀**随机数，而重要性采样要求样本按材质或光源的特定曲线 $p(x)$ 分布。逆变换采样提供了一套无废样本（不像拒绝采样那样丢弃不合要求的样本）的确定性映射机制，将单个 `[0, 1)` 均匀输入一对一转换为任意目标分布 $p(x)$ 的样本。
- **基本原理**：若连续随机变量 $X$ 的 CDF 为单调函数 $P(x)$，抽取均匀随机数 $u \sim U[0, 1)$ 并求解反函数 $X = P^{-1}(u)$，则 $\Pr\{X \le x\} = \Pr\{u \le P(x)\} = P(x)$，即 $X$ 严格服从密度 $p(x) = P'(x)$。

### 1. 离散分布采样 `SampleDiscrete` 与段内余量复用 `uRemapped`
源码位置：[util/sampling.h (L79-L113)](../pbrt-v4/src/pbrt/util/sampling.h#L79)

- **区间定位**：给定非负权重 $w_0, \dots, w_{n-1}$ 及总和 $W = \sum w_j$，第 $i$ 项概率为 $w_i / W$。计算 $u' = u \cdot W$（源码 L95 特判 `if (up == sumWeights) up = NextFloatDown(up);` 防浮点舍入越界），定位满足前缀和 $S_i \le u' < S_i + w_i$ 的下标 $i$。少量元素用线性累加；大规模数组用 `PiecewiseConstant1D` 二分查找（$O(\log n)$，[L603-L695](../pbrt-v4/src/pbrt/util/sampling.h#L603)）或附录 A 的 Alias Method（$O(1)$）。
- **段内随机数重映射 `uRemapped`**（[util/sampling.h (L109-L110)](../pbrt-v4/src/pbrt/util/sampling.h#L109)）：
  当确定 $u'$ 落入区间 $[S_i, S_i + w_i)$ 后，其在该区间内的归一化相对偏移：
  $$u_{\text{remapped}} = \min\left(\frac{u' - S_i}{w_i},\ \text{OneMinusEpsilon}\right)$$
  依然是 `[0, 1)` 上统计独立的均匀随机数，可直接用于下一步连续采样。
  - **应用示例 `SampleTent(u, r)`**（[L196-L201](../pbrt-v4/src/pbrt/util/sampling.h#L196)）：帐篷函数在 `[-r, +r]` 上呈对称三角形，中心 `0` 处峰值最高，向两侧端点 `-r, +r` 线性降至 `0`（左半段 `[-r, 0]` 为上升斜线，右半段 `[0, +r]` 为下降斜线，面积各占 `0.5`）。例如输入单个 `u = 0.35`：
    1. `SampleDiscrete({0.5f, 0.5f}, u, nullptr, &u)` 因 `0.35 < 0.5` 返回下标 `0`（选中左半段 `[-r, 0]`），同时将 `u` 原地重映射为段内比例 `(0.35 - 0) / 0.5 = 0.70`；
    2. 随即调用 `-r + r * SampleLinear(0.70, 0, 1)` 在左半段上升斜线上采出具体坐标。
  - **不额外调用随机数生成器的原因**：第 8 章的低差异采样器（如 Halton / Sobol'）为每条光线提供固定下标的样本向量 `(u[0], u[1], u[2], ...)`（下标称为**维度**），要求同一像素的所有光线在相同维度下标上执行同一物理决策以维持均匀分布。若函数内部分支消耗不定数量的随机数，会导致后续所有维度下标错位，且低差异序列在高维下标处均匀性会退化。

### 2. 连续分布三步法与 `sampling.h` 核心一维分布
通用步骤：① 归一化使 $\int p(x)\,\mathrm{d}x = 1$ $\rightarrow$ ② 积分求 $P(x) = \int_{x_{\min}}^x p(t)\,\mathrm{d}t$ $\rightarrow$ ③ 解 $P(x) = u$ 得 $x = P^{-1}(u)$。

#### ① 指数分布与截断指数分布
- **设计意图**：光线在均匀烟雾/介质中传播时，透射能量按比尔定律 $e^{-\sigma_t x}$ 指数衰减；按指数分布采样碰撞距离，可使采样密度精确抵消透射衰减项，消除距离采样方差。
- **无界区间 $[0, +\infty)$**（[util/sampling.h (L217-L230)](../pbrt-v4/src/pbrt/util/sampling.h#L217)）：
  $$p(x) = a e^{-ax} \implies P(x) = 1 - e^{-ax} = u \implies x = -\frac{\ln(1 - u)}{a}$$
  代码中必须写 `std::log(1 - u)` 而非 `std::log(u)`：因 $u \in [0, 1)$ 包含 `0`（`log(0) = -Inf`），而 $1 - u \in (0, 1]$ 恒为正。
- **有界区间 $[0, x_{\max}]$** `SampleTrimmedExponential`（[L442-L457](../pbrt-v4/src/pbrt/util/sampling.h#L442)）：当介质被几何包围盒截断在有限线段 $[0, x_{\max}]$ 内时，若仍用无界指数采样会有大量样本飞出边界浪费；在有限区间重新归一化即可保证样本 100% 落在有效段内：
  $$x = -\frac{\ln\big(1 - u(1 - e^{-c x_{\max}})\big)}{c}$$

#### ② 线性（梯形）分布 `SampleLinear`
- **设计意图**：对平滑变化的表格数据、双线性纹理像素或三角形滤波核采样时，分段常数近似会产生阶梯误差；用端点线性插值的梯形分布可直接对一阶斜率做精确重要性采样。
- **源码**：[util/sampling.h (L115-L132)](../pbrt-v4/src/pbrt/util/sampling.h#L115)
- **推导**：区间 $[0, 1]$ 两端非负高度为 $a, b$，线性插值为 $(1-x)a + xb$，除以面积 $(a+b)/2$ 归一化并积分：
  $$p(x) = \frac{2\big((1-x)a + xb\big)}{a + b} \implies P(x) = \frac{x\big(a(2-x) + bx\big)}{a + b} = u$$
- **数值处理**：常规二次方程求根公式 $x = \frac{-a + \sqrt{(1-u)a^2 + ub^2}}{b - a}$ 在 $a = b$ 时分母为 `0`（产生 `0/0 = NaN`），在 $a \approx b$ 时有效数字严重抵消。源码将分子分母同乘 $(a + \sqrt{\dots})$ 有理化，约去 $(b - a)$：
  $$x = \frac{u(a + b)}{a + \sqrt{(1 - u)a^2 + u b^2}}$$
  该式在 $a = b$ 时自然退化为 $x = u$，仅需特判 `u == 0 && a == 0` 返回 `0`。

#### ③ 逻辑斯蒂分布 `SampleLogistic`
- **设计意图**：毛发纤维粗糙散射需要钟形对称分布，但高斯分布没有初等解析 CDF 与反函数，在有限角度区间 $[-\pi, \pi]$ 内做截断归一化采样开销大；逻辑斯蒂分布形态近似高斯，且具备极简的解析 CDF 与反函数，支持零代价区间截断采样。
- **源码**：[util/sampling.h (L251-L285)](../pbrt-v4/src/pbrt/util/sampling.h#L251)
- **公式**：
  $$p(x) = \frac{e^{-|x|/s}}{s\,(1 + e^{-|x|/s})^2}, \quad P(x) = \frac{1}{1 + e^{-x/s}} = u \implies x = -s \ln\left(\frac{1}{u} - 1\right)$$
- **通用区间截断法 `SampleTrimmedLogistic`**：限制在 $[a, b]$ 内采样时，只需将 $u$ 线性映射至 $u' = \text{Lerp}(u, P(a), P(b))$ 后代入原反函数 $P^{-1}(u')$，最后 `Clamp(x, a, b)` 防护边界舍入误差。

#### ④ 正态分布 `SampleNormal` 与无解析反函数数值求逆
- **正态分布**（[L232-L249](../pbrt-v4/src/pbrt/util/sampling.h#L232)）：单变量依赖多项式逼近逆误差函数 `ErfInv(2*u - 1)`；双独立正态变量使用 Box–Muller 极坐标变换 `SampleTwoNormal` 一次生成。
- **数值求逆**（如 `SampleSmoothStep` [L287-L303](../pbrt-v4/src/pbrt/util/sampling.h#L287)）：当 $P(x)$ 无解析反函数时，利用 $P(x)$ 单调且导数即为 $p(x)$ 的性质，调用带二分夹逼保护的牛顿迭代 `NewtonBisection` 求解 $P(x) - u = 0$。

---

## 2.4 分布间变换与多维几何采样（Transforming between Distributions）

### 2.4.1 变量替换与 Jacobian 行列式
- **设计意图（Intent）**：渲染方程是在**立体角 $\mathrm{d}\omega$** 上积分的，但实际采样往往发生在其他参数空间（如在三角形光源**面积 $\mathrm{d}A$** 上选点、或在环境贴图**球坐标 $(\theta, \phi)$** 上选像素）。同一分布在不同坐标系下的“单位微元密度”并不相等（例如 $(\theta, \phi)$ 均匀网格在球面两极会被挤压成极高密度）；若不把采样空间的 PDF 换算到积分所在的测度空间就直接相除，会导致严重的能量偏差（如两极发黑、斜角过亮、距离衰减错误）。
- **推导原理**：设一对一可逆映射 $\mathbf{y} = T(\mathbf{x})$ 将原空间微元 $\mathrm{d}V_x$ 映射为目标空间微元 $\mathrm{d}V_y$。由同一对应微元内的**概率质量守恒**：
$$p_y(\mathbf{y})\,\mathrm{d}V_y = p_x(\mathbf{x})\,\mathrm{d}V_x \implies p_y(\mathbf{y}) = p_x(\mathbf{x}) \frac{\mathrm{d}V_x}{\mathrm{d}V_y} = \frac{p_x(\mathbf{x})}{|\det J_T(\mathbf{x})|}$$
其中雅可比行列式绝对值 $|\det J_T(\mathbf{x})| = \mathrm{d}V_y / \mathrm{d}V_x$ 即微元面积或体积的局部缩放比。

**渲染中最核心的三个几何测度换算**：
1. **平面极坐标 $(r, \theta) \leftrightarrow$ 直角坐标 $(x, y)$**：
   $\mathrm{d}x\,\mathrm{d}y = r\,\mathrm{d}r\,\mathrm{d}\theta \implies p(r, \theta) = r\, p(x, y)$。
2. **球坐标 $(\theta, \phi) \leftrightarrow$ 单位球面立体角 $\omega$**（$\theta$ 为天顶角，$\phi$ 为方位角）：
   纬度圈半径为 $\sin\theta$，故立体角微元 $\mathrm{d}\omega = \sin\theta\,\mathrm{d}\theta\,\mathrm{d}\phi$。代入 $p(\theta, \phi)\,\mathrm{d}\theta\,\mathrm{d}\phi = p(\omega)\,\mathrm{d}\omega$ 得：
   $$p(\theta, \phi) = \sin\theta\, p(\omega) \iff p(\omega) = \frac{p(\theta, \phi)}{\sin\theta}$$
3. **光源表面积 $\mathrm{d}A \leftrightarrow$ 接收点立体角 $\mathrm{d}\omega$**（两点间距 $r$，连线与光源表面法线夹角 $\theta_{\text{light}}$）：
   $$\mathrm{d}\omega = \frac{\mathrm{d}A\,|\cos\theta_{\text{light}}|}{r^2} \implies p(\omega) = p(A) \cdot \frac{r^2}{|\cos\theta_{\text{light}}|}$$

---

### 2.4.2 多维采样（边缘-条件分解）与六种常用几何分布

#### 1. 边缘-条件分布法（Marginal-Conditional Method）
对不可分离的二维联合密度 $p(x, y)$（如双线性面片 `SampleBilinear` [L146-L156](../pbrt-v4/src/pbrt/util/sampling.h#L146) 与二维环境贴图 `PiecewiseConstant2D` [L698-L780](../pbrt-v4/src/pbrt/util/sampling.h#L698)）：
1. 积分消去 $x$ 得边缘密度 $p_y(y) = \int p(x, y)\,\mathrm{d}x$，用 $u_1$ 逆变换采出纵坐标 $y$；
2. 给定 $y$，按条件密度 $p(x \mid y) = p(x, y) / p_y(y)$ 用 $u_0$ 逆变换采出横坐标 $x$。联合密度为 $p_y(y) p(x \mid y) = p(x, y)$。

#### 2. 六种基础几何采样函数
- **① 单位圆盘均匀采样**（目标密度 $p(x, y) = 1/\pi$）：
  - **极坐标法 `SampleUniformDiskPolar`**（[L311-L315](../pbrt-v4/src/pbrt/util/sampling.h#L311)）：$p(r, \theta) = r/\pi \implies$ 边缘密度 $p(r) = 2r \implies P(r) = r^2 = u_0 \implies r = \sqrt{u_0},\ \theta = 2\pi u_1$（若漏去根号直接取 $r = u_0$ 会导致样本向圆心聚集）。
  - **Shirley–Chiu 同心映射 `SampleUniformDiskConcentric`**（[L325-L341](../pbrt-v4/src/pbrt/util/sampling.h#L325)）：极坐标法将底边 $u_0 = 0$ 整条线段坍缩为圆心一点，严重拉长分层网格；同心映射将 $[0,1]^2$ 移至 $[-1,1]^2$（特判原点 `{0,0}` 防除零）并按对角线分为 4 个三角形扇区（如 $|u_x| > |u_y|$ 时取 $r = u_x,\ \theta = \frac{\pi}{4}\frac{u_y}{u_x}$），将同心方框低失真地映射为同心圆环，保持输入样本的空间邻近性。
- **② 单位半球均匀采样 `SampleUniformHemisphere`**（[L373-L382](../pbrt-v4/src/pbrt/util/sampling.h#L373)）：
  总立体角 $2\pi \implies p(\omega) = \frac{1}{2\pi} \implies p(\theta, \phi) = \frac{\sin\theta}{2\pi} \implies p(\theta) = \sin\theta \implies z = \cos\theta = 1 - u_0$（同分布简化为 `z = u[0]`），水平半径 $r = \text{SafeSqrt}(1 - z^2)$（内部做 `max(0, ...)` 防浮点负值开方产生 `NaN`），$\phi = 2\pi u_1$。
- **③ 单位整球均匀采样 `SampleUniformSphere`**（[L391-L400](../pbrt-v4/src/pbrt/util/sampling.h#L391)）：
  总立体角 $4\pi \implies p(\omega) = \frac{1}{4\pi}$，将 $z = \cos\theta$ 范围扩展至 $[-1, 1]$ 得 $z = 1 - 2u_0$，其余同半球。
- **④ 余弦加权半球采样 `SampleCosineHemisphere`**（[L409-L417](../pbrt-v4/src/pbrt/util/sampling.h#L409)）：
  用于匹配表面反射积分中的 $\cos\theta$ 因子，归一化密度为 $p(\omega) = \frac{\cos\theta}{\pi}$。采用 **Malley 投影法**：先由 `SampleUniformDiskConcentric(u)` 在底面圆盘均匀采点 $(x, y)$（$p(x,y) = 1/\pi$），再竖直投影至球壳取 $z = \text{SafeSqrt}(1 - x^2 - y^2)$。因球面微元 $\mathrm{d}\omega$ 在底面的垂直投影面积恰为 $\mathrm{d}x\,\mathrm{d}y = \cos\theta\,\mathrm{d}\omega$，由 $p(\omega)\,\mathrm{d}\omega = p(x,y)\,\mathrm{d}x\,\mathrm{d}y$ 直接导出 $p(\omega) = \frac{\cos\theta}{\pi}$。
- **⑤ 圆锥均匀采样 `SampleUniformCone`**（[L423-L432](../pbrt-v4/src/pbrt/util/sampling.h#L423)）：
  在最大半张角 $\theta_{\max}$ 内令 $\cos\theta = (1 - u_0) + u_0\cos\theta_{\max}$ 均匀插值，立体角面积为 $2\pi(1 - \cos\theta_{\max})$，故 $p(\omega) = \frac{1}{2\pi(1 - \cos\theta_{\max})}$。
- **⑥ 三角形均匀重心坐标采样 `SampleUniformTriangle`**（[L173-L183](../pbrt-v4/src/pbrt/util/sampling.h#L173)）：
  PBRT v4 弃用了需要开根号且坍缩顶边的传统公式，改用 Heitz (2019) 对角线线性折叠映射：当 $u_0 < u_1$ 时取 $b_0 = u_0/2,\ b_1 = u_1 - b_0$（反之对称），返回重心坐标 $\{b_0, b_1, 1 - b_0 - b_1\}$，无 `sqrt` 开销且保持网格均匀性；映射到面积为 $A$ 的三角形后 $p(A) = 1/A$。

*(注：`sampling.h` 为上述所有采样函数均配备了逆映射 `InvertXxxSample`，用于由采样结果反推输入随机数 $u$，供双向传输路径重映射与双射一致性单元测试使用。)*

---

## 本章核心检查点

- [x] 蒙特卡洛收敛率 $O(n^{-1/2})$ 与维度无关的原理及 `spp` 翻 4 倍降一半噪点的定量关系。
- [x] `OneMinusEpsilon`、Welford 方差递推、`SampleLinear` 分子有理化、`PowerHeuristic` 平方上溢特判各自的数值防护目标。
- [x] MIS 平衡/幂启发式通过分母合并采样密度消除极亮噪点的机制，以及俄罗斯轮盘赌对“方差 $V$ vs 耗时 $T$”的权衡。
- [x] `SampleDiscrete` 的 `uRemapped` 复用机制与低差异采样器维度对齐要求。
- [x] 利用概率质量守恒 $p_y\,\mathrm{d}V_y = p_x\,\mathrm{d}V_x$ 推导极坐标、球坐标立体角（$\sin\theta$）、面光源转立体角（$r^2/|\cos\theta|$）及六种基础几何采样。
