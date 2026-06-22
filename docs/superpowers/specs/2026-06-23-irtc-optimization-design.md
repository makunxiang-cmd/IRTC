# IRTC SP3 — Performance Optimization (2PL EM hotpath)

**日期**: 2026-06-23
**状态**: 设计已批准,待写实现计划
**所属**: 大任务"IRTC 独立化与优化"的第 3 个子项目(SP1 ✅ → SP2 ✅ → **SP3 优化**)

---

## 1. 目标

加速 IRTC 的 MML EM 估计(尤其多维 2PL),降低内存占用,充分利用多核。采用**双模**:
- **精确模式(默认)**:不改估计量(同模型、同似然、同求积),只优化实现;结果与现状在 ~1e-6 内一致,由现有 23 个回归测试兜底。
- **快速模式(可选)**:`control$fast=TRUE` 开启近似算法(求积节点裁剪),提速更大但结果改变,单独论证精度。

---

## 2. 性能画像(优化依据)

在 3 维 2PL(2000 人 × 30 题,15 节点/维 = 3375 节点)上 profile,单次 ~36s:

| 组件 | 占比 | 说明 |
|---|---|---|
| `irtc_calcfx_c`(E 步后验核) | **~80%** | 逐(人×节点)对各题响应概率连乘 |
| `irtc_rcpp_mml_2pl_mstep_item_slopes_suffstat` + 斜率迭代 | ~9% | 2PL 斜率 M 步 |
| `irtc_rcpp_calc_prob` / `irtc_mml_calc_prob` | ~4% | 节点上的项目响应概率 |
| 截距 M 步(R quasi-Newton) | ~3% | |

主战场是 **E 步后验核**。

---

## 3. 并行机制

**`std::thread`**(C++17 标准线程,无新依赖)。本机 macOS clang 的 OpenMP 不可用(已验证 `R CMD config SHLIB_OPENMP_CFLAGS` 失败),故不用 OpenMP;不引入 RcppParallel,与"精简自包含"一致。

- `control$n_threads`:**默认 = 全部核心**(`parallel::detectCores()`);用户可覆盖。
- 工作线程只操作裸 `double*`/`int*` 数组;R 端对象在主线程预分配,**不在子线程调用任何 R API**(allocVector/REAL 等)。
- **确定性**:按"人"分块,每个人的整条连乘由单一线程完成 → 输出每个(人,节点)单元的算术与单线程完全一致,故**结果与线程数无关、可复现**(无跨线程归约)。
- 规模阈值:工作量小(如单维、`nresp*nnodes` 小于阈值)时退回单线程,避免线程开销拖慢小问题(现有 0.48s 单维不回归)。

---

## 4. 优化组件(按画像)

**4.1 E 步后验核 `irtc_calcfx_c`(核心,~80%)**
- 重写循环:把"对题连乘"组织为每个(人,节点)输出单元独立计算,消除原"题在外层累乘"导致的跨题写依赖;把响应索引计算 `resp[...]` 提到内层之外;改善缓存局部性。
- 用 `std::thread` 按人分块并行;主线程预分配结果。
- 保留 `n_threads=1` 的单线程路径(等价、可复现)。

**4.2 2PL 斜率 M 步(~9%)**
- `irtc_rcpp_mml_2pl_mstep_item_slopes_suffstat` 的逐题充分统计相互独立 → 按题并行;减少临时分配。

**4.3 `calc_prob` 概率核(~4%)**
- `irtc_rcpp_calc_prob` / `irtc_mml_calc_prob`:外提分配、减少中间副本。

**4.4 内存(次要)**
- 去掉 E 步 R 包装 `irtc_calc_posterior` 中的冗余拷贝(如 `fx0 <- fx`),复用缓冲、就地计算;降低多维大数组(后验矩阵、rprobs)的峰值与中间副本。

---

## 5. 快速模式(可选,近似)

- `control$fast=TRUE`(默认 FALSE)启用:在 E 步裁剪先验密度可忽略的求积节点(密度 < 阈值的节点跳过),缩小有效节点数。
- **隔离**:快速路径是 E 步/核内的独立分支,默认路径完全不受影响。
- 阈值可经 `control$fast_threshold` 调整(默认给一个保守值)。
- 结果会变 → 单独验证(§6)。

---

## 6. 验证(成功标准)

1. **精确模式不回归**:现有 23 个测试全绿(对 TAM 仍 bit-exact ~1e-6)——证明估计量未变。
2. **并行确定性**:同一数据 `n_threads=1` 与 `n_threads=4` 结果一致(≤ 1e-12);多维 2PL 各一例。
3. **快速模式精度**:新测试断言 `fast=TRUE` 与精确模式的参数差在文档化容差内(如参数 ≤ 1e-2、deviance 相对差 ≤ 1e-3),并报告提速。
4. **基准门槛**:可复现基准脚本 `tools/benchmark.R`,测量精确模式在多维工作量上的多核提速与峰值内存,记录 before/after;目标 4 核上 E 步获得有意义的并行提速(如 3 维例 ≥ 2×)。
5. **R CMD check** 仍 `Status: OK`。

---

## 7. 构建

- `IRTC/src/Makevars`、`Makevars.win`:`CXX_STD = CXX17`;链接 `-pthread`(`PKG_LIBS += -pthread`,`PKG_CXXFLAGS += -pthread`)。
- 无新 R 包依赖(`std::thread` 属标准库)。

---

## 8. 风险与缓解

| 风险 | 级别 | 缓解 |
|---|---|---|
| 子线程误调 R API → 崩溃/未定义 | 高 | 主线程预分配 + 提取裸指针;线程内只碰 POD 数组;代码评审 + valgrind/AddressSanitizer 可选 |
| 小问题线程开销反而变慢 | 中 | 规模阈值,低于阈值单线程 |
| 跨平台 `-pthread`/C++17 | 中 | Makevars 设 `CXX_STD=CXX17` + pthread;Windows 用 `Makevars.win` |
| 浮点不确定性 | 低 | 按人分块,单元算术与单线程一致 → 确定性 |
| 快速模式精度不可控 | 中 | 默认关闭;阈值文档化;专门精度测试 |
| 默认全核在 CI/共享机过度占用 | 低 | 提供 `control$n_threads` 覆盖;文档说明 |

---

## 9. 计划分阶段(每阶段绿)

a. E 步核**单线程**重写(精确、等价)→ b. `std::thread` 并行 + 确定性测试 → c. 2PL 斜率 M 步并行 → d. `calc_prob` + 内存 → e. 可选快速模式 → f. 基准脚本 + 验证 + `R CMD check`。

---

## 10. 交付物

- 多维 2PL EM 显著提速(多核)、内存峰值下降;默认结果与现状 bit-near-exact。
- `control$n_threads`(默认全核)、`control$fast`(默认关)、`control$fast_threshold`。
- 确定性测试、快速模式精度测试、`tools/benchmark.R` 基准与 before/after 记录。
- 23 回归测试全绿、`R CMD check` `Status: OK`、无新依赖。
