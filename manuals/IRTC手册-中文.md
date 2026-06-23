# IRTC 使用手册（中文）

**项目能量条估计的 R 包 · 面向零基础新用户**

IRTC 是一个**自包含的项目反应理论（IRT）边际极大似然（MML）估计**R 包，从 TAM 包提取并重构而来。它能估计单维 / 多维的 Rasch、偏序（PCM）、评定量表（RSM）、2PL、广义偏序（GPCM）模型，支持潜在回归、多组、个案权重，并内置一个并行的**流式估计引擎**与**受控精度**加速模式，可在普通笔记本上标定百万级被试。

> 本手册包含六部分：① 快速上手 ② 全量函数使用说明 ③ 数学定义与原理 ④ 全量报错解决手册 ⑤ 推荐文献与书目 ⑥ 开发历史。

---

## 目录

1. [快速上手指南](#1-快速上手指南)
2. [全量函数使用说明](#2-全量函数使用说明)
3. [数学定义与原理指南](#3-数学定义与原理指南)
4. [全量报错解决手册](#4-全量报错解决手册)
5. [推荐参考文献与书目](#5-推荐参考文献与书目)
6. [程序开发历史简要流程](#6-程序开发历史简要流程)

---

# 1. 快速上手指南

## 1.1 IRT 是什么（一分钟版）

项目反应理论用一个**潜在能力** θ 解释被试在题目上的作答。最简单的 Rasch 模型：

> 答对第 j 题的概率 = `1 / (1 + exp(-(θ - b_j)))`

θ 越高、题目难度 b_j 越低，答对概率越大。IRTC 的任务就是：给定一张「人 × 题」的作答矩阵，**反推**出每道题的参数（难度、区分度）和每个人的能力分布。

## 1.2 安装

```r
# 从源码安装（包含 C++，需要编译器）
install.packages("path/to/IRTC_0.1.0.tar.gz", repos = NULL, type = "source")
library(IRTC)
```

## 1.3 第一个例子：Rasch 模型（5 行）

```r
library(IRTC)
data(data.sim.rasch)                    # 自带模拟数据：2000 人 × 40 题，0/1 作答
mod <- irtc.mml(resp = data.sim.rasch)  # 估计 1PL/Rasch（默认）
summary(mod)                            # 看结果：题目参数、能力方差、信息准则
```

`summary()` 会打印：每题的难度估计、潜在能力的方差、对数似然、AIC/BIC。

## 1.4 第二个例子：2PL（带区分度）

```r
mod2 <- irtc.mml.2pl(resp = data.sim.rasch, irtmodel = "2PL")
summary(mod2)        # 这次每题多了一个区分度 a_j
```

## 1.5 第三个例子：多维 + GPCM（多级计分）

```r
data(data.gpcm)                          # 多级计分数据
# Q 矩阵：每题载荷在哪个维度上（这里都在第 1 维 = 单维）
Q <- matrix(1, nrow = ncol(data.gpcm), ncol = 1)
mod3 <- irtc.mml.2pl(resp = data.gpcm, irtmodel = "GPCM", Q = Q)
summary(mod3)
```

## 1.6 看结果的标准动作

```r
mod$xsi          # 题目参数（截距/难度）表
mod$person       # 每个人的能力点估计（EAP）
mod$variance     # 潜在能力的（协）方差
logLik(mod)      # 对数似然
anova(mod, mod2) # 两个嵌套模型的似然比检验
```

## 1.7 提速：大数据用流式引擎

数据很大（很多人、多维、简单结构）时，让引擎自动选最快的路径，并可开启近似加速：

```r
mod_fast <- irtc.mml.2pl(
  resp = big_resp, irtmodel = "GPCM", Q = Qmatrix,
  method = "auto",                                    # 自动选 grid / streaming
  control = list(fast = TRUE, mass_budget = 1e-3)     # 受控精度加速
)
mod_fast$routing            # 看用了哪个引擎、为什么
mod_fast$accuracy_report    # 看近似带来的实测误差（met=TRUE 表示在容差内）
```

---

# 2. 全量函数使用说明

IRTC 对外导出 **2 个估计函数** 和 **4 个 S3 方法**。

## 2.1 `irtc.mml()` —— 固定斜率模型（Rasch / PCM / RSM）

**用途**：估计斜率固定为 1 的模型族（1PL/Rasch、偏序 PCM、评定量表 RSM），单维或多维。

**核心参数**（节选最常用的）：

| 参数 | 含义 | 默认 |
|---|---|---|
| `resp` | 作答矩阵或数据框（人 × 题），`NA` 表示缺失 | 必填 |
| `irtmodel` | `"1PL"`/`"PCM"`/`"PCM2"`/`"RSM"` | `"1PL"` |
| `Q` | 载荷（Q）矩阵：题 × 维，指明每题载荷在哪些维度 | `NULL`（单维） |
| `ndim` | 维度数（不给 Q 时用） | `1` |
| `Y` | 潜在回归的协变量矩阵（人 × 协变量） | `NULL` |
| `group` | 多组的分组向量（长度 = 人数） | `NULL` |
| `pweights` | 个案权重（长度 = 人数，非负） | `NULL` |
| `xsi.fixed` | 固定部分题目参数（矩阵：参数下标、固定值） | `NULL` |
| `variance.fixed` | 固定（协）方差元素 | `NULL` |
| `est.variance` | 是否估计方差 | `TRUE` |
| `pid` | 个案 ID | `NULL` |
| `verbose` | 是否打印迭代进度 | `TRUE` |
| `control` | 控制参数列表（见 2.4） | `list()` |

**返回**：`irtc` 类对象，含 `xsi`（题目参数）、`person`（个人 EAP）、`variance`、`beta`（回归系数）、`ic`（AIC/BIC 等）、`deviance` 等。

**例**：
```r
# 多维 PCM：8 题，前 4 题载第 1 维，后 4 题载第 2 维
Q <- cbind(c(1,1,1,1,0,0,0,0), c(0,0,0,0,1,1,1,1))
m <- irtc.mml(resp = dat, irtmodel = "PCM", Q = Q)

# 潜在回归：用协变量 X 预测能力
m <- irtc.mml(resp = dat, Y = cbind(1, X))

# 个案权重
m <- irtc.mml(resp = dat, pweights = w)
```

## 2.2 `irtc.mml.2pl()` —— 含区分度模型（2PL / GPCM）

**用途**：估计带可估斜率（区分度）的模型：2PL、GPCM 及其变体（GPCM.design、2PL.groups、GPCM.groups）。**这是大数据流式引擎的入口。**

**在 2.1 参数基础上新增/重点**：

| 参数 | 含义 | 默认 |
|---|---|---|
| `irtmodel` | `"2PL"`/`"GPCM"`/`"GPCM.design"`/`"2PL.groups"`/`"GPCM.groups"` | `"2PL"` |
| `method` | 估计引擎：`"auto"`/`"grid"`/`"streaming"` | `"auto"` |
| `est.slopegroups` | 斜率分组（同组共享区分度） | `NULL` |
| `E` | 斜率的设计矩阵（GPCM.design） | `NULL` |
| `control` | 见 2.4，**流式/加速参数都在这里** | `list()` |

**`method` 三种引擎**：
- `"grid"`：标准全网格积分，任何受支持模型都能用，结果稳定。
- `"streaming"`：维度因子化流式引擎，适合**大型、题间多维（简单结构）、2PL/GPCM**，内存有界；支持协变量/组/权重；遇到不支持的模型会报错。
- `"auto"`（默认）：按 `(人数, 题数, 维度, 节点数, 唯一协变量模式数)` 预测哪种更快并自动选择；结果对象里有 `$routing` 说明所选引擎与理由。

**例**：
```r
# 自动路由（推荐）
m <- irtc.mml.2pl(resp = dat, irtmodel = "GPCM", Q = Q)        # method="auto"
m$routing                                                       # 看选了哪个引擎

# 强制流式 + 多组（每组各自协方差，题目参数共享）
m <- irtc.mml.2pl(resp = dat, irtmodel = "2PL", Q = Q,
                  group = grp, method = "streaming")
m$variance      # 多组时是一个列表：每组一个协方差矩阵
m$gmean         # 各组的能力均值（参照组固定为 0）
```

## 2.3 S3 方法

| 方法 | 作用 | 例 |
|---|---|---|
| `summary(obj)` | 打印题目参数、方差、信息准则的可读摘要 | `summary(mod)` |
| `print(obj)` | 简要打印对象 | `print(mod)` 或直接 `mod` |
| `logLik(obj)` | 取对数似然（含自由度），可用于 `AIC()`/`BIC()` | `logLik(mod)` |
| `anova(obj1, obj2)` | 两个嵌套模型的似然比检验 | `anova(m1, m2)` |

## 2.4 `control` 控制参数全清单

`control` 是一个列表，用于微调估计。常用项：

| 项 | 含义 | 默认 |
|---|---|---|
| `nodes` | 每维积分节点（向量） | `seq(-6,6,len=21)` |
| `maxiter` | 最大 EM 迭代次数 | `1000` |
| `conv` | 参数收敛阈值 | `1e-4` |
| `convD` | 偏差（deviance）收敛阈值 | `1e-3` |
| `Msteps` | 每个 M 步的内层迭代数 | `4` |
| `acceleration` | EM 加速：`"none"`/`"squarem"`/`"Ramsay"`/`"Yu"` | `"none"` |
| `progress`/`verbose` | 是否打印进度 | `TRUE` |
| `ridge` | 协方差岭正则（数值稳定） | `0` |
| **`n_threads`** | 并行线程数（流式 E 步 / 斜率 M 步） | 全部核心 |
| **`fast`** | 是否启用近似加速（节点剪枝） | `FALSE` |
| **`mass_budget`** | 受控精度的质量预算 ε（剪枝预算，**非保证误差**） | `1e-3` |
| **`verify`** | 加速后的核查：`"stratified"`/`"random"`/`FALSE` | `"stratified"` |
| `verify_n` | 核查子样本人数 | `3000` |
| `verify_seed` | 核查抽样随机种子（保证可复现） | `1` |
| `refine` | 若核查未达标，自动收紧 ε 重拟合 | `FALSE` |
| `tol_deviance`/`tol_eap`/`tol_moment`/`tol_par` | 各指标的核查容差 | 见手册 §3.6 |
| **`reg`** | 统计正则（流式）：`slope_penalty`、`slope_max`、`sigma_shrink`、`sigma_shrink_pooled` | 关 |
| `group_structure` | 多组协方差结构：`"full"`（各组独立）/`"mean"`（共享协方差、仅放开组均值） | `"full"` |

**加速 + 核查的标准用法**：
```r
m <- irtc.mml.2pl(resp = dat, irtmodel = "GPCM", Q = Q,
       control = list(fast = TRUE, mass_budget = 1e-3,
                      verify = "stratified", verify_n = 3000, refine = TRUE))
m$accuracy_report$met         # TRUE = 实测误差在容差内，可放心用
m$accuracy_report$eap_abs     # EAP 误差的 中位数/95%分位/最大值
```

---

# 3. 数学定义与原理指南

## 3.1 测量模型

记被试 p 的潜在能力为 D 维向量 **θ**_p，题目 j 载荷在维度 d(j)（简单结构）。

**Rasch / 1PL（二分）**：
> P(X_pj = 1 | θ) = exp(θ_{d(j)} − b_j) / (1 + exp(θ_{d(j)} − b_j))

**2PL（二分，带区分度 a_j）**：
> P(X_pj = 1 | θ) = exp(a_j(θ_{d(j)} − b_j)) / (1 + exp(a_j(θ_{d(j)} − b_j)))

**GPCM（K 级，类别 k = 0,…,K−1）**：令累积阈值 `cb_k = Σ_{m≤k} b_{jm}`、`η_k = a_j(k·θ_{d(j)} − cb_k)`，则
> P(X_pj = k | θ) = exp(η_k) / Σ_{m} exp(η_m)

PCM 是 a_j ≡ 1 的 GPCM；RSM 是阈值结构跨题共享的 PCM。

## 3.2 潜在分布与潜在回归

潜在能力服从多元正态先验：
> **θ**_p ~ N(**Y**_p **β**, **Σ**)

- 无协变量时 **Y**_p **β** = 0（均值为零）。
- **潜在回归**：协变量 **Y**_p 通过回归系数 **β** 预测能力均值。
- **多组**：每组 g 有各自的均值与协方差 **Σ**_g（题目参数跨组共享，作为锚定）。

## 3.3 边际极大似然（MML）

把潜在能力**积分掉**，得到被试 p 的边际似然：
> L_p = ∫ [∏_j P(X_pj | θ)] · φ(θ; **Y**_p **β**, **Σ**) dθ

总对数似然 = Σ_p w_p log L_p（w_p 为个案权重）。直接最大化困难，故用 EM。

## 3.4 EM 算法（Bock–Aitkin）

- **E 步**：在积分节点网格上算每个被试的后验分布，累加成「期望的题目–类别计数」`n_{jk}(θ)` 与潜在分布的充分统计（一阶、二阶矩）。
- **M 步**：给定期望计数，分别更新
  - 题目参数（IRTC 用**解析梯度 + 观测海森**的安全化牛顿 + 线搜索，必要时 BFGS 兜底）；
  - 回归系数 **β**（加权最小二乘 / QR 解，自动检测共线协变量）；
  - 协方差 **Σ**（由**完整后验二阶矩**得到，而非把 EAP 当观测值——后者会系统性低估方差）。
- 交替迭代至 deviance 收敛。可选 **SQUAREM** 加速（用连续三次迭代外推，单调性兜底）。

## 3.5 多维与维度灾难；流式引擎

D 维全网格有 `Q^D` 个节点（Q 为每维节点数），随维度指数爆炸。对**题间多维（简单结构）**，似然按维因子化：每维只需一维似然 `L_d(θ_d)`。IRTC 的**流式 E 步**：

- 先算每维似然（成本 ~ N·I·Q）；
- 再在 `Q^D` 网格上做联合散射，把后验散射到 D 个一维边际与 Σ 的矩上，**逐人流式累加**（内存与 N 基本无关）。

代价模型（每迭代）：`t_grid ∝ N·I·Q^D` vs `t_stream ∝ N·I·Q + N·Q^D·D`。`auto` 路由按预测时间（不是按内存）选引擎。

## 3.6 受控精度加速（流式 `fast` 模式）

全 `Q^D` 网格仍可能过大。`fast` 模式按**质量预算 ε**（`mass_budget`）剪枝节点：

- **重要性 = 先验质量 + 样本后验质量**：只按先验剪会丢掉「先验小但对极端被试似然高」的节点，故结合一个代表性子样本的后验占用来保护极端被试。
- **逐 (协变量, 组) 模式各保留 ≥ 1−ε 的质量，再取并集**：避免人数少但分布特殊的小组被大组淹没。
- 前几轮 burn-in 用全网格，之后每迭代按当前分布重算保留集。

**ε 不是保证误差**，只是被丢弃的质量预算。真正的保证来自**分层实测核查**：在最终参数下，用**全网格 vs 剪枝网格**对一个分层子样本（普通、小组、高权重、极端答题者、高缺失）各做一次 E 步，报告

> deviance 相对误差、EAP 绝对误差、后验矩误差、走一次 M 步的参数变化

的**中位数 / 95% 分位 / 最大值**，并对各自容差 `tol_*` 给出 `met` 判定（四项的 95% 分位全部达标才算通过），不达标则 `warning`；`refine=TRUE` 会收紧 ε **重新拟合**直至达标。

## 3.7 模型识别（约定）

- **尺度**：潜在协方差对角线固定为 1（`diag(Σ)=1`），相关结构自由。
- **位置**：含截距的回归把参照组截距固定为 0；多组时参照组为 N(0, 相关阵)，其余组的均值与方差自由。
- 题目参数跨组共享，是多组识别的支柱。

## 3.8 信息准则

`AIC = -2·logL + 2·p`，`BIC = -2·logL + p·log(N_eff)`，p 为自由参数个数；带权重时 N_eff 为 Kish 有效样本量 `(Σw)²/Σw²`。

---

# 4. 全量报错解决手册

下表覆盖 IRTC 主动抛出的报错/警告，以及 IRT 估计常见的疑难。**左列是你会看到的信息（或现象），右列是原因与解决。**

## 4.1 输入与参数类

| 信息 / 现象 | 原因与解决 |
|---|---|
| `pweights must be non-negative, finite, length N, not all zero.` | 权重非法。检查 `pweights` 长度 = 人数、无负值/NA、不全为零。 |
| `Y contains missing values; resolve them before estimation.` | 协变量 `Y` 有 `NA`。先用插补或删除处理缺失，再估计（IRTC 不静默处理协变量缺失）。 |
| `group contains missing values; resolve them before estimation.` | 分组向量有 `NA`。补全分组或剔除这些人。 |
| `pweights contains missing values; resolve them before estimation.` | 权重含 `NA`。同上处理。 |
| `extreme case weights (max/mean > 50).`（警告） | 权重极端不均，少数高权重个体可能主导结果。检查权重是否正确；必要时截断（winsorize）极端权重。结果仍会给出，但要谨慎。 |
| `collinear covariates (columns ...) are not identified.`（警告） | `Y` 里有共线列（如重复列或可线性表出）。该列系数不可识别、被置零。删除冗余协变量。 |

## 4.2 引擎与路由类

| 信息 / 现象 | 原因与解决 |
|---|---|
| `method='streaming' unsupported for this model (within-item / non-simple structure); use method='grid'.` | 流式引擎只支持题间多维（每题载一维）的 2PL/GPCM。你的模型是题内多维或非简单结构。改用 `method="grid"`，或调整 Q 矩阵为简单结构。 |
| `Multiple group estimation is not (yet) supported for ...`（grid 路径） | grid 引擎不支持**多维多组**。改用流式引擎：`method="streaming"`（它支持多维多组），或减为单维。 |
| `auto` 选了 grid 但你觉得该用 streaming | 看 `$routing$reason`。路由按**预测速度**选，不是按内存。若你确知 streaming 更优，强制 `method="streaming"`。 |
| 加速后 `accuracy verification did not meet tolerance; see accuracy_report.`（警告） | 剪枝过激，实测误差超容差。处理：① 调小 `mass_budget`（如 1e-4）；② 设 `refine=TRUE` 自动收紧重拟合；③ 看 `accuracy_report` 哪个指标/分位超标。 |
| `fast mode kept >70% of nodes; speed benefit is limited.`（提示） | 数据/维度下剪枝省不了多少，近似收益小却仍承担风险。建议直接关 `fast`（用精确全网格）。 |

## 4.3 数值与收敛类

| 信息 / 现象 | 原因与解决 |
|---|---|
| 不收敛 / 达到 `maxiter` 仍未停 | ① 增大 `control$maxiter`；② 开 `control$acceleration="squarem"` 加速；③ 数据信息不足（题少、人少、维度高）导致弱可识别——简化模型或加题。 |
| 协方差矩阵奇异 / 非正定 | 流式引擎已做最近正定投影；若仍异常：① 加 `control$ridge`（小岭）；② 多组小样本组用 `reg = list(sigma_shrink_pooled = 0.3)` 向池化结构收缩；③ 检查是否某维无题载荷。 |
| 区分度 a 估计跑飞（极大） | 近乎完美区分的题（数据分离）。用 `reg = list(slope_max = 6)` 设上限或 `slope_penalty` 加惩罚（流式 Layer B 正则，会改变目标，已标注）。 |
| 某类别从未被选 → 估计退化 | GPCM 中某个类别零计数，阈值不可识别。合并该类别或检查计分；流式引擎有数值护栏不至于崩。 |
| 多维相关能力对真值相关只有中等 | 这是**数据本身的可识别性**，不是 bug（grid/TAM 同样如此）。判断标准是「流式 ≈ grid」，而非「贴近真值」。 |
| 结果随线程数有 ~1e-8 抖动 | 流式内核按人分块后跨线程归约，浮点求和顺序依赖线程数。固定 `n_threads` 可逐位复现；要跨线程逐位一致就用 `method="grid"`。 |

## 4.4 安装与编译类

| 信息 / 现象 | 原因与解决 |
|---|---|
| 安装时编译报错 | 缺 C++ 工具链：macOS 装 `xcode-select --install`；Windows 装 Rtools；Linux 装 `r-base-dev`。 |
| `CXX_STD`/C++17 相关错误 | 升级 R（≥ 3.5）与编译器；本包要求 C++17。 |
| 找不到 `RcppArmadillo` | `install.packages(c("Rcpp","RcppArmadillo"))` 后重装。 |

---

# 5. 推荐参考文献与书目

**奠基与方法**
- Lord, F. M. (1980). *Applications of Item Response Theory to Practical Testing Problems.* Erlbaum.
- Rasch, G. (1960). *Probabilistic Models for Some Intelligence and Attainment Tests.* Danish Institute for Educational Research.
- Birnbaum, A. (1968). Some latent trait models and their use in inferring an examinee's ability. In Lord & Novick (Eds.), *Statistical Theories of Mental Test Scores.* Addison-Wesley.（2PL/3PL）
- Masters, G. N. (1982). A Rasch model for partial credit scoring. *Psychometrika, 47*, 149–174.（PCM）
- Andrich, D. (1978). A rating formulation for ordered response categories. *Psychometrika, 43*, 561–573.（RSM）
- Muraki, E. (1992). A generalized partial credit model. *Applied Psychological Measurement, 16*, 159–176.（GPCM）

**估计（MML / EM / 多维）**
- Bock, R. D., & Aitkin, M. (1981). Marginal maximum likelihood estimation of item parameters. *Psychometrika, 46*, 443–459.（MML/EM 的基石）
- Adams, R. J., Wilson, M., & Wang, W. (1997). The multidimensional random coefficients multinomial logit model. *Applied Psychological Measurement, 21*, 1–23.（TAM/IRTC 的多维框架）
- Gibbons, R. D., & Hedeker, D. (1992). Full-information item bifactor analysis. *Psychometrika, 57*, 423–436.（维度降维思想）
- Schilling, S., & Bock, R. D. (2005). High-dimensional maximum marginal likelihood item factor analysis by adaptive quadrature. *Psychometrika, 70*, 533–555.（自适应/数值积分）
- Varadhan, R., & Roland, C. (2008). Simple and globally convergent methods for accelerating the convergence of EM. *Scandinavian Journal of Statistics, 35*, 335–353.（SQUAREM）

**数值积分**
- Smolyak, S. A. (1963). Quadrature and interpolation formulas for tensor products of certain classes of functions.（稀疏网格，未来杠杆）

**软件**
- Robitzsch, A., Kiefer, T., & Wu, M. *TAM: Test Analysis Modules.* R package.（IRTC 的来源）
- Chalmers, R. P. (2012). mirt: A multidimensional item response theory package for the R environment. *Journal of Statistical Software, 48*(6).
- Eddelbuettel, D., & François, R. (2011). Rcpp: Seamless R and C++ integration. *Journal of Statistical Software, 40*(8).

**教材**
- de Ayala, R. J. (2009). *The Theory and Practice of Item Response Theory.* Guilford.
- Embretson, S. E., & Reise, S. P. (2000). *Item Response Theory for Psychologists.* Erlbaum.
- van der Linden, W. J. (Ed.) (2016). *Handbook of Item Response Theory* (3 卷). CRC Press.

---

# 6. 程序开发历史简要流程

IRTC 由「从 TAM 提取 IRT 计算核心」起步，分阶段演进为一个独立、并行、可受控精度的生产级 MML 引擎：

| 阶段 | 内容 |
|---|---|
| **SP1** | 从 TAM 提取 `tam.mml` / `tam.mml.2pl` 的 MML 核心，重命名为 `irtc.mml` / `irtc.mml.2pl`，自包含、结果类 `irtc`，对 CRAN 版 TAM 逐位一致。 |
| **SP2** | 彻底去品牌：移除全部 `tam`/`TAM`/`CDM_` 标识痕迹，仅在 DESCRIPTION 保留 GPL 要求的署名。 |
| **SP3** | 性能优化：用 `std::thread` 并行 E 步（~5×），双模式（默认精确 + 可选近似节点剪枝）。 |
| **SP4** | 可行性里程碑：在 16GB / 10 核笔记本上，证明 4 维 / 300 题 / 100 万人的题间多维 GPCM 全量标定可在 ≤30 分钟、≤8GB 完成（自适应模式 98.8s/迭代、峰值 2.4GB）。 |
| **SP5.1** | 把流式引擎集成进生产：`irtc.mml.2pl` 增加 `method=c("auto","grid","streaming")`，按预测速度路由，输出完整 `irtc` 对象 + `$routing` 诊断；解析梯度混合牛顿 M 步、流式 EAP、可选 Layer B 正则与 grid SQUAREM。 |
| **SP5.2** | 协变量 / 多组 / 权重：潜在回归（QR-GLS、完整后验矩）、多维多组（每组协方差、参照锚定，**超出 TAM 能力**）、个案权重；**唯一模式缓存**使离散协变量几乎零额外成本；「不用不付费」硬约束（无协变量逐位等于 SP5.1）。 |
| **SP5.3** | 受控精度积分：质量预算标定剪枝（先验+后验、逐组并集、随迭代自适应）+ **分层实测误差核查**（`accuracy_report`，多指标分位 + `met` 判定 + `refine` 重拟合）；默认精确路径逐位不变。 |
| **CRAN 化** | 修正 Makevars、规范署名（你为作者+维护，TAM 作者为版权人）、`--as-cran` 通过；配套本手册与 CRAN 提交指南。 |

全程坚持：**默认精确路径逐位可复现**、每步以 testthat 测试守门、近似一律给出可信的实测误差。最终的流式引擎在「多维多组」「百万级有界内存标定」等处**超出了它所派生的 TAM 网格引擎**。

---

*本手册对应 IRTC 0.1.0。函数签名以包内 `?irtc.mml`、`?irtc.mml.2pl` 帮助页为准。*
