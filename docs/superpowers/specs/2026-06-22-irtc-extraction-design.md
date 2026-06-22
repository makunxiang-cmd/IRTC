# IRTC — 从 TAM 提取 `tam.mml` 核心的精简 R 包

**日期**: 2026-06-22
**状态**: 设计已批准,待写实现计划
**来源**: `TAM-master/`(TAM 4.4-2, Robitzsch et al., GPL ≥ 2)

---

## 1. 目标与范围

从成熟的 TAM 包(424 个 R 文件 + 24 个 C/C++ 源文件)中,提取 **`tam.mml` 的全部功能**,形成一个独立、精简、尽量自包含的新 R 包 **IRTC**。

**纳入范围**——`tam.mml` 所实现的固定斜率项目反应模型的边际极大似然(MML)估计:

- 1PL / Rasch、PCM(部分评分)、PCM2、RSM(评定量表)等 `irtmodel`
- 单维与多维(`ndim`、设计矩阵 `B`/`Q`)
- 潜在回归(协变量 `Y`、`formulaY`/`dataY`)
- 多组(`group`)与个案权重(`pweights`)
- 设计矩阵 `A`/`B`,固定/初始参数(`xsi.fixed`、`beta.fixed`、`variance.fixed` 等)
- EAP 个体能力估计及其信度(`tam.mml` 内部产出)
- 标准误、信息准则(IC)、模型摘要

**明确排除**(属于 TAM 其他独立入口函数,本次不提取):

- 斜率估计模型 2PL / GPCM / 3PL(`tam.mml.2pl`、`tam.mml.3pl`)
- 多面 Rasch `tam.mml.mfr`(独立入口;其专属 helper 不纳入)
- WLE 个体估计 `tam.wle`、合理值 `tam.pv`、联合极大似然 `tam.jml`
- 拟合统计独立入口 `tam.fit` / `tam.modelfit`、CTT `tam.ctt`、`tamaan` 建模语言

> 注:静态闭包分析会因 token 匹配把上述模块的部分 helper 误纳入。最终以编译/检查驱动的实际闭包为准(见 §6)。

---

## 2. 提取方法:编译驱动(方案 A)

在 R 这类动态语言中,**只有真正 `R CMD build/check` 一遍**才能确认依赖闭包是否完整;纯静态分析必然遗漏(动态调用、S3 分派、`do.call` 等)。因此:

1. 用预先计算的依赖闭包(~130 个 R 文件)作为**高质量种子**拷入 IRTC。
2. 配好 `DESCRIPTION` / `NAMESPACE` / `src` 构建文件。
3. 反复 `R CMD build` + `R CMD check`,让 R 工具链报告缺失的符号/文件,**迭代补齐直至通过**。
4. 通过后,做一轮**反向裁剪**:移除 check 通过后仍未被引用的多余文件(尤其 2PL/3PL/MFR 专属 helper 与 .cpp),在保持 check 绿色的前提下收敛到最小集。

**C++ 侧策略——按文件粒度纳入**:包含任一所需 `tam_rcpp_*` 函数的整个 `.cpp` 文件(不做手术式拆分,风险太高);src/ 仅 24 个文件,纳入少数几个可接受。随后用 `Rcpp::compileAttributes()` 重新生成 `RcppExports.cpp` 与注册入口。

---

## 3. 包结构

```
IRTC/
├── DESCRIPTION        # Package: IRTC;Imports: Rcpp, stats, utils, methods, graphics
│                      #          LinkingTo: Rcpp, RcppArmadillo;移除 CDM 依赖
├── NAMESPACE          # 导出 irtc.mml + 其 S3 方法;useDynLib(IRTC, .registration=TRUE);重生成
├── R/                 # irtc.mml.R + 传递依赖的内部 helper + 重命名后的 S3 方法
│                      #   + 内联的 CDM 辅助函数(如 rmvnorm)
├── src/               # 所需 tam_rcpp_*.cpp / tam_caux.c + RcppExports.cpp(重生成)
│                      #   + init.c(重生成) + Makevars / Makevars.win
├── data/              # 适配 tam.mml 的示例数据集(见 §5)
├── man/               # irtc.mml 及主要函数的 .Rd 文档
└── tests/             # 回归测试:IRTC 估计结果对齐原 TAM(见 §7)
```

---

## 4. 命名约定

| 类别 | 原 TAM | IRTC |
|---|---|---|
| 公开入口函数 | `tam.mml` | **`irtc.mml`** |
| 结果对象 S3 类 | `"tam"` | **`"irtc"`** |
| S3 方法 | `summary.tam` / `print.tam` / `logLik.tam` / `anova.tam` / `IRT.likelihood.tam` 等 | `summary.irtc` / `print.irtc` / … |
| 内部 helper(R,不导出) | `tam_mml_*` | **保留原名** |
| C++ 函数 | `tam_rcpp_*` | **保留原名** |
| 动态库 | `useDynLib(TAM)` | `useDynLib(IRTC, .registration=TRUE)` |

**理由**:仅重命名面向用户的入口与对象类(满足"irtc 开头"的诉求);内部 helper 共 ~175 个,改名收益低、风险高,保留原名可大幅降低出错面与回归风险。若后续需要彻底重命名,可作为独立任务处理。

---

## 5. 配套内容

- **S3 方法**:`summary` / `print` / `plot` / `logLik` / `anova` / `IRT.*` 等针对结果对象的方法,确保结果可打印、可查看、可比较。
- **示例数据**:从 `data/` 中挑选适配 `irtc.mml` 的数据集(优先二分/多分计分的标准数据,如 `data.sim.rasch`、`data.gpcm`、`data.mc` 一类),随包附带以跑通示例与测试。具体清单在实现阶段依 `tam.mml` 示例确定。
- **文档/手册**:保留并改写 `irtc.mml` 及主要函数的 `.Rd`(函数名、`\alias`、示例代码同步改为 `irtc.mml`)。
- **测试**:见 §7。

---

## 6. 依赖处理(自包含)

- **CDM**:`tam.mml` 闭包对 CDM 的直接依赖很轻(主要是 `CDM::CDM_rmvnorm`,多元正态抽样)。将所需 CDM 辅助函数**内联**进 IRTC 的 `R/`(改为内部名,如 `irtc_rmvnorm`),从 `DESCRIPTION` **移除 CDM**。
- **保留**:`Rcpp`、`RcppArmadillo`(C++ 核心计算无法去除)、以及 base/recommended 包(`stats`、`utils`、`methods`、`graphics`)。
- 若反向裁剪后发现还有零星 CDM 调用,同样内联处理,目标是 **`DESCRIPTION` 无第三方建模包依赖**。
- **(规划阶段补充)** TAM 用 `import(CDM)` 整体引入,`IRT.likelihood` / `IRT.posterior` / `IRT.irfprob` / `IRT.factor.scores` / `IRT.expectedCounts` 这些泛型实际定义在 CDM 中。为彻底去掉 CDM,IRTC 将**在本地定义这些泛型**(简单的 `UseMethod` 包装)并导出,对应 `*.irtc` 方法照常注册。
- **(规划阶段补充)** 核心 `.cpp`(`calc_prob` / `calc_suff_stat` / `helper`)使用 `arma::`,因此 **RcppArmadillo 为必需依赖**,需在实现前安装。

---

## 7. 验证策略

1. **构建/检查**:`R CMD build IRTC` 与 `R CMD check IRTC` 通过(允许少量文档相关 NOTE,但无 ERROR/WARNING)。
2. **数值回归测试**:对同一组示例数据,分别用原 TAM 的 `tam.mml` 与 IRTC 的 `irtc.mml` 估计,断言以下量在数值容差内一致(`tolerance ≈ 1e-4`):
   - 项目参数 `xsi`
   - 回归系数 `beta`
   - 协方差/方差 `variance`
   - 个体 EAP 估计与 EAP 信度
   - 对数似然 / 偏差(deviance)、AIC/BIC
   覆盖至少:单维 1PL、PCM(多分)、含协变量的潜在回归、多维各一例。
3. 测试以 `tinytest` 或 `testthat` 组织,放在 `tests/`。

---

## 8. 风险与缓解

| 风险 | 级别 | 缓解 |
|---|---|---|
| 本机 R/编译工具链不可用 | 已排除 | 已确认:R 4.6.0、gcc、clang 均在 |
| 缺 `gfortran`,RcppArmadillo 链接 `$(FLIBS)` 可能报错 | 中 | 源码无 Fortran;FLIBS 多为空。若链接失败,在 Makevars 处理或安装 gfortran |
| 静态闭包遗漏(动态调用/S3) | 中 | 由 `R CMD check` 迭代兜底补齐 |
| 共享 .cpp 文件牵入多余符号 | 低 | 按文件纳入,反向裁剪阶段移除整体未引用的 .cpp |
| 示例数据/文档的交叉引用(`\seealso`、示例调用已删函数) | 低 | 改写 .Rd,删除指向未纳入函数的引用 |
| License/署名合规(GPL ≥ 2) | 低 | 保留原作者署名与 GPL 许可,DESCRIPTION 注明衍生自 TAM |

---

## 9. 交付物

- 可 `R CMD check` 通过的 IRTC 包目录(根目录下)。
- 数值回归测试套件,证明 `irtc.mml` 与 `tam.mml` 结果一致。
- `DESCRIPTION` 无第三方建模包依赖(自包含,仅 Rcpp/RcppArmadillo + base)。
- 改写到位的 `man/` 文档与示例。
