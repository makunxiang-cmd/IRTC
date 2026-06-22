# IRTC SP1 — Add 2PL / Slope Estimation (`irtc.mml.2pl`)

**日期**: 2026-06-22
**状态**: 设计已批准,待写实现计划
**所属**: 大任务"IRTC 独立化与优化"的第 1 个子项目(SP1 → SP2 去品牌 → SP3 优化)
**来源**: `TAM-master/R/tam.mml.2pl.R` 及其依赖(TAM 4.4-2, GPL ≥ 2)

---

## 1. 背景与目标

当前 IRTC 只有 `irtc.mml`(固定斜率:1PL/Rasch、PCM、PCM2、RSM)。原 TAM 的斜率估计入口 `tam.mml.2pl` 在早期抽取的 Phase 12 被裁掉。本子项目把它加回 IRTC,形成 **`irtc.mml.2pl`**:用边际极大似然(MML)估计**带斜率(区分度)**的项目反应模型。

**纳入范围**——`tam.mml.2pl` 的**全部变体**:
- `irtmodel = "2PL"`(双参数 logistic)
- `irtmodel = "GPCM"`(广义部分评分)
- `irtmodel = "GPCM.design"`(带斜率设计矩阵的 GPCM)
- `irtmodel = "2PL.groups"`、`"GPCM.groups"`(按 `est.slopegroups` 分组共享斜率)
- 支持 `gamma.init`、`B`/`B.fixed`/`E`/`est.slopegroups` 斜率设计、潜在回归(`Y`)、多组(`group`)、个案权重(`pweights`)、固定参数等(与 `irtc.mml` 一致的通用参数)。

**复用**:E 步机制(`tam_rcpp_calc_prob` / `tam_rcpp_calc_exp` / `tam_rcpp_calc_suff_stat`、节点生成、后验、截距 M 步、IC、EAP)已在 IRTC 中且经测试。2PL 只新增**斜率 M 步**。

---

## 2. 命名与 API

| 项 | 取值 |
|---|---|
| 入口函数 | **`irtc.mml.2pl`**(与 `irtc.mml` 平行) |
| 主要签名 | `irtc.mml.2pl(resp, Y=NULL, group=NULL, irtmodel="2PL", ..., A=NULL, B=NULL, B.fixed=NULL, Q=NULL, est.slopegroups=NULL, E=NULL, gamma.init=NULL, est.variance=FALSE, ..., control=list())` |
| 结果对象类 | **`"irtc"`**(与 `irtc.mml` 相同) |
| S3 方法 | 复用现有 `summary.irtc` / `print.irtc` / `logLik.irtc` / `anova.irtc`(原 TAM 的 2PL 也复用通用 `summary.tam`) |
| 内部 helper | 暂保留 `tam_*` / `tam_rcpp_*` 原名(由 SP2 统一去品牌) |

> 默认值差异(沿用 TAM):`irtmodel="2PL"`、`est.variance=FALSE`,并新增 `gamma.init`。

---

## 3. 提取方法:编译驱动

沿用已验证的方式:

1. 从 `TAM-master` 拷入 2PL 的核心文件(见 §4),把早期裁掉的 `tam_rcpp_mml_2pl.cpp` 加回。
2. 应用与 `irtc.mml` 相同的 TAM→IRTC 适配:
   - 结果对象类 `"tam.mml"` → `"irtc"`;
   - 任何 `CDM::` 调用→已内联的 `irtc_cdm_compat` 等价物;
   - 任何 `.Call(..., PACKAGE="TAM")` → 注册式 Rcpp 包装(如已有的 `tam_calcfx`)或 IRTC 注册符号;
   - 函数名 `tam.mml.2pl` → `irtc.mml.2pl`;内部 `tam_fct`/`tam_function` 标签键保持原值(内部分支逻辑依赖)。
3. `Rcpp::compileAttributes("IRTC")` 重新生成 `RcppExports.*` 与注册。
4. `devtools::load_all` + 实跑迭代:对每个"找不到函数/对象"按文件从 TAM-master 补齐;对 token 误纳入的 3PL/MFR 文件做反向裁剪,保持测试绿。

**C++**:新增 `tam_rcpp_mml_2pl.cpp`(斜率充分统计核,纯 Rcpp,无 Armadillo)。

---

## 4. 预期新增文件

**R(核心,约 4 个)**:
- `tam.mml.2pl.R` → 重命名函数为 `irtc.mml.2pl`
- `tam_mml_2pl_mstep_slope.R`(斜率 M 步主体)
- `tam_mml_2pl_mstep_item_slopes_suffstat_R.R`
- `tam_mml_2pl_sufficient_statistics_item_slope.R`
- (其余按编译报告补齐;3PL/MFR 子树为 token 误纳入,反向裁剪移除)

**C++(1 个)**:
- `tam_rcpp_mml_2pl.cpp` + 重新生成的 `RcppExports.cpp` 注册

**文档/接口**:
- `IRTC/man/irtc.mml.2pl.Rd`(聚焦,记录全部参数,示例可跑)
- `IRTC/NAMESPACE`:`export(irtc.mml.2pl)`

---

## 5. 验证

1. **数值回归(bit-exact)**:用已安装的 CRAN `TAM`(4.3-25)生成参考:
   - 2PL:`TAM::tam.mml.2pl(resp=data.sim.rasch, irtmodel="2PL")`
   - GPCM:`TAM::tam.mml.2pl(resp=data.gpcm, irtmodel="GPCM")`
   保存 `xsi`、斜率矩阵 `B`(或 `item` 表里的斜率)、`beta`、`variance`、`deviance` 为 fixture;
   断言 `irtc.mml.2pl` 在 `tolerance = 1e-6` 内一致。
2. **变体冒烟**:`GPCM.design`、`2PL.groups`(用 `est.slopegroups`)各跑通一例,断言收敛、参数有限、对象类为 `"irtc"`。
3. **不回归**:`irtc.mml` 现有 14 个测试保持全绿。
4. **R CMD check**:保持 `Status: OK`(新增导出与 man 同步,避免 undocumented/NOTE)。

---

## 6. 风险与缓解

| 风险 | 级别 | 缓解 |
|---|---|---|
| 斜率 M 步引用了 IRTC 尚缺的 helper | 中 | 编译驱动循环按文件补齐(已验证流程) |
| `tam_rcpp_mml_2pl` 注册/`PACKAGE=` 细节 | 低 | 已在 `irtc.mml` 解决,复用 `compileAttributes` 注册 |
| 2PL 对象 summary 输出依赖斜率字段 | 低 | TAM 用同一 `summary.tam`;class `"irtc"` 直接复用 |
| 缺合适 2PL 数据集 | 低 | `data.sim.rasch` 配 `irtmodel="2PL"`、`data.gpcm` 配 `"GPCM"` 即可,无需新数据 |
| `est.slopegroups`/`GPCM.design` 设计矩阵路径较少用 | 低 | 变体冒烟测试覆盖;失败则按编译报告补齐设计矩阵 helper |

---

## 7. 交付物

- `irtc.mml.2pl` 可用,5 个变体均能估计。
- 2PL/GPCM 数值回归测试(对齐 TAM,1e-6),变体冒烟测试,现有测试不回归。
- man 文档 + NAMESPACE 导出;`R CMD check` 仍 `Status: OK`。
- 内部命名暂留 `tam_*`(SP2 处理),但结果类与公开入口已是 `irtc`。
