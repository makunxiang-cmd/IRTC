# IRTC SP2 — Full De-branding (remove all TAM traces)

**日期**: 2026-06-22
**状态**: 设计已批准,待写实现计划
**所属**: 大任务"IRTC 独立化与优化"的第 2 个子项目(SP1 已完成 → **SP2 去品牌** → SP3 优化)

---

## 1. 目标

把 IRTC 变成一个**完全独立、无 TAM 痕迹**的包:重命名全部 `tam_*` / `tam_rcpp_*` 内部符号为 `irtc_*` / `irtc_rcpp_*`,重命名所有 `tam*` 文件,去掉 TAM 文件头/注释/版本号/"Derived from TAM"措辞,重命名内部标签键与遗留的 CDM_ 名称,清理已失效的 S3 别名。

这是一次**纯机械、保持行为不变**的重命名。验证靠现成的 **23 个测试 + `R CMD check`** 作为预言机,并以最终 grep 证明零 TAM 痕迹。

---

## 2. 现状足迹

- 110 个 `tam_*` R 辅助函数,94 个 `tam*.R` 文件
- 19 个 `tam_rcpp_*` C++ 函数 + 纯 C 符号 `_TAM_calcfx`
- 内部标签键 `"tam.mml"` / `"tam.mml.2pl"`(在 `tam_fct`/`tam_function` 赋值,在 `tam_mml_control_list_define.R`、`tam_irt_parameterization.R` 中比较)
- 99 个文件含 `TAM` 字样(多为文件头/注释/`## File Version`)
- S3 文件仍名为 `*.tam.R`,内部含已失效别名(`summary.tam`、`*.tam.mml`、`*.tam.2pl`、`*.latreg`、`*.mfr`、`*.3pl` 等——对应对象类已不存在)
- `irtc_cdm_compat.R` 内 `CDM_rmvnorm` / `CDM_require_namespace`(引用 CDM,非 TAM,但为彻底独立一并去掉)

---

## 3. 命名方案

| 现状 | 新名 |
|---|---|
| `tam_*`(R 辅助) | `irtc_*`(如 `tam_mml_calc_prob` → `irtc_mml_calc_prob`) |
| `tamcat` | `irtc_cat` |
| `tam_rcpp_*`(C++) | `irtc_rcpp_*` |
| 纯 C `_TAM_calcfx` | C 实现 → `irtc_calcfx_c`;Rcpp 包装 → `calcfx`(注册符号 `_IRTC_calcfx`) |
| 标签键 `"tam.mml"`、`"tam.mml.2pl"` | `"irtc.mml"`、`"irtc.mml.2pl"`(与全部比较点一并改) |
| `CDM_rmvnorm`、`CDM_require_namespace` | `irtc_rmvnorm`、`irtc_require_namespace` |
| 文件 `tam_*.R`、`tam_caux.c`、`tam_caux_export.cpp`、`tam_rcpp_*.cpp`、`summary.tam.R`/`print.tam.R`/… | `irtc_*.R`、`irtc_caux.c`、`irtc_caux_export.cpp`、`irtc_rcpp_*.cpp`、`summary_irtc.R`/`print_irtc.R`/… |
| 文件头 `## File Name: tam_*`、`## File Version`(TAM 的)、"Derived from TAM"、`tam_packageinfo("IRTC")` 内部名 | 去品牌/规范化 |

**约定**:
- 仅做标识符级别替换,用**单词边界锚定**(`\btam_`、`\btam\.`、`\btamcat\b`、`\bTAM\b`、`_TAM_`),避免误伤 `gamma` 等子串。
- 公开 API `irtc.mml`、`irtc.mml.2pl`、类 `"irtc"`、S3 方法 `*.irtc`、`useDynLib(IRTC,...)` 已是 IRTC,不变。

---

## 4. 一并清理

- **失效 S3 别名**:删除指向已不存在类的别名(`summary.tam`、`summary.tam.mml`、`summary.tam.2pl`、`summary.tam.mfr`、`summary.tam.latreg`、`print.tam`、`print.tam.mml`、`print.tam.mml.3pl`、`print.tam.latreg`、`print.tamaan`、`logLik.tam.*`、`anova.tam.*` 等)。把各方法实现函数(如 `summary.tam`→`summary_irtc`、`print_tam`→`print_irtc`)规范为普通内部函数,仅保留注册的 `summary.irtc`/`print.irtc`/`logLik.irtc`/`anova.irtc` 指向它们。
- **失效分支**:删除 `tam_mml_control_list_define` 中 `"tam.mml.mfr"`/`"tam.mml.3pl"` 的死分支(这些函数在最初抽取时已裁掉);保留并改名 `"irtc.mml"` 相关分支。
- **遗留导入助手**:`tam_import_MASS_ginv` / `tam_import_mvtnorm_dmvnorm` / `tam_import_sfsmisc_QUnif` 跟随 `tam_*` → `irtc_*` 改名(保持其内部 `requireNamespace` 守卫不变)。

---

## 5. 方法:脚本批量 + 手工耦合点

1. **构建符号映射**:扫描 `IRTC/R`、`IRTC/src` 收集所有 `tam_*`/`tam_rcpp_*`/`tamcat`/`CDM_*` 标识符,生成 `old→new` 映射。
2. **批量替换**:对 `IRTC/R/*.R` 与 `IRTC/src/*.{cpp,c}` 用锚定正则统一替换标识符;同步替换 `// [[Rcpp::export]]` 标记下的 C++ 函数名。
3. **重命名文件**:`git mv` 所有 `tam*` 文件为 `irtc*`(含 S3 文件 `summary.tam.R`→`summary_irtc.R` 等)。
4. **重生成 Rcpp 胶水**:`Rcpp::compileAttributes("IRTC")` 生成新的 `_IRTC_irtc_rcpp_*` 注册与 `RcppExports.R` 包装;确保 R 端调用点与之一致(同一次替换已覆盖)。
5. **手工耦合点**:
   - 标签键字符串 `"tam.mml*"` → `"irtc.mml*"`,与 `tam_mml_control_list_define`/`tam_irt_parameterization` 的比较点一并改;删死分支。
   - C 符号 `_TAM_calcfx` 改名 + 更新 `extern "C"` 声明与包装。
   - S3 别名清理(§4)。
   - 文件头/注释/`## File Version`/"Derived from TAM" 去品牌;`tam_packageinfo` 内部名随 `tam_*`→`irtc_*`。
6. **NAMESPACE**:`importFrom(utils, ...)`、`S3method(...,irtc)`、`useDynLib` 等同步(方法名/文件变了但导出符号 `irtc.mml`/`irtc.mml.2pl` 不变;`S3method` 注册项不变,实现别名指向新函数名)。
7. **去临时产物**:删 `*.o`/`*.so` 后构建。

---

## 6. 验证(成功标准)

1. **测试全绿**:`devtools::test("IRTC")` 仍 23 通过、0 失败;`irtc.mml`/`irtc.mml.2pl` 对 TAM 参考仍 bit-exact(fixtures 不变)。
2. **检查干净**:`R CMD check` 仍 `Status: OK`(0 ERROR/0 WARNING/0 NOTE)。
3. **零 TAM 痕迹**:
   - `grep -rniE '\btam\b|\btam_|\btam\.|_TAM_|\btamcat\b|\bCDM_' IRTC/R IRTC/src IRTC/NAMESPACE` 仅剩**合法**结果(理想为空;若有,须是被批准保留的,如 DESCRIPTION 里"derived from TAM"署名 — 见 §7)。
   - 标识符级别零 `tam`/`CDM_` 残留。
4. **可安装运行**:从安装包跑通 `irtc.mml` 与 `irtc.mml.2pl`。

---

## 7. 署名与许可(保留项)

GPL ≥ 2 与原作者署名属**法律义务**,不在去品牌范围:
- `DESCRIPTION` 的 `Authors@R`(Robitzsch/Kiefer/Wu)、`License`、以及一句"derived from TAM"的来源声明**保留**(否则违反 GPL)。
- 但代码内部符号、文件名、注释里的 TAM 痕迹全部去除。

> 即:**对外法律署名保留;对内代码痕迹清零**。

---

## 8. 风险与缓解

| 风险 | 级别 | 缓解 |
|---|---|---|
| 锚定正则误伤子串(如 `gamma`) | 中 | 用标识符边界锚定;最终零痕迹 grep + 23 测试兜底 |
| RcppExports 重生成后 R/C++ 调用名不一致 | 中 | 同一次替换覆盖定义与调用;`compileAttributes` 后立即 load 验证 |
| 标签键与比较点未同步改 → 控制逻辑错乱 | 中 | §5 步骤 5 一并改 + 测试验证(收敛/数值不变) |
| S3 别名清理误删仍被调用的实现 | 中 | 只删别名,保留实现并改名;`print`/`summary` 冒烟测试覆盖 |
| 大量文件改名导致 git 历史断裂 | 低 | 用 `git mv` 保留追踪 |

---

## 9. 交付物

- IRTC 代码内部**零 TAM/CDM_ 标识符痕迹**;文件名、符号、注释全部 `irtc_*`。
- 23 测试全绿、`R CMD check` `Status: OK`、对 TAM 参考 bit-exact。
- 仅保留法律必需的对外署名(DESCRIPTION)。
- 为 SP3 优化提供干净、统一命名的代码基。
