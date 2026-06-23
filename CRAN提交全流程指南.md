# IRTC 上传 CRAN 全流程详细指南

> 本指南面向第一次向 CRAN 提交 R 包的作者，覆盖从准备、检查、构建、提交到收到结果后处理的**完整流程**，并针对 IRTC 这个**派生自 TAM 的包**给出专门说明。
>
> 当前状态：`R CMD check --as-cran` 通过，仅剩一个**不可避免**的 “New submission” NOTE 和一个**仅本地**的 HTML-Tidy NOTE（CRAN 服务器上不会出现）。包已技术就绪。

---

## 0. 一句话流程

> 改好 `DESCRIPTION` → `R CMD build` 生成 `.tar.gz` → `R CMD check --as-cran` 干净 → 在多平台跑一遍检查 → 写 `cran-comments.md` → 用 `devtools::submit_cran()` 或网页表单提交 → 回邮件确认 → 等 CRAN 人工/自动反馈 → 通过或按意见修改重投。

---

## 1. 提交前必须确认的事项（针对 IRTC）

### 1.1 维护者必须是你本人
CRAN 会给 `DESCRIPTION` 里 `cre`（maintainer）那个邮箱发**确认邮件**，你必须能收到并点击确认。当前已设为：

```
person("Kunxiang", "Ma", role = c("aut", "cre"), email = "mkx07080412@gmail.com")
```

**⚠️ 务必核对姓名拼写**（我是从用户名推断的 “Kunxiang Ma”）。改法：编辑 `IRTC/DESCRIPTION` 的 `Authors@R`。维护者邮箱要长期有效，CRAN 后续所有沟通都走这个邮箱。

### 1.2 派生自 TAM 的合规与政策风险（重要）
IRTC 的估计核心**派生自 GPL 协议的 TAM 包**。两点：

1. **许可证合规（已处理）**：GPL 允许派生，但要求保留原作者署名。我们已把 Robitzsch / Kiefer / Wu 列为 `aut`（作者）+ `cph`（版权人），并在 `Description` 注明 “derived from the 'TAM' package”。这满足 GPL 要求。
2. **CRAN 政策风险（需你知情）**：CRAN 不喜欢与已有包**高度重复**的提交。审稿人可能问：“这与 TAM 有何区别？为何不直接给 TAM 提 PR？” 你需要在 `cran-comments.md` 里**主动说明差异化价值**（独立轻量、依赖少、流式引擎、受控精度、多维多组超出 TAM 等）。这不是技术问题，但可能导致人工拒稿。准备好回应。

### 1.3 包名是否冲突
提交前确认 `IRTC` 这个名字**未被占用**且不过于通用：

```r
# 在联网的 R 里查询 CRAN 现有包名
available::available("IRTC")        # 需要 install.packages("available")
# 或直接看： https://cran.r-project.org/web/packages/IRTC/  （404 即可用）
```

若已被占用或被认为太通用，需改名（见附录 A）。

---

## 2. 环境准备

```r
install.packages(c("devtools", "rhub", "spelling", "urlchecker"))
# Windows 还需 Rtools；macOS 需 Xcode 命令行工具 (xcode-select --install)
```

确认本机能编译（IRTC 含 C++）：`R CMD build` 不报编译错误即可。

---

## 3. 本地完整检查（必须全绿）

在仓库根目录（包含 `IRTC/` 子目录）执行：

```bash
cd "/Users/makunxiang/Documents/AI编程/R Pack/IRT-C"

# 3.1 清理旧产物
find IRTC/src -name '*.o' -delete; find IRTC/src -name '*.so' -delete
rm -rf IRTC.Rcheck IRTC_*.tar.gz

# 3.2 构建源码包
R CMD build IRTC
#   -> 生成 IRTC_0.1.0.tar.gz

# 3.3 以 CRAN 标准检查
R CMD check IRTC_0.1.0.tar.gz --as-cran
```

**期望结果**：`Status: OK` 或仅 `2 NOTEs`，且这两个 NOTE 是：

- `New submission`（首次提交必然出现，**无需处理**）。
- `checking HTML version of manual ... 'tidy' doesn't look like recent enough` —— 这是**你本机没装新版 HTML Tidy / V8** 导致的，**CRAN 服务器上不会出现**，无需理会。

> 任何 `ERROR` / `WARNING` 都必须清零才能提交。本包已无 ERROR/WARNING。

也可用 devtools（等价、更友好）：

```r
devtools::check(".../IRTC", args = "--as-cran")
```

---

## 4. 多平台 / 反向依赖检查（CRAN 强烈建议）

CRAN 在多个系统上编译你的包，本机过了不代表别的平台过。用 R-hub v2（基于 GitHub Actions）或 win-builder：

```r
# 4.1 win-builder（最常用，免费，查 Windows 上的 R-devel 和 R-release）
devtools::check_win_devel(".../IRTC")     # 结果邮件发到 maintainer 邮箱
devtools::check_win_release(".../IRTC")

# 4.2 R-hub v2（多平台；需要包在 GitHub 仓库里）
rhub::rhub_setup()      # 一次性：在你的 GitHub 仓库配置 workflow
rhub::rhub_check()      # 选 linux / macos / windows 等平台

# 4.3 拼写检查
spelling::spell_check_package(".../IRTC")   # 专有名词加入 inst/WORDLIST
```

至少跑 **win-builder 的 R-devel**，这是 CRAN 最常用的门槛。

---

## 5. 写 `cran-comments.md`

在 `IRTC/` 目录放一个 `cran-comments.md`，告诉 CRAN 你测了什么、如何解释 NOTE、以及差异化说明。模板：

```markdown
## R CMD check results
0 errors | 0 warnings | 2 notes

* This is a new submission.
* The only other NOTE ("HTML version of manual / tidy") appears solely on the
  local machine (no recent HTML Tidy installed) and not on CRAN's check farm.

## Test environments
* local macOS (aarch64), R 4.6.0
* win-builder (R-devel and R-release)
* R-hub: linux, macos, windows

## On the relationship to the 'TAM' package
The estimation core of IRTC is derived from the GPL-licensed 'TAM' package
(Robitzsch, Kiefer, Wu), who are credited as authors and copyright holders.
IRTC is repackaged as an independent, dependency-light library and adds a
parallelised dimension-factorised streaming engine, an opt-in controlled-accuracy
quadrature mode with a measured error report, and multidimensional multiple-group
estimation not available in the source. The maintainer takes responsibility for
this derivative work under GPL (>= 2).

## Downstream dependencies
There are currently no downstream dependencies (new package).
```

> `cran-comments.md` 不会进入安装包（`.Rbuildignore` 已/应忽略它），只在提交时供审稿人参考。

把它加入 `.Rbuildignore`：

```
^cran-comments\.md$
```

---

## 6. 提交

### 方式一（推荐）：devtools 自动提交
```r
devtools::release(".../IRTC")
# 会：再跑一次 check -> 显示一系列确认问题 -> 自动上传到 CRAN 提交表单 ->
#     触发确认邮件。按提示逐项确认 yes。
```
或更底层：
```r
devtools::submit_cran(".../IRTC")
```

### 方式二：网页表单（手动）
1. 打开 <https://cran.r-project.org/submit.html>
2. 填写包名、版本、维护者姓名与邮箱
3. 上传 `IRTC_0.1.0.tar.gz`
4. 提交后，CRAN 立即给维护者邮箱发一封**确认链接**邮件——**必须点击确认**，否则提交作废。

---

## 7. 提交之后会发生什么

1. **确认邮件**：立刻到达，点链接确认。
2. **自动 incoming 检查**：CRAN 机器人在 Windows/Linux 上重新 `--as-cran` 检查。
   - 全过 → 进入 `newbies` 人工队列（首次提交一定走人工）。
3. **人工审稿**：志愿者审查。常见反馈：
   - 要求把 `Description` 里的软件名加单引号（如 `'TAM'`，已做）。
   - 要求方法附**带 DOI 的文献引用**：`Authors (year) <doi:...>`。
   - 要求 `\value` 文档完整、例子不要 `\dontrun` 滥用、不写临时文件到用户目录等。
   - **可能质疑与 TAM 重复**（见 1.2，准备好差异化说明）。
4. **结果**：
   - **通过** → 几天内出现在 CRAN，自动多平台构建二进制包。
   - **要求修改** → 按邮件意见改，**提升版本号**（如 0.1.0 → 0.1.1），重跑检查，重新提交，并在 `cran-comments.md` 里写 “Resubmission” 及本次改了什么。

---

## 8. 常见被拒原因清单（提前自查）

| 原因 | 自查/修复 |
|---|---|
| `Description` 以包名或 “This package” 开头 | 已避免（以 “Self-contained …” 开头） |
| 软件/包名未加单引号 | `'TAM'`、`'Rcpp'` 等已加 |
| 方法无文献引用 | 可在 `Description` 末尾加 `Adams, Wilson & Wang (1997) <doi:...>`（见附录 B） |
| 例子运行过慢（>5s）或用 `\dontrun` 掩盖 | 大计算用 `\donttest{}` 包裹；本包已用 |
| 写文件到非临时目录 | 本包不写文件；如加示例注意用 `tempdir()` |
| 改全局 `options()`/`par()` 不还原 | 本包未改；如加注意 `on.exit()` 复原 |
| 维护者邮箱无法送达 | 确认 `mkx07080412@gmail.com` 可用 |
| 与现有包重复 | 见 1.2 差异化说明 |
| `LICENSE` 与协议不符 | GPL (>=2) 标准协议，无需附 `LICENSE` 文件 |

---

## 9. 提交后维护义务

- CRAN 会持续在 R-devel 上跑你的包。一旦因上游变化**报错**，你会收到邮件，须在**限期（通常 2 周）内修复**，否则包被 archive（下架）。
- 因此维护者邮箱必须长期有效、定期查看。

---

## 附录 A：若需改包名

1. 改 `DESCRIPTION` 的 `Package:` 字段。
2. 把 `IRTC/` 目录与 `IRTC-package.Rd`、`R/IRTC-package.R`（若有）、NAMESPACE 里相关引用同步改名。
3. C++ 里 `// [[Rcpp::export]]` 的函数名不必改（与包名无关），但 `RcppExports` 重新生成：`Rcpp::compileAttributes()`。
4. 重新 `R CMD build` + `--as-cran`。
5. 用 `available::available("新名")` 确认可用。

## 附录 B：给 Description 加文献引用（可选但常被要求）

在 `Description:` 末尾追加一句，例如多维 IRT 的奠基文献：

```
Methodology follows Adams, Wilson and Wang (1997) <doi:10.1177/0146621697211001>.
```

> 提交前**务必核对 DOI 真实有效**（CRAN 会检查）。不确定就不要写错的 DOI——宁可不加。

## 附录 C：关键命令速查

```bash
# 构建 + 检查
R CMD build IRTC
R CMD check IRTC_0.1.0.tar.gz --as-cran

# devtools 一条龙
Rscript -e 'devtools::check("IRTC", args="--as-cran")'
Rscript -e 'devtools::check_win_devel("IRTC")'
Rscript -e 'devtools::release("IRTC")'
```
