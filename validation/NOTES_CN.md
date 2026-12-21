# 交叉验证说明

本文件是 [`NOTES.md`](NOTES.md) 的中文译文，正文以英文文件为准。

## 容差依据

| 量 | 容差 | 理由 |
|---|---|---|
| 逐切片 PD / PE 剖面（`r_phylo` 原始切片） | rtol 1e-8 | 完全确定性的算术；残余差异只来自浮点求和顺序（稀疏乘积 vs 逐边求和）与树的 12 位 Newick 往返 |
| CpD / CpE 速率 | rtol 1e-4 | *速率*是非线性优化的解：treesliceR 拟合 `stats::nls`（单起点 r = 0.2，Gauss-Newton），phyloslicer 使用有界多起点最小二乘。两者收敛到同一目标的同一最优点，但精度受优化器容差限制（相对约 1e-5），因此 1e-4 是合适的等价带宽 |
| pDO / pEO、pBO | 随速率 | 由 `-ln(1 - percentile) / rate` 推出 |
| 逐切片 PB 剖面（`r_phylo(index = "PB")`） | rtol 1e-8 | 与 PD/PE 相同的确定性算术，输入是生成器导出的 queen 邻接矩阵，而不是从矩阵重建 |
| CpB / CpB_RW 速率 | rtol 1e-4 | 与 CpD/CpE 相同的优化器差异。当两种实现对拟合曲线的归一化方式不同时（见下文*β 多样性分歧*），该行会按两条曲线各评一次：一条是交付的剖面，另一条是参考实现自己的曲线，并且只有后者可以抹平差距 |
| PB / PB_RW 整树总量 | rtol 1e-8 | 参考实现把它们与自己的拟合结果一并报告，因此这是确定性量，不是优化器输出 |

## 退化情形

空群落组合下 treesliceR 返回 `c(NA, NA, NA)`，并让 `nls` 报错中止整个调用；
phyloslicer 返回 `converged=False`，附带明确的 `reason` 与 `NaN` 值。比较器把
两侧同为 NA 视为一致，并把 NA 模式差异写入 `note` 列。

## β 多样性分歧

treesliceR 的 `CpB` pairwise 分支先构造每个配对的相对值矩阵（`k x P`），再把它的
`cumsum()` 与长度为 `k` 的 `age` 向量一起送入 `nls`——维度不一致。
`CpB_RW` 的 pairwise 分支改为在每个切片内对配对比值取平均。PhyloSlicer 对每个
「分量 × 方法」组合都采用配对均值（单一代码路径，见 `indices.api._pb_series`
的 docstring）。

在 2026-09-21 使用 R 4.5.3 / ape 5.8-1 / treesliceR 1.1.0 的运行中，Sørensen
pairwise 分支在它自己的优化器内部失败，报错
`task 1 failed - "'qr' and 'y' must have the same number of rows"`（`CpB.R:479`
的配对向量与 `CpB.R:525` 的切片向量发生了 recycling）；Sørensen 与 turnover 的
pairwise `r_phylo(index = "PB")` 输出则是一个被拉平的 `k x P` 块，其元素长度为
300 / 750 / 1800，而不是每个群落组合一条 50 切片曲线。生成器中的
`write_beta_rates()` / `write_beta_profile()` 会拒绝这些形状，而不是强行写成参考值，
因此这三个指标族*缺席*于 `validation/reference/`，`validation/reference/equivalence_report.csv`
将它们记为 `no reference` 行。

第二处分歧是归一化约定：参考实现拟合 `cumsum(profile) / PB_whole_tree`，而
PhyloSlicer 在拟合前先把剖面重新归一化为和 1（一项钉住的设计决定）。在两种方法
的 turnover 与 nestedness 上，这会使拟合速率相差最多 1.96 倍。比较器因此按参考实现
自己的曲线重新拟合这些行（`fit_reference_convention`）；重拟合可以复现参考速率，
而同一参考文件的整树 `PB` / `PB_RW` 列与我们的结果相符到 7.2e-13。这类行记录的是
归一化选择，而不是算术差异。

> **multisite 邻域大小。** multisite β *指数*随邻域大小增长，因为参考约定对共有项
> 按样区求和，而对周转分量按配对求和。PhyloSlicer 有意沿用该约定；不同规模邻域的
> 结果不能互相比较。

## 当前状态

- **逐切片 PD/PE 剖面**（`rPD`/`rPE`）：**已验证。** 2026-09-21 的运行使用 R 4.5.3
  （`aarch64-apple-darwin20.0.0`）、ape 5.8-1 与 treesliceR 1.1.0。生成的剖面登记在
  `validation/reference/manifest.txt`（`site-by-slice`，30 行 × 50 个切片列，SHA-256
  钉住）。`compare.py` 报告最大相对误差 **3.396e-11，共 18,000 次比较**，对照 1e-8
  的确定性容差，通过率 100%，其中 **157** 个单元格逐位相同（`identical_cells` 列，
  在求最大值所用的同一批有限单元格上统计）。
- **CpD / CpE 速率**：已与 treesliceR 比对，最大相对误差约 2e-6（容差 1e-4）；
  同一文件中的 PD 与 PE *总量*相符到约 4e-13。这是两个 alpha 速率族；beta 速率族为
  `CpB` 与 `CpB_RW`。
- **CpB、CpB_RW 与 `r_phylo(index = "PB")`**：**在参考实现能给出对应结果的地方完成
  了交叉验证。** 14 个 β 指标族中有 11 个登记了参考数据并被评分：24 条逐切片累积 β
  剖面行相符到 **1.08e-09，共 36,000 个值**（容差 1e-8；其中 10,244 个单元格逐位
  相同）；42 条整树 `PB`/`PB_RW` 行相符到 **7.2e-13，覆盖 1,260 个名义单元格中的
  1,258 个有限值**（等价报告中的 `n` 是名义数，`n_finite` 统计两侧均有限的单元格；
  两个例外是 `bd20__clustered__CpB__turnover_multisite.csv` 与
  `bd20__clustered__CpB__turnover_pairwise.csv` 第 6 样区的 `NA` `PB` 项，两侧均为
  NA，因此从未参与评分）；18 条通过校验的速率行相符到 **2.88e-06，覆盖 540 次群落
  拟合**（容差 1e-4）。另有 24 条速率行（turnover 与 nestedness，两种方法）因上述
  归一化原因记为 `documented divergence`，18 行（3 个家族 × 6 个场景）因 treesliceR
  1.1.0 给不出可比结果而记为 `no reference`。这三类都不计为通过，`compare.py --strict`
  会在它们上面失败。
- **`r_phylo` 原始 PD/PE/PB 剖面**：这些是等价报告的 `:PD` / `:PE` 行，属于真实的
  Python 对 R 比较（最大相对误差 3.396e-11）。`r_phylo(index = "PB")` 在参考实现
  返回每个群落组合一条曲线的地方也完成了比较。
- **`criterion="PD"`（等 PD 切片）**：**未经交叉验证。** 生成器中带守卫的
  `criterion = "PD"` 代码块于 2026-09-21 在 R 4.5.3 / ape 5.8-1 / treesliceR 1.1.0
  下运行，六个场景全部失败（18 条警告，未写出任何 `*__PD.csv`），报错为
  `Error: object 'cutted_tree' not found`：`phylo_pieces.R:42` 与 `:152` 按小写
  `criterion == "pd"` 分支，而 `CpD`/`CpE`/`r_phylo` 文档与转发使用 `"PD"`，因此
  根本没有计算切片。是否应使用未文档化的小写拼写是另一项决定，*未覆盖内容*中描述的
  结构分歧同样适用。依据这些参考值不能对等 PD 切片作任何数值主张。
- **枝端修剪路径**（矩阵缺少整个支系）：当前验证集未覆盖；参考生成器保证每个物种
  至少出现一次，因此 `align_tree_matrix` 从不触发剪枝。
- **比对集合**：`{PD, PE, CpD, CpE}` 加上 treesliceR 能够产出的 β 集合（`CpB`、
  `CpB_RW`、`r_phylo(index = "PB")`）。集合之外的内容（包括等 PD 切片）没有外部参考。

## 本交叉验证未覆盖的内容

1. **3 个 β 指标族没有外部参考**：`CpB` 的 `sorensen`/`pairwise`，以及
   `r_phylo(index = "PB")` 的 `sorensen`/`pairwise` 与 `turnover`/`pairwise`。
   treesliceR 1.1.0 对这些族返回不了可比对象（见*β 多样性分歧*），生成器也拒绝
   写入需要臆造的形状。关于这三个指标族的陈述只属于内部一致性结果。
2. **累积 β 参考值**覆盖参考实现能够产出的指标族。`generate_reference.R` 对每个
   「分量 × 方法」组合调用 `CpB`、`CpB_RW` 与 `r_phylo(index = "PB")`，并把所用的
   queen 邻接矩阵作为输入导出（`*__adj.csv`，因此 Python 侧是在参考实现实际消费的
   同一批邻域集合上评分）。等价报告的 126 条 β 行中有 84 条通过校验；上面三个
   指标族不产生文件，采用归一化约定的 4 个速率家族记为分歧而非通过。`r_phylo`
   的 PD/PE 输出支撑报告的 `:PD` / `:PE` 行，构成真实的 Python 对 R 比较。
3. **`criterion="PD"`（等 PD 切片）未做比较。** 六个归档场景全部使用
   `criterion="my"`。这一偏离是有意且已文档化的：PhyloSlicer 统计每个深度区间内
   真正活跃的分支，因此即使树是多叉的也守恒总 PD；参考实现则按深度硬编码分支数
   `2, 3, 4, ...`（`squeeze_root.R:98`、`phylo_pieces.R:159`，
   `nBranch = 2:(length(unique(nodes$YearBegin)) + 1)`），所以在这类树上不守恒总 PD
   ——例如对 `(((A:2,B:2):1,C:3,D:3,E:3):1,(F:4,G:4):0);`（T = 4，总 PD = 23），
   参考实现的断点只累积到 13，而 PhyloSlicer 累积到 23。
   `validation/r/generate_reference.R` 尝试生成 `criterion = "PD"` 下的
   `CpD`/`CpE`/`r_phylo` 参考值（文件后缀 `__PD.csv`），但每次调用都在 treesliceR
   内部以 `object 'cutted_tree' not found` 失败，因此 `validation/reference/` 中
   不存在 `*__PD.csv`。归档场景树都是二叉的，即使将来能够生成，在这些树上的
   一致也不能验证两种实现发生分歧的多叉情形。
4. **`*__rPD.csv` 与 `*__rPE.csv` 的来源。** 参考文件于 2026-09-21 使用
   `Rscript validation/r/generate_reference.R <dir>` 在 R 4.5.3
   （`aarch64-apple-darwin20.0.0`）、ape 5.8-1 与 treesliceR 1.1.0 下生成。
   该次运行逐字节复现了 21 个共有的时间判据文件（3 棵 Newick 树、6 个存在矩阵和
   12 个 `*__CpD.csv` / `*__CpE.csv` 文件）。剖面文件写为 30 行 × 51 列
   （`site_id` + `slice_1..slice_50`，site-by-slice），并在
   `validation/reference/manifest.txt` 中以 `status = registered`、行列数与 SHA-256
   哈希登记。哈希用于发现事后改动；记录的生成器运行证明文件与已提交脚本一致，
   每个剖面的 `note` 记录了运行环境。
5. **枝端修剪路径有单元测试，但从未被 R 比对覆盖**，因为每个 fixture 矩阵都包含
   树的全部枝端。
6. **退化群落组合的 NA 模式一致性**由 `validation/compare.py` 逐元素比较
   （`na_pattern_report`），但六个参考场景中没有空群落组合：所有归档的
   `*__CpD.csv` / `*__CpE.csv` 都完全有限（`CpD`/`PD`/`pDO` 与 `CpE`/`PE`/`pEO`
   中 0 个 NaN），因此归档参考集没有触发这项检查。
7. **R 与软件包版本被记录，但不在运行时断言。** `validation/reference/manifest.txt`
   带有 `written_in`、`r_available` 与 `generator_sha256`，每个剖面的 `note` 写明
   R 4.5.3 / ape 5.8-1 / treesliceR 1.1.0；随包参考的 `DESCRIPTION` 写明
   `Version: 1.1.0`。运行时没有任何断言检查这些版本，因此“已按 treesliceR 1.1.0
   验证”是参考集的一项记录属性。SHA-256 钉住会在输出不同时通过 `check_registration`
   发现。

因此，本目录中的 100% 通过率表示：在 `criterion = "my"` 的归档参考 CSV 上，PhyloSlicer
在声明容差内复现了数值，覆盖四个 alpha 家族 `{PD, PE, CpD, CpE}` 以及 treesliceR
能够产出的 11 个 β 指标族（包括逐切片 PD/PE 剖面）。它不延伸到等 PD 切片、修剪
路径、退化群落组合 NA 模式或第 1 条中的三个 β 指标族；采用归一化约定的 4 个速率
家族记为分歧而非通过。

## 报告本身的可复现性

`validation/reference/equivalence_report.csv` 是参考目录加上每个场景的两份
Newick/矩阵输入的字节函数，除此之外不依赖其他内容：

- 重跑 `Rscript validation/r/generate_reference.R <dir>`（2026-09-21 使用
  R 4.5.3 / ape 5.8-1 / treesliceR 1.1.0 的运行）会逐字节重写
  `validation/reference/` 的全部 **105** 个数据文件：3 棵树、6 个矩阵、6 个邻接
  矩阵、12 个 CpD/CpE 速率、12 个 rPD/rPE 剖面以及 β 块（CpB、CpB_RW、rPB）。
- `compare.py` 会在 numpy 加载前固定 BLAS 线程数（`OMP_NUM_THREADS` 等相关变量），
  否则报告不是字节可复现的：连续运行中 162 行里有 7 行会在最后若干位变化（例如
  剖面误差从 9.161e-14 变为 9.141e-14，拟合速率从 1.47158405e-06 变为
  1.47158404e-06），因为多线程归约按调度相关顺序求和。状态没有任何变化，但文档
  引用了这些数字，因此可复现性也是检查的一部分。
  `tests/test_validation_chain.py::TestReportDeterminism` 会在两个新进程中各运行
  一次比较器并比较字节。
- 字节一致只在同一解释器内成立，不跨解释器。在 numpy 2.4.4 / scipy 1.17.1 /
  pandas 3.0.3 环境中，全部 162 行状态一致，7 行最后若干位变化；报告中的
  `written_in` 字段记录归档数字的生成环境。