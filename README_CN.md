# PhyloSlicer

[English](README.md) | [简体中文](README_CN.md)

本文件是 [`README.md`](README.md) 的中文译文，正文以英文文件为准。

[![tests](https://github.com/ZengZichao/PhyloSlicer/actions/workflows/tests.yml/badge.svg)](https://github.com/ZengZichao/PhyloSlicer/actions/workflows/tests.yml)
[![CodeQL](https://github.com/ZengZichao/PhyloSlicer/actions/workflows/codeql.yml/badge.svg)](https://github.com/ZengZichao/PhyloSlicer/actions/workflows/codeql.yml)
[![build](https://github.com/ZengZichao/PhyloSlicer/actions/workflows/build.yml/badge.svg)](https://github.com/ZengZichao/PhyloSlicer/actions/workflows/build.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23451546.svg)](https://doi.org/10.5281/zenodo.23451546)
[![PyPI](https://img.shields.io/pypi/v/phyloslicer.svg)](https://pypi.org/project/phyloslicer/)
[![Python](https://img.shields.io/pypi/pyversions/phyloslicer)](https://pypi.org/project/phyloslicer/)
[![License: BSD-3-Clause](https://img.shields.io/badge/License-BSD--3--Clause-blue.svg)](LICENSE)
[![ORCID](https://img.shields.io/badge/ORCID-0000--0001--6553--970X-a6ce39?logo=orcid&logoColor=white)](https://orcid.org/0000-0001-6553-970X)

**面向宏生态学的系统发育树时间切片与累积多样性速率分析工具（Python）**

版本 0.1.1 · BSD-3-Clause · Python ≥ 3.10

仓库地址：<https://github.com/ZengZichao/PhyloSlicer>

PyPI：<https://pypi.org/project/phyloslicer/>

## 简介

PhyloSlicer 是对“切片系统发育树以推断进化时间维度上的系统发育格局”这一范式的独立、向量化 Python 实现，该范式由 **treesliceR** 提出（Araujo et al. 2025, *Ecography* 2025, e07364, <https://doi.org/10.1111/ecog.07364>）；本包在此基础上扩展了后验树不确定性量化、稳健拟合诊断、空间工作流辅助工具和命令行界面。

切片表示为单张 `E × k` 的区间相交贡献矩阵，而不是 `k` 份完整树副本。基准测试协议、测量条件以及所引用加速比对应的归档表格见 [`benchmarks/README_CN.md`](benchmarks/README_CN.md)。

### 主要特性

1. **基于数组的切片** — 切片表示为区间相交贡献矩阵（`C[e, j] = max(0, min(d_e, t_j) − max(b_e, t_{j−1}))`），不逐切片复制树。
2. **基于稀疏矩阵的多样性指数** — 通过单次稀疏矩阵乘 `A @ C` 计算逐样区、逐切片的 PD/PE/PB(+RW)。
3. **稳健速率拟合** — 有界多起点优化，返回 `converged`、`r_squared`、`residuals`，每次失败均给出明确的 `reason`。
4. **后验树不确定性** — `posterior_rate` / `posterior_origin` 可信区间以及 `bootstrap_sites` 稳定性分析。
5. **空间工作流** — rook/queen/knn/radius 邻接构建器，以及接受 GeoDataFrame 的速率地图（geopandas 可选）。
6. **命令行界面** — `phyloslicer slice | rates | posterior | validate`，附带 JSON 运行摘要。

## 文档

- **使用手册（英文主版本）：** [docs/USER_GUIDE.md](docs/USER_GUIDE.md) ·
  中文：[docs/USER_GUIDE_CN.md](docs/USER_GUIDE_CN.md)
- **基准测试指南：** [benchmarks/README_CN.md](benchmarks/README_CN.md) ·
  英文：[benchmarks/README.md](benchmarks/README.md)
- **交叉验证说明：** [validation/NOTES_CN.md](validation/NOTES_CN.md) ·
  英文：[validation/NOTES.md](validation/NOTES.md)
- **CI 工作流参考：** [docs/CI_WORKFLOWS_CN.md](docs/CI_WORKFLOWS_CN.md) ·
  英文：[docs/CI_WORKFLOWS.md](docs/CI_WORKFLOWS.md)
- **变更日志：** [CHANGELOG_CN.md](CHANGELOG_CN.md) · 英文：[CHANGELOG.md](CHANGELOG.md)
- **贡献指南：** [CONTRIBUTING_CN.md](CONTRIBUTING_CN.md) · 英文：[CONTRIBUTING.md](CONTRIBUTING.md)
- **发布流程：** [RELEASE_CN.md](RELEASE_CN.md) · 英文：[RELEASE.md](RELEASE.md)
- **安全策略：** [SECURITY_CN.md](SECURITY_CN.md) · 英文：[SECURITY.md](SECURITY.md)
- **行为准则：** [CODE_OF_CONDUCT_CN.md](CODE_OF_CONDUCT_CN.md) · 英文：[CODE_OF_CONDUCT.md](CODE_OF_CONDUCT.md)
- **第三方声明：** [NOTICE_CN.md](NOTICE_CN.md) · 英文：[NOTICE.md](NOTICE.md)

每一对文档中，英文版是记录版本，中文版是它的翻译，两者保持同一章节结构；CI 会检查两侧标题层级是否一致。

## 安装

PhyloSlicer 已发布到 PyPI，多数读者只需：

```bash
pip install phyloslicer             # 核心包（numpy、scipy、pandas、matplotlib）
pip install "phyloslicer[io]"       # + dendropy/biopython 适配器
pip install "phyloslicer[spatial]"  # + geopandas
pip install "phyloslicer[accel]"    # + numba 批量加速内核
```

若从源码检出工作：

```bash
pip install -e .            # 核心包（numpy、scipy、pandas、matplotlib）
pip install -e ".[io]"      # + dendropy/biopython 适配器
pip install -e ".[spatial]" # + geopandas
pip install -e ".[accel]"   # + numba 批量加速内核
pip install -e ".[dev]"     # + pytest、ruff、mypy、pre-commit
```

## 快速上手

先运行内置示例——无需任何外部数据、下载或配置，它正是使用手册逐步演示的流程：

```bash
python examples/quickstart.py
```

下面的代码片段展示如何把同一流程用在**你自己的**文件上（`long_table`、`x`、`y` 分别为长表格式的出现记录表和样区坐标）：

```python
import phyloslicer as ps

tree = ps.TreeArray.from_newick("birds.tre")
mat = ps.io.presence_matrix(long_table, site_col="grid", species_col="species")
adj = ps.spatial.adjacency_from_coords(x, y, method="knn", k=8)

rates = ps.cpd_rate(tree, mat, n_slices=100)      # CpD、PD、pDO + 诊断
post = ps.posterior_rate("posterior_trees/", mat, n_slices=100)
beta = ps.cpb_rate(tree, mat, adj, component="sorensen")
```

命令行：

```bash
phyloslicer rates input.tre sites.csv --rate cpd --n-slices 100 --out rates.csv
phyloslicer slice input.tre --rootward 5.0 --out crown.tre
```

## 测试与验证

```bash
python -m pytest tests/                     # 单元 + 回归测试
python validation/compare.py                # Python 与 treesliceR 等价比对
```

比对集合为 `{PD, PE, CpD, CpE}` 加上 β 族（`CpB`、`CpB_RW`、`r_phylo(index = "PB")`）——14 个 β「分量 × 方法」家族中有 11 个已与 treesliceR 1.1.0 做数值交叉核对。完整覆盖说明与容差依据见 [`validation/NOTES_CN.md`](validation/NOTES_CN.md)。

## 基准测试

`benchmarks/` 收录四套彼此独立的协议及其归档表格。引用其中数字前请先读 [`benchmarks/README_CN.md`](benchmarks/README_CN.md)：有两个同名列在不同文件里含义不同，且只有固定 k 的缩放表是跨语言比较。`python benchmarks/recompute_ratios.py` 会从 CSV 重算文档引用的每一个加速比区间，CI 会执行它。

## 引用

使用 PhyloSlicer 时请同时引用本软件与方法学来源。本包的引用信息见 [`CITATION.cff`](CITATION.cff)。0.1.1 版本 DOI 为 [10.5281/zenodo.23451546](https://doi.org/10.5281/zenodo.23451546)；全部版本通用的 Zenodo 概念 DOI 为 [10.5281/zenodo.23057620](https://doi.org/10.5281/zenodo.23057620)。

> Araujo, M.L., Ferreira, L.G.S.S., Nakamura, G., Coelho, M.T.P., Rangel, T.F.
> (2025) 'treesliceR': a package for slicing phylogenies and inferring
> phylogenetic patterns over evolutionary time. *Ecography* 2025, e07364.
> https://doi.org/10.1111/ecog.07364

## 许可证

代码：BSD-3-Clause（见 [LICENSE](LICENSE)）。文档：CC-BY 4.0。
第三方署名，包括 `treesliceR` 参考值的来源说明：[NOTICE_CN.md](NOTICE_CN.md) ·
英文：[NOTICE.md](NOTICE.md)。

## 作者

曾子超（Zichao Zeng）— 上海交通大学生命科学技术学院 ·
<zengzichao@sjtu.edu.cn> ·
ORCID [0000-0001-6553-970X](https://orcid.org/0000-0001-6553-970X)

Yinzhao Wang — 上海交通大学生命科学技术学院 ·
<wyz@sjtu.edu.cn> ·
ORCID [0000-0001-8715-1386](https://orcid.org/0000-0001-8715-1386)