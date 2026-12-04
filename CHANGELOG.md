# Changelog — xcnv-auto

本项目的版本演进记录（2026-11-22）。包名：`xcnv` → `xcnv-auto`（v0.2.0 起重命名，加后缀 auto）。

英文版：`CHANGELOG.en.md`（另提供 `CHANGELOG.en.txt` / `CHANGELOG.en.xlsx`，由 `make_changelog_en.py` 生成）。

---

## v0.4.3（当前）— `xcnv-auto`

**类型**：功能新增

**新增**
- 重复致病基因（dosage-sensitive gain）在 HTML 报告中高亮：内置 5 个证据标注条目（SOX3 312000、MECP2 300260 Lubs 型、PLP1 312080、NR0B1 300018、ARX 308350/300215）。
- `report.html`：基因名旁 `DUP-mech` 徽章（悬停显示机制与证据）、检出 DUP 时整行橙色高亮 + 左侧色条、「DUP-mechanism genes hit」统计卡、新增筛选模式 `DUP-mechanism genes only`。
- `gene_scan.tsv` 新增 `gain_pathogenic`、`gain_note` 两列；`GeneScanRecord` 同步字段。
- `examples/example_report_sox3.html` 示例报告。

---

## v0.4.2 — `xcnv-auto`

**类型**：功能新增 + 数据修复

**新增**
- `export-disease-db --group-by theme`：按 肾脏/神经/生殖/血液/代谢/其他 主题排序导出，并生成侧车 `*_theme_summary.tsv`（各主题基因数/条目数/tier 分布）；导出表新增 `theme` 列，可经 `--disease-db` 往返载入。
- `DiseaseAnnotation` 新增 `theme` 属性；`DiseaseDB.grouped_by_theme()`。

**修复**
- 原表 AR 合并条目（300068;313200）与 v0.4.1 拆分条目重复 → 删除合并条目，表规模更正为 **65 基因 / 67 条目**（此前文档误记 68）。
- OTC 主题遗漏 → `metabolic`（尿素循环代谢病）。

---

## v0.4.1 — `xcnv-auto`

**类型**：数据扩展 + 定位更新

**新增**
- 疾病注释表扩展至 **65 基因 / 68 条目**，新增生殖/内分泌方向 7 基因（经 NCBI Gene esummary → elink MedGen → OMIM 概念编码 + omim.org 条目页核验，2026-11-22）：
  AR（300068 雄激素不敏感综合征 / 313200 Kennedy 病）、ANOS1（308700 Kallmann 综合征 1）、SOX3（312000 X 连锁全垂体功能减退——由 SOX3 重复直接致病，CNV gain 疾病范例 / 300123）、BMP15（300510 卵巢发育不全 2 / POI 4）、DIAPH2（300511 POI 2A）、POF1B（300604 POI 2B）、FANCB（300514 Fanconi 贫血 B 组）。
- README / README.en 新增「6.8 适用范围」：核心场景为 X 染色体 WES 外显子级 CNV 检测困难（性别倍体误判、跨批次/跨 caller、家系分批送检）；因规则建立在「区间 × 性别 × 绝对拷贝数」层面，适用于**所有临床与家系分析提示 X 连锁遗传的疾病**。

**修复**
- 纠正既往易错 MIM 编号：BMP15 表型 = 300510（非 300810）；DIAPH2 基因 MIM = 300108；POF1B 基因 MIM = 300603；POF2A 表型 = 300511（关联 DIAPH2）。

**配套手稿**：COL4A5 SCI 文稿 v6 同步（Methods 2.5 / Discussion / Conclusion 泛化表述 + 版本号 0.4.1；44 条参考文献、摘要 200 词、QA 全绿）。

---

## v0.4.0 — `xcnv-auto`

**类型**：功能新增

**新增**
- 按家系/按批次分组汇总：`family_summary.tsv`、`batch_summary.tsv`（`scan.group_hits_by_family` / `group_hits_by_batch` + `report.write_hit_summary`）。
- 自包含 HTML 可视化报告：`html_report.py` → `report.html`（统计卡片 + 共识表 + 全基因扫描表，支持搜索/过滤；红=DUP、蓝=DEL、★=致病基因）。

**修复**
- 重叠/嵌套基因去重：`harmonize.py` 对逗号分隔多基因列表做 split+去重，重叠区多个基因各自单独列出。

---

## v0.3.0 — `xcnv-auto`

**类型**：功能新增

**新增**
- 基因级穷举扫描：`scan.py`（`run_gene_scan` / `build_exon_status_matrix`），对 kit BED 每个基因同时报告缺失+重复，标注疾病/优先级，按优先级+受累排序；未检出 CNV 的致病基因也列出。
- `scan` 子命令；`run` 输出 `gene_scan.tsv`、`exon_status.tsv`。

**修复**
- 多基因 CNV 只取首个基因 → 收集全部不同基因。
- `--call` 用 `:` 分隔 sample/batch 时 Windows 盘符 `C:` 被截断 → `_split_call_path` 识别盘符冒号。

---

## v0.2.0 — `xcnv` → `xcnv-auto`（重命名加后缀 auto）

**类型**：功能新增 + 重命名

**新增**
- OMIM/HPO 致病基因疾病注释与优先级：`disease_data.py`（内置 59 个经核验的 X 连锁致病基因）、`annotate.py`；`annotate` / `export-disease-db` 子命令、`--disease-db`。
- 共识输出新增 `known_disease_gene` / `omim_disease` / `inheritance` / `priority` 列，输出 `disease_annotations.tsv`；样本表可选 `kit` 列（混 kit 报 `mixed_kit_within_family`）。
- 区间→基因坐标回填：`gene_map.py` + `fetch_genes.py`（Ensembl BioMart）+ 内置 GRCh37/GRCh38 基因坐标表；`fetch-gene-annotation` 子命令、`--gene-annotation`。

**重命名**
- 模块 `xcnv` → `xcnv_auto`；发行名 `xcnv` → `xcnv-auto`；CLI `xcnv` → `xcnv-auto`。

---

## v0.1.0 — `xcnv`

**类型**：初始版本

**新增**
- 性别感知、分批、家系级共识 CNV 分析引擎（共识合并，非 caller）：`io_parsers`（GATK gCNV / CNVkit / ExomeDepth / DECoN / 通用 TSV）、`sexaware`（性别基线 + 绝对 CN + 半合/杂合分类）、`harmonize`、`consensus`、`family`、`report`。
- CLI：`run` / `parse` / `harmonize` / `consensus`；内置 PAR 坐标（GRCh37/GRCh38）。

**修复**
- `parse` 子命令缺分析参数崩溃 → `getattr` 默认值。
- 外显子 BED 坐标约定与 `--generic-coords` 错误耦合 → 独立 `--exons-coords`。
- CNVkit `.cns` 的 `gene` 列（实为 G/L 指示符）误当基因名。
- log2→CN 对 CNVkit 性别加倍处理错误 → 4 种 `--x-log2-mode`（self / diploid_female / haploid_male / diploid_sexcorrected）。
- `ConsensusRecord` 缺字段默认值；冗余 `import math`。
