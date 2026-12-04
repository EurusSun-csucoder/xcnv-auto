# xcnv-auto — 性别感知、分批、家系级共识 CNV 分析

`xcnv-auto` 是一个 **共识合并分析引擎**：它把多个 CNV caller（GATK gCNV、CNVkit、
ExomeDepth、DECoN 或通用 TSV）的结果统一到同一坐标空间，应用 **X 染色体性别感知**
的绝对拷贝数解释，再跨**测序批次**和**家系成员**联合判定，输出共识 CNV 及明确的
半合子 / 杂合子状态标签。v0.2.0 起内置 **OMIM/HPO 致病基因疾病注释与优先级**，
可对 X 染色体全部基因的外显子 CNV 自动标注相关疾病。

> 注意：`xcnv-auto` 不做 read-depth calling，它消费 caller 的输出，不读取 BAM。

---

## 1. 安装

纯标准库实现，无第三方依赖，Python ≥ 3.8 即可。

```bash
cd xcnv-auto-package
pip install -e .          # 安装后获得 `xcnv-auto` 命令
# 或不安装，直接用模块方式运行：
python -m xcnv_auto --help
```

---

## 2. 快速开始

```bash
xcnv-auto run \
  --samples  samples.tsv \
  --manifest manifest.tsv \
  --exons    exons.bed \
  --exons-gene-col 4 \
  --out      xcnv_auto_out
```

`examples/` 目录下有一套完整的合成示例，可直接运行：

```bash
python -m xcnv_auto run \
  --samples examples/samples.tsv \
  --manifest examples/manifest.tsv \
  --exons examples/exons.bed \
  --exons-gene-col 4 \
  --out examples/out
```

---

## 3. 输入格式

### 3.1 样本表（`--samples`，必填）

TSV，首行为表头，列名大小写不敏感。

| 列 | 别名 | 说明 |
|---|---|---|
| sample_id | sample, id, individual | 样本 ID |
| family_id | family, fam, pedigree | 家系 ID |
| sex | gender | `M` / `F` |
| batch | batch_id, group | 测序/分析批次 |
| kit | kit, capture_kit, library | 捕获 kit（可选，用于跨批次同 kit 校验） |
| father_id | father, paternal_id | 父亲 ID，创始人填 `0` |
| mother_id | mother, maternal_id | 母亲 ID，创始人填 `0` |
| affected | status, phenotype, case | 患病 `1`，健康 `0` |

`affected=1` 的第一个样本会被自动指定为 **先证者（proband）**。

### 3.2 外显子/靶标 BED（`--exons`，可选但推荐）

标准 BED（默认 0-based 半开区间）。第四列为外显子名，第五列（可选）为基因名：

```
chrX	107850000	107850100	EX37	COL4A5
chrX	107855000	107855100	EX38	COL4A5
...
```

通过 `--exons-name-col`（默认 3）、`--exons-gene-col`（默认关闭）指定列（0-based 列号）。
外显子 BED 的坐标约定用 `--exons-coords`（默认 `0based`）指定，与 caller 的 `--*-coords` 相互独立。
提供 BED 时，共识会要求不同样本命中**相同外显子集合**，并把基因名写进输出。

### 3.3 输入清单（`--manifest` 或 `--call`）

**manifest.tsv**（推荐，一次列多个文件）：

```
caller	path	sample_id	batch
gcnv	calls_gcnv.tsv		
generic	calls_generic.tsv		
cnvkit	proband.call.cns	P1	B1
```

- `caller`：`gcnv` / `cnvkit` / `exomedepth` / `decon` / `generic`。
- `path`：相对路径按 manifest 所在目录解析。
- `sample_id`：当文件本身不含样本列时必填（如 CNVkit `.cns`）。
- `batch`：缺省时从样本表回填。

**`--call` 快捷写法**（可重复）：`--call gcnv=calls.tsv --call cnvkit=p.cns:P1:B1`。

### 3.4 各 caller 的列（均大小写不敏感，支持别名）

**GATK gCNV**（`gcnv`，默认 1-based 包含坐标）：

```
SAMPLE	CONTIG	START	END	COPY_NUMBER	TYPE	QS
P1	chrX	107850001	107870100	2	DUP	80
```

**CNVkit**（`.cns`/`.cnr`，默认 0-based）：读 `chromosome/start/end` 与 `cn`
（有 `cn` 用绝对拷贝数，否则用 `log2`）。注意 `.cns` 的 `gene` 列是 `G`/`L`
增益/缺失指示符而非基因名，外显子归属由 `--exons` BED 映射完成。

**ExomeDepth**（`exomedepth`，默认 1-based）：读 `chromosome/start/end` 与
`type`（duplication/deletion）或 `reads.ratio`。

**DECoN**（`decon`，默认 1-based）：读 `Sample/Start.p/End.p/CN`。若输出无染色体列，
需把 `--exons` 指向与 DECoN 相同顺序的外显子 BED 以回填染色体与外显子名。

**通用 TSV**（`generic`，默认 0-based）：

```
sample_id	chrom	start	end	cn	call_type	caller
P1	chrX	107850000	107870100	2	DUP	generic
```

---

## 4. X 染色体解释规则

| 非 PAR 区 | 正常基线 | 重复后 CN | 状态标签 |
|---|---:|---:|---|
| 男性 | 1 | **2** | `hemizygous_gain` |
| 女性 | 2 | **3** | `heterozygous_gain` |

- 缺失：男性 CN=0 → `hemizygous_loss`；女性 CN=1 → `heterozygous_loss`、CN=0 → `homozygous_loss`。
- PAR 区按常染色体处理（基线 2）。
- 只有当 caller **不提供绝对 CN** 时才用 `log2` 换算；换算模式由 `--x-log2-mode` 指定：
  - `self`（默认）：ratio 相对样本自身性别基线，CN = baseline(sex)×2^log2（如 ExomeDepth 的 reads.ratio）；
  - `diploid_female`：log2=0 即 2 拷贝，男性未校正；
  - `haploid_male`：log2=0 即 1 拷贝（男性参考）；
  - `diploid_sexcorrected`：caller 已将男性 X 加倍为二倍体（CNVkit 默认）。
  **CNVkit 始终按 `diploid_sexcorrected` 解释**，其余 caller 遵循 `--x-log2-mode`。

家系级判定会附加**建议性**的 X 连锁分离提示（不硬过滤），例如
`father_to_son_transmission_inconsistent`（父→子 X 连锁不可能）、
`no_maternal_carrier_de_novo_possible`（母方未携带，可能为新发）。

---

## 5. 输出

`xcnv-auto run` 在 `--out` 目录生成：

| 文件 | 内容 |
|---|---|
| `calls_canonical.tsv` | 规范化后的所有输入 call |
| `calls_harmonized.tsv` | 解析为绝对 CN + 生物状态的 call |
| `consensus.tsv` | 每个 (位点 × 家系) 的联合共识（含疾病标注列） |
| `consensus.bed` | 支持的可视化 BED |
| `disease_annotations.tsv` | 命中的基因 → OMIM 疾病/优先级 |
| `gene_scan.tsv` | 每个基因的 DUP/DEL 全量扫描 + 疾病标注 |
| `exon_status.tsv` | 外显子 × 样本 的 CNV 状态矩阵 |
| `family_summary.tsv` | 按家系分组的 CNV 命中汇总 |
| `batch_summary.tsv` | 按批次分组的 CNV 命中汇总 |
| `report.html` | 自包含 HTML 可视化报告 |
| `summary.json` / `summary.txt` | 统计与告警 |

`consensus.tsv` 关键字段：`direction`（DUP/DEL）、`sample_states`
（每个样本的 `hemizygous_gain`/`heterozygous_gain`/`no_call`…）、`sample_cn`
（绝对拷贝数）、`callers`/`batches`、`supported`、`flags`。

---

## 6. 常用选项

| 选项 | 默认 | 说明 |
|---|---|---|
| `--genome-build` | GRCh37 | PAR 注释版本（GRCh37 / GRCh38） |
| `--min-overlap` | 0.5 | 合并位点的最小互叠比例 |
| `--min-exon-overlap` | 0.5 | call 映射到外显子的最小覆盖比例 |
| `--min-callers` | 1 | 支持该位点所需的最少独立 caller 数 |
| `--min-batches` | 0 | 所需最少批次（0=不要求） |
| `--direction` | auto | 强制 `DUP` / `DEL` / `auto` |
| `--x-log2-mode` | self | X 染色体 log2 参考模式（`self`/`diploid_female`/`haploid_male`/`diploid_sexcorrected`） |
| `--disease-db` | 内置表 | 自定义 OMIM/HPO 基因-疾病 TSV |
| `--gene-annotation` | 内置 | 基因坐标 TSV（区间→基因回填，1-based，Ensembl 约定） |
| `--*-coords` | 见上 | 各 caller 的坐标约定（`0based`/`1based`） |

子命令：`run`（全流程）、`parse`、`harmonize`、`consensus`、`annotate`（注释基因列表）、`export-disease-db`（导出内置疾病表）、`fetch-gene-annotation`（抓取基因坐标）、`scan`（基因级全量扫描）、`evaluate`（基准评测：truth vs 多 caller 及其共识集的 TP/FP/FN、P/R/F1、方向一致率；见 `docs/benchmark_plan.md`）。

---

## 6.5 疾病注释与优先级（v0.2.0 新增）

引擎内置一份经核验的 X 连锁致病基因表（v0.4.3：65 基因 / 67 条疾病条目：COL4A5、DMD、FMR1、MECP2、F8、F9、GLA，以及生殖/内分泌方向 AR、ANOS1、SOX3、BMP15、DIAPH2、POF1B、FANCB 等），在共识结果里为每个基因标注：

| 列 | 含义 |
|---|---|
| `known_disease_gene` | 是否已知致病基因（OMIM/HPO 收录）1/0 |
| `omim_disease` | 疾病名 + 遗传方式 + phenotype MIM |
| `inheritance` | XLD / XLR / XL |
| `priority` | `high`（携带者筛查/高频）、`medium`（其他已知）、`none`（未知） |

- **主题分组导出（v0.4.2）**：每条目带 `theme` 列（kidney/neuro/reproductive/blood/metabolic/other）。
  `xcnv-auto export-disease-db --group-by theme --out themed.tsv` 按
  肾脏(3)/神经(32)/生殖(9)/血液(8)/代谢(7)/其他(8) 主题排序输出，并生成
  `themed_theme_summary.tsv`（各主题基因数/条目数/tier 分布）；导出表可直接经
  `--disease-db` 载入，主题随行保留。

- **自动扫描所有 X 基因**：把全外显子捕获 kit 的完整 target BED（含 gene 列，
  用 `--exons-gene-col` 指定）传给 `--exons`，即可对 X 染色体上所有被捕获基因的
  外显子做 CNV 扫描并标注疾病。家系成员跨批次需使用**同一捕获 kit**。
- **无 gene 列的 BED 自动回填基因**：内置 GRCh37/GRCh38 的 X 染色体基因坐标表
  （从 Ensembl BioMart 程序化抓取），当 `--exons` BED 缺 gene 列时按坐标重叠自动
  回填基因符号；也可用 `--gene-annotation my.tsv` 指定，或用
  `xcnv-auto fetch-gene-annotation --build GRCh38 --chrom X` 自行抓取。基于基因 span 的
  映射是近似：基因 span 可能真正重叠（嵌套/反义基因）导致一个区间映射到多个基因（会各自单独列出）；
  且**同一坐标在不同参考版本命中不同基因**（如 X:107,850,000 在 hg19 落在 COL4A5、在 hg38 落在 MID2），
  必须保证 BED 与 `--genome-build` 严格一致。精确定位需外显子级注释或 BED 自带 gene 列。
- 家系内混用不同 kit 时会在 `flags` 提示 `mixed_kit_within_family`（样本表可加可选 `kit` 列）。
- `--disease-db my.tsv` 载入自定义/完整 OMIM/HPO 基因-疾病表；
  `xcnv-auto annotate --genes genes.txt` 单独注释基因列表；
  `xcnv-auto export-disease-db --out omim_x_genes.tsv` 导出内置表。
- 内置表为「精选起始集」，非全量 OMIM；来源见 `xcnv_auto/data/README.md`。致病基因注释会持续更新，临床/发表前需再对 OMIM/HPO 复核。

## 6.6 基因级全量扫描（v0.3.0 新增）

`scan`（以及 `run` 自动输出）对 `--exons` BED 里的**每一个基因**做穷举扫描，同时检测缺失与重复：

- `gene_scan.tsv`：每基因一行，含 `n_exons`、`n_exons_dup`、`n_exons_del`、
  `any_dup`、`any_del`、`samples_dup`、`samples_del`，并自动标注
  `known_disease_gene` / `omim_disease` / `inheritance` / `priority`；按优先级
  （high→medium→none）再按是否命中 CNV 排序，致病基因与受累基因排前面。
- `exon_status.tsv`：外显子 × 样本 的 DUP/DEL 状态矩阵，便于逐外显子核对。
- 未检出 CNV 的致病基因也会列出（`any_dup=0` 且 `any_del=0`），表示「已检查、未发现异常」。
- 独立运行：`xcnv-auto scan --samples ... --manifest ... --exons full_kit.bed --out out/`。

## 6.7 分组汇总与 HTML 报告（v0.4.0 新增）

- `family_summary.tsv`：按家系分组，每行一个 (家系 × 基因 × 方向) 的 CNV 命中，
  含受累样本、疾病标注、优先级，便于核对 X 连锁分离。
- `batch_summary.tsv`：按批次分组，验证跨批次是否一致检出同一 CNV
  （同一 kit、不同批次的先证者与家系成员各自列出）。
- `report.html`：自包含 HTML 可视化报告（无外部依赖），含统计卡片、共识 CNV 表、
  全基因扫描表（支持按基因/疾病搜索，按「含 CNV / 致病基因 / DUP-机制基因」过滤；
  红色=DUP、蓝色=DEL、★=已知致病基因）。

- **重复致病基因高亮（v0.4.3）**：对「拷贝数增加本身即为致病机制」的基因
  （dosage-sensitive gain，内置 5 个：SOX3、MECP2、PLP1、NR0B1、ARX），
  基因名后显示 `DUP-mech` 徽章（悬停显示机制说明与证据来源）；若该基因确实检出
  DUP，整行以橙色高亮并加左侧色条，统计卡增加「DUP-mechanism genes hit」计数，
  筛选器新增「DUP-mechanism genes only」。`gene_scan.tsv` 同步输出
  `gain_pathogenic` 与 `gain_note` 两列。

## 6.8 适用范围（v0.4.1 更新）

- **核心场景**：X 染色体 WES 外显子级 CNV 的检测与解读困难——性别倍体误判、
  男性半合子 gain 在二倍体参考下近似 log2 0、跨批次/跨 caller 结果难以直接比较、
  家系成员分批送检。框架对此提供性别感知绝对拷贝数、跨批次/跨 caller 协调与
  家系联合判定的统一规则。
- **泛化适用**：由于规则建立在「区间 × 性别 × 绝对拷贝数」层面而非特定疾病，
  本框架可用于**所有临床与家系分析提示 X 连锁遗传的疾病**——内置疾病表
  （65 基因/67 条目）已覆盖泌尿/肾脏（COL4A5、OCRL 等）、神经肌肉/神经发育
  （DMD、MECP2、FMR1、CDKL5、ARX、DCX 等）与生殖/内分泌（AR、ANOS1、SOX3、
  BMP15、DIAPH2、POF1B、FANCB 等）方向；新方向通过
  `export-disease-db` 导出后追加即可。

## 7. 局限与注意事项

1. **不是 caller**：检测灵敏度取决于上游 caller；不同 caller 一致性天然偏低，
   共识引擎不能替代 MLPA / long-range PCR / RT-PCR 正交验证。
2. **坐标约定**必须核对：gCNV/ExomeDepth/DECoN 默认 1-based，CNVkit/通用默认 0-based。
3. **不同捕获 kit 的 raw counts 不可直接合并**：建议同一 kit 内按批次分别建模，
   本引擎在 call 层面合并，而非在原始读深层面合并。
4. 男性 X 染色体上的重复在“默认二倍体参考”下 log2 接近 0，容易被误判为正常，
   务必使用绝对 CN 或正确设置 `--x-log2-mode`。
5. 结果用于临床/发表前，需由专业人员复核，并用正交实验确认。

---

## 8. 测试

```bash
python -m unittest discover -s tests -v
```

---

## 9. 目录结构

```
xcnv-auto-package/
├── pyproject.toml
├── README.md
├── README.en.md
├── xcnv_auto/
│   ├── __init__.py  __main__.py  cli.py  version.py  config.py  models.py
│   ├── par_regions.py  intervals.py  sexaware.py  io_parsers.py
│   ├── harmonize.py  family.py  consensus.py  report.py
│   ├── annotate.py  disease_data.py  gene_map.py  fetch_genes.py  scan.py  html_report.py
│   └── data/            # 内置疾病表/基因坐标表快照与数据来源说明
├── tests/
└── examples/
```
