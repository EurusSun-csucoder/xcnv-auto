# xcnv-auto Benchmark 设计方案

> **定位更新（2026-11-22）**：软件**不单独投稿**，随临床主稿（KI Reports）以 Methods 2.4 + 软件可用性声明一并发表。本方案由「软件论文必备 benchmark」重新定位为**主稿的支持性储备**：Exp 1（扰动实验）建议作为审稿人问询「共识规则是否真的提高精确率」时的定量回应，可放 Supplementary 或后续通信；Exp 2/3 仅在升级为方法学论文时启动。
> 评测引擎已实现（v0.4.4 `xcnv-auto evaluate`），随时可跑。

日期：2026-11-22。状态：设计稿，实验 1 可立即执行，实验 2/3 需真实数据或样本。

---

## 1. 核心主张（benchmark 支撑什么；现作为主稿支持性证据）

软件论文的可发表主张必须与实现能力严格对应。xcnv-auto 是**共识引擎**（非 caller），可主张并需证明的三点：

| 编号 | 主张 | 证明方式 |
|---|---|---|
| C1 | 多 caller 共识在同等召回下**提高精确率**（减少单 caller 假阳性） | 扰动实验（Exp 1）+ 真实数据对比（Exp 2） |
| C2 | 性别感知绝对拷贝数解释**消除 X 染色体男性半合子 gain 的系统性误判** | 阴性对照实验（Exp 1b：故意用"二倍体参考"解释 vs 性别感知解释的状态准确率对比）+ 家系 MLPA truth（Exp 3） |
| C3 | 跨批次/跨 caller 的协调可复现**相同 CNV**（batch-aware concordance） | 分批重跑实验（Exp 2b）+ 家系案例（Exp 3） |

**不可主张**：检测灵敏度优于任何现有 caller（共识引擎不产 read-depth 信号，灵敏度继承自上游 caller）。

## 2. 数据源方案（按可行性排序）

### 2.1 实验 1：扰动实验（无需真实数据，可立即执行，决定性实验）

**原理**：对每个 caller 的调用集注入受控错误，检验共识规则能否剔除注入的 FP 而保留一致的真信号。

- 基底：合成外显子组（内置示例扩展到全 X 染色体 ~800 基因 × 3 家系 × 2 批次）。
- 注入项（每 caller 独立、互不重叠）：
  - FP-1 边界漂移（±1–50 bp）；
  - FP-2 方向翻转（DUP↔DEL）；
  - FP-3 性别误判（男性 X 上的 gain 被标为正常剂量——对应 C2）；
  - FP-4 单 caller 独有噪声（随机 20–50 bp 微 CNV，注入率 0–20% 梯度）。
- 真值：合成基底的已知 CNV 清单。
- 评价指标：precision / recall / F1（注入率梯度曲线）。
- **预期结论**：`--min-callers 2` 时 precision 随注入率上升而显著高于单 caller，recall 不降。

### 2.2 实验 2：公开真实数据（GIAB 路线）

| 数据 | 用途 | 关键约束 |
|---|---|---|
| **GIAB HG002（Ashkenazi son）+ HG005（Chinese son）** | 常染色体 CNV/SV 真值基准 | SV truth 来自长读长组装（svbenchmark 项目），**X 染色体与性染色体的 CNV 真值覆盖有限**［需核实具体版本与覆盖度：GIAB-CNvWG / svbenchmark release］ |
| **1000 Genomes Project CNV map**（Sudmant 2015, Nature） | 群体 CNV 先验背景 | 分辨率粗，只作背景过滤不作 truth |
| **ClinVar CNV**（X 染色体致病/likely pathogenic 条目） | 临床 truth 补充 | 边界精度参差，需按 ≤50% 重叠容忍度分层 |

- 运行对比 caller：GATK gCNV（需 ≥30 样本 cohort——可用 GIAB 系列加上 1000GP 公开 BAM 凑队列）、CNVkit、ExomeDepth、DECoN、XHMM（同一 kit BED：推荐 Agilent/SureSelect V7 或 Illumina TWD 的公开 BAM 子集）。
- 家系模拟：从真实队列抽取父子母组成 trio，赋予 X 连锁分离约束。

### 2.3 实验 2b：跨批次复现

同一批 BAM 按覆盖度/kit 假想切成 2–3 个"批次"，每批独立跑 caller + 框架，评估共识 CNV 在批次间的边界一致性（Jaccard ≥0.9 的比例）。

### 2.4 实验 3：本家系案例（真实 truth = MLPA/RT-PCR）

- 6 名亲属的 MLPA 绝对拷贝数状态作为 **X 染色体 truth**（sex-aware 状态准确率 100% 为目标）；
- 报告框架输出的 family-level consensus 与正交验证链的一致性；
- 这是 C2/C3 的临床级证据（也是主稿的方法部分，互为支撑）。

## 3. 对比 caller 与统一配置

| Caller | 角色 | 配置要点 |
|---|---|---|
| GATK GermlineCNVCaller | 现役主 caller | 每批次独立训练；`DetermineGermlineContigPloidy` 设置性别倍体 |
| CNVkit | 对比 | `--male-reference`；`.call.cns` 输出 |
| ExomeDepth | 对比 | 同批次参照集；1-based 坐标 |
| DECoN | 对比 | 需外显子 FASTA；exon 级 |
| XHMM | 对比 | PCA 归一化；注意 X 处理限制（作为"性别盲 caller"反例展示 C2） |

所有 caller 输出统一转换为框架的 generic TSV（`--call`），坐标经 `--*-coords` 声明；**坐标约定错误是基准评估的常见假阴性来源，须逐 caller 用已知 CNV 校验一次**。

## 4. 评价指标定义（与 evaluate 模块一致）

| 指标 | 定义 |
|---|---|
| TP | 与 truth 重叠 ≥50%（reciprocal）且方向一致 |
| FP | 与 truth 无 ≥50% 重叠、或方向相反 |
| FN | truth 未被召回 |
| exon 级 | truth 覆盖的外显子集合与调用覆盖集合的集合级匹配 |
| 状态准确率（X） | 框架输出的 sex-aware 状态（male CN2=gain 等）与 truth 状态的一致比例 |
| 边界一致性 | 断点差 ≤ 指定容差（默认 ±100 bp）的比例 |
| 跨 caller 一致率 | 两两 caller 间 TP 重合率；共识集 vs 单 caller 集 |

## 5. 交付物与时间线

| 阶段 | 内容 | 依赖 |
|---|---|---|
| W1–2 | Exp 1 扰动实验跑通 + 图表（software 论文主图：precision–FP 注入率曲线） | 无（已随 v0.4.4 提供评测引擎） |
| W3–4 | Exp 2 数据下载与 caller 运行（需 30+ BAM 与算力） | 真实 BAM |
| W5 | Exp 2b/3 + 统计汇总 | Exp 2 |
| W6 | 软件稿成文（BMC Bioinformatics Software 格式：软件功能→设计实现→结果（Exp 1–3 图表）→可用性声明（GitHub+Zenodo DOI）） | 全部 |

## 6. 诚实性边界（写入论文 Limitations）

1. 共识引擎不读取 BAM，灵敏度继承自上游 caller，不与 caller 比灵敏度；
2. X 染色体 CNV truth 覆盖有限（GIAB 系真值以常染色体为主），X 性别感知评价依赖扰动实验与临床 MLPA truth；
3. 扰动实验注入的 FP 模型（边界漂移/方向翻转/噪声 CNV）是理想化近似，不能完全代表真实 caller 错误分布；
4. 单家系 MLPA truth 仅覆盖 1 个位点，不构成通用性能声明。

## 7. 已内置工具（v0.4.4 起）

- `xcnv-auto evaluate --truth truth.tsv --calls caller1=calls1.tsv --calls caller2=calls2.tsv ... [--min-reciprocal 0.5] [--level interval|exon --exons exons.bed]`：输出每 caller 与共识集的 TP/FP/FN、precision/recall/F1、方向一致率（TSV + 控制台摘要），并给出「共识 vs 最优单 caller」对比行。
