# TCM Database —— 草药-成分-靶点-疾病 四层数据库网站

独立于网络药理学分析平台的数据检索网站，数据取自 **TCMSP** 官方数据库全库：

| 层级 | 规模 | 说明 |
| --- | --- | --- |
| 草药 | 502 味 | TCMSP 全库真实抓取（含药类分类 / 拼音 / 拉丁名 / 性味归经） |
| 成分 | 13728 个 | TCMSP 全库全部成分，含 ADME 参数；其中 OB ≥ 30% 且 DL ≥ 0.18 的**活性成分 2582 个** |
| 靶点 | 1699 个 | UniProt 标准化基因符号，附 SVM / RF 预测分与蛋白注释 |
| 疾病 | 560 种 | TCMSP 靶点-疾病关联（DrugBank 验证子集），经疾病名清洗（564→560） |

> **真实性核验**：全库 502 味药材、13728 个成分（MOL 编号）及 33931 条成分关联、
> 55538 条成分-靶点边、1234 条靶点-疾病边，均已与 TCMSP 原始抓取数据逐条比对，
> **无法核验的边为 0**；演示药材（73 味）与模拟成分（SIM*）已全部清除。
> 核验脚本：`purge_fake_data.py --file data/network_full.json`、`validate_data.py`。

## 功能

- **中药 / 成分 / 靶点 / 疾病** 四个检索页：搜索 + 筛选 + 详情卡；
- **成分页支持全库 / 活性成分切换**：默认只看 OB ≥ 30% 且 DL ≥ 0.18 的活性成分，
  取消勾选可检索 TCMSP 全库 13728 个成分（含 OB/DL 未达标者）；
- **靶点预测页**：TCMSP SVM / RF 双模型预测分检索（约 5.2 万条成分-靶点预测对），
  支持预测分阈值过滤、实验验证筛选与综合分排行图；
- **蛋白三维结构**：全部靶点在线查看 AlphaFold 预测模型（3Dmol.js 可旋转缩放），
  结构文件按需下载；UniProt 未覆盖的靶点自动按蛋白名在线解析登录号；
- **四层联动**：疾病反查靶点、成分、来源中药；成分看靶点与相关疾病；
- **四层网络图**：按中药或按疾病构建可交互网络（含疾病层开关）；
- 成分详情含 PubChem 结构图与结构信息；
- **文献核查与数据来源（各板块）**：每个板块顶部标注数据来源，板块下方列出 PubMed
  检索题录（可点击跳转原文）与 PubMed / CNKI / 万方 检索入口；中药 / 成分 / 靶点 / 疾病
  详情页附「文献证据」——从 PubMed 摘要逐句比对出的原文句子、出处 PMID 与 DOI，
  并标注该关联为「TCMSP 已有」还是「文献新增（待复核）」；
- **大分子成分板块（两个专业子库，文献整理种子数据）**：
  - **多糖/寡糖库**：收录单糖组成、糖苷键连接方式（如 β-(1→3)-葡聚糖主链 + β-(1→6) 分支）、
    分子量分布与主要活性；
  - **小RNA与多肽库**：面向植物外泌体样囊泡（PELNs）跨物种调控研究热点，
    收录金银花 MIR2911、人参囊泡 pgi-MIR6136a-p3 等 miRNA，以及天花粉蛋白、
    灵芝 LZ-8、阿胶胶原肽等多肽/蛋白，附递送方式、跨物种作用机制与证据文献；
- **炮制/煎煮演变库（创新板块，文献趋势整理，共 376 条）**：
  - **煎煮时间曲线（140 条）**：定性趋势（原示意曲线数值已移除，仅保留 trend/shape 定性标注）；
  - **炮制对比（148 条）**：生品 / 炒品 / 炭品的成分差异（如生地黄→熟地黄过程中
    毛蕊花糖苷降解、5-羟甲基糠醛生成；生川乌→制川乌双酯型生物碱下降等），
    仅“文献常见报道”的 22 条保留归一化趋势值（非精确实测），其余为定性趋势；
  - **配伍增溶（88 条）**：单味药 vs 复方共煎的成分溶出变化（如甘草酸增溶黄芩苷、
    小檗碱，经典对药与复方配伍），定性地标注 change 方向（原示意数值已移除）。

## 本地运行

```bash
python -m venv .venv
.venv\Scripts\activate
pip install -r requirements.txt
streamlit run app.py        # http://localhost:8502
```

## 部署

推送到 GitHub 后，在 <https://share.streamlit.io> 新建应用：
仓库选本仓库、分支 `main`、主文件 `app.py` 即可（数据文件已入库，无需额外配置）。

## 数据说明

- `data/network_full.json`：**全库四层网络**（502 味中药 / 13728 个成分 / 1699 个靶点 /
  560 种疾病，90703 条边），网站默认数据源；
- `data/network.json`：活性成分四层网络（OB ≥ 30% 且 DL ≥ 0.18，2582 个成分），
  用于对照与回退；
- `data/target_info.json`：UniProt 蛋白注释（1278 个靶点，含登录号 / 亚细胞定位 / 功能）；
- `data/compound_structures.json`：PubChem 结构信息（当前 3847 个成分的 SMILES / 分子式 / CID /
  2D 结构图；后台 `fetch_structures_full.py --all` 仍在增量补全全库，进度见
  `data/fetch_structures_all.log`）；
- `data/structure_misses.json`：PubChem 查无匹配的成分名（避免重复请求）；
- `data/polysaccharides.json`：多糖/寡糖库（37 条，单糖组成 / 糖苷键 / 分子量分布）；
- `data/smallrna_peptides.json`：小RNA与多肽库（16 条，miRNA / 多肽 / 蛋白 / 酶）；
- `data/processing_evolution.json`：炮制/煎煮演变库（时间曲线 140 条 + 炮制对比 148 条 +
  配伍增溶 88 条；定性趋势为主，仅“文献常见报道”的 22 条炮制对比保留归一化趋势值）；
- `data/literature.json`：各板块代表条目的 PubMed 检索题录（39 个条目 / 108 条题录，
  含命中数、标题、期刊、年份、DOI、PubMed 链接与检索式）；
- `data/literature_evidence.json`：从 PubMed 摘要逐句抽取的**文献证据层**
  （1009 条原文句子，其中 330 条与 TCMSP 原始数据一致，390 条为文献新增关联，
  289 条为文献提及疾病）。每条记录保留 PMID / 标题 / 期刊 / 年份 / DOI / 原文句子，
  并标记 `in_tcmsp`；文献新增关联单独分层、不并入 TCMSP 原始边，需人工复核。

> **CNKI / 万方说明**：两者为订阅数据库，无公开数据接口，且反爬策略限制程序化检索，
> 因此网站只提供一键检索入口（按条目名称直达检索结果页）；PubMed 题录与摘要证据
> 均为 NCBI E-utilities 实时返回，脚本不内置任何人工编造的文献。

### 数据构建 / 补全脚本

| 脚本 | 作用 |
| --- | --- |
| `build_network_full.py` | 由 `tcmsp_full.json` + UniProt 映射构建 `network_full.json`（全库成分） |
| `fetch_target_annotations.py` | 从 UniProt 为全库靶点增量补全蛋白注释（本次补入 717 个靶点） |
| `fetch_structures_full.py` | 从 PubChem 为成分增量补全化学结构（`--all` 覆盖全库） |
| `fetch_literature.py` | 从 PubMed 检索各板块代表条目题录并做成分-靶点共现比对 |
| `build_literature_evidence.py` | 从 PubMed 摘要逐句抽取文献证据，写入 `literature_evidence.json` |
| `purge_fake_data.py` | 逐边真实性审计（`--file` 可审计任意网络文件） |
| `validate_data.py` | 结构 / 引用 / 数值 / 一致性 / 文献层核查，输出 `data/validation_report.json` |
| `build_macromolecules.py` | 大分子两个子库的生成脚本 |
| `build_processing_evolution.py` | 炮制/煎煮演变库的生成脚本 |

> 数据库预测结果仅供科研检索，不构成临床建议。
> 大分子子库为公开文献报道整理的种子数据（非 TCMSP 原始字段），
> 分子量、组成比例与序列随产地/工艺差异较大，科研引用前请核对原始文献。
