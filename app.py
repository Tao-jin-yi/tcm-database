"""TCM Database —— 草药-成分-靶点-疾病 四层数据库网站（独立项目）。

数据来源：TCMSP 官方数据库全库抓取（502 味中药），
  成分含全部 13,728 个 MOL（其中 OB≥30% 且 DL≥0.18 的活性成分 2,582 个），
  靶点经 UniProt 标准化为基因符号并附蛋白注释，
  疾病为 TCMSP 靶点-疾病关联（DrugBank 验证子集）。
本网站为纯数据浏览与检索平台，优先读取 data/network_full.json（全库），
缺失时回退 data/network.json（活性成分）。

启动：streamlit run app.py
"""
from __future__ import annotations

import json
import urllib.parse
from pathlib import Path
from typing import Dict, List, Set

import pandas as pd
import requests
import streamlit as st
import streamlit.components.v1 as components
from st_link_analysis import st_link_analysis
from st_link_analysis.component.styles import EdgeStyle, NodeStyle

HERE = Path(__file__).parent
NETWORK_FILE = HERE / "data" / "network.json"            # 活性成分网络（OB≥30% & DL≥0.18）
NETWORK_FULL_FILE = HERE / "data" / "network_full.json"  # 全库成分网络（TCMSP 全部成分）
TARGET_INFO_FILE = HERE / "data" / "target_info.json"
STRUCTURES_FILE = HERE / "data" / "compound_structures.json"
POLY_FILE = HERE / "data" / "polysaccharides.json"      # 多糖/寡糖库
SRNA_FILE = HERE / "data" / "smallrna_peptides.json"    # 小RNA与多肽库
PC_FILE = HERE / "data" / "processing_evolution.json"   # 炮制/煎煮演变库
LIT_FILE = HERE / "data" / "literature.json"            # PubMed 题录（各板块）
EVID_FILE = HERE / "data" / "literature_evidence.json"  # PubMed 摘要证据（原文句子）
PDB_CACHE = HERE / "data" / "pdb_cache"   # AlphaFold PDB 本地缓存（不入 git）

st.set_page_config(page_title="TCM Database · 草药-成分-靶点-疾病",
                   page_icon="🌿", layout="wide")

# ------------------------------------------------------------------ 数据层
INDEX_CACHE = HERE / "data" / "index.pkl"          # 活性网络索引缓存（不入 git）
INDEX_FULL_CACHE = HERE / "data" / "index_full.pkl"  # 全库网络索引缓存（不入 git）


def _build_db(path: Path) -> dict:
    """解析网络 JSON（活性 / 全库）并建立双向索引。"""
    net = json.loads(path.read_text(encoding="utf-8"))
    node_by_id: Dict[str, dict] = {}
    herbs: Dict[str, dict] = {}          # 药名 -> node data
    compounds: Dict[str, dict] = {}      # MOL_ID -> node data
    targets: Dict[str, dict] = {}        # 基因符号 -> node data
    diseases: Dict[str, dict] = {}       # 疾病名 -> node data
    for n in net["nodes"]:
        d = n["data"]
        node_by_id[d["id"]] = d
        name = d.get("name", "")
        if d["label"] == "HERB":
            herbs[name] = d
        elif d["label"] == "COMPOUND":
            d.setdefault("active", True)   # 活性网络无该字段，默认视为活性
            compounds[d["id"]] = d
        elif d["label"] == "TARGET":
            targets[name] = d
        elif d["label"] == "DISEASE":
            diseases[name] = d

    herb_compounds: Dict[str, List[str]] = {}    # 药名 -> [MOL_ID]
    compound_targets: Dict[str, List[str]] = {}  # MOL_ID -> [基因符号]
    target_compounds: Dict[str, List[str]] = {}  # 基因符号 -> [MOL_ID]
    target_diseases: Dict[str, List[str]] = {}   # 基因符号 -> [疾病名]
    disease_targets: Dict[str, List[str]] = {}   # 疾病名 -> [基因符号]
    edge_scores: Dict[tuple, dict] = {}          # (MOL_ID, 基因) -> svm/rf/validated
    for e in net["edges"]:
        d = e["data"]
        label = d.get("label")
        if label == "CONTAINS":
            herb_compounds.setdefault(
                str(d["source"]).replace("HERB::", ""), []).append(d["target"])
        elif label == "TARGETS":
            comp = str(d["source"])
            tgt = str(d["target"]).replace("TGT::", "")
            compound_targets.setdefault(comp, []).append(tgt)
            target_compounds.setdefault(tgt, []).append(comp)
            if d.get("svm") is not None:
                edge_scores[(comp, tgt)] = {
                    "svm": d.get("svm"), "rf": d.get("rf"),
                    "validated": d.get("validated", False)}
        elif label == "INDICATES":
            tgt = str(d["source"]).replace("TGT::", "")
            dis = str(d["target"]).replace("DIS::", "")
            target_diseases.setdefault(tgt, []).append(dis)
            disease_targets.setdefault(dis, []).append(tgt)

    target_info = {}
    if TARGET_INFO_FILE.exists():
        target_info = json.loads(TARGET_INFO_FILE.read_text(encoding="utf-8"))
    structures = {}
    if STRUCTURES_FILE.exists():
        structures = json.loads(STRUCTURES_FILE.read_text(encoding="utf-8"))
    return {
        "node_by_id": node_by_id, "herbs": herbs, "compounds": compounds,
        "targets": targets, "diseases": diseases,
        "herb_compounds": {k: list(dict.fromkeys(v)) for k, v in herb_compounds.items()},
        "compound_targets": {k: list(dict.fromkeys(v)) for k, v in compound_targets.items()},
        "target_compounds": {k: list(dict.fromkeys(v)) for k, v in target_compounds.items()},
        "target_diseases": {k: sorted(set(v)) for k, v in target_diseases.items()},
        "disease_targets": {k: list(dict.fromkeys(v)) for k, v in disease_targets.items()},
        "edge_scores": edge_scores,
        "target_info": target_info, "structures": structures,
        "meta": net.get("meta", {}),
    }


@st.cache_resource(show_spinner="正在加载 TCMSP 全库数据…")
def load_db() -> dict:
    """加载四层数据库：优先读取预计算索引缓存（pickle），否则重建。

    数据源优先全库（network_full.json：TCMSP 502 味中药的全部成分），
    缺失时回退活性成分网络（network.json）。缓存按数据源与靶点注释的
    修改时间自动失效；冷启动从"解析 20MB JSON + 建索引"降为一次反序列化。
    """
    import pickle

    source = NETWORK_FULL_FILE if NETWORK_FULL_FILE.exists() else NETWORK_FILE
    cache = INDEX_FULL_CACHE if source == NETWORK_FULL_FILE else INDEX_CACHE
    stamps = [source.stat().st_mtime]
    for extra in (TARGET_INFO_FILE, STRUCTURES_FILE):
        if extra.exists():
            stamps.append(extra.stat().st_mtime)
    try:
        if cache.exists() and cache.stat().st_mtime >= max(stamps):
            db_ = pickle.loads(cache.read_bytes())
            if db_.get("version") == 3:
                return db_
    except Exception:
        pass  # 缓存损坏 / 版本不符时重建
    db_ = _build_db(source)
    db_["version"] = 3
    db_["source"] = source.name
    try:
        cache.write_bytes(pickle.dumps(db_))
    except Exception:
        pass  # 云端只读文件系统时仅失去磁盘缓存
    return db_


db = load_db()


@st.cache_data(show_spinner=False)
def _load_json(path: Path) -> dict:
    """读取 JSON 数据文件（缺失时返回空结构）。"""
    if not path.exists():
        return {"meta": {}, "items": []}
    return json.loads(path.read_text(encoding="utf-8"))


poly_data = _load_json(POLY_FILE)      # 多糖/寡糖库
srna_data = _load_json(SRNA_FILE)      # 小RNA与多肽库
pc_data = _load_json(PC_FILE)          # 炮制/煎煮演变库

lit_data = _load_json(LIT_FILE)        # PubMed 题录
evid_data = _load_json(EVID_FILE)      # PubMed 摘要证据
lit_boards = lit_data.get("boards", {})
lit_evidence = evid_data.get("evidence", [])
_EV_BY_SUBJECT: Dict[str, List[dict]] = {}
for _ev in lit_evidence:
    _EV_BY_SUBJECT.setdefault(_ev["subject"], []).append(_ev)

REL_LABEL = {"TARGETS": "作用靶点", "CONTAINS": "含有成分",
             "INDICATES": "关联疾病", "MENTIONS_DISEASE": "提及疾病"}

BOARD_SOURCES = {
    "herb": "**数据来源**：药材名称 / 拼音 / 拉丁名 / 药类 / 成分关联 ← TCMSP 全库抓取（502 味）；"
            "性味 / 归经 / 功效 ← 《中国药典》2020 年版整理（235 味）。",
    "compound": "**数据来源**：成分名称 / OB / DL / ADME 参数 / 靶点关系 ← TCMSP 全库；"
                "化学结构（SMILES、分子式、CID、结构图）← PubChem；"
                "文献证据 ← PubMed 摘要逐句比对。",
    "target": "**数据来源**：预测靶点与 SVM / RF 预测分 ← TCMSP；基因符号与蛋白注释 ← UniProt；"
              "三维结构 ← AlphaFold DB；文献证据 ← PubMed 摘要逐句比对。",
    "pred": "**数据来源**：成分-靶点预测对与 SVM / RF 预测分 ← TCMSP 预测模型；"
            "靶点蛋白三维结构 ← AlphaFold DB；文献证据 ← PubMed 摘要逐句比对。",
    "disease": "**数据来源**：靶点-疾病关联 ← TCMSP（DrugBank 验证子集）；"
               "文献证据 ← PubMed 摘要逐句比对。",
    "macro": "**数据来源**：大分子条目为公开文献整理种子数据（非 TCMSP 原始字段）；"
             "来源中药的性味归经 / 分类来自 TCMSP 全库与《中国药典》2020 年版；"
             "每条附 PubMed 实时检索题录与摘要原句（可点击跳转）。",
    "processing": "**数据来源**：炮制 / 煎煮趋势为公开文献整理的**定性趋势**（原示意数值已移除）；"
                  "仅「文献常见报道」的 22 条炮制对比保留归一化趋势值（非精确实测）；"
                  "药材信息来自 TCMSP 全库与《中国药典》2020 年版；每条附 PubMed 实时检索题录。",
    "network": "**数据来源**：TCMSP 全库四层数据（逐边核验）+ UniProt + PubChem。",
}


def search_links(term: str) -> str:
    """PubMed / CNKI / 万方 一键检索入口（CNKI、万方需机构订阅）。"""
    q = urllib.parse.quote(str(term))
    return (f"[PubMed 检索](https://pubmed.ncbi.nlm.nih.gov/?term={q})　"
            f"[CNKI 知网检索](https://kns.cnki.net/kns8s/search?kw={q})　"
            f"[万方检索](https://s.wanfangdata.com.cn/paper?q={q})")


def board_literature(board: str, expanded: bool = False) -> None:
    """渲染某板块的 PubMed 检索题录（全部可点击跳转原文）。"""
    items = lit_boards.get(board, {}).get("items", [])
    if not items:
        return
    n_cites = sum(len(i.get("citations", [])) for i in items)
    with st.expander(f"📚 板块相关文献（PubMed 题录 {n_cites} 条，点击可跳转原文）",
                     expanded=expanded):
        st.caption(
            f"题录生成日期：{lit_data.get('meta', {}).get('generated_at', '—')}；"
            "全部题录由 NCBI PubMed 接口实时返回，未做人工编造。"
            "CNKI / 万方为订阅数据库，无公开接口，此处仅提供检索入口。")
        for it in items:
            relaxed = "（精确检索无命中，已放宽条件）" if it.get("query_relaxed") else ""
            st.markdown(f"**{it['name']}**　·　数据库记录：{it.get('db_value', '')}　·　"
                        f"PubMed 命中 {it.get('n_hits', 0)} 篇{relaxed}")
            for c in it.get("citations", []):
                doi = f"　[DOI]({c['doi_url']})" if c.get("doi_url") else ""
                st.markdown(f"- [{c['title']}]({c['url']}) — *{c.get('journal', '')}* "
                            f"{c.get('year', '')}{doi}")
            if not it.get("citations"):
                st.caption("PubMed 暂未检索到相关文献。")
            st.markdown("检索入口：" + search_links(it.get("term", it["name"])))
            st.caption(f"检索式：`{it.get('query', '')}`")


def entity_evidence(subject: str, limit: int = 12, expanded: bool = False) -> None:
    """渲染某实体（中药 / 成分 / 靶点 / 疾病）的文献证据（摘要原句 + 出处）。"""
    evs = _EV_BY_SUBJECT.get(subject, [])
    if not evs:
        with st.expander("📖 文献证据（PubMed 摘要逐句比对）", expanded=expanded):
            st.caption("本条目的 PubMed 代表文献中暂未匹配到「同句共现实体」的摘要句。"
                       "可点击下方入口继续检索：")
            st.markdown(search_links(subject))
        return
    n_ok = sum(1 for e in evs if e["in_tcmsp"])
    with st.expander(
            f"📖 文献证据（{len(evs)} 条摘要原句 · {n_ok} 条与 TCMSP 一致 · "
            f"{len(evs) - n_ok} 条为文献新增/提及）", expanded=expanded):
        st.caption(
            "逐句扫描 PubMed 摘要：同一句同时出现本条目与库内实体即记录原句。"
            "「文献新增」= 文献提及但 TCMSP 未直接收录的关联（待人工复核）；"
            "句内共现仅说明文献提及，不等同于实验验证。")
        for e in evs[:limit]:
            tag = "✅ TCMSP 已有" if e["in_tcmsp"] else "🆕 文献新增"
            doi_url = f"https://doi.org/{e['doi']}" if e.get("doi") else ""
            doi = f"　[DOI]({doi_url})" if doi_url else ""
            st.markdown(
                f"- **{REL_LABEL.get(e['relation'], e['relation'])} → {e['object']}**　{tag}\n"
                f"  「{e['sentence']}」\n"
                f"  — *{e.get('journal', '')}* {e.get('year', '')} · "
                f"[PMID {e['pmid']}]({e['url']}){doi}")
        if len(evs) > limit:
            st.caption(f"仅展示前 {limit} 条，共 {len(evs)} 条。")
        st.markdown("更多文献：" + search_links(subject))


# ------------------------------------------------------------------ 通用组件
def csv_download(df: pd.DataFrame, label: str, key: str) -> None:
    """渲染表格 CSV 下载按钮（utf-8-sig 保证 Excel 打开中文不乱码）。"""
    st.download_button(
        f"⬇ 下载{label}（CSV）",
        data=df.to_csv(index=False).encode("utf-8-sig"),
        file_name=f"tcm_{key}.csv", mime="text/csv", key=f"csv_{key}")


def sync_param(key: str, value: str) -> None:
    """把选中状态写入 URL 查询参数（值未变化时不触发重跑）。"""
    if st.query_params.get(key) != value:
        st.query_params[key] = value


def param_option(key: str, options: List[str]) -> int:
    """从 URL 读取默认选中项索引；参数无效时回退 0。"""
    v = st.query_params.get(key)
    return options.index(v) if v in options else 0


class SizedNodeStyle(NodeStyle):
    """节点大小随 data(size) 缩放（度数越大节点越大）。"""

    def dump(self) -> dict:
        d = super().dump()
        d["style"]["width"] = "data(size)"
        d["style"]["height"] = "data(size)"
        d["style"]["font-size"] = 11
        return d


# ------------------------------------------------- 蛋白三维结构（AlphaFold）
@st.cache_data(show_spinner="正在从 AlphaFold 获取蛋白结构…")
def load_alphafold_pdb(accession: str) -> str:
    """按 UniProt 登录号取 AlphaFold 预测的 PDB 文本（带本地缓存）。"""
    PDB_CACHE.mkdir(exist_ok=True)
    cache_file = PDB_CACHE / f"AF-{accession}-F1.pdb"
    if cache_file.exists():
        text = cache_file.read_text(encoding="utf-8", errors="ignore")
        if "ATOM" in text:
            return text
    try:
        resp = requests.get(
            f"https://alphafold.ebi.ac.uk/files/AF-{accession}-F1-model_v6.pdb",
            timeout=45)
    except Exception:
        return ""
    if resp.status_code == 200 and "ATOM" in resp.text:
        try:
            cache_file.write_text(resp.text, encoding="utf-8")
        except Exception:
            pass  # 云端只读文件系统时仅失去磁盘缓存
        return resp.text
    return ""


@st.cache_data(show_spinner=False)
def resolve_accession(target_name: str, protein_hint: str = "") -> str:
    """靶点名 → UniProt 登录号（target_info 未覆盖时按蛋白名全文检索）。

    TCMSP 蛋白命名与 UniProt 官方名常有差异（如
    “5-hydroxytryptamine 1A receptor” vs “5-hydroxytryptamine receptor 1A”），
    用全文检索比精确字段匹配命中率高。
    """
    if protein_hint:
        return protein_hint
    try:
        resp = requests.get(
            "https://rest.uniprot.org/uniprotkb/search",
            params={"query": f"{target_name} AND organism_id:9606 AND reviewed:true",
                    "size": 1, "fields": "accession"},
            timeout=20)
        if resp.status_code == 200:
            results = resp.json().get("results", [])
            if results:
                return results[0]["primaryAccession"]
    except Exception:
        pass
    return ""


def render_protein_3d(pdb_text: str, height: int = 430) -> None:
    """用 3Dmol.js 渲染蛋白三维结构（PDB 内容内联，浏览器无需额外联网）。"""
    html = f"""
<div id="protein-viewer-{height}" style="height:{height}px; width:100%; background:#ffffff;"></div>
<script src="https://3dmol.org/build/3Dmol-min.js"></script>
<script>
  const viewer = $3Dmol.createViewer(document.getElementById("protein-viewer-{height}"),
                                     {{backgroundColor: "white"}});
  viewer.addModel({json.dumps(pdb_text)}, "pdb");
  viewer.setStyle({{}}, {{cartoon: {{color: "spectrum"}}}});
  viewer.zoomTo();
  viewer.render();
</script>
"""
    components.html(html, height=height + 25)


def target_3d_block(picked: str, height: int = 430) -> None:
    """靶点三维结构展示块：解析登录号 → 取 PDB → 渲染。"""
    info = db["target_info"].get(picked.upper(), {})
    acc = info.get("accession") or resolve_accession(picked, info.get("accession", ""))
    if not acc:
        st.info("未能确定该靶点的 UniProt 登录号（多为非人源蛋白或自定义名称），"
                "暂无可靠三维结构。")
        return
    with st.spinner(f"正在获取 {picked}（{acc}）的 AlphaFold 结构…"):
        pdb_text = load_alphafold_pdb(acc)
    if pdb_text:
        st.markdown(f"**AlphaFold 预测模型**（UniProt：`{acc}`），可旋转缩放：")
        render_protein_3d(pdb_text, height=height)
        st.download_button("下载 PDB 结构文件", data=pdb_text,
                           file_name=f"AF-{acc}-F1-model_v6.pdb",
                           mime="chemical/x-pdb", key=f"dl_{acc}_{height}")
    else:
        st.info("AlphaFold DB 暂无该蛋白的预测结构。")

# 侧边栏
with st.sidebar:
    st.title("🌿 TCM Database")
    st.caption("**草药 → 成分 → 靶点 → 疾病** 四层数据库")
    m = db["meta"]
    n_all = len(db["compounds"])
    n_active = sum(1 for d in db["compounds"].values() if d.get("active"))
    st.metric("收录中药", len(db["herbs"]))
    st.metric("成分总数（全库）", n_all)
    st.metric("活性成分（OB/DL 达标）", n_active)
    st.metric("预测靶点", len(db["targets"]))
    st.metric("关联疾病", len(db["diseases"]))
    st.metric("大分子成分",
              len(poly_data.get("items", [])) + len(srna_data.get("items", [])))
    st.caption(f"活性成分口径：OB ≥ {m.get('ob_min', 30):g}% · "
               f"DL ≥ {m.get('dl_min', 0.18):g}\n\n"
               "数据来源：TCMSP 全库真实抓取（成分 / 靶点 / SVM·RF 预测分）"
               "+ UniProt（基因符号与蛋白注释）+ PubChem（化学结构）。\n\n"
               "四层数据已与 TCMSP 原始抓取**逐条核验**（无演示/模拟数据）；"
               "大分子与炮制演变库为文献整理数据（相对值），已明确标注。"
               "结果为数据库预测，不构成临床建议。")

tab_home, tab_herb, tab_comp, tab_macro, tab_tgt, tab_pred, tab_dis, tab_pc, tab_net = st.tabs(
    ["📊 总览", "🌿 中药", "🧪 成分", "🧬 大分子成分", "🎯 靶点",
     "🔬 靶点预测（含 3D 结构）", "🩺 疾病", "🔥 炮制/煎煮演变", "🕸️ 四层网络图"])


def _compound_row(mid: str) -> dict:
    d = db["compounds"].get(mid, {})
    return {
        "成分": d.get("name", mid), "编号": mid,
        "OB(%)": d.get("ob"), "DL": d.get("dl"),
        "分子量": d.get("mw", ""), "靶点数": d.get("n_targets", len(
            db["compound_targets"].get(mid, []))),
        "来源中药数": d.get("n_herbs", ""),
    }


def _disease_chips(names: List[str], limit: int = 60) -> str:
    shown = names[:limit]
    more = f"　…等 {len(names)} 种" if len(names) > limit else ""
    return "、".join(shown) + more


def _macro_herb_table(srcs: List[str]) -> None:
    """展示大分子来源中药在四层小分子网络中的规模（联动）。"""
    link_srcs = [h for h in srcs if h in db["herbs"]]
    if not link_srcs:
        return
    st.subheader("来源中药（联动四层小分子网络）")
    rows = []
    for h in link_srcs:
        mids = db["herb_compounds"].get(h, [])
        tgts = {t for m in mids for t in db["compound_targets"].get(m, [])}
        dis = {d2 for t in tgts for d2 in db["target_diseases"].get(t, [])}
        rows.append({"中药": h, "小分子成分": len(mids),
                     "预测靶点": len(tgts), "关联疾病": len(dis)})
    st.dataframe(pd.DataFrame(rows), hide_index=True, width="stretch")
    st.caption("同一味中药的大分子成分与 TCMSP 小分子成分互为补充；"
               "在“中药”页可检索上述小分子成分。")


def _render_herb_info(herb_info: List[dict]) -> None:
    """展示条目的来源中药元数据（TCMSP 全库 / 《中国药典》2020 年版）。"""
    rows = herb_info or []
    if not rows:
        return
    st.markdown("**来源中药信息**")
    df = pd.DataFrame([{
        "中药": h.get("name", ""), "来源库": h.get("db", ""),
        "拼音": h.get("pinyin") or "—", "拉丁名/英文名": h.get("latin") or "—",
        "分类": h.get("category") or "—",
        "性味": h.get("nature") or "—", "归经": h.get("meridian") or "—",
    } for h in rows])
    st.dataframe(df, hide_index=True, width="stretch")
    for h in rows:
        if h.get("action"):
            st.caption(f"**{h.get('name', '')}** 功效主治：{h['action']}")


def _render_refs(refs: List[dict], title: str = "文献记录（PubMed 实时题录）") -> None:
    """展示结构化文献题录（全部可点击跳转 PubMed / DOI）。"""
    refs = refs or []
    if not refs:
        st.caption("PubMed 暂未检索到该条目的题录。")
        return
    st.markdown(f"**{title}**（{len(refs)} 条）")
    for c in refs:
        doi = f"　[DOI]({c['doi_url']})" if c.get("doi_url") else ""
        authors = ", ".join(c.get("authors", [])[:2])
        st.markdown(
            f"- [{c.get('title', '')}]({c.get('url', '')}) — *{c.get('journal', '')}* "
            f"{c.get('year', '')}" + (f"；{authors}" if authors else "")
            + f"　[PMID {c.get('pmid', '')}]({c.get('url', '')}){doi}")


def _render_abstract_evidence(evs: List[dict]) -> None:
    """展示从文献摘要抽取的原文句子。"""
    if not evs:
        return
    st.markdown("**文献摘要原句**")
    for e in evs:
        st.markdown(f"- 「{e['sentence']}」　[PMID {e['pmid']}]({e['url']})")


# ------------------------------------------------------------------ 总览
with tab_home:
    st.header("TCMSP 全库 · 草药-成分-靶点-疾病四层数据库")
    st.markdown(
        "本网站整合 **TCMSP** 数据库全部 **502 味中药**的四层数据：\n\n"
        "- **草药层**：502 味中药（含药类分类、拼音、拉丁名与性味归经）；\n"
        "- **成分层**：全库成分"
        f"（{len(db['compounds'])} 个，含分子量、AlogP、Caco-2、血脑屏障等 ADME 参数），"
        f"其中口服生物利用度 OB ≥ 30% 且类药性 DL ≥ 0.18 的活性成分 "
        f"{sum(1 for d in db['compounds'].values() if d.get('active'))} 个；\n"
        "- **靶点层**：成分预测作用靶点，已经 UniProt 标准化为基因符号"
        f"（{len(db['targets'])} 个，附 SVM / RF 预测分与 UniProt 蛋白注释）；\n"
        "- **疾病层**：靶点-疾病关联（DrugBank 验证子集，"
        f"{len(db['diseases'])} 种疾病）；\n"
        "- **真实性**：全库 "
        f"{m.get('n_contains', m.get('n_contains_edges', 0)):,} 条成分关联 / "
        f"{m.get('n_targets_edges', m.get('n_target_edges', 0)):,} 条成分-靶点边 / "
        f"{m.get('n_indicates_edges', m.get('n_indicate_edges', 0)):,} 条靶点-疾病边"
        "已与 TCMSP 原始抓取逐条核验（无法核验的边为 0），"
        "已清除演示药材与模拟成分；\n"
        "- **大分子板块**：另附文献整理的两个专业子库——中药多糖/寡糖库"
        f"（{len(poly_data.get('items', []))} 条，收录单糖组成、糖苷键连接方式、分子量分布）"
        "与中药小RNA与多肽库"
        f"（{len(srna_data.get('items', []))} 条，面向植物外泌体跨物种调控研究）；\n"
        "- **炮制/煎煮演变库**：收录煎煮时间-含量曲线、"
        "生品/炒品/炭品炮制对比、单味 vs 复方配伍增溶三类演变数据。")
    if lit_evidence:
        n_ok = sum(1 for e in lit_evidence if e["in_tcmsp"])
        lc1, lc2, lc3 = st.columns(3)
        lc1.metric("文献证据（摘要原句）", len(lit_evidence))
        lc2.metric("与 TCMSP 原始数据一致", n_ok)
        lc3.metric("文献新增 / 提及（待复核）", len(lit_evidence) - n_ok)
        st.caption(
            "文献比对方式：" + evid_data.get("meta", {}).get("method", "") + "　"
            + evid_data.get("meta", {}).get("note", ""))
        with st.expander("🔍 各板块数据来源与文献核查一览", expanded=True):
            _BOARD_ROWS = [
                ("中药", "herb", "herb"), ("成分", "compound", "compound"),
                ("靶点", "target", "target"), ("疾病", "disease", "disease"),
                ("靶点预测", "pred", "compound"),
                ("大分子成分", "macro", "macro"),
                ("炮制 / 煎煮", "processing", "processing"),
                ("四层网络图", "network", "network"),
            ]
            _rows = []
            for _label, _bk, _lk in _BOARD_ROWS:
                _n_cite = sum(len(i.get("citations", []))
                              for i in lit_boards.get(_lk, {}).get("items", []))
                _n_ev = sum(1 for e in lit_evidence if e.get("board") == _lk)
                _rows.append({
                    "板块": _label,
                    "数据来源": BOARD_SOURCES[_bk].replace("**数据来源**：", ""),
                    "PubMed 题录": _n_cite,
                    "文献证据（摘要原句）": _n_ev,
                })
            st.dataframe(pd.DataFrame(_rows), hide_index=True, width="stretch")
            st.markdown(
                f"- **主库真实性**：全库 "
                f"{m.get('n_contains', m.get('n_contains_edges', 0)):,} 条成分关联 / "
                f"{m.get('n_targets_edges', m.get('n_target_edges', 0)):,} 条成分-靶点边 / "
                f"{m.get('n_indicates_edges', m.get('n_indicate_edges', 0)):,} 条靶点-疾病边"
                "已与 TCMSP 原始抓取逐条比对（无法核验 0 条），无演示药材、无 SIM 模拟成分；\n"
                "- **文献真实性**：题录与摘要证据全部由 PubMed 接口实时返回，未人工编造；"
                "文献新增关联单独分层并标注 `in_tcmsp=false`，待人工复核；\n"
                "- **核查脚本**：`purge_fake_data.py`（逐边核验）、`validate_data.py`"
                "（结构 / 引用 / 文献层核查，error=0）。")
    board_literature("network")
    st.divider()
    c1, c2 = st.columns(2)
    with c1:
        st.subheader("关联疾病最多的靶点 Top 20")
        top_t = sorted(db["target_diseases"], key=lambda t: -len(db["target_diseases"][t]))[:20]
        st.bar_chart(pd.DataFrame(
            {"关联疾病数": {t: len(db["target_diseases"][t]) for t in top_t}}))
    with c2:
        st.subheader("成分最多的中药 Top 20")
        top_h = sorted(db["herb_compounds"], key=lambda h: -len(db["herb_compounds"][h]))[:20]
        st.bar_chart(pd.DataFrame(
            {"成分数": {h: len(db["herb_compounds"][h]) for h in top_h}}))
    st.divider()
    st.subheader("疾病-靶点关联数排行 Top 20")
    top_d = sorted(db["disease_targets"], key=lambda d: -len(db["disease_targets"][d]))[:20]
    st.bar_chart(pd.DataFrame(
        {"关联靶点数": {d: len(db["disease_targets"][d]) for d in top_d}}))
    st.caption("以上为数据库预测结果统计，仅供科研检索参考，不构成临床结论。")

# ------------------------------------------------------------------ 中药
with tab_herb:
    st.header("中药浏览")
    st.caption(BOARD_SOURCES["herb"])
    c1, c2 = st.columns([3, 1])
    kw = c1.text_input("搜索中药（名称 / 拼音 / 拉丁名）",
                       placeholder="例如：甘草 / gancao / Glycyrrhiza",
                       help="支持子串匹配，不区分大小写；结果可下载 CSV")
    cats = sorted({v.get("category", "") for v in db["herbs"].values()
                   if v.get("category")})
    cat = c2.selectbox("按药类筛选", ["全部"] + cats,
                       help="TCMSP 按功效划分的药类（解表药、补虚药、清热药等）")
    view = {h: d for h, d in db["herbs"].items()
            if cat == "全部" or d.get("category") == cat}
    if kw.strip():
        needle = kw.strip().lower()
        view = {h: d for h, d in view.items()
                if needle in h.lower()
                or needle in str(d.get("pinyin", "")).lower()
                or needle in str(d.get("latin", "")).lower()}
    st.caption(f"共 **{len(view)}** 味中药")
    if view:
        rows = [{"中药": h, "拼音": d.get("pinyin", ""), "拉丁名": d.get("latin", ""),
                 "药类": d.get("category", ""),
                 "成分数": len(db["herb_compounds"].get(h, [])),
                 "活性成分数": sum(1 for m in db["herb_compounds"].get(h, [])
                                if db["compounds"].get(m, {}).get("active"))}
                for h, d in sorted(view.items())]
        herb_df = pd.DataFrame(rows)
        st.dataframe(herb_df, hide_index=True, width="stretch",
                     height=min(28 * (len(rows) + 1), 460))
        csv_download(herb_df, "中药列表", "herbs")
        herb_names = sorted(view)
        picked = st.selectbox("查看中药详情", herb_names,
                              index=param_option("herb", herb_names),
                              help="选中状态会写入网址，可直接分享给他人")
        sync_param("herb", picked)
        mids = db["herb_compounds"].get(picked, [])
        n_act = sum(1 for m in mids if db["compounds"].get(m, {}).get("active"))
        tgt_set = {t for m in mids for t in db["compound_targets"].get(m, [])}
        dis_set = {d2 for t in tgt_set for d2 in db["target_diseases"].get(t, [])}
        h1, h2, h3, h4 = st.columns(4)
        h1.metric("成分（全库）", len(mids))
        h2.metric("活性成分", n_act)
        h3.metric("作用靶点", len(tgt_set))
        h4.metric("关联疾病", len(dis_set))
        d = view[picked]
        st.markdown(
            f"**拼音**：{d.get('pinyin') or '—'}　**拉丁名**：{d.get('latin') or '—'}　"
            f"**药类**：{d.get('category') or '—'}")
        if d.get("nature") or d.get("meridian") or d.get("action"):
            st.markdown(
                f"**性味**：{d.get('nature') or '—'}　"
                f"**归经**：{d.get('meridian') or '—'}\n\n"
                f"**功效主治**：{d.get('action') or '—'}")
        show_all = st.checkbox("显示全部成分（取消勾选只看活性成分）", value=False,
                               key="herb_show_all",
                               help="全库成分含 OB/DL 未达标的成分，同样来自 TCMSP 原始数据")
        mids_shown = mids if show_all else [m for m in mids
                                            if db["compounds"].get(m, {}).get("active")]
        with st.expander(f"成分（{len(mids_shown)} 个，按靶点数排序）", expanded=True):
            if mids_shown:
                comp_df = pd.DataFrame([_compound_row(m) for m in mids_shown]).sort_values(
                    "靶点数", ascending=False)
                st.dataframe(comp_df, hide_index=True, width="stretch",
                             height=min(28 * (len(comp_df) + 1), 460))
                csv_download(comp_df, f"「{picked}」成分", f"herb_{picked}")
        with st.expander(f"关联疾病（{len(dis_set)} 种）"):
            st.write(_disease_chips(sorted(dis_set)) if dis_set else "—")
        entity_evidence(picked, expanded=False)
    board_literature("herb")

# ------------------------------------------------------------------ 成分
with tab_comp:
    st.header("成分检索（全库 / 活性成分）")
    st.caption(BOARD_SOURCES["compound"])
    c1, c2, c3, c4 = st.columns([2, 1, 1, 1])
    kw = c1.text_input("搜索成分（名称 / 编号）",
                       placeholder="例如：quercetin / MOL000098 / 黄芩苷",
                       help="支持中英文名与 TCMSP 编号子串匹配；结果可下载 CSV")
    ob_min = c2.slider("OB(%) 下限", 0.0, 100.0, 0.0, 5.0,
                       help="OB = 口服生物利用度（Oral Bioavailability，%），"
                            "TCMSP 推荐阈值 ≥ 30%")
    dl_min = c3.slider("DL 下限", 0.0, 1.0, 0.0, 0.05,
                       help="DL = 类药性（Drug-likeness），TCMSP 推荐阈值 ≥ 0.18")
    only_active = c4.checkbox("仅活性成分", value=True,
                              help="勾选＝OB≥30% 且 DL≥0.18 的活性成分；"
                                   "取消勾选可检索 TCMSP 全库全部成分")
    view = {mid: d for mid, d in db["compounds"].items()
            if (not only_active or d.get("active"))
            and (d.get("ob", 0) or 0) >= ob_min and (d.get("dl", 0) or 0) >= dl_min}
    if kw.strip():
        needle = kw.strip().lower()
        view = {mid: d for mid, d in view.items()
                if needle in str(d.get("name", "")).lower()
                or needle in str(d.get("en", "")).lower()
                or needle in mid.lower()}
    st.caption(f"共 **{len(view)}** 个成分（其中活性成分 "
               f"{sum(1 for d in view.values() if d.get('active'))} 个）")
    if view:
        comp_df = pd.DataFrame([_compound_row(mid) for mid in sorted(view)]).sort_values(
            ["靶点数", "OB(%)"], ascending=False)
        st.dataframe(comp_df, hide_index=True, width="stretch",
                     height=min(28 * (len(comp_df) + 1), 460))
        csv_download(comp_df, "成分列表", "compounds")
        comp_labels = [f"{db['compounds'][mid].get('name', mid)}（{mid}）"
                       for mid in sorted(view)]
        pick_i = st.selectbox("查看成分详情", range(len(comp_labels)),
                              format_func=lambda i: comp_labels[i],
                              index=param_option("compound", sorted(view)),
                              help="选中状态会写入网址，可直接分享给他人")
        picked = sorted(view)[pick_i]
        sync_param("compound", picked)
        d = view[picked]
        # 结构信息：优先结构库，其次网络节点内嵌的 PubChem 字段
        struct = db["structures"].get(picked) or {
            k: d[k] for k in ("smiles", "formula", "inchikey", "cid", "img_url")
            if d.get(k)}
        c1, c2 = st.columns([1, 2])
        with c1:
            if struct.get("img_url"):
                st.image(struct["img_url"], caption=d.get("name", picked))
            else:
                st.info("PubChem 暂无该成分的结构图。")
        with c2:
            st.markdown(f"### {d.get('name', picked)}")
            st.markdown(f"**编号**：`{picked}`　**英文名**：{d.get('en') or '—'}")
            m1, m2, m3, m4 = st.columns(4)
            m1.metric("OB(%)", d.get("ob", "—"))
            m2.metric("DL", d.get("dl", "—"))
            m3.metric("分子量", d.get("mw") or struct.get("mw") or "—")
            m4.metric("AlogP", d.get("alogp", "—"))
            st.markdown(
                f"**Caco-2**：{d.get('caco2') or '—'}　**BBB**：{d.get('bbb') or '—'}　"
                f"**H键供体**：{d.get('hdon') or '—'}")
            if struct:
                st.markdown(f"**分子式**：{struct.get('formula') or '—'}　"
                            f"**SMILES**：`{struct.get('smiles') or '—'}`")
                if struct.get("cid"):
                    st.markdown(f"[PubChem 页面（CID {struct['cid']}）]"
                                f"(https://pubchem.ncbi.nlm.nih.gov/compound/{struct['cid']})")
        herbs_of = db["node_by_id"].get(picked, {}).get("herbs") or [
            h for h, ms in db["herb_compounds"].items() if picked in ms]
        st.markdown(f"**来源中药（{len(herbs_of)} 味）**：{'、'.join(herbs_of) or '—'}")
        tids = db["compound_targets"].get(picked, [])
        scores = db["edge_scores"]
        with st.expander(f"预测靶点（{len(tids)} 个，含 SVM / RF 预测分）", expanded=True):
            if tids:
                rows = []
                for t in tids:
                    s = scores.get((picked, t), {})
                    info = db["target_info"].get(t.upper(), {})
                    rows.append({
                        "靶点": t, "蛋白名": info.get("protein", ""),
                        "SVM": s.get("svm", ""), "RF": s.get("rf", ""),
                        "实验验证": "✔" if s.get("validated") else "",
                        "关联疾病数": len(db["target_diseases"].get(t, [])),
                    })
                st.dataframe(pd.DataFrame(rows), hide_index=True,
                             width="stretch", height=min(28 * (len(rows) + 1), 460))
        dis_of = sorted({d2 for t in tids for d2 in db["target_diseases"].get(t, [])})
        with st.expander(f"经靶点关联的疾病（{len(dis_of)} 种）"):
            st.write(_disease_chips(dis_of) if dis_of else "—")
        entity_evidence(str(d.get("name", picked)), expanded=False)
    board_literature("compound")

# ------------------------------------------------------------------ 大分子成分
with tab_macro:
    st.header("中药大分子 / 生物大分子成分")
    st.info("**数据性质说明**：本板块为大分子成分的**文献整理种子数据**"
            "（非 TCMSP 原始字段，与小分子网络分开存储），分为两个子库："
            "多糖/寡糖库（单糖组成 · 糖苷键连接方式 · 分子量分布）与"
            "小RNA与多肽库（面向植物外泌体样囊泡的跨物种调控研究）。"
            "组成比例、分子量与序列随产地/工艺差异较大，科研引用前请核对原始文献。",
            icon="ℹ️")
    st.caption(BOARD_SOURCES["macro"])
    sub_poly, sub_srna = st.tabs(["🍬 多糖 / 寡糖库", "🧬 小RNA与多肽库"])

    # ---------------- 多糖/寡糖库 ----------------
    with sub_poly:
        items = poly_data.get("items", [])
        kinds = poly_data.get("meta", {}).get("kinds", {})
        sources = sorted({s for x in items for s in x.get("sources", [])})
        if not items:
            st.warning("未找到 data/polysaccharides.json，"
                       "请运行 python build_macromolecules.py 生成。")
        else:
            c1, c2, c3, c4 = st.columns(4)
            c1.metric("收录多糖/寡糖", len(items))
            c2.metric("覆盖中药", len(sources))
            c3.metric("多糖", kinds.get("多糖", 0))
            c4.metric("寡糖", kinds.get("寡糖", 0))
            cc1, cc2 = st.columns([1, 3])
            with cc1:
                st.subheader("类别分布")
                st.bar_chart(pd.DataFrame(
                    {"条目数": {k: n for k, n in kinds.items() if n}}))
            with cc2:
                st.subheader("多糖 / 寡糖清单")
                kw = st.text_input("搜索（名称 / 英文名 / 来源中药 / 单糖组成）",
                                   placeholder="例如：黄芪多糖 / glucan / 阿拉伯糖",
                                   help="支持中英文、来源中药与单糖名称子串匹配",
                                   key="poly_kw")
                kf = st.selectbox("按类别筛选", ["全部"] + list(kinds),
                                  help="多糖（DP>10）/ 寡糖（DP 2–10）", key="poly_kind")
                sf = st.selectbox("按来源中药筛选", ["全部"] + sources, key="poly_src")
                view = [x for x in items
                        if (kf == "全部" or x.get("kind") == kf)
                        and (sf == "全部" or sf in x.get("sources", []))]
                if kw.strip():
                    needle = kw.strip().lower()
                    view = [x for x in view if needle in " ".join([
                        x.get("name", ""), x.get("en", ""),
                        " ".join(x.get("sources", [])),
                        " ".join(x.get("monosaccharides", [])),
                        x.get("linkage", ""),
                        " ".join(x.get("activities", []))]).lower()]
                st.caption(f"共 **{len(view)}** 条多糖/寡糖记录")
                if view:
                    poly_df = pd.DataFrame([{
                        "编号": x.get("id", ""), "名称": x.get("name", ""),
                        "英文名": x.get("en", ""), "类别": x.get("kind", ""),
                        "来源中药": "、".join(x.get("sources", [])),
                        "单糖组成": "、".join(x.get("monosaccharides", [])),
                        "糖苷键连接方式": x.get("linkage", ""),
                        "分子量分布": x.get("mw_distribution", ""),
                        "主要活性": "、".join(x.get("activities", [])),
                    } for x in view])
                    st.dataframe(poly_df, hide_index=True, width="stretch",
                                 height=min(28 * (len(poly_df) + 1), 520))
                    csv_download(poly_df, "多糖/寡糖库", "polysaccharides")
                poly_names = [x["name"] for x in view]
                if poly_names:
                    picked_p = st.selectbox("查看多糖/寡糖详情", poly_names,
                                            index=param_option("poly", poly_names),
                                            help="选中状态会写入网址，可分享给他人",
                                            key="poly_pick")
                    sync_param("poly", picked_p)
                    px = next((x for x in view if x["name"] == picked_p), {})
                    st.markdown(
                        f"**英文名**：{px.get('en', '—')}　**类别**：{px.get('kind', '—')}　"
                        f"**来源中药**：{'、'.join(px.get('sources', [])) or '—'}　"
                        f"**TCMSP 收录**：{'是' if px.get('in_tcmsp') else '否（文献数据）'}")
                    st.markdown(f"**单糖组成**：{'、'.join(px.get('monosaccharides', [])) or '—'}")
                    st.markdown(f"**糖苷键连接方式**：{px.get('linkage', '—')}")
                    st.markdown(f"**分子量分布**：{px.get('mw_distribution', '—')}")
                    st.markdown("**主要活性/用途**：" + "、".join(px.get("activities", [])))
                    st.caption(f"**备注**：{px.get('note', '—')}\n\n"
                               f"**数据来源**：{px.get('reference', '—')}")
                    _macro_herb_table(px.get("sources", []))
                    _render_herb_info(px.get("herb_info", []))
                    _render_refs(px.get("references", []))
                    _render_abstract_evidence(px.get("abstract_evidence", []))

    # ---------------- 小RNA与多肽库 ----------------
    with sub_srna:
        items = srna_data.get("items", [])
        kinds = srna_data.get("meta", {}).get("kinds", {})
        sources = sorted({s for x in items for s in x.get("sources", [])})
        if not items:
            st.warning("未找到 data/smallrna_peptides.json，"
                       "请运行 python build_macromolecules.py 生成。")
        else:
            c1, c2, c3, c4 = st.columns(4)
            c1.metric("收录条目", len(items))
            c2.metric("覆盖中药", len(sources))
            c3.metric("miRNA", kinds.get("miRNA", 0))
            c4.metric("多肽/蛋白/酶",
                      kinds.get("多肽", 0) + kinds.get("蛋白质", 0) + kinds.get("酶", 0))
            cc1, cc2 = st.columns([1, 3])
            with cc1:
                st.subheader("类别分布")
                st.bar_chart(pd.DataFrame(
                    {"条目数": {k: n for k, n in kinds.items() if n}}))
            with cc2:
                st.subheader("小RNA 与多肽清单")
                kw = st.text_input("搜索（名称 / 英文名 / 来源中药 / 机制）",
                                   placeholder="例如：MIR2911 / 外泌体 / 免疫调节",
                                   help="支持中英文、来源中药与作用机制子串匹配",
                                   key="srna_kw")
                kf = st.selectbox("按类别筛选", ["全部"] + list(kinds),
                                  help="miRNA / 多肽 / 蛋白质 / 酶", key="srna_kind")
                sf = st.selectbox("按来源中药筛选", ["全部"] + sources, key="srna_src")
                view = [x for x in items
                        if (kf == "全部" or x.get("kind") == kf)
                        and (sf == "全部" or sf in x.get("sources", []))]
                if kw.strip():
                    needle = kw.strip().lower()
                    view = [x for x in view if needle in " ".join([
                        x.get("name", ""), x.get("en", ""),
                        " ".join(x.get("sources", [])), x.get("sequence", ""),
                        x.get("delivery", ""), x.get("mechanism", ""),
                        " ".join(x.get("activities", []))]).lower()]
                st.caption(f"共 **{len(view)}** 条小RNA/多肽记录")
                if view:
                    srna_df = pd.DataFrame([{
                        "编号": x.get("id", ""), "名称": x.get("name", ""),
                        "英文名": x.get("en", ""), "类别": x.get("kind", ""),
                        "来源中药": "、".join(x.get("sources", [])) or "（机制参照）",
                        "序列/结构信息": x.get("sequence", ""),
                        "长度/分子量": x.get("length", ""),
                        "递送方式": x.get("delivery", ""),
                        "跨物种作用机制": x.get("mechanism", ""),
                        "主要活性": "、".join(x.get("activities", [])),
                        "证据/文献": x.get("evidence", ""),
                    } for x in view])
                    st.dataframe(srna_df, hide_index=True, width="stretch",
                                 height=min(28 * (len(srna_df) + 1), 520))
                    csv_download(srna_df, "小RNA与多肽库", "smallrna_peptides")
                srna_names = [x["name"] for x in view]
                if srna_names:
                    picked_s = st.selectbox("查看小RNA/多肽详情", srna_names,
                                            index=param_option("srna", srna_names),
                                            help="选中状态会写入网址，可分享给他人",
                                            key="srna_pick")
                    sync_param("srna", picked_s)
                    sx = next((x for x in view if x["name"] == picked_s), {})
                    st.markdown(
                        f"**英文名**：{sx.get('en', '—')}　**类别**：{sx.get('kind', '—')}　"
                        f"**来源中药**：{'、'.join(sx.get('sources', [])) or '（机制参照）'}　"
                        f"**TCMSP 收录**：{'是' if sx.get('in_tcmsp') else '否（文献数据）'}")
                    st.markdown(f"**序列/结构信息**：{sx.get('sequence', '—')}")
                    st.markdown(f"**长度/分子量**：{sx.get('length', '—')}")
                    st.markdown(f"**递送方式**：{sx.get('delivery', '—')}")
                    st.markdown(f"**跨物种作用机制**：{sx.get('mechanism', '—')}")
                    st.markdown("**主要活性/研究方向**：" + "、".join(sx.get("activities", [])))
                    st.caption(f"**证据等级/文献**：{sx.get('evidence', '—')}\n\n"
                               f"**备注**：{sx.get('note', '—')}\n\n"
                               f"**数据来源**：{sx.get('reference', '—')}")
                    _macro_herb_table(sx.get("sources", []))
                    _render_herb_info(sx.get("herb_info", []))
                    _render_refs(sx.get("references", []))
                    _render_abstract_evidence(sx.get("abstract_evidence", []))
    board_literature("macro")

# ------------------------------------------------------------------ 靶点
with tab_tgt:
    st.header("靶点检索")
    st.caption(BOARD_SOURCES["target"])
    kw = st.text_input("搜索靶点（基因符号 / 蛋白名）",
                       placeholder="例如：TNF / AKT1 / interleukin-6",
                       help="靶点已经 UniProt 标准化为官方基因符号；结果可下载 CSV")
    view = db["targets"]
    if kw.strip():
        needle = kw.strip().lower()
        view = {t: d for t, d in view.items()
                if needle in t.lower()
                or needle in str(db["target_info"].get(t.upper(), {})
                                 .get("protein", "")).lower()}
    st.caption(f"共 **{len(view)}** 个靶点")
    if view:
        tgt_df = pd.DataFrame(
            [{"靶点": t, "蛋白名": db["target_info"].get(t.upper(), {}).get("protein", ""),
              "关联成分数": len(db["target_compounds"].get(t, [])),
              "关联疾病数": len(db["target_diseases"].get(t, []))}
             for t in sorted(view)]).sort_values("关联成分数", ascending=False)
        st.dataframe(tgt_df, hide_index=True, width="stretch",
                     height=min(28 * (len(tgt_df) + 1), 460))
        csv_download(tgt_df, "靶点列表", "targets")
        tgt_names = sorted(view)
        picked = st.selectbox("查看靶点详情", tgt_names,
                              index=param_option("target", tgt_names),
                              help="选中状态会写入网址，可直接分享给他人")
        sync_param("target", picked)
        info = db["target_info"].get(picked.upper())
        if info:
            st.markdown(f"### {picked}　{info.get('protein', '')}")
            m1, m2, m3 = st.columns(3)
            m1.metric("UniProt 登录号", info.get("accession") or "—")
            m2.metric("氨基酸长度", info.get("length") or "—")
            m3.metric("关联疾病", len(db["target_diseases"].get(picked, [])))
            if info.get("accession"):
                st.markdown(f"[在 UniProt 打开](https://www.uniprot.org/uniprotkb/"
                            f"{info['accession']})　"
                            f"[AlphaFold 三维结构](https://alphafold.ebi.ac.uk/entry/"
                            f"{info['accession']})")
            if info.get("locations"):
                st.markdown("**亚细胞定位**：" +
                            "　".join(f"`{x}`" for x in info["locations"]))
            if info.get("function"):
                st.caption(info["function"])
        else:
            st.markdown(f"### {picked}")
            st.caption("UniProt 中暂无该符号的人源已审阅记录。")
        with st.expander("蛋白三维结构（AlphaFold 预测模型，可旋转缩放）"):
            target_3d_block(picked)
        cids = db["target_compounds"].get(picked, [])
        with st.expander(f"作用该靶点的成分（{len(cids)} 个）", expanded=True):
            rows = [_compound_row(c) for c in cids]
            if rows:
                st.dataframe(pd.DataFrame(rows).sort_values(
                    "OB(%)", ascending=False), hide_index=True, width="stretch",
                    height=min(28 * (len(rows) + 1), 460))
        dis_of = db["target_diseases"].get(picked, [])
        with st.expander(f"关联疾病（{len(dis_of)} 种）", expanded=True):
            st.write("、".join(dis_of) if dis_of else "—")
        entity_evidence(picked, expanded=False)
    board_literature("target")

# ------------------------------------------------------------------ 靶点预测
with tab_pred:
    st.header("靶点预测（TCMSP SVM / RF 模型）")
    st.caption(BOARD_SOURCES["pred"])
    st.caption("TCMSP 对每个成分-靶点对给出 **SVM**（支持向量机）与 **RF**（随机森林）"
               "两个独立模型的预测概率分（0-1），并标注是否经**实验验证**（DrugBank）。"
               "选择成分后按预测分排序展示作用靶点，并可直接查看靶点蛋白的三维结构。")

    scores = db["edge_scores"]
    comp_pool = sorted({c for (c, _t) in scores})
    n_pairs = len(scores)
    n_valid = sum(1 for v in scores.values() if v.get("validated"))
    m1, m2, m3 = st.columns(3)
    m1.metric("预测成分-靶点对", f"{n_pairs:,}")
    m2.metric("覆盖成分", len(comp_pool))
    m3.metric("实验验证对", f"{n_valid:,}（{n_valid / n_pairs:.0%}）")

    options = {f"{db['compounds'][c].get('name', c)}（{c}）": c
               for c in comp_pool}
    pick_label = st.selectbox("选择成分（按名称搜索）", sorted(options),
                              help="在框内直接输入即可搜索；选择后下方按预测分排序展示"
                                   "该成分的预测作用靶点")
    picked_comp = options[pick_label]

    c1, c2, c3 = st.columns(3)
    svm_min = c1.slider("SVM 预测分下限", 0.0, 1.0, 0.0, 0.05,
                        help="SVM = 支持向量机模型对“该成分作用于该靶点”的预测概率（0-1）")
    rf_min = c2.slider("RF 预测分下限", 0.0, 1.0, 0.0, 0.05,
                       help="RF = 随机森林模型的预测概率（0-1），与 SVM 相互独立")
    only_validated = c3.checkbox("仅显示实验验证靶点",
                                 help="勾选后只保留 DrugBank 收录的实验验证关系")

    tids = db["compound_targets"].get(picked_comp, [])
    rows = []
    for t in tids:
        s = scores.get((picked_comp, t))
        if s is None:
            s = {"svm": None, "rf": None, "validated": False}
        if s["svm"] is not None and (s["svm"] < svm_min or s["rf"] < rf_min):
            continue
        if only_validated and not s.get("validated"):
            continue
        info = db["target_info"].get(t.upper(), {})
        rows.append({
            "靶点": t,
            "蛋白名": info.get("protein", ""),
            "SVM 预测分": s["svm"] if s["svm"] is not None else "—",
            "RF 预测分": s["rf"] if s["rf"] is not None else "—",
            "综合分": (round((s["svm"] + s["rf"]) / 2, 3)
                     if s["svm"] is not None else "—"),
            "实验验证": "✔" if s.get("validated") else "",
            "关联疾病数": len(db["target_diseases"].get(t, [])),
        })
    st.markdown(f"**{db['compounds'][picked_comp].get('name', picked_comp)}** 的预测靶点："
                f"{len(tids)} 个（当前筛选后 {len(rows)} 个）")
    if rows:
        pred_df = pd.DataFrame(rows).sort_values(
            "综合分", ascending=False, na_position="last")
        st.dataframe(pred_df, hide_index=True, width="stretch",
                     height=min(28 * (len(pred_df) + 1), 460))
        csv_download(pred_df, "预测靶点表", f"pred_{picked_comp}")
        chart_rows = [r for r in rows if r["综合分"] != "—"]
        if chart_rows:
            top = sorted(chart_rows, key=lambda r: -r["综合分"])[:15]
            st.bar_chart(pd.DataFrame(
                {"综合预测分": {r["靶点"]: r["综合分"] for r in top}}))
            st.caption("综合预测分 = (SVM + RF) / 2，柱状图展示前 15 个靶点。")

        st.divider()
        st.subheader("预测靶点的蛋白三维结构")
        pred_t = st.selectbox("选择靶点查看 3D 结构",
                              [r["靶点"] for r in rows])
        target_3d_block(pred_t, height=480)
        if tids:
            dis_of = sorted({d2 for t in tids
                             for d2 in db["target_diseases"].get(t, [])})
            with st.expander(f"该成分经靶点关联的疾病（{len(dis_of)} 种）"):
                st.write(_disease_chips(dis_of) if dis_of else "—")
    else:
        st.info("当前筛选条件下没有靶点，请调低预测分下限或取消验证过滤。")
    entity_evidence(str(db["compounds"].get(picked_comp, {}).get("name", picked_comp)))

# ------------------------------------------------------------------ 疾病
with tab_dis:
    st.header("疾病检索（四层反查）")
    st.caption(BOARD_SOURCES["disease"])
    kw = st.text_input("搜索疾病（英文名，不区分大小写）",
                       placeholder="例如：diabetes / cardiac / leukemia",
                       help="TCMSP 疾病为英文名（MeSH 词表），支持子串匹配")
    view = sorted(db["diseases"],
                  key=lambda d: -len(db["disease_targets"].get(d, [])))
    if kw.strip():
        needle = kw.strip().lower()
        view = [d for d in view if needle in d.lower()]
    st.caption(f"共 **{len(view)}** 种疾病（未输入关键词时按关联靶点数排序）")
    if view:
        disease_names = view[:300]
        options = [f"{d}　关联靶点 {len(db['disease_targets'].get(d, []))} 个"
                   for d in disease_names]
        default_name = st.query_params.get("disease")
        pick = st.selectbox("选择疾病", options,
                            index=disease_names.index(default_name)
                            if default_name in disease_names else 0,
                            help="选中状态会写入网址，可直接分享给他人")
        picked = pick.split("　关联靶点")[0]
        sync_param("disease", picked)
        tids = db["disease_targets"].get(picked, [])
        cids = {c for t in tids for c in db["target_compounds"].get(t, [])}
        herb_count: Dict[str, int] = {}
        for c in cids:
            for h in db["node_by_id"].get(c, {}).get("herbs") or []:
                herb_count[h] = herb_count.get(h, 0) + 1
        st.markdown(f"### {picked}")
        m1, m2, m3 = st.columns(3)
        m1.metric("关联靶点", len(tids))
        m2.metric("相关成分", len(cids))
        m3.metric("来源中药", len(herb_count))
        with st.expander(f"关联靶点（{len(tids)} 个，按关联成分数排序）", expanded=True):
            if tids:
                dis_tgt_df = pd.DataFrame(
                    [{"靶点": t,
                      "蛋白名": db["target_info"].get(t.upper(), {}).get("protein", ""),
                      "关联成分数": len(db["target_compounds"].get(t, [])),
                      "关联疾病数": len(db["target_diseases"].get(t, []))}
                     for t in tids])
                st.dataframe(dis_tgt_df, hide_index=True, width="stretch",
                             height=min(28 * (len(dis_tgt_df) + 1), 460))
                csv_download(dis_tgt_df, f"「{picked}」关联靶点", f"dis_{picked}_targets")
        with st.expander(f"来源中药（{len(herb_count)} 味，按覆盖成分数排序）"):
            if herb_count:
                dis_herb_df = pd.DataFrame(
                    [{"中药": h, "覆盖成分数": n}
                     for h, n in sorted(herb_count.items(), key=lambda kv: -kv[1])])
                st.dataframe(dis_herb_df, hide_index=True, width="stretch",
                             height=min(28 * (len(dis_herb_df) + 1), 460))
                csv_download(dis_herb_df, f"「{picked}」来源中药", f"dis_{picked}_herbs")
                top = dict(sorted(herb_count.items(), key=lambda kv: -kv[1])[:15])
                st.bar_chart(pd.DataFrame({"覆盖成分数": top}).T)
        with st.expander(f"相关成分（{len(cids)} 个）"):
            rows = [_compound_row(c) for c in sorted(cids)]
            if rows:
                st.dataframe(pd.DataFrame(rows).sort_values(
                    "来源中药数", ascending=False), hide_index=True,
                    width="stretch", height=min(28 * (len(rows) + 1), 460))
        entity_evidence(picked, expanded=False)
    board_literature("disease")

# ------------------------------------------------------------------ 炮制/煎煮演变
with tab_pc:
    st.header("中药炮制 / 煎煮过程成分演变")
    st.info("**数据性质说明**：本板块**不是本平台实测数据**，而是公开文献报道的整理：\n\n"
            "- **文献常见报道**（22 条炮制对比）：有明确文献支持的核心案例，"
            "保留归一化趋势值（非精确实测）；\n"
            "- **定性趋势**（其余 354 条）：仅保留文献报道的变化方向 / 趋势类型，"
            "原示意数值已移除，待补实测数据；\n"
            "- 每条附来源药材的 PubMed 实时检索题录，可点击核对原始文献。\n\n"
            "数值随产地、批次、煎煮器具与检测方法差异很大，科研引用前**必须核对原始文献**。", icon="ℹ️")
    st.caption(BOARD_SOURCES["processing"])
    pc_tc = pc_data.get("time_courses", [])
    pc_pr = pc_data.get("processing", [])
    pc_cp = pc_data.get("compatibility", [])
    if not (pc_tc or pc_pr or pc_cp):
        st.warning("未找到 data/processing_evolution.json，"
                   "请运行 python build_processing_evolution.py 生成。")
    else:
        k1, k2, k3 = st.columns(3)
        k1.metric("时间曲线（定性）", len(pc_tc))
        k2.metric("炮制对比",
                  f"{len(pc_pr)} 条（含趋势值 {sum(1 for x in pc_pr if x.get('values'))}）")
        k3.metric("配伍增溶（定性）", len(pc_cp))
        sub_tc, sub_pr, sub_cp = st.tabs(
            ["⏱️ 煎煮时间曲线", "🔥 炮制对比（生品/炒品/炭品）", "⚗️ 配伍增溶（单味 vs 复方）"])

        # ---------- 时间曲线 ----------
        with sub_tc:
            st.caption("说明：煎煮时间条目均为**定性趋势**（原示意数值因无可核验的实测出处已移除），"
                       "每条附该药材的 PubMed 检索题录供核对原始文献。")
            kw_tc = st.text_input("搜索（中药 / 成分 / 趋势）",
                                  placeholder="例如：黄芩 / 皂苷 / 先升后降",
                                  help="支持中药名、成分名与趋势关键词子串匹配",
                                  key="pc_tc_kw")
            tc_view = pc_tc
            if kw_tc.strip():
                needle = kw_tc.strip().lower()
                tc_view = [y for y in pc_tc if needle in " ".join([
                    y.get("herb", ""), y.get("compound", ""), y.get("trend", ""),
                    y.get("qualitative_trend", ""),
                    y.get("note", "")]).lower()]
            st.caption(f"共 **{len(tc_view)}** 条煎煮趋势记录（含实测数值 "
                       f"{sum(1 for y in tc_view if y.get('values'))} 条）")
            herbs_tc = sorted({x["herb"] for x in tc_view})
            if not herbs_tc:
                st.warning("没有匹配的记录，请调整关键词。")
                st.stop()
            c1, c2 = st.columns(2)
            h_tc = c1.selectbox("选择中药", herbs_tc, key="pc_herb")
            cands = [x for x in tc_view if x["herb"] == h_tc]
            c_tc = c2.selectbox("选择成分", [x["compound"] for x in cands],
                                key="pc_comp")
            x = next(y for y in cands if y["compound"] == c_tc)
            st.subheader(f"{x['herb']} · {x['compound']} 煎煮过程变化")
            if x.get("values") and x.get("time_points"):
                st.line_chart(pd.DataFrame(
                    {"相对含量": x["values"]},
                    index=[f"{t} min" for t in x["time_points"]]))
                st.caption(f"数值口径：{x.get('value_type', '—')}")
            else:
                st.info(f"**定性趋势**：{x.get('qualitative_trend') or x.get('trend', '—')}")
            st.caption(f"条件：{x.get('condition', '—')}；文献趋势类型：{x.get('shape', '—')}；"
                       f"数据状态：{x.get('data_status', '—')}")
            st.caption(f"**证据等级**：{x.get('evidence', '—')}　"
                       f"**文献记录**：{len(x.get('references', []))} 条（见下方）")
            _render_refs(x.get("references", []))
            _render_herb_info(x.get("herb_info", []))
            if x.get("values"):
                tc_df = pd.DataFrame({
                    "时间(min)": x["time_points"], "相对含量": x["values"]})
                tc_df["备注"] = [x.get("note", "")] + [""] * (len(tc_df) - 1)
            else:
                tc_df = pd.DataFrame({
                    "项目": ["定性趋势", "文献趋势类型", "数据状态", "备注"],
                    "内容": [x.get("qualitative_trend", ""), x.get("shape", ""),
                             x.get("data_status", ""), x.get("note", "")]})
            st.dataframe(tc_df, hide_index=True, width="stretch")
            csv_download(tc_df, f"「{x['herb']}」{x['compound']} 煎煮趋势",
                         f"pc_tc_{x['id']}")
            with st.expander(f"查看当前筛选下的全部煎煮趋势记录（{len(tc_view)} 条）"):
                all_tc = pd.DataFrame([{
                    "中药": y.get("herb", ""), "成分": y.get("compound", ""),
                    "定性趋势": y.get("qualitative_trend") or y.get("trend", ""),
                    "文献趋势类型": y.get("shape", ""),
                    "含实测数值": "✔" if y.get("values") else "—",
                    "备注": y.get("note", ""),
                } for y in tc_view])
                st.dataframe(all_tc, hide_index=True, width="stretch",
                             height=min(28 * (len(all_tc) + 1), 520))
                csv_download(all_tc, "全部煎煮趋势", "pc_tc_all")

        # ---------- 炮制对比 ----------
        with sub_pr:
            scope = st.radio(
                "数据范围", ["仅文献常见报道（含归一化趋势值）", "全部（含定性趋势）"],
                horizontal=True, key="pc_pr_scope",
                help="“文献常见报道”条目带有归一化趋势值（非精确实测）；"
                     "其余条目已移除原示意数值，仅保留定性趋势，待补实测数据")
            pr_pool = ([x for x in pc_pr
                        if x.get("evidence_level") == "literature_reported"]
                       if scope.startswith("仅") else pc_pr)
            kw_pr = st.text_input("搜索（中药 / 成分 / 炮制品 / 机制）",
                                  placeholder="例如：地黄 / 番泻苷 / 炒炭 / 生物碱",
                                  help="支持中药名、成分名、炮制品名称与机制子串匹配",
                                  key="pc_pr_kw")
            pr_view = pr_pool
            if kw_pr.strip():
                needle = kw_pr.strip().lower()
                pr_view = [y for y in pr_pool if needle in " ".join([
                    y.get("herb", ""), y.get("compound", ""),
                    " ".join(y.get("forms", [])),
                    y.get("note", "")]).lower()]
            st.caption(f"共 **{len(pr_view)}** 条炮制对比记录（含趋势值 "
                       f"{sum(1 for y in pr_view if y.get('values'))} 条 · 定性趋势 "
                       f"{sum(1 for y in pr_view if not y.get('values'))} 条）")
            herbs_pr = sorted({x["herb"] for x in pr_view})
            if not herbs_pr:
                st.warning("没有匹配的记录，请调整关键词。")
                st.stop()
            h_pr = st.selectbox("选择中药（炮制研究）", herbs_pr, key="pc_pr_herb")
            rows_pr = [x for x in pr_view if x["herb"] == h_pr]
            st.subheader(f"{h_pr} 炮制品成分差异")
            for x in rows_pr:
                c1, c2 = st.columns([2, 3])
                with c1:
                    st.markdown(f"**{x['compound']}**（{x.get('direction', '—')}）")
                    if x.get("values"):
                        st.bar_chart(pd.DataFrame(
                            {"相对含量": x["values"]}, index=x["forms"]))
                    else:
                        st.info("定性趋势（无实测数值）")
                with c2:
                    if x.get("values"):
                        st.markdown("　→　".join(
                            f"{f}（{v}）" for f, v in zip(x["forms"], x["values"])))
                    else:
                        st.markdown("　→　".join(x["forms"]) + "："
                                    + (x.get("qualitative_trend") or
                                       x.get("direction", "—")))
                    st.caption(f"{x.get('note', '')}\n\n证据等级：{x.get('evidence', '—')}；"
                               f"数据状态：{x.get('data_status', '—')}")
                    _render_refs(x.get("references", []))
            pr_df = pd.DataFrame([{
                "中药": x["herb"], "炮制品": " → ".join(x["forms"]),
                "成分": x["compound"],
                "相对含量": (" / ".join(str(v) for v in x.get("values", []))
                             if x.get("values") else "—（定性）"),
                "变化方向": x.get("direction", ""), "机制/备注": x.get("note", ""),
                "证据等级": x.get("evidence", ""),
                "数据状态": x.get("data_status", ""),
                "TCMSP收录": "✔" if x.get("in_tcmsp") else "—",
            } for x in rows_pr])
            st.dataframe(pr_df, hide_index=True, width="stretch")
            csv_download(pr_df, f"「{h_pr}」炮制对比", f"pc_pr_{h_pr}")
            if rows_pr:
                _render_herb_info(rows_pr[0].get("herb_info", []))
            with st.expander(f"查看当前筛选下的全部炮制对比记录（{len(pr_view)} 条）"):
                all_pr = pd.DataFrame([{
                    "中药": x["herb"], "炮制品": " → ".join(x["forms"]),
                    "成分": x["compound"],
                    "相对含量": (" / ".join(str(v) for v in x.get("values", []))
                                 if x.get("values") else "—（定性）"),
                    "变化方向": x.get("direction", ""), "机制/备注": x.get("note", ""),
                    "证据等级": x.get("evidence", ""),
                    "数据状态": x.get("data_status", ""),
                    "TCMSP收录": "✔" if x.get("in_tcmsp") else "—",
                } for x in pr_view])
                st.dataframe(all_pr, hide_index=True, width="stretch",
                             height=min(28 * (len(all_pr) + 1), 520))
                csv_download(all_pr, "全部炮制对比", "pc_pr_all")

        # ---------- 配伍增溶 ----------
        with sub_cp:
            st.subheader("单味药 vs 复方共煎：成分溶出变化")
            st.caption("说明：原示意溶出数值因无可核验实测出处已移除，保留文献报道的定性变化方向；"
                       "每条附涉及药材的 PubMed 检索题录，定量数据请查阅原始文献。")
            kw_cp = st.text_input("搜索（复方 / 涉及中药 / 成分 / 机制）",
                                  placeholder="例如：甘草 / 小檗碱 / 增溶 / 白虎汤",
                                  help="支持复方名、中药名、成分名与机制子串匹配",
                                  key="pc_cp_kw")
            cp_view = pc_cp
            if kw_cp.strip():
                needle = kw_cp.strip().lower()
                cp_view = [y for y in pc_cp if needle in " ".join([
                    y.get("formula", ""), " ".join(y.get("herbs", [])),
                    y.get("compound", ""), y.get("note", "")]).lower()]
            st.caption(f"共 **{len(cp_view)}** 条配伍增溶记录（含实测数值 "
                       f"{sum(1 for y in cp_view if y.get('single') is not None)} 条）")
            if not cp_view:
                st.warning("没有匹配的记录，请调整关键词。")
                st.stop()
            cp_df = pd.DataFrame([{
                "配伍/复方": x["formula"], "涉及中药": "、".join(x["herbs"]),
                "目标成分": x["compound"],
                "溶出变化": x.get("qualitative_trend") or x.get("change", ""),
                "机制/备注": x.get("note", ""),
                "文献记录数": len(x.get("references", [])),
            } for x in cp_view])
            st.dataframe(cp_df, hide_index=True, width="stretch",
                         height=min(28 * (len(cp_df) + 1), 520))
            csv_download(cp_df, "配伍增溶数据", "pc_cp")
            pick_cp = st.selectbox("选择配伍查看溶出对比", [x["formula"] for x in cp_view],
                                   key="pc_cp_pick")
            x = next(y for y in cp_view if y["formula"] == pick_cp)
            c1, c2 = st.columns([2, 3])
            with c1:
                if x.get("single") is not None and x.get("combined") is not None:
                    st.bar_chart(pd.DataFrame(
                        {"相对溶出量": {"单味": x["single"],
                                        "复方共煎": x["combined"]}}))
                else:
                    st.info(f"**定性变化**：{x.get('qualitative_trend') or ('复方共煎后溶出' + str(x.get('change', '—')))}")
            with c2:
                if x.get("single") is not None and x.get("combined") is not None:
                    delta = x["combined"] - x["single"]
                    st.markdown(f"**{x['compound']}**：单味 {x['single']} → "
                                f"复方共煎 {x['combined']}（{delta:+d}，{x.get('change', '')}）")
                    st.caption(f"数值口径：{x.get('value_type', '—')}")
                else:
                    st.markdown(f"**{x['compound']}**：{x.get('qualitative_trend') or ('复方共煎后溶出' + str(x.get('change', '—')))}")
                    st.caption(f"数据状态：{x.get('data_status', '—')}")
                st.caption(f"{x.get('note', '')}\n\n证据等级：{x.get('evidence', '—')}")
                st.caption(f"**文献记录**：{len(x.get('references', []))} 条（见下方）")
            _render_refs(x.get("references", []))
            _render_herb_info(x.get("herb_info", []))
            st.caption("说明：复方共煎时成分溶出受 pH、表面活性（如甘草酸）、"
                       "络合与竞争溶解等多因素影响，此处仅呈现文献报道的定性趋势，"
                       "定量数据须核对原始文献。")
    board_literature("processing")

# ------------------------------------------------------------------ 网络图
with tab_net:
    st.header("四层网络可视化")
    st.caption("中药（橙）→ 成分（蓝）→ 靶点（绿）→ 疾病（红）。"
               "点击节点高亮邻居，可拖拽调整布局。")
    st.caption(BOARD_SOURCES["network"])
    board_literature("network")
    mode = st.radio("构建方式", ["按中药", "按疾病"], horizontal=True)
    show_disease = st.checkbox("包含疾病层", value=True)
    max_dis = st.slider("疾病节点上限（按关联数取前 N）", 5, 60, 20)
    comp_cap = st.slider("每味中药最多展示成分数（按靶点数取前 N）", 5, 120, 25,
                         help="全库成分数量很大，限制单味中药的成分数可保证图形流畅")

    nodes: List[dict] = []
    edges: List[dict] = []
    node_ids: Set[str] = set()
    edge_ids: Set[str] = set()

    def add_node(nid: str, label: str, name: str) -> None:
        if nid in node_ids:
            return
        node_ids.add(nid)
        nodes.append({"data": {"id": nid, "label": label, "name": name}})

    def add_edge(eid: str, src: str, dst: str, label: str) -> None:
        if eid in edge_ids:
            return
        edge_ids.add(eid)
        edges.append({"data": {"id": eid, "source": src, "target": dst,
                               "label": label}})

    def add_compound_targets(mid: str) -> None:
        if len(nodes) > 700:          # 保护：超大网络会让浏览器卡死
            return
        d = db["compounds"].get(mid)
        if d:
            add_node(mid, "COMPOUND", d.get("name", mid))
        for t in db["compound_targets"].get(mid, []):
            tid = f"TGT::{t}"
            add_node(tid, "TARGET", t)
            add_edge(f"E::{mid}->{tid}", mid, tid, "TARGETS")

    if mode == "按中药":
        picks = st.multiselect("选择中药（可多选）", sorted(db["herb_compounds"]),
                               default=sorted(db["herb_compounds"])[:2])
        for h in picks:
            hid = f"HERB::{h}"
            add_node(hid, "HERB", h)
            mids = sorted(db["herb_compounds"].get(h, []),
                          key=lambda m: -db["compounds"].get(m, {}).get("n_targets", 0))
            for mid in mids[:comp_cap]:
                add_edge(f"E::{hid}->{mid}", hid, mid, "CONTAINS")
                add_compound_targets(mid)
    else:
        dis_pool = sorted(db["disease_targets"],
                          key=lambda d: -len(db["disease_targets"][d]))
        pick = st.selectbox("选择疾病", [f"{d}　关联靶点 {len(db['disease_targets'][d])} 个"
                                    for d in dis_pool])
        picked_dis = pick.split("　关联靶点")[0]
        did = f"DIS::{picked_dis}"
        add_node(did, "DISEASE", picked_dis)
        for t in db["disease_targets"].get(picked_dis, []):
            tid = f"TGT::{t}"
            add_node(tid, "TARGET", t)
            add_edge(f"E::{tid}->{did}", tid, did, "INDICATES")
            for c in db["target_compounds"].get(t, [])[:15]:
                add_compound_targets(c)

    if show_disease and mode == "按中药":
        tgt_ids = {n["data"]["id"] for n in nodes if n["data"]["label"] == "TARGET"}
        dis_count: Dict[str, int] = {}
        for t in tgt_ids:
            for d2 in db["target_diseases"].get(str(t).replace("TGT::", ""), []):
                dis_count[d2] = dis_count.get(d2, 0) + 1
        for d2, _ in sorted(dis_count.items(), key=lambda kv: -kv[1])[:max_dis]:
            did = f"DIS::{d2}"
            add_node(did, "DISEASE", d2)
        tgt_set = {str(n["data"]["id"]).replace("TGT::", "") for n in nodes
                   if n["data"]["label"] == "TARGET"}
        for t in tgt_set:
            for d2 in db["target_diseases"].get(t, []):
                if f"DIS::{d2}" in node_ids:
                    add_edge(f"E::TGT::{t}->DIS::{d2}", f"TGT::{t}",
                             f"DIS::{d2}", "INDICATES")

    if not nodes:
        st.warning("请先选择中药或疾病。")
    else:
        # 节点大小 = 层级基数 + 度数加成（关联越多节点越大）
        degree: Dict[str, int] = {}
        for e in edges:
            degree[e["data"]["source"]] = degree.get(e["data"]["source"], 0) + 1
            degree[e["data"]["target"]] = degree.get(e["data"]["target"], 0) + 1
        base_size = {"HERB": 54, "COMPOUND": 34, "TARGET": 34, "DISEASE": 44}
        for n in nodes:
            d = n["data"]
            d["size"] = base_size.get(d["label"], 34) \
                + min(degree.get(d["id"], 0), 25) * 1.6
        if len(nodes) > 400:
            st.warning(f"当前网络共 {len(nodes)} 个节点、{len(edges)} 条边，"
                       "图形较复杂，渲染与拖动可能卡顿；"
                       "建议减少选中中药数量或调低疾病节点上限。")
        node_styles = [
            SizedNodeStyle("HERB", "#E67E22", "name", "store"),
            SizedNodeStyle("COMPOUND", "#2A629A", "name", "science"),
            SizedNodeStyle("TARGET", "#16A085", "name", "medical_services"),
            SizedNodeStyle("DISEASE", "#C0392B", "name", "sick"),
        ]
        edge_styles = [
            EdgeStyle("CONTAINS", directed=True),
            EdgeStyle("TARGETS", directed=True),
            EdgeStyle("INDICATES", directed=True),
        ]
        st_link_analysis({"nodes": nodes, "edges": edges},
                         layout="cose", node_styles=node_styles,
                         edge_styles=edge_styles, height=640, key="tcm_net")
        st.caption(f"当前网络：{len(nodes)} 个节点、{len(edges)} 条边。"
                   "节点大小代表关联数量（度数）；颜色 + 图标区分层级："
                   "橙＝中药、蓝＝成分、青＝靶点、红＝疾病；"
                   "点击节点高亮邻居，双击展开邻居。")
