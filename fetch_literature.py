"""从 PubMed（NCBI E-utilities）检索各板块代表条目的真实文献，并做数据比对。

用途：
  1) 为「中药 / 成分 / 靶点 / 疾病 / 大分子 / 炮制 / 数据来源」七个板块
     各取代表条目，实时检索 PubMed，记录命中数与真实题录（可点击跳转）；
  2) 对成分板块做一次**自动比对**：抓取文献摘要，统计摘要中出现的基因符号
     与数据库预测靶点的重合情况（仅作佐证参考，不替代人工审读）。

说明：
  - 所有题录均来自 PubMed 接口实时返回，脚本不内置任何手工编造的文献；
  - CNKI / 万方为订阅数据库，无公开接口，网站仅提供检索入口链接；
  - 输出 data/literature.json。

用法：
  python fetch_literature.py
"""
from __future__ import annotations

import json
import re
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from datetime import date
from pathlib import Path
from typing import Dict, List

HERE = Path(__file__).parent
DATA = HERE / "data"
NETWORK_FULL = DATA / "network_full.json"
OUT = DATA / "literature.json"

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
UA = {"User-Agent": "tcm-database/1.0 (literature check; contact: local)"}
PAUSE = 0.36          # NCBI 无 key 时上限 3 请求/秒
RETMAX = 3            # 每个条目保留的题录数

# 成分检索时排除的通用小分子/缩写（TCMSP 里靶点数虚高，文献检索无区分度）
TRIVIAL = {
    "FMT", "IPA", "GLY", "OXL", "acetic acid", "acetaldehyde", "Azeton", "acetone",
    "formic acid", "ethanol", "methanol", "water", "glycerol", "glycerin",
    "oxalic acid", "citric acid", "succinic acid", "lactic acid", "urea", "glucose",
    "fructose", "sucrose", "malic acid", "propionic acid", "butyric acid",
}
# TCMSP 疾病表中非疾病条目（药物类别 / 占位项）
NON_DISEASE = {"Analgesics", "Antioxidants", "Antineoplastic Agents", "Anti-Inflammatory Agents"}
# 摘要里出现但不是基因名的常见大写词
BLACK_TOKENS = {
    "DNA", "RNA", "MRNA", "MIRNA", "ATP", "ADP", "NAD", "NADH", "TCM", "HPLC",
    "IC50", "EC50", "COVID", "SARS", "USA", "ROS", "GSH", "SOD", "MDA", "ELISA",
    "PCR", "MTT", "LDH", "ANOVA", "SD", "SEM", "CI", "HR", "OR", "PBS", "DMSO",
    "FBS", "DMEM", "COX", "LOX", "NOS", "TNF", "IL", "WHO", "FDA", "SPF", "SD",
    "NMR", "MS", "UV", "PH", "CV", "AUC", "BMI", "PGE2", "NO", "TCMSP", "KEGG",
    "GO", "PPI", "OB", "DL", "TCM", "CHM", "PD", "PK", "ADME", "QSAR", "SAR",
    # 与基因符号撞名的常见医学/实验缩写（避免把 AHR=气道高反应性 误判成基因）
    "AHR", "OVA", "BALF", "BAL", "SPR", "PC", "HP", "NON", "CAT", "TAU", "ARC",
    "INS", "ECG", "EEG", "SBP", "DBP", "WBC", "RBC", "PLT", "HGB", "CK", "AST",
    "ALT", "IHC", "PAS", "HE", "WB", "SPF", "SD", "SEM", "ANOVA",
}


def fetch(url: str) -> bytes:
    req = urllib.request.Request(url, headers=UA)
    with urllib.request.urlopen(req, timeout=40) as resp:
        return resp.read()


def esearch(term: str, retmax: int = RETMAX) -> Dict:
    """返回 {"count": 命中数, "ids": [PMID...]}。"""
    url = EUTILS + "esearch.fcgi?" + urllib.parse.urlencode(
        {"db": "pubmed", "term": term, "retmode": "json", "retmax": retmax,
         "sort": "relevance"})
    try:
        data = json.loads(fetch(url))["esearchresult"]
    except Exception:
        return {"count": 0, "ids": []}
    return {"count": int(data.get("count", 0)), "ids": data.get("idlist", [])}


def esummary(pmids: List[str]) -> List[dict]:
    """批量取题录：标题 / 期刊 / 年份 / 作者 / DOI。"""
    if not pmids:
        return []
    url = EUTILS + "esummary.fcgi?" + urllib.parse.urlencode(
        {"db": "pubmed", "id": ",".join(pmids), "retmode": "json"})
    try:
        data = json.loads(fetch(url)).get("result", {})
    except Exception:
        return []
    out = []
    for pmid in pmids:
        rec = data.get(pmid)
        if not isinstance(rec, dict):
            continue
        doi = ""
        for aid in rec.get("articleids", []):
            if aid.get("idtype") == "doi":
                doi = aid.get("value", "")
        authors = [a.get("name", "") for a in rec.get("authors", [])][:3]
        out.append({
            "pmid": pmid,
            "title": rec.get("title", "").rstrip("."),
            "journal": rec.get("fulljournalname") or rec.get("source", ""),
            "year": (rec.get("pubdate", "") or "")[:4],
            "authors": authors,
            "doi": doi,
            "url": f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/",
            "doi_url": f"https://doi.org/{doi}" if doi else "",
        })
    return out


def efetch_abstracts(pmids: List[str]) -> List[dict]:
    """取摘要文本，用于成分-靶点共现比对。"""
    if not pmids:
        return []
    url = EUTILS + "efetch.fcgi?" + urllib.parse.urlencode(
        {"db": "pubmed", "id": ",".join(pmids), "retmode": "xml"})
    try:
        root = ET.fromstring(fetch(url))
    except Exception:
        return []
    docs = []
    for art in root.iter("PubmedArticle"):
        pmid = art.findtext(".//PMID", "")
        parts = [art.findtext(".//ArticleTitle", "") or ""]
        for ab in art.iter("AbstractText"):
            parts.append("".join(ab.itertext()))
        docs.append({"pmid": pmid, "text": " ".join(parts)})
    return docs


# ------------------------------------------------------------------ 条目选择
def load_db() -> dict:
    net = json.loads(NETWORK_FULL.read_text(encoding="utf-8"))
    return {"nodes": net["nodes"], "edges": net["edges"]}


def pick_items(db: dict) -> Dict[str, List[dict]]:
    """按板块选取代表条目（来自网站自身数据，保证可比对）。"""
    nodes = db["nodes"]
    herbs = {n["data"]["name"]: n["data"] for n in nodes if n["data"]["label"] == "HERB"}
    comps = [n["data"] for n in nodes if n["data"]["label"] == "COMPOUND"]
    tgts = [n["data"] for n in nodes if n["data"]["label"] == "TARGET"]
    diss = [n["data"] for n in nodes if n["data"]["label"] == "DISEASE"]

    hcount: Dict[str, int] = {}
    for e in db["edges"]:
        if e["data"]["label"] == "CONTAINS":
            h = e["data"]["source"].replace("HERB::", "")
            hcount[h] = hcount.get(h, 0) + 1

    herb_items = []
    for h in sorted(hcount, key=lambda x: -hcount[x])[:10]:
        d = herbs[h]
        term = (d.get("latin") or d.get("pinyin") or h).strip()
        herb_items.append({"name": h, "term": term, "db_value": f"{hcount[h]} 个成分"})

    comp_items = []
    for d in sorted(comps, key=lambda x: -x.get("n_targets", 0)):
        name = str(d.get("name", "")).strip()
        if not name or name in TRIVIAL or re.fullmatch(r"[A-Z0-9]{2,5}", name):
            continue
        comp_items.append({"name": name, "term": name,
                           "db_value": f"{d.get('n_targets', 0)} 个靶点"})
        if len(comp_items) == 8:
            break

    tgt_items = []
    for d in sorted(tgts, key=lambda x: -x.get("degree", 0)):
        name = str(d.get("name", "")).strip()
        if not re.fullmatch(r"[A-Za-z0-9.-]+", name):
            continue
        tgt_items.append({"name": name, "term": name,
                          "db_value": f"{d.get('degree', 0)} 个成分"})
        if len(tgt_items) == 8:
            break

    dis_items = []
    for d in sorted(diss, key=lambda x: -x.get("degree", 0)):
        name = str(d.get("name", "")).strip()
        # TCMSP 疾病表混入了“Analgesics”等药物类别与“unspecific”占位项，文献比对时跳过
        if "unspecific" in name.lower() or name in NON_DISEASE:
            continue
        dis_items.append({"name": name, "term": name,
                          "db_value": f"{d.get('degree', 0)} 个靶点"})
        if len(dis_items) == 6:
            break
    return {"herb": herb_items, "compound": comp_items,
            "target": tgt_items, "disease": dis_items}


# ------------------------------------------------------------------ 检索模板
def build_query(board: str, term: str) -> str:
    t = term.replace('"', "")
    if board == "herb":
        return f'"{t}"[Title/Abstract] AND ("traditional Chinese medicine"[Title/Abstract] OR "network pharmacology"[Title/Abstract])'
    if board == "compound":
        return f'"{t}"[Title/Abstract] AND ("traditional Chinese medicine"[Title/Abstract] OR "network pharmacology"[Title/Abstract])'
    if board == "target":
        return (f'"{t}"[Title/Abstract] AND ("traditional Chinese medicine"[Title/Abstract] '
                'OR "herbal medicine"[Title/Abstract] OR phytochemical[Title/Abstract] '
                'OR flavonoid[Title/Abstract])')
    if board == "disease":
        return f'"{t}"[Title/Abstract] AND ("traditional Chinese medicine"[Title/Abstract] OR "herbal medicine"[Title/Abstract])'
    return t


BOARD_META = {
    "herb": ("中药", "TCMSP 药材条目与成分关联"),
    "compound": ("成分", "TCMSP 成分-靶点预测"),
    "target": ("靶点", "UniProt 注释 + TCMSP 预测靶点"),
    "disease": ("疾病", "TCMSP 靶点-疾病关联（DrugBank 子集）"),
    "macro": ("大分子成分", "文献整理的多糖/小RNA 种子数据"),
    "processing": ("炮制/煎煮演变", "文献整理的相对趋势数据"),
    "network": ("四层网络 / 数据来源", "TCMSP 数据库与网络药理学方法"),
}

FIXED_QUERIES = {
    "macro": [
        ("植物外泌体 miRNA",
         '("exosome-like"[Title/Abstract] OR "plant-derived exosome"[Title/Abstract] '
         'OR "plant exosome"[Title/Abstract]) AND (miRNA[Title/Abstract] '
         'OR microRNA[Title/Abstract])'),
        ("中药多糖",
         'polysaccharide[Title/Abstract] AND "traditional Chinese medicine"[Title/Abstract] '
         'AND (immunomodulatory[Title/Abstract] OR "gut microbiota"[Title/Abstract])'),
    ],
    "processing": [
        ("中药炮制",
         '(processing[Title] OR processed[Title]) AND (Aconitum[Title] '
         'OR Rehmannia[Title] OR "Chinese medicine"[Title])'),
        ("煎煮/配伍变化",
         '(decoction[Title/Abstract] OR "co-decoction"[Title/Abstract]) '
         'AND (solubility[Title/Abstract] OR "content change"[Title/Abstract]) '
         'AND "Chinese medicine"[Title/Abstract]'),
    ],
    "network": [
        ("TCMSP 数据库", 'TCMSP[Title/Abstract] AND "traditional Chinese medicine"[Title/Abstract]'),
        ("网络药理学方法", '"network pharmacology"[Title/Abstract] AND "traditional Chinese medicine"[Title/Abstract]'),
        ("草药-成分-靶点数据库", '(database[Title/Abstract] OR database[Title]) AND "traditional Chinese medicine"[Title/Abstract] AND (compound[Title/Abstract] OR ingredient[Title/Abstract])'),
    ],
}


def main() -> None:
    db = load_db()
    items = pick_items(db)
    payload = {
        "meta": {
            "source": "PubMed（NCBI E-utilities：esearch / esummary / efetch）",
            "generated_by": "fetch_literature.py",
            "generated_at": date.today().isoformat(),
            "note": "全部题录为 PubMed 实时检索结果，未做任何人工编造；"
                    "CNKI / 万方为订阅库，无公开接口，网站仅提供检索入口。",
            "retmax_per_item": RETMAX,
        },
        "boards": {},
        "verification": {},
    }
    n_queries = n_cites = 0

    # ---------- 逐板块检索 ----------
    for board, (title, db_note) in BOARD_META.items():
        if board in FIXED_QUERIES:
            entries = [{"name": label, "term": label, "db_value": db_note,
                        "query": q} for label, q in FIXED_QUERIES[board]]
        else:
            entries = [dict(x, query=build_query(board, x["term"]))
                       for x in items[board]]

        out_items = []
        for ent in entries:
            query, relaxed = ent["query"], False
            res = esearch(query)
            time.sleep(PAUSE)
            if res["count"] == 0 and board in ("target", "herb", "compound", "disease"):
                # 精确条件无命中时放宽一次（仍为 PubMed 实时检索，非人工补录）
                query = (f'"{ent["term"]}"[Title/Abstract] AND (herbal[Title/Abstract] '
                         'OR "natural product"[Title/Abstract] OR "Chinese medicine"[Title/Abstract])')
                res = esearch(query)
                relaxed = True
                time.sleep(PAUSE)
            cites = esummary(res["ids"])
            time.sleep(PAUSE)
            n_queries += 1
            n_cites += len(cites)
            out_items.append({
                "name": ent["name"], "term": ent["term"],
                "db_value": ent["db_value"], "query": query,
                "query_relaxed": relaxed,
                "n_hits": res["count"], "citations": cites,
            })
            print(f"[{board}] {ent['name']}: 命中 {res['count']}"
                  f"{'（放宽检索）' if relaxed else ''}，取 {len(cites)} 条")
        payload["boards"][board] = {
            "title": title, "db_note": db_note, "items": out_items,
        }

    # ---------- 成分板块：摘要-靶点共现比对 ----------
    comp_targets: Dict[str, set] = {}
    for e in db["edges"]:
        if e["data"]["label"] == "TARGETS":
            comp_targets.setdefault(e["data"]["source"], set()).add(
                e["data"]["target"].replace("TGT::", ""))
    by_name = {n["data"]["name"]: n["data"] for n in db["nodes"]
               if n["data"]["label"] == "COMPOUND"}

    checks = []
    for ent in payload["boards"]["compound"]["items"][:6]:
        mol = by_name.get(ent["name"], {})
        db_tgts = comp_targets.get(mol.get("id", ""), set())
        res = esearch(ent["query"], retmax=20)
        time.sleep(PAUSE)
        docs = efetch_abstracts(res["ids"])
        time.sleep(PAUSE)
        tokens: set[str] = set()
        for d in docs:
            for tok in re.findall(r"\b[A-Z][A-Z0-9]{1,6}\b", d["text"]):
                if tok not in BLACK_TOKENS:
                    tokens.add(tok)
        matched = sorted(tokens & db_tgts)
        checks.append({
            "name": ent["name"],
            "db_targets": len(db_tgts),
            "abstracts_read": len(docs),
            "matched_targets": matched,
            "overlap": len(matched),
            "note": "自动匹配 PubMed 摘要中的大写基因符号与数据库预测靶点",
        })
        print(f"[比对] {ent['name']}: 摘要 {len(docs)} 篇，共现靶点 {len(matched)}")

    payload["verification"] = {
        "compound_targets": checks,
        "method": "对每个成分取 PubMed 相关度最高的 20 篇摘要，提取大写基因符号"
                  "（去除 DNA/RNA/IC50 等非基因词），与数据库预测靶点求交集。"
                  "共现仅说明文献提及，不等同于实验验证。",
    }
    payload["meta"]["n_queries"] = n_queries
    payload["meta"]["n_citations"] = n_cites

    OUT.write_text(json.dumps(payload, ensure_ascii=False, indent=1), encoding="utf-8")
    print(f"\n已写入 {OUT}（查询 {n_queries} 次，题录 {n_cites} 条，"
          f"{OUT.stat().st_size / 1024:.0f} KB）")


if __name__ == "__main__":
    main()
