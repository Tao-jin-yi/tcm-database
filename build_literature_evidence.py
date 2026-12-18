"""从 PubMed 摘要中抽取文献证据，写入 data/literature_evidence.json。

做什么：
  1) 沿用 fetch_literature.py 的板块代表条目（中药 / 成分 / 靶点 / 疾病），
     对每个条目取 PubMed 相关度最高的 20 篇文献；
  2) 用 efetch 取回真实摘要，逐句扫描：
     - 同一句中同时出现「数据库已有实体」即记录为一条证据（保留原文句子）；
     - 成分-靶点 → TARGETS；中药-成分 → CONTAINS；靶点-疾病 → INDICATES；
     - 同时记录该关系是否已存在于 TCMSP 库内（in_tcmsp）；
       in_tcmsp=false 的即为「文献新增关联」，单独标注，供人工复核；
  3) 每条证据都带 PMID / 标题 / 期刊 / 年份 / DOI / 原文句子，可点击跳转原文献。

说明：
  - 摘要原文全部来自 PubMed 实时返回，脚本不做任何改写或编造；
  - 句内共现只是「文献提及」，不等同于实验验证，页面会如实标注；
  - 不与 TCMSP 原始边混存：文献证据单独成层（literature_evidence.json）。

用法：
  python build_literature_evidence.py
"""
from __future__ import annotations

import hashlib
import json
import re
import time
import urllib.parse
import xml.etree.ElementTree as ET
from datetime import date
from pathlib import Path
from typing import Dict, List, Set, Tuple

import fetch_literature as FL

HERE = Path(__file__).parent
DATA = HERE / "data"
OUT = DATA / "literature_evidence.json"
RETMAX = 20            # 每个条目读取的摘要数
MAX_PER_SUBJECT = 80   # 每个条目保留的证据上限
PAUSE = 0.36


class TermIndex:
    """词首索引 + 完整正则校验，避免对每句逐条匹配上万个实体名。"""

    def __init__(self, mapping: Dict[str, List[str]]):
        self.patterns: Dict[str, List[re.Pattern]] = {}
        self.first: Dict[str, Set[str]] = {}
        for key, terms in mapping.items():
            pats = [re.compile(re.escape(t), re.IGNORECASE) for t in terms]
            self.patterns[key] = pats
            for t in terms:
                m = re.search(r"[A-Za-z0-9]+", t)
                if m:
                    self.first.setdefault(m.group(0).lower(), set()).add(key)

    def find(self, sentence: str) -> List[str]:
        tokens = set(re.findall(r"[a-z0-9]+", sentence.lower()))
        cands: Set[str] = set()
        for tok in tokens:
            cands |= self.first.get(tok, set())
        return [k for k in cands if any(p.search(sentence) for p in self.patterns[k])]


def efetch_full(pmids: List[str]) -> List[dict]:
    """取回完整摘要与题录字段（空结果/网络异常时重试一次）。"""
    if not pmids:
        return []
    url = FL.EUTILS + "efetch.fcgi?" + urllib.parse.urlencode(
        {"db": "pubmed", "id": ",".join(pmids), "retmode": "xml"})
    root = None
    for attempt in range(2):
        try:
            root = ET.fromstring(FL.fetch(url))
            break
        except Exception:
            if attempt == 0:
                time.sleep(1.5)
    if root is None:
        return []
    out = []
    for art in root.iter("PubmedArticle"):
        pmid = art.findtext(".//PMID", "")
        title_el = art.find(".//ArticleTitle")
        title = "".join(title_el.itertext()) if title_el is not None else ""
        journal = art.findtext(".//Journal/Title", "") or ""
        year = art.findtext(".//JournalIssue/PubDate/Year", "") or ""
        if not year:
            year = (art.findtext(".//JournalIssue/PubDate/MedlineDate", "") or "")[:4]
        doi = ""
        for aid in art.iter("ArticleId"):
            if aid.get("IdType") == "doi":
                doi = aid.text or ""
                break
        parts = []
        for ab in art.iter("AbstractText"):
            parts.append("".join(ab.itertext()))
        out.append({
            "pmid": pmid, "title": title.rstrip("."), "journal": journal,
            "year": year, "doi": doi,
            "url": f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/",
            "abstract": " ".join(parts),
        })
    return out


def split_sentences(text: str) -> List[str]:
    """英文摘要分句（保留 30-600 字符的完整句）。"""
    parts = re.split(r"(?<=[.!?])\s+(?=[A-Z0-9(])", text)
    return [p.strip() for p in parts if 30 <= len(p.strip()) <= 600]


# 中药-成分关系需要句子出现「含有/来源」等提示词，避免只共现就误判为含有
CUE_CONTAINS = re.compile(
    r"\b(contain\w*|isolat\w*|deriv\w*|extract\w*|constituent\w*|component\w*|"
    r"abundant|rich in|source|present in|found in|identif\w*|obtained from|"
    r"major compound\w*|active compound\w*)\b", re.IGNORECASE)


def token_targets(sentence: str, target_set: Set[str]) -> List[str]:
    """从句子中提取属于数据库靶点的基因符号（大写 token）。"""
    out = []
    for tok in re.findall(r"\b[A-Z][A-Z0-9]{1,6}\b", sentence):
        if tok in target_set and tok not in FL.BLACK_TOKENS:
            out.append(tok)
    return out


def main() -> None:
    db = FL.load_db()
    items = FL.pick_items(db)

    # ---------- 数据库索引 ----------
    nodes = db["nodes"]
    comps = {n["data"]["name"]: n["data"]["id"] for n in nodes
             if n["data"]["label"] == "COMPOUND" and n["data"].get("name")}
    targets = {n["data"]["name"]: n["data"] for n in nodes
               if n["data"]["label"] == "TARGET"}
    target_set = set(targets)
    diseases = {n["data"]["name"]: n["data"] for n in nodes
                if n["data"]["label"] == "DISEASE"}
    herbs = {n["data"]["name"]: n["data"] for n in nodes
             if n["data"]["label"] == "HERB"}

    # ---------- 关系索引（判断 in_tcmsp） ----------
    comp_targets: Set[Tuple[str, str]] = set()
    herb_comps: Dict[str, Set[str]] = {}
    tgt_diseases: Set[Tuple[str, str]] = set()
    for e in db["edges"]:
        d = e["data"]
        if d["label"] == "TARGETS":
            comp_targets.add((str(d["source"]), str(d["target"]).replace("TGT::", "")))
        elif d["label"] == "CONTAINS":
            herb_comps.setdefault(str(d["source"]).replace("HERB::", ""), set()).add(str(d["target"]))
        elif d["label"] == "INDICATES":
            tgt_diseases.add((str(d["source"]).replace("TGT::", ""),
                              str(d["target"]).replace("DIS::", "")))

    # 中药 → 可达靶点（经其成分-靶点边传导，用于判断文献中「中药-靶点」是否可由库内数据支撑）
    mol_tgts: Dict[str, Set[str]] = {}
    for mol, t in comp_targets:
        mol_tgts.setdefault(mol, set()).add(t)
    herb_targets: Dict[str, Set[str]] = {
        h: {t for m in mols for t in mol_tgts.get(m, set())}
        for h, mols in herb_comps.items()
    }

    # ---------- 实体索引 ----------
    # 全大写缩写/过短名称（如 NON、PPI、PC）在摘要里极易误匹配，不作为成分实体识别
    ambiguous = re.compile(r"^[A-Z0-9()\-\[\],.]+$")
    comp_index = TermIndex({n: [n] for n in comps
                            if len(n) >= 4 and not ambiguous.match(n)})
    disease_index = TermIndex({n: [n] for n in diseases if len(n) >= 3})
    herb_terms: Dict[str, List[str]] = {}
    for h, d in herbs.items():
        terms = [h]
        for k in ("pinyin", "latin", "en"):
            if d.get(k):
                terms.append(str(d[k]))
        herb_terms[h] = [t for t in terms if len(t) >= 3]
    herb_index = TermIndex(herb_terms)

    evidence: List[dict] = []
    seen: Set[Tuple] = set()
    per_subject: Dict[str, int] = {}
    n_abs = n_sent = 0

    def add(board: str, subject: str, relation: str, obj: str,
            in_tcmsp: bool, doc: dict, sentence: str) -> None:
        key = (subject, relation, obj, doc["pmid"])
        if key in seen:
            return
        if per_subject.get(subject, 0) >= MAX_PER_SUBJECT:
            return
        seen.add(key)
        per_subject[subject] = per_subject.get(subject, 0) + 1
        uid = hashlib.md5(
            f"{subject}|{relation}|{obj}|{doc['pmid']}".encode()).hexdigest()[:10]
        evidence.append({
            "id": f"EV::{doc['pmid']}::{uid}",
            "board": board, "subject": subject,
            "relation": relation, "object": obj,
            "in_tcmsp": in_tcmsp, "pmid": doc["pmid"],
            "title": doc["title"], "journal": doc["journal"],
            "year": doc["year"], "doi": doc["doi"], "url": doc["url"],
            "sentence": sentence,
        })

    # ---------- 逐板块检索 ----------
    for board in ("herb", "compound", "target", "disease"):
        for ent in items[board]:
            term, name = ent["term"], ent["name"]
            query = FL.build_query(board, term)
            res = FL.esearch(query, retmax=RETMAX)
            time.sleep(PAUSE)
            if res["count"] == 0:
                query = (f'"{term}"[Title/Abstract] AND (herbal[Title/Abstract] '
                         'OR "natural product"[Title/Abstract] OR "Chinese medicine"[Title/Abstract])')
                res = FL.esearch(query, retmax=RETMAX)
                time.sleep(PAUSE)
            docs = efetch_full(res["ids"])
            time.sleep(PAUSE)
            n_abs += len(docs)

            for doc in docs:
                text = f"{doc['title']}. {doc['abstract']}"
                for s in split_sentences(text):
                    n_sent += 1
                    tgt_hits = token_targets(s, target_set)
                    comp_hits = comp_index.find(s)
                    dis_hits = disease_index.find(s)

                    if board == "herb":
                        h = name
                        for cname in comp_hits:
                            mol = comps.get(cname, "")
                            if mol and CUE_CONTAINS.search(s):
                                add("herb", h, "CONTAINS", cname,
                                    mol in herb_comps.get(h, set()), doc, s)
                        for t in tgt_hits:
                            add("herb", h, "TARGETS", t,
                                t in herb_targets.get(h, set()), doc, s)
                        for dname in dis_hits:
                            add("herb", h, "MENTIONS_DISEASE", dname, False, doc, s)
                    elif board == "compound":
                        cname = name
                        mol = comps.get(cname, "")
                        for t in tgt_hits:
                            add("compound", cname, "TARGETS", t,
                                (mol, t) in comp_targets, doc, s)
                        for dname in dis_hits:
                            add("compound", cname, "MENTIONS_DISEASE", dname, False, doc, s)
                    elif board == "target":
                        t = name
                        for cname in comp_hits:
                            mol = comps.get(cname, "")
                            add("target", t, "TARGETS", cname,
                                (mol, t) in comp_targets, doc, s)
                        for dname in dis_hits:
                            add("target", t, "INDICATES", dname,
                                (t, dname) in tgt_diseases, doc, s)
                    elif board == "disease":
                        dname = name
                        for t in tgt_hits:
                            add("disease", dname, "INDICATES", t,
                                (t, dname) in tgt_diseases, doc, s)
            print(f"[{board}] {name}: 摘要 {len(docs)} 篇，累计证据 {len(evidence)} 条",
                  flush=True)

    evidence.sort(key=lambda x: (x["in_tcmsp"], x["board"], x["subject"], x["object"]))
    EDGE_RELS = ("CONTAINS", "TARGETS", "INDICATES")
    new_rel = [e for e in evidence
               if not e["in_tcmsp"] and e["relation"] in EDGE_RELS]
    payload = {
        "meta": {
            "source": "PubMed 摘要（NCBI E-utilities efetch 实时抓取）",
            "generated_by": "build_literature_evidence.py",
            "generated_at": date.today().isoformat(),
            "method": "逐句扫描摘要：同一句中同时出现数据库已有实体即记录证据；"
                      "成分-靶点=TARGETS，中药-成分=CONTAINS，靶点-疾病=INDICATES；"
                      "in_tcmsp 标记该关系是否已存在于 TCMSP 原始数据。",
            "n_abstracts": n_abs, "n_sentences": n_sent,
            "n_evidence": len(evidence),
            "n_in_tcmsp": sum(1 for e in evidence if e["in_tcmsp"]),
            "n_new_from_literature": len(new_rel),
            "note": "句内共现仅说明文献提及，不等同于实验验证；"
                    "文献新增关联单独分层，需人工复核后再决定是否并入主库。",
        },
        "evidence": evidence,
    }
    OUT.write_text(json.dumps(payload, ensure_ascii=False, indent=1), encoding="utf-8")
    print(f"\n已写入 {OUT}（{OUT.stat().st_size / 1024:.0f} KB）")
    print(f"  证据 {len(evidence)} 条：TCMSP 已有 "
          f"{payload['meta']['n_in_tcmsp']} 条 / 文献新增 {len(new_rel)} 条")


if __name__ == "__main__":
    main()
