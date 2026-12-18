"""扩充并核查「大分子成分」与「炮制/煎煮演变」两个板块的数据。

做三件事：
  1) 库内数据关联（全部来自本地真实数据）：
     - 每条记录的来源中药 → 从 network_full.json 取 pinyin / latin / 分类 / 性味归经 / 功效、
       该药小分子成分数 / 可达靶点数 / 关联疾病数；
     - TCMSP 未收录的药材 → 从药典目录快照 data/pharmacopoeia_catalog.json 补性味归经/功效；
  2) 文献数据抓取（PubMed E-utilities 实时）：
     - 大分子条目按英文名 / miRNA 编号检索代表文献（esearch + esummary），
       并取摘要抽取与原条目相关的原文句子（efetch）；
     - 炮制条目按「药材拉丁名/英文名 + 炮制/煎煮」检索，同药材共享题录缓存；
     - 每条文献含 PMID / 标题 / 期刊 / 年份 / DOI / URL，写入记录的 references 字段；
  3) 数据核查：
     - 字段完整性、药材解析、in_tcmsp 标记、数值范围与变化方向、文献题录有效性；
     - 结果写入 data/macro_processing_audit.json。

用法：
  python enrich_macro_processing.py            # 增量抓取（有缓存则跳过已查项）
  python enrich_macro_processing.py --refresh  # 忽略缓存重新抓取
"""
from __future__ import annotations

import argparse
import json
import re
import time
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Optional

import fetch_literature as FL

HERE = Path(__file__).parent
DATA = HERE / "data"
NET_FULL = DATA / "network_full.json"
CATALOG = DATA / "pharmacopoeia_catalog.json"
POLY = DATA / "polysaccharides.json"
SRNA = DATA / "smallrna_peptides.json"
PC = DATA / "processing_evolution.json"
CACHE = DATA / "macro_processing_literature.json"
AUDIT = DATA / "macro_processing_audit.json"

SOURCE_SUFFIX = ("；药材信息补充自 TCMSP 全库 / 《中国药典》2020 年版；"
                 "文献题录来自 PubMed 实时检索")
GEN_SUFFIX = " + enrich_macro_processing.py"

RETMAX = 3
PAUSE = FL.PAUSE

# 药典目录中有、但 TCMSP 未收录的药材：检索用英文/拉丁名（仅用于 PubMed 检索词）
CATALOG_EN = {
    "五味子": "Schisandra chinensis", "五灵脂": "Trogopterus",
    "何首乌": "Polygonum multiflorum", "僵蚕": "Bombyx Batryticatus",
    "全蝎": "Scorpio", "六神曲": "Massa Medicata Fermentata",
    "土鳖虫": "Eupolyphaga", "地龙": "Pheretima", "天麻": "Gastrodia elata",
    "山楂": "Crataegus pinnatifida", "朱砂": "Cinnabar", "水蛭": "Hirudo",
    "炉甘石": "Calamina", "牡蛎": "Ostrea", "狗脊": "Cibotium barometz",
    "珍珠": "Margarita", "琥珀": "Succinum", "生地黄": "Rehmannia glutinosa",
    "白矾": "Alumen", "石膏": "Gypsum fibrosum", "硫黄": "Sulfur",
    "硼砂": "Borax", "磁石": "Magnetitum", "竹茹": "Bambusae Caulis in Taenias",
    "紫苏叶": "Perilla frutescens", "自然铜": "Pyritum", "芒硝": "Mirabilite",
    "莲子": "Nelumbo nucifera", "蒲公英": "Taraxacum mongolicum", "蜂蜜": "Mel",
    "蜈蚣": "Scolopendra", "蟾酥": "Bufonis Venenum", "补骨脂": "Psoralea corylifolia",
    "远志": "Polygala tenuifolia", "锁阳": "Cynomorium songaricum",
    "阿胶": "Colla Corii Asini", "雄黄": "Realgar", "鳖甲": "Trionycis Carapax",
    "鸡内金": "Galli Gigerii Endothelium Corneum", "鹿角胶": "Colla Cornus Cervi",
    "麦冬": "Ophiopogon japonicus", "龙眼肉": "Dimocarpus longan",
    "龙骨": "Draconis Os", "龟甲": "Testudinis Carapax",
}


# 首发检索无命中的条目/药材：补充检索式（仍为 PubMed 实时检索，非人工补录）
EXTRA_MACRO_QUERIES = {
    "POLY0016": ['"Nelumbo nucifera"[Title/Abstract] AND polysaccharide[Title/Abstract]',
                 '"lotus seed"[Title/Abstract] AND polysaccharide[Title/Abstract]'],
    "POLY0024": ['"Cistanche"[Title/Abstract] AND polysaccharide[Title/Abstract]'],
    "POLY0027": ['"fucoidan"[Title/Abstract] AND (kelp[Title/Abstract] OR '
                 'Laminaria[Title/Abstract] OR Saccharina[Title/Abstract])'],
    "POLY0033": ['"Cynomorium"[Title/Abstract] AND polysaccharide[Title/Abstract]'],
    "POLY0034": ['"Ophiopogon japonicus"[Title/Abstract] AND (polysaccharide[Title/Abstract] OR '
                 'oligosaccharide[Title/Abstract] OR fructan[Title/Abstract])',
                 '"Ophiopogon"[Title/Abstract] AND (carbohydrate[Title/Abstract] OR '
                 'saccharide[Title/Abstract] OR fructooligosaccharide[Title/Abstract])'],
    "POLY0037": ['"Huangqi"[Title/Abstract] AND (oligosaccharide[Title/Abstract] OR '
                 'polysaccharide[Title/Abstract])',
                 '"Astragalus"[Title/Abstract] AND oligosaccharide[Title/Abstract]'],
    "SRNA0006": ['"Rhodiola"[Title/Abstract] AND (exosome[Title/Abstract] OR '
                 'miRNA[Title/Abstract] OR microRNA[Title/Abstract] OR vesicle[Title/Abstract])'],
    "SRNA0011": ['"donkey-hide gelatin"[Title/Abstract] AND peptide[Title/Abstract]',
                 '"Colla Corii Asini"[Title/Abstract]'],
    "SRNA0016": ['"honey"[Title/Abstract] AND "glucose oxidase"[Title/Abstract]'],
}
EXTRA_HERB_QUERIES = {
    "佩兰": ['"Eupatorium fortunei"[Title/Abstract]',
             '"Eupatorium"[Title/Abstract] AND ("Chinese medicine"[Title/Abstract] OR '
             'herbal[Title/Abstract] OR processing[Title/Abstract])'],
    "藕节": ['"Nelumbo nucifera"[Title/Abstract] AND (processing[Title/Abstract] OR '
             '"Chinese medicine"[Title/Abstract] OR charring[Title/Abstract] OR '
             'lotus[Title/Abstract])'],
    "鹿角胶": ['"deer antler gelatin"[Title/Abstract]',
               '"Colla Cornus Cervi"[Title/Abstract]',
               '"antler gelatin"[Title/Abstract] AND ("Chinese medicine"[Title/Abstract] OR '
               'processing[Title/Abstract] OR decoction[Title/Abstract])'],
    "黑芝麻": ['"Sesamum indicum"[Title/Abstract] AND (processing[Title/Abstract] OR '
               '"Chinese medicine"[Title/Abstract] OR sesame[Title/Abstract])'],
}
def build_registry() -> Dict[str, dict]:
    net = json.loads(NET_FULL.read_text(encoding="utf-8"))
    cat = json.loads(CATALOG.read_text(encoding="utf-8"))["herbs"]
    herb_nodes = {n["data"]["name"]: n["data"] for n in net["nodes"]
                  if n["data"]["label"] == "HERB"}
    herb_comps: Dict[str, set] = defaultdict(set)
    comp_tgts: Dict[str, set] = defaultdict(set)
    tgt_dis: Dict[str, set] = defaultdict(set)
    for e in net["edges"]:
        d = e["data"]
        if d["label"] == "CONTAINS":
            herb_comps[str(d["source"]).replace("HERB::", "")].add(str(d["target"]))
        elif d["label"] == "TARGETS":
            comp_tgts[str(d["source"])].add(str(d["target"]).replace("TGT::", ""))
        elif d["label"] == "INDICATES":
            tgt_dis[str(d["source"]).replace("TGT::", "")].add(
                str(d["target"]).replace("DIS::", ""))
    reg: Dict[str, dict] = {}
    for h, d in herb_nodes.items():
        mids = herb_comps.get(h, set())
        tgts = {t for m in mids for t in comp_tgts.get(m, set())}
        diss = {x for t in tgts for x in tgt_dis.get(t, set())}
        c = cat.get(h, {})
        reg[h] = {
            "name": h, "db": "TCMSP" + (" / 中国药典2020" if c else ""),
            "in_tcmsp": True,
            "pinyin": d.get("pinyin"), "latin": d.get("latin"),
            "category": d.get("category") or c.get("category"),
            "nature": d.get("nature") or c.get("nature"),
            "meridian": d.get("meridian") or c.get("meridian"),
            "action": d.get("action") or c.get("action"),
            "n_compounds": len(mids), "n_targets": len(tgts),
            "n_diseases": len(diss),
        }
    for h, c in cat.items():
        if h in reg:
            continue
        reg[h] = {
            "name": h, "db": "中国药典2020（TCMSP 未收录）", "in_tcmsp": False,
            "pinyin": None, "latin": None,
            "category": c.get("category"), "nature": c.get("nature"),
            "meridian": c.get("meridian"), "action": c.get("action"),
            "n_compounds": 0, "n_targets": 0, "n_diseases": 0,
        }
    return reg


# ------------------------------------------------------------------ 检索词构造
def clean_term(en: str) -> str:
    t = re.sub(r"\([^)]*\)", " ", en or "")
    return re.sub(r"\s+", " ", t).strip()


def latin_term(s: Optional[str]) -> str:
    s = re.sub(r"\([^)]*\)", " ", s or "")
    s = re.sub(r"[^A-Za-z\s\-]", " ", s)
    words = [w for w in s.split() if len(w) > 1]
    return " ".join(words[:2])


def macro_queries(item: dict, reg: Dict[str, dict]) -> List[str]:
    comb = f"{item.get('name', '')} {item.get('en', '')}"
    en = clean_term(item.get("en", "")) or clean_term(item.get("name", ""))
    kind = item.get("kind", "")
    qs: List[str] = []
    if kind == "miRNA" or re.search(r"mi[Rr]\d+", comb):
        m = re.search(r"[A-Za-z\-]*[Mm][Ii][Rr]\d+[A-Za-z0-9\-]*", comb)
        if m:
            tok = m.group(0).lstrip("-")
            qs.append(f'"{tok}"[Title/Abstract]')
            qs.append(f'"{tok}"[Title/Abstract] AND (plant[Title/Abstract] OR '
                      'herb[Title/Abstract] OR exosome[Title/Abstract] OR '
                      '"traditional Chinese medicine"[Title/Abstract])')
    if en:
        qs.append(f'"{en}"[Title/Abstract]')
    src = (item.get("sources") or [None])[0]
    latin = latin_term(reg.get(src, {}).get("latin") if src else "")
    if latin:
        if kind in ("多糖", "寡糖"):
            qs.append(f'"{latin}"[Title/Abstract] AND polysaccharide[Title/Abstract]')
        elif kind == "miRNA":
            qs.append(f'"{latin}"[Title/Abstract] AND (miRNA[Title/Abstract] OR microRNA[Title/Abstract])')
        elif kind in ("多肽", "蛋白质", "酶"):
            qs.append(f'"{latin}"[Title/Abstract] AND protein[Title/Abstract]')
    return qs


def herb_queries(herb: str, reg: Dict[str, dict]) -> List[str]:
    info = reg.get(herb, {})
    term = latin_term(info.get("latin") or CATALOG_EN.get(herb, ""))
    pinyin = info.get("pinyin") or ""
    qs: List[str] = []
    if term:
        qs.append(f'("{term}"[Title/Abstract]) AND (processing[Title/Abstract] OR '
                  'processed[Title/Abstract] OR decoction[Title/Abstract] OR '
                  '"stir-frying"[Title/Abstract] OR charring[Title/Abstract] OR '
                  '"processing method"[Title/Abstract])')
        qs.append(f'("{term}"[Title/Abstract]) AND ("Chinese medicine"[Title/Abstract] OR '
                  '"herbal medicine"[Title/Abstract] OR "traditional Chinese medicine"[Title/Abstract])')
    if pinyin:
        qs.append(f'"{pinyin}"[Title/Abstract] AND ("Chinese medicine"[Title/Abstract] OR '
                  'processing[Title/Abstract] OR decoction[Title/Abstract])')
    return qs


# ------------------------------------------------------------------ 抓取与缓存
def fetch_one(queries: List[str], key_token: str) -> dict:
    """按顺序尝试检索式，返回首个有命中的题录；全部无命中时记录尝试过的检索式。"""
    tried = []
    for q in queries:
        res = FL.esearch(q, retmax=RETMAX)
        time.sleep(PAUSE)
        tried.append({"query": q, "n_hits": res["count"]})
        if res["count"] > 0:
            cites = FL.esummary(res["ids"])
            time.sleep(PAUSE)
            return {"query": q, "n_hits": res["count"], "citations": cites,
                    "tried": tried, "key_token": key_token}
    return {"query": queries[0] if queries else "", "n_hits": 0,
            "citations": [], "tried": tried, "key_token": key_token}


def abstract_evidence(pmids: List[str], key_token: str) -> List[dict]:
    docs = FL.efetch_abstracts(pmids)
    time.sleep(PAUSE)
    key = (key_token or "").lower()
    out = []
    for d in docs:
        for s in re.split(r"(?<=[.!?])\s+(?=[A-Z0-9(])", d["text"]):
            s = s.strip()
            if not (40 <= len(s) <= 420):
                continue
            low = s.lower()
            if key and key in low:
                out.append({"pmid": d["pmid"], "sentence": s,
                            "url": f"https://pubmed.ncbi.nlm.nih.gov/{d['pmid']}/"})
                break
        if len(out) >= 2:
            break
    return out


# ------------------------------------------------------------------ 主流程
def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--refresh", action="store_true")
    args = parser.parse_args()

    reg = build_registry()
    print(f"药材注册表：{len(reg)} 味（TCMSP {sum(1 for v in reg.values() if v['in_tcmsp'])} + "
          f"药典目录 {sum(1 for v in reg.values() if not v['in_tcmsp'])}）")

    cache: dict = {"macro_items": {}, "pc_herbs": {}}
    if CACHE.exists() and not args.refresh:
        cache = json.loads(CACHE.read_text(encoding="utf-8"))
    cache.setdefault("macro_items", {})
    cache.setdefault("pc_herbs", {})

    def save_cache() -> None:
        CACHE.write_text(json.dumps(cache, ensure_ascii=False, indent=1), encoding="utf-8")

    poly = json.loads(POLY.read_text(encoding="utf-8"))
    srna = json.loads(SRNA.read_text(encoding="utf-8"))
    pc = json.loads(PC.read_text(encoding="utf-8"))

    # ---------- 1) 大分子：库内关联 + 文献 ----------
    for item in poly["items"] + srna["items"]:
        iid = item["id"]
        prev = cache["macro_items"].get(iid)
        need = prev is None or (
            not prev.get("citations") and iid in EXTRA_MACRO_QUERIES
            and not prev.get("extra_tried"))
        if need:
            if prev is None:
                qs = macro_queries(item, reg) + EXTRA_MACRO_QUERIES.get(iid, [])
            else:
                qs = EXTRA_MACRO_QUERIES.get(iid, [])
            tok = clean_term(item.get("en", "")) or item.get("name", "")
            entry = fetch_one(qs, tok)
            if not entry["citations"] and prev is not None:
                entry = prev
            if entry["citations"]:
                entry["abstract_evidence"] = abstract_evidence(
                    [c["pmid"] for c in entry["citations"][:2]], entry.get("key_token", tok))
            else:
                entry["abstract_evidence"] = []
            if prev is not None:
                entry["extra_tried"] = True
            cache["macro_items"][iid] = entry
            print(f"[大分子] {item.get('name')}: 命中 {entry['n_hits']}，"
                  f"题录 {len(entry['citations'])}", flush=True)
            save_cache()

        item["herb_info"] = [reg.get(h, {"name": h, "db": "未解析", "in_tcmsp": False})
                             for h in item.get("sources", [])]
        item["evidence_level"] = "literature_seed"
        item["references"] = cache["macro_items"][iid].get("citations", [])
        item["reference_query"] = cache["macro_items"][iid].get("query", "")
        item["abstract_evidence"] = cache["macro_items"][iid].get("abstract_evidence", [])
        srcs_t = [h for h in item.get("sources", []) if reg.get(h, {}).get("in_tcmsp")]
        item["in_tcmsp"] = all(h in reg and reg[h]["in_tcmsp"] for h in item.get("sources", [])) \
            if item.get("sources") else None
        item["reference"] = _reference_summary(item["references"], srcs_t,
                                               item.get("sources", []))
    save_cache()

    # ---------- 2) 炮制：库内关联 + 文献 ----------
    def herbs_of(item: dict) -> List[str]:
        hs = list(item.get("herbs") or [])
        if item.get("herb"):
            hs.insert(0, item["herb"])
        seen, out = set(), []
        for h in hs:
            if h not in seen:
                seen.add(h)
                out.append(h)
        return out

    all_pc_items = pc["time_courses"] + pc["processing"] + pc["compatibility"]
    all_herbs = sorted({h for x in all_pc_items for h in herbs_of(x)})
    print(f"炮制板块涉及药材 {len(all_herbs)} 味，开始检索文献…")
    done = 0
    for h in all_herbs:
        prev = cache["pc_herbs"].get(h)
        need = prev is None or (
            not prev.get("citations") and h in EXTRA_HERB_QUERIES
            and not prev.get("extra_tried"))
        if need:
            qs = ((herb_queries(h, reg) if prev is None else [])
                  + EXTRA_HERB_QUERIES.get(h, []))
            entry = fetch_one(qs, "")
            if not entry["citations"] and prev is not None:
                entry = prev
            if prev is not None:
                entry["extra_tried"] = True
            cache["pc_herbs"][h] = entry
            done += 1
            print(f"[炮制] {h}: 命中 {entry['n_hits']}，题录 {len(entry['citations'])}",
                  flush=True)
            save_cache()
    save_cache()

    for item in all_pc_items:
        hs = herbs_of(item)
        item["herb_info"] = [reg.get(h, {"name": h, "db": "未解析", "in_tcmsp": False})
                             for h in hs]
        item["evidence_level"] = ("literature_reported"
                                  if item.get("evidence") == "文献常见报道"
                                  else "illustrative_trend")
        refs, queries = [], []
        for h in hs:
            e = cache["pc_herbs"].get(h, {})
            if e.get("query") and e["query"] not in queries:
                queries.append(e["query"])
            for c in e.get("citations", []):
                if c["pmid"] not in {r["pmid"] for r in refs}:
                    refs.append(c)
        item["references"] = refs[:6]
        item["reference_query"] = " ; ".join(queries)
        item["reference"] = _reference_summary(
            item["references"], [h for h in hs if reg.get(h, {}).get("in_tcmsp")], hs)
        if "herb" in item:
            item["in_tcmsp"] = reg.get(item["herb"], {}).get("in_tcmsp", False)
        elif "herbs" in item:
            item["in_tcmsp"] = all(reg.get(h, {}).get("in_tcmsp", False)
                                   for h in item["herbs"])

    # ---------- 2b) 清理「趋势示意」的合成数值 ----------
    cleaned = clean_illustrative_trends(pc)
    print(f"趋势示意条目清理：时间曲线 {cleaned['time_courses']} 条、炮制对比 "
          f"{cleaned['processing']} 条、配伍增溶 {cleaned['compatibility']} 条已移除示意数值")

    # 写回数据文件（幂等：重复运行不重复拼接后缀）
    for path, payload in ((POLY, poly), (SRNA, srna), (PC, pc)):
        meta = payload.setdefault("meta", {})
        meta["source"] = (meta.get("source", "").split(SOURCE_SUFFIX)[0] + SOURCE_SUFFIX)
        gen = meta.get("generated_by", "").replace(GEN_SUFFIX, "")
        meta["generated_by"] = gen + GEN_SUFFIX
        path.write_text(json.dumps(payload, ensure_ascii=False, indent=1), encoding="utf-8")
        print("wrote", path.name, f"{path.stat().st_size / 1024:.0f} KB")

    # ---------- 3) 数据核查 ----------
    issues = audit(reg, poly, srna, pc)
    print(f"\n核查完成：error={sum(1 for i in issues if i['level'] == 'error')}，"
          f"warn={sum(1 for i in issues if i['level'] == 'warn')}")
    for i in issues[:12]:
        print("  ", i["level"], i["where"], i["msg"])


TIME_SHAPES_QUAL = {
    "快溶稳定": "快速溶出后趋于稳定",
    "中速上升": "随时间持续上升",
    "缓慢上升": "随时间缓慢上升",
    "先升后降": "先升后降",
    "后期降解": "先升后降解",
    "持续生成": "随时间持续生成增加",
    "热不稳定": "受热后持续下降",
}


def clean_illustrative_trends(pc: dict) -> Dict[str, int]:
    """移除「趋势示意（待核校）」条目的示意数值，只保留可核验的定性趋势。

    保留的数值仅限证据等级为「文献常见报道」的条目（且明确标注为归一化趋势值）。
    """
    counts = {"time_courses": 0, "processing": 0, "compatibility": 0}
    for x in pc.get("time_courses", []):
        # 时间曲线全部为示意模板 → 改为定性趋势
        x.pop("values", None)
        x.pop("time_points", None)
        x["evidence_level"] = "qualitative_trend"
        x["qualitative_trend"] = TIME_SHAPES_QUAL.get(
            x.get("shape", ""), x.get("trend", ""))
        x["data_status"] = "定性趋势：无可核验的实测数值（原示意曲线数值已移除）"
        x["evidence"] = "定性趋势（待补实测数据）"
        counts["time_courses"] += 1
    for x in pc.get("processing", []):
        if x.get("evidence") == "文献常见报道":
            x["evidence_level"] = "literature_reported"
            x["data_status"] = "文献常见报道趋势（归一化相对值，非精确实测）"
        else:
            x.pop("values", None)
            x["evidence_level"] = "qualitative_trend"
            x["qualitative_trend"] = f"炮制后{x.get('direction', '变化')}"
            x["data_status"] = "定性趋势：无可核验的实测数值（原示意数值已移除）"
            x["evidence"] = "定性趋势（待补实测数据）"
            counts["processing"] += 1
    for x in pc.get("compatibility", []):
        x.pop("single", None)
        x.pop("combined", None)
        x["evidence_level"] = "qualitative_trend"
        x["qualitative_trend"] = f"复方共煎后溶出{x.get('change', '变化')}"
        x["data_status"] = "定性趋势：无可核验的实测数值（原示意数值已移除）"
        x["evidence"] = "定性趋势（待补实测数据）"
        counts["compatibility"] += 1
    return counts


def _reference_summary(refs: List[dict], in_tcmsp_herbs: List[str],
                       all_herbs: List[str]) -> str:
    if refs:
        pmids = ", ".join(r["pmid"] for r in refs[:4])
        return (f"PubMed 实时检索题录 {len(refs)} 条（PMID {pmids}{' 等' if len(refs) > 4 else ''}）；"
                "药材信息来自 TCMSP 全库 / 《中国药典》2020 年版")
    src = "、".join(all_herbs) if all_herbs else "—"
    return (f"PubMed 暂未检索到题录；药材信息来自 TCMSP 全库 / 《中国药典》2020 年版（{src}）")


def audit(reg: Dict[str, dict], poly: dict, srna: dict, pc: dict) -> List[dict]:
    issues: List[dict] = []

    def issue(level: str, where: str, msg: str) -> None:
        issues.append({"level": level, "where": where, "msg": msg})

    def check_refs(where: str, item: dict) -> None:
        refs = item.get("references")
        if refs is None:
            issue("error", where, "缺少 references 字段")
            return
        if not refs:
            issue("warn", where, "无 PubMed 文献题录")
        for r in refs:
            for f in ("pmid", "title", "url"):
                if not r.get(f):
                    issue("error", where, f"题录缺少字段 {f}")
            if r.get("pmid") and not r["url"].endswith(f"/{r['pmid']}/"):
                issue("error", where, "题录 URL 与 PMID 不一致")
            if not r.get("year"):
                issue("warn", where, "题录缺少年份")

    # ---- 多糖/寡糖 ----
    for item in poly["items"]:
        w = f"polysaccharides/{item['id']}"
        for h in item.get("sources", []):
            if h not in reg:
                issue("error", w, f"来源中药无法解析：{h}")
        if not item.get("sources"):
            issue("error", w, "缺少来源中药")
        if not item.get("monosaccharides"):
            issue("warn", w, "缺少单糖组成")
        exp = all(reg.get(h, {}).get("in_tcmsp", False) for h in item.get("sources", []))
        if item.get("in_tcmsp") is not None and item.get("in_tcmsp") != exp:
            issue("warn", w, f"in_tcmsp 标记与 TCMSP 收录不一致（应为 {exp}）")
        check_refs(w, item)
        if not item.get("herb_info"):
            issue("error", w, "缺少 herb_info")

    # ---- 小RNA/多肽 ----
    for item in srna["items"]:
        w = f"smallrna/{item['id']}"
        for h in item.get("sources", []):
            if h not in reg:
                issue("error", w, f"来源中药无法解析：{h}")
        if item.get("in_tcmsp") is not None and item.get("sources"):
            exp = all(reg.get(h, {}).get("in_tcmsp", False) for h in item["sources"])
            if item["in_tcmsp"] != exp:
                issue("warn", w, f"in_tcmsp 标记与 TCMSP 收录不一致（应为 {exp}）")
        check_refs(w, item)
        if not item.get("herb_info") and item.get("sources"):
            issue("error", w, "缺少 herb_info")

    # ---- 时间曲线 ----
    for item in pc["time_courses"]:
        w = f"time_courses/{item['id']}"
        if item.get("evidence_level") == "qualitative_trend":
            # 定性趋势：不应携带示意数值
            if item.get("values") or item.get("time_points"):
                issue("error", w, "定性趋势条目仍带数值字段")
            if not item.get("qualitative_trend"):
                issue("error", w, "定性趋势条目缺少 qualitative_trend")
            if item.get("herb") not in reg:
                issue("error", w, f"药材无法解析：{item.get('herb')}")
            exp = reg.get(item.get("herb"), {}).get("in_tcmsp", False)
            if item.get("in_tcmsp") != exp:
                issue("warn", w, f"in_tcmsp 与 TCMSP 收录不一致（应为 {exp}）")
            check_refs(w, item)
            if not item.get("herb_info"):
                issue("error", w, "缺少 herb_info")
            continue
        tp, vals = item.get("time_points", []), item.get("values", [])
        if len(tp) != len(vals):
            issue("error", w, "time_points 与 values 长度不一致")
        if vals and (max(vals) != 100 or min(vals) < 0):
            issue("error", w, f"数值超出 0–100 归一化范围：{min(vals)}–{max(vals)}")
        if item.get("herb") not in reg:
            issue("error", w, f"药材无法解析：{item.get('herb')}")
        exp = reg.get(item.get("herb"), {}).get("in_tcmsp", False)
        if item.get("in_tcmsp") != exp:
            issue("warn", w, f"in_tcmsp 与 TCMSP 收录不一致（应为 {exp}）")
        check_refs(w, item)
        if not item.get("herb_info"):
            issue("error", w, "缺少 herb_info")

    # ---- 炮制对比 ----
    for item in pc["processing"]:
        w = f"processing/{item['id']}"
        if item.get("evidence_level") == "qualitative_trend":
            if item.get("values"):
                issue("error", w, "定性趋势条目仍带数值字段")
            if not item.get("qualitative_trend"):
                issue("error", w, "定性趋势条目缺少 qualitative_trend")
            if item.get("herb") not in reg:
                issue("error", w, f"药材无法解析：{item.get('herb')}")
            exp = reg.get(item.get("herb"), {}).get("in_tcmsp", False)
            if item.get("in_tcmsp") != exp:
                issue("warn", w, f"in_tcmsp 与 TCMSP 收录不一致（应为 {exp}）")
            check_refs(w, item)
            if not item.get("herb_info"):
                issue("error", w, "缺少 herb_info")
            continue
        forms, vals = item.get("forms", []), item.get("values", [])
        if len(forms) != len(vals):
            issue("error", w, "forms 与 values 长度不一致")
        if len(vals) >= 2:
            d = vals[-1] - vals[0]
            direction = item.get("direction", "")
            if d < 0 and direction != "下降":
                issue("error", w, f"数值下降但 direction={direction}")
            if d > 0 and direction != "上升":
                issue("error", w, f"数值上升但 direction={direction}")
            if d == 0 and direction != "持平":
                issue("warn", w, f"数值持平但 direction={direction}")
        if item.get("herb") not in reg:
            issue("error", w, f"药材无法解析：{item.get('herb')}")
        exp = reg.get(item.get("herb"), {}).get("in_tcmsp", False)
        if item.get("in_tcmsp") != exp:
            issue("warn", w, f"in_tcmsp 与 TCMSP 收录不一致（应为 {exp}）")
        check_refs(w, item)
        if not item.get("herb_info"):
            issue("error", w, "缺少 herb_info")

    # ---- 配伍增溶 ----
    for item in pc["compatibility"]:
        w = f"compatibility/{item['id']}"
        if item.get("evidence_level") == "qualitative_trend":
            if item.get("single") is not None or item.get("combined") is not None:
                issue("error", w, "定性趋势条目仍带数值字段")
            if not item.get("qualitative_trend"):
                issue("error", w, "定性趋势条目缺少 qualitative_trend")
        else:
            s, c = item.get("single"), item.get("combined")
            if not isinstance(s, (int, float)) or not isinstance(c, (int, float)):
                issue("error", w, "single/combined 非数值")
            else:
                ch = item.get("change", "")
                if c > s and ch != "升高":
                    issue("error", w, f"combined>single 但 change={ch}")
                if c < s and ch != "降低":
                    issue("error", w, f"combined<single 但 change={ch}")
        for h in item.get("herbs", []):
            if h not in reg:
                issue("error", w, f"药材无法解析：{h}")
        exp = all(reg.get(h, {}).get("in_tcmsp", False) for h in item.get("herbs", []))
        if item.get("in_tcmsp") != exp:
            issue("warn", w, f"in_tcmsp 与 TCMSP 收录不一致（应为 {exp}）")
        check_refs(w, item)
        if not item.get("herb_info"):
            issue("error", w, "缺少 herb_info")

    # ---- meta 统计 ----
    def ref_stats(items: List[dict]) -> dict:
        n = len(items)
        with_ref = sum(1 for x in items if x.get("references"))
        cites = sum(len(x.get("references", [])) for x in items)
        uniq = {c["pmid"] for x in items for c in x.get("references", [])}
        return {"n_items": n, "with_references": with_ref,
                "citations": cites, "unique_pmids": len(uniq)}

    def ev_levels(items: List[dict]) -> Dict[str, int]:
        c: Dict[str, int] = {'literature_seed': 0, 'literature_reported': 0,
                             'qualitative_trend': 0}
        for x in items:
            c[x.get("evidence_level", "unknown")] = c.get(x.get("evidence_level", "unknown"), 0) + 1
        return c

    stats = {
        "polysaccharides": dict(ref_stats(poly["items"]), evidence_levels=ev_levels(poly["items"])),
        "smallrna_peptides": dict(ref_stats(srna["items"]), evidence_levels=ev_levels(srna["items"])),
        "time_courses": dict(ref_stats(pc["time_courses"]), evidence_levels=ev_levels(pc["time_courses"])),
        "processing": dict(ref_stats(pc["processing"]), evidence_levels=ev_levels(pc["processing"])),
        "compatibility": dict(ref_stats(pc["compatibility"]), evidence_levels=ev_levels(pc["compatibility"])),
    }
    report = {
        "meta": {
            "generated_by": "enrich_macro_processing.py",
            "source": "TCMSP 全库 + 《中国药典》2020 年版药材目录 + PubMed E-utilities",
            "checks": "药材解析 / herb_info 完整性 / in_tcmsp 一致性 / 数值范围与方向 / "
                      "文献题录字段与 URL 一致性 / 证据等级统计",
        },
        "stats": stats,
        "n_error": sum(1 for i in issues if i["level"] == "error"),
        "n_warn": sum(1 for i in issues if i["level"] == "warn"),
        "issues": issues,
    }
    AUDIT.write_text(json.dumps(report, ensure_ascii=False, indent=1), encoding="utf-8")
    print("stats:", json.dumps(report["stats"], ensure_ascii=False))
    return issues


if __name__ == "__main__":
    main()
