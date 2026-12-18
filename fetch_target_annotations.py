"""为全库靶点补全 UniProt 注释（蛋白名 / 登录号 / 定位 / 功能 / 组织）。

背景：data/target_info.json 原先只覆盖活性成分网络的 521 个靶点；
全库数据集（data/network_full.json）共 1,699 个靶点，其中约 770 个
标准基因符号尚无注释。本脚本按基因符号批量查询 UniProt REST
（免费、无需 key，限人源 + Swiss-Prot 已审阅），把结果**增量合并**进
target_info.json（已存在的条目一律保留，不覆盖）。

仅使用标准库（urllib），不依赖 requests。

用法：
    python fetch_target_annotations.py            # 只补缺失
    python fetch_target_annotations.py --limit 40 # 只查前 N 个（试跑）
"""
from __future__ import annotations

import argparse
import json
import re
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Dict, List

HERE = Path(__file__).parent
DATA = HERE / "data"
SOURCES = [DATA / "network_full.json", DATA / "network.json"]
OUTPUT_FILE = DATA / "target_info.json"

UNIPROT = "https://rest.uniprot.org/uniprotkb/search"
FIELDS = ("accession,id,protein_name,gene_names,organism_name,length,"
          "cc_subcellular_location,cc_function,cc_tissue_specificity")
BATCH = 20          # 每个请求合并查询的基因数
PAUSE = 0.6         # 请求间隔（秒），尊重公共 API 限速


def target_symbols() -> List[str]:
    """从全库网络取靶点名，只保留标准基因符号（可被 gene_exact 查询）。"""
    names: set[str] = set()
    for path in SOURCES:
        if not path.exists():
            continue
        net = json.loads(path.read_text(encoding="utf-8"))
        names |= {n["data"]["name"] for n in net["nodes"]
                  if n["data"]["label"] == "TARGET"}
    return sorted(n for n in names if re.fullmatch(r"[A-Za-z0-9.-]+", n))


def fetch(query: str) -> List[dict]:
    """执行一次 UniProt 检索，429/5xx 时退避重试。"""
    url = UNIPROT + "?" + urllib.parse.urlencode(
        {"query": query, "fields": FIELDS, "size": 500, "format": "json"})
    for attempt in range(3):
        try:
            with urllib.request.urlopen(url, timeout=45) as resp:
                return json.load(resp).get("results", [])
        except urllib.error.HTTPError as exc:
            if exc.code in (429, 500, 502, 503, 504) and attempt < 2:
                time.sleep(2 * (attempt + 1))
                continue
            return []
        except Exception:
            if attempt < 2:
                time.sleep(2 * (attempt + 1))
                continue
            return []
    return []


def parse_entry(entry: dict) -> dict:
    """UniProt 条目 → 本项目 target_info 字段。"""
    desc = entry.get("proteinDescription", {})
    protein = ""
    if "recommendedName" in desc:
        protein = desc["recommendedName"]["fullName"]["value"]
    elif desc.get("submittedName"):
        protein = desc["submittedName"][0]["fullName"]["value"]

    gene = ""
    if entry.get("genes"):
        gene = entry["genes"][0].get("geneName", {}).get("value", "")

    locations, function, tissue = [], "", ""
    for comment in entry.get("comments", []):
        ctype = comment.get("commentType")
        if ctype == "SUBCELLULAR LOCATION":
            for loc in comment.get("subcellularLocations", []):
                value = loc.get("location", {}).get("value")
                if value:
                    locations.append(value)
                topo = loc.get("topology", {}).get("value")
                if topo:
                    locations.append(f"{value}({topo})" if value else topo)
        elif ctype == "FUNCTION" and not function:
            texts = comment.get("texts", [])
            if texts:
                function = texts[0].get("value", "")
        elif ctype == "TISSUE SPECIFICITY" and not tissue:
            texts = comment.get("texts", [])
            if texts:
                tissue = texts[0].get("value", "")

    accession = entry.get("primaryAccession", "")
    return {
        "accession": accession,
        "entry_name": entry.get("uniProtkbId", ""),
        "protein": protein,
        "gene": gene,
        "organism": entry.get("organism", {}).get("scientificName", ""),
        "length": entry.get("sequence", {}).get("length"),
        "locations": sorted(set(locations)),
        "tissue": tissue[:400] + ("…" if len(tissue) > 400 else ""),
        "function": function[:500] + ("…" if len(function) > 500 else ""),
        "uniprot_url": f"https://www.uniprot.org/uniprotkb/{accession}/entry",
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--limit", type=int, default=0, help="只查前 N 个（试跑）")
    args = parser.parse_args()

    symbols = target_symbols()
    info: Dict[str, dict] = {}
    if OUTPUT_FILE.exists():
        info = json.loads(OUTPUT_FILE.read_text(encoding="utf-8"))
    missing = [s for s in symbols if s.upper() not in info]
    todo = missing[:args.limit] if args.limit else missing
    print(f"全库靶点 {len(symbols)} 个，已有注释 {len(symbols) - len(missing)} 个，"
          f"本次待补 {len(todo)} 个（共缺 {len(missing)}）")

    added = 0
    for i in range(0, len(todo), BATCH):
        chunk = todo[i:i + BATCH]
        query = ("(" + " OR ".join(f"gene_exact:{g}" for g in chunk)
                 + ") AND organism_id:9606 AND reviewed:true")
        for entry in fetch(query):
            item = parse_entry(entry)
            key = (item["gene"] or "").upper()
            if key and key in {c.upper() for c in chunk} and key not in info:
                info[key] = item
                added += 1
        print(f"[{min(i + BATCH, len(todo))}/{len(todo)}] 新增 {added}", flush=True)
        time.sleep(PAUSE)

    OUTPUT_FILE.write_text(json.dumps(info, ensure_ascii=False, indent=2),
                           encoding="utf-8")
    covered = sum(1 for s in symbols if s.upper() in info)
    print(f"\n已写入 {OUTPUT_FILE}")
    print(f"注释总数 {len(info)}，覆盖全库靶点 {covered}/{len(symbols)}"
          f"（本次新增 {added}）")


if __name__ == "__main__":
    main()
