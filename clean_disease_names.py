"""按 build_network_full 的疾病名清洗规则，原地清洗 data/network_full.json。

- 丢弃非疾病/过泛条目（DISEASE_DROP）及其 INDICATES 边
- 同义/重复条目合并为规范名（DISEASE_ALIAS），合并后去重边、重算 degree
- 同步 meta.n_diseases / meta.n_indicates_edges，并保留清洗记录
仅修改 DISEASE 节点与 INDICATES 边，其余数据原样保留；原文件备份为 .bak。
运行：python -X utf8 clean_disease_names.py
"""
from __future__ import annotations

import json
import shutil
from collections import defaultdict
from pathlib import Path

from build_network_full import DISEASE_ALIAS, DISEASE_DROP, clean_disease

HERE = Path(__file__).parent
F = HERE / "data" / "network_full.json"
BAK = F.with_suffix(".json.bak")


def main() -> None:
    if not BAK.exists():
        shutil.copy2(F, BAK)
    d = json.loads(F.read_text(encoding="utf-8"))
    nodes, edges, meta = d["nodes"], d["edges"], d["meta"]

    dropped, renamed, node_merged = [], [], 0
    keep_nodes, node_seen = [], set()
    for n in nodes:
        nd = n["data"]
        if nd.get("label") != "DISEASE":
            keep_nodes.append(n)
            continue
        new = clean_disease(nd["name"])
        if not new:
            dropped.append(nd["name"])
            continue
        if new != nd["name"]:
            renamed.append((nd["name"], new))
            nd["name"], nd["id"] = new, f"DIS::{new}"
        if nd["id"] in node_seen:      # 别名合并后与既有规范节点重合，去重
            node_merged += 1
            continue
        node_seen.add(nd["id"])
        keep_nodes.append(n)

    keep_edges, seen, e_dropped, e_merged = [], set(), 0, 0
    for e in edges:
        ed = e["data"]
        if ed.get("label") != "INDICATES":
            keep_edges.append(e)
            continue
        src = ed["source"]
        tgt = ed["target"]
        old = tgt.split("DIS::", 1)[1] if tgt.startswith("DIS::") else ""
        new = clean_disease(old) if old else ""
        if old and not new:
            e_dropped += 1
            continue
        new_tgt = f"DIS::{new}" if old else tgt
        key = (src, new_tgt)
        if key in seen:
            e_merged += 1
            continue
        seen.add(key)
        ed["target"], ed["id"] = new_tgt, f"I::{src.split('TGT::', 1)[1]}::{new}" if old else ed["id"]
        keep_edges.append(e)

    deg = defaultdict(int)
    for e in keep_edges:
        if e["data"].get("label") == "INDICATES":
            deg[e["data"]["target"]] += 1
    for n in keep_nodes:
        if n["data"].get("label") == "DISEASE":
            n["data"]["degree"] = deg.get(n["data"]["id"], 0)

    meta["n_diseases"] = sum(1 for n in keep_nodes if n["data"].get("label") == "DISEASE")
    meta["n_indicates_edges"] = sum(1 for e in keep_edges if e["data"].get("label") == "INDICATES")
    meta["disease_cleaning"] = {
        "dropped": sorted(dropped), "aliased": sorted(renamed),
        "nodes_merged": node_merged,
        "edges_dropped": e_dropped, "edges_merged": e_merged,
        "rule": "clean_disease() in build_network_full.py",
    }
    d["nodes"], d["edges"] = keep_nodes, keep_edges
    F.write_text(json.dumps(d, ensure_ascii=False), encoding="utf-8")

    print("丢弃疾病:", sorted(dropped), "| 边:", e_dropped)
    print("重命名疾病:", sorted(renamed), "| 合并节点:", node_merged, "| 去重边:", e_merged)
    print("疾病数:", meta["n_diseases"], "| INDICATES 边:", meta["n_indicates_edges"])


if __name__ == "__main__":
    main()
