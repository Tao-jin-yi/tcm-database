"""数据质量核查脚本：结构完整性 + 引用完整性 + 数值合理性 + 逻辑一致性。

运行：python validate_data.py
输出：终端报告 + data/validation_report.json
"""
from __future__ import annotations

import json
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).parent
DATA = HERE / "data"

issues: list[dict] = []
stats: dict = {}


def issue(level: str, area: str, msg: str, detail: str = "") -> None:
    issues.append({"level": level, "area": area, "msg": msg, "detail": detail})


def load(name: str) -> dict:
    return json.loads((DATA / name).read_text(encoding="utf-8"))


# ---------------------------------------------------------------- 网络数据
def check_network() -> None:
    net = load("network.json")
    nodes, edges = net["nodes"], net["edges"]
    by_label: dict[str, dict[str, dict]] = defaultdict(dict)
    dup_ids = []
    for n in nodes:
        d = n.get("data", {})
        nid, label = d.get("id"), d.get("label")
        if not nid or not label:
            issue("error", "network", "节点缺少 id 或 label", str(d)[:80])
            continue
        if nid in by_label[label]:
            dup_ids.append(nid)
        by_label[label][nid] = d
        if not d.get("name"):
            issue("warn", "network", "节点缺少 name", nid)
    if dup_ids:
        issue("error", "network", f"同层节点 id 重复 {len(dup_ids)} 个", str(dup_ids[:5]))

    stats["nodes"] = {k: len(v) for k, v in by_label.items()}
    stats["edges"] = dict(Counter(e["data"].get("label") for e in edges))

    all_ids = {d["id"] for v in by_label.values() for d in v.values()}
    seen_edges = set()
    for e in edges:
        d = e.get("data", {})
        s, t, lab = d.get("source"), d.get("target"), d.get("label")
        if s == t:
            issue("error", "network", "自环边", f"{lab}: {s}")
        if s not in all_ids or t not in all_ids:
            issue("error", "network", "边引用了不存在的节点", f"{lab}: {s} -> {t}")
        key = (s, t, lab)
        if key in seen_edges:
            issue("warn", "network", "重复边", str(key))
        seen_edges.add(key)

    # 层级约束
    for e in edges:
        d = e["data"]
        s, t, lab = str(d.get("source")), str(d.get("target")), d.get("label")
        if lab == "CONTAINS" and not (s.startswith("HERB::") and t.startswith("MOL")):
            issue("error", "network", "CONTAINS 边方向异常", f"{s}->{t}")
        elif lab == "TARGETS" and not (s.startswith("MOL") and t.startswith("TGT::")):
            issue("error", "network", "TARGETS 边方向异常", f"{s}->{t}")
        elif lab == "INDICATES" and not (s.startswith("TGT::") and t.startswith("DIS::")):
            issue("error", "network", "INDICATES 边方向异常", f"{s}->{t}")

    # 连通性
    herb_ids = set(by_label["HERB"])
    comp_ids = set(by_label["COMPOUND"])
    tgt_ids = set(by_label["TARGET"])
    dis_ids = set(by_label["DISEASE"])
    herb_deg = Counter(str(e["data"]["source"]) for e in edges if e["data"]["label"] == "CONTAINS")
    comp_deg = Counter(str(e["data"]["source"]) for e in edges if e["data"]["label"] == "TARGETS")
    tgt_deg = Counter(str(e["data"]["target"]) for e in edges if e["data"]["label"] == "TARGETS")
    no_comp = [h for h in herb_ids if herb_deg[h] == 0]
    no_tgt = [c for c in comp_ids if comp_deg[c] == 0]
    no_comp_tgt = [t for t in tgt_ids if tgt_deg[t] == 0]
    if no_comp:
        issue("warn", "network", f"{len(no_comp)} 味中药无成分", str(no_comp[:10]))
    if no_tgt:
        issue("warn", "network", f"{len(no_tgt)} 个成分无靶点", str(no_tgt[:5]))
    if no_comp_tgt:
        issue("warn", "network", f"{len(no_comp_tgt)} 个靶点无成分", str(no_comp_tgt[:10]))
    stats["isolated"] = {"herb_no_compound": len(no_comp),
                         "compound_no_target": len(no_tgt),
                         "target_no_compound": len(no_comp_tgt)}

    # OB / DL 阈值
    ob_min = net["meta"].get("ob_min", 30.0)
    dl_min = net["meta"].get("dl_min", 0.18)
    bad_ob = [c for c, d in by_label["COMPOUND"].items()
              if d.get("ob") is not None and d["ob"] < ob_min - 1e-9]
    bad_dl = [c for c, d in by_label["COMPOUND"].items()
              if d.get("dl") is not None and d["dl"] < dl_min - 1e-9]
    miss_ob = [c for c, d in by_label["COMPOUND"].items() if d.get("ob") is None]
    if bad_ob:
        issue("warn", "network", f"{len(bad_ob)} 个成分 OB 低于阈值", str(bad_ob[:5]))
    if bad_dl:
        issue("warn", "network", f"{len(bad_dl)} 个成分 DL 低于阈值", str(bad_dl[:5]))
    if miss_ob:
        issue("warn", "network", f"{len(miss_ob)} 个成分缺 OB 值", str(miss_ob[:5]))

    # 演示数据比例
    demo = [h for h, d in by_label["HERB"].items() if d.get("source") == "demo"]
    stats["demo_herbs"] = len(demo)

    # 靶点注释与结构覆盖
    tinfo = load("target_info.json")
    stats["target_info_coverage"] = f"{len([t for t in by_label['TARGET'] if t.replace('TGT::', '').upper() in {k.upper() for k in tinfo}])}/{len(tgt_ids)}"
    structs = load("compound_structures.json")
    stats["structure_coverage"] = f"{len(structs)}/{len(comp_ids)}"


# ---------------------------------------------------------------- 全库网络
def check_network_full() -> None:
    """全库数据集（network_full.json）：结构完整性 + 引用一致性。

    该文件含全部成分（未做 OB/DL 过滤），故不做阈值判定，
    只核查节点/边的一致性、meta 统计与实际是否吻合、注释覆盖率。
    """
    net = load("network_full.json")
    nodes, edges = net["nodes"], net["edges"]
    ids: set[str] = set()
    dup: list[str] = []
    by_label: dict[str, int] = defaultdict(int)
    for n in nodes:
        d = n.get("data", {})
        nid = d.get("id")
        if not nid:
            issue("error", "network_full", "节点缺少 id", str(d)[:80])
            continue
        if nid in ids:
            dup.append(nid)
        ids.add(nid)
        by_label[d.get("label", "?")] += 1
        if not d.get("name"):
            issue("warn", "network_full", "节点缺少 name", nid)
    if dup:
        issue("error", "network_full", f"节点 id 重复 {len(dup)} 个", str(dup[:5]))

    seen: set[tuple] = set()
    dangling = dup_edge = 0
    edge_label: Counter = Counter()
    for e in edges:
        d = e.get("data", {})
        s, t, lab = d.get("source"), d.get("target"), d.get("label")
        edge_label[lab] += 1
        if s not in ids or t not in ids:
            dangling += 1
        if s == t:
            issue("error", "network_full", "自环边", f"{lab}: {s}")
        key = (s, t, lab)
        if key in seen:
            dup_edge += 1
        seen.add(key)
        if lab == "CONTAINS" and not (str(s).startswith("HERB::") and str(t).startswith("MOL")):
            issue("error", "network_full", "CONTAINS 边方向异常", f"{s}->{t}")
        elif lab == "TARGETS" and not (str(s).startswith("MOL") and str(t).startswith("TGT::")):
            issue("error", "network_full", "TARGETS 边方向异常", f"{s}->{t}")
        elif lab == "INDICATES" and not (str(s).startswith("TGT::") and str(t).startswith("DIS::")):
            issue("error", "network_full", "INDICATES 边方向异常", f"{s}->{t}")
    if dangling:
        issue("error", "network_full", f"{dangling} 条边引用不存在的节点")
    if dup_edge:
        issue("error", "network_full", f"{dup_edge} 条重复边")

    m = net.get("meta", {})
    checks = [("n_herbs", by_label.get("HERB", 0)),
              ("n_compounds", by_label.get("COMPOUND", 0)),
              ("n_targets", by_label.get("TARGET", 0)),
              ("n_diseases", by_label.get("DISEASE", 0)),
              ("n_contains", edge_label.get("CONTAINS", 0)),
              ("n_targets_edges", edge_label.get("TARGETS", 0)),
              ("n_indicates_edges", edge_label.get("INDICATES", 0))]
    for key, actual in checks:
        if m.get(key) != actual:
            issue("error", "network_full", f"meta.{key} 与实际不符",
                  f"meta={m.get(key)} 实际={actual}")

    tinfo = load("target_info.json")
    tgt_names = [n["data"]["name"] for n in nodes if n["data"]["label"] == "TARGET"]
    covered = sum(1 for t in tgt_names if t.upper() in tinfo)
    structs = load("compound_structures.json")
    comp_ids = [n["data"]["id"] for n in nodes if n["data"]["label"] == "COMPOUND"]
    with_struct = sum(1 for c in comp_ids if c in structs)
    active = sum(1 for n in nodes if n["data"]["label"] == "COMPOUND"
                 and n["data"].get("active"))
    stats["network_full"] = {
        "nodes": dict(by_label), "edges": dict(edge_label),
        "active_compounds": active,
        "target_info_coverage": f"{covered}/{len(tgt_names)}",
        "structure_coverage": f"{with_struct}/{len(comp_ids)}",
    }


# ---------------------------------------------------------------- 大分子库
def check_macromolecules() -> None:
    herbs = {n["data"]["name"] for n in load("network.json")["nodes"]
             if n["data"]["label"] == "HERB"}
    poly = load("polysaccharides.json")
    names = set()
    for x in poly["items"]:
        for f in ("id", "name", "en", "kind", "sources", "monosaccharides",
                  "linkage", "mw_distribution", "activities", "reference"):
            if not x.get(f):
                issue("error", "polysaccharides", f"字段 {f} 缺失", x.get("name", "?"))
        if x["name"] in names:
            issue("warn", "polysaccharides", "名称重复", x["name"])
        names.add(x["name"])
        miss = [h for h in x["sources"] if h not in herbs]
        if miss:
            issue("warn", "polysaccharides",
                  "来源中药未被 TCMSP 收录（不影响文献数据本身）",
                  f"{x['name']}: {miss}")
        if x["kind"] not in ("多糖", "寡糖"):
            issue("error", "polysaccharides", "类别非法", f"{x['name']}: {x['kind']}")
    stats["polysaccharides"] = len(poly["items"])

    srna = load("smallrna_peptides.json")
    names = set()
    for x in srna["items"]:
        for f in ("id", "name", "en", "kind", "sequence", "length",
                  "delivery", "mechanism", "activities", "evidence"):
            if not x.get(f):
                issue("error", "smallrna", f"字段 {f} 缺失", x.get("name", "?"))
        if not x.get("sources"):
            issue("warn", "smallrna", "无来源中药（机制参照条目）", x.get("name", "?"))
        if x["name"] in names:
            issue("warn", "smallrna", "名称重复", x["name"])
        names.add(x["name"])
        miss = [h for h in x["sources"] if h not in herbs]
        if miss:
            issue("warn", "smallrna",
                  "来源中药未被 TCMSP 收录（不影响文献数据本身）",
                  f"{x['name']}: {miss}")
        if x["kind"] not in ("miRNA", "多肽", "蛋白质", "酶"):
            issue("error", "smallrna", "类别非法", f"{x['name']}: {x['kind']}")
    stats["smallrna_peptides"] = len(srna["items"])


# ---------------------------------------------------------------- 炮制演变库
def check_processing() -> None:
    herbs = {n["data"]["name"] for n in load("network.json")["nodes"]
             if n["data"]["label"] == "HERB"}
    d = load("processing_evolution.json")

    tc = d["time_courses"]
    seen = set()
    for x in tc:
        key = (x["herb"], x["compound"])
        if key in seen:
            issue("warn", "time_courses", "重复记录", str(key))
        seen.add(key)
        if x.get("evidence_level") != "qualitative_trend":
            issue("error", "time_courses", "时间曲线应为定性趋势（示意数值已移除）", str(key))
        if "values" in x or "time_points" in x:
            issue("error", "time_courses", "定性趋势条目不应携带数值", str(key))
        if not x.get("trend") or not x.get("shape"):
            issue("error", "time_courses", "缺少趋势/溶出形状标注", str(key))
        if x["herb"] not in herbs:
            issue("warn", "time_courses", "中药未被 TCMSP 收录（文献数据本身有效）", x["herb"])
    stats["time_courses"] = len(tc)

    pr = d["processing"]
    seen = set()
    n_values = 0
    for x in pr:
        key = (x["herb"], x["compound"], tuple(x["forms"]))
        if key in seen:
            issue("warn", "processing", "重复记录", str(key))
        seen.add(key)
        if len(set(x["forms"])) != len(x["forms"]):
            issue("error", "processing", "炮制品名称重复", str(key))
        if x["herb"] not in herbs:
            issue("warn", "processing", "中药未被 TCMSP 收录（文献数据本身有效）", x["herb"])
        lv = x.get("evidence_level")
        if lv == "literature_reported":
            # 仅「文献常见报道」条目保留归一化趋势值
            vals = x.get("values")
            if x.get("evidence") != "文献常见报道":
                issue("error", "processing", "证据等级与 evidence 字段不一致", str(key))
            if not vals:
                issue("error", "processing", "文献常见报道条目缺少趋势值", str(key))
            elif len(x["forms"]) != len(vals):
                issue("error", "processing", "炮制品数量与数值数量不一致", str(key))
            else:
                n_values += 1
                # 生品归一化为 100，制品可高于 100（相对增加），上限 300 防止录入错误
                if any(not (0 <= v <= 300) for v in vals):
                    issue("error", "processing", "数值超出合理范围 0-300", str(key))
                # 下降型以生品=100 归一化；上升型（如 5-HMF 生成）以最大值=100 归一化
                if vals[0] != 100 and max(vals) != 100:
                    issue("warn", "processing", "未按生品或最大值归一化为 100", str(key))
                first, last = vals[0], vals[-1]
                direction = x.get("direction", "")
                if direction == "下降" and not last < first:
                    issue("error", "processing", "标注下降但数值未下降", str(key))
                if direction == "上升" and not last > first:
                    issue("error", "processing", "标注上升但数值未上升", str(key))
        elif lv == "qualitative_trend":
            if "values" in x:
                issue("error", "processing", "定性趋势条目不应携带数值", str(key))
            if not x.get("direction"):
                issue("warn", "processing", "定性趋势条目缺少方向标注", str(key))
        else:
            issue("warn", "processing", "证据等级标注不规范", str(key))
    stats["processing"] = len(pr)
    stats["processing_with_values"] = n_values
    if n_values != d["meta"].get("n_core_evidence"):
        issue("error", "processing", "meta.n_core_evidence 与含趋势值条目数不符",
              f"{d['meta'].get('n_core_evidence')} != {n_values}")

    cp = d["compatibility"]
    seen = set()
    for x in cp:
        key = (x["formula"], x["compound"])
        if key in seen:
            issue("warn", "compatibility", "重复记录", str(key))
        seen.add(key)
        if x.get("evidence_level") != "qualitative_trend":
            issue("error", "compatibility", "配伍增溶应为定性趋势（示意数值已移除）", str(key))
        if any(k in x for k in ("single", "combined", "values")):
            issue("error", "compatibility", "定性趋势条目不应携带数值", str(key))
        if not x.get("change"):
            issue("error", "compatibility", "缺少方向标注", str(key))
        if len(x["herbs"]) < 2:
            issue("warn", "compatibility", "涉及中药少于 2 味", str(key))
        miss = [h for h in x["herbs"] if h not in herbs]
        if miss:
            issue("warn", "compatibility",
                  "中药未被 TCMSP 收录（文献数据本身有效）",
                  f"{x['formula']}: {miss}")
    stats["compatibility"] = len(cp)

    # 交叉：炮制库涉及的药是否都有大分子数据（仅提示）
    poly_herbs = {h for x in load("polysaccharides.json")["items"] for h in x["sources"]}
    overlap = poly_herbs & {x["herb"] for x in pr}
    stats["processing_herbs"] = len({x["herb"] for x in pr})
    stats["overlap_poly_processing"] = len(overlap)


# ---------------------------------------------------------------- 文献层
def check_literature() -> None:
    """文献题录与文献证据（PubMed）的一致性核查。"""
    lit = load("literature.json")
    n_items = n_cites = 0
    for b, blk in lit.get("boards", {}).items():
        if not blk.get("items"):
            issue("error", "literature", f"板块 {b} 无文献条目")
        for it in blk.get("items", []):
            n_items += 1
            for c in it.get("citations", []):
                n_cites += 1
                for f in ("pmid", "title", "url"):
                    if not c.get(f):
                        issue("error", "literature", f"题录缺少 {f}",
                              f"{b}/{it.get('name')}")
                if c.get("pmid") and not c["url"].endswith(f"{c['pmid']}/"):
                    issue("error", "literature", "题录 URL 与 PMID 不一致", c["url"])
    lm = lit.get("meta", {})
    if lm.get("n_citations") != n_cites:
        issue("error", "literature", "meta.n_citations 与实际不符",
              f"{lm.get('n_citations')} != {n_cites}")

    ev = load("literature_evidence.json")
    em = ev.get("meta", {})
    evs = ev.get("evidence", [])
    if em.get("n_evidence") != len(evs):
        issue("error", "literature_evidence", "meta.n_evidence 与实际不符",
              f"{em.get('n_evidence')} != {len(evs)}")
    for e in evs:
        for f in ("pmid", "title", "url", "sentence", "subject", "object", "relation"):
            if not e.get(f):
                issue("error", "literature_evidence", f"证据缺少 {f}",
                      e.get("id", "?"))
        if e.get("pmid") and e["url"] != (
                f"https://pubmed.ncbi.nlm.nih.gov/{e['pmid']}/"):
            issue("error", "literature_evidence", "证据 URL 与 PMID 不一致", e["url"])
        if len(e.get("sentence", "")) > 600:
            issue("warn", "literature_evidence", "证据句子过长", e.get("id", "?"))
    stats["literature"] = {
        "boards": len(lit.get("boards", {})), "items": n_items,
        "citations": n_cites,
    }
    edge_rels = ("CONTAINS", "TARGETS", "INDICATES")
    stats["literature_evidence"] = {
        "total": len(evs),
        "in_tcmsp": sum(1 for e in evs if e.get("in_tcmsp")),
        "new_from_literature": sum(1 for e in evs if not e.get("in_tcmsp")
                                   and e.get("relation") in edge_rels),
        "mentions_disease": sum(1 for e in evs
                                if e.get("relation") == "MENTIONS_DISEASE"),
    }
    if em.get("n_new_from_literature") != stats["literature_evidence"]["new_from_literature"]:
        issue("error", "literature_evidence", "meta.n_new_from_literature 与实际不符",
              f"{em.get('n_new_from_literature')} != "
              f"{stats['literature_evidence']['new_from_literature']}")
    if em.get("n_in_tcmsp") != stats["literature_evidence"]["in_tcmsp"]:
        issue("error", "literature_evidence", "meta.n_in_tcmsp 与实际不符",
              f"{em.get('n_in_tcmsp')} != {stats['literature_evidence']['in_tcmsp']}")


def main() -> None:
    check_network()
    check_network()
    if (DATA / "network_full.json").exists():
        check_network_full()
    if (DATA / "literature.json").exists() and (DATA / "literature_evidence.json").exists():
        check_literature()
    check_macromolecules()
    check_processing()

    counts = Counter(i["level"] for i in issues)
    report = {"stats": stats, "issue_counts": dict(counts), "issues": issues}
    (DATA / "validation_report.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")

    print("=" * 66)
    print("数据核查报告")
    print("=" * 66)
    for k, v in stats.items():
        print(f"  {k}: {v}")
    print("-" * 66)
    print(f"  问题统计: error={counts.get('error', 0)}  warn={counts.get('warn', 0)}")
    print("-" * 66)
    for i in issues:
        print(f"[{i['level'].upper():5}] {i['area']:15} {i['msg']} | {i['detail']}")
    if not issues:
        print("  未发现问题")
    print("=" * 66)
    print(f"详细报告已写入 {DATA / 'validation_report.json'}")


if __name__ == "__main__":
    main()
