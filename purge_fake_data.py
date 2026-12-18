"""真实性重建：以 TCMSP 原始抓取数据为准，清除演示药材与模拟成分。

校验内容：
  1) 保留的中药必须存在于 tcmsp_full.json（502 味真实抓取）；
  2) 保留的成分必须存在于原始 ingredients 的 MOL_ID 集合（排除 SIM* 模拟成分）；
  3) CONTAINS 边必须与原始“某药含有某成分”一致；
  4) TARGETS 边必须与原始 targets 一致（按蛋白名映射基因符号后比对）；
  5) INDICATES 边必须与原始 diseases 一致。

用法：
  python purge_fake_data.py                        # 仅审计 network.json
  python purge_fake_data.py --apply                # 写出清洗后的 network.json
  python purge_fake_data.py --file data/network_full.json   # 审计全库数据集
"""
from __future__ import annotations

import json
import shutil
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).parent
DATA = HERE / "data"
NETWORK = DATA / "network.json"
BACKUP = DATA / "network_with_demo.bak.json"
RAW = Path(r"c:\Users\tao16\PycharmProjects\PythonProject\tcmsp_full.json")
TMAP = Path(r"c:\Users\tao16\PycharmProjects\PythonProject\tcmsp_target_map.json")


def main() -> None:
    apply = "--apply" in sys.argv
    target = NETWORK
    if "--file" in sys.argv:
        idx = sys.argv.index("--file")
        target = Path(sys.argv[idx + 1])
        if not target.is_absolute():
            target = HERE / target
        apply = False            # 指定外部文件时只审计，不覆盖
    net = json.loads(target.read_text(encoding="utf-8"))
    raw = json.loads(RAW.read_text(encoding="utf-8"))
    tmap = json.loads(TMAP.read_text(encoding="utf-8")) if TMAP.exists() else {}

    # ---------- 原始真实数据索引 ----------
    real_herbs = set(raw)
    herb_mols: dict[str, set] = {}
    mol_set: set[str] = set()
    for h, d in raw.items():
        ids = {str(ing.get("MOL_ID", "")) for ing in d.get("ingredients", [])}
        ids = {i for i in ids if i.startswith("MOL")}
        herb_mols[h] = ids
        mol_set |= ids

    def gene_of(protein: str) -> str:
        rec = tmap.get(protein) or {}
        return rec.get("gene", "") if isinstance(rec, dict) else ""

    mol_targets: set[tuple] = set()          # (MOL_ID, 基因符号)
    mol_targets_protein: set[tuple] = set()  # (MOL_ID, 原始蛋白名) 用于回退比对
    tgt_unmapped = 0
    for h, d in raw.items():
        for t in d.get("targets", []):
            mol = str(t.get("MOL_ID", ""))
            name = str(t.get("target_name", ""))
            mol_targets_protein.add((mol, name))
            gene = gene_of(name)
            if gene:
                mol_targets.add((mol, gene))
            else:
                tgt_unmapped += 1

    gene_diseases: set[tuple] = set()          # (基因符号, 疾病名)
    gene_diseases_protein: set[tuple] = set()  # (原始蛋白名, 疾病名)
    dis_unmapped = 0
    for h, d in raw.items():
        for x in d.get("diseases", []):
            name = str(x.get("target_name", ""))
            dis = str(x.get("disease_name", ""))
            gene_diseases_protein.add((name, dis))
            gene = gene_of(name)
            if gene:
                gene_diseases.add((gene, dis))
            else:
                dis_unmapped += 1

    # ---------- 现有网络 ----------
    nodes, edges = net["nodes"], net["edges"]
    by_label: dict[str, list] = {k: [] for k in ("HERB", "COMPOUND", "TARGET", "DISEASE")}
    for n in nodes:
        by_label[n["data"]["label"]].append(n)

    # 边索引
    contains, targets, indicates = [], [], []
    for e in edges:
        lab = e["data"].get("label")
        if lab == "CONTAINS":
            contains.append(e)
        elif lab == "TARGETS":
            targets.append(e)
        elif lab == "INDICATES":
            indicates.append(e)

    # ---------- 逐边真实性校验 ----------
    bad_contains = []
    for e in contains:
        h = str(e["data"]["source"]).replace("HERB::", "")
        m = str(e["data"]["target"])
        if h not in real_herbs or m not in herb_mols.get(h, set()):
            bad_contains.append((h, m))

    bad_targets = []
    unverifiable_targets = 0
    for e in targets:
        m = str(e["data"]["source"])
        g = str(e["data"]["target"]).replace("TGT::", "")
        if m not in mol_set:
            bad_targets.append((m, g, "成分不在原始数据"))
        elif (m, g) in mol_targets or (m, g) in mol_targets_protein:
            continue
        else:
            unverifiable_targets += 1
            bad_targets.append((m, g, "原始数据无此成分-靶点对"))

    bad_indicates = []
    unverifiable_indicates = 0
    for e in indicates:
        g = str(e["data"]["source"]).replace("TGT::", "")
        dis = str(e["data"]["target"]).replace("DIS::", "")
        if (g, dis) in gene_diseases or (g, dis) in gene_diseases_protein:
            continue
        unverifiable_indicates += 1
        bad_indicates.append((g, dis))

    print("=" * 70)
    print("真实性审计（以 TCMSP 原始抓取为准）")
    print("=" * 70)
    print(f"原始 TCMSP 药材: {len(real_herbs)} 味；原始成分 MOL_ID: {len(mol_set)} 个")
    print(f"原始成分-靶点对(可映射): {len(mol_targets)}；靶点-疾病对(可映射): {len(gene_diseases)}")
    print("-" * 70)
    print(f"现网络: 中药 {len(by_label['HERB'])} / 成分 {len(by_label['COMPOUND'])} / "
          f"靶点 {len(by_label['TARGET'])} / 疾病 {len(by_label['DISEASE'])}")
    print(f"  CONTAINS 边 {len(contains)}，不真实 {len(bad_contains)}")
    print(f"  TARGETS  边 {len(targets)}，无法核验 {unverifiable_targets}")
    print(f"  INDICATES边 {len(indicates)}，无法核验 {unverifiable_indicates}")
    print(f"  原始数据中未映射基因的靶点记录: {tgt_unmapped}，疾病记录: {dis_unmapped}")
    demo = [n["data"]["name"] for n in by_label["HERB"] if n["data"]["name"] not in real_herbs]
    sim = [n["data"]["id"] for n in by_label["COMPOUND"] if not str(n["data"]["id"]).startswith("MOL")]
    print(f"  演示药材 {len(demo)} 味: {demo[:20]}")
    print(f"  非 MOL 成分 {len(sim)} 个: {sim}")

    if not apply:
        print("-" * 70)
        print("未写盘。确认后运行：python purge_fake_data.py --apply")
        return

    # ---------- 重建：只保留可核验为真的部分 ----------
    keep_herbs = {n["data"]["name"] for n in by_label["HERB"]
                  if n["data"]["name"] in real_herbs}
    # CONTAINS：药-成分对必须在原始 ingredients 中
    keep_contains = [e for e in contains
                     if str(e["data"]["source"]).replace("HERB::", "") in keep_herbs
                     and str(e["data"]["target"]) in herb_mols.get(
                         str(e["data"]["source"]).replace("HERB::", ""), set())]
    keep_compounds = {str(e["data"]["target"]) for e in keep_contains}
    # TARGETS：只保留原始 targets 中可核验的（成分真实但靶点关联缺失的边一律丢弃）
    keep_targets_edges = []
    for e in targets:
        m = str(e["data"]["source"])
        g = str(e["data"]["target"]).replace("TGT::", "")
        if m in keep_compounds and ((m, g) in mol_targets or (m, g) in mol_targets_protein):
            keep_targets_edges.append(e)
    keep_targets = {str(e["data"]["target"]).replace("TGT::", "") for e in keep_targets_edges}
    # INDICATES：只保留原始 diseases 中可核验的
    keep_indicates = []
    for e in indicates:
        g = str(e["data"]["source"]).replace("TGT::", "")
        dis = str(e["data"]["target"]).replace("DIS::", "")
        if g in keep_targets and ((g, dis) in gene_diseases or (g, dis) in gene_diseases_protein):
            keep_indicates.append(e)
    keep_diseases = {str(e["data"]["target"]).replace("DIS::", "") for e in keep_indicates}

    new_nodes = [n for n in nodes
                 if (n["data"]["label"] == "HERB" and n["data"]["name"] in keep_herbs)
                 or (n["data"]["label"] == "COMPOUND" and n["data"]["id"] in keep_compounds)
                 or (n["data"]["label"] == "TARGET"
                     and n["data"]["name"] in keep_targets)
                 or (n["data"]["label"] == "DISEASE"
                     and n["data"]["name"] in keep_diseases)]
    new_edges = keep_contains + keep_targets_edges + keep_indicates

    # 重算节点度数相关字段，避免残留旧统计
    from collections import Counter as _C
    comp_tdeg = _C(str(e["data"]["source"]) for e in keep_targets_edges)
    comp_hdeg = _C(str(e["data"]["target"]) for e in keep_contains)
    tgt_deg = _C(str(e["data"]["target"]).replace("TGT::", "") for e in keep_targets_edges)
    tgt_ddis = _C(str(e["data"]["source"]).replace("TGT::", "") for e in keep_indicates)
    dis_deg = _C(str(e["data"]["target"]).replace("DIS::", "") for e in keep_indicates)
    for n in new_nodes:
        d = n["data"]
        lab = d["label"]
        if lab == "COMPOUND":
            d["n_targets"] = comp_tdeg.get(d["id"], 0)
            d["n_herbs"] = comp_hdeg.get(d["id"], 0)
        elif lab == "TARGET":
            d["degree"] = tgt_deg.get(d["name"], 0)
            d["n_diseases"] = tgt_ddis.get(d["name"], 0)
        elif lab == "DISEASE":
            d["degree"] = dis_deg.get(d["name"], 0)

    meta = dict(net.get("meta", {}))
    meta.update({
        "source": "TCMSP 全库 502 味真实抓取数据（草药-成分-靶点-疾病）/ UniProt",
        "n_tcmsp_herbs": len(keep_herbs),
        "n_demo_herbs": 0,
        "n_compounds": len(keep_compounds),
        "n_targets": len(keep_targets),
        "n_diseases": len(keep_diseases),
        "n_contains_edges": len(keep_contains),
        "n_target_edges": len(keep_targets_edges),
        "n_indicate_edges": len(keep_indicates),
        "purged": "已移除演示药材、SIM 模拟成分及原始数据中无实据的关联边",
        "verification": {
            "contains_verified": len(keep_contains),
            "contains_removed": len(contains) - len(keep_contains),
            "targets_verified": len(keep_targets_edges),
            "targets_removed": len(targets) - len(keep_targets_edges),
            "indicates_verified": len(keep_indicates),
            "indicates_removed": len(indicates) - len(keep_indicates),
        },
        "generated_by": "purge_fake_data.py（以 TCMSP 原始抓取逐边核验）",
    })

    if not BACKUP.exists():
        shutil.copy2(NETWORK, BACKUP)
    NETWORK.write_text(json.dumps({"meta": meta, "nodes": new_nodes, "edges": new_edges},
                                  ensure_ascii=False), encoding="utf-8")
    print("-" * 70)
    print(f"已写盘：中药 {len(keep_herbs)} / 成分 {len(keep_compounds)} / "
          f"靶点 {len(keep_targets)} / 疾病 {len(keep_diseases)}")
    print(f"边：CONTAINS {len(keep_contains)} / TARGETS {len(keep_targets_edges)} / "
          f"INDICATES {len(keep_indicates)}")
    print(f"原文件备份：{BACKUP}")


if __name__ == "__main__":
    main()
