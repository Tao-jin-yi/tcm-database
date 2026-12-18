"""从 TCMSP 原始抓取数据构建“全库成分”数据集 data/network_full.json。

与 network.json（OB≥30% 且 DL≥0.18 的活性成分）不同，本文件包含
TCMSP 502 味药材的**全部成分**（约 1.3 万个 MOL），以及全部可映射的
成分-靶点、靶点-疾病关系，用于“全库成分”检索。

数据全部来自 TCMSP 原始抓取（tcmsp_full.json）+ UniProt 映射
（tcmsp_target_map.json），不做任何模拟或补全。

运行：python build_network_full.py
"""
from __future__ import annotations

import json
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).parent
DATA = HERE / "data"
RAW = Path(r"c:\Users\tao16\PycharmProjects\PythonProject\tcmsp_full.json")
TMAP = Path(r"c:\Users\tao16\PycharmProjects\PythonProject\tcmsp_target_map.json")
TINFO = DATA / "target_info.json"
STRUCT = DATA / "compound_structures.json"
NETA = DATA / "network.json"      # 活性成分网络：提供药典元数据与结构字段
OUT = DATA / "network_full.json"


def fnum(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


# 疾病名清洗：非疾病（药物类别）或过于宽泛、无法构成疾病-靶点结论的条目丢弃；
# 同义/大小写重复统一到规范名。清洗后疾病数 564 -> 560（丢弃 2、合并 2 个同义条目）。
DISEASE_DROP = {"Analgesics", "Cancer, unspecific"}
DISEASE_ALIAS = {
    "Pain, unspecific": "Pain, unspecified",
    "Rheumatoid-arthritis": "Rheumatoid arthritis",
}


def clean_disease(name: str) -> str:
    """规范化 TCMSP 疾病名；返回空串表示应丢弃该条目。"""
    n = name.strip()
    if not n or n in DISEASE_DROP:
        return ""
    return DISEASE_ALIAS.get(n, n)


def main() -> None:
    raw = json.loads(RAW.read_text(encoding="utf-8"))
    tmap = json.loads(TMAP.read_text(encoding="utf-8"))
    tinfo = json.loads(TINFO.read_text(encoding="utf-8")) if TINFO.exists() else {}
    structs = json.loads(STRUCT.read_text(encoding="utf-8")) if STRUCT.exists() else {}

    # 药典元数据（性味归经/功效）与 PubChem 结构字段：从活性网络与结构库补充
    herb_extra: dict[str, dict] = {}
    comp_extra: dict[str, dict] = {}
    if NETA.exists():
        for n in json.loads(NETA.read_text(encoding="utf-8"))["nodes"]:
            d = n["data"]
            if d.get("label") == "HERB":
                extra = {k: d[k] for k in
                         ("nature", "meridian", "action", "source") if d.get(k)}
                if extra:
                    herb_extra[d["name"]] = extra
            elif d.get("label") == "COMPOUND":
                comp_extra[d["id"]] = {k: d[k] for k in
                                       ("en", "smiles", "formula", "inchikey",
                                        "cid", "img_url") if d.get(k)}

    def target_name_of(protein: str) -> str:
        rec = tmap.get(protein) or {}
        gene = rec.get("gene", "") if isinstance(rec, dict) else ""
        return gene or protein

    herbs = {}
    compounds: dict[str, dict] = {}
    herb_compounds: dict[str, set] = defaultdict(set)
    mol_targets: dict[str, dict] = defaultdict(dict)   # mol -> {target: {svm, rf, validated}}
    target_diseases: dict[str, set] = defaultdict(set)

    for herb, d in raw.items():
        herbs[herb] = {
            "pinyin": d.get("pinyin", ""), "latin": d.get("en", ""),
            "category": d.get("category", ""),
        }
        for ing in d.get("ingredients", []):
            mol = str(ing.get("MOL_ID", ""))
            if not mol.startswith("MOL"):
                continue
            herb_compounds[herb].add(mol)
            if mol not in compounds:
                ob, dl = fnum(ing.get("ob")), fnum(ing.get("dl"))
                compounds[mol] = {
                    "name": ing.get("molecule_name", mol),
                    "ob": ob, "dl": dl,
                    "active": bool(ob is not None and dl is not None
                                   and ob >= 30.0 and dl >= 0.18),
                    "mw": fnum(ing.get("mw")), "alogp": fnum(ing.get("alogp")),
                    "caco2": fnum(ing.get("caco2")), "bbb": fnum(ing.get("bbb")),
                    "hdon": fnum(ing.get("hdon")),
                    "herbs": [],
                }
            compounds[mol]["herbs"].append(herb)

        for t in d.get("targets", []):
            mol = str(t.get("MOL_ID", ""))
            if not mol.startswith("MOL"):
                continue
            tgt = target_name_of(str(t.get("target_name", "")))
            rec = mol_targets[mol].setdefault(tgt, {})
            svm, rf = fnum(t.get("SVM_score")), fnum(t.get("RF_score"))
            if svm is not None:
                rec["svm"] = svm
            if rf is not None:
                rec["rf"] = rf
            rec["validated"] = bool(str(t.get("validated", "")).strip())
            rec["drugbank"] = str(t.get("drugbank_ID", "")).strip()

        for x in d.get("diseases", []):
            tgt = target_name_of(str(x.get("target_name", "")))
            dis = clean_disease(str(x.get("disease_name", "")))
            if dis:
                target_diseases[tgt].add(dis)

    for mol, d in compounds.items():
        d["herbs"] = sorted(set(d["herbs"]))
        d["n_herbs"] = len(d["herbs"])
        d["n_targets"] = len(mol_targets.get(mol, {}))

    targets = sorted({t for m in mol_targets.values() for t in m})
    diseases = sorted({x for s in target_diseases.values() for x in s})
    dis_degree: dict[str, int] = defaultdict(int)
    for diss in target_diseases.values():
        for x in diss:
            dis_degree[x] += 1

    nodes = []
    for h, d in sorted(herbs.items()):
        nodes.append({"data": {"id": f"HERB::{h}", "label": "HERB", "name": h,
                               **d, **herb_extra.get(h, {})}})
    for mol, d in sorted(compounds.items()):
        extra = {**structs.get(mol, {}), **comp_extra.get(mol, {})}
        extra.pop("mw", None)          # 保留 TCMSP 原始数值型分子量
        nodes.append({"data": {"id": mol, "label": "COMPOUND", **d, **extra}})
    for t in targets:
        info = tinfo.get(t.upper(), {})
        nodes.append({"data": {
            "id": f"TGT::{t}", "label": "TARGET", "name": t,
            "degree": sum(1 for m in mol_targets.values() if t in m),
            "n_diseases": len(target_diseases.get(t, set())),
            "protein": info.get("protein", ""),
            "accession": info.get("accession", ""),
        }})
    for x in diseases:
        nodes.append({"data": {"id": f"DIS::{x}", "label": "DISEASE", "name": x,
                               "degree": dis_degree.get(x, 0)}})

    edges = []
    for h, mols in herb_compounds.items():
        for mol in sorted(mols):
            edges.append({"data": {"id": f"C::{h}::{mol}", "source": f"HERB::{h}",
                                   "target": mol, "label": "CONTAINS", "name": "含有"}})
    for mol, tgts in mol_targets.items():
        for t, rec in tgts.items():
            edges.append({"data": {"id": f"T::{mol}::{t}", "source": mol,
                                   "target": f"TGT::{t}", "label": "TARGETS",
                                   "name": "作用", **rec}})
    for t, diss in target_diseases.items():
        for x in diss:
            edges.append({"data": {"id": f"I::{t}::{x}", "source": f"TGT::{t}",
                                   "target": f"DIS::{x}", "label": "INDICATES",
                                   "name": "关联"}})

    n_struct = sum(1 for n in nodes if n["data"]["label"] == "COMPOUND"
                   and n["data"].get("smiles"))
    payload = {
        "meta": {
            "source": "TCMSP 全库 502 味真实抓取（全部成分，未做 OB/DL 过滤）/ UniProt",
            "n_herbs": len(herbs), "n_compounds": len(compounds),
            "n_active_compounds": sum(1 for d in compounds.values() if d["active"]),
            "n_herbs_annotated": len(herb_extra),
            "n_compound_structures": n_struct,
            "n_targets": len(targets), "n_diseases": len(diseases),
            "n_contains": sum(len(v) for v in herb_compounds.values()),
            "n_targets_edges": sum(len(v) for v in mol_targets.values()),
            "n_indicates_edges": sum(len(v) for v in target_diseases.values()),
            "note": "全部成分来自 TCMSP 原始 ingredients；靶点/疾病来自原始 targets/diseases，"
                    "经 UniProt 映射为基因符号（未映射者保留蛋白名）。",
            "generated_by": "build_network_full.py",
        },
        "nodes": nodes,
        "edges": edges,
    }
    OUT.write_text(json.dumps(payload, ensure_ascii=False), encoding="utf-8")
    size = OUT.stat().st_size / 1024 / 1024
    print(f"已生成 {OUT}（{size:.1f} MB）")
    print(f"  中药 {len(herbs)} / 成分 {len(compounds)}（活性 "
          f"{payload['meta']['n_active_compounds']}）/ 靶点 {len(targets)} / 疾病 {len(diseases)}")
    print(f"  边：CONTAINS {payload['meta']['n_contains']} / "
          f"TARGETS {payload['meta']['n_targets_edges']} / "
          f"INDICATES {payload['meta']['n_indicates_edges']}")
    print(f"  药典元数据覆盖 {len(herb_extra)} 味；PubChem 结构 {n_struct} 个；"
          f"靶点注释 {sum(1 for t in targets if t.upper() in tinfo)} 个")


if __name__ == "__main__":
    main()
