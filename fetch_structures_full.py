"""用 PubChem 官方 PUG REST 补全成分的化学结构（面向全库数据集）。

现有 data/compound_structures.json 只覆盖活性网络里的 500 余个成分；
全库数据集（data/network_full.json）共 1.3 万个成分，绝大多数成分详情页
缺少 SMILES / 分子式 / 2D 结构图。本脚本按成分英文名逐个查询 PubChem
（免费、无需 key），把结果**增量合并**进 compound_structures.json。

未检索到的名称记入 data/structure_misses.json，避免每次重复请求。

用法：
    python fetch_structures_full.py                 # 只补活性成分
    python fetch_structures_full.py --all           # 补全部成分
    python fetch_structures_full.py --limit 60      # 试跑前 60 个
"""
from __future__ import annotations

import argparse
import json
import threading
import time
import urllib.error
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Dict, List

HERE = Path(__file__).parent
DATA = HERE / "data"
NETWORK_FULL = DATA / "network_full.json"
NETWORK = DATA / "network.json"
OUT = DATA / "compound_structures.json"
MISSES = DATA / "structure_misses.json"

PUBCHEM = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/"
PROPS = "IsomericSMILES,MolecularFormula,MolecularWeight,InChIKey"
WORKERS = 4
PAUSE = 0.25      # 每个任务提交间隔，整体约 5 请求/秒（PubChem 公共接口上限）


def candidates(all_compounds: bool) -> Dict[str, str]:
    """待补成分：MOL_ID -> 英文名（优先全库，其次活性网络）。"""
    path = NETWORK_FULL if NETWORK_FULL.exists() else NETWORK
    net = json.loads(path.read_text(encoding="utf-8"))
    out: Dict[str, str] = {}
    for n in net["nodes"]:
        d = n["data"]
        if d.get("label") != "COMPOUND":
            continue
        if not all_compounds and not d.get("active", True):
            continue
        name = str(d.get("name") or "").strip()
        if name and name.upper() != d["id"].upper():
            out[d["id"]] = name
    return out


def fetch(name: str) -> dict | None:
    """按名称查 PubChem；网络失败返回 None，查无结果返回 {}。"""
    url = (PUBCHEM + urllib.parse.quote(name, safe="")
           + f"/property/{PROPS}/JSON")
    for attempt in range(2):
        try:
            with urllib.request.urlopen(url, timeout=25) as resp:
                props = json.load(resp)["PropertyTable"]["Properties"][0]
            cid = props.get("CID")
            return {
                "smiles": props.get("IsomericSMILES") or props.get("SMILES") or "",
                "formula": props.get("MolecularFormula", ""),
                "mw": props.get("MolecularWeight", ""),
                "inchikey": props.get("InChIKey", ""),
                "cid": cid,
                "img_url": (f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/"
                            f"cid/{cid}/PNG?image_size=large") if cid else "",
                "source": "PubChem",
            }
        except urllib.error.HTTPError as exc:
            if exc.code == 404:          # 名称无匹配
                return {}
            if exc.code in (429, 500, 502, 503, 504) and attempt == 0:
                time.sleep(2)
                continue
            return None
        except Exception:
            if attempt == 0:
                time.sleep(1.5)
                continue
            return None
    return None


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--all", action="store_true", help="补全库全部成分")
    parser.add_argument("--limit", type=int, default=0, help="只查前 N 个（试跑）")
    args = parser.parse_args()

    pool = candidates(args.all)
    structures: Dict[str, dict] = {}
    if OUT.exists():
        structures = json.loads(OUT.read_text(encoding="utf-8"))
    misses: Dict[str, str] = {}
    if MISSES.exists():
        misses = json.loads(MISSES.read_text(encoding="utf-8"))

    todo = [(mid, name) for mid, name in sorted(pool.items())
            if mid not in structures and mid not in misses]
    if args.limit:
        todo = todo[:args.limit]
    print(f"候选成分 {len(pool)} 个，已有结构 {len(structures)} 个，"
          f"已知无匹配 {len(misses)} 个，本次待查 {len(todo)} 个")

    lock = threading.Lock()
    done = added = failed = 0

    def work(mid: str, name: str) -> None:
        nonlocal done, added, failed
        info = fetch(name)
        with lock:
            done += 1
            if info is None:
                failed += 1
            elif info:
                structures[mid] = info
                added += 1
            else:
                misses[mid] = name
            if done % 100 == 0 or done == len(todo):
                OUT.write_text(json.dumps(structures, ensure_ascii=False),
                               encoding="utf-8")
                MISSES.write_text(json.dumps(misses, ensure_ascii=False),
                                  encoding="utf-8")
                print(f"[{done}/{len(todo)}] 新增结构 {added}，无匹配 "
                      f"{len(misses)}，网络失败 {failed}", flush=True)

    with ThreadPoolExecutor(max_workers=WORKERS) as ex:
        futures = []
        for mid, name in todo:
            futures.append(ex.submit(work, mid, name))
            time.sleep(PAUSE / WORKERS)
        for f in as_completed(futures):
            f.result()

    OUT.write_text(json.dumps(structures, ensure_ascii=False), encoding="utf-8")
    MISSES.write_text(json.dumps(misses, ensure_ascii=False), encoding="utf-8")
    print(f"\n完成：结构库共 {len(structures)} 条（本次新增 {added}），"
          f"无匹配 {len(misses)}，网络失败 {failed}")
    print(f"已写入 {OUT}")


if __name__ == "__main__":
    main()
