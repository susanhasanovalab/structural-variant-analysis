"""10 gen üçün struktur əhatəsi -> gene_structure_coverage.csv

İşə salmaq:  pip install requests
             python gene_structure_coverage.py
Səmanın mövqeləri hazır olanda eyni qovluğa positions.csv qoy (sütunlar: gene,position).
"""
import csv
import os
from concurrent.futures import ThreadPoolExecutor

import requests

GENES = {
    "TP53": "P04637", "KRAS": "P01116", "BRAF": "P15056", "EGFR": "P00533",
    "PTEN": "P60484", "PIK3CA": "P42336", "CDKN2A": "P42771",
    "BRCA1": "P38398", "MLH1": "P40692", "RB1": "P06400",
}
PDBE = "https://www.ebi.ac.uk/pdbe/api"


def get_json(url):
    r = requests.get(url, timeout=60)
    if r.status_code == 404:
        return None
    r.raise_for_status()
    return r.json()


def residues(s):
    """Yalnız koordinatı olan (müşahidə olunan) UniProt qalıqları."""
    return set(s["obs"])


def add_observed(acc, s):
    """s["obs"] = {UniProt mövqeyi: PDB nömrəsi}."""
    pdb, chain = s["pdb_id"], s["chain_id"]
    segments = get_json(f"{PDBE}/mappings/uniprot/{pdb}")[pdb]["UniProt"][acc]["mappings"]
    cov = get_json(f"{PDBE}/pdb/entry/polymer_coverage/{pdb}/chain/{chain}")
    ranges = [o for mol in cov[pdb]["molecules"] for ch in mol["chains"]
              for o in ch["observed"]]
    s["obs"] = {}
    for m in segments:
        if m["chain_id"] != chain:
            continue
        first = m["start"]["residue_number"]
        last = first + m["unp_end"] - m["unp_start"]
        for o in ranges:
            a, b = o["start"], o["end"]
            for seq in range(max(first, a["residue_number"]),
                             min(last, b["residue_number"]) + 1):
                s["obs"][m["unp_start"] + seq - first] = (
                    a["author_residue_number"] + seq - a["residue_number"])
    return s


def observed_structures(acc, found):
    unique = {}
    for s in found:
        unique.setdefault(s["pdb_id"], s)

    def safe(s):
        try:
            return add_observed(acc, s)
        except Exception as e:
            print("  alınmadı:", s["pdb_id"], type(e).__name__, e)

    with ThreadPoolExecutor(8) as pool:
        done = [s for s in pool.map(safe, unique.values()) if s]
    if len(done) < 0.9 * len(unique):
        raise SystemExit("Çox struktur alınmadı. Bu ekranı Claude-a göndər.")
    return done


def as_ranges(numbers):
    out = []
    for n in sorted(numbers):
        if out and n == out[-1][1] + 1:
            out[-1][1] = n
        else:
            out.append([n, n])
    return ", ".join(f"{a}-{b}" for a, b in out)


def weight(s):
    """Keyfiyyət çəkisi: rentgen/EM rezolyusiyası yaxşı olan üstündür."""
    res = s.get("resolution")
    if res and res <= 3.0:
        return 1.0
    if res and res <= 3.5:
        return 0.8
    if "NMR" in s["experimental_method"]:
        return 0.5
    return 0.3


def pick_best(structures, n=3):
    """Yeni qalıq sayı x keyfiyyət; 30-dan az yeni qalıq verənlər seçilmir."""
    chosen, covered = [], set()
    while len(chosen) < n:
        pool = [s for s in structures if len(residues(s) - covered) >= 30]
        if not pool:
            break
        best = max(pool, key=lambda s: (len(residues(s) - covered) * weight(s),
                                        -(s.get("resolution") or 99)))
        chosen.append(best)
        covered |= residues(best)
    return chosen


def check_position(s, pos):
    if pos not in s["obs"]:
        return f"{pos}: yoxdur"
    auth = s["obs"][pos]
    note = "" if auth == pos else " (nömrələr uyğun deyil!)"
    return f"{pos}: var, PDB {auth}{note}"


def load_positions():
    out = {}
    if os.path.exists("positions.csv"):
        with open("positions.csv", encoding="utf-8-sig") as f:
            for row in csv.DictReader(f):
                out.setdefault(row["gene"].strip(), []).append(int(row["position"]))
    return out


def main():
    positions = load_positions()
    rows = []
    for gene, acc in GENES.items():
        print(gene, "...")
        length = get_json(f"https://rest.uniprot.org/uniprotkb/{acc}.json")["sequence"]["length"]
        found = (get_json(f"{PDBE}/mappings/best_structures/{acc}") or {}).get(acc, [])
        found = observed_structures(acc, found)
        covered = set().union(*(residues(s) for s in found)) if found else set()
        models = get_json(f"https://alphafold.ebi.ac.uk/api/prediction/{acc}") or []
        model = next((m for m in models if m.get("entryId") == f"AF-{acc}-F1"), None)
        base = {
            "gene": gene, "uniprot_id": acc, "length": length,
            "total_pdb_coverage_pct": round(100 * len(covered) / length, 1),
            "alphafold_model": "bəli" if model else "xeyr",
            "mean_plddt": model.get("globalMetricValue", "") if model else "",
        }
        for rank, s in enumerate(pick_best(found), 1) if pick_best(found) else [(0, None)]:
            row = dict(base)
            if s:
                row.update({
                    "rank": rank, "pdb_id": s["pdb_id"], "chain": s["chain_id"],
                    "method": s["experimental_method"],
                    "resolution_A": s.get("resolution") or "",
                    "uniprot_range": as_ranges(s["obs"]),
                    "structure_coverage_pct": round(100 * len(residues(s)) / length, 1),
                    "positions_check": "; ".join(
                        check_position(s, p) for p in positions.get(gene, [])),
                })
            rows.append(row)

    fields = ["gene", "uniprot_id", "length", "total_pdb_coverage_pct",
              "alphafold_model", "mean_plddt", "rank", "pdb_id", "chain", "method",
              "resolution_A", "uniprot_range", "structure_coverage_pct",
              "positions_check"]
    with open("gene_structure_coverage.csv", "w", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)
    print("Hazırdır: gene_structure_coverage.csv")


if __name__ == "__main__":
    main()
