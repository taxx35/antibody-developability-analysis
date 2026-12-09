"""IMGT numbering of every unique heavy and light chain in the fetched Jain tables with ANARCI (needs ANARCI + HMMER).

Writes data/derived/numbered_chains.csv: one row per unique chain sequence with its IMGT regions and chain type.
Any chain that ANARCI cannot number aborts the run (no silent drops).
"""
import glob
import os
import sys

import pandas as pd
from anarci import anarci

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FLAB = os.path.join(ROOT, "data", "flab", "data")
OUT = os.path.join(ROOT, "data", "derived")
# IMGT region boundaries (inclusive position numbers)
REGIONS = {"FR1": (1, 26), "CDR1": (27, 38), "FR2": (39, 55), "CDR2": (56, 65), "FR3": (66, 104), "CDR3": (105, 117), "FR4": (118, 128)}


def main():
    import dev_common as C
    C.verify_checksums()
    seqs = set()
    for f in glob.glob(os.path.join(FLAB, "*", "jain*.csv")):
        d = pd.read_csv(f)
        seqs |= set(d.heavy) | set(d.light)
    seqs = sorted(seqs)
    res, details, _hit_tables = anarci([(f"s{i}", s) for i, s in enumerate(seqs)], scheme="imgt", output=False, assign_germline=True)
    rows, fails = [], []
    for i, s in enumerate(seqs):
        if res[i] is None or details[i] is None:
            fails.append(s)
            continue
        numbering, start, end = res[i][0]                    # first domain only
        reg = {k: "" for k in REGIONS}
        for (pos, ins), aa in numbering:
            if aa == "-":
                continue
            for k, (a, b) in REGIONS.items():
                if a <= pos <= b:
                    reg[k] += aa
        det = details[i][0]
        rows.append(dict(seq=s, chain=det["chain_type"], species=det["species"], evalue=det["evalue"], bitscore=det["bitscore"],
                         v_gene=det.get("germlines", {}).get("v_gene", [[None, None]])[0][1] if det.get("germlines") else None,
                         n_domains=len(res[i]), aligned_len=end - start + 1, seq_len=len(s), **reg))
    if fails:
        sys.exit(f"{len(fails)} chains could not be numbered; aborting")
    os.makedirs(OUT, exist_ok=True)
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(OUT, "numbered_chains.csv"), index=False)
    print(len(out), "unique chains numbered;", out.chain.value_counts().to_dict(), "| species:", out.species.value_counts().to_dict())
    print("sequence not fully covered by the numbered domain:", int((out.aligned_len != out.seq_len).sum()))


if __name__ == "__main__":
    main()
