"""Acquire the Jain clinical-stage antibody developability tables from FLAb at an immutable commit.

The tables are NOT redistributed with this repository. Data-use terms are as stated in FLAb's own README and differ by source:
Jain 2017 (PNAS 114:944): licence field blank in FLAb; Jain 2023 and Jain 2024 (mAbs): CC BY-NC.  Code licensing does not
grant any right in the data.  Review source-specific data terms before acquisition.

    python 01_fetch_flab.py --record     explicit new manifest only: writes manifests/flab-pinned-sha256.json
    python 01_fetch_flab.py              verify: any missing file is fetched, any checksum mismatch aborts (exit 1) and the
                                         offending file is deleted.  Results are never computed from unverified data.
"""
import hashlib
import json
import os
import sys
import urllib.request

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(ROOT, "data", "flab")
PIN = "e05e3f0135783ffb7de412df6a1467e7a0031911"           # Graylab/FLAb commit (immutable)
BASE = f"https://raw.githubusercontent.com/Graylab/FLAb/{PIN}"
CHECKSUMS = os.path.join(ROOT, "manifests", "flab-pinned-sha256.json")

_FILES = {
    # Jain 2017, 137 clinical-stage antibodies
    "aggregation/jain2017biophyscial_HICRT.csv": "HIC retention time",
    "aggregation/jain2017biophysical_ACSINS.csv": "AC-SINS",
    "aggregation/jain2017biophysical_CSIBLI.csv": "CS-I BLI",
    "aggregation/jain2017biophysical_SAS.csv": "SAS slope",
    "aggregation/jain2017biophysical_SGACSINS.csv": "SGAC-SINS",
    "expression/jain2017biophysical_HEK.csv": "HEK titer",
    "polyreactivity/jain2017biophysical_BVPELISA.csv": "BVP ELISA",
    "polyreactivity/jain2017biophysical_CICRT.csv": "CIC retention time",
    "polyreactivity/jain2017biophysical_ELISA.csv": "ELISA",
    "polyreactivity/jain2017biophysical_PSR.csv": "PSR",
    "polyreactivity/jain2017biophysical_SMACRT.csv": "SMAC retention time",
    "thermostability/jain2017biophysical_Tm.csv": "Fab Tm",
    # Jain 2023, same clinical-stage panel, additional assays
    "pharmacokinetics/jain2023identifying_FcRnRelRT3.csv": "FcRn relative RT",
    "pharmacokinetics/jain2023identifying_HEPRT3.csv": "heparin RT",
    "polyreactivity/jain2023identifying_DNP.csv": "DNP",
    "polyreactivity/jain2023identifying_FA2.csv": "FA.2",
    "polyreactivity/jain2023identifying_FVC32.csv": "Fe.C3.2",
    "polyreactivity/jain2023identifying_FvFVIII2.csv": "Fe.FVIII.2",
    "polyreactivity/jain2023identifying_FvLysM2.csv": "Fe.LysM.2",
    "polyreactivity/jain2023identifying_Heme2.csv": "Heme.2",
    "polyreactivity/jain2023identifying_HemeC32.csv": "Heme.C3.2",
    "polyreactivity/jain2023identifying_HemeFVIII2.csv": "Heme.FVIII.2",
    "polyreactivity/jain2023identifying_HemeLysM2.csv": "Heme.LysM.2",
    # Jain 2024, 43 germline Fv antibodies, an independent campaign
    "aggregation/jain2024assessment_ACSINS.csv": "AC-SINS",
    "aggregation/jain2024assessment_CIC.csv": "CIC",
    "aggregation/jain2024assessment_CSSINS.csv": "CS-SINS",
    "aggregation/jain2024assessment_Fab_pI.csv": "Fab pI",
    "aggregation/jain2024assessment_HIC.csv": "HIC RT",
    "aggregation/jain2024assessment_SEC.csv": "SEC monomer",
    "aggregation/jain2024assessment_cIEF.csv": "cIEF main peak",
    "polyreactivity/jain2024assessment_Herapin_RT.csv": "heparin RT",
    "polyreactivity/jain2024assessment_PSR.csv": "PSR",
    "thermostability/jain2024assessment_Tm.csv": "Fab Tm",
    "pharmacokinetics/jain2024assessment_FcRn.csv": "FcRn recycling",
    "pharmacokinetics/jain2024assessment_tg32_clearance.csv": "Tg32 clearance",
    "pharmacokinetics/jain2024assessment_tg32_halflife.csv": "Tg32 half-life",
    # FLAb licence statement at the pinned commit
    "../LICENSE": "FLAb LICENSE",
}
FILES = {("LICENSE" if k == "../LICENSE" else "data/" + k): v for k, v in _FILES.items()}   # path from the repository root


def sha256(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def main(record):
    os.makedirs(DATA, exist_ok=True)
    expected = {} if record else json.load(open(CHECKSUMS))
    if record and os.path.exists(CHECKSUMS):
        sys.exit("Existing pinned manifest must not be overwritten")
    if not record and set(expected) != set(FILES):
        sys.exit("flab-pinned-sha256.json does not match the file list; refusing to continue (run with --record only on purpose)")
    out = {}
    for rel in FILES:
        path = os.path.join(DATA, rel)
        os.makedirs(os.path.dirname(path), exist_ok=True)
        if not os.path.exists(path):
            req = urllib.request.Request(f"{BASE}/{rel}", headers={"User-Agent": "developability-fetch/1.0"})
            with urllib.request.urlopen(req, timeout=120) as r, open(path, "wb") as f:
                f.write(r.read())
        h = sha256(path)
        if not record and h != expected[rel]:
            os.remove(path)
            sys.exit(f"CHECKSUM MISMATCH {rel}: {h} != {expected[rel]}; file deleted, aborting")
        out[rel] = h
        print("ok", rel, h[:12])
    if record:
        json.dump(out, open(CHECKSUMS, "w"), indent=1)
        print("recorded", len(out), "checksums at commit", PIN)


if __name__ == "__main__":
    main("--record" in sys.argv)
