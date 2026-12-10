# Reproduction

Python 3.12.16 with [pinned dependencies](requirements.txt); numbering uses the separate [ANARCI/HMMER environment](NUMBERING.md). Source files are acquired from the pinned FLAb revision and checked against the [SHA-256 manifest](manifests/flab-pinned-sha256.json).

```bash
python -m venv .venv
.venv/bin/pip install -r requirements.txt
# Set up .numbering as described in NUMBERING.md
PYTHON=.venv/bin/python NUMBERING_PYTHON=.numbering/bin/python bash scripts/reproduce.sh
```

The workflow verifies and numbers 359 unique chains, computes assay relationships, runs four matched-validation shards across 23 endpoints, merges results, evaluates 24 cross-study model/assay combinations and generates the figures. Execute in a separate local checkout, because detailed data and numbering outputs are subject to the source terms.

Fifteen source-free tests cover descriptor definitions, training-only transformations, group-aware tuning, ridge equivalence and sequence similarity. The workflow also checks inputs and shard completeness during reproduction.
