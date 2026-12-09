# Experimental sources

| Source | Contents used |
|---|---|
| [Jain et al. 2017, PNAS 114:944–949](https://doi.org/10.1073/pnas.1616408114) | 137 antibodies, twelve experimental readouts. |
| [Jain, Boland & Vásquez 2023, mAbs 15:2200540](https://doi.org/10.1080/19420862.2023.2200540) | 11 of 22 compiled in-vitro endpoints, 112–132 antibodies per endpoint, partially overlapping clinical-stage panel. |
| [Jain et al. 2024, mAbs 16:2384104](https://doi.org/10.1080/19420862.2024.2384104) | Ten carried readouts on 43 selected HEL-campaign IgGs; no matching training heavy or light chain. |

Machine-readable inputs are drawn from [FLAb's immutable revision](https://github.com/Graylab/FLAb/tree/e05e3f0135783ffb7de412df6a1467e7a0031911). scripts/01_fetch_flab.py acquires and checks 37 files (including the FLAb licensing statement). The versioned manifest [flab-pinned-sha256.json](manifests/flab-pinned-sha256.json) records SHA-256 values measured at that pinned commit. The default downloader fails on mismatches and cannot overwrite the expected manifest.

The 2017 paper lists three original supplementary XLSX files on PMC ([supplementary listing](https://pmc.ncbi.nlm.nih.gov/articles/PMC5293111/#s4)). The original supplementary workbooks could not be acquired, so measurements were not independently reconciled to the primary sheets. The 2024 paper links KMAB_A_2384104_SM4152.xlsx. No separately licensed supplementary deposit was authenticated for the 2023 or 2024 articles. The manuscript and FLAb copies are not interchangeable evidence of redistribution rights.
