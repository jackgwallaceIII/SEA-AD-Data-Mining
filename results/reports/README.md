# SEA-AD data-structure reports

One page per region, built from the catalog, the per-file inspect reports and the known-issues file (`python scripts/index.py report --all`).

| region | name | region-only units | size | shared units | inspected (region-only / shared) | known issues |
|---|---|---:|---:|---:|---:|---:|
| [AnG](AnG.md) | angular gyrus | 77 | 18.58 GB | 60 | 0 / 0 | 0 |
| [CaH](CaH.md) | head of caudate | 101 | 877.91 GB | — | 0 / 0 | 0 |
| [DFC](DFC.md) | dorsolateral prefrontal cortex | 7,618 | 1.16 TB | 60 | 0 / 0 | 2 |
| [ESOC](ESOC.md) | extrastriate occipital cortex | 0 | 0 B | 4,430 | 0 / 0 | 0 |
| [FI](FI.md) | agranular frontal insular cortex (area FI) | 75 | 18.75 GB | 60 | 0 / 0 | 0 |
| [HIP](HIP.md) | hippocampus (hippocampal formation) | 74 | 17.42 GB | 16,432 | 0 / 0 | 0 |
| [ITG](ITG.md) | inferior temporal gyrus | 78 | 48.64 GB | 60 | 0 / 0 | 0 |
| [LEC](LEC.md) | lateral (rostral) entorhinal cortex | 67 | 14.93 GB | 60 | 0 / 0 | 2 |
| [MEC](MEC.md) | medial (caudal) entorhinal cortex | 115 | 82.18 GB | 16,432 | 0 / 0 | 0 |
| [MTG](MTG.md) | middle temporal gyrus | 7,368 | 4.29 TB | 8,392 | 0 / 0 | 7 |
| [STG](STG.md) | superior temporal gyrus | 78 | 67.44 GB | 8,392 | 0 / 0 | 0 |
| [V1C](V1C.md) | primary visual cortex (striate, area 17) | 76 | 53.09 GB | 4,490 | 0 / 0 | 0 |
| **all regions, region-only** |  | 15,727 | 6.65 TB |  | 0 |  |
| **shared by several regions** | each counted once | 29,194 | 2.53 TB |  | 0 |  |
| **no single region** | project-wide, documentation, unassigned | 790 | 60.03 GB |  | 0 |  |
| **total current data** | matches the catalog, deprecated excluded | 45,711 | 9.24 TB |  | 0 |  |

- *region-only* units belong to exactly one region; their sizes add up to the 'all regions, region-only' row.
- *shared units* cover several regions (the multi-region release, region-pair neuropathology folders such as HIP+MEC or V1C+ESOC). Each region's page lists them, so the per-region column counts a shared unit under every region it covers; the 'shared by several regions' row counts each once.
- *inspected* = files whose structure was checked. A file in a shared unit is shown after the slash for every region it covers, so the per-region numbers do not add up; the bold rows count each file once.
- *known issues* = issues whose pattern matches any of the region's units, region-only or shared.
- Deprecated units (`previous_objects/`) are left out everywhere: 297 units, 570.01 GB.

## Other sources (not in the S3 buckets)

Open files download with `python scripts/index.py get --external <id>`; controlled-access studies are linked only and never downloaded by this tool.

| id | what | access | data type | regions | size | how |
|---|---|---|---|---|---:|---|
| `web-donor-metadata` | SEA-AD cohort donor metadata | open | donor metadata | cohort-wide | 45.19 kB | `get --external web-donor-metadata` |
| `web-mri-volumetrics` | Post-mortem MRI brain volumetrics | open | MRI | cohort-wide | 63.69 kB | `get --external web-mri-volumetrics` |
| `web-antemortem-imaging` | Ante-mortem imaging availability | open | imaging metadata | cohort-wide | 12.76 kB | `get --external web-antemortem-imaging` |
| `web-luminex-mtg` | Luminex Abeta and tau (MTG tissue extractions) | open | biochemistry (Luminex) | MTG | 24.09 kB | `get --external web-luminex-mtg` |
| `web-quant-neuropath` | Quantitative neuropathology summary (all regions) | open | quantitative neuropathology | cohort-wide | 1.57 MB | `get --external web-quant-neuropath` |
| `web-cps` | Continuous pseudoprogression scores (global and local) | open | derived neuropathology score | cohort-wide | 63.54 kB | `get --external web-cps` |
| `web-cognitive-scores` | Harmonized cognitive scores | open | cognitive scores | cohort-wide | 72.47 kB | `get --external web-cognitive-scores` |
| `syn26223298` | SEA-AD raw single-nucleus data (snRNA-seq; snATAC-seq; Multiome) | controlled | raw sequencing | cohort-wide | — | [request access](http://adknowledgeportal.synapse.org/Explore/Studies/DetailsPage?Study=syn26223298) |
| `syn64410371` | SEA-AD Integrative Analysis Center (IAC) single-nucleus data | controlled | reprocessed single-cell genomics | cohort-wide | — | [request access](https://adknowledgeportal.synapse.org/Explore/Studies/DetailsPage/StudyDetails?Study=syn64410371) |

Sizes from a header-only check on 2026-11-22T21:39:04+00:00.
