# Decoy-receptor benchmark — win rate

Pre-registered in `prereg_decoy_benchmark.md` §5 + Amendments 2 and 3.
The reported quantity is the win rate with its Wilson interval. No individual gap is a result.

## Win rate by stratum

| stratum | comparisons | decoy wins | win rate | 95% Wilson | excludes 0.5 | median gap (real − decoy) | gaps beyond both CI widths |
|---|---|---|---|---|---|---|---|
| PRIMARY: 3 pre-registered targets | 25 | 14 | 0.560 | 0.371 – 0.733 | **no** | -0.0095 | 0 |
| SECONDARY: extension targets | 20 | 7 | 0.350 | 0.181 – 0.567 | **no** | +0.0251 | 0 |
| pooled, all comparisons | 45 | 21 | 0.467 | 0.329 – 0.609 | **no** | +0.0021 | 0 |
| MODE-MATCHED, all targets | 11 | 5 | 0.455 | 0.213 – 0.720 | **no** | +0.0008 | 0 |
| mode-matched, primary targets | 7 | 4 | 0.571 | 0.251 – 0.842 | **no** | -0.0167 | 0 |
| construct-exact only | 40 | 21 | 0.525 | 0.375 – 0.671 | **no** | -0.0029 | 0 |
| per decoy: 1CSL | 9 | 4 | 0.444 | 0.189 – 0.733 | **no** | +0.0175 | 0 |
| per decoy: 2GDI | 9 | 5 | 0.556 | 0.267 – 0.811 | **no** | -0.0054 | 0 |
| per decoy: 2QWY | 9 | 3 | 0.333 | 0.121 – 0.646 | **no** | +0.0315 | 0 |
| per decoy: 3Q50 | 9 | 4 | 0.444 | 0.189 – 0.733 | **no** | +0.0008 | 0 |
| per decoy: 4PLX | 9 | 5 | 0.556 | 0.267 – 0.811 | **no** | -0.0004 | 0 |
| per target: BCL2 | 5 | 3 | 0.600 | 0.231 – 0.882 | **no** | -0.0072 | 0 |
| per target: CKIT | 10 | 8 | 0.800 | 0.490 – 0.943 | **no** | -0.0395 | 0 |
| per target: KRAS | 10 | 2 | 0.200 | 0.057 – 0.510 | **no** | +0.0379 | 0 |
| per target: MYC_Pu22 | 5 | 0 | 0.000 | 0.000 – 0.434 | **yes** | +0.0347 | 0 |
| per target: NRAS | 5 | 0 | 0.000 | 0.000 – 0.434 | **yes** | +0.0475 | 0 |
| per target: TERRA | 5 | 4 | 0.800 | 0.376 – 0.964 | **no** | -0.0449 | 0 |
| per target: VEGF | 5 | 4 | 0.800 | 0.376 – 0.964 | **no** | -0.0069 | 0 |

## Every comparison

| target | real receptor | mode | decoy | mode | n | AUROC real | AUROC decoy | gap | decoy wins |
|---|---|---|---|---|---|---|---|---|---|
| BCL2 | 6ZX6 | blind | 1CSL | blind | 229 | 0.4351 | 0.3901 | +0.0450 | no |
| BCL2 | 6ZX6 | blind | 2GDI | reference | 229 | 0.4351 | 0.4695 | -0.0344 | yes |
| BCL2 | 6ZX6 | blind | 2QWY | reference | 229 | 0.4351 | 0.4214 | +0.0138 | no |
| BCL2 | 6ZX6 | blind | 3Q50 | reference | 229 | 0.4351 | 0.5186 | -0.0835 | yes |
| BCL2 | 6ZX6 | blind | 4PLX | reference | 229 | 0.4351 | 0.4423 | -0.0072 | yes |
| CKIT | 2O3M | blind | 1CSL | blind | 218 | 0.4501 | 0.5342 | -0.0841 | yes |
| CKIT | 2O3M | blind | 2GDI | reference | 218 | 0.4501 | 0.4975 | -0.0475 | yes |
| CKIT | 2O3M | blind | 2QWY | reference | 218 | 0.4501 | 0.5212 | -0.0711 | yes |
| CKIT | 2O3M | blind | 3Q50 | reference | 218 | 0.4501 | 0.4640 | -0.0139 | yes |
| CKIT | 2O3M | blind | 4PLX | reference | 218 | 0.4501 | 0.4596 | -0.0095 | yes |
| CKIT | 4WO2 | blind | 1CSL | blind | 218 | 0.4661 | 0.5342 | -0.0681 | yes |
| CKIT | 4WO2 | blind | 2GDI | reference | 218 | 0.4661 | 0.4975 | -0.0315 | yes |
| CKIT | 4WO2 | blind | 2QWY | reference | 218 | 0.4661 | 0.5212 | -0.0551 | yes |
| CKIT | 4WO2 | blind | 3Q50 | reference | 218 | 0.4661 | 0.4640 | +0.0021 | no |
| CKIT | 4WO2 | blind | 4PLX | reference | 218 | 0.4661 | 0.4596 | +0.0065 | no |
| KRAS | 6T2G | blind | 1CSL | blind | 236 | 0.6125 | 0.5177 | +0.0948 | no |
| KRAS | 6T2G | blind | 2GDI | reference | 236 | 0.6125 | 0.5298 | +0.0827 | no |
| KRAS | 6T2G | blind | 2QWY | reference | 236 | 0.6125 | 0.5519 | +0.0605 | no |
| KRAS | 6T2G | blind | 3Q50 | reference | 236 | 0.6125 | 0.5344 | +0.0781 | no |
| KRAS | 6T2G | blind | 4PLX | reference | 236 | 0.6125 | 0.5542 | +0.0583 | no |
| KRAS | 7X8M | reference | 1CSL | blind | 236 | 0.5352 | 0.5177 | +0.0175 | no |
| KRAS | 7X8M | reference | 2GDI | reference | 236 | 0.5352 | 0.5298 | +0.0054 | no |
| KRAS | 7X8M | reference | 2QWY | reference | 236 | 0.5352 | 0.5519 | -0.0167 | yes |
| KRAS | 7X8M | reference | 3Q50 | reference | 236 | 0.5352 | 0.5344 | +0.0008 | no |
| KRAS | 7X8M | reference | 4PLX | reference | 236 | 0.5352 | 0.5542 | -0.0190 | yes |
| MYC_Pu22 | 6YY4 | blind | 1CSL | blind | 209 | 0.5591 | 0.5102 | +0.0489 | no |
| MYC_Pu22 | 6YY4 | blind | 2GDI | reference | 188 | 0.5658 | 0.5311 | +0.0347 | no |
| MYC_Pu22 | 6YY4 | blind | 2QWY | reference | 209 | 0.5591 | 0.4934 | +0.0656 | no |
| MYC_Pu22 | 6YY4 | blind | 3Q50 | reference | 209 | 0.5591 | 0.5441 | +0.0150 | no |
| MYC_Pu22 | 6YY4 | blind | 4PLX | reference | 208 | 0.5577 | 0.5246 | +0.0331 | no |
| NRAS | 7SXP | blind | 1CSL | blind | 242 | 0.5259 | 0.4851 | +0.0407 | no |
| NRAS | 7SXP | blind | 2GDI | reference | 242 | 0.5259 | 0.4481 | +0.0778 | no |
| NRAS | 7SXP | blind | 2QWY | reference | 242 | 0.5259 | 0.4169 | +0.1090 | no |
| NRAS | 7SXP | blind | 3Q50 | reference | 242 | 0.5259 | 0.5083 | +0.0176 | no |
| NRAS | 7SXP | blind | 4PLX | reference | 242 | 0.5259 | 0.4783 | +0.0475 | no |
| TERRA | 3IBK | tetrad-face | 1CSL | blind | 248 | 0.4595 | 0.5044 | -0.0449 | yes |
| TERRA | 3IBK | tetrad-face | 2GDI | reference | 234 | 0.4425 | 0.5047 | -0.0622 | yes |
| TERRA | 3IBK | tetrad-face | 2QWY | reference | 248 | 0.4595 | 0.4280 | +0.0315 | no |
| TERRA | 3IBK | tetrad-face | 3Q50 | reference | 248 | 0.4595 | 0.5337 | -0.0741 | yes |
| TERRA | 3IBK | tetrad-face | 4PLX | reference | 248 | 0.4595 | 0.4599 | -0.0004 | yes |
| VEGF | 2M27 | blind | 1CSL | blind | 247 | 0.5354 | 0.5754 | -0.0400 | yes |
| VEGF | 2M27 | blind | 2GDI | reference | 247 | 0.5354 | 0.5408 | -0.0054 | yes |
| VEGF | 2M27 | blind | 2QWY | reference | 247 | 0.5354 | 0.5029 | +0.0325 | no |
| VEGF | 2M27 | blind | 3Q50 | reference | 247 | 0.5354 | 0.5423 | -0.0069 | yes |
| VEGF | 2M27 | blind | 4PLX | reference | 247 | 0.5354 | 0.5495 | -0.0141 | yes |
