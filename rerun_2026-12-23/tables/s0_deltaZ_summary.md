## Fold axis — primary bar (paired across random scaffold partitions)

| task | rep | variant | partitions | AUROC binary | AUROC ΔZ | paired diff | sd of diff | ΔZ wins? |
|---|---|---|---|---|---|---|---|---|
| F-RNA-primary | desc | filtered_max | 20 | 0.6503 | 0.5563 | -0.0940 | 0.0312 | **no** |
| F-RNA-primary | desc | mean | 20 | 0.6503 | 0.6321 | -0.0182 | 0.0118 | **no** |
| F-RNA-primary | desc | ranked | 20 | 0.6503 | 0.6254 | -0.0250 | 0.0230 | **no** |
| F-RNA-primary | desc | rawZ | 20 | 0.6503 | 0.5615 | -0.0889 | 0.0266 | **no** |
| F-RNA-primary | ecfp | filtered_max | 20 | 0.6587 | 0.5691 | -0.0896 | 0.0157 | **no** |
| F-RNA-vs-silent | desc | filtered_max | 10 | 0.6918 | 0.5155 | -0.1763 | 0.0118 | **no** |
| F-RNA-vs-silent | ecfp | filtered_max | 10 | 0.6986 | 0.5454 | -0.1532 | 0.0113 | **no** |

## Fold axis — secondary bar (§3 as pre-registered: seed spread)

| task | rep | AUROC binary (seed range) | AUROC ΔZ (seed range) | diff | binary seed spread | ΔZ wins? |
|---|---|---|---|---|---|---|
| F-RNA-primary | desc | 0.6173 (0.5954–0.6355) | 0.5682 (0.5484–0.6043) | -0.0491 | 0.0401 | **no** |
| F-RNA-primary | ecfp | 0.6633 (0.6522–0.6790) | 0.5718 (0.5266–0.5986) | -0.0915 | 0.0268 | **no** |
| F-RNA-vs-silent | desc | 0.6803 (0.6708–0.6907) | 0.5146 (0.5005–0.5309) | -0.1657 | 0.0199 | **no** |
| F-RNA-vs-silent | ecfp | 0.7056 (0.6943–0.7210) | 0.5279 (0.5126–0.5419) | -0.1777 | 0.0267 | **no** |

## Within-fold axis — per pair, averaged over partitions

| stratum | rep | variant | pairs | median AUROC binary | median AUROC ΔZ | median diff | median |diff| spread | ΔZ wins? |
|---|---|---|---|---|---|---|---|---|
| DNA-DNA | desc | filtered_max | 28 | 0.5139 | 0.5509 | +0.0458 | 0.1083 | **no** |
| DNA-RNA | desc | filtered_max | 48 | 0.5711 | 0.6228 | +0.0476 | 0.0898 | **no** |
| RNA-RNA | desc | filtered_max | 15 | 0.5609 | 0.5811 | +0.0202 | 0.0576 | **no** |
| RNA-RNA | desc | rawZ | 15 | 0.5601 | 0.5765 | +0.0231 | 0.0622 | **no** |
| RNA-RNA | ecfp | filtered_max | 15 | 0.5650 | 0.5891 | +0.0367 | 0.0595 | **no** |

### Primary stratum (Amendment 1: RNA–RNA), desc, filtered max — every pair

| pair | n XOR | n wide | AUROC binary | AUROC ΔZ | diff |
|---|---|---|---|---|---|
| AKTIP|Zika3PrimeUTR | 228 | 12234 | 0.4533 | 0.5552 | +0.1019 |
| NRAS|TERRA | 89 | 11695 | 0.5845 | 0.6635 | +0.0790 |
| TERRA|Zika3PrimeUTR | 199 | 11951 | 0.4997 | 0.5610 | +0.0613 |
| EWSR1|TERRA | 249 | 12672 | 0.5790 | 0.6392 | +0.0602 |
| EWSR1|Zika_NS5 | 278 | 13015 | 0.5407 | 0.6003 | +0.0596 |
| NRAS|Zika_NS5 | 172 | 11968 | 0.5245 | 0.5833 | +0.0587 |
| NRAS|Zika3PrimeUTR | 200 | 11655 | 0.5291 | 0.5800 | +0.0508 |
| Zika3PrimeUTR|Zika_NS5 | 187 | 12397 | 0.5609 | 0.5811 | +0.0202 |
| AKTIP|EWSR1 | 284 | 12983 | 0.5768 | 0.5901 | +0.0133 |
| EWSR1|NRAS | 237 | 12408 | 0.5522 | 0.5600 | +0.0078 |
| TERRA|Zika_NS5 | 174 | 12260 | 0.5503 | 0.5425 | -0.0078 |
| EWSR1|Zika3PrimeUTR | 281 | 12635 | 0.5802 | 0.5567 | -0.0235 |
| AKTIP|TERRA | 184 | 12236 | 0.6079 | 0.5829 | -0.0249 |
| AKTIP|Zika_NS5 | 225 | 12643 | 0.6751 | 0.6241 | -0.0511 |
| AKTIP|NRAS | 194 | 11999 | 0.6167 | 0.5613 | -0.0555 |

### Amendment 2 — the named genes

| pair | stratum | n XOR | n wide | AUROC binary | AUROC ΔZ | diff |
|---|---|---|---|---|---|---|
| KRAS|MTOR | DNA-DNA | 71 | 10735 | 0.3787 | 0.5707 | +0.1920 |
| MYC_Pu22|Zika3PrimeUTR | DNA-RNA | 177 | 11184 | 0.4578 | 0.6276 | +0.1698 |
| CKIT|MYC_Pu22 | DNA-DNA | 99 | 10608 | 0.3913 | 0.5492 | +0.1579 |
| MYC_Pu22|EWSR1 | DNA-RNA | 235 | 11846 | 0.5642 | 0.6979 | +0.1337 |
| MYC_Pu22|NRAS | DNA-RNA | 97 | 10974 | 0.5005 | 0.6306 | +0.1301 |
| MTOR|MYC_Pu22 | DNA-DNA | 66 | 10664 | 0.4602 | 0.5831 | +0.1229 |
| KRAS|TERRA | DNA-RNA | 109 | 11199 | 0.5702 | 0.6869 | +0.1167 |
| MYC_Pu22|VEGF | DNA-DNA | 99 | 11006 | 0.4703 | 0.5751 | +0.1048 |
| KRAS|NRAS | DNA-RNA | 100 | 10928 | 0.6137 | 0.7154 | +0.1017 |
| MYC_Pu22|AKTIP | DNA-RNA | 174 | 11494 | 0.5679 | 0.6581 | +0.0902 |
| BCL2|MYC_Pu22 | DNA-DNA | 97 | 10563 | 0.5319 | 0.6157 | +0.0838 |
| KRAS|EWSR1 | DNA-RNA | 230 | 11870 | 0.5516 | 0.6287 | +0.0772 |
| KRAS|RB1 | DNA-DNA | 101 | 10433 | 0.4074 | 0.4824 | +0.0749 |
| KRAS|MYC_Pu22 | DNA-DNA | 86 | 10529 | 0.4416 | 0.5157 | +0.0741 |
| MYC_Pu22|Zika_NS5 | DNA-RNA | 144 | 11460 | 0.4743 | 0.5385 | +0.0642 |
| KRAS|Zika_NS5 | DNA-RNA | 167 | 11495 | 0.5023 | 0.5601 | +0.0578 |
| MYC_Pu22|RB1 | DNA-DNA | 89 | 10463 | 0.5247 | 0.5811 | +0.0564 |
| KRAS|MYB | DNA-DNA | 80 | 10562 | 0.5162 | 0.5531 | +0.0369 |
| KRAS|Zika3PrimeUTR | DNA-RNA | 176 | 11205 | 0.5714 | 0.6055 | +0.0341 |
| MYC_Pu22|TERRA | DNA-RNA | 101 | 11201 | 0.5707 | 0.5938 | +0.0231 |
| KRAS|AKTIP | DNA-RNA | 174 | 11429 | 0.6049 | 0.6210 | +0.0161 |
| KRAS|VEGF | DNA-DNA | 80 | 10977 | 0.5278 | 0.5423 | +0.0145 |
| CKIT|KRAS | DNA-DNA | 116 | 10583 | 0.5425 | 0.5551 | +0.0125 |
| MYB|MYC_Pu22 | DNA-DNA | 76 | 10498 | 0.5213 | 0.4356 | -0.0857 |
| BCL2|KRAS | DNA-DNA | 114 | 10479 | 0.6244 | 0.5287 | -0.0957 |
