## GFN2-xTB electronic bet — results against prereg_s2_xtb.md

### F-RNA-vs-silent  (n = 18936, positives = 601)

| block | features | mean AUROC | min | max |
|---|---|---|---|---|
| geom3d | 12 | 0.5319 | 0.5245 | 0.5474 |
| electronic | 14 | 0.5920 | 0.5735 | 0.6076 |
| electronic_intensive | 8 | 0.5770 | 0.5617 | 0.5926 |
| desc+intensive | 224 | 0.6903 | 0.6665 | 0.7041 |
| desc+intensive+elec | 238 | 0.6882 | 0.6667 | 0.7016 |
| desc+intensive+elec_int | 232 | 0.6889 | 0.6727 | 0.7055 |

| test | paired diff | sd | partitions | verdict |
|---|---|---|---|---|
| **Bar 1** electronic > geom3d | +0.0602 | 0.0133 | 10 | **PASS** |
| **Bar 2** the bet: +elec over base | -0.0021 | 0.0065 | 10 | **FAIL** |
| size control: +intensive elec only | -0.0014 | 0.0051 | 10 | **FAIL** |

### F-RNA-primary  (n = 434, positives = 142)

| block | features | mean AUROC | min | max |
|---|---|---|---|---|
| geom3d | 12 | 0.5518 | 0.5199 | 0.5829 |
| electronic | 14 | 0.5995 | 0.5782 | 0.6326 |
| electronic_intensive | 8 | 0.5940 | 0.5680 | 0.6104 |
| desc+intensive | 224 | 0.6488 | 0.6169 | 0.6678 |
| desc+intensive+elec | 238 | 0.6408 | 0.6164 | 0.6583 |
| desc+intensive+elec_int | 232 | 0.6397 | 0.6181 | 0.6633 |

| test | paired diff | sd | partitions | verdict |
|---|---|---|---|---|
| **Bar 1** electronic > geom3d | +0.0477 | 0.0309 | 10 | **PASS** |
| **Bar 2** the bet: +elec over base | -0.0079 | 0.0130 | 10 | **FAIL** |
| size control: +intensive elec only | -0.0091 | 0.0097 | 10 | **FAIL** |

