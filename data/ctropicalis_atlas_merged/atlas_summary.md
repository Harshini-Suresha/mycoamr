# Merged LOH-prone atlas

- Runs: 39 logged, 34 usable at >= 90% genome coverage
- Partition T: 39 runs logged, 34 usable, 5 excluded (SRR10977169, SRR25168894, SRR28415511, SRR32369684, SRR34222715)
- Merged window rows: 49,363
- Recurrent windows (n_runs >= 5): 1,450
- Median LOH rate among recurrent windows: 0.0%
- Windows at >= 90% LOH: 0
- Recurrent windows overlapping panel genes: 14

- Windows withheld as mappability-suspect (< 0.5 het/kb among the runs that retained heterozygosity): 15
## Top recurrent windows

| contig | start | end | runs | LOH | het runs | rate | het/kb | genes |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| NW_003020054.1 | 10000 | 20000 | 34 | 19 | 15 | 56% | 0.9 | - |
| NW_003020059.1 | 920000 | 920995 | 34 | 19 | 15 | 56% | 5.1 | LMO1 |
| NW_003020039.1 | 40000 | 50000 | 34 | 16 | 18 | 47% | 0.3 | CTRG_05793,CTRG_05794,CTRG_05795,XYL2,ATP16,CTA26,CTRG_05799,CTRG_05800,MCD1,CTRG_05802 |
| NW_003020039.1 | 20000 | 30000 | 34 | 15 | 19 | 44% | 0.4 | CTRG_05781,CTRG_05782,CTRG_05783,CTRG_05784,CTRG_05785,CTRG_05786,PRO1,IAH1 |
| NW_003020039.1 | 10000 | 20000 | 34 | 14 | 20 | 41% | 0.5 | CTRG_05776,CTRG_06323,CTRG_05777,CTRG_05778,CTRG_06322,CKA1,LTV1,CTRG_05781 |
| NW_003020039.1 | 270000 | 280000 | 34 | 14 | 20 | 41% | 0.5 | CTRG_05902,CTRG_05903,CTRG_05904,CTRG_05905,CDG1,CTRG_05907 |
| NW_003020050.1 | 0 | 6389 | 26 | 9 | 17 | 35% | 6.7 | CTRG_06249,CTRG_06250 |
| NW_003020039.1 | 140000 | 150000 | 34 | 11 | 23 | 32% | 0.7 | CTRG_05842,PUP1,CTRG_05844,CTRG_05845,CTRG_05846 |
| NW_003020039.1 | 180000 | 190000 | 34 | 11 | 23 | 32% | 0.5 | SPT7,UBC4,UGA3,SIK1,CTRG_05867,CTRG_05868 |
| NW_003020039.1 | 290000 | 300000 | 34 | 11 | 23 | 32% | 0.6 | PHO88,CTRG_05915,SCO1,THI13,CTRG_05918,CTRG_05919,FCY24 |
| NW_003020038.1 | 2470000 | 2474448 | 34 | 10 | 24 | 29% | 5.1 | CTRG_01073,EPL1,BNR1 |
| NW_003020039.1 | 230000 | 240000 | 34 | 10 | 24 | 29% | 0.4 | ALO1,PMT5,MED21,CTRG_05882,CTRG_05883,SSF1 |
| NW_003020039.1 | 300000 | 310000 | 34 | 10 | 24 | 29% | 0.5 | ELF1,PRE8,CTRG_05923 |
| NW_003020038.1 | 2430000 | 2440000 | 34 | 9 | 25 | 26% | 5.1 | ATP17,LSM6,CTRG_01057,CTRG_01058,CTRG_01059,CTRG_01060 |
| NW_003020039.1 | 150000 | 160000 | 34 | 9 | 25 | 26% | 1.0 | CTRG_05847,CTRG_05848,CTRG_05849,CTRG_05850,CTRG_05851,HNM3,CTRG_05853,CTRG_05854 |
| NW_003020039.1 | 210000 | 220000 | 34 | 9 | 25 | 26% | 0.9 | CTRG_05874 |
| NW_003020039.1 | 360000 | 370000 | 34 | 9 | 25 | 26% | 0.9 | CHS2,CTRG_05950,CTRG_05951,CTRG_05952,CTRG_06320,CTRG_05953 |
| NW_003020039.1 | 380000 | 390000 | 34 | 9 | 25 | 26% | 0.6 | CTRG_05960,CTRG_05961,ASR2,CTRG_05963,PEX13,PDK2 |
| NW_003020055.1 | 2160000 | 2170000 | 34 | 9 | 25 | 26% | 8.8 | DNA2,CTRG_03010,CTRG_03011 |
| NW_003020038.1 | 2130000 | 2140000 | 34 | 8 | 26 | 24% | 8.2 | CTRG_00941,CTRG_00942,CTRG_00943 |

## Windows withheld as mappability-suspect

Heterozygosity in these windows is roughly 100x depleted even in the runs that retained any, so its absence elsewhere is not evidence of a tract: a real tract leaves heterozygosity at normal density in non-carriers. They are listed here rather than dropped, and are excluded from every count above.

| contig | start | end | runs | LOH | het runs | rate | het/kb | genes |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| NW_003020039.1 | 410000 | 420000 | 34 | 34 | 0 | 100% | 0.0 | - |
| NW_003020039.1 | 420000 | 430000 | 34 | 34 | 0 | 100% | 0.0 | - |
| NW_003020045.1 | 10000 | 11104 | 33 | 33 | 0 | 100% | 0.0 | - |
| NW_003020054.1 | 50000 | 50304 | 27 | 27 | 0 | 100% | 0.0 | - |
| NW_003020054.1 | 40000 | 50000 | 34 | 23 | 11 | 68% | 0.1 | - |
| NW_003020043.1 | 10000 | 12816 | 34 | 21 | 13 | 62% | 0.2 | CTRG_06240,CTRG_06241 |
| NW_003020039.1 | 30000 | 40000 | 34 | 18 | 16 | 53% | 0.2 | IAH1,RVS167,CTRG_05790,MAL2,CTRG_05792,CTRG_05793 |
| NW_003020043.1 | 0 | 10000 | 34 | 14 | 20 | 41% | 0.1 | CTRG_06235,CTRG_06236,CTRG_06237,CTRG_06238,MTLA1,CTRG_06240 |
| NW_003020039.1 | 370000 | 380000 | 34 | 13 | 21 | 38% | 0.3 | CTRG_05953,MPS1,ARP2,CTRG_05956,CTRG_05957,CTRG_05958,RPN7,CTRG_05960 |
| NW_003020054.1 | 0 | 10000 | 27 | 8 | 19 | 30% | 0.3 | - |
| NW_003020039.1 | 280000 | 290000 | 34 | 9 | 25 | 26% | 0.4 | CTRG_05908,CTRG_05909,CTRG_05910,CBP1,CTRG_05912,CTRG_05913,PHO88 |
| NW_003020039.1 | 50000 | 60000 | 34 | 7 | 27 | 21% | 0.3 | CTRG_05802,SLD5,CTRG_05804,CTRG_05805,PGA1,CTRG_05807,CTRG_05808 |
| NW_003020039.1 | 0 | 10000 | 34 | 5 | 29 | 15% | 0.4 | RPO21,CTRG_05773,CTRG_05774,CTRG_05775,CTRG_05776 |
| NW_003020039.1 | 340000 | 350000 | 34 | 3 | 31 | 9% | 0.4 | CTRG_05937,CTRG_05938,CTRG_05939,CTRG_05940,TUB1,CTRG_05942 |
| NW_003020054.1 | 30000 | 40000 | 34 | 3 | 31 | 9% | 0.3 | - |
