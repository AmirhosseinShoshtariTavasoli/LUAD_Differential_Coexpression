# Packaging and replay test report

Date: 2026-12-07. Scope: recovered archives, not source-to-result reanalysis.

| Check | Result |
|---|---|
| Original review ZIP CRC | 52/52 pass |
| Recorded manifest-member digests | 393/393 available members match |
| Missing manifest entries | 3 in Step84_Final_Review_Package.zip (raw GEO SOFT files) |
| Python source parse | All indexed Python scripts parse |
| Portable repository check | Pass, including selected archived numerical claims |
| Stage original review archives | Pass |
| M06 generator | Pass: 5 main figures, 3 main tables, captions |
| M08 generator | Pass: 60 source payloads, 50 CSV components, 22 archives, 3 supplementary figures |
| Main CSV byte comparison | 3/3 identical to original |
| Supplementary CSV byte comparison | 50/50 identical to original |

The three missing member names are `Raw/GSE32863_gsm_brief.soft`, `Raw/GSE40419_gsm_brief.soft`, and `Raw/GSE40419_self_brief.soft`. Windows path separators were normalized for the audit, with unique basename resolution when necessary. Image bytes were not required to match; image visual review remains separate. R source and the original analysis pipeline were not executed. The replay used the available packaging environment rather than a reconstructed historical lock.
