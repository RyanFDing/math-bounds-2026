# reviews: independent review reports

| Folder | Source branch and commit | Subject | State |
|---|---|---|---|
| `review/` | `cloud-review` @ `69820890fc86d5b54afcf74913d062f69eb4bdc2` | adversarial review of chi(R^10) <= 28812 | finished. `REVIEW.md`: verdict HOLDS (mathematics and computation); own code incl. an independent lrs enumeration (`indep/INDEP.md`) and an adjacency closure without PPL (`lead/`). Its issue 1 (previous record may be 31213, not 45619) was later resolved: the 31213 source exists (Zenodo 10.5281/zenodo.24524903). |
| `review2/` | `cloud-review2` @ `22d881ac95b644171cf68c3e45f04ff1b9563cf7` | adversarial review of chi(R^10) <= 21609 | **unfinished.** `REPORT.md` is a mid-run status ("Verdict so far: none yet"). `codecheck/CODECHECK.md` has a verdict for the code (no defect found) and for the separation part (PASS) but still contains the text `FULL_RUN_PLACEHOLDER`. `delaunay/summary_L10.json` records an independent Delaunay-tiling enumeration with the same 12,210,822 vertices, the same maximum R^2 = 157285879/91411200 and an exact volume identity. `SPEC_fixed.md` is a corrected wording of the specification. |

`review2/codecheck/sep_check.py` is used by `../verify_all.sh` (needs python-flint). Both folders are copied unchanged, without `__pycache__/`. Some scripts inside contain paths from the machine that ran them (`/home/user/idea-loop/...`); they are logs of what was run, not instructions for this repository.
