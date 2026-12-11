# reviews: independent review reports

| Folder | Source branch and commit | Subject | State |
|---|---|---|---|
| `review/` | `cloud-review` @ `69820890fc86d5b54afcf74913d062f69eb4bdc2` | adversarial review of chi(R^10) <= 28812 | finished. `REVIEW.md`: verdict HOLDS (mathematics and computation); own code incl. an independent lrs enumeration (`indep/INDEP.md`) and an adjacency closure without PPL (`lead/`). Its issue 1 (previous record may be 31213, not 45619) was later resolved: the 31213 source exists (Zenodo 10.5281/zenodo.24524903). |
| `review2/` | `cloud-review2` (final) | adversarial review of chi(R^10) <= 21609 | finished. `REVIEW.md`: verdict HOLDS; three independent enumerations give the same 12,210,822 vertices. |
| `review3/` | `cloud-review3` | adversarial review of chi(R^11) <= 115248 | finished. Verdict HOLDS (own BFS + mplrs, identical 11,416,296-vertex sets). |
| `review4/` | `cloud-review4` @ `c08c5f68620a105b3d946bc05f5494955f156712` | adversarial review of chi(R^14) <= 3720087 | finished. `REVIEW.md`: verdict HOLDS; no producer or verifier code reused; 4 issues, documentation only. |

`review2/codecheck/sep_check.py` is used by `../verify_all.sh` (needs python-flint). All folders are copied unchanged, without `__pycache__/`. Some scripts inside contain paths from the machine that ran them (`/home/user/idea-loop/...`); they are logs of what was run, not instructions for this repository.
