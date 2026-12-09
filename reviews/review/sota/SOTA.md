# SOTA check for the claim chi(R^10) <= 28812 (prestige-geo, branch cloud-review)

Independent checker, 2026-12-08 (UTC 00:13-00:25). Read-only use of GitHub. Nothing committed or pushed by this checker.
I wrote only files under `review/sota/` (this file and `.gitignore`). The clone is in `review/sota/_repo/`, which is git-ignored.

## Claim under review

From `prestige-geo/records/chrom/README.md` and `prestige-geo/chrom/lattice_28812.json` "notes":

- (C1) chi(R^10) <= 28812, improving "the previous proven upper bound 45619 (Ivanov-Glushkova, arXiv 2609.20436)".
- (C2) The repository github.com/ivaleo/Chromatic (last commit 2026-09-16) "lists 28812 only as a numeric candidate ([Ч], "strip certificate" in floating point)".
- (C3) The construction is theirs: E8 with min norm 3 over Z[w], A2 layer with a = 19/20, G10 = (3+w)E8 + Z[w](4+2w)(c,a), index 28812 = 7^4 * 12. The offset c is "rationalised to multiples of 1/24 in the E8 basis".
- (C4) The lower bound is 729 (Davies 2026). The gain is 45619 -> 28812 = -16807 (-36.8%), which is 37.4% of the gap to 729.

## Verdicts (short)

| Item | Verdict |
|---|---|
| 45619 is the best *proven* bound **in Ivanov-Glushkova's repo and arXiv:2609.20436** | **Confirmed** |
| 45619 is the previous proven SOTA **overall** (as of 2026-12-08) | **Not established; possibly contradicted.** A third-party paper (commit 2026-11-29) cites "Decomposition.ai, November 2026" for a "rational-verified" **chi(R^10) <= 31,213 = 13*7^4**. I could not check that source (decomposition.ai is blocked, and web search finds nothing). If it holds, the previous SOTA is 31213, not 45619. 28812 would still be lower, but the gain becomes -2401 (-7.7%), not -16807. |
| The repo does not already prove 28812 (novelty) | **Confirmed** for HEAD 68ea930. 28812 is [Ч] (numeric) everywhere authoritative. It is explicitly "not claimed" in the arXiv English text. Caveats are below. |
| 28812 is "[Ч], strip certificate in floating point" | **Confirmed** (legend quoted below) |
| The construction matches the repo's 28812 candidate | **Confirmed, with one difference.** The offset is the repo's float offset rounded to the nearest 1/24 per E8-basis coordinate. That is a different lattice, about 0.061 away in the offset. The repo's float numbers (diam 2.5359520, d = 1.0433) do not transfer to it. The claim's own exact proof has to carry it, and it claims to. |
| Lower bound 729 (Davies 2026) | **Confirmed from secondary sources only**: two independent GitHub sources quote Davies, arXiv:2610.12301, Table 1. Not read first-hand because arXiv is blocked. |
| The repo also lists a lower candidate for n = 10 | **Yes: 21609** (= 3^2*7^4). It is a "candidate without trusted certificate". Its float strip certificate passes with a margin of only 4.8e-4. No exact proof is in the repo. |

## 1. github.com/ivaleo/Chromatic

- Clone: `git clone https://github.com/ivaleo/Chromatic review/sota/_repo`
- HEAD: `68ea930fdb5ecf7c560ed60c70ceda97d599df54`, 2026-09-16 19:47:03 +0300 (ivaleo), 117 commits. This matches "last commit 2026-09-16".

### Status legend

- `README.md:64-65`: "Шкала статусов: **[Т]** — теорема, **[С]** — точный рациональный сертификат, **[Ч]** — численный результат (сертификат в плавающей точке), **[Э]** — отрицательный экран на фиксированной форме."
- `RESULTS.md:5-9`: "Статусы: [Т] теорема, [С] точный рациональный сертификат, [Ч] численный сертификат (плавающая точка). Полужирным — лучшая **доказанная** оценка ... строки [Ч] дают более сильные значения, но доказательствами не являются."
- `README.md:69-71`: "(в заголовок вынесены только доказанные — статус **[Т]** или **[С]**; результаты статуса **[Ч]** сильнее, но доказательствами не являются)"

### Dimension 10

- `README.md:3`: "**Доказано:** χ(ℝ⁴) ≤ 43, χ(ℝ⁵) ≤ 132, χ(ℝ⁷) ≤ 1029, χ(ℝ⁹) ≤ 7203, χ(ℝ¹⁰) ≤ 45619"
- `README.md:5-6`: "**Численно** (кусочный сертификат диаметра в плавающей точке, статус [Ч]): χ(ℝ¹⁰) ≤ 28812."
- `README.md:102-107`: "**χ(ℝ¹⁰) ≤ 45619** (было 3¹⁰ = 59049) — произведение E₈/2401 ⊕ aA₂/19, ширина √(217/214) **[Т]** ... Слоевое ламинирование (A₂-слой над E₈/2401) с полосным сертификатом двумерного слоя опускает до **28812** при ширине 1.0433 — **[Ч]**. Кандидат 21609 проходит сертификат с запасом лишь 5·10⁻⁴ и ждёт рационализации."
- `README.md:299-300` (table): "| 10 | **45619** | E₈/2401 ⊕ aA₂/19 (произведение) | √(217/214) [Т] | **1.0070** |" and "| 10 | 28812 | E₈/2401 + A₂-слой, a=0.95 | серт. полосы [Ч] | 1.0433 |"
- `RESULTS.md:27-28`: "| 10 | **45619** | 1.0070 | **[Т]** | произведение E₈/2401 ⊕ aA₂/19 | §9 |" and "| 10 | 28812 | 1.0433 | **[Ч]** | A₂-слой над E₈/2401, полосный сертификат | §9 |"
- `RESULTS.md:35-37`: "Кандидаты без доверенного сертификата: 21609 в ℝ¹⁰ (полосный сертификат проходит с запасом 5·10⁻⁴ — нужна рационализация), 38416 в ℝ¹⁰ (измерено 1.0616, сертификат не запускался)."
- `RESULTS.md:104-105` (campaign of 2026-09-07): "Открытым в ℝ¹⁰ остаётся 28812: прямое перечисление там упирается уже в десятимерную ячейку, а кусочный путь не короче прямого." The same text is in `journal/WORK-2026-09-07-dim9-7203.md:89-91`.
- `RESULTS.md:992-994` (strip certificate table): 28812, N=12, a=0.95, cert. diam 2.535952016, d 1.043297, "проходит — новая оценка". Also: 21609, N=9, a=1.15, d 1.000477, "формально проходит; запас 4.8·10⁻⁴ — держим кандидатом до рационализации".
- `RESULTS.md:997-998`: "Итог: **χ(ℝ¹⁰,[1,1.043297]) ≤ 28812** — статус [Ч] повышенной пробы (как у 7203); лучше 3¹⁰ в 2.05 раза и лучше строгой ступени 45619 на 37 %."
- `paper/arxiv-en/bounds-en.tex:160-164`: "... numerical candidates such as an index-$28812$ coloring of $\R^{10}$, which we do \emph{not} claim as a bound because its diameter certificate is numerical)."
- `paper/arxiv-en/bounds-en.tex:675-676`: "The previous bounds were $3^{10}$, $3^{25}$, $3^{26}$ and $17253$ \cite{ABPR}; $45619$ is the first bound in $\R^{10}$ below the classical $3^n$ tower."
- `audit-data/tests/test_docs_consistency.py:97-98` enforces the split: `proven = ("43", "132", "1029", "7203", "45619")`, `numeric = ("28812",)`.

### Rigour and history caveats (internal inconsistencies, none of them an exact proof)

- `audit-data/pseudolattice_20260807/REPORT_msv.md:109-110` (2026-08-08 side session) calls the base "свежесертифицированная χ(ℝ¹⁰,[1,1.0432]) ≤ 28812 ... diam₁₀ = 2.5359520 [С], D_min = √7 [С]". Line 149 lists "**21609 [С-серт.]** (пар. сессия)". This session's own scale (`REPORT_msv.md:4-5`) is "idea / candidate / measured / independently verified / rigorous / negative". Its `README.md:35-36` says "итоговое d консервативно ... с точностью до float-округления. Рационализация уровня [С] — отдельный шаг, не здесь." So "[С]" there does not mean an exact rational certificate. The later top-level files override it.
- Git history: commit 7ab3366 (2026-08-08) put "χ(ℝ¹⁰) ≤ 28812" in the README headline, and 407915e (2026-08-09) did the same for the paper. Commit d59edd7 (2026-08-20, "правки по замечаниям к версии 6") demoted it: "Заголовок подавал 1029/7203/28812 как доказанные оценки, тогда как шкала статусов объявляет [Ч] не имеющим доказательной силы". The repo once *headlined* 28812 but has never had an exact certificate for it. At HEAD it is [Ч].
- The rigour of 28812 in the repo is a float "strip certificate" (`core/layer_certificate.py`, `campaigns/dim10_certify.py`, `results/dim10_certificate.json`). That file has no offset and no rational data. Its 28812 entry is `diam_certified 2.5359520164327183`, `d_certified 1.0432970710488148`, `sound: true`, all in floats.
- The repository claims nothing below 45619 for n = 10 as [Т] or [С]. **No novelty kill** from the repo.

### Context values

- n = 9: **7203 [С]**, d = 1.0166127, exact rational certificate (`README.md:3`, `RESULTS.md:25`, `README.md:296`). Also 9604 [Т] (`RESULTS.md:26`). The value before the repo was 17253 (ABPR).
- n = 11: `RESULTS.md:29` "| 11 | 3¹¹ | 1.1166 | [Ч] | башня ламинаций E₈ | §8 |". The count 3^11 = 177147 is the classical/ABPR bound; only the width is [Ч]. The side session has candidates χ(ℝ¹¹) ≤ 115248 and χ(ℝ¹¹,[1,1.0106]) ≤ 144060, "candidate, верифицировано дважды" (`audit-data/pseudolattice_20260807/REPORT_msv.md:107, 130-131, 150`), built on the float 28812 base. They are not proved.

## 2. Construction match (claim vs repo candidate)

Script: `/tmp/claude-0/.../scratchpad/sota/cmp_offset.py` (run with `python3 -I`). It reads the claim JSON and `review/sota/_repo/audit-data/results/dim10_layer_4+2w.json`.

- **E8 basis.** The claim's rows 1-8 equal the repo's `e8_theta_basis()` (`campaigns/planar_theorem_check.py:71-88`: theta-construction over the tetracode, λ₁² = 3, kissing 240). I rebuilt it independently; max difference 2.2e-16. Matches "E8 with min norm 3 over Z[w]".
- **Layer.** Repo `core/layer_lamination.py:161-182` `eisenstein_layer`: layer = scale·A2 with rows (a,0) and ω(a,0); the second offset row is ω·c; Γ_L = α·L; kernel = (3+ω)E8 (`dim11_laminate.py:48-57`, `alpha = 4+2ω`, scale 0.95, assert index == 28812). The claim's row 10 equals ω·row 9 (8e-17). a = 19/20 = 0.95. G10 = (3+w)E8 + Z[w](4+2w)(c,a). Index 7^4·N(4+2ω) = 2401·12 = 28812. **Matches.**
- **Offset.** The repo gives it **numerically only**, in Cartesian coordinates, at `results/dim10_layer_4+2w.json:14-22` and again at `pseudolattice_20260807/dim11_laminate.py:43-45`: `[-0.15840831741164696, -0.17707367568765117, -0.02263669741537317, -0.035680156524421275, -0.35901916392206346, -0.3984506290492419, -0.2621978895861822, 0.08071755247199483]`.
  - In E8-basis coordinates this is t_repo = [-0.80466, -0.36689, -0.21560, 0.09320, -0.07306, -0.30854, -0.17069, -0.57385]. Times 24: [-19.312, -8.805, -5.174, 2.237, -1.753, -7.405, -4.096, -13.772].
  - The claim's t = [-19, -9, -5, 2, -2, -7, -4, -14]/24 is **exactly the nearest-1/24 rounding** of every coordinate.
  - The Cartesian shift is |c_claim - c_repo| = 0.0613; the largest coordinate change is 0.043. λ₁(E8) = √3 ≈ 1.732.
- **Does the rounding matter?** It does not change the index or the group structure. It does give a *different* lattice L10. The repo's float numbers belong to the float offset and do not transfer to the rounded lattice. The claim's own values are consistent with this. The claim gives diam² ≤ U = 34294333/5198400 ≈ 6.5971, so diam ≤ 2.5685, while the repo's float diam is 2.5360. Implied width √(7/U) ≈ 1.030, against the repo's 1.0433. The claim's `numeric` block reports min D = √7 for the rounded lattice.
  - Conclusion: the attribution "construction is theirs, offset rationalised" is accurate. The exact proof stands or falls on the claim's own certificates (not reviewed here). It is only a proof for ℓ = 1, i.e. chi(R^10), with an implied interval of about [1, 1.03]. The repo's [Ч] result is for [1, 1.0433].

## 3. Other bounds and the lower bound

### In the repo's bibliography

`paper/arxiv-en/bounds-en.tex:786-850` cites ABPR (arXiv:2112.13438), Coulson, Radoičić–Tóth, Exoo–Ismailescu–Lim, Ivanov 2006/2011, Raigorodskii surveys, Bogolubsky–Raigorodskii, and others. It contains no other n = 10 upper bound (the previous one was 3^10, from ABPR) and no n = 10 lower bound. Davies is not cited; his paper is from October 2026, after HEAD. `journal/REVIEW-2026-08-07.md:27-29` points to Cherkashin–Kulikov–Raigorodskii (arXiv:1512.03472) for lower bounds with n ≤ 12. `journal/AUDIT-2026-08-05.md:717` cites Parts arXiv:2603.14581 (χ(ℝ⁸) ≥ 25).

### arXiv:2609.20436 identity

The arXiv ID is *not* in the repo. `paper/arxiv-metadata.md` says the ID is to be added after the announcement. It is confirmed by an arXiv RSS snapshot on GitHub: `ehijano/rss_fetch` `rss_data/math.CO/2026-09-17_math.CO.xml` and `..._2026-09-18_...`. The item reads: "New upper bounds for the chromatic numbers of Euclidean spaces ... arXiv:2609.20436v1 ... We prove the new upper bounds ... $\chi(\R^{10})\le45619$, improving the previously known ... $3^{10}$ ...". Creators: Leonid Ivanov, Nadezhda Glushkova. pubDate 18 Sep 2026. The abstract does not mention 28812. `daniel-munro/leaps-in-bounds` `literature/sources.yml:5962-5966` gives the date 2026-09-17.

### Other n = 10 upper bounds found (GitHub)

- **`joacibb/hadwiger-nelson-leech-R26-R30`** (commit 4531b089a2ea5680294a70a1371d75b1a9058dbd, 2026-11-29), `paper.tex:73`: "Subsequent computer-assisted constructions using deformed lattices and sheared fibrations of $E_8$ and $A_{11}^4$~\cite{DecompositionAI2026} improved the bounds in dimensions $5$ and $10$--$14$ (reaching $\chi(\R^5) \le 124$, $\chi(\R^{10}) \le 31{,}213 = 13\cdot 7^4$, $\chi(\R^{11}) \le 137{,}781$, $\chi(\R^{12}) \le 400{,}221$, ...)". The bibitem at `paper.tex:476-478`: "Decomposition.ai, *Explicit rational-verified upper bounds on chromatic numbers of Euclidean spaces ($\chi(\R^5) \le 124$, $\chi(\R^{10}) \le 31{,}213$, ...)*, https://decomposition.ai, November 2026."
  - **This is below 45619**, and it is described as rational-verified. It is not below 28812.
  - **Unverified.** decomposition.ai is blocked here (proxy 403). One web search found nothing. It is not in the leaps-in-bounds table, which was last reviewed 2026-11-23.
  - The same source also claims χ(ℝ¹¹) ≤ 137781 and χ(ℝ¹²) ≤ 400221, both below 3^11 and 3^12. This bears on the prestige-geo T2 target as well.
- **`daniel-munro/leaps-in-bounds`** (commit 36feb7f022de2fa1b7863ba2b6596d9a7a1bca02, 2026-12-07), `literature/bounds/chromatic-number-space.csv:59-67`. For n = 10: upper bounds 59049 (ABPR 2021) and **45619 (ivanov-glushkova-2026)**; lower bounds ..., 33 (parts-2026-07 via davies-2026), **729 (davies-2026)**. `coverage.yml:360-363` says "status: complete, reviewed: 2026-11-23". No entry for 31213 or 28812.
- `andriyprm/ubcnessd` (ABPR scripts, 6909a326, 2023-12-19), `Amberlogy/compact-places-quadratic-spaces` (0b963ad8, 2026-12-01), `kooshi/hadwiger-nelson` (82a56928, 2026-11-29) and `hass-nation/hadwiger-nelson-progress` (23efba2b, 2026-12-06): grep found no n = 10 upper bound.
- No GitHub source lists a bound **≤ 28812** for n = 10 as proved.

### Lower bound 729 (Davies 2026)

- `kooshi/hadwiger-nelson` `plans/FS131-ER1-davies-reading.md:4` gives the paper: J. Davies, *Measurable obstructions for unmeasurable colourings*, arXiv:2610.12301v1, 8 October 2026. At line 245-247 it quotes Theorem 9.1: "For 5 ⩽ d ⩽ 24, ... lower bounds for χ^(m)(ℝ^d) are those in the new columns of Table 1. The same bounds hold for ... χ(ℝ^d)". It continues: "Table 1 (p. 4) gives, among others, `χ(ℝ⁴) ... ⩾ 11`, `χ(ℝ⁵) ⩾ 24`, `χ(ℝ¹⁰) ⩾ 729` ...".
- `leaps-in-bounds` `chromatic-number-space.csv:65` has `chromatic-number-space-10,729,,davies-2026,`. Its `sources.yml:5969-5973` adds "Unrefereed preprint; its certificates come as a computational supplement."
- Web search summaries also attribute (2+o(1))^n ≤ χ(ℝ^n) to Davies. They attribute χ(ℝ^n) ≤ (3√3/2+o(1))^n to Davies as well; this is asymptotic, and I found no explicit n = 10 value from it.
- **Status: confirmed by two independent secondary sources; not read first-hand.** Before Davies the value was 30–33.

### Arithmetic in the claim

- 45619 - 28812 = 16807 (= 7^5): correct.
- 16807/45619 = 36.8%: correct.
- 16807/(45619 - 729) = 37.4%: correct.
- If the 31213 claim holds, the gain is 2401 (7.7%), or 5.4% of the gap 31213 - 729.

## Sources consulted

- https://github.com/ivaleo/Chromatic @ 68ea930fdb5ecf7c560ed60c70ceda97d599df54 (cloned in full)
- https://github.com/joacibb/hadwiger-nelson-leech-R26-R30 @ 4531b089a2ea5680294a70a1371d75b1a9058dbd (shallow clone, in scratchpad)
- https://github.com/daniel-munro/leaps-in-bounds @ 36feb7f022de2fa1b7863ba2b6596d9a7a1bca02 (shallow clone)
- https://github.com/kooshi/hadwiger-nelson @ 82a56928bc878e956fe7828c0b15a1a02929c056 (shallow clone)
- https://github.com/andriyprm/ubcnessd @ 6909a326cf02b44a4db03a8de9b3e411c0678820; https://github.com/Amberlogy/compact-places-quadratic-spaces @ 0b963ad8e595cd8007c587ee7b3268e7cebe69b4; https://github.com/hass-nation/hadwiger-nelson-progress @ 23efba2b695dd4f56cf497367c2c0cbd58b141b6 (shallow clones, nothing relevant)
- https://raw.githubusercontent.com/ehijano/rss_fetch/HEAD/rss_data/math.CO/2026-09-17_math.CO.xml and the 2026-09-18 file (arXiv RSS snapshots)
- api.github.com search/repositories and search/code (GET only). Queries: "chromatic number euclidean space", "hadwiger-nelson", "chromatic number of space", "chromatic number R^n", "Larman Rogers", "lattice colouring chromatic", "Prosanov chromatic", "45619", "28812", "Ivanov Glushkova chromatic", "chromatic number \"R^{10}\"", "\"sheared\" \"chromatic number\"", "decomposition.ai chromatic", and others. Code search then hit the rate limit (403), so the last 3 queries ("31{,}213", "chi(R^10)", "χ(ℝ¹⁰)") did not run.
- WebSearch: 4 queries, summaries only.

## What could not be checked

- arXiv.org is blocked. I did not read the PDFs of 2609.20436 (Ivanov–Glushkova) or 2610.12301 (Davies, including Table 1), or 2607.19946 ("The chromatic number of Euclidean space with dense color classes"; content unknown). The 729 value rests on secondary transcriptions.
- decomposition.ai is blocked (proxy 403). The **χ(ℝ¹⁰) ≤ 31213** claim is unverified, and I found no repository or certificate for it.
- No exhaustive literature search after 2026-09-16 beyond GitHub and web summaries.
- I did not check the correctness of the claim's exact proof (SPEC, dcert, covrad). That is outside this task.

## Commands run (main ones)

```
git -C /home/user/idea-loop branch --show-current; git log --oneline -3; cat prestige-geo/records/chrom/README.md; python3 (print lattice_28812.json notes/keys)
mkdir -p review/sota; printf '_repo/\n' > review/sota/.gitignore; git clone https://github.com/ivaleo/Chromatic review/sota/_repo
git -C _repo log -3 ...; find/grep -rn '28812|45619|21609|[Ч]|[С]|Davies|2609.' ; sed -n on README.md, RESULTS.md, REPORT_msv.md, bounds-en.tex, arxiv-metadata.md, layer_lamination.py, planar_theorem_check.py, dim11_laminate.py, dim10_certify.py
python3 -I (inspect dim10_certificate.json, lattice_28812.json); python3 -I scratchpad/sota/cmp_offset.py prestige-geo/chrom/lattice_28812.json review/sota/_repo/audit-data/results/dim10_layer_4+2w.json
git -C _repo log -G'28812...' ; git show 7ab3366:README.md; git show d59edd7
gh api -X GET search/repositories ... ; gh api -X GET search/code ...  (rate-limited at the end)
gh api repos/<r>/readme -> 403 (repo API access not enabled); used git clone --depth 1 into the scratchpad instead
curl raw.githubusercontent.com/ehijano/rss_fetch/... ; curl https://decomposition.ai/ (blocked, 403)
WebSearch x4
```

Deviations: I did not use `gh api repos/...` contents for the third-party repos because access was refused (403). I used shallow `git clone` into the session scratchpad instead, so those clones are not under `review/sota/`. Code search hit the rate limit, so the last 3 queries did not run. I did not commit or push anything.
