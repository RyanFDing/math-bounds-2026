# SOTA2: is 21609 a new proven bound for chi(R^10)? (run review2, 2026-12-09)

## Verdict
- ivaleo/Chromatic HEAD (68ea930fdb5ecf7c560ed60c70ceda97d599df54, 2026-09-16 19:47:03 +0300) is unchanged since the earlier check. It proves chi(R^10) <= 45619 [T]. 28812 is [Ch] (floating point, "not proof"). 21609 is only a "candidate without a trusted certificate", float margin 4.8e-4. Nothing at or below 21609 is proven there. Confidence high.
- Best previously proven bound I could VERIFY: 45619 (Ivanov-Glushkova, arXiv 2609.20436 and the repo). Confidence high that this is the best verifiable one.
- UNRESOLVED: a third-party paper (joacibb/hadwiger-nelson-leech-R26-R30, paper.tex, commit 4531b08, 2026-11-29) cites "Decomposition.ai, November 2026" for chi(R^10) <= 31,213 = 13*7^4 ("rational-verified"). I could not reach decomposition.ai (DNS fails; the host is outside the session's allowed domains) and found no other source for it. So 31213 is an unverified secondhand claim. If it is real, the previous best is 31213 and 21609 is still lower (gain 9604 = 30.8%, not 24010 = 52.6% vs 45619). It could not be confirmed or refuted.
- 21609 was not found as a proven bound anywhere (repo, GitHub search, web search). So 21609 appears new as a proven bound, relative to everything I could check. Caveat: Decomposition.ai is unchecked, and the GitHub code search is noisy.
- Lower bound 729: web search shows arXiv:2610.12301 ("Measurable obstructions for unmeasurable colourings", Davies, v1 8 Oct 2026) states chi(R^10) >= 729 in its introduction (snippet via search tool; arXiv itself blocked). Medium-high confidence.

## Evidence
1. ivaleo/Chromatic, cloned to scratchpad ivaleo_chromatic. `git log -3`: 68ea930 2026-09-16 19:47:03 +0300; aa4155b 19:36:19; 5ca139a 19:19:44. Only branch: main. README.md lines 3-6:
   "**Доказано:** ... χ(ℝ¹⁰) ≤ 45619 ... **Численно** (кусочный сертификат диаметра в плавающей точке, статус [Ч]): χ(ℝ¹⁰) ≤ 28812."
   RESULTS.md:35 "Кандидаты без доверенного сертификата: 21609 в ℝ¹⁰ (полосный сертификат проходит с запасом 5·10⁻⁴ — нужна рационализация)".
   RESULTS.md:994 "| 21609 | 9 | 1.15 | 2.644491007 | 1.000477 | формально проходит; запас 4.8·10⁻⁴ — держим кандидатом до рационализации |" (margin = d-1 = 4.77e-4, float).
   Grep for 21609 in *.md/*.tex finds only candidate/idea mentions (journal/, RESULTS.md, REPORT_msv.md:149 which labels it "[С-серт.]" in a side session whose own README says rationalisation is "отдельный шаг, не здесь"). Also journal/IDEAS-2026-08-24.md: "точные 28812/21609" is a plan, not a result.
2. Decomposition.ai. joacibb repo (clone in scratchpad hn), paper.tex:73: "computer-assisted constructions using deformed lattices and sheared fibrations of E_8 and A_11^4 [DecompositionAI2026] improved the bounds in dimensions 5 and 10--14 (reaching chi(R^5) <= 124, chi(R^10) <= 31,213 = 13*7^4, chi(R^11) <= 137,781, chi(R^12) <= 400,221, chi(R^13) <= 1,240,029, chi(R^14) <= 4,251,528)". Bib (paper.tex:476-479): "Decomposition.ai, Explicit rational-verified upper bounds on chromatic numbers of Euclidean spaces (chi(R^5) <= 124, chi(R^10) <= 31,213, and chi(R^11)--chi(R^14)), https://decomposition.ai, November 2026." paper_preview.html:58 says the same. Note the citing paper gives only a homepage URL, no arXiv or DOI, and its own subject is R^26-R^30. WebFetch https://decomposition.ai: getaddrinfo ENOTFOUND. Three web searches and a GitHub code search for '31213 Decomposition.ai' (0 hits) found nothing. Whether it is a proof: unknown.
3. Other sources. Web searches return arXiv 2609.20436 (45619) as the newest R^10 upper bound; nothing for 21609/28812/31213 as proven. GitHub code search for '21609 chromatic' and '31213 chromatic' returned only unrelated files (game addons, colour spaces). '45619 chromatic' likewise. Repo search 'hadwiger-nelson upper bound' gave only lyfar/hadwiger-nelson-bounds-lean (pushed 2026-07-24, before the Sept paper). arXiv 2609.20436 and 2610.12301: arXiv (abs, export.arxiv.org) blocked 403 from curl; only search-tool snippets seen.
   Also seen in search: arXiv 2609.20436 title "New upper bounds ... chi(R^4)<=43, chi(R^5)<=132, chi(R^7)<=1029, chi(R^9)<=7203, chi(R^10)<=45619". Note the joacibb paper cites chi(R^5) <= 124 from Decomposition.ai, i.e. it claims an improvement over 132 as well.

## Commands and searches (verbatim, abbreviated only by output piping)
- `git branch --show-current` (cloud-review2); `git show origin/cloud-review:review/sota/SOTA.md | head -80`; `mkdir -p review2/sota`
- `git clone https://github.com/ivaleo/Chromatic ivaleo_chromatic`; `git log -3 --format='%H %ci %an %s'`; `git fetch --all`; `git branch -a`; `grep -rn "21609" --include=*.md --include=*.tex .`; `sed -n 1,8p README.md`
- `git clone https://github.com/joacibb/hadwiger-nelson-leech-R26-R30 hn`; `git log -3`; `grep -rn -i "decomposition\|31213\|31,213\|21609" .`; `sed -n 474,482p paper.tex`
- `gh api -X GET search/code -f q=Q` for Q in '21609 chromatic', '31213 chromatic', '31213 Decomposition.ai', '45619 chromatic'
- `gh api -X GET search/repositories -f q=Q -f sort=updated` for Q in 'chromatic number euclidean R^10', 'hadwiger-nelson upper bound', 'decomposition.ai' (the last gave 790 unrelated hits)
- `curl -sS -m 20` on https://arxiv.org/abs/2610.12301, https://export.arxiv.org/abs/2610.12301, https://arxiv.org/abs/2609.20436: all "CONNECT tunnel failed, response 403"
- WebFetch https://decomposition.ai: ENOTFOUND
- WebSearch: "Decomposition.ai chromatic number R^10 31213 Hadwiger-Nelson"; "decomposition.ai" chromatic number Euclidean space sheared E8 fibration (extended); chromatic number R^10 upper bound 21609 OR 28812 OR 31213 Euclidean space 2026; Davies 2026 arXiv 2610.12301 chromatic number lower bound R^10 729
- Not done: no other mirrors of arXiv beyond export.arxiv.org; no Wayback/other mirror attempts.

## Deviations
None from the rules: nothing committed or pushed; only review2/sota/SOTA2.md written; third-party clones are in the scratchpad and no code from them was run.
