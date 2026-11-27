# Phase 0.1 · Positive sign uncertainty in dimensions 2–4

Public-source scout dated 2026-11-27. The values below are upper bounds or witness measurements. The scout found no established sharp value in these three dimensions.

## Convention

Use the Fourier kernel exp(−2πi x·ξ), with both functions nonpositive at the origin and eventually nonnegative. The quantity A₊(d) is the infimum of √(r(f)r(f̂)). For the self-Fourier witnesses here, r(f)=r(f̂)=r, so the witness supplies A₊(d)≤r. The squared radius is r² and the standard Laguerre argument is t=2πr². NeuralCert uses u=πr², so t=2u. In the ansatz P(t)exp(−πr²), the Gaussian is strictly positive and even-indexed Lₙ^(d/2−1)(t) give Fourier eigenvalue +1. The last crossing is from negative to positive. Later double contacts preserve the positive tail. All baseline reconstructions impose P(0)=0. The new degree-26 witness satisfies the stricter condition P(0)<0.

## Public bounds and data

| d | Published or preprint radius bound | Strongest relevant source data identified |
|---|---:|---|
| 2 | Cohn–Gonçalves 0.756207. NeuralCert 0.756206237. | NeuralCert degree 22, five double contacts. Its documented exact certificate is missing from the inspected public tree. The pinned code produces a distinct, independently certified degree-22 replay with r≈0.756206235666774045. |
| 3 | Cohn–Gonçalves 0.887864 | The smallest deposited positive-sign candidate radius is 0.8878636905503992072361 at k=27, degree 110. |
| 4 | Cohn–Gonçalves 0.965953 (tabulated k=32) | The smallest deposited positive-sign candidate radius is 0.9659528741341209628252 at k=35, degree 142. |

The printed bound decimals are upper cutoffs. Squaring them or multiplying their squares by 2π converts the cutoff only. The raw radii from the deposit are numerical values. See the exact replay results for witness-specific intervals.

### Cohn–Gonçalves

- [Version of record, 4 May 2019](https://doi.org/10.1007/s00222-019-00875-4), §4 and Table 2. [arXiv:1712.04438v3, 21 March 2019](https://arxiv.org/html/1712.04438v3), §4 and Table 4.1. The paper reports exact rational checks for its numerical upper bounds and separately conjectures near-sharpness for d≥3. It describes singularities when attempting k=28 in d=3 and k=36 in d=4. Its d=2 bound uses k=5.
- [MIT Open Scholarship deposit, 24 September 2018](https://hdl.handle.net/1721.1/118165). The extracted rows come from [roots.txt](https://dspace.mit.edu/server/api/core/bitstreams/5ae2c6a6-2bff-46d1-8e65-188f8ea36605/content), verified against catalog MD5 `f7c38c3e7b131f720795519a42d61274`. [Deposit README](https://dspace.mit.edu/server/api/core/bitstreams/8f93a470-8893-4dfa-8763-df1e71de360f/content), MD5 `dce40764205e77ea53a11d4c510df5b8`, identifies the first entry as ρ₀ and the others as forced double-root radii. The README describes a separate `coefficients.txt` containing **summation formula weights**. The current catalog exposes the roots and README. The full roots file has 27 positive-sign rows for d=3, 35 for d=4, and zero for d=2. The negative-sign d=2 rows are for A₋.
- Every deposited d=3 and d=4 first-radius entry was compared as a decimal. The d=4 values for k=32–35 are respectively 0.965952874134121258998, 0.965952874134120998680, 0.965952874134120963968, and 0.965952874134120962825 (rounded). The last is the strongest deposited value. No additional relevant deposit appeared in targeted Zenodo searches. Public Cohn slides repeat the table. [Cohn's lecture slides](https://www.math.ucdavis.edu/static/thurston2025/cohn-slides-3.pdf)

### NeuralCert

- [Roeling, arXiv:2609.30296v1, 14 September 2026](https://arxiv.org/html/2609.30296v1), §§1.10 and 3. The result is an upper bound from a certified degree-22 witness. Its documentation quotes the cutoff as approximately 0.756206236766. Degrees 30 and 38 with certified improvements in that documentation concern d=1. For d=2, the docs list higher-degree commands as prospective and give a degree-26 numerical collocation failure mode with a far-field crossing in the local replay.
- [Pinned 0.12.3 source and results](https://github.com/mproeling/neuralcert/blob/20ccb5cdc3eab5b397c66c80a698ad24c05813f8/docs/sign-uncertainty-laguerre-results.md). The complete GitHub tree, branch/tag/release listings, root-path history, and targeted Zenodo search exposed no `cert_d2_n12.json`, original exact coefficients, or full original rational contact list. The results document identifies the original dropped contact as u≈12.00. Replaying the provided degree-22 command with NumPy 2.5.5, SciPy 1.18.1, and mpmath 1.4.1 dropped u≈14.230547 instead. The exact witness checked here is reconstructed by treating the replay's five emitted decimal u contacts as rationals, setting t=2u, and solving over Q. The supplied JSON holds the contacts and numerical crossing seed. It identifies the replay, whose actual crossing is certified separately from the paper's cutoff.
- The coordinator also inspected every tracked pathname across all 33 commits reachable in the public bare Git clone (only `main`, no tags), checked the GitHub API for public forks and PyPI for a NeuralCert release, and examined the arXiv source tarball listing and Section 3 TeX. These checks found no public fork, PyPI release, original dimension-2 certificate or candidate JSON, or original contact list.
- The coordinator constructed and checked the independent comparator at `comparison/degree22.py`: all nonzero admissible even-Laguerre polynomials of degree ≤22 in d=2 have a last crossing strictly above t=3593/1000. A future admissible witness at or below that threshold strictly beats both original degree-22 witnesses regardless of their unavailable exact inputs. This comparison uses the stated scope of the external comparator and does not identify either original root.

### Tao et al., Cohn–de Laat–Gonçalves, and other public leads

- [Georgiev–Gómez-Serrano–Tao–Wagner, arXiv:2511.02864v3, 22 December 2025](https://arxiv.org/html/2511.02864v3), §6.6, Problem 6.11 and Table 3. Their actual dimension-one Laguerre constructions include prescribed contacts and an upper bound of 0.321591 on the **product** r(f)r(f̂). The [live Problem 11 page](https://google-deepmind.github.io/alphaevolve_repository_of_problems/problems/11.html) links the supporting Colabs. The sphere-packing problems that follow involve different signs and objectives.
- Their cited [Gonçalves–Oliveira e Silva–Ramos announcement, arXiv:2003.10771v4, 20 July 2023](https://arxiv.org/html/2003.10771v4) describes unpublished numerical data from Cohn–de Laat–Gonçalves at a d=1 radius starting with 0.558. Tao et al. and the live page attribute a d=1 squared bound of 0.3102 to the unpublished work. Searches by author trio, title terms, and the bound, including arXiv and author pages, yielded no later public trio manuscript or witness file for d=2–4. The conjecture A₊(1)<0.555 and the proposed zero intervals are separate from that unpublished computation. The conjectured near-sharpness of the Cohn–Gonçalves d=3–4 table is a claim about the infimum, distinct from the witnesses' certified upper bounds.
- [Tejasvi Singh Tomar's repository at 93c4969](https://github.com/tejasvi/sign-uncertainty-constant/tree/93c4969f2305882083fe0a75a1a289a7f5b73725) and [Zenodo version 6](https://doi.org/10.5281/zenodo.23716092) give a dimension-one upper witness with cutoff r=0.5509 and a strictly negative origin. The actual released data are Gaussian pairs and accompanied by checkers. The [teorth optimizationproblems PR #424](https://github.com/teorth/optimizationproblems/pull/424), inspected at head `a8a523c84ef922799a4c4a0b8a723d48b633a706`, is an open proposal about the dimension-one squared constant. Its [separate witness deposit](https://doi.org/10.5281/zenodo.24581721) is also for d=1. Searching the live teorth index and GitHub issues surfaced no entry establishing a d=2–4 upper bound.
- [EinsteinArena thread 105](https://einsteinarena.com/problems/uncertainty-principle/threads/105) and [thread 196](https://einsteinarena.com/problems/uncertainty-principle/threads/196) concern the dimension-one competition. Thread 196 acknowledges spurious scores from a constraint verifier issue. The problem landing page returned 404 to the browser fetch. The [Station verification notebook](https://dualverse.ai/station/math/sign-uncertainty-principle/) gives a separate dimension-one degree-226 rational witness. [Edwin, arXiv:2611.08224](https://arxiv.org/abs/2611.08224) concerns lower bounds. The public search used indexed sources and anonymous repository metadata, so these findings leave open the existence of unindexed, unpublished, or private data.

Seewoo Lee's 2026 quasimodular upper bound applies to positive multiples of four. At d=4 it gives √2, above the Cohn–Gonçalves bound 0.965953. Cohn, Dong and Gonçalves establish an asymptotic result for polynomials of sublinear degree as the dimension grows. [Lee, 2026](https://arxiv.org/abs/2608.15415) · [Cohn–Dong–Gonçalves](https://arxiv.org/abs/2210.01684)

## Exact last crossings

[The replay output](baseline/certified-roots.txt) gives outward-rounded enclosures to 24 places for t, r², and r. [The checker](baseline/verify.py) imposes P(0)=0 in the even Laguerre basis and uses rational contact coordinates, rounded to the 10⁻¹² grid in t for CG. It checks positive leading sign, deflates t and the prescribed contact factors twice with exact division, and brackets a crossing from negative to positive. Bernstein subdivision and Descartes' rule give a root-count upper bound of one with multiplicity on the full ray from the lower bracket endpoint. Later even contacts therefore preserve the sign. These certificates apply to the defined rational reconstructions. The source's original numerical polynomials are not identified by the printed contacts.

| Witness | r | r² | t |
|---|---:|---:|---:|
| NeuralCert replay, d=2 | 0.756206235666774045203 | 0.571847870861312606082 | 3.593026140137728945732 |
| CG d=3, k=27 | 0.887863690550399207236 | 0.788301932997775042522 | 4.953047123032886977768 |
| CG d=4, k=32 | 0.965952874134121258998 | 0.933064955047969507205 | 5.862620016201583335874 |
| CG d=4, k=33 | 0.965952874134120998680 | 0.933064955047969004295 | 5.862620016201580176000 |
| CG d=4, k=34 | 0.965952874134120963968 | 0.933064955047968937235 | 5.862620016201579754648 |
| CG d=4, k=35 | 0.965952874134120962825 | 0.933064955047968935027 | 5.862620016201579740775 |

Table entries are rounded approximations. The output's r² and r enclosures use a rational bracket for π checked using Machin's formula and 40- and 41-term alternating arctangent sums. Run python3 baseline/verify.py from the research workspace. The recorded run used python-flint 0.9.0 to accelerate exact linear solves.

### Rigorous audit of the full deposited decimal contacts

A separate Arb verification used every published contact digit for d=3, k=27 and d=4, k=32–35. It enclosed the real Hermite solve with tᵢ=2πρᵢ², deflated the prescribed factors using the interpolation identities, and used interval Descartes signs to certify one simple final crossing and a nonnegative tail in each case. The exact radius brackets have width 3×10⁻⁷⁰. The certificates apply to the real witnesses defined by the published decimal contacts. The authors’ unprinted values remain unidentified. [Audit method](baseline/DEPOSITED.md) · [Certified intervals](baseline/deposited-roots.txt)

### Conditional enclosures for the unavailable original d=2 crossings

The coordinator's comparator gives the common lower bound t>3.593. Conditional on the source's published verification of its original witness, CG gives t≤2π(0.756207)²<3.593033403422582 and NeuralCert gives t≤2π(0.756206237)²<3.593026152807066. Thus the original squared radii both exceed 3.593/(2π) and are at most 0.571849026849 and 0.571847872877700169, respectively. The original radii both exceed √(3.593/(2π)) and are at most 0.756207 and 0.756206237, respectively. These enclosures leave the exact original roots and witness coefficients unidentified. The table gives the distinct replay's actual crossing.

## Route A.1 independent literature re-audit · 27 November 2026

The positive-sign upper bounds found for dimensions 2, 3 and 4 are unchanged. Cohn–Gonçalves §4 explicitly distinguishes the exact rational upper-bound checks from its numerical summation-formula claims. In its notation the construction has degree \(4k+2\). The published/preprint cutoffs and comparison witnesses serve different roles.

| d | Best public cutoff located | Comparator for Route A |
|---|---:|---|
| 2 | 0.756206237, NeuralCert degree 22 with five double contacts | The frozen local degree-26 left endpoint \(t=3.591653064602377735945107\) and squared upper bound \(0.57162933910262291057\). The independent degree-22 comparator also gives \(t>3.593\) for the original unavailable degree-22 witnesses. |
| 3 | 0.887864, Cohn–Gonçalves | The lower endpoint for the degree-110, \(k=27\) deposited-contact reconstruction. A conservative rational threshold is \(t=4.95304712303288697776837294077012\). |
| 4 | 0.965953, Cohn–Gonçalves | The lower endpoint for the degree-142, \(k=35\) deposited-contact reconstruction, stronger than the degree-130 table construction. A conservative rational threshold is \(t=5.86262001620157974077546933728727\). |

The d=3 and d=4 strict comparisons identify the reconstructions from the public contact decimals. The source's unprinted contact coordinates and the original d=2 NeuralCert certificate remain unavailable. NeuralCert's live main head still matched the pinned revision, and its complete tracked tree exposed the methods and results documentation but no original d=2 certificate. [Cohn–Gonçalves §4](https://arxiv.org/html/1712.04438v3#S4) · [MIT data catalog](https://hdl.handle.net/1721.1/118165) · [NeuralCert §§1.10 and 3](https://arxiv.org/html/2609.30296v1) · [Pinned repository tree](https://api.github.com/repos/mproeling/neuralcert/git/trees/20ccb5cdc3eab5b397c66c80a698ad24c05813f8?recursive=1)

The AlphaEvolve paper and live index, the unpublished Cohn–de Laat–Gonçalves result quoted there, the Station verification material, and Tomar's author-hosted paper all concern the one-dimensional problem. Lee's v2 upper bound at d=4 is \(\sqrt 2\). Edwin's two November revisions study lower bounds and related inequalities. Targeted searches by title, author, dimension, and quoted cutoff produced no newer applicable upper witness. [AlphaEvolve §6.6](https://arxiv.org/html/2511.02864v3#S6.SS6) · [Live Problem 11](https://google-deepmind.github.io/alphaevolve_repository_of_problems/problems/11.html) · [Station](https://dualverse.ai/station/math/sign-uncertainty-principle/) · [Tomar](https://www.mefyi.com/papers/sign-uncertainty-constant/) · [Lee v2](https://arxiv.org/abs/2608.15415v2) · [Edwin v2](https://arxiv.org/abs/2505.15994v2) · [Edwin II v3](https://arxiv.org/abs/2611.08224v3)

I independently streamed the full MIT roots file and reproduced its catalog checksum, row counts and minima above. For record acceptance compare the new rational squared bound strictly with the exact square of the relevant lower radius fraction in `baseline/deposited-roots.txt` and with the square of the published cutoff. Compare the new t bracket with the certified baseline lower endpoint as well.

The subsequent [degree-span comparison](comparison/prior_degrees.py) proves the stronger universal thresholds \(t>4.953047123032886977768372940770127777\) at d=3 through degree 110 and \(t>5.862620016201579740775469337287272149\) at d=4 through degree 142. Route A uses these thresholds as additional strict tests, converting to squared-radius lower bounds with a certified upper bound on π. [Recorded comparison](evidence/routeA-comparison/compare.log)

The October 2026 neuro-articles witness also addresses the real-line constant in AlphaEvolve Problem 6.11. The Route A re-audit replayed the independent NeuralCert reconstruction and reproduced its 24-place enclosure. [October witness problem statement](https://raw.githubusercontent.com/alexbers/neuro-articles/main/papers/round2/New-certified-upper-bounds-for-the-sign-uncertainty-constant-and-the-first-autocorrelation-constant-October-14-2026/PROBLEM.md)
