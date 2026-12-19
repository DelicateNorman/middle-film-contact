# Research record · 19 December 2026 UTC

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposers. Research, calculations and writing assisted by OpenAI Codex (gpt-6.3-astra xhigh). [38 selected research tool events](trace.jsonl), redacted, UTC. PDF text extraction loses fractions and subscripts. Check the typeset source before using equations.

## Origin

[Awa Traore and David Halpern](https://arxiv.org/abs/2608.19417v1), 19 August 2026, PDF SHA256 3b536245527cbce53f861c2def2d5effd7aa2f75e9609dad46801288b02ce2c7. The closing discussion explicitly raises the thinning profile, scaling laws and similarity exponents. It describes middle-layer rupture as an outcome of the simulation. Our yes/no test asks whether contact actually occurs in the continuum equations for their Figure 14 data, with explicit positive margins and a lower limit. We take the printed decimals as exact. We do not attribute this exact mathematical statement to the authors.

Checked the pressure jumps on p. 16, the cumulative flux convention on pp. 17–18, the linearization on p. 19, Eq. (5.1) and classification on p. 21, the caption of Fig. 14, and Appendix B on pp. 32–34. The signs in (4.40)–(4.41) of v1 do not follow from differentiating (4.15)–(4.16). We define the problem with the nonlinear jumps. No claim is made about the signs used in any simulation. The question does not assume that the long-wave approximation is valid up to a singularity of the full physical flow.

## Status search

Checked arXiv records and PDFs, DataCite, OpenAlex, Crossref and the Commons catalogs. Terms included viscous three-layer films and tubes, middle-layer contact and rupture, multilayer lubrication, finite-time rupture, positivity, coupled thin films and authors' names. No newer arXiv version was listed and the source record in OpenAlex had no indexed citing works at the check. Searches were not exhaustive. Some Crossref queries returned HTTP 429. For [King and Bowen](https://doi.org/10.1098/rsta.2023.0375) the repository file was unavailable (403); we used bibliographic data, the indexed abstract and the discussion in [Hilder and Jansen](https://arxiv.org/abs/2612.11577v1), not a full-text review of that article.

Compared the two December 2026 scalar thin-film preprints and the related systems in §13. The isolated quadratic factor does not identify an autonomous scalar flow. [PC-90163](https://github.com/OpenRSI-Foundation/physics-commons/issues/1848) asks about a family of higher-order entropies for a scalar equation, not this three-interface benchmark. Screened the three Commons problem lists (5525, 393 and 85 entries, not necessarily disjoint), contribution records and 3198 GitHub issues through #3399, with incremental coverage to #3400. No earlier rigorous decision or identical formulation found.

## Checks and limitations

1. Independently integrated the radial flux. All twelve Appendix B entries agree as symbolic identities after converting layer pressure gradients to jump gradients. Reversing the last two jumps or changing a tested coefficient fails the identity. A separate six-constant boundary-value solve and annular quadrature reproduce the mobility and mode growth; the derivative test compares real differences with complex steps.
2. Holding the other fluxes fixed is different from holding the other driving forces fixed. Normalizing the difference row and column before taking a limit at zero gap gives a positive Schur complement. For the inverse-area estimate the exponent four and the spatial energy exclude a vanishing point even along a sequence. The hypotheses controlling compression are not established for the actual trajectory.
3. An initial attempt to certify all roots around double-precision centers failed the strict disk test. A high-precision Newton refinement gave better centers, retaining the same radius. The complex disks use outward arithmetic and the analytic tail starts at harmonic 180. Neither high-frequency stability nor excitation of the fastest instability settles contact. No nonlinear time-history computation is offered as proof.
