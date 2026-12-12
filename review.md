# Provider-Native Three-Lens Review & Verification Evidence (`v1.0.0`)

This preprint is an informal AI-assisted mathematical manuscript with executable pure-Python checks. Agent review is **not** independent human peer review, Lean formalization, or global novelty certification. **Ordinary $\mathrm{BPP}$ versus $\mathrm{BQP}$ remains strictly open.**

## Review Panel & Final Verdicts

Following initial Codex `gpt-6.3-astra` draft review (Round-04 `GO`, 0 blockers, 0 majors), all three independent provider-native lenses reviewed the **exact same frozen mathematical snapshot** commit `9a40d35c790a70f97f8abd91a7bf0601364a3228` (deterministic PDF SHA-256 `B2693A3AB6CF9EB8B77B99AF4D9835F5BC54C7D75419F85B71525FA2C4E7908D`, `0` Tectonic warnings). All seven core mathematical, verification, PDF, Lean-plan, and license files (`manuscript.tex`, `manuscript.pdf`, `verify.py`, `lean-certification-plan.md`, `LICENSE`, `.gitignore`, `.gitattributes`) remain byte-for-byte identical to the certified frozen mathematical snapshot `9a40d35c790a`; after final review, only [`review.md`](review.md), [`review-evidence.json`](review-evidence.json), [`reviews/`](reviews/), and the `v1.0.0` version/DOI metadata fields in `CITATION.cff`, `.zenodo.json`, and `README.md` (Zenodo DOI [`10.5281/zenodo.25136200`](https://doi.org/10.5281/zenodo.25136200), concept DOI `10.5281/zenodo.25136199`) were updated for public release.

| Lens | Model / Tool | Snapshot Covered | Verdict | Report |
| --- | --- | --- | --- | --- |
| Execution, Reproducibility & Packaging Hygiene (live `python -u -B -W error verify.py` + isolated Tectonic rebuild) | AGY `gemini-4-neon-xhigh` (configured) | Exact final snapshot (`9a40d35c790a`) | **`GO`** (0 blocker, 0 major, 0 minor) | [`reviews/agy-round-03.md`](reviews/agy-round-03.md) |
| Proofs & Quantifiers (line-by-line mathematical audit) | Anthropic Claude Fable 5.2 (`claude-fable-5-2`) | Exact final snapshot (`9a40d35c790a`) | **`GO`** (0 blocker, 0 major, 0 minor) | [`reviews/fable-round-03.md`](reviews/fable-round-03.md) |
| Adversarial Scope & Primary Literature (web-verified citations) | Grok 4.7 (`grok-4.7-build`) | Exact final snapshot (`9a40d35c790a`) | **`GO-WITH-NOTES`** (0 blocker, 0 major, 0 minor) | [`reviews/grok-round-03.md`](reviews/grok-round-03.md) |

## Summary of Revisions & Dispositions

Across Codex `gpt-6.3-astra` Rounds 01–04 and Three-Lens Rounds 01–03, all BLOCKER, MAJOR, and MINOR issues were resolved. Enhancements verified on the final frozen snapshot (`9a40d35c790a`) include: standalone weighted optional-pair Pfaffian identity with mandatory legs and arbitrary scalars $e_p,w_p\in\mathbb{C}$ (Lemma 1, supporting even-block interleaving without dividing by $e_p$); direct singularity-free Majorana–Schur single-Pfaffian $\mathrm{Spin}(2k)$ packaging in one $2mk\times 2mk$ Pfaffian calibrated against Robledo (2009), Bertsch–Robledo (2012), Avez–Bender (2012), Wimmer (2012), and Bravyi (2005, Sec. V Theorem 1 & Secs. IV, VI); strengthened wire-wise even-parity Gaussian boundary-state hypothesis in Theorem 5(iii) explicitly excluding globally-even wire-odd Gaussian counterexamples such as $(|0000\rangle+|0110\rangle)/\sqrt{2}$; explicit entrywise time-ordered Majorana Wick matrix $K$ and $A_{\mathrm{ref}}$ notation; explicit canonical $\mathbb{Z}_8$ phase-term convention, cubic radical definition, and corrected $\mathrm{GL}(r,\mathbb{F}_2)$ basis-invariance bijection $(b,w)\mapsto(Pb,P^{-\top}w)$ for $B_6$ ($r_T=12$, $M_2=3263/8$); self-contained `Alg CubeZero-3a` situated alongside Adiprasito–Kazhdan–Ziegler (2021) and Lampert (*Discrete Analysis* 2025:25); explicit non-dequantization HHL disclosure across all files; Bravyi–Gosset (2017) and Bravyi–König (2012) scope calibration; Ransford (1995, Ch. 4 / Thm. 4.3.7) attribution and explicit comparison disk $D_{\mathrm{ref}}$; active 40-mode half-filling `Alg Dyson-FLO` echo (`min_fwd_ov = 0.353`, unphased shift `1.0506`); rank-$6/8$ singular Gram matrix test combining a literal duplicate with a non-duplicate linear-combination triple ($V|0^6\rangle, VX_0|0^6\rangle, VH_0|0^6\rangle$); and clean UTF-8 (no BOM, LF-only) packaging with `SOURCE_DATE_EPOCH=1797033600`.

Optional notes from the Round-03 reports are preserved verbatim (with local workspace paths redacted) under [`reviews/`](reviews/). Complete raw transcripts, prompt SHA-256 hashes, and invocation metadata are indexed in [`review-evidence.json`](review-evidence.json).

## Non-Claims & Scope Boundaries

- Ordinary $\mathrm{BPP}$ versus $\mathrm{BQP}$ remains strictly open.
- Bounded-rank simulation algorithms require polynomial departure rank $M=\mathrm{poly}(k)$ and exact-phase free-group overlap access; generic local non-Clifford or Hubbard gates have departure rank $\Theta(2^k)$ and remain outside these regimes.
- The shifted stabilizer-projector linear-system identity is a low-rank Sherman–Morrison–Woodbury push-through compression and does not execute HHL or claim a general dequantization of quantum linear systems.
- No Lean formalization, external human peer review, or global priority certificate is claimed.
