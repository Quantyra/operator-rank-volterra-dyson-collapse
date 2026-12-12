# Round-03 review — operator-rank-volterra-dyson-collapse — lens: EXECUTION, REPRODUCIBILITY, AND PACKAGING HYGIENE (agy-gemini)

## Verdict: GO

All five Round-03 verification gates pass cleanly on frozen commit `9a40d35c790a70f97f8abd91a7bf0601364a3228`: exact git state and clean working tree, zero-warning `verify.py` execution with full metric parity across `manuscript.tex` and `README.md`, bit-for-bit deterministic Tectonic `0.17.0` PDF rebuild (`SHA-256 = B2693A3AB6CF9EB8B77B99AF4D9835F5BC54C7D75419F85B71525FA2C4E7908D`) with zero TeX/LaTeX warnings or box issues, clean UTF-8/LF/leak byte audits across all tracked text files and all 76/76 decompressed PDF streams, and complete cross-file metadata harmony. No edits were made inside the repository.

## Findings

No blocking or revision-triggering defects found (0 P0/P1/P2 issues). All checks passed:

### 1. Frozen Git State & Repository Hygiene
- `git rev-parse HEAD`: `9a40d35c790a70f97f8abd91a7bf0601364a3228` (exact match to target commit).
- `git status --short` (both before and after running `verify.py`): only `?? reviews/` (expected untracked directory; zero tracked modifications, zero stray build artifacts).
- `__pycache__` absent (`False`) after `python -u -B -W error verify.py`.
- Tracked inventory (`git ls-files`, 10 files): `.gitattributes`, `.gitignore`, `.zenodo.json`, `CITATION.cff`, `LICENSE`, `README.md`, `lean-certification-plan.md`, `manuscript.pdf`, `manuscript.tex`, `verify.py`.

### 2. Strict Verification Suite Execution (`python -u -B -W error verify.py`)
- Environment: Python `3.14.10` (standard library only, zero external packages).
- Result: **exit code `0`**, zero warnings, internal runtime **`72.644 s`** (wall clock **`73.077 s`**), matching `README.md`'s documented `~45–90 seconds`.
- Metric parity vs. `manuscript.tex` and `README.md` (100% match across all 5 checks):

| Check / Theorem | `verify.py` Observed Output | `manuscript.tex` / `README.md` Match |
|---|---|---|
| **Check 1 (Thm 1: `CH`-form Dyson & Gram)** | 6q (64D) rank-6/8 singular Gram: `Dyson-CkZ err=3.05e-16` (`shift=0.263339`), `exp(-iH*5) err=5.51e-15`, `shifted-inv err=1.48e-16`; live 60q active echo: `\|a_yes-1\|=2.24e-16` (`\|a_yes-a_unphased\|=0.756`), `t=100 \|norm^2-1\|=8.70e-14`, `res=9.97e-16` | Exact match (`manuscript.tex` Remark 1, L112; `README.md` L9) |
| **Check 2 (Thm 2: Passive $U(k)$ & CS Hermite)** | 6q: `Dyson-FLO (20D wedge-3) err=1.88e-16`, `Volterra-FLO (64D JW) err=2.53e-11`; $T=32$ scalar: `sep norm_R=1.000000000000`, `\|v_R\|^2=2.4803`, `Romberg err=2.4858`, `N=32 err=1.8362 <= L1=2.3851 <= CS=2.6128`, `N=1024 err=0.00260 <= CS=0.00285`; live 40q half-filling ($\binom{40}{20}=1.38\times 10^{11}$) active 8-layer `Dyson-FLO` echo: `\|a_yes-1\|=5.86e-15` (`\|a_yes-a_unphased\|=1.0506`, `min_fwd_ov=0.353`) | Exact match (`manuscript.tex` Abstract L43, Thm 2 L127, Proof L146; `README.md` L10) |
| **Check 3 (Thm 3: Majorana–Schur $\mathrm{Spin}(2k)$)** | 2-mode $U(\pi/2)=0$ crash reproduced; Majorana–Schur Pfaffian `alpha(pi)=-1.00000000000000`, `alpha(pi/2)=0.0e+00`; 6q (64D JW) `BdG err=7.66e-16`; 4-layer `Dyson-Spin(2k) err=1.94e-15`; `k=12 cross-half err=1.73e-17`; `k=64 Re<0 err=2.44e-15`; `1e-13 scale err=0.00e+00` | Exact match (`manuscript.tex` Proof L202; `README.md` L11) |
| **Check 4 (Thm 4: Conformal, Schur, $B_6$, `CubeZero-3a`)** | Common-disk $D=\{\|z-1/3\|\le 2/3\}$ verified across 50 shifts; Schur table `orig=26764.98`, `4blk=455.3421`, `2post=6.78496`, `rew=6.85410`; exact $\mathbb{Z}[\zeta_8]$ $B_6$: `r_T=12`, `rad_3=0` (4/4 layers), `C={1: 1, 16: 56, 64: 4936, 256: 83520}`, `M_2=3263/8`; `CubeZero-3a` passes `xyz(6)`, `seed259(36)` (and `const_bit=1` $\to$ `-36`), + `25/25` | Exact match (`manuscript.tex` Abstract L43, Thm 4 L219–221, Proof L230–232; `README.md` L12) |
| **Check 5 (Thm 5: $\mathrm{CZ}$ Split, $3^b$, Elim, Rank-4 Wall)** | Exact $\mathbb{Z}[i]$ matchgate split ($\det=i$ per parity block, full $\det=-1$) & `Fraction` $3^b$ second moments `(3, 9, 27)`; `rank-<=3 elim err=7.25e-15` (128/128 even subsets + zero-pivot + empty-external); `single-Pf err=3.20e-15` ($m=5$ 32 subsets + $m=0$); exact $\mathbb{Z}[i]$ 4-mode 3-$\mathrm{CZ}$ falsifier (4/4 wire choices): `4*A_ref=8-6i`, Pfaffian sum `0.5`, exact 24-term Leibniz `det=6144+1792i` | Exact match (`manuscript.tex` Abstract L43, Thm 5 L242–278; `README.md` L13) |

### 3. Deterministic Tectonic Rebuild & Log Hygiene
- Isolated temp directory outside the repo (`$env:TEMP\p027-r03-tectonic-<guid>`), copying only `manuscript.tex`.
- Command: `SOURCE_DATE_EPOCH=1797033600` (`2026-12-12T00:00:00+00:00`) with `tectonic.exe -X compile manuscript.tex --keep-logs` (Tectonic `0.17.0`).
- Result: **exit code `0`**, wall time **`14.608 s`**, **15 pages** (`manuscript.xdv` 140,088 bytes; `manuscript.pdf` **241,325 bytes**).
- `manuscript.log` audit (scanned case-insensitively for `warning|overfull|underfull|error|undefined|multiply|rerun|missing|fatal`):
  - **0** TeX/LaTeX warnings, **0** overfull/underfull hboxes or vboxes, **0** errors, **0** undefined references/citations (19/19 `\bibitem` entries cited; 0 undefined `\ref`/`\eqref`).
  - Only benign info lines matched: `Package: infwarerr 2019/12/03 v1.5 Providing info/warning/error messages (HO)` and `rerunfilecheck` info lines confirming `manuscript.out` checksum `620FA5102C610A723370076B734D82BB;2573` stabilized.
  - Note: portable Tectonic on Windows emits the expected OS-level stderr notice `Fontconfig error: Cannot load default config file: No such file: (null)`; this is a host Fontconfig lookup notice, not a TeX/LaTeX warning, and did not affect determinism.
- Bit-for-bit verification:
  - Rebuilt `manuscript.pdf` SHA-256: `B2693A3AB6CF9EB8B77B99AF4D9835F5BC54C7D75419F85B71525FA2C4E7908D` (241,325 bytes)
  - Tracked `manuscript.pdf` SHA-256: `B2693A3AB6CF9EB8B77B99AF4D9835F5BC54C7D75419F85B71525FA2C4E7908D` (241,325 bytes)
  - `README.md` (L29) & target SHA-256: `B2693A3AB6CF9EB8B77B99AF4D9835F5BC54C7D75419F85B71525FA2C4E7908D`
  - Byte-for-byte comparison: **`BIT_FOR_BIT_EQUAL=True`**.
- Temp directory removed and verified absent (`TEMP_DELETED=True`).

### 4. Byte Audit, Encoding, & Secret/Local-Path Leak Scan
All 8 required tracked text files (plus tracked `.gitattributes`, 9 text files total) passed with zero defects:

| File | Bytes | Lines | Valid UTF-8 | UTF-8 BOM | CRLF / CR | Trailing LF | Mojibake | Leaks | Non-ASCII Inventory |
|---|---:|---:|:---:|:---:|:---:|:---:|:---:|:---:|---|
| `manuscript.tex` | 73,005 | 409 | Yes | 0 | 0 / 0 | Yes | 0 | 0 | None (pure ASCII) |
| `verify.py` | 86,685 | 2,018 | Yes | 0 | 0 / 0 | Yes | 0 | 0 | `U+2014` (em-dash `—`, 6 in comments) |
| `README.md` | 7,001 | 43 | Yes | 0 | 0 / 0 | Yes | 0 | 0 | `U+00B7` (`·`, 3), `U+00F6` (`ö`, 1), `U+2013` (`–`, 16) |
| `CITATION.cff` | 1,477 | 24 | Yes | 0 | 0 / 0 | Yes | 0 | 0 | None (pure ASCII) |
| `.zenodo.json` | 5,674 | 111 | Yes | 0 | 0 / 0 | Yes | 0 | 0 | None (pure ASCII; valid JSON) |
| `lean-certification-plan.md` | 6,246 | 27 | Yes | 0 | 0 / 0 | Yes | 0 | 0 | `U+00F6` (`ö`, 2), `U+2013` (`–`, 16) |
| `LICENSE` | 163 | 3 | Yes | 0 | 0 / 0 | Yes | 0 | 0 | None (pure ASCII) |
| `.gitignore` | 37 | 5 | Yes | 0 | 0 / 0 | Yes | 0 | 0 | None (pure ASCII) |
| `.gitattributes` | 32 | 2 | Yes | 0 | 0 / 0 | Yes | 0 | 0 | None (pure ASCII) |

- Leak patterns scanned (case-insensitive for paths/usernames, exact for token prefixes): `<redacted-user>`, `<redacted-user>riksen`, `<local-home>`, `<local-home>`, `Users\`, `QuantyraTools`, `bqp-standalone-preprints`, `Desktop/Projects`, `/home/`, `<token-prefix>`, `<token-prefix>`, `<token-prefix>`, `<token-prefix>`, `AKIA...`, `sk-...`, `antigravity`. **0 hits** across all 9 text files.
- `manuscript.pdf` (241,325 bytes, PDF 1.5):
  - Raw byte scan: **0** leak hits.
  - Exact-`/Length` zlib decompression: **76/76** FlateDecode streams decompressed cleanly (**693,045** decompressed bytes total, including both `/ObjStm` object streams and `/XRef`), scanned in ASCII, UTF-16BE, and UTF-16LE: **0** leak hits.
  - Embedded PDF `/Info` metadata (inside `/ObjStm`): `/Title` exact canonical match, `/Author` = `Daniel Fredriksen`, `/Creator` = `LaTeX with hyperref`, `/Producer` = `xdvipdfmx (0.1)`, `/CreationDate` = `D:20261212000000-00'00'` (matching `SOURCE_DATE_EPOCH=1797033600`), deterministic `/ID` = `<375d9909b37b632c23c7a4a637172f99>`, 15 `/Type /Page` objects, 19 `/URI` links (ORCID + 18 arXiv/DOI bibliography links, zero local paths).

### 5. Cross-File Metadata Harmony
- **Title:** Identical canonical string (`Exact-Phase Volterra-Dyson Collapse Across Clifford, Passive U(k), and Singularity-Free Spin(2k) Fermionic Systems, with Common-Disk Conformal Barriers and Gaussian Parity-Cycle Pfaffian Elimination`) across `manuscript.tex` (`pdftitle`), `manuscript.pdf` (`/Info /Title`), `README.md` H1, `CITATION.cff` (top-level & `preferred-citation`), `.zenodo.json`, and `verify.py` docstring, with matching LaTeX/Markdown math rendering in `manuscript.tex` `\title` and `lean-certification-plan.md`.
- **Author & Affiliation:** `Daniel Fredriksen` / `Fredriksen, Daniel` (`Quantyra Inc.`) harmonized across `manuscript.tex`, `manuscript.pdf`, `README.md`, `CITATION.cff`, `.zenodo.json`, and `LICENSE`.
- **ORCID:** `0009-0002-9123-7435` harmonized across `manuscript.tex`, `README.md`, `CITATION.cff` (both `authors` and `preferred-citation.authors`), and `.zenodo.json`.
- **License:** `CC BY 4.0` / `CC-BY-4.0` / `Creative Commons Attribution 4.0 International` harmonized across `LICENSE`, `README.md`, `CITATION.cff`, and `.zenodo.json`.
- **Version:** `0.9.0-draft` harmonized across `CITATION.cff` and `.zenodo.json`.
- **Date & Epoch:** `2026-12-12` (`CITATION.cff`, `.zenodo.json`), `December 12, 2026` (`manuscript.tex`), `SOURCE_DATE_EPOCH=1797033600` (`README.md`, UTC `2026-12-12T00:00:00Z`, matching PDF `/CreationDate`).
- **Bravyi 2005 Secs. IV–VI:** Consistently referenced across `manuscript.tex` (L156: Section V Theorem 1 + Sections IV and VI), `README.md` (L11: `Bravyi 2005 Secs. IV–VI`), `.zenodo.json` (L5: `Bravyi 2005 Secs. IV-VI`), and `lean-certification-plan.md` (L16: `Bravyi 2005 Secs. IV–VI`).
- **"strictly open" disclosure:** Present verbatim across `manuscript.tex` (Abstract L43 & Sec. 7 L305), `README.md` (L17), `CITATION.cff` (L2 & L24), and `.zenodo.json` (L5).
- **Non-Lean / non-peer-reviewed / AI-assisted disclosures:** Present across `manuscript.tex` (Abstract L43 & Sec. 7 L307), `README.md` (L19), `CITATION.cff` (L2 & L24), `.zenodo.json` (L5), and `lean-certification-plan.md` (L3: "Formal coverage is currently zero. Nothing in this repository is Lean-verified").
- **Informational note (non-blocking):** `.zenodo.json` lists 17 `related_identifiers` covering all 16 arXiv-backed references from `manuscript.tex` plus Lampert 2025's journal DOI `10.19086/da.145198`; Robledo 2009 is already linked via `10.48550/arXiv.0901.3213` (its journal DOI `10.1103/PhysRevC.79.021302` in `manuscript.tex` L390 is not duplicated, which is valid Zenodo metadata).

## Verification scope
- **Target package:** `<redacted-local-path>` (read-only audit; zero files modified inside repository).
- **Target commit:** `9a40d35c790a70f97f8abd91a7bf0601364a3228`.
- **Commands executed:**
  1. `git rev-parse HEAD`, `git status --short`, `git ls-files`, `git log -1 --stat`, SHA-256 hash of `manuscript.pdf` (pre- and post-audit).
  2. `python -u -B -W error verify.py` directly in the repository directory (Python `3.14.10`).
  3. Isolated temp-directory deterministic rebuild with `SOURCE_DATE_EPOCH=1797033600` and `<redacted-local-path> -X compile manuscript.tex --keep-logs` (Tectonic `0.17.0`), full log inspection, byte-for-byte comparison with tracked `manuscript.pdf`, and temp-directory deletion.
  4. Full byte-level UTF-8/BOM/CRLF/mojibake/leak audit across all 8 specified tracked text files plus `.gitattributes`, plus raw and exact-`/Length` zlib-decompressed stream (76/76 streams) ASCII/UTF-16 leak & metadata audit of `manuscript.pdf`.
  5. Automated and manual cross-file metadata, citation, label, and numerical parity audit across all tracked files.
