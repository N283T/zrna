# Third-Party Notices & License Separation

## `zrna` Source Code & Formal Proofs

All Zig source files (`src/par_parser.zig`, `src/params.zig`, `src/eval.zig`,
`src/mfe.zig`, `src/pf.zig`, `src/design.zig`, `src/main.zig`, `src/root.zig`),
helper scripts (`scripts/`), and Lean 4 proofs (`proofs/RnaDpSoundness.lean`) are
**clean-room implementations** licensed under the **MIT License** (see
[`LICENSE`](LICENSE)). No C or Python source code and **no thermodynamic
parameter tables** from ViennaRNA are bundled in this repository.

## Runtime Parameter Files (`.par`, Not Bundled)

`zrna` loads any RNAfold parameter file v2.0 (`.par`) at runtime via
`--param-file <path>`, `ZRNA_PARAM_FILE`, or `~/.cache/zrna/rna_turner2004.par`.
Offline unit tests use a small deterministic synthetic toy model defined in
`src/par_parser.zig` (`initSyntheticTestTable`).

Users who supply external `.par` files (such as Turner 2004 from ViennaRNA or
NNDB, Turner 1999, or Andronescu 2007 parameter sets) remain responsible for
following the license terms of the parameter file they supply.

## Algorithms & Scientific References

- Turner & Mathews (2010), "NNDB: the nearest neighbor parameter database for
  predicting stability of nucleic acid secondary structure", *Nucleic Acids
  Research* 38(Database issue):D280–D282; Mathews et al. (2004), *PNAS*
  101(19):7287–7292.
- Zuker & Stiegler (1981), *Nucleic Acids Research* 9(1):133–148 (MFE DP).
- McCaskill (1990), *Biopolymers* 29(6–7):1105–1119 (partition function).
- Do, Woods, & Batzoglou (2006), *Bioinformatics* 22(14):e90–e98 (MEA).
- Ding, Chan, & Lawrence (2005), *RNA* 11(8):1157–1166 (centroid structure).
- Lorenz et al. (2011), "ViennaRNA Package 2.0", *Algorithms for Molecular
  Biology* 6:26. (Used strictly as a black-box verification oracle via
  `uv run --with ViennaRNA` in `scripts/verify_zrna_oracle.py`; not a runtime or
  link-time dependency.)

## Dependencies

- [`N283T/zbiokit-commons`](https://github.com/N283T/zbiokit-commons) (`v0.11.2`,
  MIT License) — FASTA parsing, transparent decompression (`.gz`/`.zst`/`.lz4`),
  and thread-pool helpers.
