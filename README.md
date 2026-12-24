# zrna

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25599967.svg)](https://doi.org/10.5281/zenodo.25599967)

Pure-Zig (`0.17.1`) **Turner 2004 / ViennaRNA-compatible RNA secondary structure folding, energy evaluation, McCaskill partition function, MEA, and inverse design engine**, with **pure Lean 4 formal verification** of core DP invariants.

Zero Python or C runtime dependencies. Supports FASTA, plain text, stdin, and transparent `.gz`/`.zst`/`.lz4` input via [`zbiokit-commons`](https://github.com/N283T/zbiokit-commons).

## Features

- **Runtime `.par` Thermodynamics (`src/params.zig`, `src/par_parser.zig`)**:
  - Clean-room parser for any RNAfold parameter file v2.0 (`.par`, supplied via `--param-file <path.par>`, `ZRNA_PARAM_FILE`, or `~/.cache/zrna/rna_turner2004.par`). **No ViennaRNA parameter tables are bundled.**
  - Integer `dcal/mol` (`0.01 kcal/mol`) nearest-neighbor free energies and enthalpies: hairpin initiation, terminal mismatches, special tri-/tetra-/hexaloops, stacking, bulges, `1×1` / `1×2` / `2×2` / `1×n` / `2×3` / generic internal loops + Ninio asymmetry, multiloop `(a, b, c)`, exterior loops, dangling ends (`-d 0|1|2`), temperature scaling (`-T`), `--noLP`, `--noGU`, and circular RNA (`--circ`).
- **Zuker MFE (`src/mfe.zig`)**: Exact `O(n^3)` DP with internal-loop lower-bound pruning, exact `--noLP` via `c_nolp` stacked-pair tracking, and exact crossing-free dot-bracket traceback.
- **Energy Evaluation (`src/eval.zig`)**: Exact Turner 2004 free energy of `(seq, dot-bracket)` in `dcal/mol`, including circular RNAs and exact `dangles=1` linear/cyclic conflict-resolution DP.
- **McCaskill Partition Function & MEA (`src/pf.zig`)**: Scaled inside-outside partition function (`pf_scale`), ensemble free energy `ΔG_ens`, MFE frequency, diversity (`mean_bp_distance`), centroid structure (`p_{i,j} > 0.5`), Maximum Expected Accuracy (`--mea`, `--gamma`), and base-pair probability matrix (`--bpp`).
- **Inverse Folding (`src/design.zig`)**: Deterministic simulated annealing / targeted local search with restarts minimizing MFE base-pair distance and Normalized Ensemble Defect (NED).
- **Multi-Threaded Batch Mode (`src/main.zig`)**: Parallel batch folding over FASTA/plain/stdin and compressed files (`-j/--threads N`), emitting deterministic input-ordered text or JSONL (`--json`).

## Build & Verify

```sh
zig fmt --check src/ build.zig
zig build test --summary all
zig build -Dtarget=x86_64-linux-gnu
zig build -Doptimize=ReleaseFast
lean proofs/RnaDpSoundness.lean
```

## CLI Usage

```sh
# Supply any RNAfold v2.0 .par file via --param-file, ZRNA_PARAM_FILE, or ~/.cache/zrna/rna_turner2004.par
export ZRNA_PARAM_FILE=/path/to/rna_turner2004.par

# MFE folding (single sequence or compressed FASTA batch)
zrna fold GCGCAAAAGCGC
zrna fold -i transcripts.fa.gz -j 8 --json

# Partition function, diversity, centroid, MEA, and BPP matrix
zrna fold GCGCAAAAGCGC -p --mea --gamma 1.0 --bpp pairs.tsv --json

# Thermodynamic options
zrna fold <SEQ> -T 50 -d 0 --noLP --noGU --circ

# Exact free energy evaluation (dcal/mol)
zrna eval GCGCAAAAGCGC "((((....))))" -d 2 -T 37 --json

# Inverse RNA design
zrna design --target "((((....))))" --mode defect --max-steps 1000 --seed 42 --json
```

## Lean 4 Formal Verification (`proofs/RnaDpSoundness.lean`)

Pure Lean 4.36.0 (**zero Mathlib**, **zero `sorry`**, **zero custom `axiom`s**, compiles in `0.35 s`):

- `zuker_deriv_sound` / `zuker_deriv_unique_pairing`: every structure derived by the Zuker DP grammar (hairpin, internal/bulge/stack, bifurcation, weakening) is pairwise non-crossing, endpoint-disjoint, and contained in its interval `[lo, hi]`.
- `internal_loop_pruning_exact` / `prune_step_exact`: skipping internal-loop candidates `(p, q)` where `lb(i,j,p,q) + C(p,q) >= best` leaves the exact minimum energy unchanged over any candidate list.
- `lse_pair_shift_invariant` / `lse_list_shift_invariant`: log-sum-exp shift invariance over an abstract `ExpAlgebra` interface.
- `boltzmann_prob_shift_invariant` / `mccaskill_bpp_scale_invariant` / `mccaskill_per_base_bpp_invariant`: McCaskill per-base `pf_scale` scaling (`s^L * s^(n-L) = s^n`) leaves exact base-pair probabilities `p_{i,j}` invariant.

## Oracle Parity vs ViennaRNA 2.8.0

Reproduce via:

```sh
uv run --with ViennaRNA python3 scripts/verify_zrna_oracle.py
```

Dataset: **69 diverse RNAs** (`7–300 nt`: tRNA-Phe, tRNA-Ala, tRNA-Gly, hammerhead ribozyme, U6 snRNP, SRP helix 8, special tri-/tetra-/hexaloops, `1×1`/`1×2`/`2×2`/`2×3` & `>30 nt` loops, bulges, multiloops, GC-/AU-/GU-rich, and uniform random `50–300 nt`).

| Check | Cases | Result |
| --- | ---: | --- |
| `eval` (`d=0/1/2`, linear & circ, `T=20/37/50/65°C`) | 269 | **269/269 exact** (`0 dcal/mol` diff) |
| `fold` MFE (`d=2, T=37°C`) | 69 | **69/69 exact** (`0 dcal/mol` diff) |
| `fold` variants (`d0`, `d1`, `--noLP`, `--noGU`, `--circ`, `T=20/50/65°C`) | 30 each (240 total) | **240/240 exact** (`0 dcal/mol` diff) |
| `fold -p` `ΔG_ens` (up to `300 nt`) | 65 | max `\|Δ\| = 0.004790 kcal/mol` (**0** `>= 0.01 kcal/mol`) |
| `fold -p` centroid & MEA (`gamma=1.0`) | 65 | **65/65** exact centroid, **65/65** exact MEA |
| BPP matrix (`trna_phe_yeast` L=76, `multiloop_3branch` L=36) | all pairs | max `\|Δp\| = 9.95e-7` (L=76), `9.75e-7` (L=36) |
| `design` (seed `42`, `max-steps=1000`, 6 motifs incl. tRNA cloverleaf) | 6 | **5/6 exact** (`multiloop` `dist=1` at seed `42`; exact on seeds `7`, `99`) |

## Throughput Benchmark (Apple M5 Ultra, `ReleaseFast`, `arm64`)

Workload: **78 sequences** (`50–150 nt`, `7,012` total nt, avg `89.9 nt`). ViennaRNA timings are warm in-process Python API calls; `zrna` timings are end-to-end CLI process invocations including FASTA parsing and JSONL serialization.

| Mode | Engine | Time (ms) | Throughput (seq/s) | Speedup vs ViennaRNA 1t |
| --- | --- | ---: | ---: | ---: |
| MFE | ViennaRNA 2.8.0 (1t, warm API) | 210.01 | 371.4 | 1.00× |
| MFE | `zrna` (1t, CLI+JSON) | 133.68 | 583.5 | **1.57×** |
| MFE | `zrna` (8t, CLI+JSON) | 29.45 | 2,648.7 | **7.13×** |
| PF | ViennaRNA 2.8.0 (1t, warm API) | 367.96 | 212.0 | 1.00× |
| PF | `zrna` (1t, CLI+JSON) | 441.00 | 176.9 | 0.83× |
| PF | `zrna` (8t, CLI+JSON) | 86.23 | 904.6 | **4.27×** |

## Honest Caveats

- **PF boundary dangle discrepancy vs ViennaRNA 2.8.0 `fc.pf()`**: On `CGGGCAAAGCC` (where a closing pair sits at `j = n - 1` with a 5' neighbor `i > 0` and no 3' neighbor), `zrna fold -p` matches ViennaRNA's own `fc.eval_structure` / `fc.subopt` Boltzmann sum exactly (`-1.509807 kcal/mol`), whereas `ViennaRNA 2.8.0` `fc.pf()` reports `-1.522116 kcal/mol` (`0.012309` difference). The `0.004790 kcal/mol` difference on `hammerhead_ribo` arises from the same boundary-dangle behavior (`dangles=0` agrees to `0.000001 kcal/mol`, diversity `12.5390` vs `12.5390`).
- **PF `dangles=1`**: Like ViennaRNA's `vrna_pf`, `zrna fold -p` falls back to `dangles=2` inside the partition function while `zrna fold` and `zrna eval` implement exact `dangles=1`.
- **Single-thread PF**: `zrna`'s reverse-mode outside pass recomputes internal-loop energies and is `0.83×` of ViennaRNA's C API on 1 thread, scaling to `4.27×` on 8 threads.
- **Inverse design**: Stochastic local search with restarts is not guaranteed to converge in one seed on every motif (e.g., `multiloop` stops at `dist=1` with seed `42` and hits `exact=true` with seeds `7` and `99`).
- **Circular `dangles=1` multiloops**: `eval` implements the exact 4-state cyclic DP for `dangles=1`; `fold --circ -d 1` matches `30/30` on the benchmark suite, though extreme cyclic wrap-around `dangles=1` multiloops may benefit from future rotated-cut handling.
- **Lean 4 scope**: `ExpAlgebra` abstracts the real exponential/logarithm field laws so the proof requires zero Mathlib dependencies and zero global axioms; integer overflow / IEEE-754 rounding are not modeled in Lean.

## Parameters, License & Attribution

`zrna`'s clean-room Zig source code and Lean 4 proofs are licensed under the **MIT License** ([`LICENSE`](LICENSE)). No ViennaRNA parameter tables are bundled in this repository; users supply any RNAfold v2.0 `.par` file at runtime (`--param-file`, `ZRNA_PARAM_FILE`, or `~/.cache/zrna/rna_turner2004.par`). See [`THIRD_PARTY_NOTICES.md`](THIRD_PARTY_NOTICES.md) for full details and references.
