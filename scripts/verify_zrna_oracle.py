#!/usr/bin/env python3
"""Comprehensive oracle verification & throughput benchmark comparing `zrna`
against official ViennaRNA (`uv run --with ViennaRNA python3 scripts/verify_zrna_oracle.py`).

Tests >= 60 diverse RNAs (tRNAs, ribozymes, hairpins, special loops, internal loops,
bulges, multiloops, GC/AU/GU-rich, random 50-300 nt) across:
- `eval` (dangles 0/1/2, linear & circular, temperatures 20/37/50/65 C)
- `fold` (MFE exact dcal/mol match, dangles 0/1/2, --noLP, --noGU, --circ, temperatures)
- `fold -p --mea` (dG_ens, mfe_freq, diversity, centroid, MEA, max BPP error)
- `design` (target MFE exact match & ensemble defect)
- 1-thread & multi-thread throughput benchmark vs ViennaRNA
"""

from __future__ import annotations

import json
import math
import os
import pathlib
import random
import subprocess
import sys
import tempfile
import time

import RNA


REPO_ROOT = pathlib.Path(__file__).resolve().parent.parent
ZR_BIN = REPO_ROOT / "zig-out" / "bin" / "zrna"
_PAR_PATH: str | None = None


def run_zrna(args: list[str], stdin_text: str | None = None) -> tuple[str, float]:
    extra = ["--param-file", _PAR_PATH] if _PAR_PATH else []
    t0 = time.perf_counter()
    proc = subprocess.run(
        [str(ZR_BIN), *args, *extra],
        input=stdin_text,
        text=True,
        capture_output=True,
        check=True,
    )
    dt = time.perf_counter() - t0
    return proc.stdout, dt


def make_dataset() -> list[tuple[str, str]]:
    """Build >= 65 diverse RNA sequences (12-300 nt)."""
    seqs: list[tuple[str, str]] = [
        # Named biological / motif RNAs
        ("hairpin_tetra_uucg", "GGGCUUCGGCCC"),
        ("hairpin_tetra_gnra", "GCGCGAAAGCGC"),
        ("hairpin_triloop_caacg", "CCAACGG"),
        ("hairpin_triloop_guuac", "GGUUACC"),
        ("hairpin_hexaloop", "CCACAGUACUGG"),
        ("hairpin_bulge1", "GCGCAAACUUGCG"),
        ("hairpin_bulge4", "GCGCAAAACCCCGCG"),
        ("hairpin_int11", "GGAGCUUCGGCUCC"),
        ("hairpin_int12", "GGAGCGCUUCGGCUUCC"),
        ("hairpin_int22", "GGAAAGCGCUUCGGCUUAUCC"),
        ("hairpin_int23", "GGAAAGCGCUUCGGCUUUAUCC"),
        ("hairpin_long35", "GCG" + "A" * 35 + "CGC"),
        ("bulge_long32", "GCGCA" + "A" * 32 + "CGC"),
        ("int_long34", "GCG" + "A" * 17 + "GCUUCGGC" + "A" * 17 + "GCG"),
        ("multiloop_2branch", "CGCAAAGCGCAAAGCG"),
        ("multiloop_3branch", "GGGCCCAAACCCGGGUUUGGGAAACCCUUUGGGCCC"),
        ("trna_phe_yeast", "GCGGAUUUAGCUCAGUUGGGAGAGCGCCAGACUGAAGAUCUGGAGGUCCUGUGUUCGAUCCACAGAAUUCGCACCA"),
        ("trna_ala_yeast", "GGGCGUGUGGCGUAGUCGGUAGCGCGCUCCCUUAGCAUGGGAGAGGUCUCCGGUUCGAUUCCGGACUCGUCCACCA"),
        ("trna_gly_ecoli", "GCGGGAAUAGCUCAGUUGGUAGAGCACGACCUUGCCAAGGUCGGGGUCGCGAGUUCGAGUCUCGUUUCCCGCUCCA"),
        ("hammerhead_ribo", "GGGAGAGAGAAGUCAACCAGAGAAACACACGUUGUGGUACAUUACCUGGUAUCCCUCC"),
        ("u6_snrnp_frag", "GUGCUCGCUUCGGCAGCACAUAUACUAAAAUUGGAACGAUACAGAGAAGAUUAGCAUGGCCCCUGCGCAAGGAUGACA"),
        ("srp_helix8", "GGUCCCGGAGAAACAGGACCUAAGAGUGAAGCGGUUCUCCCCGAU"),
        ("hairpin_stem_gu", "GGGUGUGUGAAAACACACACCC"),
        ("au_rich_60", "AUAAUUAUAUUAUAUAAUUAUAUUAAUUAAUUAUAUAAUUAUUAAUAUUAUUAUAAUAAU"),
        ("gc_rich_60", "GCGCGCGGCGCGCGCCGGCGCGGCGCGCGCCCGGCGCGGCGCGCGGCGCGCGCCGGCGCG"),
        ("gu_rich_60", "GGUUGGUGGUUGGUUUGGGUUUGGUUGUGGUUUGGUUGGUGGUUUGGUGGUUUGGGUUGU"),
        ("alternating_ac_gu", "ACACACACGUGUGUGUGUACACACACGUGUGUGUGUACACACACGUGUGUGUGUACACAC"),
    ]

    rng = random.Random(20260401)
    # 20 uniform random RNAs across 50-150 nt
    for idx, length in enumerate([
        50, 52, 55, 60, 64, 68, 72, 76, 80, 84,
        88, 92, 96, 100, 110, 115, 120, 130, 140, 150,
    ]):
        s = "".join(rng.choice("ACGU") for _ in range(length))
        seqs.append((f"rand_unif_{idx+1}_{length}", s))

    # 10 longer random RNAs 160-300 nt
    for idx, length in enumerate([160, 175, 190, 200, 220, 240, 250, 270, 285, 300]):
        s = "".join(rng.choice("ACGU") for _ in range(length))
        seqs.append((f"rand_long_{idx+1}_{length}", s))

    # 6 GC-biased and 6 AU/GU-biased RNAs (70-180 nt)
    for idx, length in enumerate([70, 90, 110, 130, 150, 180]):
        s = "".join(rng.choices("ACGU", weights=[15, 35, 35, 15])[0] for _ in range(length))
        seqs.append((f"gc_bias_{idx+1}_{length}", s))
    for idx, length in enumerate([70, 90, 110, 130, 150, 180]):
        s = "".join(rng.choices("ACGU", weights=[30, 10, 20, 40])[0] for _ in range(length))
        seqs.append((f"au_gu_bias_{idx+1}_{length}", s))

    return seqs


def test_eval(seqs: list[tuple[str, str]]) -> dict:
    print("=== [1] Eval Parity (dangles 0/1/2, linear/circ, T=20/37/50/65) ===")
    mismatches = []
    total = 0
    for d in (0, 1, 2):
        for circ in (0, 1):
            for temp in (37.0, 20.0, 50.0, 65.0):
                if (d != 2 or circ != 0) and temp != 37.0:
                    continue
                md = RNA.md()
                md.dangles = d
                md.circ = circ
                md.temperature = temp
                subset = seqs[:25] if (d != 2 or circ != 0 or temp != 37.0) else seqs
                for sid, seq in subset:
                    fc = RNA.fold_compound(seq, md)
                    ss, ref_mfe = fc.mfe()
                    ref_dcal = round(fc.eval_structure(ss) * 100)
                    args = ["eval", seq, ss, "-d", str(d), "-T", str(temp), "--json"]
                    if circ:
                        args.append("--circ")
                    out, _ = run_zrna(args)
                    got_dcal = json.loads(out)["energy_dcal"]
                    total += 1
                    if got_dcal != ref_dcal:
                        mismatches.append((sid, d, circ, temp, ref_dcal, got_dcal, ss))
    print(f"  eval checked={total}, exact={total - len(mismatches)}, mismatches={len(mismatches)}")
    for m in mismatches[:10]:
        print(f"    MISMATCH {m[0]} d={m[1]} circ={m[2]} T={m[3]}: ref={m[4]} got={m[5]} ss={m[6]}")
    return {"total": total, "mismatches": len(mismatches)}


def test_fold_and_pf(seqs: list[tuple[str, str]]) -> dict:
    print("=== [2] Fold MFE Parity (default d=2, T=37, batch) ===")
    fasta = "".join(f">{sid}\n{seq}\n" for sid, seq in seqs)
    with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as tf:
        tf.write(fasta)
        fa_path = tf.name

    try:
        out, dt_z_mfe = run_zrna(["fold", "-i", fa_path, "-j", "1", "--json"])
        z_rows = [json.loads(line) for line in out.splitlines() if line.strip()]
        mfe_mm = []
        for (sid, seq), row in zip(seqs, z_rows):
            md = RNA.md()
            md.dangles = 2
            fc = RNA.fold_compound(seq, md)
            ref_ss, ref_mfe = fc.mfe()
            ref_dcal = round(ref_mfe * 100)
            if row["mfe_dcal"] != ref_dcal:
                mfe_mm.append((sid, len(seq), ref_dcal, row["mfe_dcal"], ref_ss, row["structure"]))
        print(f"  MFE (d=2, T=37): {len(seqs)-len(mfe_mm)}/{len(seqs)} exact (0 dcal diff), mismatches={len(mfe_mm)}")
        for m in mfe_mm[:10]:
            print(f"    MISMATCH {m[0]} (L={m[1]}): ref={m[2]} got={m[3]}")
            print(f"      ref: {m[4]}")
            print(f"      got: {m[5]}")

        # Verify fold variants on first 30 sequences
        print("=== [3] Fold Variants (d=0, d=1, --noLP, --noGU, --circ, T=20/50/65) ===")
        var_results = {}
        variants = [
            ("d0", ["-d", "0"], dict(dangles=0)),
            ("d1", ["-d", "1"], dict(dangles=1)),
            ("noLP", ["--noLP"], dict(noLP=1)),
            ("noGU", ["--noGU"], dict(noGU=1)),
            ("circ", ["--circ"], dict(circ=1)),
            ("T20", ["-T", "20"], dict(temperature=20.0)),
            ("T50", ["-T", "50"], dict(temperature=50.0)),
            ("T65", ["-T", "65"], dict(temperature=65.0)),
        ]
        sub = seqs[:30]
        sub_fasta = "".join(f">{sid}\n{seq}\n" for sid, seq in sub)
        with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as tf2:
            tf2.write(sub_fasta)
            sub_path = tf2.name
        try:
            for name, zflags, mdkw in variants:
                out_v, _ = run_zrna(["fold", "-i", sub_path, "-j", "1", "--json", *zflags])
                rows_v = [json.loads(line) for line in out_v.splitlines() if line.strip()]
                mm = []
                for (sid, seq), row in zip(sub, rows_v):
                    md = RNA.md()
                    for k, v in mdkw.items():
                        setattr(md, k, v)
                    fc = RNA.fold_compound(seq, md)
                    ref_ss, ref_mfe = fc.mfe()
                    ref_dcal = round(ref_mfe * 100)
                    if row["mfe_dcal"] != ref_dcal:
                        mm.append((sid, ref_dcal, row["mfe_dcal"]))
                var_results[name] = len(mm)
                status = "OK" if not mm else f"MISMATCH={len(mm)} e.g. {mm[:3]}"
                print(f"  variant {name:6s}: {len(sub)-len(mm)}/{len(sub)} exact  ({status})")
        finally:
            os.unlink(sub_path)

        # Partition function parity (all seqs <= 200 nt for fast oracle run, plus sample 250/300 nt)
        print("=== [4] Partition Function Parity (dG_ens, diversity, freq, centroid, MEA, BPP) ===")
        pf_seqs = [x for x in seqs if len(x[1]) <= 200] + [x for x in seqs if len(x[1]) in (250, 300)]
        pf_fasta = "".join(f">{sid}\n{seq}\n" for sid, seq in pf_seqs)
        with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as tf3:
            tf3.write(pf_fasta)
            pf_path = tf3.name
        try:
            out_pf, _ = run_zrna(["fold", "-i", pf_path, "-p", "--mea", "-j", "4", "--json"])
            pf_rows = [json.loads(line) for line in out_pf.splitlines() if line.strip()]
            max_dg_diff = 0.0
            max_div_diff = 0.0
            max_freq_diff = 0.0
            dg_over_001 = []
            cent_match = 0
            mea_match = 0
            for (sid, seq), row in zip(pf_seqs, pf_rows):
                md = RNA.md()
                md.dangles = 2
                fc = RNA.fold_compound(seq, md)
                fc.exp_params_rescale(row["mfe_dcal"] / 100.0)
                _, ref_ens = fc.pf()
                ref_div = fc.mean_bp_distance()
                ref_cent, ref_cdist = fc.centroid()
                ref_mea, ref_mea_val = fc.MEA()
                dg_diff = abs(row["dg_ens_kcal"] - ref_ens)
                div_diff = abs(row["diversity"] - ref_div)
                ref_freq = math.exp((ref_ens - row["mfe_dcal"] / 100.0) / ((37.0 + 273.15) * 1.98717 / 1000.0))
                freq_diff = abs(row["mfe_freq"] - ref_freq)
                if dg_diff > max_dg_diff:
                    max_dg_diff = dg_diff
                if div_diff > max_div_diff:
                    max_div_diff = div_diff
                if freq_diff > max_freq_diff:
                    max_freq_diff = freq_diff
                if dg_diff >= 0.01:
                    dg_over_001.append((sid, len(seq), ref_ens, row["dg_ens_kcal"], dg_diff))
                if row["centroid"] == ref_cent:
                    cent_match += 1
                if row["mea"] == ref_mea:
                    mea_match += 1
            print(
                f"  PF ({len(pf_seqs)} seqs): max |ΔdG_ens|={max_dg_diff:.6f} kcal/mol "
                f"(>=0.01: {len(dg_over_001)}), max |Δdiv|={max_div_diff:.4f}, "
                f"max |Δfreq|={max_freq_diff:.6f}, centroid_exact={cent_match}/{len(pf_seqs)}, "
                f"MEA_exact={mea_match}/{len(pf_seqs)}"
            )
            for item in dg_over_001[:10]:
                print(f"    PF DIFF {item[0]} (L={item[1]}): ref={item[2]:.6f} got={item[3]:.6f} diff={item[4]:.6f}")

            # Check BPP matrix elementwise on tRNA-Phe (76 nt) and multiloop
            max_bpp_diff = 0.0
            for sid, seq in [("trna_phe_yeast", dict(seqs)["trna_phe_yeast"]), ("multiloop_3branch", dict(seqs)["multiloop_3branch"])]:
                with tempfile.NamedTemporaryFile(suffix=".bpp", delete=False) as bf:
                    bpp_path = bf.name
                try:
                    run_zrna(["fold", seq, "-p", "--bpp", bpp_path, "--json"])
                    z_bpp = {}
                    with open(bpp_path) as f:
                        for line in f:
                            a, b, p = line.split()
                            z_bpp[(int(a), int(b))] = float(p)
                    fc = RNA.fold_compound(seq)
                    fc.pf()
                    ref_bpp = fc.bpp()
                    n = len(seq)
                    loc_max = 0.0
                    for i in range(1, n + 1):
                        for j in range(i + 1, n + 1):
                            diff = abs(z_bpp.get((i, j), 0.0) - ref_bpp[i][j])
                            if diff > loc_max:
                                loc_max = diff
                    print(f"  BPP max abs diff ({sid}, L={n}): {loc_max:.2e}")
                    if loc_max > max_bpp_diff:
                        max_bpp_diff = loc_max
                finally:
                    if os.path.exists(bpp_path):
                        os.unlink(bpp_path)
        finally:
            os.unlink(pf_path)

        return {
            "mfe_exact": len(seqs) - len(mfe_mm),
            "mfe_total": len(seqs),
            "variants": var_results,
            "pf_count": len(pf_seqs),
            "max_dg_diff": max_dg_diff,
            "dg_over_001": len(dg_over_001),
            "max_div_diff": max_div_diff,
            "max_bpp_diff": max_bpp_diff,
            "cent_match": cent_match,
            "mea_match": mea_match,
        }
    finally:
        os.unlink(fa_path)


def test_design() -> dict:
    print("=== [5] Inverse Design ===")
    targets = [
        ("hairpin_12", "((((....))))"),
        ("stem_bulge", "(((..(((...))))))" if False else "(((..((...)))))"),
        ("int_loop", "((((..(((...)))..))))"),
        ("two_hairpin", "((((...))))...((((...))))"),
        ("multiloop", "((((.(((...))).(((...))).))))"),
        ("trna_clover", "(((((((..((((........)))).(((((.......))))).....(((((.......))))))))))))...."),
    ]
    exact = 0
    for name, tgt in targets:
        out, dt = run_zrna(["design", "--target", tgt, "--seed", "42", "--max-steps", "1000", "--json"])
        row = json.loads(out)
        if row["exact_match"]:
            exact += 1
        print(
            f"  {name:14s} (L={len(tgt):2d}): exact={str(row['exact_match']):5s} "
            f"dist={row['mfe_dist']} defect={row['defect']:.4f} steps={row['steps']:3d} "
            f"mfe={row['mfe_kcal']:6.2f} ({dt*1000:.1f} ms)"
        )
    return {"exact": exact, "total": len(targets)}


def run_benchmark(seqs: list[tuple[str, str]]) -> None:
    print("=== [6] Throughput Benchmark (60 RNAs, 50-150 nt x 2 = 120 seqs) ===")
    bench_pool = [x for x in seqs if 50 <= len(x[1]) <= 150]
    bench = [(f"{sid}_r{r}", seq) for r in range(2) for sid, seq in bench_pool]
    total_nt = sum(len(s) for _, s in bench)
    with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as tf:
        tf.write("".join(f">{sid}\n{seq}\n" for sid, seq in bench))
        fa_path = tf.name

    try:
        # ViennaRNA MFE (1t warm API)
        t0 = time.perf_counter()
        for _, s in bench:
            RNA.fold(s)
        dt_v_mfe = (time.perf_counter() - t0) * 1000.0

        # ViennaRNA PF (1t warm API)
        t0 = time.perf_counter()
        for _, s in bench:
            fc = RNA.fold_compound(s)
            fc.pf()
        dt_v_pf = (time.perf_counter() - t0) * 1000.0

        # zrna MFE (1t & 8t CLI end-to-end incl. FASTA parse + JSON)
        _, dt_z1_mfe = run_zrna(["fold", "-i", fa_path, "-j", "1", "--json"])
        _, dt_z8_mfe = run_zrna(["fold", "-i", fa_path, "-j", "8", "--json"])
        _, dt_z1_pf = run_zrna(["fold", "-i", fa_path, "-p", "-j", "1", "--json"])
        _, dt_z8_pf = run_zrna(["fold", "-i", fa_path, "-p", "-j", "8", "--json"])

        print(f"  workload: {len(bench)} seqs, {total_nt} total nt (avg {total_nt/len(bench):.1f} nt)")
        print(f"  MFE  ViennaRNA 1t (warm API): {dt_v_mfe:8.2f} ms ({len(bench)/(dt_v_mfe/1000):.1f} seq/s)")
        print(f"  MFE  zrna      1t (CLI+JSON): {dt_z1_mfe*1000:8.2f} ms ({len(bench)/dt_z1_mfe:.1f} seq/s) [{dt_v_mfe/(dt_z1_mfe*1000):.2f}x]")
        print(f"  MFE  zrna      8t (CLI+JSON): {dt_z8_mfe*1000:8.2f} ms ({len(bench)/dt_z8_mfe:.1f} seq/s) [{dt_v_mfe/(dt_z8_mfe*1000):.2f}x]")
        print(f"  PF   ViennaRNA 1t (warm API): {dt_v_pf:8.2f} ms ({len(bench)/(dt_v_pf/1000):.1f} seq/s)")
        print(f"  PF   zrna      1t (CLI+JSON): {dt_z1_pf*1000:8.2f} ms ({len(bench)/dt_z1_pf:.1f} seq/s) [{dt_v_pf/(dt_z1_pf*1000):.2f}x]")
        print(f"  PF   zrna      8t (CLI+JSON): {dt_z8_pf*1000:8.2f} ms ({len(bench)/dt_z8_pf:.1f} seq/s) [{dt_v_pf/(dt_z8_pf*1000):.2f}x]")
    finally:
        os.unlink(fa_path)


def main() -> int:
    global _PAR_PATH
    if not ZR_BIN.exists():
        print(f"Missing binary: {ZR_BIN}", file=sys.stderr)
        return 2
    print(f"ViennaRNA version: {RNA.__version__}")
    with tempfile.NamedTemporaryFile("w", suffix=".par", delete=False) as pf_tmp:
        pf_tmp.write(RNA.parameter_set_rna_turner2004)
        _PAR_PATH = pf_tmp.name
    try:
        seqs = make_dataset()
        print(f"Dataset: {len(seqs)} diverse RNAs ({min(len(s) for _, s in seqs)}-{max(len(s) for _, s in seqs)} nt)")
        r_eval = test_eval(seqs)
        r_fold = test_fold_and_pf(seqs)
        r_des = test_design()
        run_benchmark(seqs)
    finally:
        if _PAR_PATH and os.path.exists(_PAR_PATH):
            os.unlink(_PAR_PATH)
        _PAR_PATH = None

    ok = (
        r_eval["mismatches"] == 0
        and r_fold["mfe_exact"] == r_fold["mfe_total"]
        and all(v == 0 for v in r_fold["variants"].values())
        and r_fold["dg_over_001"] == 0
        and r_des["exact"] == r_des["total"]
    )
    print(f"\nOVERALL: {'PASS' if ok else 'NEEDS ATTENTION'}")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
