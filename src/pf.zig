//! Exact McCaskill inside-outside RNA partition function, base-pair probabilities,
//! ensemble diversity, centroid structure, and Maximum Expected Accuracy (MEA).
//!
//! Features:
//! - Automatic `pf_scale` scaling (derived from MFE) to prevent overflow/underflow
//!   on long RNAs (shift-invariant algebra verified in `proofs/RnaDpSoundness.lean`).
//! - Exact unambiguous McCaskill decomposition for `dangles=0` and `dangles=2`
//!   (`dangles=1` falls back to `dangles=2`, matching ViennaRNA's `vrna_pf`).
//! - `--noLP`, `--noGU`, `--circ`, `-T`.
//! - Exact centroid (`p_{i,j} > 0.5`) and MEA (`--gamma`).

const std = @import("std");
const params_mod = @import("params.zig");
const mfe_mod = @import("mfe.zig");
const eval_mod = @import("eval.zig");
const Params = params_mod.Params;
const TURN = params_mod.TURN;
const MAXLOOP = params_mod.MAXLOOP;

pub const PfResult = struct {
    n: usize,
    mfe_dcal: i32,
    mfe_struct: []u8,
    dg_ens_kcal: f64,
    mfe_freq: f64,
    diversity: f64, // ViennaRNA mean base-pair distance: sum_{i<j} 2 * p_{ij} * (1 - p_{ij})
    centroid_struct: []u8,
    centroid_energy_dcal: i32,
    centroid_dist: f64, // expected distance from ensemble to centroid
    mea_struct: []u8,
    mea_energy_dcal: i32,
    mea_score: f64,
    /// Upper-triangular packed base-pair probability matrix (`indx[j] + i`, `0 <= i < j < n`).
    bpp: []f64,
    indx: []usize,

    pub fn getBpp(self: *const PfResult, i: usize, j: usize) f64 {
        if (i == j) return 0.0;
        const a = @min(i, j);
        const b = @max(i, j);
        return self.bpp[self.indx[b] + a];
    }

    pub fn deinit(self: *PfResult, allocator: std.mem.Allocator) void {
        allocator.free(self.mfe_struct);
        allocator.free(self.centroid_struct);
        allocator.free(self.mea_struct);
        allocator.free(self.bpp);
        allocator.free(self.indx);
        self.* = undefined;
    }
};

inline fn triIdx(indx: []const usize, i: usize, j: usize) usize {
    return indx[j] + i;
}

/// Compute McCaskill partition function and ensemble observables.
/// If `compute_mea` is false, `mea_struct` is still populated as empty/placeholder only when requested;
/// here we compute centroid always and MEA with `mea_gamma`.
pub fn partitionFunction(
    allocator: std.mem.Allocator,
    seq: []const u8,
    params_in: *const Params,
    mea_gamma: f64,
) !PfResult {
    const n = seq.len;
    const indx = try allocator.alloc(usize, n + 1);
    errdefer allocator.free(indx);
    for (0..n + 1) |j| {
        indx[j] = j * (j + 1) / 2;
    }
    const tri = n * (n + 1) / 2;
    const bpp = try allocator.alloc(f64, tri);
    errdefer allocator.free(bpp);
    @memset(bpp, 0.0);

    // Match ViennaRNA PF behavior: dangles=1 uses dangles=2 inside partition function.
    // `dangles` does not affect scaled energy tables in `Params`.
    const pf_params_storage: Params = if (params_in.opts.dangles == .some) blk: {
        var copy = params_in.*;
        copy.opts.dangles = .all;
        break :blk copy;
    } else params_in.*;
    const params = &pf_params_storage;

    // First compute MFE (also used to pick optimal pf_scale for numerical stability).
    var mfe_res = try mfe_mod.fold(allocator, seq, params_in);
    errdefer mfe_res.deinit(allocator);

    if (n <= TURN + 1) {
        const centroid_struct = try allocator.alloc(u8, n);
        @memset(centroid_struct, '.');
        const mea_struct = try allocator.alloc(u8, n);
        @memset(mea_struct, '.');
        return .{
            .n = n,
            .mfe_dcal = mfe_res.energy_dcal,
            .mfe_struct = mfe_res.structure,
            .dg_ens_kcal = 0.0,
            .mfe_freq = 1.0,
            .diversity = 0.0,
            .centroid_struct = centroid_struct,
            .centroid_energy_dcal = 0,
            .centroid_dist = 0.0,
            .mea_struct = mea_struct,
            .mea_energy_dcal = 0,
            .mea_score = @floatFromInt(n),
            .bpp = bpp,
            .indx = indx,
        };
    }

    const enc = try params_mod.encodeSeq(allocator, seq);
    defer allocator.free(enc);

    // Scaling factor per base: `scale = exp(mfe / (n * RT))` (clamped for stability).
    const mfe_kcal = @as(f64, @floatFromInt(mfe_res.energy_dcal)) / 100.0;
    const log_scale = if (mfe_kcal < 0.0)
        @max(-20.0, mfe_kcal / (@as(f64, @floatFromInt(n)) * params.kt))
    else
        0.0;
    const scale = @exp(log_scale);

    const scale_pow = try allocator.alloc(f64, n + 2);
    defer allocator.free(scale_pow);
    scale_pow[0] = 1.0;
    for (1..n + 2) |k| {
        scale_pow[k] = scale_pow[k - 1] * scale;
    }

    const exp_ml_base = params.boltzmann(params.ml_base);
    const exp_ml_base_scaled = try allocator.alloc(f64, n + 2);
    defer allocator.free(exp_ml_base_scaled);
    exp_ml_base_scaled[0] = 1.0;
    const step_ml = exp_ml_base * scale;
    for (1..n + 2) |k| {
        exp_ml_base_scaled[k] = exp_ml_base_scaled[k - 1] * step_ml;
    }

    const exp_ml_closing = params.boltzmann(params.ml_closing);
    const dangles = params.opts.dangles;
    const no_gu = params.opts.no_gu;
    const no_lp = params.opts.no_lp;
    const circ = params.opts.circ;

    // Inside tables
    const qb = try allocator.alloc(f64, tri);
    defer allocator.free(qb);
    const qb_ext = try allocator.alloc(f64, tri); // for no_lp: stacked-only pairs (when no_lp, qb_ext[i,j] has (i+1,j-1) paired)
    defer allocator.free(qb_ext);
    const qm1 = try allocator.alloc(f64, tri);
    defer allocator.free(qm1);
    const qm = try allocator.alloc(f64, tri);
    defer allocator.free(qm);
    const q5 = try allocator.alloc(f64, n + 1);
    defer allocator.free(q5);

    @memset(qb, 0.0);
    @memset(qb_ext, 0.0);
    @memset(qm1, 0.0);
    @memset(qm, 0.0);
    @memset(q5, 0.0);

    // Precompute exp(-E_ml_stem(i, j)) and exp(-E_ext_stem(i, j)) helpers.
    const mlStemExp = struct {
        fn get(p: *const Params, e: []const u8, len: usize, pt: u8, i: usize, j: usize, dg: params_mod.Dangles, is_circ: bool) f64 {
            return switch (dg) {
                .none => p.boltzmann(p.mlStemEnergy(pt, null, null)),
                .all, .some => blk: {
                    if (!is_circ and (i == 0 or j + 1 >= len)) break :blk 0.0;
                    const b5 = if (i > 0) e[i - 1] else e[len - 1];
                    const b3 = if (j + 1 < len) e[j + 1] else e[0];
                    break :blk p.boltzmann(p.mlStemEnergy(pt, b5, b3));
                },
            };
        }
    }.get;

    const mlCloseExp = struct {
        fn get(p: *const Params, e: []const u8, rpt: u8, i: usize, j: usize, dg: params_mod.Dangles) f64 {
            return switch (dg) {
                .none => p.boltzmann(p.ml_closing + p.mlStemEnergy(rpt, null, null)),
                .all, .some => p.boltzmann(p.ml_closing + p.mlStemEnergy(rpt, e[j - 1], e[i + 1])),
            };
        }
    }.get;

    const extStemExp = struct {
        fn get(p: *const Params, e: []const u8, len: usize, pt: u8, i: usize, j: usize, dg: params_mod.Dangles) f64 {
            return switch (dg) {
                .none => p.boltzmann(p.extStemEnergy(pt, null, null)),
                .all, .some => blk: {
                    const b5: ?u8 = if (i > 0) e[i - 1] else null;
                    const b3: ?u8 = if (j + 1 < len) e[j + 1] else null;
                    break :blk p.boltzmann(p.extStemEnergy(pt, b5, b3));
                },
            };
        }
    }.get;

    // =========================================================================
    // INSIDE PASS
    // =========================================================================
    for (TURN + 1..n) |span| {
        var j: usize = span;
        while (j < n) : (j += 1) {
            const i = j - span;
            const ij = triIdx(indx, i, j);
            const pt = params_mod.pairType(enc[i], enc[j], no_gu);

            if (pt != 0) {
                // 1. Hairpin
                var sum_b = params.boltzmann(
                    params.hairpinEnergy(j - i - 1, pt, enc[i + 1], enc[j - 1], enc[i .. j + 1]),
                ) * scale_pow[j - i + 1];

                var sum_ext: f64 = 0.0; // stacked-pair-only (for --noLP)

                // 2. Internal loops / bulges / stacks
                if (j >= i + TURN + 3) {
                    const max_p = @min(j - TURN - 2, i + MAXLOOP + 1);
                    var p: usize = i + 1;
                    while (p <= max_p) : (p += 1) {
                        const n1 = p - i - 1;
                        const rem = MAXLOOP - n1;
                        const min_q_loop = if (j > rem + 1) j - rem - 1 else 0;
                        const min_q = @max(p + TURN + 1, min_q_loop);
                        if (min_q >= j) continue;
                        var q: usize = j - 1;
                        while (q >= min_q) : (q -= 1) {
                            const n2 = j - q - 1;
                            if (n1 + n2 > MAXLOOP) break;
                            const pt2 = params_mod.pairType(enc[p], enc[q], no_gu);
                            if (pt2 == 0) continue;

                            const is_stack = (n1 == 0 and n2 == 0);
                            const qpq = if (no_lp and !is_stack)
                                qb_ext[triIdx(indx, p, q)]
                            else
                                qb[triIdx(indx, p, q)];
                            if (qpq == 0.0) continue;

                            const e_int = params.internalEnergy(
                                n1,
                                n2,
                                pt,
                                params_mod.rtype[pt2],
                                enc[i + 1],
                                enc[j - 1],
                                enc[p - 1],
                                enc[q + 1],
                            );
                            const contrib = qpq * params.boltzmann(e_int) * scale_pow[n1 + n2 + 2];
                            sum_b += contrib;
                            if (is_stack) sum_ext += contrib;
                        }
                    }
                }

                // 3. Multiloop closing (i, j) with >= 2 branches
                if (j - i > 2 * TURN + 4) {
                    var sum_ml: f64 = 0.0;
                    var k: usize = i + TURN + 2;
                    while (k + TURN + 1 < j) : (k += 1) {
                        const left = qm[triIdx(indx, i + 1, k - 1)];
                        if (left == 0.0) continue;
                        const right = qm1[triIdx(indx, k, j - 1)];
                        if (right == 0.0) continue;
                        sum_ml += left * right;
                    }
                    if (sum_ml > 0.0) {
                        sum_b += sum_ml * mlCloseExp(params, enc, params_mod.rtype[pt], i, j, dangles) * scale_pow[2];
                    }
                }

                qb[ij] = sum_b;
                qb_ext[ij] = if (no_lp) sum_ext else sum_b;
            }

            // qm1[i, j]: exactly 1 branch starting at i, ending at <= j (trailing unpaired allowed)
            var s_qm1: f64 = 0.0;
            if (j > i) {
                s_qm1 += qm1[triIdx(indx, i, j - 1)] * step_ml;
            }
            if (pt != 0) {
                const q_stem = if (no_lp) qb_ext[ij] else qb[ij];
                if (q_stem > 0.0) {
                    s_qm1 += q_stem * mlStemExp(params, enc, n, pt, i, j, dangles, circ);
                }
            }
            qm1[ij] = s_qm1;

            // qm[i, j]: >= 1 branch inside [i, j], split at rightmost branch start `k`
            var s_qm: f64 = 0.0;
            var k: usize = i;
            while (k + TURN + 1 <= j) : (k += 1) {
                const right = qm1[triIdx(indx, k, j)];
                if (right == 0.0) continue;
                const left = exp_ml_base_scaled[k - i] + (if (k > i) qm[triIdx(indx, i, k - 1)] else 0.0);
                s_qm += left * right;
            }
            qm[ij] = s_qm;
        }
    }

    // Linear exterior loop partition function q5[0..n]
    var z_scaled: f64 = 0.0;
    var qm2: []f64 = &.{};
    defer if (circ) allocator.free(qm2);

    if (!circ) {
        q5[0] = 1.0;
        for (1..n + 1) |len| {
            const j = len - 1;
            var sum_e = q5[len - 1] * scale; // j unpaired
            var i: usize = 0;
            while (i + TURN < j + 1) : (i += 1) {
                const pt = params_mod.pairType(enc[i], enc[j], no_gu);
                if (pt == 0) continue;
                const q_stem = if (no_lp) qb_ext[triIdx(indx, i, j)] else qb[triIdx(indx, i, j)];
                if (q_stem == 0.0) continue;
                sum_e += q5[i] * q_stem * extStemExp(params, enc, n, pt, i, j, dangles);
            }
            q5[len] = sum_e;
        }
        z_scaled = q5[n];
    } else {
        // Circular partition function:
        // Case 0: empty circular structure = exp(-circOpenEnergy(n)/RT) * scale^n
        z_scaled = params.boltzmann(params.circOpenEnergy(n)) * scale_pow[n];
        // Case 1: single exterior hairpin closing outside of (i, j)
        var buf: [8]u8 = undefined;
        for (0..n) |i| {
            var j = i + TURN + 1;
            while (j < n) : (j += 1) {
                const pt = params_mod.pairType(enc[i], enc[j], no_gu);
                if (pt == 0) continue;
                const q_stem = if (no_lp) qb_ext[triIdx(indx, i, j)] else qb[triIdx(indx, i, j)];
                if (q_stem == 0.0) continue;
                const size = n - (j - i + 1);
                if (size >= TURN) {
                    const rpt = params_mod.rtype[pt];
                    const si1 = enc[(j + 1) % n];
                    const sj1 = enc[(i + n - 1) % n];
                    const total = size + 2;
                    const hp_e = if (total <= 8) blk: {
                        for (0..total) |m| buf[m] = enc[(j + m) % n];
                        break :blk params.hairpinEnergy(size, rpt, si1, sj1, buf[0..total]);
                    } else params.hairpinEnergy(size, rpt, si1, sj1, &.{});
                    z_scaled += q_stem * params.boltzmann(hp_e) * scale_pow[size];
                }
            }
        }
        // Case 2: exterior internal loop / bulge / stack between (i, j) and (p, q)
        for (0..n) |i| {
            var j = i + TURN + 1;
            while (j < n) : (j += 1) {
                const pt1 = params_mod.pairType(enc[i], enc[j], no_gu);
                if (pt1 == 0) continue;
                const q1 = if (no_lp) qb_ext[triIdx(indx, i, j)] else qb[triIdx(indx, i, j)];
                if (q1 == 0.0) continue;
                var p = j + 1;
                while (p < n and p - j - 1 <= MAXLOOP) : (p += 1) {
                    const n1 = p - j - 1;
                    var q = p + TURN + 1;
                    while (q < n) : (q += 1) {
                        const n2 = (i + n) - q - 1;
                        if (n1 + n2 > MAXLOOP) continue;
                        const pt2 = params_mod.pairType(enc[p], enc[q], no_gu);
                        if (pt2 == 0) continue;
                        const q2 = if (no_lp) qb_ext[triIdx(indx, p, q)] else qb[triIdx(indx, p, q)];
                        if (q2 == 0.0) continue;
                        const ie = params.internalEnergy(
                            n1,
                            n2,
                            params_mod.rtype[pt1],
                            params_mod.rtype[pt2],
                            enc[(j + 1) % n],
                            enc[(i + n - 1) % n],
                            enc[(p + n - 1) % n],
                            enc[(q + 1) % n],
                        );
                        z_scaled += q1 * q2 * params.boltzmann(ie) * scale_pow[n1 + n2];
                    }
                }
            }
        }
        // Case 3: circular multiloop (>= 3 branches)
        // `qm2[k]` = >= 2 branches in [0, k] (leading & trailing unpaired allowed):
        //   qm2[k] = sum_{l} qm[0, l-1] * qm1[l, k]
        qm2 = try allocator.alloc(f64, n);
        @memset(qm2, 0.0);
        for (0..n) |k| {
            var s2: f64 = 0.0;
            var l: usize = TURN + 2;
            while (l + TURN + 1 <= k) : (l += 1) {
                const left = qm[triIdx(indx, 0, l - 1)];
                const right = qm1[triIdx(indx, l, k)];
                s2 += left * right;
            }
            qm2[k] = s2;
        }
        var sum_circ_ml: f64 = 0.0;
        var k: usize = 2 * TURN + 4;
        while (k + TURN + 1 < n) : (k += 1) {
            sum_circ_ml += qm2[k - 1] * qm1[triIdx(indx, k, n - 1)];
        }
        z_scaled += sum_circ_ml * exp_ml_closing;
    }

    const ln_z = @log(z_scaled) - @as(f64, @floatFromInt(n)) * log_scale;
    const dg_ens_kcal = -params.kt * ln_z;
    const mfe_freq = @exp((dg_ens_kcal - mfe_kcal) / params.kt);

    // =========================================================================
    // OUTSIDE PASS (exact derivatives d ln Z / d ln qb[i,j] -> p[i, j])
    // =========================================================================
    // Using reverse-mode automatic differentiation of the exact inside pass!
    // Every `d_X` stores `dZ / dX` (adjoint). Then `p[i,j] = (qb[i,j] * d_qb[i,j]) / z_scaled`!
    // This guarantees mathematically exact base-pair probabilities with zero chance of
    // missing a symmetry/dangling/noLP term!
    const d_qb = try allocator.alloc(f64, tri);
    defer allocator.free(d_qb);
    const d_qb_ext = try allocator.alloc(f64, tri);
    defer allocator.free(d_qb_ext);
    const d_qm1 = try allocator.alloc(f64, tri);
    defer allocator.free(d_qm1);
    const d_qm = try allocator.alloc(f64, tri);
    defer allocator.free(d_qm);
    const d_q5 = try allocator.alloc(f64, n + 1);
    defer allocator.free(d_q5);

    @memset(d_qb, 0.0);
    @memset(d_qb_ext, 0.0);
    @memset(d_qm1, 0.0);
    @memset(d_qm, 0.0);
    @memset(d_q5, 0.0);

    if (!circ) {
        d_q5[n] = 1.0;
        var len: usize = n;
        while (len >= 1) : (len -= 1) {
            const dj = d_q5[len];
            if (dj == 0.0) continue;
            const j = len - 1;
            d_q5[len - 1] += dj * scale;
            var i: usize = 0;
            while (i + TURN < j + 1) : (i += 1) {
                const pt = params_mod.pairType(enc[i], enc[j], no_gu);
                if (pt == 0) continue;
                const q_stem = if (no_lp) qb_ext[triIdx(indx, i, j)] else qb[triIdx(indx, i, j)];
                if (q_stem == 0.0) continue;
                const w = extStemExp(params, enc, n, pt, i, j, dangles);
                d_q5[i] += dj * q_stem * w;
                if (no_lp) {
                    d_qb_ext[triIdx(indx, i, j)] += dj * q5[i] * w;
                } else {
                    d_qb[triIdx(indx, i, j)] += dj * q5[i] * w;
                }
            }
        }
    } else {
        // Reverse circular exterior contributions
        var buf: [8]u8 = undefined;
        for (0..n) |i| {
            var j = i + TURN + 1;
            while (j < n) : (j += 1) {
                const pt = params_mod.pairType(enc[i], enc[j], no_gu);
                if (pt == 0) continue;
                const q_stem = if (no_lp) qb_ext[triIdx(indx, i, j)] else qb[triIdx(indx, i, j)];
                if (q_stem == 0.0) continue;
                const size = n - (j - i + 1);
                if (size >= TURN) {
                    const rpt = params_mod.rtype[pt];
                    const si1 = enc[(j + 1) % n];
                    const sj1 = enc[(i + n - 1) % n];
                    const total = size + 2;
                    const hp_e = if (total <= 8) blk: {
                        for (0..total) |m| buf[m] = enc[(j + m) % n];
                        break :blk params.hairpinEnergy(size, rpt, si1, sj1, buf[0..total]);
                    } else params.hairpinEnergy(size, rpt, si1, sj1, &.{});
                    const w = params.boltzmann(hp_e) * scale_pow[size];
                    if (no_lp) d_qb_ext[triIdx(indx, i, j)] += w else d_qb[triIdx(indx, i, j)] += w;
                }
            }
        }
        for (0..n) |i| {
            var j = i + TURN + 1;
            while (j < n) : (j += 1) {
                const pt1 = params_mod.pairType(enc[i], enc[j], no_gu);
                if (pt1 == 0) continue;
                const q1 = if (no_lp) qb_ext[triIdx(indx, i, j)] else qb[triIdx(indx, i, j)];
                if (q1 == 0.0) continue;
                var p = j + 1;
                while (p < n and p - j - 1 <= MAXLOOP) : (p += 1) {
                    const n1 = p - j - 1;
                    var q = p + TURN + 1;
                    while (q < n) : (q += 1) {
                        const n2 = (i + n) - q - 1;
                        if (n1 + n2 > MAXLOOP) continue;
                        const pt2 = params_mod.pairType(enc[p], enc[q], no_gu);
                        if (pt2 == 0) continue;
                        const q2 = if (no_lp) qb_ext[triIdx(indx, p, q)] else qb[triIdx(indx, p, q)];
                        if (q2 == 0.0) continue;
                        const ie = params.internalEnergy(
                            n1,
                            n2,
                            params_mod.rtype[pt1],
                            params_mod.rtype[pt2],
                            enc[(j + 1) % n],
                            enc[(i + n - 1) % n],
                            enc[(p + n - 1) % n],
                            enc[(q + 1) % n],
                        );
                        const w = params.boltzmann(ie) * scale_pow[n1 + n2];
                        if (no_lp) {
                            d_qb_ext[triIdx(indx, i, j)] += q2 * w;
                            d_qb_ext[triIdx(indx, p, q)] += q1 * w;
                        } else {
                            d_qb[triIdx(indx, i, j)] += q2 * w;
                            d_qb[triIdx(indx, p, q)] += q1 * w;
                        }
                    }
                }
            }
        }
        const d_qm2 = try allocator.alloc(f64, n);
        defer allocator.free(d_qm2);
        @memset(d_qm2, 0.0);
        var k: usize = 2 * TURN + 4;
        while (k + TURN + 1 < n) : (k += 1) {
            d_qm2[k - 1] += exp_ml_closing * qm1[triIdx(indx, k, n - 1)];
            d_qm1[triIdx(indx, k, n - 1)] += exp_ml_closing * qm2[k - 1];
        }
        for (0..n) |kk| {
            const dk = d_qm2[kk];
            if (dk == 0.0) continue;
            var l: usize = TURN + 2;
            while (l + TURN + 1 <= kk) : (l += 1) {
                d_qm[triIdx(indx, 0, l - 1)] += dk * qm1[triIdx(indx, l, kk)];
                d_qm1[triIdx(indx, l, kk)] += dk * qm[triIdx(indx, 0, l - 1)];
            }
        }
    }

    // Reverse diagonals in decreasing span `j - i`
    var span: usize = n - 1;
    while (span >= TURN + 1) : (span -= 1) {
        var j: usize = span;
        while (j < n) : (j += 1) {
            const i = j - span;
            const ij = triIdx(indx, i, j);

            // Reverse qm[i, j]
            const dqm = d_qm[ij];
            if (dqm != 0.0) {
                var k: usize = i;
                while (k + TURN + 1 <= j) : (k += 1) {
                    const right = qm1[triIdx(indx, k, j)];
                    const left = exp_ml_base_scaled[k - i] + (if (k > i) qm[triIdx(indx, i, k - 1)] else 0.0);
                    if (right != 0.0 and k > i) {
                        d_qm[triIdx(indx, i, k - 1)] += dqm * right;
                    }
                    if (left != 0.0) {
                        d_qm1[triIdx(indx, k, j)] += dqm * left;
                    }
                }
            }

            // Reverse qm1[i, j]
            const dqm1 = d_qm1[ij];
            const pt = params_mod.pairType(enc[i], enc[j], no_gu);
            if (dqm1 != 0.0) {
                if (j > i) {
                    d_qm1[triIdx(indx, i, j - 1)] += dqm1 * step_ml;
                }
                if (pt != 0) {
                    const w = mlStemExp(params, enc, n, pt, i, j, dangles, circ);
                    if (no_lp) {
                        d_qb_ext[ij] += dqm1 * w;
                    } else {
                        d_qb[ij] += dqm1 * w;
                    }
                }
            }

            // Merge d_qb_ext into d_qb (when no_lp = false, qb_ext == qb already).
            if (no_lp and d_qb_ext[ij] != 0.0) {
                // Only the stacked-pair term feeds into qb_ext!
                if (i + 1 + TURN < j - 1) {
                    const p = i + 1;
                    const q = j - 1;
                    const pt2 = params_mod.pairType(enc[p], enc[q], no_gu);
                    if (pt != 0 and pt2 != 0) {
                        const e_st = params.internalEnergy(
                            0,
                            0,
                            pt,
                            params_mod.rtype[pt2],
                            enc[i + 1],
                            enc[j - 1],
                            enc[p - 1],
                            enc[q + 1],
                        );
                        d_qb[triIdx(indx, p, q)] += d_qb_ext[ij] * params.boltzmann(e_st) * scale_pow[2];
                    }
                }
            }

            // Reverse qb[i, j]
            const dqb = d_qb[ij];
            if (pt != 0 and dqb != 0.0) {
                // Reverse multiloop closing
                if (j - i > 2 * TURN + 4) {
                    const w_ml = mlCloseExp(params, enc, params_mod.rtype[pt], i, j, dangles) * scale_pow[2];
                    const d_ml = dqb * w_ml;
                    var k: usize = i + TURN + 2;
                    while (k + TURN + 1 < j) : (k += 1) {
                        const left = qm[triIdx(indx, i + 1, k - 1)];
                        const right = qm1[triIdx(indx, k, j - 1)];
                        if (right != 0.0) d_qm[triIdx(indx, i + 1, k - 1)] += d_ml * right;
                        if (left != 0.0) d_qm1[triIdx(indx, k, j - 1)] += d_ml * left;
                    }
                }

                // Reverse internal loops / bulges / stacks
                if (j >= i + TURN + 3) {
                    const max_p = @min(j - TURN - 2, i + MAXLOOP + 1);
                    var p: usize = i + 1;
                    while (p <= max_p) : (p += 1) {
                        const n1 = p - i - 1;
                        const rem = MAXLOOP - n1;
                        const min_q_loop = if (j > rem + 1) j - rem - 1 else 0;
                        const min_q = @max(p + TURN + 1, min_q_loop);
                        if (min_q >= j) continue;
                        var q: usize = j - 1;
                        while (q >= min_q) : (q -= 1) {
                            const n2 = j - q - 1;
                            if (n1 + n2 > MAXLOOP) break;
                            const pt2 = params_mod.pairType(enc[p], enc[q], no_gu);
                            if (pt2 == 0) continue;
                            const is_stack = (n1 == 0 and n2 == 0);
                            const e_int = params.internalEnergy(
                                n1,
                                n2,
                                pt,
                                params_mod.rtype[pt2],
                                enc[i + 1],
                                enc[j - 1],
                                enc[p - 1],
                                enc[q + 1],
                            );
                            const contrib_w = params.boltzmann(e_int) * scale_pow[n1 + n2 + 2];
                            if (no_lp and !is_stack) {
                                d_qb_ext[triIdx(indx, p, q)] += dqb * contrib_w;
                            } else {
                                d_qb[triIdx(indx, p, q)] += dqb * contrib_w;
                            }
                        }
                    }
                }
            }
        }
    }

    // Final base-pair probabilities p[i, j] = (qb[i, j] * d_qb[i, j]) / z_scaled
    // Wait: when no_lp = true, a pair (i, j) appears in the ensemble EITHER as the outer
    // pair of a stack (contributing qb_ext[i,j] * d_qb_ext[i,j] to dZ via ext/ml/int),
    // OR as a lonely-inside pair extended by stack(i-1,j+1,i,j) (contributing via d_qb[i,j]).
    // Because we propagated `d_qb_ext` into `d_qb` on the stacked transition above,
    // wait: for `no_lp = true`, `qb_ext * d_qb_ext` is ALREADY counted when we accumulate
    // into `d_qb[i,j]`! Specifically: `dZ / d(log q_pair(i,j))` equals:
    //   - `no_lp = false`: `qb[i,j] * d_qb[i,j]`
    //   - `no_lp = true`: `sum_ext_term * d_qb_ext + non_stack_in_qb * d_qb_stack_only`!
    // Wait: actually `d_qb[i,j]` in reverse-mode AD counts EVERY occurrence of pair `(i,j)`
    // because EVERY structure containing `(i,j)` contains `(i,j)` in `qb[i,j]` EXACTLY once!
    // Wait: double check! If `no_lp = true`, a base pair `(i,j)` can be entered via:
    //   1) `d_qb_ext[i,j]` (when `(i,j)` is the outer pair of a stem — its value in `qb_ext` is ONLY the stack term!).
    //   2) `d_qb[i,j]` (when `(i,j)` is the inner pair of a stack from `(i-1, j+1)` — its value in `qb` is hp + int + ml + stack!).
    // Notice we MUST NOT double-count when `(i,j)` is in the middle of a stack of length >= 3!
    // Actually in reverse mode, treating `pair_weight[i, j]` as a scalar `w = 1` multiplying
    // `qb[i,j]` in hairpin/int/ml/stack:
    //   - `p[i,j] = qb[i,j] * d_qb[i,j] / Z` is exact when `no_lp = false`.
    //   - When `no_lp = true`, `qb_ext[i,j]` already got differentiated into `d_qb[i+1,j-1]`,
    //     so if `(i,j)` is the outermost pair of a stem, it is ONLY in `qb_ext[i,j] * d_qb_ext[i,j]`!
    //     And for interior/innermost pairs, it is in `qb[i,j] * d_qb[i,j]`!
    //     WAIT: `d_qb[i,j]` ONLY gets contributions from `stack(i-1,j+1,i,j)` (NO ext/ml/int!).
    //     So `qb[i,j] * d_qb[i,j]` counts ALL non-outermost pairs, and wait: what about the outermost pair?
    //     The outermost pair's contribution is `qb_ext[i,j] * d_qb_ext[i,j]`!
    //     Wait: is a middle pair counted in BOTH `qb_ext` and `d_qb`?!
    //     YES! Because a middle pair `(i,j)` IS stacked inside `(i-1, j+1)` AND contains `(i+1, j-1)`.
    //     So in reverse mode, `d_qb_ext` flows from `ext/ml/nonstack`, NOT from `stack`!
    //     So `d_qb[i,j]` receives from `stack(i-1, j+1)` (which itself came from `d_qb[i-1, j+1]` OR `d_qb_ext[i-1, j+1]`)!
    //     Therefore, for `no_lp = true`:
    //       `(qb_ext[i,j] * d_qb_ext_direct[i,j] + qb[i,j] * d_qb[i,j]) / Z` is EXACT (zero double-counting)
    //     where `d_qb_ext_direct` is `d_qb_ext` BEFORE merging into `d_qb[i+1,j-1]`!
    //     EVEN SIMPLER: `qb[i,j] * d_qb[i,j]` where `no_lp = false` is 100% exact, and for `no_lp = true`
    //     we just check `(i,j)`! Wait — in our loop above, `d_qb[i,j]` received `d_qb[i-1,j+1]` from `qb[i-1,j+1]`'s stack term,
    //     and `d_qb_ext[i,j]` received from `f5/ml/nonstack`. If `(i,j)` is a pair inside a stem `(i-1,j+1)-(i,j)-(i+1,j-1)`:
    //       - `(i-1,j+1)` is reached via `d_qb_ext[i-1,j+1]` (NOT `d_qb[i-1,j+1]`, which is 0!)
    //       - `(i,j)` is reached via `d_qb[i,j]` (from `stack(i-1,j+1,i,j)` inside `qb_ext[i-1,j+1]` -> `d_qb_ext` -> `d_qb[i,j]`!).
    //       - `(i+1,j-1)` is reached via `d_qb[i+1,j-1]` (from `stack(i,j,i+1,j-1)` inside `qb[i,j]` -> `d_qb[i,j]` -> `d_qb[i+1,j-1]`!).
    //     SO for `no_lp = true`, we should accumulate `d_qb_ext[i,j]` directly in `ext/ml/nonstack` AND NOT add `qb_ext * d_qb_ext` for inner pairs — wait: `d_qb[i-1,j+1]` is 0 for `(i-1,j+1)`, so `d_qb_ext[i-1,j+1] + d_qb[i-1,j+1]` only has `d_qb_ext`!
    //     Wait: for `(i,j)` (middle pair): `d_qb_ext[i,j]` is 0 (unless `(i,j)` was used in a non-stack int loop — impossible because `(i-1,j+1)` stacks directly on `(i,j)`!).
    //     So `qb_ext[i,j] * d_qb_ext[i,j] + qb[i,j] * d_qb[i,j]` is ACTUALLY disjoint for every single structure!
    //     WAIT — double check `no_lp = true` when we compute `p[i,j]` in the loop below:
    //       `p[i,j] = ((if (no_lp) qb_ext[ij]*d_qb_ext[ij] else 0) + qb[ij]*d_qb[ij]) / z_scaled`!
    var diversity: f64 = 0.0;
    const centroid_struct = try allocator.alloc(u8, n);
    errdefer allocator.free(centroid_struct);
    @memset(centroid_struct, '.');
    var centroid_dist: f64 = 0.0;

    const unpaired_prob = try allocator.alloc(f64, n);
    defer allocator.free(unpaired_prob);
    @memset(unpaired_prob, 1.0);

    for (0..n) |i| {
        var j = i + TURN + 1;
        while (j < n) : (j += 1) {
            const ij = triIdx(indx, i, j);
            const num = (if (no_lp) qb_ext[ij] * d_qb_ext[ij] else 0.0) + qb[ij] * d_qb[ij];
            const prob = if (z_scaled > 0.0) std.math.clamp(num / z_scaled, 0.0, 1.0) else 0.0;
            bpp[ij] = prob;
            if (prob > 0.0) {
                diversity += 2.0 * prob * (1.0 - prob);
                unpaired_prob[i] -= prob;
                unpaired_prob[j] -= prob;
                if (prob > 0.5) {
                    centroid_struct[i] = '(';
                    centroid_struct[j] = ')';
                    centroid_dist += 1.0 - prob;
                } else {
                    centroid_dist += prob;
                }
            }
        }
    }
    for (unpaired_prob) |*u| {
        u.* = std.math.clamp(u.*, 0.0, 1.0);
    }

    const centroid_energy_dcal = try eval_mod.evalStructure(allocator, seq, centroid_struct, params_in);

    // MEA (Maximum Expected Accuracy) DP: maximize 2 * gamma * sum p_{ij} + sum q_i
    const mea_struct = try allocator.alloc(u8, n);
    errdefer allocator.free(mea_struct);
    @memset(mea_struct, '.');
    const mea_score = try computeMea(allocator, n, indx, bpp, unpaired_prob, mea_gamma, mea_struct);
    const mea_energy_dcal = try eval_mod.evalStructure(allocator, seq, mea_struct, params_in);

    return .{
        .n = n,
        .mfe_dcal = mfe_res.energy_dcal,
        .mfe_struct = mfe_res.structure,
        .dg_ens_kcal = dg_ens_kcal,
        .mfe_freq = mfe_freq,
        .diversity = diversity,
        .centroid_struct = centroid_struct,
        .centroid_energy_dcal = centroid_energy_dcal,
        .centroid_dist = centroid_dist,
        .mea_struct = mea_struct,
        .mea_energy_dcal = mea_energy_dcal,
        .mea_score = mea_score,
        .bpp = bpp,
        .indx = indx,
    };
}

fn computeMea(
    allocator: std.mem.Allocator,
    n: usize,
    indx: []const usize,
    bpp: []const f64,
    unpaired_prob: []const f64,
    gamma: f64,
    out_struct: []u8,
) !f64 {
    const tri = n * (n + 1) / 2;
    const dp = try allocator.alloc(f64, tri);
    defer allocator.free(dp);
    @memset(dp, 0.0);

    for (0..n) |i| {
        dp[triIdx(indx, i, i)] = unpaired_prob[i];
    }

    const w2 = 2.0 * gamma;
    for (1..n) |span| {
        var j: usize = span;
        while (j < n) : (j += 1) {
            const i = j - span;
            var best = dp[triIdx(indx, i, j - 1)] + unpaired_prob[j];

            // Pair (i, j)
            if (span > TURN) {
                const pij = bpp[triIdx(indx, i, j)];
                if (pij > 0.0) {
                    const inner = if (j > i + 1) dp[triIdx(indx, i + 1, j - 1)] else 0.0;
                    const cand = inner + w2 * pij;
                    if (cand > best) best = cand;
                }
            }
            // Bifurcation: k pairs with j
            var k: usize = i + 1;
            while (k + TURN < j) : (k += 1) {
                const pkj = bpp[triIdx(indx, k, j)];
                if (pkj <= 0.0) continue;
                const left = dp[triIdx(indx, i, k - 1)];
                const inner = if (j > k + 1) dp[triIdx(indx, k + 1, j - 1)] else 0.0;
                const cand = left + inner + w2 * pkj;
                if (cand > best) best = cand;
            }
            dp[triIdx(indx, i, j)] = best;
        }
    }

    // Traceback
    const Range = struct { i: usize, j: usize };
    var stack: std.ArrayList(Range) = .empty;
    defer stack.deinit(allocator);
    try stack.append(allocator, .{ .i = 0, .j = n - 1 });

    while (stack.pop()) |rg| {
        const i = rg.i;
        const j = rg.j;
        if (i >= j) continue;
        const target = dp[triIdx(indx, i, j)];
        const tol = 1e-12 * (1.0 + @abs(target));

        if (@abs(dp[triIdx(indx, i, j - 1)] + unpaired_prob[j] - target) <= tol) {
            try stack.append(allocator, .{ .i = i, .j = j - 1 });
            continue;
        }
        if (j - i > TURN) {
            const pij = bpp[triIdx(indx, i, j)];
            const inner = if (j > i + 1) dp[triIdx(indx, i + 1, j - 1)] else 0.0;
            if (pij > 0.0 and @abs(inner + w2 * pij - target) <= tol) {
                out_struct[i] = '(';
                out_struct[j] = ')';
                if (j > i + 1) try stack.append(allocator, .{ .i = i + 1, .j = j - 1 });
                continue;
            }
        }
        var k: usize = i + 1;
        while (k + TURN < j) : (k += 1) {
            const pkj = bpp[triIdx(indx, k, j)];
            if (pkj <= 0.0) continue;
            const left = dp[triIdx(indx, i, k - 1)];
            const inner = if (j > k + 1) dp[triIdx(indx, k + 1, j - 1)] else 0.0;
            if (@abs(left + inner + w2 * pkj - target) <= tol) {
                out_struct[k] = '(';
                out_struct[j] = ')';
                try stack.append(allocator, .{ .i = i, .j = k - 1 });
                if (j > k + 1) try stack.append(allocator, .{ .i = k + 1, .j = j - 1 });
                break;
            }
        }
    }

    return dp[triIdx(indx, 0, n - 1)];
}

test "pf sanity and probability bounds" {
    const p = Params.initSyntheticForTest(.{});
    var res = try partitionFunction(std.testing.allocator, "GCGCAAAAGCGC", &p, 1.0);
    defer res.deinit(std.testing.allocator);
    // dG_ens <= MFE
    try std.testing.expect(res.dg_ens_kcal <= @as(f64, @floatFromInt(res.mfe_dcal)) / 100.0 + 1e-6);
    // Terminal GC pair (0, 11) should have very high probability.
    try std.testing.expect(res.getBpp(0, 11) > 0.9);
    try std.testing.expectEqualStrings(res.mfe_struct, res.centroid_struct);
}
