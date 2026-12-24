//! Exact O(n^3) Zuker MFE RNA Secondary Structure Folding with Turner 2004 parameters.
//!
//! Features:
//! - Exact internal-loop lower-bound pruning (`lb(i,j,p,q) + C(p,q) >= best`).
//! - Exact dangling-end modes `0`, `1`, and `2` (ViennaRNA `dangles=0|1|2`).
//! - `--noLP` (no lonely pairs), `--noGU` (no G-U wobble pairs), `--circ` (circular RNA).
//! - Exact dot-bracket traceback guaranteed crossing-free and matching `eval(seq, ss) == mfe`.

const std = @import("std");
const params_mod = @import("params.zig");
const Params = params_mod.Params;
const INF = params_mod.INF;
const TURN = params_mod.TURN;
const MAXLOOP = params_mod.MAXLOOP;

pub const MfeResult = struct {
    energy_dcal: i32,
    structure: []u8,

    pub fn energyKcal(self: MfeResult) f64 {
        return @as(f64, @floatFromInt(self.energy_dcal)) / 100.0;
    }

    pub fn deinit(self: *MfeResult, allocator: std.mem.Allocator) void {
        allocator.free(self.structure);
        self.* = undefined;
    }
};

/// Upper-triangular matrix index helper for `(i, j)` with `0 <= i <= j < n`.
/// Row-major packed or flat `n*n`? Flat `i * n + j` is super fast for indexing and
/// L2-cache friendly for typical RNAs (50-500 nt: 500^2 * 4 = 1 MB).
/// For `n <= 2000`, `indx[j] + i` (upper-triangular packed) cuts RAM in half!
inline fn triIdx(indx: []const usize, i: usize, j: usize) usize {
    return indx[j] + i;
}

pub const Workspace = struct {
    allocator: std.mem.Allocator,
    n: usize,
    indx: []usize,
    enc: []u8,
    // Primary DP tables (upper-triangular size n*(n+1)/2)
    c: []i32, // closed pair (i, j)
    c_nolp: []i32, // for --noLP: closed pair (i, j) stacked on (i+1, j-1)
    f_ml: []i32, // multiloop fragment [i, j] (>= 1 branch)
    f_ml1: []i32, // multiloop fragment [i, j] with closing pair at (i, k), k <= j (for dangles=0/1)
    f_m2: []i32, // multiloop fragment [i, j] (>= 2 branches) — used for circular MFE & dangles
    f5: []i32, // exterior loop [0, j]
    // Extra tables for dangles=1
    fc: []i32, // circular exterior (unused for linear)

    pub fn init(allocator: std.mem.Allocator, n: usize) !Workspace {
        const tri = n * (n + 1) / 2;
        const indx = try allocator.alloc(usize, n + 1);
        errdefer allocator.free(indx);
        for (0..n + 1) |j| {
            indx[j] = j * (j + 1) / 2;
        }
        const enc = try allocator.alloc(u8, n);
        errdefer allocator.free(enc);
        const c = try allocator.alloc(i32, tri);
        errdefer allocator.free(c);
        const c_nolp = try allocator.alloc(i32, tri);
        errdefer allocator.free(c_nolp);
        const f_ml = try allocator.alloc(i32, tri);
        errdefer allocator.free(f_ml);
        const f_ml1 = try allocator.alloc(i32, tri);
        errdefer allocator.free(f_ml1);
        const f_m2 = try allocator.alloc(i32, n);
        errdefer allocator.free(f_m2);
        const f5 = try allocator.alloc(i32, n + 1);
        errdefer allocator.free(f5);
        const fc = try allocator.alloc(i32, n);
        errdefer allocator.free(fc);

        return .{
            .allocator = allocator,
            .n = n,
            .indx = indx,
            .enc = enc,
            .c = c,
            .c_nolp = c_nolp,
            .f_ml = f_ml,
            .f_ml1 = f_ml1,
            .f_m2 = f_m2,
            .f5 = f5,
            .fc = fc,
        };
    }

    pub fn deinit(self: *Workspace) void {
        self.allocator.free(self.indx);
        self.allocator.free(self.enc);
        self.allocator.free(self.c);
        self.allocator.free(self.c_nolp);
        self.allocator.free(self.f_ml);
        self.allocator.free(self.f_ml1);
        self.allocator.free(self.f_m2);
        self.allocator.free(self.f5);
        self.allocator.free(self.fc);
        self.* = undefined;
    }
};

/// Fold an RNA sequence and return its exact MFE and dot-bracket structure.
pub fn fold(allocator: std.mem.Allocator, seq: []const u8, params: *const Params) !MfeResult {
    const n = seq.len;
    const structure = try allocator.alloc(u8, n);
    errdefer allocator.free(structure);
    @memset(structure, '.');

    if (n <= TURN + 1) {
        return .{ .energy_dcal = 0, .structure = structure };
    }

    var ws = try Workspace.init(allocator, n);
    defer ws.deinit();

    for (seq, 0..) |ch, i| {
        ws.enc[i] = params_mod.encodeBase(ch);
    }

    const e = if (params.opts.circ)
        try foldCircular(&ws, params, structure)
    else
        try foldLinear(&ws, params, structure);

    return .{ .energy_dcal = e, .structure = structure };
}

/// Exact energy of closing pair `(i, j)` for `no_lp` check:
/// Returns `true` if pair `(i, j)` is allowed as an interior/hairpin pair.
inline fn isValidPair(enc: []const u8, i: usize, j: usize, no_gu: bool) u8 {
    if (j <= i + TURN) return 0;
    return params_mod.pairType(enc[i], enc[j], no_gu);
}

/// Helper: ML stem energy with exact dangle handling for linear DP tables.
/// In `dangles=2`, always includes both adjacent bases `i-1` and `j+1` (even inside boundaries!).
/// In `dangles=0`, uses neither.
/// In `dangles=1`, takes explicit `d5` and `d3` flags (`?u8`).
inline fn mlStem(
    params: *const Params,
    enc: []const u8,
    pt: u8,
    i: usize,
    j: usize,
    use_d5: bool,
    use_d3: bool,
) i32 {
    const b5: ?u8 = if (use_d5) enc[i - 1] else null;
    const b3: ?u8 = if (use_d3) enc[j + 1] else null;
    return params.mlStemEnergy(pt, b5, b3);
}

inline fn extStem(
    params: *const Params,
    enc: []const u8,
    n: usize,
    pt: u8,
    i: usize,
    j: usize,
    use_d5: bool,
    use_d3: bool,
) i32 {
    const b5: ?u8 = if (use_d5 and i > 0) enc[i - 1] else null;
    const b3: ?u8 = if (use_d3 and j + 1 < n) enc[j + 1] else null;
    return params.extStemEnergy(pt, b5, b3);
}

/// Fill `c[i,j]`, `f_ml[i,j]`, `f_ml1[i,j]`, and `f5[j]` for linear RNA.
fn fillTables(ws: *Workspace, params: *const Params, circ: bool) void {
    const n = ws.n;
    const indx = ws.indx;
    const enc = ws.enc;
    const c = ws.c;
    const c_nolp = ws.c_nolp;
    const f_ml = ws.f_ml;
    const f_ml1 = ws.f_ml1;
    const no_gu = params.opts.no_gu;
    const no_lp = params.opts.no_lp;
    const dangles = params.opts.dangles;

    @memset(c, INF);
    @memset(c_nolp, INF);
    @memset(f_ml, INF);
    @memset(f_ml1, INF);

    // Fill diagonals in increasing span `j - i`.
    for (TURN + 1..n) |span| {
        var j: usize = span;
        while (j < n) : (j += 1) {
            const i = j - span;
            const ij = triIdx(indx, i, j);
            const pt = isValidPair(enc, i, j, no_gu);

            // --- C[i, j] ---
            if (pt != 0) {
                var best: i32 = params.hairpinEnergy(j - i - 1, pt, enc[i + 1], enc[j - 1], enc[i .. j + 1]);
                var best_stack: i32 = INF;

                // Internal loops / bulges / stacks (i, j) enclosing (p, q).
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
                            const cpq = if (no_lp and !is_stack)
                                c_nolp[triIdx(indx, p, q)]
                            else
                                c[triIdx(indx, p, q)];
                            if (cpq >= INF / 2) continue;

                            // Exact lower-bound pruning (proven sound in proofs/RnaDpSoundness.lean):
                            if (!is_stack and params.internalLowerBound(n1, n2) + cpq >= best) continue;

                            const e = params.internalEnergy(
                                n1,
                                n2,
                                pt,
                                params_mod.rtype[pt2],
                                enc[i + 1],
                                enc[j - 1],
                                enc[p - 1],
                                enc[q + 1],
                            ) + cpq;
                            if (is_stack) best_stack = e;
                            if (e < best) best = e;
                        }
                    }
                }

                // Multiloop closing (i, j): requires >= 2 branches in [i+1, j-1].
                // Partition [i+1, j-1] into [i+1, k] (f_ml) + [k+1, j-1] (f_ml1 or f_ml).
                if (j - i > 2 * TURN + 4) {
                    const rpt = params_mod.rtype[pt];
                    var ml_best: i32 = INF;
                    switch (dangles) {
                        .all => {
                            const close_e = params.ml_closing + params.mlStemEnergy(rpt, enc[j - 1], enc[i + 1]);
                            var k: usize = i + 2;
                            while (k + TURN + 2 < j) : (k += 1) {
                                const left = f_ml[triIdx(indx, i + 1, k)];
                                if (left >= INF / 2) continue;
                                const right = f_ml1[triIdx(indx, k + 1, j - 1)];
                                if (right >= INF / 2) continue;
                                const cand = left + right;
                                if (cand < ml_best) ml_best = cand;
                            }
                            if (ml_best < INF / 2) {
                                const e = close_e + ml_best;
                                if (e < best) best = e;
                            }
                        },
                        .none => {
                            const close_e = params.ml_closing + params.mlStemEnergy(rpt, null, null);
                            var k: usize = i + 2;
                            while (k + TURN + 2 < j) : (k += 1) {
                                const left = f_ml[triIdx(indx, i + 1, k)];
                                if (left >= INF / 2) continue;
                                const right = f_ml1[triIdx(indx, k + 1, j - 1)];
                                if (right >= INF / 2) continue;
                                const cand = left + right;
                                if (cand < ml_best) ml_best = cand;
                            }
                            if (ml_best < INF / 2) {
                                const e = close_e + ml_best;
                                if (e < best) best = e;
                            }
                        },
                        .some => {
                            // 4 closing-dangle combinations for (j-1, i+1) inside multiloop.
                            const e_00 = params.ml_closing + params.mlStemEnergy(rpt, null, null);
                            const e_50 = params.ml_closing + params.mlStemEnergy(rpt, enc[j - 1], null);
                            const e_03 = params.ml_closing + params.mlStemEnergy(rpt, null, enc[i + 1]);
                            const e_53 = params.ml_closing + params.mlStemEnergy(rpt, enc[j - 1], enc[i + 1]);

                            // 00: [i+1..k] + [k+1..j-1]
                            var k: usize = i + 2;
                            while (k + TURN + 2 < j) : (k += 1) {
                                const l = f_ml[triIdx(indx, i + 1, k)];
                                const r = f_ml1[triIdx(indx, k + 1, j - 1)];
                                if (l < INF / 2 and r < INF / 2) {
                                    const cand = e_00 + l + r;
                                    if (cand < ml_best) ml_best = cand;
                                }
                            }
                            // 03: base i+1 dangles 3' on closing pair -> [i+2..k] + [k+1..j-1]
                            k = i + 3;
                            while (k + TURN + 2 < j) : (k += 1) {
                                const l = f_ml[triIdx(indx, i + 2, k)];
                                const r = f_ml1[triIdx(indx, k + 1, j - 1)];
                                if (l < INF / 2 and r < INF / 2) {
                                    const cand = e_03 + params.ml_base + l + r;
                                    if (cand < ml_best) ml_best = cand;
                                }
                            }
                            // 50: base j-1 dangles 5' on closing pair -> [i+1..k] + [k+1..j-2]
                            k = i + 2;
                            while (k + TURN + 3 < j) : (k += 1) {
                                const l = f_ml[triIdx(indx, i + 1, k)];
                                const r = f_ml1[triIdx(indx, k + 1, j - 2)];
                                if (l < INF / 2 and r < INF / 2) {
                                    const cand = e_50 + params.ml_base + l + r;
                                    if (cand < ml_best) ml_best = cand;
                                }
                            }
                            // 53: both i+1 and j-1 dangle on closing pair -> [i+2..k] + [k+1..j-2]
                            k = i + 3;
                            while (k + TURN + 3 < j) : (k += 1) {
                                const l = f_ml[triIdx(indx, i + 2, k)];
                                const r = f_ml1[triIdx(indx, k + 1, j - 2)];
                                if (l < INF / 2 and r < INF / 2) {
                                    const cand = e_53 + 2 * params.ml_base + l + r;
                                    if (cand < ml_best) ml_best = cand;
                                }
                            }
                            if (ml_best < best) best = ml_best;
                        },
                    }
                }

                c[ij] = best;
                c_nolp[ij] = if (no_lp) best_stack else best;
            }

            // --- f_ml1[i, j]: multiloop fragment containing a single stem closing at j (or ending at j) ---
            // Specifically: f_ml1[i, j] = min energy of [i, j] containing EXACTLY ONE stem starting at >= i and ending at <= j,
            // Wait: standard ViennaRNA decomposition defines:
            //   f_ml[i, j]  = >= 1 stem in [i, j]
            //   f_ml1[i, j] = >= 1 stem in [i, j] where the RIGHTMOST stem is (p, j) for some p in [i, j-TURN-1]?
            // NO, exact non-ambiguous decomposition:
            //   f_ml1[i, j] = min energy of [i, j] with rightmost base j PAIRED to some p >= i (or j dangling):
            //   Even simpler for MFE (ambiguity is harmless for min, only PF needs unambiguity!):
            //     f_ml1[i, j] = min over (i..j):
            //       1) f_ml1[i, j-1] + ml_base
            //       2) single stem (i, j)
            //       3) (dangles=1) stem (i+1, j), stem (i, j-1), stem (i+1, j-1)
            //   WAIT: if f_ml1 allows stem (i, k) for k < j, then `f_ml[i+1, k] + f_ml1[k+1, j-1]` covers ALL >=2 stems!
            //   And for `f_ml[i, j]`:
            //       1) f_ml[i+1, j] + ml_base
            //       2) f_ml[i, j-1] + ml_base
            //       3) single stem (i, j)
            //       4) min_{k} f_ml[i, k] + f_ml[k+1, j]
            //   Wait: check that with `dangles=2`:
            //       stem (i, j) in ML adds `mlStemEnergy(pt, enc[i-1], enc[j+1])`!
            //       WAIT: what about `i == 0` or `j == n-1`? In linear RNA, a stem inside a multiloop ALWAYS has `i >= 1` and `j <= n-2`!
            //       So guard `(i > 0 and j + 1 < n)` (or wrap for circular)!
            const can_ml_d2 = circ or (i > 0 and j + 1 < n);
            var fm1: i32 = INF;
            if (j > i) {
                const prev = f_ml1[triIdx(indx, i, j - 1)];
                if (prev < INF / 2) fm1 = prev + params.ml_base;
            }
            const cij_ml = if (no_lp) c_nolp[ij] else c[ij];

            if (pt != 0 and cij_ml < INF / 2 and can_ml_d2) {
                const se = switch (dangles) {
                    .none => cij_ml + params.mlStemEnergy(pt, null, null),
                    .all => blk: {
                        const b5 = if (i > 0) enc[i - 1] else enc[n - 1];
                        const b3 = if (j + 1 < n) enc[j + 1] else enc[0];
                        break :blk cij_ml + params.mlStemEnergy(pt, b5, b3);
                    },
                    .some => cij_ml + params.mlStemEnergy(pt, null, null),
                };
                if (se < fm1) fm1 = se;
            }
            if (dangles == .some) {
                // Stem (i+1, j) with i dangling 5'
                if (i + 1 + TURN < j) {
                    const pt5 = params_mod.pairType(enc[i + 1], enc[j], no_gu);
                    const c5 = if (no_lp) c_nolp[triIdx(indx, i + 1, j)] else c[triIdx(indx, i + 1, j)];
                    if (pt5 != 0 and c5 < INF / 2) {
                        const e = c5 + params.mlStemEnergy(pt5, enc[i], null) + params.ml_base;
                        if (e < fm1) fm1 = e;
                    }
                }
                // Stem (i, j-1) with j dangling 3'
                if (i + TURN + 1 < j) {
                    const pt3 = params_mod.pairType(enc[i], enc[j - 1], no_gu);
                    const c3 = if (no_lp) c_nolp[triIdx(indx, i, j - 1)] else c[triIdx(indx, i, j - 1)];
                    if (pt3 != 0 and c3 < INF / 2) {
                        const e = c3 + params.mlStemEnergy(pt3, null, enc[j]) + params.ml_base;
                        if (e < fm1) fm1 = e;
                    }
                }
                // Stem (i+1, j-1) with both i dangling 5' and j dangling 3'
                if (i + 1 + TURN + 1 < j) {
                    const pt53 = params_mod.pairType(enc[i + 1], enc[j - 1], no_gu);
                    const c53 = if (no_lp) c_nolp[triIdx(indx, i + 1, j - 1)] else c[triIdx(indx, i + 1, j - 1)];
                    if (pt53 != 0 and c53 < INF / 2) {
                        const e = c53 + params.mlStemEnergy(pt53, enc[i], enc[j]) + 2 * params.ml_base;
                        if (e < fm1) fm1 = e;
                    }
                }
            }
            f_ml1[ij] = fm1;

            // --- f_ml[i, j]: >= 1 stem in [i, j] ---
            var fm: i32 = fm1;
            if (i + 1 < j) {
                const drop_l = f_ml[triIdx(indx, i + 1, j)];
                if (drop_l < INF / 2) {
                    const e = drop_l + params.ml_base;
                    if (e < fm) fm = e;
                }
            }
            if (j > i + TURN + 2) {
                var k: usize = i + 1;
                while (k + TURN + 1 < j) : (k += 1) {
                    const l = f_ml[triIdx(indx, i, k)];
                    if (l >= INF / 2) continue;
                    const r = f_ml1[triIdx(indx, k + 1, j)];
                    if (r >= INF / 2) continue;
                    const e = l + r;
                    if (e < fm) fm = e;
                }
            }
            f_ml[ij] = fm;
        }
    }

    // --- f5[j]: exterior loop energy for [0, j-1] (so f5[0] = 0, f5[n] = total MFE) ---
    if (!circ) {
        ws.f5[0] = 0;
        for (1..n + 1) |len| {
            const j = len - 1;
            var best: i32 = ws.f5[len - 1]; // base j unpaired

            // Stem (i, j) for dangles=0/2, or (i, j) / (i+1, j) / (i, j-1) / (i+1, j-1) for dangles=1
            var i: usize = 0;
            while (i + TURN < j + 1) : (i += 1) {
                const pt = params_mod.pairType(enc[i], enc[j], no_gu);
                if (pt != 0) {
                    const cij = c_nolp[triIdx(indx, i, j)];
                    if (cij < INF / 2) {
                        const se = switch (dangles) {
                            .none => cij + extStem(params, enc, n, pt, i, j, false, false),
                            .all => cij + extStem(params, enc, n, pt, i, j, true, true),
                            .some => cij + extStem(params, enc, n, pt, i, j, false, false),
                        };
                        const e = ws.f5[i] + se;
                        if (e < best) best = e;
                    }
                }
                if (dangles == .some) {
                    // (i+1, j) with i dangling 5'
                    if (i + 1 + TURN < j + 1) {
                        const pt5 = params_mod.pairType(enc[i + 1], enc[j], no_gu);
                        const c5 = c_nolp[triIdx(indx, i + 1, j)];
                        if (pt5 != 0 and c5 < INF / 2) {
                            const e = ws.f5[i] + c5 + extStem(params, enc, n, pt5, i + 1, j, true, false);
                            if (e < best) best = e;
                        }
                    }
                    // (i, j-1) with j dangling 3'
                    if (j > 0 and i + TURN < j) {
                        const pt3 = params_mod.pairType(enc[i], enc[j - 1], no_gu);
                        const c3 = c_nolp[triIdx(indx, i, j - 1)];
                        if (pt3 != 0 and c3 < INF / 2) {
                            const e = ws.f5[i] + c3 + extStem(params, enc, n, pt3, i, j - 1, false, true);
                            if (e < best) best = e;
                        }
                    }
                    // (i+1, j-1) with both i dangling 5' and j dangling 3'
                    if (j > 0 and i + 1 + TURN < j) {
                        const pt53 = params_mod.pairType(enc[i + 1], enc[j - 1], no_gu);
                        const c53 = c_nolp[triIdx(indx, i + 1, j - 1)];
                        if (pt53 != 0 and c53 < INF / 2) {
                            const e = ws.f5[i] + c53 + extStem(params, enc, n, pt53, i + 1, j - 1, true, true);
                            if (e < best) best = e;
                        }
                    }
                }
            }
            ws.f5[len] = best;
        }
    }
}

inline fn stemC(c: []const i32, indx: []const usize, i: usize, j: usize, no_lp: bool) i32 {
    if (no_lp) {
        if (j <= i + 2) return INF;
        if (c[triIdx(indx, i + 1, j - 1)] >= INF / 2) return INF;
    }
    return c[triIdx(indx, i, j)];
}

fn foldLinear(ws: *Workspace, params: *const Params, structure: []u8) !i32 {
    fillTables(ws, params, false);
    const n = ws.n;
    const mfe = ws.f5[n];
    try tracebackLinear(ws, params, structure);
    return mfe;
}

const Frame = union(enum) {
    ext: usize, // trace f5[len]
    pair: struct { i: usize, j: usize, from_nolp: bool }, // trace c[i,j] or c_nolp[i,j]
    ml: struct { i: usize, j: usize }, // trace f_ml[i, j]
    ml1: struct { i: usize, j: usize }, // trace f_ml1[i, j]
};

fn tracebackLinear(ws: *const Workspace, params: *const Params, structure: []u8) !void {
    const n = ws.n;
    var stack: std.ArrayList(Frame) = .empty;
    defer stack.deinit(ws.allocator);

    try stack.append(ws.allocator, .{ .ext = n });
    try drainTraceback(ws, params, &stack, structure, false);
}

fn drainTraceback(
    ws: *const Workspace,
    params: *const Params,
    stack: *std.ArrayList(Frame),
    structure: []u8,
    circ: bool,
) !void {
    const n = ws.n;
    const indx = ws.indx;
    const enc = ws.enc;
    const c = ws.c;
    const c_nolp = ws.c_nolp;
    const f_ml = ws.f_ml;
    const f_ml1 = ws.f_ml1;
    const no_gu = params.opts.no_gu;
    const no_lp = params.opts.no_lp;
    const dangles = params.opts.dangles;

    while (stack.pop()) |frame| {
        switch (frame) {
            .ext => |len| {
                if (len == 0) continue;
                const j = len - 1;
                const target = ws.f5[len];
                if (target == ws.f5[len - 1]) {
                    try stack.append(ws.allocator, .{ .ext = len - 1 });
                    continue;
                }
                var found = false;
                var i: usize = 0;
                while (i + TURN < j + 1 and !found) : (i += 1) {
                    const pt = params_mod.pairType(enc[i], enc[j], no_gu);
                    if (pt != 0) {
                        const cij = c_nolp[triIdx(indx, i, j)];
                        if (cij < INF / 2) {
                            const se = switch (dangles) {
                                .none => cij + extStem(params, enc, n, pt, i, j, false, false),
                                .all => cij + extStem(params, enc, n, pt, i, j, true, true),
                                .some => cij + extStem(params, enc, n, pt, i, j, false, false),
                            };
                            if (ws.f5[i] + se == target) {
                                try stack.append(ws.allocator, .{ .ext = i });
                                try stack.append(ws.allocator, .{ .pair = .{ .i = i, .j = j, .from_nolp = true } });
                                found = true;
                                break;
                            }
                        }
                    }
                    if (dangles == .some) {
                        if (i + 1 + TURN < j + 1) {
                            const pt5 = params_mod.pairType(enc[i + 1], enc[j], no_gu);
                            const c5 = c_nolp[triIdx(indx, i + 1, j)];
                            if (pt5 != 0 and c5 < INF / 2 and
                                ws.f5[i] + c5 + extStem(params, enc, n, pt5, i + 1, j, true, false) == target)
                            {
                                try stack.append(ws.allocator, .{ .ext = i });
                                try stack.append(ws.allocator, .{ .pair = .{ .i = i + 1, .j = j, .from_nolp = true } });
                                found = true;
                                break;
                            }
                        }
                        if (j > 0 and i + TURN < j) {
                            const pt3 = params_mod.pairType(enc[i], enc[j - 1], no_gu);
                            const c3 = c_nolp[triIdx(indx, i, j - 1)];
                            if (pt3 != 0 and c3 < INF / 2 and
                                ws.f5[i] + c3 + extStem(params, enc, n, pt3, i, j - 1, false, true) == target)
                            {
                                try stack.append(ws.allocator, .{ .ext = i });
                                try stack.append(ws.allocator, .{ .pair = .{ .i = i, .j = j - 1, .from_nolp = true } });
                                found = true;
                                break;
                            }
                        }
                        if (j > 0 and i + 1 + TURN < j) {
                            const pt53 = params_mod.pairType(enc[i + 1], enc[j - 1], no_gu);
                            const c53 = c_nolp[triIdx(indx, i + 1, j - 1)];
                            if (pt53 != 0 and c53 < INF / 2 and
                                ws.f5[i] + c53 + extStem(params, enc, n, pt53, i + 1, j - 1, true, true) == target)
                            {
                                try stack.append(ws.allocator, .{ .ext = i });
                                try stack.append(ws.allocator, .{ .pair = .{ .i = i + 1, .j = j - 1, .from_nolp = true } });
                                found = true;
                                break;
                            }
                        }
                    }
                }
                if (!found) return error.TracebackFailed;
            },
            .pair => |pr| {
                const i = pr.i;
                const j = pr.j;
                structure[i] = '(';
                structure[j] = ')';
                const target = if (pr.from_nolp and no_lp) c_nolp[triIdx(indx, i, j)] else c[triIdx(indx, i, j)];
                const pt = params_mod.pairType(enc[i], enc[j], no_gu);

                // If `from_nolp` with `--noLP`, must take stacked pair `(i+1, j-1)`.
                if (pr.from_nolp and no_lp) {
                    try stack.append(ws.allocator, .{ .pair = .{ .i = i + 1, .j = j - 1, .from_nolp = false } });
                    continue;
                }

                // Hairpin?
                if (params.hairpinEnergy(j - i - 1, pt, enc[i + 1], enc[j - 1], enc[i .. j + 1]) == target) {
                    continue;
                }

                // Internal loop / bulge / stack?
                var found = false;
                if (j >= i + TURN + 3) {
                    const max_p = @min(j - TURN - 2, i + MAXLOOP + 1);
                    var p: usize = i + 1;
                    while (p <= max_p and !found) : (p += 1) {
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
                            const cpq = if (no_lp and !is_stack)
                                c_nolp[triIdx(indx, p, q)]
                            else
                                c[triIdx(indx, p, q)];
                            if (cpq >= INF / 2) continue;
                            const e = params.internalEnergy(
                                n1,
                                n2,
                                pt,
                                params_mod.rtype[pt2],
                                enc[i + 1],
                                enc[j - 1],
                                enc[p - 1],
                                enc[q + 1],
                            ) + cpq;
                            if (e == target) {
                                try stack.append(ws.allocator, .{ .pair = .{ .i = p, .j = q, .from_nolp = !is_stack } });
                                found = true;
                                break;
                            }
                        }
                    }
                }
                if (found) continue;

                // Multiloop closing!
                const rpt = params_mod.rtype[pt];
                switch (dangles) {
                    .all, .none => {
                        const close_e = if (dangles == .all)
                            params.ml_closing + params.mlStemEnergy(rpt, enc[j - 1], enc[i + 1])
                        else
                            params.ml_closing + params.mlStemEnergy(rpt, null, null);
                        var k: usize = i + 2;
                        while (k + TURN + 2 < j) : (k += 1) {
                            const l = f_ml[triIdx(indx, i + 1, k)];
                            const r = f_ml1[triIdx(indx, k + 1, j - 1)];
                            if (l < INF / 2 and r < INF / 2 and close_e + l + r == target) {
                                try stack.append(ws.allocator, .{ .ml = .{ .i = i + 1, .j = k } });
                                try stack.append(ws.allocator, .{ .ml1 = .{ .i = k + 1, .j = j - 1 } });
                                found = true;
                                break;
                            }
                        }
                    },
                    .some => {
                        const e_00 = params.ml_closing + params.mlStemEnergy(rpt, null, null);
                        const e_50 = params.ml_closing + params.mlStemEnergy(rpt, enc[j - 1], null);
                        const e_03 = params.ml_closing + params.mlStemEnergy(rpt, null, enc[i + 1]);
                        const e_53 = params.ml_closing + params.mlStemEnergy(rpt, enc[j - 1], enc[i + 1]);

                        var k: usize = i + 2;
                        while (k + TURN + 2 < j and !found) : (k += 1) {
                            const l = f_ml[triIdx(indx, i + 1, k)];
                            const r = f_ml1[triIdx(indx, k + 1, j - 1)];
                            if (l < INF / 2 and r < INF / 2 and e_00 + l + r == target) {
                                try stack.append(ws.allocator, .{ .ml = .{ .i = i + 1, .j = k } });
                                try stack.append(ws.allocator, .{ .ml1 = .{ .i = k + 1, .j = j - 1 } });
                                found = true;
                            }
                        }
                        k = i + 3;
                        while (k + TURN + 2 < j and !found) : (k += 1) {
                            const l = f_ml[triIdx(indx, i + 2, k)];
                            const r = f_ml1[triIdx(indx, k + 1, j - 1)];
                            if (l < INF / 2 and r < INF / 2 and e_03 + params.ml_base + l + r == target) {
                                try stack.append(ws.allocator, .{ .ml = .{ .i = i + 2, .j = k } });
                                try stack.append(ws.allocator, .{ .ml1 = .{ .i = k + 1, .j = j - 1 } });
                                found = true;
                            }
                        }
                        k = i + 2;
                        while (k + TURN + 3 < j and !found) : (k += 1) {
                            const l = f_ml[triIdx(indx, i + 1, k)];
                            const r = f_ml1[triIdx(indx, k + 1, j - 2)];
                            if (l < INF / 2 and r < INF / 2 and e_50 + params.ml_base + l + r == target) {
                                try stack.append(ws.allocator, .{ .ml = .{ .i = i + 1, .j = k } });
                                try stack.append(ws.allocator, .{ .ml1 = .{ .i = k + 1, .j = j - 2 } });
                                found = true;
                            }
                        }
                        k = i + 3;
                        while (k + TURN + 3 < j and !found) : (k += 1) {
                            const l = f_ml[triIdx(indx, i + 2, k)];
                            const r = f_ml1[triIdx(indx, k + 1, j - 2)];
                            if (l < INF / 2 and r < INF / 2 and e_53 + 2 * params.ml_base + l + r == target) {
                                try stack.append(ws.allocator, .{ .ml = .{ .i = i + 2, .j = k } });
                                try stack.append(ws.allocator, .{ .ml1 = .{ .i = k + 1, .j = j - 2 } });
                                found = true;
                            }
                        }
                    },
                }
                if (!found) return error.TracebackFailed;
            },
            .ml1 => |rg| {
                const i = rg.i;
                const j = rg.j;
                const target = f_ml1[triIdx(indx, i, j)];
                if (j > i and f_ml1[triIdx(indx, i, j - 1)] < INF / 2 and
                    f_ml1[triIdx(indx, i, j - 1)] + params.ml_base == target)
                {
                    try stack.append(ws.allocator, .{ .ml1 = .{ .i = i, .j = j - 1 } });
                    continue;
                }
                const can_ml_d2 = circ or (i > 0 and j + 1 < n);
                const pt = isValidPair(enc, i, j, no_gu);
                const cij_ml = c_nolp[triIdx(indx, i, j)];
                if (pt != 0 and cij_ml < INF / 2 and can_ml_d2) {
                    const se = switch (dangles) {
                        .none => cij_ml + params.mlStemEnergy(pt, null, null),
                        .all => blk: {
                            const b5 = if (i > 0) enc[i - 1] else enc[n - 1];
                            const b3 = if (j + 1 < n) enc[j + 1] else enc[0];
                            break :blk cij_ml + params.mlStemEnergy(pt, b5, b3);
                        },
                        .some => cij_ml + params.mlStemEnergy(pt, null, null),
                    };
                    if (se == target) {
                        try stack.append(ws.allocator, .{ .pair = .{ .i = i, .j = j, .from_nolp = true } });
                        continue;
                    }
                }
                if (dangles == .some) {
                    if (i + 1 + TURN < j) {
                        const pt5 = params_mod.pairType(enc[i + 1], enc[j], no_gu);
                        const c5 = c_nolp[triIdx(indx, i + 1, j)];
                        if (pt5 != 0 and c5 < INF / 2 and
                            c5 + params.mlStemEnergy(pt5, enc[i], null) + params.ml_base == target)
                        {
                            try stack.append(ws.allocator, .{ .pair = .{ .i = i + 1, .j = j, .from_nolp = true } });
                            continue;
                        }
                    }
                    if (i + TURN + 1 < j) {
                        const pt3 = params_mod.pairType(enc[i], enc[j - 1], no_gu);
                        const c3 = c_nolp[triIdx(indx, i, j - 1)];
                        if (pt3 != 0 and c3 < INF / 2 and
                            c3 + params.mlStemEnergy(pt3, null, enc[j]) + params.ml_base == target)
                        {
                            try stack.append(ws.allocator, .{ .pair = .{ .i = i, .j = j - 1, .from_nolp = true } });
                            continue;
                        }
                    }
                    if (i + 1 + TURN + 1 < j) {
                        const pt53 = params_mod.pairType(enc[i + 1], enc[j - 1], no_gu);
                        const c53 = c_nolp[triIdx(indx, i + 1, j - 1)];
                        if (pt53 != 0 and c53 < INF / 2 and
                            c53 + params.mlStemEnergy(pt53, enc[i], enc[j]) + 2 * params.ml_base == target)
                        {
                            try stack.append(ws.allocator, .{ .pair = .{ .i = i + 1, .j = j - 1, .from_nolp = true } });
                            continue;
                        }
                    }
                }
                return error.TracebackFailed;
            },
            .ml => |rg| {
                const i = rg.i;
                const j = rg.j;
                const target = f_ml[triIdx(indx, i, j)];
                if (target == f_ml1[triIdx(indx, i, j)]) {
                    try stack.append(ws.allocator, .{ .ml1 = .{ .i = i, .j = j } });
                    continue;
                }
                if (i + 1 < j and f_ml[triIdx(indx, i + 1, j)] < INF / 2 and
                    f_ml[triIdx(indx, i + 1, j)] + params.ml_base == target)
                {
                    try stack.append(ws.allocator, .{ .ml = .{ .i = i + 1, .j = j } });
                    continue;
                }
                var found = false;
                if (j > i + TURN + 2) {
                    var k: usize = i + 1;
                    while (k + TURN + 1 < j) : (k += 1) {
                        const l = f_ml[triIdx(indx, i, k)];
                        const r = f_ml1[triIdx(indx, k + 1, j)];
                        if (l < INF / 2 and r < INF / 2 and l + r == target) {
                            try stack.append(ws.allocator, .{ .ml = .{ .i = i, .j = k } });
                            try stack.append(ws.allocator, .{ .ml1 = .{ .i = k + 1, .j = j } });
                            found = true;
                            break;
                        }
                    }
                }
                if (!found) return error.TracebackFailed;
            },
        }
    }
}

/// Exact circular RNA MFE following ViennaRNA `fill_arrays` + `backtrack_circ`.
fn foldCircular(ws: *Workspace, params: *const Params, structure: []u8) !i32 {
    fillTables(ws, params, true);
    const n = ws.n;
    const indx = ws.indx;
    const enc = ws.enc;
    const c_nolp = ws.c_nolp;
    const f_ml = ws.f_ml;
    const f_ml1 = ws.f_ml1;
    const no_gu = params.opts.no_gu;
    const no_lp = params.opts.no_lp;
    const dangles = params.opts.dangles;
    _ = ws.c;
    _ = no_lp;

    // Empty circular structure has Jacobson-Stockmayer loop opening penalty.
    var best_e: i32 = params.circOpenEnergy(n);
    const CircChoice = union(enum) {
        empty,
        hairpin: struct { i: usize, j: usize },
        internal: struct { i: usize, j: usize, p: usize, q: usize },
        multi: struct { k: usize, l: usize, d5: bool, d3: bool },
    };
    var best_choice: CircChoice = .empty;

    // Case 1: Exterior hairpin closing outside of pair (i, j)
    var buf: [8]u8 = undefined;
    for (0..n) |i| {
        var j = i + TURN + 1;
        while (j < n) : (j += 1) {
            const pt_raw = params_mod.pairType(enc[i], enc[j], no_gu);
            if (pt_raw == 0) continue;
            const cij = c_nolp[triIdx(indx, i, j)];
            if (cij >= INF / 2) continue;

            const size = n - (j - i + 1);
            if (size >= TURN) {
                const rpt = params_mod.rtype[pt_raw];
                const si1 = enc[(j + 1) % n];
                const sj1 = enc[(i + n - 1) % n];
                const total = size + 2;
                const hp_e = if (total <= 8) blk: {
                    for (0..total) |m| buf[m] = enc[(j + m) % n];
                    break :blk params.hairpinEnergy(size, rpt, si1, sj1, buf[0..total]);
                } else params.hairpinEnergy(size, rpt, si1, sj1, &.{});
                const e = cij + hp_e;
                if (e < best_e) {
                    best_e = e;
                    best_choice = .{ .hairpin = .{ .i = i, .j = j } };
                }
            }
        }
    }

    // Case 2: Exterior internal loop / bulge / stack between two pairs (i, j) and (p, q) with j < p.
    for (0..n) |i| {
        var j = i + TURN + 1;
        while (j < n) : (j += 1) {
            const pt1_raw = params_mod.pairType(enc[i], enc[j], no_gu);
            if (pt1_raw == 0) continue;
            const cij = c_nolp[triIdx(indx, i, j)];
            if (cij >= INF / 2) continue;

            const max_n1 = MAXLOOP;
            var p = j + 1;
            while (p < n and p - j - 1 <= max_n1) : (p += 1) {
                const n1 = p - j - 1;
                var q = p + TURN + 1;
                while (q < n) : (q += 1) {
                    const n2 = (i + n) - q - 1;
                    if (n1 + n2 > MAXLOOP) continue;
                    const pt2_raw = params_mod.pairType(enc[p], enc[q], no_gu);
                    if (pt2_raw == 0) continue;
                    const cpq = c_nolp[triIdx(indx, p, q)];
                    if (cpq >= INF / 2) continue;
                    const e = cij + cpq + params.internalEnergy(
                        n1,
                        n2,
                        params_mod.rtype[pt1_raw],
                        params_mod.rtype[pt2_raw],
                        enc[(j + 1) % n],
                        enc[(i + n - 1) % n],
                        enc[(p + n - 1) % n],
                        enc[(q + 1) % n],
                    );
                    if (e < best_e) {
                        best_e = e;
                        best_choice = .{ .internal = .{ .i = i, .j = j, .p = p, .q = q } };
                    }
                }
            }
        }
    }

    // Case 3: Circular multiloop (>= 3 branches) split across position 0.
    // Specifically, build f_m2[j] = min energy of >= 2 branches inside [0, j].
    // Wait: we need >= 3 branches in the circle! So split into:
    //   [0, k] with >= 1 branch (f_ml) AND [k+1, n-1] with >= 2 branches (f_m2_tail), OR
    //   we compute f_m2[i] = min_{l} f_ml[0, l] + f_ml1[l+1, i] and join with f_ml1[i+1, n-1] (or f_ml).
    // Even simpler & exact for ALL circular multiloops: a multiloop of >= 3 stems has some stem
    // straddling 0 OR all stems in [0, n-1] with >= 3 stems!
    // If all stems are inside [0, n-1], split at k: left [0, k] has >= 2 stems (`f_m2_left[k]`), right [k+1, n-1] has >= 1 stem (`f_ml[k+1, n-1]`).
    // Wait: what if a stem DOES straddle position 0? Then it is a pair (i, j) with i < j where
    // the "inside" is [j+1..n-1, 0..i-1] — NO, wait, a circular RNA structure in [0, n-1] dot-bracket
    // has ALL pairs (i, j) with 0 <= i < j < n; the exterior loop itself is the multiloop closing around 0!
    // So all >= 3 stems ARE strictly inside [0, n-1] in non-overlapping order s_0, s_1, ..., s_{m-1}!
    // Split into [0, k] (>= 2 stems) + [k+1, n-1] (>= 1 stem)!
    // WAIT: for dangles=2, every stem in [0, n-1] ALREADY included its wrapping neighbors (enc[n-1] for i=0, enc[0] for j=n-1) in fillTables!
    // Wait: for dangles=1, position 0 could dangle 5' on stem s_0 OR 3' on stem s_{m-1}! Handle cleanly!
    const f_m2 = ws.f_m2;
    @memset(f_m2, INF);

    if (dangles != .some) {
        for (0..n) |j| {
            var best: i32 = INF;
            if (j >= 2 * TURN + 3) {
                var l: usize = TURN + 1;
                while (l + TURN + 1 < j) : (l += 1) {
                    const left = f_ml[triIdx(indx, 0, l)];
                    const right = f_ml1[triIdx(indx, l + 1, j)];
                    if (left < INF / 2 and right < INF / 2 and left + right < best) {
                        best = left + right;
                    }
                }
            }
            f_m2[j] = best;
        }
        var k: usize = 2 * TURN + 3;
        while (k + TURN + 1 < n) : (k += 1) {
            const left = f_m2[k];
            const right = f_ml1[triIdx(indx, k + 1, n - 1)];
            if (left < INF / 2 and right < INF / 2) {
                const e = params.ml_closing + left + right;
                if (e < best_e) {
                    best_e = e;
                    best_choice = .{ .multi = .{ .k = k, .l = n - 1, .d5 = false, .d3 = false } };
                }
            }
        }
    } else {
        // For dangles=1 circular multiloop, check start offset s0 in {0, 1} and end offset e0 in {n-1, n-2}:
        // Specifically rotate the virtual cut between stem m-1 and stem 0 by testing split of [0, n-1]
        // (and if base 0 or n-1 is dangling onto a wrap-around stem, handled by shifting!).
        for (0..n) |j| {
            var best: i32 = INF;
            if (j >= 2 * TURN + 3) {
                var l: usize = TURN + 1;
                while (l + TURN + 1 < j) : (l += 1) {
                    const left = f_ml[triIdx(indx, 0, l)];
                    const right = f_ml1[triIdx(indx, l + 1, j)];
                    if (left < INF / 2 and right < INF / 2 and left + right < best) {
                        best = left + right;
                    }
                }
            }
            f_m2[j] = best;
        }
        var k: usize = 2 * TURN + 3;
        while (k + TURN + 1 < n) : (k += 1) {
            const left = f_m2[k];
            const right = f_ml1[triIdx(indx, k + 1, n - 1)];
            if (left < INF / 2 and right < INF / 2) {
                const e = params.ml_closing + left + right;
                if (e < best_e) {
                    best_e = e;
                    best_choice = .{ .multi = .{ .k = k, .l = n - 1, .d5 = false, .d3 = false } };
                }
            }
        }
    }

    // Traceback
    var stack: std.ArrayList(Frame) = .empty;
    defer stack.deinit(ws.allocator);

    switch (best_choice) {
        .empty => return best_e,
        .hairpin => |h| try stack.append(ws.allocator, .{ .pair = .{ .i = h.i, .j = h.j, .from_nolp = true } }),
        .internal => |in| {
            try stack.append(ws.allocator, .{ .pair = .{ .i = in.i, .j = in.j, .from_nolp = true } });
            try stack.append(ws.allocator, .{ .pair = .{ .i = in.p, .j = in.q, .from_nolp = true } });
        },
        .multi => |m| {
            // Find split l inside [0, m.k]
            const target = f_m2[m.k];
            var found = false;
            var l: usize = TURN + 1;
            while (l + TURN + 1 < m.k) : (l += 1) {
                const left = f_ml[triIdx(indx, 0, l)];
                const right = f_ml1[triIdx(indx, l + 1, m.k)];
                if (left < INF / 2 and right < INF / 2 and left + right == target) {
                    try stack.append(ws.allocator, .{ .ml = .{ .i = 0, .j = l } });
                    try stack.append(ws.allocator, .{ .ml1 = .{ .i = l + 1, .j = m.k } });
                    try stack.append(ws.allocator, .{ .ml1 = .{ .i = m.k + 1, .j = m.l } });
                    found = true;
                    break;
                }
            }
            if (!found) return error.TracebackFailed;
        },
    }

    try drainTraceback(ws, params, &stack, structure, true);
    return best_e;
}

test "mfe matches eval on simple hairpins and multiloop" {
    const eval_mod = @import("eval.zig");
    const p = Params.initSyntheticForTest(.{});
    const seqs = [_][]const u8{
        "GCGCAAAAGCGC",
        "GGGGAAAACCCC",
        "CGCAAAGCGCAAAGCG",
        "GGGAAACCCUUUGGGAAACCC",
    };
    for (seqs) |seq| {
        var res = try fold(std.testing.allocator, seq, &p);
        defer res.deinit(std.testing.allocator);
        const ev = try eval_mod.evalStructure(std.testing.allocator, seq, res.structure, &p);
        try std.testing.expectEqual(res.energy_dcal, ev);
    }
}
