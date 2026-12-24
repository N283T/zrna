//! Exact Turner 2004 RNA thermodynamic parameters (integer dcal/mol = 0.01 kcal/mol).
//!
//! Mirrors ViennaRNA's `scale_parameters` and loop energy functions:
//! - Base encoding: `0 = N/other`, `1 = A`, `2 = C`, `3 = G`, `4 = U/T`.
//! - Pair type encoding: `0 = forbidden`, `1 = CG`, `2 = GC`, `3 = GU`, `4 = UG`,
//!   `5 = AU`, `6 = UA`, `7 = non-canonical (eval only)`.
//! - Temperature scaling: `dG(T) = round(dH - (dH - dG37) * (T + K0) / T_measure)`.

const std = @import("std");
const par_parser = @import("par_parser.zig");
const RawParamTable = par_parser.RawParamTable;
const SpecialLoopTable = par_parser.SpecialLoopTable;

pub const INF: i32 = 10_000_000;
pub const TURN: usize = 3; // minimum number of unpaired bases in a hairpin loop
pub const MAXLOOP: usize = 30; // maximum internal/bulge loop size

pub const Dangles = enum(u8) {
    none = 0,
    some = 1,
    all = 2,
};

pub const ModelOptions = struct {
    temperature: f64 = 37.0,
    dangles: Dangles = .all,
    no_lp: bool = false,
    no_gu: bool = false,
    circ: bool = false,
    special_hp: bool = true,
};

/// Base lookup: 0=N, 1=A, 2=C, 3=G, 4=U.
pub inline fn encodeBase(ch: u8) u8 {
    return switch (ch) {
        'A', 'a' => 1,
        'C', 'c' => 2,
        'G', 'g' => 3,
        'U', 'u', 'T', 't' => 4,
        else => 0,
    };
}

pub inline fn decodeBase(b: u8) u8 {
    return switch (b) {
        1 => 'A',
        2 => 'C',
        3 => 'G',
        4 => 'U',
        else => 'N',
    };
}

/// Pair type lookup matching ViennaRNA `BP_pair[5][5]`.
pub const bp_pair = [5][5]u8{
    .{ 0, 0, 0, 0, 0 },
    .{ 0, 0, 0, 0, 5 }, // A-U
    .{ 0, 0, 0, 1, 0 }, // C-G
    .{ 0, 0, 2, 0, 3 }, // G-C, G-U
    .{ 0, 6, 0, 4, 0 }, // U-A, U-G
};

/// Reversed pair type matching ViennaRNA `rtype[8]`.
pub const rtype = [8]u8{ 0, 2, 1, 4, 3, 6, 5, 7 };

/// Encode a sequence (upper/lowercase, T mapped to U) into base codes `0..4`.
pub fn encodeSeq(allocator: std.mem.Allocator, seq: []const u8) ![]u8 {
    const out = try allocator.alloc(u8, seq.len);
    for (seq, 0..) |ch, i| {
        out[i] = encodeBase(ch);
    }
    return out;
}

/// Check if `(b1, b2)` can form a canonical pair under `opts`.
pub inline fn pairType(b1: u8, b2: u8, no_gu: bool) u8 {
    const pt = bp_pair[b1][b2];
    if (no_gu and (pt == 3 or pt == 4)) return 0;
    return pt;
}

/// Pair type for structure evaluation (allows non-canonical as type 7, matching ViennaRNA).
pub inline fn evalPairType(b1: u8, b2: u8) u8 {
    const pt = bp_pair[b1][b2];
    return if (pt != 0) pt else 7;
}

/// Map base code `1..4` to `int22` index `0..3`; fallback to `0` (A) for `N`.
inline fn int22Base(b: u8) usize {
    return if (b >= 1 and b <= 4) @as(usize, b - 1) else 0;
}

/// Match ViennaRNA `scale_params` C truncation: `(int)(dH - (dH - dG37) * TT)`.
inline fn scaleEnergy(dg37: i16, dh: i16, tt: f64) i32 {
    if (dg37 >= par_parser.INF16) return INF;
    const dgf: f64 = @floatFromInt(dg37);
    const dhf: f64 = @floatFromInt(dh);
    const val = dhf - (dhf - dgf) * tt;
    return @intFromFloat(val);
}

const EXP_LUT_MIN: i32 = -1200;
const EXP_LUT_MAX: i32 = 2400;
const EXP_LUT_LEN: usize = @intCast(EXP_LUT_MAX - EXP_LUT_MIN + 1);

pub const ScaledSpecialLoop = struct {
    seq: [8]u8 = @splat(0),
    len: u8 = 0,
    energy: i32 = 0,

    pub fn seqSlice(self: *const ScaledSpecialLoop) []const u8 {
        return self.seq[0..self.len];
    }
};

pub const ScaledSpecialTable = struct {
    items: [par_parser.MAX_SPECIAL_LOOPS]ScaledSpecialLoop = @splat(.{}),
    len: usize = 0,

    pub fn slice(self: *const ScaledSpecialTable) []const ScaledSpecialLoop {
        return self.items[0..self.len];
    }
};

fn scaleSpecialTable(src: *const SpecialLoopTable, tt: f64) ScaledSpecialTable {
    var out: ScaledSpecialTable = .{ .len = src.len };
    for (0..src.len) |idx| {
        const sp = src.items[idx];
        out.items[idx] = .{
            .seq = sp.seq,
            .len = sp.len,
            .energy = scaleEnergy(sp.dg37, sp.dh, tt),
        };
    }
    return out;
}

pub const Params = struct {
    opts: ModelOptions,
    temperature_k: f64,
    kt: f64, // RT in kcal/mol
    inv_kt_dcal: f64, // 1 / (100 * RT) for exp(-E / 100RT)

    // Indexed with 1-based pair types `1..7` (index 0 unused).
    stack: [8][8]i32,
    mismatch_h: [8][5][5]i32,
    mismatch_i: [8][5][5]i32,
    mismatch_1n_i: [8][5][5]i32,
    mismatch_23_i: [8][5][5]i32,
    mismatch_m: [8][5][5]i32,
    mismatch_ext: [8][5][5]i32,
    dangle5: [8][5]i32,
    dangle3: [8][5]i32,

    int11: [8][8][5][5]i32,
    int21: [8][8][5][5][5]i32,
    int22: [8][8][4][4][4][4]i32,

    hairpin: [31]i32,
    bulge: [31]i32,
    internal: [31]i32,

    ml_base: i32,
    ml_closing: i32,
    ml_intern: [8]i32,
    ninio: i32,
    max_ninio: i32,
    duplex_init: i32,
    terminal_au: i32,
    lxc: f64,
    ggg_bonus: i32,

    triloops: ScaledSpecialTable,
    tetraloops: ScaledSpecialTable,
    hexaloops: ScaledSpecialTable,

    // Precomputed lower bound on stack / mismatch / internal terms for pruning.
    min_internal_closing: i32,
    // L1-cached exp(-e / (100 * RT)) lookup table for McCaskill PF inner loops.
    exp_lut: [EXP_LUT_LEN]f64,

    pub fn initFromRaw(raw: *const RawParamTable, opts: ModelOptions) Params {
        const t_k = opts.temperature + raw.k0;
        const tt = t_k / raw.t_measure_k;
        const kt = t_k * raw.gas_const_kcal;

        var p: Params = undefined;
        p.opts = opts;
        p.temperature_k = t_k;
        p.kt = kt;
        p.inv_kt_dcal = 1.0 / (kt * 100.0);

        p.stack = std.mem.zeroes([8][8]i32);
        p.mismatch_h = std.mem.zeroes([8][5][5]i32);
        p.mismatch_i = std.mem.zeroes([8][5][5]i32);
        p.mismatch_1n_i = std.mem.zeroes([8][5][5]i32);
        p.mismatch_23_i = std.mem.zeroes([8][5][5]i32);
        p.mismatch_m = std.mem.zeroes([8][5][5]i32);
        p.mismatch_ext = std.mem.zeroes([8][5][5]i32);
        p.dangle5 = std.mem.zeroes([8][5]i32);
        p.dangle3 = std.mem.zeroes([8][5]i32);
        p.int11 = std.mem.zeroes([8][8][5][5]i32);
        p.int21 = std.mem.zeroes([8][8][5][5][5]i32);
        p.int22 = std.mem.zeroes([8][8][4][4][4][4]i32);

        for (0..7) |i| {
            for (0..7) |j| {
                const idx = i * 7 + j;
                p.stack[i + 1][j + 1] = scaleEnergy(raw.stack_dg37[idx], raw.stack_dh[idx], tt);
            }
        }

        for (0..7) |t| {
            for (0..5) |b1| {
                for (0..5) |b2| {
                    const idx = (t * 5 + b1) * 5 + b2;
                    p.mismatch_h[t + 1][b1][b2] = scaleEnergy(raw.mismatch_hairpin_dg37[idx], raw.mismatch_hairpin_dh[idx], tt);
                    p.mismatch_i[t + 1][b1][b2] = scaleEnergy(raw.mismatch_internal_dg37[idx], raw.mismatch_internal_dh[idx], tt);
                    p.mismatch_1n_i[t + 1][b1][b2] = scaleEnergy(raw.mismatch_internal_1n_dg37[idx], raw.mismatch_internal_1n_dh[idx], tt);
                    p.mismatch_23_i[t + 1][b1][b2] = scaleEnergy(raw.mismatch_internal_23_dg37[idx], raw.mismatch_internal_23_dh[idx], tt);
                    p.mismatch_m[t + 1][b1][b2] = scaleEnergy(raw.mismatch_multi_dg37[idx], raw.mismatch_multi_dh[idx], tt);
                    p.mismatch_ext[t + 1][b1][b2] = scaleEnergy(raw.mismatch_exterior_dg37[idx], raw.mismatch_exterior_dh[idx], tt);
                }
            }
        }

        for (0..7) |t| {
            for (0..5) |b| {
                const idx = t * 5 + b;
                p.dangle5[t + 1][b] = scaleEnergy(raw.dangle5_dg37[idx], raw.dangle5_dh[idx], tt);
                p.dangle3[t + 1][b] = scaleEnergy(raw.dangle3_dg37[idx], raw.dangle3_dh[idx], tt);
            }
        }

        for (0..7) |t1| {
            for (0..7) |t2| {
                for (0..5) |b1| {
                    for (0..5) |b2| {
                        const idx = (((t1 * 7 + t2) * 5) + b1) * 5 + b2;
                        p.int11[t1 + 1][t2 + 1][b1][b2] = scaleEnergy(raw.int11_dg37[idx], raw.int11_dh[idx], tt);
                    }
                }
            }
        }

        for (0..7) |t1| {
            for (0..7) |t2| {
                for (0..5) |b1| {
                    for (0..5) |b2| {
                        for (0..5) |b3| {
                            const idx = ((((t1 * 7 + t2) * 5 + b1) * 5) + b2) * 5 + b3;
                            p.int21[t1 + 1][t2 + 1][b1][b2][b3] = scaleEnergy(raw.int21_dg37[idx], raw.int21_dh[idx], tt);
                        }
                    }
                }
            }
        }

        for (0..6) |t1| {
            for (0..6) |t2| {
                for (0..4) |a| {
                    for (0..4) |b| {
                        for (0..4) |c| {
                            for (0..4) |d| {
                                const idx = (((((t1 * 6 + t2) * 4 + a) * 4 + b) * 4) + c) * 4 + d;
                                p.int22[t1 + 1][t2 + 1][a][b][c][d] = scaleEnergy(raw.int22_dg37[idx], raw.int22_dh[idx], tt);
                            }
                        }
                    }
                }
            }
        }

        for (0..31) |k| {
            p.hairpin[k] = scaleEnergy(raw.hairpin_dg37[k], raw.hairpin_dh[k], tt);
            p.bulge[k] = scaleEnergy(raw.bulge_dg37[k], raw.bulge_dh[k], tt);
            p.internal[k] = scaleEnergy(raw.internal_dg37[k], raw.internal_dh[k], tt);
        }

        p.ml_base = scaleEnergy(raw.ml_base_dg37, raw.ml_base_dh, tt);
        p.ml_closing = scaleEnergy(raw.ml_closing_dg37, raw.ml_closing_dh, tt);
        const mli = scaleEnergy(raw.ml_intern_dg37, raw.ml_intern_dh, tt);
        for (0..8) |t| {
            p.ml_intern[t] = mli;
        }
        p.ninio = scaleEnergy(raw.ninio_dg37, raw.ninio_dh, tt);
        p.max_ninio = raw.max_ninio;
        p.duplex_init = scaleEnergy(raw.duplex_init_dg37, raw.duplex_init_dh, tt);
        p.terminal_au = scaleEnergy(raw.terminal_au_dg37, raw.terminal_au_dh, tt);
        p.lxc = raw.lxc37 * tt;
        p.ggg_bonus = scaleEnergy(raw.ggg_bonus_dg37, raw.ggg_bonus_dh, tt);

        p.triloops = scaleSpecialTable(&raw.triloops, tt);
        p.tetraloops = scaleSpecialTable(&raw.tetraloops, tt);
        p.hexaloops = scaleSpecialTable(&raw.hexaloops, tt);

        // Compute conservative global lower bound on internal-loop closing energy for DP pruning.
        var min_e: i32 = 0;
        for (1..7) |t1| {
            for (1..7) |t2| {
                if (p.stack[t1][t2] < min_e) min_e = p.stack[t1][t2];
                for (0..5) |b1| {
                    for (0..5) |b2| {
                        if (p.int11[t1][t2][b1][b2] < min_e) min_e = p.int11[t1][t2][b1][b2];
                    }
                }
                for (0..4) |a| {
                    for (0..4) |b| {
                        for (0..4) |c| {
                            for (0..4) |d| {
                                if (p.int22[t1][t2][a][b][c][d] < min_e) min_e = p.int22[t1][t2][a][b][c][d];
                            }
                        }
                    }
                }
            }
        }
        var min_mmi: i32 = 0;
        for (1..7) |t| {
            for (0..5) |b1| {
                for (0..5) |b2| {
                    if (p.mismatch_i[t][b1][b2] < min_mmi) min_mmi = p.mismatch_i[t][b1][b2];
                    if (p.mismatch_23_i[t][b1][b2] < min_mmi) min_mmi = p.mismatch_23_i[t][b1][b2];
                    if (p.mismatch_1n_i[t][b1][b2] < min_mmi) min_mmi = p.mismatch_1n_i[t][b1][b2];
                }
            }
        }
        const min_gen = p.internal[2] + 2 * min_mmi;
        if (min_gen < min_e) min_e = min_gen;
        p.min_internal_closing = min_e;

        for (0..EXP_LUT_LEN) |idx| {
            const e = EXP_LUT_MIN + @as(i32, @intCast(idx));
            p.exp_lut[idx] = @exp(-@as(f64, @floatFromInt(e)) * p.inv_kt_dcal);
        }

        return p;
    }

    /// Initialize parameters from a deterministic synthetic model (for offline unit tests only).
    pub fn initSyntheticForTest(opts: ModelOptions) Params {
        var raw: RawParamTable = undefined;
        par_parser.initSyntheticTestTable(&raw);
        return initFromRaw(&raw, opts);
    }

    inline fn matchSpecial(seq_slice: []const u8, table: *const ScaledSpecialTable) ?i32 {
        for (table.slice()) |*sp| {
            const sp_seq = sp.seqSlice();
            if (sp_seq.len != seq_slice.len) continue;
            var ok = true;
            for (sp_seq, 0..) |ch, k| {
                if (decodeBase(seq_slice[k]) != ch) {
                    ok = false;
                    break;
                }
            }
            if (ok) return sp.energy;
        }
        return null;
    }

    /// Exact ViennaRNA `E_Hairpin` energy for loop of `size = j - i - 1` closed by `(i, j)` of type `pt`.
    /// `seq` is encoded bases `0..4`, `i < j`.
    pub fn hairpinEnergy(self: *const Params, size: usize, pt: u8, si1: u8, sj1: u8, seq_ij: []const u8) i32 {
        if (size < TURN) return INF;
        if (pt == 0) return INF;

        if (self.opts.special_hp) {
            if (size == 3 and seq_ij.len == 5) {
                if (matchSpecial(seq_ij, &self.triloops)) |e| return e;
            } else if (size == 4 and seq_ij.len == 6) {
                if (matchSpecial(seq_ij, &self.tetraloops)) |e| return e;
            } else if (size == 6 and seq_ij.len == 8) {
                if (matchSpecial(seq_ij, &self.hexaloops)) |e| return e;
            }
        }

        var energy: i32 = if (size <= 30)
            self.hairpin[size]
        else
            self.hairpin[30] + @as(i32, @intFromFloat(self.lxc * @log(@as(f64, @floatFromInt(size)) / 30.0)));

        if (size == 3) {
            // Size-3 hairpin adds TerminalAU for non-CG/GC closing pairs (types > 2).
            if (pt > 2) energy += self.terminal_au;
        } else {
            energy += self.mismatch_h[pt][si1][sj1];
        }
        return energy;
    }

    /// Exact ViennaRNA `E_IntLoop` energy for closing pair `(i, j)` of type `t1` and inner pair `(p, q)` of type `t2_raw`.
    /// Note: `t2` passed to ViennaRNA `E_IntLoop` is `rtype[t2_raw]`.
    pub fn internalEnergy(
        self: *const Params,
        n1: usize,
        n2: usize,
        t1: u8,
        t2_rev: u8,
        si1: u8,
        sj1: u8,
        sp1: u8,
        sq1: u8,
    ) i32 {
        if (t1 == 0 or t2_rev == 0) return INF;
        const nl = @min(n1, n2);
        const ns = @max(n1, n2);
        if (ns == 0) {
            // Stack
            return self.stack[t1][t2_rev];
        }

        var energy: i32 = undefined;
        if (nl == 0) {
            // Bulge
            energy = if (ns <= 30)
                self.bulge[ns]
            else
                self.bulge[30] + @as(i32, @intFromFloat(self.lxc * @log(@as(f64, @floatFromInt(ns)) / 30.0)));
            if (ns == 1) {
                energy += self.stack[t1][t2_rev];
            } else {
                if (t1 > 2) energy += self.terminal_au;
                if (t2_rev > 2) energy += self.terminal_au;
            }
            return energy;
        }

        // Internal loop (nl >= 1)
        if (ns == 1) {
            // 1x1 internal loop
            return self.int11[t1][t2_rev][si1][sj1];
        }
        if (ns == 2 and nl == 1) {
            // 1x2 or 2x1 internal loop
            if (n1 == 1) {
                return self.int21[t1][t2_rev][si1][sq1][sj1];
            } else {
                return self.int21[t2_rev][t1][sq1][si1][sp1];
            }
        }
        if (n1 == 2 and n2 == 2) {
            // 2x2 internal loop
            if (t1 <= 6 and t2_rev <= 6) {
                return self.int22[t1][t2_rev][int22Base(si1)][int22Base(sp1)][int22Base(sq1)][int22Base(sj1)];
            }
            // Non-canonical fallback (eval only)
            return self.internal[4] + self.mismatch_i[t1][si1][sj1] + self.mismatch_i[t2_rev][sq1][sp1];
        }

        // Generic internal loop
        const total = n1 + n2;
        energy = if (total <= 30)
            self.internal[total]
        else
            self.internal[30] + @as(i32, @intFromFloat(self.lxc * @log(@as(f64, @floatFromInt(total)) / 30.0)));

        const asym: i32 = @intCast(ns - nl);
        energy += @min(self.max_ninio, asym * self.ninio);

        if (nl == 1) {
            // 1xn mismatch
            energy += self.mismatch_1n_i[t1][si1][sj1] + self.mismatch_1n_i[t2_rev][sq1][sp1];
        } else if (nl == 2 and ns == 3) {
            // 2x3 mismatch
            energy += self.mismatch_23_i[t1][si1][sj1] + self.mismatch_23_i[t2_rev][sq1][sp1];
        } else {
            energy += self.mismatch_i[t1][si1][sj1] + self.mismatch_i[t2_rev][sq1][sp1];
        }
        return energy;
    }

    /// Exact ViennaRNA `E_MLstem` energy for a stem of pair type `pt` inside a multiloop.
    /// `si1` is the unpaired base 5' of `i` (`-1` represented by `null`), `sj1` is 3' of `j` (`null` if none).
    pub fn mlStemEnergy(self: *const Params, pt: u8, si1: ?u8, sj1: ?u8) i32 {
        var energy: i32 = self.ml_intern[pt];
        if (pt > 2) energy += self.terminal_au;

        if (si1 != null and sj1 != null) {
            energy += self.mismatch_m[pt][si1.?][sj1.?];
        } else if (si1) |b5| {
            energy += self.dangle5[pt][b5];
        } else if (sj1) |b3| {
            energy += self.dangle3[pt][b3];
        }
        return energy;
    }

    /// Exact ViennaRNA `E_ExtLoop` energy for a stem of pair type `pt` in the exterior loop.
    pub fn extStemEnergy(self: *const Params, pt: u8, si1: ?u8, sj1: ?u8) i32 {
        var energy: i32 = if (pt > 2) self.terminal_au else 0;

        if (si1 != null and sj1 != null) {
            energy += self.mismatch_ext[pt][si1.?][sj1.?];
        } else if (si1) |b5| {
            energy += self.dangle5[pt][b5];
        } else if (sj1) |b3| {
            energy += self.dangle3[pt][b3];
        }
        return energy;
    }

    /// Exact ViennaRNA `exp_E_*` Boltzmann factor for energy `e` (in dcal/mol).
    pub inline fn boltzmann(self: *const Params, e: i32) f64 {
        if (e >= INF / 2) return 0.0;
        if (e >= EXP_LUT_MIN and e <= EXP_LUT_MAX) {
            return self.exp_lut[@intCast(e - EXP_LUT_MIN)];
        }
        return @exp(-@as(f64, @floatFromInt(e)) * self.inv_kt_dcal);
    }

    /// Circular RNA empty-structure (fully open loop) entropy penalty matching ViennaRNA.
    pub inline fn circOpenEnergy(self: *const Params, n: usize) i32 {
        if (n == 0) return 0;
        const val = self.kt * 150.0 * @log(@as(f64, @floatFromInt(n)));
        return @intFromFloat(@floor(val + 0.5));
    }

    /// Lower bound on `internalEnergy(n1, n2, t1, t2_rev, ...)` given only `(n1, n2)` for exact pruning.
    pub inline fn internalLowerBound(self: *const Params, n1: usize, n2: usize) i32 {
        const nl = @min(n1, n2);
        const ns = @max(n1, n2);
        if (ns == 0) return self.min_internal_closing;
        if (nl == 0) {
            const b = if (ns <= 30) self.bulge[ns] else self.bulge[30];
            return if (ns == 1) b + self.min_internal_closing else b;
        }
        if (ns <= 2) return self.min_internal_closing;
        const total = n1 + n2;
        const base = if (total <= 30) self.internal[total] else self.internal[30];
        const asym: i32 = @intCast(ns - nl);
        const nin = @min(self.max_ninio, asym * self.ninio);
        return base + nin + (self.min_internal_closing - self.internal[2]);
    }
};

test "params initSyntheticForTest basic values" {
    const p = Params.initSyntheticForTest(.{});
    try std.testing.expectEqual(@as(i32, -300), p.stack[1][2]);
    try std.testing.expectEqual(@as(i32, -300), p.stack[2][2]);
    try std.testing.expectEqual(@as(i32, 900), p.ml_closing);
    try std.testing.expectEqual(@as(i32, -50), p.ml_intern[1]);
    try std.testing.expectEqual(@as(i32, 0), p.ml_base);
    try std.testing.expectEqual(@as(i32, 50), p.terminal_au);
    try std.testing.expectEqual(@as(i32, 60), p.ninio);
}
