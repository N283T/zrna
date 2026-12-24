//! Exact Turner 2004 RNA secondary structure free energy evaluation (integer dcal/mol).
//!
//! Mirrors ViennaRNA's `eval_structure` for linear and circular structures with
//! dangling-end modes `0`, `1`, and `2`, including exact `dangles=1` shared-base
//! conflict resolution.

const std = @import("std");
const params_mod = @import("params.zig");
const Params = params_mod.Params;
const INF = params_mod.INF;
const Dangles = params_mod.Dangles;

pub const EvalError = error{
    UnbalancedStructure,
    LengthMismatch,
    OutOfMemory,
};

/// Parse a dot-bracket string into a 0-based `pair_table` (`pair_table[i] = j`, or `null` if unpaired).
/// Supports `()` only (nested secondary structure).
pub fn parseDotBracket(allocator: std.mem.Allocator, ss: []const u8) EvalError![]?usize {
    const pt = try allocator.alloc(?usize, ss.len);
    errdefer allocator.free(pt);
    @memset(pt, null);

    var stack: std.ArrayList(usize) = .empty;
    defer stack.deinit(allocator);

    for (ss, 0..) |ch, i| {
        switch (ch) {
            '(' => try stack.append(allocator, i),
            ')' => {
                const open = stack.pop() orelse return error.UnbalancedStructure;
                pt[open] = i;
                pt[i] = open;
            },
            '.' => {},
            else => return error.UnbalancedStructure,
        }
    }
    if (stack.items.len != 0) return error.UnbalancedStructure;
    return pt;
}

/// Evaluate the exact free energy (dcal/mol) of a linear or circular `(seq, dot_bracket)`.
pub fn evalStructure(
    allocator: std.mem.Allocator,
    seq: []const u8,
    ss: []const u8,
    params: *const Params,
) EvalError!i32 {
    if (seq.len != ss.len) return error.LengthMismatch;
    if (seq.len == 0) return 0;

    const pt = try parseDotBracket(allocator, ss);
    defer allocator.free(pt);

    const enc = try params_mod.encodeSeq(allocator, seq);
    defer allocator.free(enc);

    return evalEncoded(allocator, enc, pt, params);
}

/// Evaluate the exact free energy (dcal/mol) given pre-encoded sequence `0..4` and `pair_table`.
pub fn evalEncoded(
    allocator: std.mem.Allocator,
    enc: []const u8,
    pt: []const ?usize,
    params: *const Params,
) !i32 {
    const n = enc.len;
    if (n == 0) return 0;

    // Collect top-level stems closing in the exterior loop.
    var total: i32 = 0;

    var ext_stems: std.ArrayList(Stem) = .empty;
    defer ext_stems.deinit(allocator);

    var idx: usize = 0;
    while (idx < n) {
        if (pt[idx]) |j| {
            if (j > idx) {
                try ext_stems.append(allocator, .{ .i = idx, .j = j });
                total = addSat(total, evalPair(enc, pt, idx, j, params));
                idx = j + 1;
                continue;
            }
        }
        idx += 1;
    }

    if (params.opts.circ) {
        // Circular RNA exterior loop.
        total = addSat(total, evalCircularExterior(enc, ext_stems.items, params));
    } else {
        // Linear RNA exterior loop.
        total = addSat(total, evalLinearExterior(enc, ext_stems.items, params));
    }

    return total;
}

inline fn addSat(a: i32, b: i32) i32 {
    if (a >= INF / 2 or b >= INF / 2) return INF;
    return a + b;
}

/// Evaluate the loop energy closed by pair `(i, j)` and recursively all enclosed loops.
fn evalPair(enc: []const u8, pt: []const ?usize, i: usize, j: usize, params: *const Params) i32 {
    const t1 = params_mod.evalPairType(enc[i], enc[j]);

    // Scan strictly inside (i+1 .. j-1) for direct child stems.
    var p: usize = i + 1;
    var first_p: ?usize = null;
    var first_q: ?usize = null;
    var num_branches: usize = 0;
    var energy: i32 = 0;

    while (p < j) {
        if (pt[p]) |q| {
            if (q > p and q < j) {
                if (num_branches == 0) {
                    first_p = p;
                    first_q = q;
                }
                num_branches += 1;
                energy = addSat(energy, evalPair(enc, pt, p, q, params));
                p = q + 1;
                continue;
            }
        }
        p += 1;
    }

    if (num_branches == 0) {
        // Hairpin loop
        const size = j - i - 1;
        return params.hairpinEnergy(size, t1, enc[i + 1], enc[j - 1], enc[i .. j + 1]);
    }

    if (num_branches == 1) {
        // Stack, bulge, or internal loop
        const fp = first_p.?;
        const fq = first_q.?;
        const t2_raw = params_mod.evalPairType(enc[fp], enc[fq]);
        const t2_rev = params_mod.rtype[t2_raw];
        const n1 = fp - i - 1;
        const n2 = j - fq - 1;
        const loop_e = params.internalEnergy(
            n1,
            n2,
            t1,
            t2_rev,
            enc[i + 1],
            enc[j - 1],
            enc[fp - 1],
            enc[fq + 1],
        );
        return addSat(energy, loop_e);
    }

    // Multiloop closed by (i, j) with `num_branches` inner stems.
    const ml_e = evalMultiLoop(enc, pt, i, j, num_branches, params);
    return addSat(energy, ml_e);
}

const Stem = struct { i: usize, j: usize };

/// Exact ViennaRNA `E_ExtLoop` for linear exterior loop with `dangles = 0|1|2`.
fn evalLinearExterior(enc: []const u8, stems: []const Stem, params: *const Params) i32 {
    const n = enc.len;
    if (stems.len == 0) return 0;

    switch (params.opts.dangles) {
        .none => {
            var e: i32 = 0;
            for (stems) |s| {
                const t = params_mod.evalPairType(enc[s.i], enc[s.j]);
                e += params.extStemEnergy(t, null, null);
            }
            return e;
        },
        .all => {
            var e: i32 = 0;
            for (stems) |s| {
                const t = params_mod.evalPairType(enc[s.i], enc[s.j]);
                const si1: ?u8 = if (s.i > 0) enc[s.i - 1] else null;
                const sj1: ?u8 = if (s.j + 1 < n) enc[s.j + 1] else null;
                e += params.extStemEnergy(t, si1, sj1);
            }
            return e;
        },
        .some => {
            // Exact ViennaRNA dangles=1 DP over exterior stems:
            // At each stem k, a single unpaired base between stem k-1 and stem k
            // can dangle 3' of stem k-1 OR 5' of stem k (never both).
            // With >= 2 unpaired bases, both get their respective dangle.
            // State: best energy when stem k's 3' base was NOT used / used (for k-1).
            // Wait: simpler exact DP over stems!
            // `dp0` = best up to stem k with base (s.j+1) free (only relevant if next gap == 1).
            // Specifically for stem k:
            //   left_free: s.i - 1 exists and not taken by prev stem's 3' dangle.
            //   gap_prev = s.i - prev.j - 1
            // We track `e_no3` (prev stem did NOT take its 3' dangle) and `e_yes3` (prev stem took its 3' dangle).
            const m = stems.len;
            var e_no3: i32 = 0;
            var e_yes3: i32 = INF;

            for (stems, 0..) |s, k| {
                const t = params_mod.evalPairType(enc[s.i], enc[s.j]);
                const b5: ?u8 = if (s.i > 0) enc[s.i - 1] else null;
                const b3: ?u8 = if (s.j + 1 < n) enc[s.j + 1] else null;

                const can_d5 = (k == 0 and s.i > 0) or (k > 0 and (s.i - stems[k - 1].j - 1) >= 1);
                const gap_prev_is_1 = (k > 0 and (s.i - stems[k - 1].j - 1) == 1);
                const gap_prev_ge_2 = (k == 0 and s.i > 0) or (k > 0 and (s.i - stems[k - 1].j - 1) >= 2);
                const can_d3 = (k + 1 == m and s.j + 1 < n) or (k + 1 < m and (stems[k + 1].i - s.j - 1) >= 1);

                // Best incoming state where s.i-1 IS available for d5 on stem k.
                const in_free_d5: i32 = if (gap_prev_ge_2)
                    @min(e_no3, e_yes3)
                else if (gap_prev_is_1)
                    e_no3
                else
                    @min(e_no3, e_yes3);

                // Best incoming state where stem k does NOT take d5.
                const in_no_d5: i32 = @min(e_no3, e_yes3);

                // Option A: stem k does NOT take d3.
                var next_no3 = in_no_d5 + params.extStemEnergy(t, null, null);
                if (can_d5) {
                    next_no3 = @min(next_no3, in_free_d5 + params.extStemEnergy(t, b5, null));
                }

                // Option B: stem k DOES take d3.
                var next_yes3: i32 = INF;
                if (can_d3) {
                    next_yes3 = in_no_d5 + params.extStemEnergy(t, null, b3);
                    if (can_d5) {
                        next_yes3 = @min(next_yes3, in_free_d5 + params.extStemEnergy(t, b5, b3));
                    }
                }

                e_no3 = next_no3;
                e_yes3 = next_yes3;
            }
            return @min(e_no3, e_yes3);
        },
    }
}

/// Exact ViennaRNA `eval_circ_structure` exterior loop for circular RNAs.
fn evalCircularExterior(enc: []const u8, stems: []const Stem, params: *const Params) i32 {
    const n = enc.len;
    if (stems.len == 0) return params.circOpenEnergy(n);

    if (stems.len == 1) {
        // Circular hairpin loop enclosing the outside of stems[0] = (i, j).
        const s = stems[0];
        const t = params_mod.rtype[params_mod.evalPairType(enc[s.i], enc[s.j])];
        const size = n - (s.j - s.i + 1);
        if (size < params_mod.TURN) return INF;
        const si1 = enc[(s.j + 1) % n];
        const sj1 = enc[(s.i + n - 1) % n];
        // Build contiguous slice for special hairpin check (up to 8 bases).
        var buf: [8]u8 = undefined;
        const total = size + 2;
        if (total <= 8) {
            for (0..total) |k| {
                buf[k] = enc[(s.j + k) % n];
            }
            return params.hairpinEnergy(size, t, si1, sj1, buf[0..total]);
        }
        return params.hairpinEnergy(size, t, si1, sj1, &.{});
    }

    if (stems.len == 2) {
        // Circular internal loop / bulge / stack between stems[0] and stems[1].
        const s0 = stems[0];
        const s1 = stems[1];
        const t1 = params_mod.rtype[params_mod.evalPairType(enc[s0.i], enc[s0.j])];
        const t2_rev = params_mod.rtype[params_mod.evalPairType(enc[s1.i], enc[s1.j])];
        const n1 = s1.i - s0.j - 1;
        const n2 = (s0.i + n) - s1.j - 1;
        return params.internalEnergy(
            n1,
            n2,
            t1,
            t2_rev,
            enc[(s0.j + 1) % n],
            enc[(s0.i + n - 1) % n],
            enc[(s1.i + n - 1) % n],
            enc[(s1.j + 1) % n],
        );
    }

    // Circular multiloop with `stems.len >= 3`.
    var unpaired: usize = 0;
    for (0..stems.len) |k| {
        const cur = stems[k];
        const nxt = stems[(k + 1) % stems.len];
        const gap = if (k + 1 < stems.len) nxt.i - cur.j - 1 else (nxt.i + n) - cur.j - 1;
        unpaired += gap;
    }

    const base_e = params.ml_closing + @as(i32, @intCast(unpaired)) * params.ml_base;
    return base_e + evalCyclicStemsDangles(enc, stems, params, true);
}

/// Evaluate multiloop energy closed by `(i, j)`.
fn evalMultiLoop(
    enc: []const u8,
    pt: []const ?usize,
    i: usize,
    j: usize,
    num_branches: usize,
    params: *const Params,
) i32 {
    var stack_buf: [64]Stem = undefined;
    var stems_list: std.ArrayList(Stem) = .empty;
    defer stems_list.deinit(std.heap.page_allocator);

    const stems: []const Stem = blk: {
        if (num_branches + 1 <= stack_buf.len) {
            // Closing stem represented reversed: (j, i) so gap before = j+1? Wait:
            // In cyclic order inside (i, j): closing stem's inner side goes from j-1 -> i+1!
            var k: usize = 0;
            stack_buf[k] = .{ .i = j, .j = i };
            k += 1;
            var p: usize = i + 1;
            while (p < j) {
                if (pt[p]) |q| {
                    if (q > p and q < j) {
                        stack_buf[k] = .{ .i = p, .j = q };
                        k += 1;
                        p = q + 1;
                        continue;
                    }
                }
                p += 1;
            }
            break :blk stack_buf[0..k];
        } else {
            stems_list.append(std.heap.page_allocator, .{ .i = j, .j = i }) catch return INF;
            var p: usize = i + 1;
            while (p < j) {
                if (pt[p]) |q| {
                    if (q > p and q < j) {
                        stems_list.append(std.heap.page_allocator, .{ .i = p, .j = q }) catch return INF;
                        p = q + 1;
                        continue;
                    }
                }
                p += 1;
            }
            break :blk stems_list.items;
        }
    };

    // Count unpaired bases inside multiloop.
    const n = enc.len;
    var unpaired: usize = 0;
    for (0..stems.len) |k| {
        const cur = stems[k];
        const nxt = stems[(k + 1) % stems.len];
        const gap = if (k == 0)
            nxt.i - cur.j - 1
        else if (k + 1 < stems.len)
            nxt.i - cur.j - 1
        else
            nxt.i - cur.j - 1;
        unpaired += gap;
    }
    _ = n;

    return params.ml_closing + @as(i32, @intCast(unpaired)) * params.ml_base +
        evalCyclicStemsDangles(enc, stems, params, false);
}

/// Evaluate `sum(mlStemEnergy)` for a cyclic ring of stems in a multiloop (closing + inner branches).
/// For `is_circ_ext = true`, all stems are oriented `(i, j)` in forward circular order with `i < j`.
/// For `is_circ_ext = false`, `stems[0]` is the closing pair stored as `(j, i)` (`i > j`),
/// and its type is `rtype[pairType(enc[i], enc[j])]` with adjacent bases `enc[j-1]` (5' of closing inner)
/// and `enc[i+1]` (3' of closing inner).
fn evalCyclicStemsDangles(enc: []const u8, stems: []const Stem, params: *const Params, is_circ_ext: bool) i32 {
    const m = stems.len;
    const n = enc.len;

    const gapAfter = struct {
        fn get(st: []const Stem, k: usize, len: usize, circ: bool) usize {
            const cur = st[k];
            const nxt = st[(k + 1) % st.len];
            if (circ) {
                return if (k + 1 < st.len) nxt.i - cur.j - 1 else (nxt.i + len) - cur.j - 1;
            }
            return nxt.i - cur.j - 1;
        }
    }.get;

    const stemType = struct {
        fn get(e: []const u8, s: Stem) u8 {
            return if (s.i > s.j)
                params_mod.rtype[params_mod.evalPairType(e[s.j], e[s.i])]
            else
                params_mod.evalPairType(e[s.i], e[s.j]);
        }
    }.get;

    const stemB5 = struct {
        fn get(e: []const u8, s: Stem, len: usize, circ: bool) u8 {
            if (circ) return e[(s.i + len - 1) % len];
            return e[s.i - 1];
        }
    }.get;

    const stemB3 = struct {
        fn get(e: []const u8, s: Stem, len: usize, circ: bool) u8 {
            if (circ) return e[(s.j + 1) % len];
            return e[s.j + 1];
        }
    }.get;

    switch (params.opts.dangles) {
        .none => {
            var e: i32 = 0;
            for (stems) |s| {
                e += params.mlStemEnergy(stemType(enc, s), null, null);
            }
            return e;
        },
        .all => {
            var e: i32 = 0;
            for (stems) |s| {
                const t = stemType(enc, s);
                const b5 = stemB5(enc, s, n, is_circ_ext);
                const b3 = stemB3(enc, s, n, is_circ_ext);
                e += params.mlStemEnergy(t, b5, b3);
            }
            return e;
        },
        .some => {
            // Exact 4-state cyclic DP: fix (stem0_d5, stem0_d3).
            var best: i32 = INF;
            for (0..2) |s0_d5| {
                const g_last = gapAfter(stems, m - 1, n, is_circ_ext);
                if (s0_d5 == 1 and g_last == 0) continue;
                for (0..2) |s0_d3| {
                    const g_0 = gapAfter(stems, 0, n, is_circ_ext);
                    if (s0_d3 == 1 and g_0 == 0) continue;

                    const t0 = stemType(enc, stems[0]);
                    const b5_0: ?u8 = if (s0_d5 == 1) stemB5(enc, stems[0], n, is_circ_ext) else null;
                    const b3_0: ?u8 = if (s0_d3 == 1) stemB3(enc, stems[0], n, is_circ_ext) else null;
                    const e0 = params.mlStemEnergy(t0, b5_0, b3_0);

                    var e_no3: i32 = if (s0_d3 == 0) e0 else INF;
                    var e_yes3: i32 = if (s0_d3 == 1) e0 else INF;

                    for (1..m) |k| {
                        const s = stems[k];
                        const t = stemType(enc, s);
                        const b5 = stemB5(enc, s, n, is_circ_ext);
                        const b3 = stemB3(enc, s, n, is_circ_ext);
                        const g_prev = gapAfter(stems, k - 1, n, is_circ_ext);
                        const g_next = gapAfter(stems, k, n, is_circ_ext);

                        const can_d5 = g_prev >= 1;
                        const can_d3 = (g_next >= 1) and !(k == m - 1 and s0_d5 == 1 and g_next == 1);

                        const in_free_d5: i32 = if (g_prev >= 2)
                            @min(e_no3, e_yes3)
                        else if (g_prev == 1)
                            e_no3
                        else
                            INF;
                        const in_no_d5: i32 = @min(e_no3, e_yes3);

                        var next_no3 = in_no_d5 + params.mlStemEnergy(t, null, null);
                        if (can_d5 and in_free_d5 < INF / 2) {
                            next_no3 = @min(next_no3, in_free_d5 + params.mlStemEnergy(t, b5, null));
                        }

                        var next_yes3: i32 = INF;
                        if (can_d3) {
                            next_yes3 = in_no_d5 + params.mlStemEnergy(t, null, b3);
                            if (can_d5 and in_free_d5 < INF / 2) {
                                next_yes3 = @min(next_yes3, in_free_d5 + params.mlStemEnergy(t, b5, b3));
                            }
                        }

                        e_no3 = next_no3;
                        e_yes3 = next_yes3;
                    }
                    const cand = @min(e_no3, e_yes3);
                    if (cand < best) best = cand;
                }
            }
            return best;
        },
    }
}

test "eval basic hairpin and stack" {
    const p = Params.initSyntheticForTest(.{});
    // GCGCAAAAGCGC: 3 CG/GC stacks (-300 each) + hairpin(4)=500 + mismatch_h(A,A)=-50 = -450
    const e1 = try evalStructure(std.testing.allocator, "GCGCAAAAGCGC", "((((....))))", &p);
    try std.testing.expectEqual(@as(i32, -450), e1);

    // AUAAU: hairpin(3)=550 + terminal_au=50 (hairpin) + terminal_au=50 (ext stem) = 650
    const e2 = try evalStructure(std.testing.allocator, "AUAAU", "(...)", &p);
    try std.testing.expectEqual(@as(i32, 650), e2);

    // CAACG: synthetic triloop table entry = 600
    const e3 = try evalStructure(std.testing.allocator, "CAACG", "(...)", &p);
    try std.testing.expectEqual(@as(i32, 600), e3);
}
