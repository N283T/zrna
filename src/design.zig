//! RNA inverse folding (sequence design) minimizing MFE structural distance
//! and Normalized Ensemble Defect (NED).
//!
//! Uses a targeted local search / simulated annealing walk over canonical base pairs
//! and unpaired bases, with deterministic xoshiro256 PRNG (`std.Random.DefaultPrng`).

const std = @import("std");
const params_mod = @import("params.zig");
const eval_mod = @import("eval.zig");
const mfe_mod = @import("mfe.zig");
const pf_mod = @import("pf.zig");
const Params = params_mod.Params;

pub const DesignMode = enum {
    mfe,
    defect,
};

pub const DesignOptions = struct {
    target: []const u8,
    seed: u64 = 42,
    max_steps: usize = 1000,
    mode: DesignMode = .defect,
    sa_temp: f64 = 0.35,
};

pub const DesignResult = struct {
    sequence: []u8,
    mfe_struct: []u8,
    mfe_dcal: i32,
    mfe_dist: usize, // symmetric base-pair distance between mfe_struct and target
    defect: f64, // Normalized Ensemble Defect in [0, 1] (computed when mode==defect or at finish)
    steps: usize,
    exact_match: bool,

    pub fn deinit(self: *DesignResult, allocator: std.mem.Allocator) void {
        allocator.free(self.sequence);
        allocator.free(self.mfe_struct);
        self.* = undefined;
    }
};

const PairChoice = struct { b1: u8, b2: u8 };
const canonical_pairs = [_]PairChoice{
    .{ .b1 = 'G', .b2 = 'C' },
    .{ .b1 = 'C', .b2 = 'G' },
    .{ .b1 = 'A', .b2 = 'U' },
    .{ .b1 = 'U', .b2 = 'A' },
    .{ .b1 = 'G', .b2 = 'U' },
    .{ .b1 = 'U', .b2 = 'G' },
};
const wc_pairs = [_]PairChoice{
    .{ .b1 = 'G', .b2 = 'C' },
    .{ .b1 = 'C', .b2 = 'G' },
    .{ .b1 = 'A', .b2 = 'U' },
    .{ .b1 = 'U', .b2 = 'A' },
};
const bases = [_]u8{ 'A', 'C', 'G', 'U' };

/// Base-pair distance between two equal-length dot-bracket pair tables.
pub fn bpDistance(pt_a: []const ?usize, pt_b: []const ?usize) usize {
    var d: usize = 0;
    for (pt_a, pt_b, 0..) |a, b, i| {
        if (a) |ja| {
            if (ja > i and b != ja) d += 1;
        }
        if (b) |jb| {
            if (jb > i and a != jb) d += 1;
        }
    }
    return d;
}

/// Normalized Ensemble Defect (NED) of a sequence with respect to target pair table `target_pt`.
pub fn ensembleDefect(target_pt: []const ?usize, pf_res: *const pf_mod.PfResult) f64 {
    const n = target_pt.len;
    if (n == 0) return 0.0;
    var expected_correct: f64 = 0.0;
    for (0..n) |i| {
        if (target_pt[i]) |j| {
            expected_correct += pf_res.getBpp(i, j);
        } else {
            var p_paired: f64 = 0.0;
            for (0..n) |j| {
                if (j != i) p_paired += pf_res.getBpp(i, j);
            }
            expected_correct += std.math.clamp(1.0 - p_paired, 0.0, 1.0);
        }
    }
    return std.math.clamp(1.0 - expected_correct / @as(f64, @floatFromInt(n)), 0.0, 1.0);
}

/// Inverse-fold an RNA sequence matching `opts.target` dot-bracket structure.
pub fn design(
    allocator: std.mem.Allocator,
    opts: DesignOptions,
    params: *const Params,
) !DesignResult {
    const n = opts.target.len;
    const target_pt = try eval_mod.parseDotBracket(allocator, opts.target);
    defer allocator.free(target_pt);

    var prng = std.Random.DefaultPrng.init(opts.seed);
    const rng = prng.random();

    const pairs = if (params.opts.no_gu) wc_pairs[0..] else canonical_pairs[0..];

    const seq = try allocator.alloc(u8, n);
    errdefer allocator.free(seq);
    const cand = try allocator.alloc(u8, n);
    defer allocator.free(cand);

    // Initialize: moderate GC bias (50% GC / 50% AU+GU) so short/bulged stems aren't trapped.
    for (0..n) |i| {
        if (target_pt[i]) |j| {
            if (j > i) {
                const idx = if (rng.intRangeLessThan(u8, 0, 2) == 0)
                    rng.intRangeLessThan(usize, 0, 2)
                else
                    rng.intRangeLessThan(usize, 0, pairs.len);
                seq[i] = pairs[idx].b1;
                seq[j] = pairs[idx].b2;
            }
        } else {
            seq[i] = if (rng.intRangeLessThan(u8, 0, 2) == 0) 'A' else bases[rng.intRangeLessThan(usize, 0, 4)];
        }
    }

    var cur_mfe = try mfe_mod.fold(allocator, seq, params);
    defer cur_mfe.deinit(allocator);
    var cur_pt = try eval_mod.parseDotBracket(allocator, cur_mfe.structure);
    defer allocator.free(cur_pt);

    var cur_dist = bpDistance(cur_pt, target_pt);
    const best_seq = try allocator.dupe(u8, seq);
    errdefer allocator.free(best_seq);
    const best_struct = try allocator.dupe(u8, cur_mfe.structure);
    errdefer allocator.free(best_struct);
    var best_energy = cur_mfe.energy_dcal;
    var best_dist = cur_dist;

    // Collect positions & pairs for targeted moves.
    var pair_starts: std.ArrayList(usize) = .empty;
    defer pair_starts.deinit(allocator);
    var unpaired_pos: std.ArrayList(usize) = .empty;
    defer unpaired_pos.deinit(allocator);
    for (0..n) |i| {
        if (target_pt[i]) |j| {
            if (j > i) try pair_starts.append(allocator, i);
        } else {
            try unpaired_pos.append(allocator, i);
        }
    }

    var steps_done: usize = 0;
    // Phase 1: Drive MFE base-pair distance to 0 (targeted adaptive walk + SA with restarts).
    var stall_steps: usize = 0;
    while (steps_done < opts.max_steps and best_dist > 0) : (steps_done += 1) {
        if (stall_steps >= 55) {
            // Restart from a fresh randomized compatible sequence to escape local minima.
            stall_steps = 0;
            for (0..n) |i| {
                if (target_pt[i]) |j| {
                    if (j > i) {
                        const pick = pairs[rng.intRangeLessThan(usize, 0, pairs.len)];
                        seq[i] = pick.b1;
                        seq[j] = pick.b2;
                    }
                } else {
                    seq[i] = bases[rng.intRangeLessThan(usize, 0, 4)];
                }
            }
            const r_mfe = try mfe_mod.fold(allocator, seq, params);
            const r_pt = try eval_mod.parseDotBracket(allocator, r_mfe.structure);
            cur_dist = bpDistance(r_pt, target_pt);
            allocator.free(cur_pt);
            cur_pt = r_pt;
            cur_mfe.deinit(allocator);
            cur_mfe = r_mfe;
            if (cur_dist < best_dist or (cur_dist == best_dist and cur_mfe.energy_dcal < best_energy)) {
                @memcpy(best_seq, seq);
                @memcpy(best_struct, cur_mfe.structure);
                best_energy = cur_mfe.energy_dcal;
                best_dist = cur_dist;
            }
            continue;
        }
        stall_steps += 1;
        @memcpy(cand, seq);

        // Identify mismatched positions where current MFE != target.
        var bad_pos: std.ArrayList(usize) = .empty;
        defer bad_pos.deinit(allocator);
        for (0..n) |i| {
            if (cur_pt[i] != target_pt[i]) {
                try bad_pos.append(allocator, i);
            }
        }

        // Propose 1 or 2 targeted mutations (weighted toward mismatched positions).
        const num_mut: usize = if (rng.intRangeLessThan(u8, 0, 4) == 0) 2 else 1;
        for (0..num_mut) |_| {
            const pos = if (bad_pos.items.len > 0 and rng.intRangeLessThan(u8, 0, 10) < 8)
                bad_pos.items[rng.intRangeLessThan(usize, 0, bad_pos.items.len)]
            else
                rng.intRangeLessThan(usize, 0, n);

            if (target_pt[pos]) |partner| {
                const pick = pairs[rng.intRangeLessThan(usize, 0, pairs.len)];
                cand[pos] = pick.b1;
                cand[partner] = pick.b2;
            } else {
                cand[pos] = bases[rng.intRangeLessThan(usize, 0, 4)];
            }
        }

        var next_mfe = try mfe_mod.fold(allocator, cand, params);
        const next_pt = try eval_mod.parseDotBracket(allocator, next_mfe.structure);
        const next_dist = bpDistance(next_pt, target_pt);

        const accept = if (next_dist <= cur_dist)
            true
        else blk: {
            const delta: f64 = @floatFromInt(next_dist - cur_dist);
            const t = @max(0.05, opts.sa_temp * (1.0 - @as(f64, @floatFromInt(steps_done)) / @as(f64, @floatFromInt(@max(1, opts.max_steps)))));
            break :blk rng.float(f64) < @exp(-delta / t);
        };

        if (accept) {
            @memcpy(seq, cand);
            allocator.free(cur_pt);
            cur_pt = next_pt;
            cur_mfe.deinit(allocator);
            cur_mfe = next_mfe;
            cur_dist = next_dist;

            if (next_dist < best_dist or (next_dist == best_dist and next_mfe.energy_dcal < best_energy)) {
                @memcpy(best_seq, seq);
                @memcpy(best_struct, cur_mfe.structure);
                best_energy = cur_mfe.energy_dcal;
                best_dist = next_dist;
            }
        } else {
            allocator.free(next_pt);
            next_mfe.deinit(allocator);
        }
    }

    // Phase 2: Compute / optimize Normalized Ensemble Defect when requested.
    var best_defect: f64 = 1.0;
    if (opts.mode == .defect) {
        var cur_pf = try pf_mod.partitionFunction(allocator, best_seq, params, 1.0);
        defer cur_pf.deinit(allocator);
        var cur_defect = ensembleDefect(target_pt, &cur_pf);
        best_defect = cur_defect;
        @memcpy(seq, best_seq);

        // Polish with neutral/defect-reducing moves within remaining budget (at least 60 steps if MFE hit early).
        const polish_budget = @min(150, @max(40, opts.max_steps -| steps_done));
        var pstep: usize = 0;
        while (pstep < polish_budget and best_defect > 0.01) : (pstep += 1) {
            steps_done += 1;
            @memcpy(cand, seq);

            // Pick a single position (biased toward highest local defect!).
            var worst_pos: usize = rng.intRangeLessThan(usize, 0, n);
            if (rng.intRangeLessThan(u8, 0, 10) < 7) {
                var worst_d: f64 = -1.0;
                for (0..n) |i| {
                    const local_d: f64 = if (target_pt[i]) |j|
                        1.0 - cur_pf.getBpp(i, j)
                    else blk: {
                        var sum_p: f64 = 0.0;
                        for (0..n) |j| {
                            if (j != i) sum_p += cur_pf.getBpp(i, j);
                        }
                        break :blk std.math.clamp(sum_p, 0.0, 1.0);
                    };
                    if (local_d > worst_d) {
                        worst_d = local_d;
                        worst_pos = i;
                    }
                }
            }

            if (target_pt[worst_pos]) |partner| {
                const pick = pairs[rng.intRangeLessThan(usize, 0, pairs.len)];
                cand[worst_pos] = pick.b1;
                cand[partner] = pick.b2;
            } else {
                cand[worst_pos] = bases[rng.intRangeLessThan(usize, 0, 4)];
            }

            var next_pf = try pf_mod.partitionFunction(allocator, cand, params, 1.0);
            const next_defect = ensembleDefect(target_pt, &next_pf);
            const next_pt = try eval_mod.parseDotBracket(allocator, next_pf.mfe_struct);
            defer allocator.free(next_pt);
            const next_dist = bpDistance(next_pt, target_pt);

            const keeps_mfe = (best_dist > 0 and next_dist <= best_dist) or (next_dist == 0);
            if (keeps_mfe and next_defect < cur_defect) {
                @memcpy(seq, cand);
                cur_defect = next_defect;
                cur_pf.deinit(allocator);
                cur_pf = next_pf;

                if (next_dist < best_dist or (next_dist == best_dist and next_defect < best_defect)) {
                    @memcpy(best_seq, seq);
                    @memcpy(best_struct, cur_pf.mfe_struct);
                    best_energy = cur_pf.mfe_dcal;
                    best_dist = next_dist;
                    best_defect = next_defect;
                }
            } else {
                next_pf.deinit(allocator);
            }
        }
    } else {
        var final_pf = try pf_mod.partitionFunction(allocator, best_seq, params, 1.0);
        defer final_pf.deinit(allocator);
        best_defect = ensembleDefect(target_pt, &final_pf);
    }

    allocator.free(seq);
    return .{
        .sequence = best_seq,
        .mfe_struct = best_struct,
        .mfe_dcal = best_energy,
        .mfe_dist = best_dist,
        .defect = best_defect,
        .steps = steps_done,
        .exact_match = (best_dist == 0),
    };
}

test "design converges on simple hairpin" {
    const p = Params.initSyntheticForTest(.{});
    var res = try design(std.testing.allocator, .{
        .target = "((((....))))",
        .seed = 123,
        .max_steps = 200,
        .mode = .defect,
    }, &p);
    defer res.deinit(std.testing.allocator);
    try std.testing.expect(res.exact_match);
    try std.testing.expect(res.defect < 0.25);
}
