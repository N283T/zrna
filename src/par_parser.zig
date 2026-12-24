//! Clean-room RNAfold parameter file v2.0 (`.par`) runtime parser and
//! deterministic synthetic test model for offline unit tests.
//!
//! No ViennaRNA parameter tables are bundled in this MIT repository. Supply
//! any RNAfold v2.0 `.par` file at runtime via `--param-file <path>` (or
//! `ZRNA_PARAM_FILE` or `~/.cache/zrna/rna_turner2004.par`).

const std = @import("std");
const Allocator = std.mem.Allocator;

pub const INF16: i16 = 30000;
pub const MAX_SPECIAL_LOOPS: usize = 64;

pub const SpecialLoopEntry = struct {
    seq: [8]u8 = @splat(0),
    len: u8 = 0,
    dg37: i16 = 0,
    dh: i16 = 0,

    pub fn seqSlice(self: *const SpecialLoopEntry) []const u8 {
        return self.seq[0..self.len];
    }
};

pub const SpecialLoopTable = struct {
    items: [MAX_SPECIAL_LOOPS]SpecialLoopEntry = @splat(.{}),
    len: usize = 0,

    pub fn slice(self: *const SpecialLoopTable) []const SpecialLoopEntry {
        return self.items[0..self.len];
    }
};

pub const RawParamTable = struct {
    stack_dg37: [49]i16 = @splat(0),
    stack_dh: [49]i16 = @splat(0),
    mismatch_hairpin_dg37: [175]i16 = @splat(0),
    mismatch_hairpin_dh: [175]i16 = @splat(0),
    mismatch_internal_dg37: [175]i16 = @splat(0),
    mismatch_internal_dh: [175]i16 = @splat(0),
    mismatch_internal_1n_dg37: [175]i16 = @splat(0),
    mismatch_internal_1n_dh: [175]i16 = @splat(0),
    mismatch_internal_23_dg37: [175]i16 = @splat(0),
    mismatch_internal_23_dh: [175]i16 = @splat(0),
    mismatch_multi_dg37: [175]i16 = @splat(0),
    mismatch_multi_dh: [175]i16 = @splat(0),
    mismatch_exterior_dg37: [175]i16 = @splat(0),
    mismatch_exterior_dh: [175]i16 = @splat(0),
    dangle5_dg37: [35]i16 = @splat(0),
    dangle5_dh: [35]i16 = @splat(0),
    dangle3_dg37: [35]i16 = @splat(0),
    dangle3_dh: [35]i16 = @splat(0),
    int11_dg37: [1225]i16 = @splat(0),
    int11_dh: [1225]i16 = @splat(0),
    int21_dg37: [6125]i16 = @splat(0),
    int21_dh: [6125]i16 = @splat(0),
    int22_dg37: [9216]i16 = @splat(0),
    int22_dh: [9216]i16 = @splat(0),
    hairpin_dg37: [31]i16 = @splat(0),
    hairpin_dh: [31]i16 = @splat(0),
    bulge_dg37: [31]i16 = @splat(0),
    bulge_dh: [31]i16 = @splat(0),
    internal_dg37: [31]i16 = @splat(0),
    internal_dh: [31]i16 = @splat(0),

    ml_base_dg37: i16 = 0,
    ml_base_dh: i16 = 0,
    ml_closing_dg37: i16 = 0,
    ml_closing_dh: i16 = 0,
    ml_intern_dg37: i16 = 0,
    ml_intern_dh: i16 = 0,

    ninio_dg37: i16 = 0,
    ninio_dh: i16 = 0,
    max_ninio: i16 = 300,

    duplex_init_dg37: i16 = 0,
    duplex_init_dh: i16 = 0,
    terminal_au_dg37: i16 = 0,
    terminal_au_dh: i16 = 0,

    /// Jacobson-Stockmayer loop extrapolation constant at 37 C: 1.75 * R * 310.15 * 100.
    lxc37: f64 = 107.856,
    ggg_bonus_dg37: i16 = -220,
    ggg_bonus_dh: i16 = -220,
    t_measure_k: f64 = 310.15,
    k0: f64 = 273.15,
    gas_const_kcal: f64 = 1.98717 / 1000.0,

    triloops: SpecialLoopTable = .{},
    tetraloops: SpecialLoopTable = .{},
    hexaloops: SpecialLoopTable = .{},
};

const SectionKind = enum {
    none,
    stack,
    stack_enthalpies,
    mismatch_hairpin,
    mismatch_hairpin_enthalpies,
    mismatch_internal,
    mismatch_internal_enthalpies,
    mismatch_internal_1n,
    mismatch_internal_1n_enthalpies,
    mismatch_internal_23,
    mismatch_internal_23_enthalpies,
    mismatch_multi,
    mismatch_multi_enthalpies,
    mismatch_exterior,
    mismatch_exterior_enthalpies,
    dangle5,
    dangle5_enthalpies,
    dangle3,
    dangle3_enthalpies,
    int11,
    int11_enthalpies,
    int21,
    int21_enthalpies,
    int22,
    int22_enthalpies,
    hairpin,
    hairpin_enthalpies,
    bulge,
    bulge_enthalpies,
    internal,
    internal_enthalpies,
    ml_params,
    ninio,
    misc,
    triloops,
    tetraloops,
    hexaloops,
};

fn sectionFromName(name: []const u8) SectionKind {
    if (std.mem.eql(u8, name, "stack")) return .stack;
    if (std.mem.eql(u8, name, "stack_enthalpies")) return .stack_enthalpies;
    if (std.mem.eql(u8, name, "mismatch_hairpin")) return .mismatch_hairpin;
    if (std.mem.eql(u8, name, "mismatch_hairpin_enthalpies")) return .mismatch_hairpin_enthalpies;
    if (std.mem.eql(u8, name, "mismatch_internal")) return .mismatch_internal;
    if (std.mem.eql(u8, name, "mismatch_internal_enthalpies")) return .mismatch_internal_enthalpies;
    if (std.mem.eql(u8, name, "mismatch_internal_1n")) return .mismatch_internal_1n;
    if (std.mem.eql(u8, name, "mismatch_internal_1n_enthalpies")) return .mismatch_internal_1n_enthalpies;
    if (std.mem.eql(u8, name, "mismatch_internal_23")) return .mismatch_internal_23;
    if (std.mem.eql(u8, name, "mismatch_internal_23_enthalpies")) return .mismatch_internal_23_enthalpies;
    if (std.mem.eql(u8, name, "mismatch_multi")) return .mismatch_multi;
    if (std.mem.eql(u8, name, "mismatch_multi_enthalpies")) return .mismatch_multi_enthalpies;
    if (std.mem.eql(u8, name, "mismatch_exterior")) return .mismatch_exterior;
    if (std.mem.eql(u8, name, "mismatch_exterior_enthalpies")) return .mismatch_exterior_enthalpies;
    if (std.mem.eql(u8, name, "dangle5")) return .dangle5;
    if (std.mem.eql(u8, name, "dangle5_enthalpies")) return .dangle5_enthalpies;
    if (std.mem.eql(u8, name, "dangle3")) return .dangle3;
    if (std.mem.eql(u8, name, "dangle3_enthalpies")) return .dangle3_enthalpies;
    if (std.mem.eql(u8, name, "int11")) return .int11;
    if (std.mem.eql(u8, name, "int11_enthalpies")) return .int11_enthalpies;
    if (std.mem.eql(u8, name, "int21")) return .int21;
    if (std.mem.eql(u8, name, "int21_enthalpies")) return .int21_enthalpies;
    if (std.mem.eql(u8, name, "int22")) return .int22;
    if (std.mem.eql(u8, name, "int22_enthalpies")) return .int22_enthalpies;
    if (std.mem.eql(u8, name, "hairpin")) return .hairpin;
    if (std.mem.eql(u8, name, "hairpin_enthalpies")) return .hairpin_enthalpies;
    if (std.mem.eql(u8, name, "bulge")) return .bulge;
    if (std.mem.eql(u8, name, "bulge_enthalpies")) return .bulge_enthalpies;
    if (std.mem.eql(u8, name, "internal")) return .internal;
    if (std.mem.eql(u8, name, "internal_enthalpies")) return .internal_enthalpies;
    if (std.mem.eql(u8, name, "ML_params")) return .ml_params;
    if (std.mem.eql(u8, name, "NINIO")) return .ninio;
    if (std.mem.eql(u8, name, "Misc")) return .misc;
    if (std.mem.eql(u8, name, "Triloops")) return .triloops;
    if (std.mem.eql(u8, name, "Tetraloops")) return .tetraloops;
    if (std.mem.eql(u8, name, "Hexaloops")) return .hexaloops;
    return .none;
}

fn stripBlockComments(allocator: Allocator, line: []const u8) ![]u8 {
    var out: std.ArrayList(u8) = .empty;
    errdefer out.deinit(allocator);
    var i: usize = 0;
    while (i < line.len) {
        if (i + 1 < line.len and line[i] == '/' and line[i + 1] == '*') {
            const end = std.mem.indexOfPos(u8, line, i + 2, "*/") orelse break;
            i = end + 2;
        } else {
            try out.append(allocator, line[i]);
            i += 1;
        }
    }
    return out.toOwnedSlice(allocator);
}

fn parseIntToken(tok: []const u8) !i16 {
    if (std.mem.eql(u8, tok, "INF")) return INF16;
    const v = std.fmt.parseInt(i32, tok, 10) catch return error.InvalidParToken;
    if (v <= -INF16 or v >= INF16) return error.ParValueOutOfRange;
    return @intCast(v);
}

fn appendInt(dst: []i16, count: *usize, tok: []const u8) !void {
    if (count.* >= dst.len) return error.TooManyParTokens;
    dst[count.*] = try parseIntToken(tok);
    count.* += 1;
}

fn appendSpecialLoop(table: *SpecialLoopTable, line: []const u8) !void {
    var it = std.mem.tokenizeAny(u8, line, " \t");
    const seq_s = it.next() orelse return;
    const dg_s = it.next() orelse return error.InvalidSpecialLoop;
    const dh_s = it.next() orelse return error.InvalidSpecialLoop;
    if (seq_s.len == 0 or seq_s.len > 8) return error.InvalidSpecialLoop;
    if (table.len >= MAX_SPECIAL_LOOPS) return error.TooManySpecialLoops;
    var entry = SpecialLoopEntry{
        .len = @intCast(seq_s.len),
        .dg37 = try parseIntToken(dg_s),
        .dh = try parseIntToken(dh_s),
    };
    for (seq_s, 0..) |ch, i| {
        entry.seq[i] = std.ascii.toUpper(ch);
    }
    table.items[table.len] = entry;
    table.len += 1;
}

/// Parse an RNAfold parameter file v2.0 (`.par`) into a heap-allocated `RawParamTable`.
pub fn parseParAlloc(allocator: Allocator, text: []const u8) !*RawParamTable {
    const table = try allocator.create(RawParamTable);
    errdefer allocator.destroy(table);
    table.* = .{};

    var cur: SectionKind = .none;
    var idx: usize = 0;

    var ml_buf: [6]i16 = @splat(0);
    var ninio_buf: [3]i16 = @splat(0);
    var misc_buf: [4]i16 = @splat(0);

    var counts = std.EnumArray(SectionKind, usize).initFill(0);

    var lines = std.mem.splitScalar(u8, text, '\n');
    while (lines.next()) |raw_line| {
        const trimmed = std.mem.trim(u8, raw_line, " \t\r");
        if (trimmed.len == 0) continue;
        if (std.mem.startsWith(u8, trimmed, "##")) continue;
        if (trimmed[0] == '#') {
            const name = std.mem.trim(u8, trimmed[1..], " \t");
            if (std.mem.eql(u8, name, "END")) break;
            cur = sectionFromName(name);
            idx = 0;
            continue;
        }
        if (cur == .none) continue;

        const cleaned_buf = try stripBlockComments(allocator, trimmed);
        defer allocator.free(cleaned_buf);
        const cleaned = std.mem.trim(u8, cleaned_buf, " \t\r");
        if (cleaned.len == 0) continue;

        switch (cur) {
            .triloops => {
                try appendSpecialLoop(&table.triloops, cleaned);
                counts.set(cur, table.triloops.len);
                continue;
            },
            .tetraloops => {
                try appendSpecialLoop(&table.tetraloops, cleaned);
                counts.set(cur, table.tetraloops.len);
                continue;
            },
            .hexaloops => {
                try appendSpecialLoop(&table.hexaloops, cleaned);
                counts.set(cur, table.hexaloops.len);
                continue;
            },
            else => {},
        }

        var it = std.mem.tokenizeAny(u8, cleaned, " \t");
        while (it.next()) |tok| {
            switch (cur) {
                .stack => try appendInt(&table.stack_dg37, &idx, tok),
                .stack_enthalpies => try appendInt(&table.stack_dh, &idx, tok),
                .mismatch_hairpin => try appendInt(&table.mismatch_hairpin_dg37, &idx, tok),
                .mismatch_hairpin_enthalpies => try appendInt(&table.mismatch_hairpin_dh, &idx, tok),
                .mismatch_internal => try appendInt(&table.mismatch_internal_dg37, &idx, tok),
                .mismatch_internal_enthalpies => try appendInt(&table.mismatch_internal_dh, &idx, tok),
                .mismatch_internal_1n => try appendInt(&table.mismatch_internal_1n_dg37, &idx, tok),
                .mismatch_internal_1n_enthalpies => try appendInt(&table.mismatch_internal_1n_dh, &idx, tok),
                .mismatch_internal_23 => try appendInt(&table.mismatch_internal_23_dg37, &idx, tok),
                .mismatch_internal_23_enthalpies => try appendInt(&table.mismatch_internal_23_dh, &idx, tok),
                .mismatch_multi => try appendInt(&table.mismatch_multi_dg37, &idx, tok),
                .mismatch_multi_enthalpies => try appendInt(&table.mismatch_multi_dh, &idx, tok),
                .mismatch_exterior => try appendInt(&table.mismatch_exterior_dg37, &idx, tok),
                .mismatch_exterior_enthalpies => try appendInt(&table.mismatch_exterior_dh, &idx, tok),
                .dangle5 => try appendInt(&table.dangle5_dg37, &idx, tok),
                .dangle5_enthalpies => try appendInt(&table.dangle5_dh, &idx, tok),
                .dangle3 => try appendInt(&table.dangle3_dg37, &idx, tok),
                .dangle3_enthalpies => try appendInt(&table.dangle3_dh, &idx, tok),
                .int11 => try appendInt(&table.int11_dg37, &idx, tok),
                .int11_enthalpies => try appendInt(&table.int11_dh, &idx, tok),
                .int21 => try appendInt(&table.int21_dg37, &idx, tok),
                .int21_enthalpies => try appendInt(&table.int21_dh, &idx, tok),
                .int22 => try appendInt(&table.int22_dg37, &idx, tok),
                .int22_enthalpies => try appendInt(&table.int22_dh, &idx, tok),
                .hairpin => try appendInt(&table.hairpin_dg37, &idx, tok),
                .hairpin_enthalpies => try appendInt(&table.hairpin_dh, &idx, tok),
                .bulge => try appendInt(&table.bulge_dg37, &idx, tok),
                .bulge_enthalpies => try appendInt(&table.bulge_dh, &idx, tok),
                .internal => try appendInt(&table.internal_dg37, &idx, tok),
                .internal_enthalpies => try appendInt(&table.internal_dh, &idx, tok),
                .ml_params => try appendInt(&ml_buf, &idx, tok),
                .ninio => try appendInt(&ninio_buf, &idx, tok),
                .misc => try appendInt(&misc_buf, &idx, tok),
                else => {},
            }
            counts.set(cur, idx);
        }
    }

    // Verify all mandatory tables are complete.
    if (counts.get(.stack) != 49 or counts.get(.stack_enthalpies) != 49) return error.IncompleteParFile;
    if (counts.get(.mismatch_hairpin) != 175 or counts.get(.mismatch_hairpin_enthalpies) != 175) return error.IncompleteParFile;
    if (counts.get(.mismatch_internal) != 175 or counts.get(.mismatch_internal_enthalpies) != 175) return error.IncompleteParFile;
    if (counts.get(.mismatch_internal_1n) != 175 or counts.get(.mismatch_internal_1n_enthalpies) != 175) return error.IncompleteParFile;
    if (counts.get(.mismatch_internal_23) != 175 or counts.get(.mismatch_internal_23_enthalpies) != 175) return error.IncompleteParFile;
    if (counts.get(.mismatch_multi) != 175 or counts.get(.mismatch_multi_enthalpies) != 175) return error.IncompleteParFile;
    if (counts.get(.mismatch_exterior) != 175 or counts.get(.mismatch_exterior_enthalpies) != 175) return error.IncompleteParFile;
    if (counts.get(.dangle5) != 35 or counts.get(.dangle5_enthalpies) != 35) return error.IncompleteParFile;
    if (counts.get(.dangle3) != 35 or counts.get(.dangle3_enthalpies) != 35) return error.IncompleteParFile;
    if (counts.get(.int11) != 1225 or counts.get(.int11_enthalpies) != 1225) return error.IncompleteParFile;
    if (counts.get(.int21) != 6125 or counts.get(.int21_enthalpies) != 6125) return error.IncompleteParFile;
    if (counts.get(.int22) != 9216 or counts.get(.int22_enthalpies) != 9216) return error.IncompleteParFile;
    if (counts.get(.hairpin) != 31 or counts.get(.hairpin_enthalpies) != 31) return error.IncompleteParFile;
    if (counts.get(.bulge) != 31 or counts.get(.bulge_enthalpies) != 31) return error.IncompleteParFile;
    if (counts.get(.internal) != 31 or counts.get(.internal_enthalpies) != 31) return error.IncompleteParFile;
    if (counts.get(.ml_params) != 6 or counts.get(.ninio) != 3 or counts.get(.misc) != 4) return error.IncompleteParFile;

    table.ml_base_dg37 = ml_buf[0];
    table.ml_base_dh = ml_buf[1];
    table.ml_closing_dg37 = ml_buf[2];
    table.ml_closing_dh = ml_buf[3];
    table.ml_intern_dg37 = ml_buf[4];
    table.ml_intern_dh = ml_buf[5];

    table.ninio_dg37 = ninio_buf[0];
    table.ninio_dh = ninio_buf[1];
    table.max_ninio = ninio_buf[2];

    table.duplex_init_dg37 = misc_buf[0];
    table.duplex_init_dh = misc_buf[1];
    table.terminal_au_dg37 = misc_buf[2];
    table.terminal_au_dh = misc_buf[3];

    return table;
}

/// Resolve the default `.par` parameter path (`$ZRNA_PARAM_FILE` or `$HOME/.cache/zrna/rna_turner2004.par`).
pub fn defaultParamPath(allocator: Allocator, environ: *const std.process.Environ.Map) ![]u8 {
    if (environ.get("ZRNA_PARAM_FILE")) |p| {
        if (p.len > 0) return allocator.dupe(u8, p);
    }
    const home = environ.get("HOME") orelse return error.NoHomeDir;
    return std.fs.path.join(allocator, &.{ home, ".cache", "zrna", "rna_turner2004.par" });
}

pub fn loadParFile(allocator: Allocator, io: std.Io, path: []const u8) !*RawParamTable {
    const text = try std.Io.Dir.cwd().readFileAlloc(io, path, allocator, .limited(16 * 1024 * 1024));
    defer allocator.free(text);
    return parseParAlloc(allocator, text);
}

/// Clean synthetic nearest-neighbor toy model for offline unit tests (zero ViennaRNA tables).
pub fn initSyntheticTestTable(out: *RawParamTable) void {
    out.* = .{};
    out.ggg_bonus_dg37 = 0;
    out.ggg_bonus_dh = 0;

    // 1-based pair types: 1=CG, 2=GC, 3=GU, 4=UG, 5=AU, 6=UA, 7=non-canonical
    for (0..7) |i| {
        for (0..7) |j| {
            const t1 = i + 1;
            const t2 = j + 1;
            const e: i16 = if (t1 == 7 or t2 == 7)
                0
            else if (t1 <= 2 and t2 <= 2)
                -300
            else if (t1 >= 5 and t2 >= 5)
                -150
            else if (t1 == 3 or t1 == 4 or t2 == 3 or t2 == 4)
                -100
            else
                -200;
            out.stack_dg37[i * 7 + j] = e;
            out.stack_dh[i * 7 + j] = if (e < 0) -800 else 0;
        }
    }

    for (0..7) |t| {
        for (0..5) |b1| {
            for (0..5) |b2| {
                const idx = (t * 5 + b1) * 5 + b2;
                if (t < 6 and b1 > 0 and b2 > 0) {
                    out.mismatch_hairpin_dg37[idx] = -50;
                    out.mismatch_hairpin_dh[idx] = -200;
                }
            }
        }
    }

    @memset(&out.int11_dg37, 100);
    @memset(&out.int21_dg37, 150);
    @memset(&out.int22_dg37, 200);

    for (0..31) |k| {
        out.hairpin_dg37[k] = if (k < 3) INF16 else if (k == 3) 550 else if (k == 4) 500 else @intCast(520 + 10 * (k - 4));
        out.bulge_dg37[k] = if (k == 0) INF16 else @intCast(350 + 20 * (k - 1));
        out.internal_dg37[k] = if (k < 2) INF16 else @intCast(200 + 20 * (k - 2));
    }

    out.ml_base_dg37 = 0;
    out.ml_closing_dg37 = 900;
    out.ml_intern_dg37 = -50;
    out.ninio_dg37 = 60;
    out.max_ninio = 300;
    out.duplex_init_dg37 = 400;
    out.terminal_au_dg37 = 50;

    // Synthetic special loop entries for lookup unit testing.
    var tri = SpecialLoopEntry{ .len = 5, .dg37 = 600, .dh = -500 };
    @memcpy(tri.seq[0..5], "CAACG");
    out.triloops.items[0] = tri;
    out.triloops.len = 1;

    var tetra = SpecialLoopEntry{ .len = 6, .dg37 = 300, .dh = -600 };
    @memcpy(tetra.seq[0..6], "CUUCGG");
    out.tetraloops.items[0] = tetra;
    out.tetraloops.len = 1;
}

test "parseParAlloc parses complete synthetic RNAfold v2.0 .par text" {
    const alloc = std.testing.allocator;
    var buf: std.ArrayList(u8) = .empty;
    defer buf.deinit(alloc);

    try buf.appendSlice(alloc, "## RNAfold parameter file v2.0\n");
    const sections = [_]struct { name: []const u8, count: usize, val: []const u8 }{
        .{ .name = "stack", .count = 49, .val = "-200" },
        .{ .name = "stack_enthalpies", .count = 49, .val = "-700" },
        .{ .name = "mismatch_hairpin", .count = 175, .val = "0" },
        .{ .name = "mismatch_hairpin_enthalpies", .count = 175, .val = "0" },
        .{ .name = "mismatch_internal", .count = 175, .val = "0" },
        .{ .name = "mismatch_internal_enthalpies", .count = 175, .val = "0" },
        .{ .name = "mismatch_internal_1n", .count = 175, .val = "0" },
        .{ .name = "mismatch_internal_1n_enthalpies", .count = 175, .val = "0" },
        .{ .name = "mismatch_internal_23", .count = 175, .val = "0" },
        .{ .name = "mismatch_internal_23_enthalpies", .count = 175, .val = "0" },
        .{ .name = "mismatch_multi", .count = 175, .val = "0" },
        .{ .name = "mismatch_multi_enthalpies", .count = 175, .val = "0" },
        .{ .name = "mismatch_exterior", .count = 175, .val = "0" },
        .{ .name = "mismatch_exterior_enthalpies", .count = 175, .val = "0" },
        .{ .name = "dangle5", .count = 35, .val = "0" },
        .{ .name = "dangle5_enthalpies", .count = 35, .val = "0" },
        .{ .name = "dangle3", .count = 35, .val = "0" },
        .{ .name = "dangle3_enthalpies", .count = 35, .val = "0" },
        .{ .name = "int11", .count = 1225, .val = "100" },
        .{ .name = "int11_enthalpies", .count = 1225, .val = "0" },
        .{ .name = "int21", .count = 6125, .val = "150" },
        .{ .name = "int21_enthalpies", .count = 6125, .val = "0" },
        .{ .name = "int22", .count = 9216, .val = "200" },
        .{ .name = "int22_enthalpies", .count = 9216, .val = "0" },
        .{ .name = "hairpin", .count = 31, .val = "500" },
        .{ .name = "hairpin_enthalpies", .count = 31, .val = "0" },
        .{ .name = "bulge", .count = 31, .val = "350" },
        .{ .name = "bulge_enthalpies", .count = 31, .val = "0" },
        .{ .name = "internal", .count = 31, .val = "200" },
        .{ .name = "internal_enthalpies", .count = 31, .val = "0" },
    };

    for (sections) |s| {
        var hdr: [64]u8 = undefined;
        try buf.appendSlice(alloc, try std.fmt.bufPrint(&hdr, "# {s}\n", .{s.name}));
        for (0..s.count) |k| {
            if (k > 0) try buf.append(alloc, ' ');
            try buf.appendSlice(alloc, s.val);
        }
        try buf.appendSlice(alloc, " /* inline comment */\n");
    }
    try buf.appendSlice(alloc, "# ML_params\n0 0 930 0 -90 0\n");
    try buf.appendSlice(alloc, "# NINIO\n60 0 300\n");
    try buf.appendSlice(alloc, "# Misc\n410 0 50 0\n");
    try buf.appendSlice(alloc, "# Triloops\nCAACG 600 -500\n");
    try buf.appendSlice(alloc, "# Tetraloops\nCUUCGG 300 -600\n");
    try buf.appendSlice(alloc, "# Hexaloops\n#END\n");

    const parsed = try parseParAlloc(alloc, buf.items);
    defer alloc.destroy(parsed);
    try std.testing.expectEqual(@as(i16, -200), parsed.stack_dg37[0]);
    try std.testing.expectEqual(@as(i16, 930), parsed.ml_closing_dg37);
    try std.testing.expectEqual(@as(i16, -90), parsed.ml_intern_dg37);
    try std.testing.expectEqual(@as(usize, 1), parsed.triloops.len);
    try std.testing.expectEqualStrings("CAACG", parsed.triloops.items[0].seqSlice());
}
