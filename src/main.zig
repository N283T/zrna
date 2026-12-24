const std = @import("std");
const build_options = @import("build_options");
const zbiokit = @import("zbiokit_commons");
const zrna = @import("zrna");

const max_input_bytes: usize = 256 * 1024 * 1024; // 256 MiB

const usage_text =
    \\zrna {s} — pure-Zig Turner 2004 RNA folding, partition function & inverse design
    \\
    \\USAGE:
    \\  zrna fold   [SEQUENCE | -i FILE.fa[.gz]] [OPTIONS]
    \\  zrna eval   <SEQUENCE> <DOT_BRACKET> [OPTIONS]
    \\  zrna design --target <DOT_BRACKET> [OPTIONS]
    \\
    \\THERMODYNAMIC OPTIONS:
    \\  -P, --param-file PATH Path to RNAfold v2.0 .par file
    \\                        (default: $ZRNA_PARAM_FILE or ~/.cache/zrna/rna_turner2004.par)
    \\  -T, --temp C          Temperature in Celsius (default: 37.0)
    \\  -d, --dangles 0|1|2   Dangling-end model (default: 2)
    \\      --noLP            Disallow lonely (isolated) base pairs
    \\      --noGU            Disallow G-U wobble pairs
    \\      --circ            Assume circular RNA
    \\
    \\FOLD OPTIONS:
    \\  -p, --partfunc        Compute McCaskill partition function, diversity & centroid
    \\      --mea             Also emit Maximum Expected Accuracy (MEA) structure
    \\      --gamma G         MEA pairing weight gamma (default: 1.0)
    \\      --bpp PATH        Write upper-triangular base-pair probabilities (i j p, 1-based)
    \\  -i, --input PATH      FASTA or plain-text sequence file (supports .gz/.zst/.lz4)
    \\  -j, --threads N       Worker threads for batch mode (default: 0 = auto)
    \\      --json            Emit machine-readable JSON (one object per line in batch mode)
    \\
    \\DESIGN OPTIONS:
    \\      --target SS       Target nested dot-bracket structure (required)
    \\      --mode MODE       mfe | defect (default: defect)
    \\      --max-steps N     Maximum optimization steps (default: 1000)
    \\      --seed S          PRNG seed (default: 42)
    \\      --sa-temp T       Simulated annealing initial temperature (default: 0.35)
    \\      --json            Emit machine-readable JSON output
    \\
    \\  -h, --help            Show help
    \\  -V, --version         Show version
    \\
;

const SeqItem = struct {
    id: []const u8,
    seq: []const u8,
    owns_id: bool = false,
    owns_seq: bool = false,
};

const FoldJobResult = struct {
    id: []const u8,
    len: usize,
    mfe_dcal: i32,
    mfe_struct: []u8,
    has_pf: bool = false,
    dg_ens_kcal: f64 = 0.0,
    mfe_freq: f64 = 0.0,
    diversity: f64 = 0.0,
    centroid_struct: []u8 = &.{},
    centroid_energy_dcal: i32 = 0,
    centroid_dist: f64 = 0.0,
    mea_struct: []u8 = &.{},
    mea_energy_dcal: i32 = 0,
    mea_score: f64 = 0.0,
    err_msg: ?[]const u8 = null,
    pf_full: ?zrna.pf.PfResult = null,

    fn deinit(self: *FoldJobResult, allocator: std.mem.Allocator) void {
        if (self.pf_full) |*p| {
            p.deinit(allocator);
        } else {
            if (self.mfe_struct.len > 0) allocator.free(self.mfe_struct);
            if (self.centroid_struct.len > 0) allocator.free(self.centroid_struct);
            if (self.mea_struct.len > 0) allocator.free(self.mea_struct);
        }
        self.* = undefined;
    }
};

fn writeJsonString(w: *std.Io.Writer, s: []const u8) !void {
    try w.writeByte('"');
    for (s) |ch| {
        switch (ch) {
            '"' => try w.writeAll("\\\""),
            '\\' => try w.writeAll("\\\\"),
            '\n' => try w.writeAll("\\n"),
            '\r' => try w.writeAll("\\r"),
            '\t' => try w.writeAll("\\t"),
            else => try w.writeByte(ch),
        }
    }
    try w.writeByte('"');
}

fn parseDangles(s: []const u8) !zrna.Dangles {
    if (std.mem.eql(u8, s, "0")) return .none;
    if (std.mem.eql(u8, s, "1")) return .some;
    if (std.mem.eql(u8, s, "2")) return .all;
    return error.InvalidDangles;
}

fn readStdinAll(allocator: std.mem.Allocator, io: std.Io) ![]u8 {
    var buf: [8192]u8 = undefined;
    var reader = std.Io.File.stdin().reader(io, &buf);
    var out: std.ArrayList(u8) = .empty;
    errdefer out.deinit(allocator);
    while (true) {
        const chunk = reader.interface.peekGreedy(1) catch |err| switch (err) {
            error.EndOfStream => break,
            else => return err,
        };
        if (chunk.len == 0) break;
        try out.appendSlice(allocator, chunk);
        reader.interface.toss(chunk.len);
        if (out.items.len > max_input_bytes) return error.FileTooLarge;
    }
    return out.toOwnedSlice(allocator);
}

fn parseInputRecords(allocator: std.mem.Allocator, raw: []const u8) !std.ArrayList(SeqItem) {
    var items: std.ArrayList(SeqItem) = .empty;
    errdefer {
        for (items.items) |it| {
            if (it.owns_id) allocator.free(it.id);
            if (it.owns_seq) allocator.free(it.seq);
        }
        items.deinit(allocator);
    }

    const trimmed = std.mem.trim(u8, raw, " \t\r\n");
    if (trimmed.len == 0) return items;

    if (trimmed[0] == '>') {
        var iter = zbiokit.io.seq.fasta.Iterator.init(raw);
        while (try iter.next(allocator)) |rec| {
            try items.append(allocator, .{
                .id = rec.id,
                .seq = rec.seq,
                .owns_id = false,
                .owns_seq = true,
            });
        }
    } else {
        var idx: usize = 0;
        var lines = std.mem.splitScalar(u8, raw, '\n');
        while (lines.next()) |line_raw| {
            const line = std.mem.trim(u8, line_raw, " \t\r");
            if (line.len == 0 or line[0] == '#') continue;
            // Support optional "id<tab/space>seq" or plain sequence per line.
            if (std.mem.indexOfAny(u8, line, " \t")) |sp| {
                const id = std.mem.trim(u8, line[0..sp], " \t");
                const seq = std.mem.trim(u8, line[sp + 1 ..], " \t");
                try items.append(allocator, .{ .id = id, .seq = seq });
            } else {
                const id = try std.fmt.allocPrint(allocator, "seq{d}", .{idx + 1});
                try items.append(allocator, .{ .id = id, .seq = line, .owns_id = true });
            }
            idx += 1;
        }
    }
    return items;
}

const BatchCtx = struct {
    items: []const SeqItem,
    results: []FoldJobResult,
    params: *const zrna.Params,
    do_pf: bool,
    do_mea: bool,
    keep_bpp: bool,
    gamma: f64,
    alloc: std.mem.Allocator,
};

fn foldWorker(ctx: *const BatchCtx, start: usize, end: usize) void {
    for (start..end) |i| {
        const item = ctx.items[i];
        var res = FoldJobResult{
            .id = item.id,
            .len = item.seq.len,
            .mfe_dcal = 0,
            .mfe_struct = &.{},
        };
        if (ctx.do_pf) {
            const pf_res = zrna.pf.partitionFunction(ctx.alloc, item.seq, ctx.params, ctx.gamma) catch |err| {
                res.err_msg = @errorName(err);
                ctx.results[i] = res;
                continue;
            };
            res.has_pf = true;
            res.mfe_dcal = pf_res.mfe_dcal;
            res.mfe_struct = pf_res.mfe_struct;
            res.dg_ens_kcal = pf_res.dg_ens_kcal;
            res.mfe_freq = pf_res.mfe_freq;
            res.diversity = pf_res.diversity;
            res.centroid_struct = pf_res.centroid_struct;
            res.centroid_energy_dcal = pf_res.centroid_energy_dcal;
            res.centroid_dist = pf_res.centroid_dist;
            res.mea_struct = pf_res.mea_struct;
            res.mea_energy_dcal = pf_res.mea_energy_dcal;
            res.mea_score = pf_res.mea_score;
            if (ctx.keep_bpp) {
                res.pf_full = pf_res;
            } else {
                // Free large bpp/indx arrays right away to keep memory bounded in batch mode.
                ctx.alloc.free(pf_res.bpp);
                ctx.alloc.free(pf_res.indx);
            }
        } else {
            const mfe_res = zrna.mfe.fold(ctx.alloc, item.seq, ctx.params) catch |err| {
                res.err_msg = @errorName(err);
                ctx.results[i] = res;
                continue;
            };
            res.mfe_dcal = mfe_res.energy_dcal;
            res.mfe_struct = mfe_res.structure;
        }
        ctx.results[i] = res;
    }
}

fn loadParams(
    alloc: std.mem.Allocator,
    io: std.Io,
    environ: *const std.process.Environ.Map,
    override_path: ?[]const u8,
    opts: zrna.ModelOptions,
) !zrna.Params {
    const path = if (override_path) |p|
        try alloc.dupe(u8, p)
    else
        zrna.par_parser.defaultParamPath(alloc, environ) catch |err| {
            std.debug.print(
                "Missing RNAfold v2.0 parameter file ({}).\n" ++
                    "Pass '--param-file <path.par>' or set ZRNA_PARAM_FILE (or place rna_turner2004.par in ~/.cache/zrna/).\n",
                .{err},
            );
            return err;
        };
    defer alloc.free(path);

    const raw = zrna.par_parser.loadParFile(alloc, io, path) catch |err| {
        std.debug.print(
            "Failed to load RNAfold v2.0 parameter file '{s}' ({}).\n" ++
                "Supply any RNAfold v2.0 .par file via '--param-file <path.par>' or ZRNA_PARAM_FILE.\n",
            .{ path, err },
        );
        return err;
    };
    defer alloc.destroy(raw);
    return zrna.Params.initFromRaw(raw, opts);
}

fn cmdFold(alloc: std.mem.Allocator, io: std.Io, environ: *const std.process.Environ.Map, args: []const []const u8, stdout: *std.Io.Writer) !void {
    var opts: zrna.ModelOptions = .{};
    var param_file: ?[]const u8 = null;
    var do_pf = false;
    var do_mea = false;
    var gamma: f64 = 1.0;
    var bpp_path: ?[]const u8 = null;
    var input_path: ?[]const u8 = null;
    var positional_seq: ?[]const u8 = null;
    var n_threads: usize = 0;
    var json_out = false;

    var i: usize = 0;
    while (i < args.len) : (i += 1) {
        const a = args[i];
        if (std.mem.eql(u8, a, "-P") or std.mem.eql(u8, a, "--param-file")) {
            i += 1;
            if (i >= args.len) return error.MissingArgValue;
            param_file = args[i];
        } else if (std.mem.eql(u8, a, "-T") or std.mem.eql(u8, a, "--temp")) {
            i += 1;
            if (i >= args.len) return error.MissingArgValue;
            opts.temperature = try std.fmt.parseFloat(f64, args[i]);
        } else if (std.mem.eql(u8, a, "-d") or std.mem.eql(u8, a, "--dangles")) {
            i += 1;
            if (i >= args.len) return error.MissingArgValue;
            opts.dangles = try parseDangles(args[i]);
        } else if (std.mem.eql(u8, a, "--noLP")) {
            opts.no_lp = true;
        } else if (std.mem.eql(u8, a, "--noGU")) {
            opts.no_gu = true;
        } else if (std.mem.eql(u8, a, "--circ")) {
            opts.circ = true;
        } else if (std.mem.eql(u8, a, "-p") or std.mem.eql(u8, a, "--partfunc")) {
            do_pf = true;
        } else if (std.mem.eql(u8, a, "--mea")) {
            do_pf = true;
            do_mea = true;
        } else if (std.mem.eql(u8, a, "--gamma")) {
            i += 1;
            if (i >= args.len) return error.MissingArgValue;
            gamma = try std.fmt.parseFloat(f64, args[i]);
        } else if (std.mem.eql(u8, a, "--bpp")) {
            i += 1;
            if (i >= args.len) return error.MissingArgValue;
            bpp_path = args[i];
            do_pf = true;
        } else if (std.mem.eql(u8, a, "-i") or std.mem.eql(u8, a, "--input")) {
            i += 1;
            if (i >= args.len) return error.MissingArgValue;
            input_path = args[i];
        } else if (std.mem.eql(u8, a, "-j") or std.mem.eql(u8, a, "--threads")) {
            i += 1;
            if (i >= args.len) return error.MissingArgValue;
            n_threads = try std.fmt.parseInt(usize, args[i], 10);
        } else if (std.mem.eql(u8, a, "--json")) {
            json_out = true;
        } else if (std.mem.eql(u8, a, "-h") or std.mem.eql(u8, a, "--help")) {
            std.debug.print(usage_text, .{build_options.version});
            return;
        } else if (a.len > 0 and a[0] == '-') {
            std.debug.print("unknown option: {s}\n", .{a});
            std.process.exit(2);
        } else {
            positional_seq = a;
        }
    }

    var raw_data: ?[]u8 = null;
    defer if (raw_data) |buf| alloc.free(buf);

    var items: std.ArrayList(SeqItem) = .empty;
    defer {
        for (items.items) |it| {
            if (it.owns_id) alloc.free(it.id);
            if (it.owns_seq) alloc.free(it.seq);
        }
        items.deinit(alloc);
    }

    if (input_path) |path| {
        if (std.mem.eql(u8, path, "-")) {
            raw_data = try readStdinAll(alloc, io);
        } else {
            raw_data = try zbiokit.io.compress.readFileMaybeCompressed(alloc, io, path, max_input_bytes);
        }
        items = try parseInputRecords(alloc, raw_data.?);
    } else if (positional_seq) |s| {
        try items.append(alloc, .{ .id = "seq1", .seq = s });
    } else {
        raw_data = try readStdinAll(alloc, io);
        items = try parseInputRecords(alloc, raw_data.?);
    }

    if (items.items.len == 0) return;

    const params = try loadParams(alloc, io, environ, param_file, opts);
    const results = try alloc.alloc(FoldJobResult, items.items.len);
    defer {
        for (results) |*r| r.deinit(alloc);
        alloc.free(results);
    }

    const ctx = BatchCtx{
        .items = items.items,
        .results = results,
        .params = &params,
        .do_pf = do_pf,
        .do_mea = do_mea,
        .keep_bpp = (bpp_path != null and items.items.len == 1),
        .gamma = gamma,
        .alloc = alloc,
    };

    try zbiokit.thread.parallelForRange(
        alloc,
        items.items.len,
        .{ .n_threads = n_threads, .min_items_per_thread = 1 },
        &ctx,
        foldWorker,
    );

    for (items.items, results) |item, *res| {
        if (res.err_msg) |em| {
            if (json_out) {
                try stdout.writeAll("{\"id\":");
                try writeJsonString(stdout, item.id);
                try stdout.writeAll(",\"error\":");
                try writeJsonString(stdout, em);
                try stdout.writeAll("}\n");
            } else {
                try stdout.print(">{s}\nERROR: {s}\n", .{ item.id, em });
            }
            continue;
        }

        const mfe_kcal = @as(f64, @floatFromInt(res.mfe_dcal)) / 100.0;
        if (json_out) {
            try stdout.writeAll("{\"id\":");
            try writeJsonString(stdout, item.id);
            try stdout.print(",\"len\":{d},\"mfe_dcal\":{d},\"mfe_kcal\":{d:.2},\"structure\":", .{
                res.len,
                res.mfe_dcal,
                mfe_kcal,
            });
            try writeJsonString(stdout, res.mfe_struct);
            if (res.has_pf) {
                const cent_kcal = @as(f64, @floatFromInt(res.centroid_energy_dcal)) / 100.0;
                try stdout.print(
                    ",\"dg_ens_kcal\":{d:.6},\"mfe_freq\":{d:.6},\"diversity\":{d:.4},\"centroid\":",
                    .{ res.dg_ens_kcal, res.mfe_freq, res.diversity },
                );
                try writeJsonString(stdout, res.centroid_struct);
                try stdout.print(",\"centroid_kcal\":{d:.2},\"centroid_dist\":{d:.4}", .{
                    cent_kcal,
                    res.centroid_dist,
                });
                if (do_mea) {
                    const mea_kcal = @as(f64, @floatFromInt(res.mea_energy_dcal)) / 100.0;
                    try stdout.writeAll(",\"mea\":");
                    try writeJsonString(stdout, res.mea_struct);
                    try stdout.print(",\"mea_kcal\":{d:.2},\"mea_score\":{d:.4}", .{
                        mea_kcal,
                        res.mea_score,
                    });
                }
            }
            try stdout.writeAll("}\n");
        } else {
            if (items.items.len > 1 or input_path != null) {
                try stdout.print(">{s}\n", .{item.id});
            }
            try stdout.print("{s}\n{s} ({d:6.2})\n", .{ item.seq, res.mfe_struct, mfe_kcal });
            if (res.has_pf) {
                const cent_kcal = @as(f64, @floatFromInt(res.centroid_energy_dcal)) / 100.0;
                try stdout.print("ensemble [{d:6.2}] freq={d:.6} diversity={d:.2}\n", .{
                    res.dg_ens_kcal,
                    res.mfe_freq,
                    res.diversity,
                });
                try stdout.print("{s} {{{d:6.2} d={d:.2}}} centroid\n", .{
                    res.centroid_struct,
                    cent_kcal,
                    res.centroid_dist,
                });
                if (do_mea) {
                    const mea_kcal = @as(f64, @floatFromInt(res.mea_energy_dcal)) / 100.0;
                    try stdout.print("{s} {{{d:6.2} MEA={d:.2}}}\n", .{
                        res.mea_struct,
                        mea_kcal,
                        res.mea_score,
                    });
                }
            }
        }

        if (bpp_path) |bp_path| {
            if (res.pf_full) |*p| {
                const file = try std.Io.Dir.cwd().createFile(io, bp_path, .{});
                defer file.close(io);
                var fbuf: [8192]u8 = undefined;
                var fw = file.writer(io, &fbuf);
                for (0..p.n) |row| {
                    for (row + 1..p.n) |col| {
                        const prob = p.getBpp(row, col);
                        if (prob >= 1e-6) {
                            try fw.interface.print("{d}\t{d}\t{d:.8}\n", .{ row + 1, col + 1, prob });
                        }
                    }
                }
                try fw.interface.flush();
            }
        }
    }
}

fn cmdEval(alloc: std.mem.Allocator, io: std.Io, environ: *const std.process.Environ.Map, args: []const []const u8, stdout: *std.Io.Writer) !void {
    var opts: zrna.ModelOptions = .{};
    var param_file: ?[]const u8 = null;
    var json_out = false;
    var pos: [2][]const u8 = undefined;
    var n_pos: usize = 0;

    var i: usize = 0;
    while (i < args.len) : (i += 1) {
        const a = args[i];
        if (std.mem.eql(u8, a, "-P") or std.mem.eql(u8, a, "--param-file")) {
            i += 1;
            if (i >= args.len) return error.MissingArgValue;
            param_file = args[i];
        } else if (std.mem.eql(u8, a, "-T") or std.mem.eql(u8, a, "--temp")) {
            i += 1;
            if (i >= args.len) return error.MissingArgValue;
            opts.temperature = try std.fmt.parseFloat(f64, args[i]);
        } else if (std.mem.eql(u8, a, "-d") or std.mem.eql(u8, a, "--dangles")) {
            i += 1;
            if (i >= args.len) return error.MissingArgValue;
            opts.dangles = try parseDangles(args[i]);
        } else if (std.mem.eql(u8, a, "--circ")) {
            opts.circ = true;
        } else if (std.mem.eql(u8, a, "--json")) {
            json_out = true;
        } else if (std.mem.eql(u8, a, "-h") or std.mem.eql(u8, a, "--help")) {
            std.debug.print(usage_text, .{build_options.version});
            return;
        } else if (n_pos < 2) {
            pos[n_pos] = a;
            n_pos += 1;
        } else {
            std.debug.print("unexpected argument: {s}\n", .{a});
            std.process.exit(2);
        }
    }

    if (n_pos < 2) {
        std.debug.print("eval requires <SEQUENCE> <DOT_BRACKET>\n", .{});
        std.process.exit(2);
    }

    const params = try loadParams(alloc, io, environ, param_file, opts);
    const e_dcal = try zrna.eval.evalStructure(alloc, pos[0], pos[1], &params);
    const e_kcal = @as(f64, @floatFromInt(e_dcal)) / 100.0;

    if (json_out) {
        try stdout.print("{{\"energy_dcal\":{d},\"energy_kcal\":{d:.2}}}\n", .{ e_dcal, e_kcal });
    } else {
        try stdout.print("{d} ({d:.2} kcal/mol)\n", .{ e_dcal, e_kcal });
    }
}

fn cmdDesign(alloc: std.mem.Allocator, io: std.Io, environ: *const std.process.Environ.Map, args: []const []const u8, stdout: *std.Io.Writer) !void {
    var model_opts: zrna.ModelOptions = .{};
    var param_file: ?[]const u8 = null;
    var target: ?[]const u8 = null;
    var mode: zrna.design.DesignMode = .defect;
    var max_steps: usize = 1000;
    var seed: u64 = 42;
    var sa_temp: f64 = 0.35;
    var json_out = false;

    var i: usize = 0;
    while (i < args.len) : (i += 1) {
        const a = args[i];
        if (std.mem.eql(u8, a, "--target")) {
            i += 1;
            if (i >= args.len) return error.MissingArgValue;
            target = args[i];
        } else if (std.mem.eql(u8, a, "--mode")) {
            i += 1;
            if (i >= args.len) return error.MissingArgValue;
            if (std.mem.eql(u8, args[i], "mfe")) {
                mode = .mfe;
            } else if (std.mem.eql(u8, args[i], "defect")) {
                mode = .defect;
            } else {
                std.debug.print("unknown mode: {s}\n", .{args[i]});
                std.process.exit(2);
            }
        } else if (std.mem.eql(u8, a, "--max-steps")) {
            i += 1;
            if (i >= args.len) return error.MissingArgValue;
            max_steps = try std.fmt.parseInt(usize, args[i], 10);
        } else if (std.mem.eql(u8, a, "--seed")) {
            i += 1;
            if (i >= args.len) return error.MissingArgValue;
            seed = try std.fmt.parseInt(u64, args[i], 10);
        } else if (std.mem.eql(u8, a, "--sa-temp")) {
            i += 1;
            if (i >= args.len) return error.MissingArgValue;
            sa_temp = try std.fmt.parseFloat(f64, args[i]);
        } else if (std.mem.eql(u8, a, "-P") or std.mem.eql(u8, a, "--param-file")) {
            i += 1;
            if (i >= args.len) return error.MissingArgValue;
            param_file = args[i];
        } else if (std.mem.eql(u8, a, "-T") or std.mem.eql(u8, a, "--temp")) {
            i += 1;
            if (i >= args.len) return error.MissingArgValue;
            model_opts.temperature = try std.fmt.parseFloat(f64, args[i]);
        } else if (std.mem.eql(u8, a, "-d") or std.mem.eql(u8, a, "--dangles")) {
            i += 1;
            if (i >= args.len) return error.MissingArgValue;
            model_opts.dangles = try parseDangles(args[i]);
        } else if (std.mem.eql(u8, a, "--noLP")) {
            model_opts.no_lp = true;
        } else if (std.mem.eql(u8, a, "--noGU")) {
            model_opts.no_gu = true;
        } else if (std.mem.eql(u8, a, "--json")) {
            json_out = true;
        } else if (std.mem.eql(u8, a, "-h") or std.mem.eql(u8, a, "--help")) {
            std.debug.print(usage_text, .{build_options.version});
            return;
        } else {
            std.debug.print("unknown option: {s}\n", .{a});
            std.process.exit(2);
        }
    }

    const tgt = target orelse {
        std.debug.print("design requires --target <DOT_BRACKET>\n", .{});
        std.process.exit(2);
    };

    const params = try loadParams(alloc, io, environ, param_file, model_opts);
    var res = try zrna.design.design(alloc, .{
        .target = tgt,
        .seed = seed,
        .max_steps = max_steps,
        .mode = mode,
        .sa_temp = sa_temp,
    }, &params);
    defer res.deinit(alloc);

    const mfe_kcal = @as(f64, @floatFromInt(res.mfe_dcal)) / 100.0;
    if (json_out) {
        try stdout.writeAll("{\"target\":");
        try writeJsonString(stdout, tgt);
        try stdout.writeAll(",\"sequence\":");
        try writeJsonString(stdout, res.sequence);
        try stdout.writeAll(",\"mfe_struct\":");
        try writeJsonString(stdout, res.mfe_struct);
        try stdout.print(
            ",\"mfe_dcal\":{d},\"mfe_kcal\":{d:.2},\"mfe_dist\":{d},\"defect\":{d:.6},\"steps\":{d},\"exact_match\":{}}}\n",
            .{ res.mfe_dcal, mfe_kcal, res.mfe_dist, res.defect, res.steps, res.exact_match },
        );
    } else {
        try stdout.print("seq:    {s}\n", .{res.sequence});
        try stdout.print("target: {s}\n", .{tgt});
        try stdout.print("mfe:    {s} ({d:.2} kcal/mol, dist={d}, defect={d:.4}, steps={d}, exact={})\n", .{
            res.mfe_struct,
            mfe_kcal,
            res.mfe_dist,
            res.defect,
            res.steps,
            res.exact_match,
        });
    }
}

pub fn main(init: std.process.Init) !void {
    const alloc = init.gpa;
    const io = init.io;
    const args = try init.minimal.args.toSlice(init.arena.allocator());

    if (args.len < 2) {
        std.debug.print(usage_text, .{build_options.version});
        std.process.exit(2);
    }

    var out_buf: [8192]u8 = undefined;
    var out_writer = std.Io.File.stdout().writer(io, &out_buf);
    const stdout = &out_writer.interface;

    const cmd = args[1];
    if (std.mem.eql(u8, cmd, "-h") or std.mem.eql(u8, cmd, "--help")) {
        std.debug.print(usage_text, .{build_options.version});
        return;
    }
    if (std.mem.eql(u8, cmd, "-V") or std.mem.eql(u8, cmd, "--version")) {
        try stdout.print("zrna {s}\n", .{build_options.version});
        try stdout.flush();
        return;
    }

    if (std.mem.eql(u8, cmd, "fold")) {
        try cmdFold(alloc, io, init.environ_map, args[2..], stdout);
    } else if (std.mem.eql(u8, cmd, "eval")) {
        try cmdEval(alloc, io, init.environ_map, args[2..], stdout);
    } else if (std.mem.eql(u8, cmd, "design")) {
        try cmdDesign(alloc, io, init.environ_map, args[2..], stdout);
    } else {
        std.debug.print("unknown command: {s}\n\n", .{cmd});
        std.debug.print(usage_text, .{build_options.version});
        std.process.exit(2);
    }

    try stdout.flush();
}
