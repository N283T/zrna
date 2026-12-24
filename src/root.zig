//! zrna — clean-room pure-Zig RNA secondary structure folding, partition function,
//! MEA, and inverse design engine.

pub const par_parser = @import("par_parser.zig");
pub const params = @import("params.zig");
pub const eval = @import("eval.zig");
pub const mfe = @import("mfe.zig");
pub const pf = @import("pf.zig");
pub const design = @import("design.zig");

pub const Params = params.Params;
pub const ModelOptions = params.ModelOptions;
pub const Dangles = params.Dangles;

test {
    _ = par_parser;
    _ = params;
    _ = eval;
    _ = mfe;
    _ = pf;
    _ = design;
}
