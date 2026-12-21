const std = @import("std");
const fasta = @import("fasta");

var countall: u32 = 0;
var countalt: u32 = 0;

const SignalP = struct {
    id: u32,
    nn_cutpos: u8,
    nn_vote: u4,
    hmm_cutpos: u8,
    hmm_prob: f32,
};

const ProteinIdentifier = enum(u32) { _ };

const SignalPMap = std.AutoHashMapUnmanaged(ProteinIdentifier, SignalP);

pub fn main(init: std.process.Init) !void {
    const io = init.io;
    const allocator = init.gpa;

    const args = try init.minimal.args.toSlice(init.arena.allocator());
    if (args.len != 3) {
        std.debug.print("Usage: {s} <proteome.fa> <signalp.tab>\n", .{args[0]});
        return;
    }
    const proteome = args[1];
    const signalp = args[2];

    var write_buffer: [1024]u8 = undefined;
    var stdout_impl = std.Io.File.stdout().writer(io, &write_buffer);
    const stdout = &stdout_impl.interface;

    const number_of_sequences = try countSequences(io, proteome);
    std.debug.print("Number of sequences: {d}\n", .{number_of_sequences});

    const secreted = try countSecreted(io, signalp);
    std.debug.print("Secreted: {d}\n", .{secreted});

    var plasmids = try parseSecreted(io, allocator, signalp);
    defer {
        plasmids.deinit(allocator);
    }
    try stdout.print("Number of secreted proteins: {d}\n", .{plasmids.count()});

    const proteome_file = try std.Io.Dir.cwd().openFile(init.io, proteome, .{});
    defer proteome_file.close(init.io);

    var storage: [4]fasta.Protein = undefined;
    var queue: std.Io.Queue(fasta.Protein) = .init(&storage);
    var producer_task = try io.concurrent(fasta.parseProtein, .{ io, allocator, &queue, proteome_file });
    defer producer_task.cancel(io) catch {};

    while (true) {
        const myProtein = queue.getOne(io) catch |err| switch (err) {
            error.Closed => break,
            error.Canceled => return,
        };
        defer myProtein.deinit(allocator);

        var it = std.mem.splitScalar(u8, myProtein.header, '|');
        var captured = std.ArrayList([]const u8).empty;
        defer captured.deinit(allocator);
        while (it.next()) |value| {
            try captured.append(allocator, value);
        }
        const myProteinIdentifier = captured.items[2];
        const idNumber = try std.fmt.parseInt(u32, myProteinIdentifier, 10);
//        const idEnum: ProteinIdentifier = @enumFromInt(idNumber);
        const idEnum: ProteinIdentifier = @fromBackingInt(@intCast(idNumber));        
        //        try stdout.print("{d}\n", .{idNumber});
        //        try stdout.print("{}\n", .{idEnum});
        if (plasmids.get(idEnum)) |value| {
            try printSecreted(allocator, stdout, myProtein, value);
        }
    }

    try stdout.flush();
    std.debug.print("Found {d} secreted proteins and {d} alternate start sites.\n", .{ countall, countalt });
}

fn printSecreted(allocator: std.mem.Allocator, writer: *std.Io.Writer, protein: fasta.Protein, signalp: SignalP) !void {
    try writer.print("{f}", .{protein});
    const new_header = try std.fmt.allocPrint(allocator, "{s}|secreted", .{protein.header});
    defer allocator.free(new_header);
    const secreted_protein = try fasta.Protein.init(allocator, new_header, protein.sequence[signalp.nn_cutpos - 1 ..]);
    defer secreted_protein.deinit(allocator);
    try writer.print("{f}", .{secreted_protein});
    countall += 1;
    if (signalp.nn_cutpos != signalp.hmm_cutpos) {
        const new_header2 = try std.fmt.allocPrint(allocator, "{s}|secreted_alt", .{protein.header});
        defer allocator.free(new_header2);
        const secreted_protein2 = try fasta.Protein.init(allocator, new_header2, protein.sequence[signalp.hmm_cutpos - 1 ..]);
        defer secreted_protein2.deinit(allocator);
        try writer.print("{f}", .{secreted_protein2});
        countalt += 1;
    }
}

fn parseSecreted(io: std.Io, allocator: std.mem.Allocator, filename: []const u8) !SignalPMap {
    const file = try std.Io.Dir.cwd().openFile(io, filename, .{});
    defer file.close(io);

    var sps: SignalPMap = .empty;
    errdefer sps.deinit(allocator);

    var buffer: [128]u8 = undefined;
    var file_reader = file.reader(io, &buffer);

    while (try file_reader.interface.takeDelimiter('\n')) |line| {
        if (line[0] == '#') continue;
        var fields = std.mem.splitScalar(u8, line, '\t');
        const sp = SignalP{
            .id = try std.fmt.parseInt(u32, fields.next().?, 10),
            .nn_cutpos = try std.fmt.parseInt(u8, fields.next().?, 10),
            .nn_vote = try std.fmt.parseInt(u4, fields.next().?, 10),
            .hmm_cutpos = try std.fmt.parseInt(u8, fields.next().?, 10),
            .hmm_prob = try std.fmt.parseFloat(f32, fields.next().?),
        };
//        try sps.put(allocator, @enumFromInt(sp.id), sp);
        try sps.put(allocator, @fromBackingInt(@intCast(sp.id)), sp);        
    }

    return sps;
}

fn countSecreted(io: std.Io, filename: []const u8) !u16 {
    const file = try std.Io.Dir.cwd().openFile(io, filename, .{});
    defer file.close(io);

    var count: u16 = 0;
    var buffer: [128]u8 = undefined;
    var file_reader = file.reader(io, &buffer);

    while (try file_reader.interface.takeDelimiter('\n')) |line| {
        if (line.len == 0) {
            continue;
        }
        if (line[0] == '#') {
            continue;
        }
        count += 1;
    }

    return count;
}

fn countSequences2(io: std.Io, filename: []const u8) !u16 {
    const file = try std.Io.Dir.cwd().openFile(io, filename, .{});
    defer file.close(io);

    var count: u16 = 0;
    var buffer: [1024 * 16]u8 = undefined;
    var file_reader = file.reader(io, &buffer);

    // throw away the blank one at the start
    std.debug.print("{?s}\n", .{try file_reader.interface.takeDelimiter('>')});
    while (try file_reader.interface.takeDelimiter('>')) |_| {
        count += 1;
    }

    return count;
}

fn countSequences(io: std.Io, filename: []const u8) !u16 {
    const file = try std.Io.Dir.cwd().openFile(io, filename, .{});
    defer file.close(io);

    var count: u16 = 0;
    var buffer: [1024]u8 = undefined;

    while (true) {
        const n = file.readStreaming(io, &.{&buffer}) catch |err| {
            if (err == error.EndOfStream) break;
            return err;
        };
        if (n == 0) break;

        var i: u16 = 0;
        while (i < n) : (i += 1) {
            if (buffer[i] == '>') {
                count += 1;
            }
        }
    }
    return count;
}
