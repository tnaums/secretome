const std = @import("std");
const fasta = @import("fasta");

const SignalP = struct {
    id: u16,
    nn_cutpos: u8,
    nn_vote: u4,
    hmm_cutpos: u8,
    hmm_prob: f32,
};

const SignalPArray = std.MultiArrayList(SignalP);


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
    
    {
    const number_of_sequences = try countSequences(io, proteome);
    std.debug.print("Number of sequences: {d}\n", .{number_of_sequences});
    }

    const secreted = try countSecreted(io, signalp);
    std.debug.print("Secreted: {d}\n", .{secreted});    

    var count_secreted: u16 = 0;
    var count_alt: u16 = 0;
    
    var spa = try parseSecreted(io, allocator, signalp);
    defer spa.deinit(allocator);
    
    // Parse proteins from proteome and store as slice of Protein types. Index should be
    // one less than identifier.
    const proteome_file = try std.Io.Dir.cwd().openFile(io, proteome, .{});
    defer proteome_file.close(io);

    var proteins = std.ArrayList(fasta.Protein).empty;
    defer {
        for (proteins.items) |protein| {
            protein.deinit(allocator);
        }
        proteins.deinit(allocator);
    }


    var storage: [4]fasta.Protein = undefined;
    var queue: std.Io.Queue(fasta.Protein) = .init(&storage);
    var producer_task = try io.concurrent(fasta.parseProtein, .{ io, allocator, &queue, proteome_file });
    defer producer_task.cancel(io) catch {};

    while (true) {
        const myProtein = queue.getOne(io) catch |err| switch (err) {
            error.Closed => break,
            error.Canceled => return,
        };
        try proteins.append(allocator, myProtein);
    }

    for (spa.items(.id), spa.items(.nn_cutpos), spa.items(.hmm_cutpos)) |id, pos1, pos2| {
        const i: usize = id;
        const full_length = proteins.items[i - 1];
        const new_header = try std.fmt.allocPrint(allocator, "{s}|secreted", .{full_length.header});
        defer allocator.free(new_header);
        const secreted_protein = try fasta.Protein.init(allocator, new_header, full_length.sequence[pos1 - 1..]);
        defer secreted_protein.deinit(allocator);
        try stdout.print("{f}{f}", .{ full_length, secreted_protein });
        count_secreted += 1;
        if (pos1 != pos2) {
            const new_header2 = try std.fmt.allocPrint(allocator, "{s}|secreted_alt", .{full_length.header});
            defer allocator.free(new_header2);            
            const secreted_protein2 = try fasta.Protein.init(allocator, new_header2, full_length.sequence[pos2 - 1..]);
            defer secreted_protein2.deinit(allocator);
//            std.debug.print("-----\n{f}\n-----\n", .{ secreted_protein2 });
            try stdout.print("{f}", .{secreted_protein2});
            count_alt += 1;
        }
    }
    std.debug.print("Printed {d} secreted proteins with {d} alternate start sites.\n", .{ count_secreted, count_alt });
}

fn parseSecreted(io: std.Io, allocator: std.mem.Allocator, filename: []const u8) !SignalPArray {
    const file = try std.Io.Dir.cwd().openFile(io, filename, .{});
    defer file.close(io);

    //    var sps: std.MultiArrayList(SignalP)=.empty;
    var sps: SignalPArray =.empty;
    errdefer sps.deinit(allocator);

    var buffer: [128]u8 = undefined;
    var file_reader = file.reader(io, &buffer);

    while (try file_reader.interface.takeDelimiter('\n')) |line| {
        if (line[0] == '#') continue;
        var fields = std.mem.splitScalar(u8, line, '\t');
        const sp = SignalP {
             .id = try std.fmt.parseInt(u16, fields.next().?, 10),
             .nn_cutpos = try std.fmt.parseInt(u8, fields.next().?, 10),
             .nn_vote = try std.fmt.parseInt(u4, fields.next().?, 10),
             .hmm_cutpos = try std.fmt.parseInt(u8, fields.next().?, 10),
             .hmm_prob = try std.fmt.parseFloat(f32, fields.next().?),
        };
        try sps.append(allocator, sp);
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
