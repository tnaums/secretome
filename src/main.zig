const std = @import("std");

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

    {
    const number_of_sequences = try countSequences(io, proteome);
    std.debug.print("Number of sequences: {d}\n", .{number_of_sequences});
    }
    
    {
    const number_of_sequences = try countSequences2(io, proteome);
    std.debug.print("Number of sequences2: {d}\n", .{number_of_sequences});
    }
    const secreted = try countSecreted(io, signalp);
    std.debug.print("Secreted: {d}\n", .{secreted});    

    var spa = try parseSecreted(io, allocator, signalp);
    defer spa.deinit(allocator);
    
    for (spa.items(.id), spa.items(.nn_cutpos)) |id, pos| {
        std.debug.print("{d}: {d}\n", .{ id, pos });
    }    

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
//        std.debug.print("n: {d}\n", .{n});
    }
    return count;
}
