"""Connect integer window arithmetic to the original string and reference callbacks."""
from native_overlay import Reader, attr, u2, u4


def adapt(content, pool, edit, line_offsets=(), local_offsets=(), removed_locals=()):
    r = Reader(content)
    stack, locals_ = r.u2(), r.u2()
    original = r.take(r.u4())
    code = bytearray(original)
    bindings = edit(code)
    if len(code) != len(original) or r.u2() != 0:
        raise ValueError("Unexpected ReferenceBases code layout")
    attributes = []
    for _ in range(r.u2()):
        name = r.u2()
        value = r.take(r.u4())
        if pool.utf8[name] == b"LineNumberTable":
            lines = Reader(value)
            count = lines.u2()
            positions = dict(line_offsets)
            value = u2(count) + b"".join(
                u2(positions.get(pc, pc)) + u2(line)
                for pc, line in ((lines.u2(), lines.u2()) for _ in range(count))
            )
        elif pool.utf8[name] in (b"LocalVariableTable", b"LocalVariableTypeTable"):
            table = Reader(value)
            entries = []
            positions = dict(local_offsets)
            for _ in range(table.u2()):
                start, length = table.u2(), table.u2()
                identifier, signature, slot = table.u2(), table.u2(), table.u2()
                if slot in removed_locals:
                    continue
                new_start = positions.get(start, start)
                entries.append(u2(new_start) + u2(start + length - new_start)
                               + u2(identifier) + u2(signature) + u2(slot))
            value = u2(len(entries)) + b"".join(entries)
        attributes.append(attr(name, value))
    if r.pos != len(content):
        raise ValueError("Unexpected ReferenceBases code attributes")
    return (u2(max(stack, 5)) + u2(locals_) + u4(len(code)) + code
            + u2(0) + u2(len(attributes)) + b"".join(attributes)), bindings


def invoke(pool, bridge, binding):
    return b"\xb8" + u2(pool.method(bridge, *binding))


# dup2, bipush 32, lushr, l2i, istore_2, l2i. Leaves the low (end) int
# on the operand stack and stores the high (start) int in local 2.
UNPACK = bytes.fromhex("5c 10 20 7d 88 3d 88")


def window(pool, content, owner, bridge):
    bounds = ("referenceBasesBounds", "(III)J")
    padding = ("referenceBasesPadding", "(I)I")

    def edit(code):
        if (len(code) != 106 or code[16:25] != bytes.fromhex("64 10 0a 64 03 b8 006e 3d")
                or code[37:52] != bytes.fromhex("1c 10 14 60 04 60 2d b6 007a b8 007d 36 04")
                or code[86:94] != bytes.fromhex("10 15 19 05 b6 007a 64")):
            raise ValueError("Unexpected pinned ReferenceBases.annotate")
        # The original two start coordinates stay on the stack across the
        # getBases() callback and String(byte[]) with the JVM's default charset.
        decode = code[25:37]
        code[16:52] = (bytes(8) + decode + bytes.fromhex("2d b6 007a")
                       + invoke(pool, bridge, bounds) + UNPACK + bytes.fromhex("36 04"))
        # The release JAR performs StringUtils.repeat, String.join and both substrings.
        code[86:94] = bytes.fromhex("19 05 b6 007a") + invoke(pool, bridge, padding)
        return [bounds, padding]

    return adapt(content, pool, edit, ((25, 24), (37, 36)), ((25, 49), (37, 36)))


def middle(pool, content, owner, bridge):
    bounds = ("referenceBasesMiddle", "(II)J")

    def edit(code):
        if len(code) != 83 or code[59:79] != bytes.fromhex(
            "1b 05 6c 3d 2a b6 007a 05 6c 3e 2a 1d 1c 64 1d 1c 60 04 60"
        ):
            raise ValueError("Unexpected pinned ReferenceBases.getNMiddleBases")
        # Keep the input string available in local 0 and preserve the three
        # Utils.validateArg calls and the String.substring instruction at offset 79.
        code[59:79] = (bytes.fromhex("2a b6 007a 1b") + invoke(pool, bridge, bounds)
                       + UNPACK + bytes.fromhex("3e 2a 1c 1d 00"))
        return [bounds]

    # The two former Java locals held half-lengths. Rust returns the final indices.
    return adapt(content, pool, edit, removed_locals=(2, 3))
