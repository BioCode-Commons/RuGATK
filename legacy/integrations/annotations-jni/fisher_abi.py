"""Retain the release array accesses, checked addition, distribution, and JDK math."""
from native_overlay import Reader, attr, u2, u4


def adapt(pool, content, edit, omitted_locals=()):
    r = Reader(content)
    stack, locals_ = r.u2(), r.u2()
    code = bytearray(r.take(r.u4()))
    original_size = len(code)
    bindings = edit(code)
    if len(code) != original_size or r.u2():
        raise ValueError("Unexpected Fisher method layout")
    attrs = []
    for _ in range(r.u2()):
        name = r.u2()
        value = r.take(r.u4())
        if omitted_locals and pool.utf8[name] == b"LocalVariableTable":
            scopes = Reader(value)
            rows = [scopes.take(10) for _ in range(scopes.u2())]
            rows = [row for row in rows if int.from_bytes(row[-2:], "big") not in omitted_locals]
            value = u2(len(rows)) + b"".join(rows)
        attrs.append(attr(name, value))
    return (u2(max(stack, 12)) + u2(locals_) + u4(len(code)) + code
            + u2(0) + u2(len(attrs)) + b"".join(attrs)), bindings


def invoke(pool, owner, binding):
    return b"\xb8" + u2(pool.method(owner, *binding))


def exact(pool, content, owner, bridge):
    bounds = ("fisherSupport", "(III)J")
    tail = ("fisherTail", "([DDD)I")
    math_utils = "org/broadinstitute/hellbender/utils/MathUtils"
    name_type = pool.add(12, u2(pool.utf("LOG10_E")) + u2(pool.utf("D")))
    log10_e = pool.add(9, u2(pool.clazz(math_utils)) + u2(name_type))

    def edit(code):
        if (len(code) != 264 or code[120:138] != bytes.fromhex(
                "03 15 04 1d 64 b8 00 44 36 05 15 04 1c b8 00 47 36 06")
                or code[209:216] != bytes.fromhex("31 14 00 0d 6b 39 0a")
                or code[248:255] != bytes.fromhex("3a 0c 19 0c b8 00 98")):
            raise ValueError("Unexpected pinned FisherExactTest.twoSidedPValue")
        code[120:138] = (bytes.fromhex("1c 1d 15 04") + invoke(pool, bridge, bounds)
                         + bytes.fromhex("5c 10 20 7d 88 36 05 88 36 06 00"))
        code[210:214] = bytes(4)  # Pass the observed probability before multiplying by REL_ERR.
        # Compact the selected values into the invocation's existing logds array. The range
        # overload uses the identical GATK summation and JDK pow on just the selected prefix.
        args = bytes.fromhex("10 0a 87 19 09 03 19 09 18 0a b2") + u2(log10_e)
        code[216:250] = (args + invoke(pool, bridge, tail)).ljust(34, b"\x00")
        code[250:254] = invoke(pool, math_utils, ("log10SumLog10", "([DII)D")) + bytes(1)
        # The release store loads the sum again. Replace it with the final power and
        # retain Math.min(pValue, 1.0) and dreturn at their original locations.
        code[254:259] = invoke(pool, "java/lang/Math", ("pow", "(DD)D")) + bytes(2)
        return [bounds, tail]

    return adapt(pool, content, edit, (10, 12, 13))


def assemble(pool, code, locals_, stack, lines, variables, targets, verifier_locals):
    line_table = attr(pool.utf("LineNumberTable"), u2(len(lines)) +
                      b"".join(u2(pc) + u2(line) for pc, line in lines))
    scopes = attr(pool.utf("LocalVariableTable"), u2(len(variables)) + b"".join(
        u2(pc) + u2(len(code) - pc) + u2(pool.utf(name)) + u2(pool.utf(sig)) + u2(slot)
        for pc, name, sig, slot in variables))
    frames = bytearray(u2(len(targets)))
    previous = -1
    for pc in sorted(targets):
        frames += (b"\xff" + u2(pc - previous - 1) + u2(len(verifier_locals)) +
                   b"".join(verifier_locals) + u2(0))
        previous = pc
    maps = attr(pool.utf("StackMapTable"), frames)
    return u2(stack) + u2(locals_) + u4(len(code)) + code + u2(0) + u2(3) + line_table + scopes + maps


def normalize(pool, content, owner, bridge):
    from allele_data_abi import Instructions
    r = Reader(content)
    r.take(4)
    original = r.take(r.u4())
    if (len(original) != 122 or original[35:39] != bytes.fromhex("b8 00 92 3c")
            or original[57:61] != bytes.fromhex("05 bd 00 96")):
        raise ValueError("Unexpected pinned FisherStrand.normalizeContingencyTable")
    factor = ("fisherScale", "(IIII)D")
    row = ("fisherScaledRow", "(IID)J")
    p = Instructions()
    p.mark("counts", 101)
    # Retain each count for a possible checked-addition exception. The four original
    # array loads execute in exactly the same order as the release.
    for slot, start in enumerate((5, 13, 21, 29), 1):
        p.emit(original[start:start+5] + bytes([0x36, slot]))
    p.emit(bytes.fromhex("1b 1c 1d 15 04") + invoke(pool, bridge, factor) + bytes.fromhex("39 05"))
    p.mark("route", 102)
    p.emit(bytes.fromhex("18 05 0e 97"))
    p.switch(-1, ["overflow", "same", "new"], "overflow")
    p.mark("overflow", 101)
    p.emit(bytes.fromhex("07 bc 0a"))
    for idx in range(4):
        p.emit(bytes([0x59, 0x03 + idx, 0x15, idx + 1, 0x4f]))
    p.emit(original[35:38] + b"\x57")  # addExact throws under the original caller frame.
    p.mark("same", 103)
    p.emit(b"\x2a\xb0")
    p.mark("new", 108)
    p.emit(original[57:61])
    for dimension in (0x03, 0x04):
        p.emit(bytes([0x59, dimension, 0x05, 0xbc, 0x0a, 0x59, 0x03]))
        for column in (0x03, 0x04):
            p.emit(bytes([0x2a, dimension, 0x32, column, 0x2e]))
        p.emit(bytes.fromhex("18 05") + invoke(pool, bridge, row))
        p.emit(bytes.fromhex("5c 10 20 7d 88 36 07 88 36 08 15 07 4f 59 04 15 08 4f 53"))
    p.emit(b"\xb0")
    types = [b"\x07" + u2(pool.clazz("[[I")), *([b"\x01"] * 4), b"\x03"]
    code = assemble(pool, p.finish(), 9, 14, p.lines,
                    [(0, "table", "[[I", 0), (p.labels["new"], "normFactor", "D", 5)],
                    [p.labels[k] for k in ("overflow", "same", "new")], types)
    return code, [factor, row]


def add_exact(pool, content, owner, bridge):
    r = Reader(content)
    r.take(4)
    original = r.take(r.u4())
    if len(original) != 28 or original[:4] != bytes.fromhex("2a 03 2e 3c"):
        raise ValueError("Unexpected pinned FisherStrand.addExact")
    calculate = ("fisherAddExact", "(I[I)J")
    # The first cell read stays in its JVM frame for null and empty arrays.
    code = (original[:4] + bytes.fromhex("1b 2a") + invoke(pool, bridge, calculate)
            + bytes.fromhex("41 20 10 20 7b 88 3c 1b 9a 00 06 20 88 ac"))
    overflow = len(code)
    code += bytes.fromhex("1b 20 88") + original[16:19] + b"\xac"
    types = [b"\x07" + u2(pool.clazz("[I")), b"\x01", b"\x04"]
    return (assemble(pool, code, 4, 4, [(0, 116), (4, 117), (overflow-3, 120), (overflow, 118)],
                     [(0, "ints", "[I", 0)], [overflow], types), [calculate])
