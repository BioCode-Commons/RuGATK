"""Transport pileup bases to Rust without allocating a second array at each locus."""
from native_overlay import Reader, attr, u2, u4

ROOT = "org/broadinstitute/hellbender/"
READ_PILEUP = ROOT + "utils/pileup/ReadPileup"
PILEUP_SUMMARY = ROOT + "tools/walkers/contamination/PileupSummary"


def static_field(pool, owner, name, signature):
    field_type = pool.add(12, u2(pool.utf(name)) + u2(pool.utf(signature)))
    return b"\xb2" + u2(pool.add(9, u2(pool.clazz(owner)) + u2(field_type)))


def get_base_counts(pool, content, owner, bridge):
    reader = Reader(content)
    reader.take(4)
    original = reader.take(reader.u4())
    if len(original) != 63 or original[39:42] != bytes.fromhex("b8 01a9") or reader.u2() != 0:
        raise ValueError(f"Unexpected pinned getBaseCounts in {owner}")
    binding = ("countPileupBases", "([IJI)V")
    # counts, packed bases, number of used bytes, then the typed native invocation.
    emit = bytes.fromhex("2b 16 05 15 04 b8") + u2(pool.method(bridge, *binding))
    body = bytearray(original[:9])  # new int[4], this.iterator(), astore_2
    body.extend(bytes.fromhex("03 36 04 09 37 05"))
    labels, jumps = {}, []
    lines = [(0, 282), (4, 284)]

    def jump(opcode, target):
        jumps.append((len(body), target))
        body.extend(bytes((opcode, 0, 0)))

    labels["loop"] = len(body)
    body.extend(original[9:15])                 # iterator.hasNext()
    jump(0x99, "end")
    body.extend(original[18:28])                # (PileupElement) iterator.next()
    first_element = len(body)
    lines.append((first_element, 286))
    body.extend(original[28:32])                # pile.isDeletion()
    jump(0x9a, "loop")
    lines.append((len(body), 287))
    body.extend(original[35:39])                # pile.getBase()
    # BaseUtils was initialized at the first non-deletion base, after the virtual getter.
    body.extend(static_field(pool, ROOT + "utils/BaseUtils", "BASES", "[B") + b"\x57")
    # packed = (packed << 8) | (base & 0xff). Each update is a primitive-local move.
    body.extend(bytes.fromhex("11 00ff 7e 85 16 05 10 08 79 81 37 05 84 04 01 15 04 10 08"))
    jump(0xa0, "loop")
    lines.append((len(body), 289))
    body.extend(emit)
    body.extend(bytes.fromhex("03 36 04"))
    jump(0xa7, "loop")
    labels["end"] = len(body)
    lines.append((len(body), 294))
    body.extend(bytes.fromhex("15 04"))
    jump(0x99, "return")
    body.extend(emit)
    labels["return"] = len(body)
    body.extend(original[61:63])
    for at, target in jumps:
        body[at+1:at+3] = (labels[target]-at).to_bytes(2, "big", signed=True)

    def obj(name):
        return b"\x07" + u2(pool.clazz(name))

    locals_ = obj(owner) + obj("[I") + obj("java/util/Iterator") + bytes.fromhex("00 01 04")
    frames = bytearray(u2(len(labels)))
    prev = -1
    for position in sorted(labels.values()):
        frames.extend(b"\xff" + u2(position-prev-1) + u2(6) + locals_ + u2(0))
        prev = position
    table = u2(len(lines)) + b"".join(u2(at)+u2(line) for at,line in lines)
    variables = [(0, len(body), "this", "L"+owner+";", 0),
                 (4, len(body), "counts", "[I", 1),
                 (first_element, labels["end"], "pile", "L"+ROOT+"utils/pileup/PileupElement;", 3)]
    scopes = u2(len(variables)) + b"".join(u2(start)+u2(end-start)+u2(pool.utf(name))
                                            +u2(pool.utf(sig))+u2(slot)
                                            for start,end,name,sig,slot in variables)
    attrs = [attr(pool.utf("StackMapTable"), frames), attr(pool.utf("LineNumberTable"), table),
             attr(pool.utf("LocalVariableTable"), scopes)]
    return u2(5) + u2(7) + u4(len(body)) + body + u2(0) + u2(len(attrs)) + b"".join(attrs), [binding]


def summary_constructor(pool, content, owner, bridge):
    reader = Reader(content)
    stack, locals_ = reader.u2(), reader.u2()
    original = reader.take(reader.u4())
    if (len(original) != 115 or original[89:96] != bytes.fromhex("b8 0068 88 b5 0033")
            or original[111:] != bytes.fromhex("b5 0031 b1") or reader.u2() != 0):
        raise ValueError(f"Unexpected pinned variant constructor in {owner}")
    # Retain both original, bounds-checked allele lookups and the two final field writes.
    # MathUtils.sum initialized MathUtils before adding the input counts.
    body = bytearray(original[:86])
    body += static_field(pool, ROOT+"utils/MathUtils", "LOG10_E", "D") + b"\x58"
    binding = ("pileupTotalAndOther", "([III)J")
    body += bytes.fromhex("19 05 2a b4 002d 2a b4 002f b8") + u2(pool.method(bridge, *binding))
    body += bytes.fromhex("37 06 2a 16 06 10 20 7b 88") + original[93:96]
    other_line = len(body)
    body += bytes.fromhex("2a 16 06 88") + original[111:]
    attributes = []
    for _ in range(reader.u2()):
        kind = reader.u2()
        data = reader.take(reader.u4())
        sub = Reader(data)
        if pool.utf8[kind] == b"LineNumberTable":
            rows = [(sub.u2(), sub.u2()) for _ in range(sub.u2())]
            relocated = {96: other_line, 114: len(body)-1}
            data = u2(len(rows)) + b"".join(u2(relocated.get(pc, pc))+u2(line) for pc,line in rows)
        elif pool.utf8[kind] == b"LocalVariableTable":
            rows = []
            for _ in range(sub.u2()):
                start, size = sub.u2(), sub.u2()
                if start + size != len(original):
                    raise ValueError(f"Unexpected constructor variable scope in {owner}")
                rows.append(u2(start) + u2(len(body)-start) + sub.take(6))
            data = u2(len(rows)) + b"".join(rows)
        else:
            raise ValueError(f"Unexpected constructor metadata in {owner}")
        attributes.append(attr(kind, data))
    return (u2(max(stack, 4)) + u2(max(locals_, 8)) + u4(len(body)) + body + u2(0)
            + u2(len(attributes)) + b"".join(attributes)), [binding]


def targets():
    constructor = "(Lhtsjdk/variant/variantcontext/VariantContext;L" + READ_PILEUP + ";)V"
    return {READ_PILEUP: {("getBaseCounts", "()[I"): get_base_counts},
            PILEUP_SUMMARY: {("<init>", constructor): summary_constructor}}
