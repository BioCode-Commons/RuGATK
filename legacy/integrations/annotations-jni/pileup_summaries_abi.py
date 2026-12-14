"""Route the pinned GATK locus decisions through Rust in the existing source frames."""
from native_overlay import Reader, attr, u2, u4


def frequency(pool, content, owner, bridge):
    body = bytearray(content)
    start = 8 + 76
    expected = bytes.fromhex("2a b4 0073 28 98 9c 0010 28 2a b4 0075 98 9c 0007 04 a7 0004")
    if body[start:start+len(expected)] != expected:
        raise ValueError(f"Unexpected alleleFrequencyInRange bytecode in {owner}")
    binding = ("pileupFrequencyInRange", "(DDD)Z")
    # Leave the original true/false targets and all source/stack-map offsets in place.
    # The two threshold fields are primitive fields of this final invocation receiver.
    prefix = bytes.fromhex("2a b4 0073 28 2a b4 0075 b8") + u2(pool.method(bridge, *binding))
    branch_pc = 76 + len(prefix)
    prefix += b"\x99" + u2(98 - branch_pc)
    body[start:start+len(prefix)] = prefix
    body[start+len(prefix):8+94] = bytes(94 - 76 - len(prefix))
    body[:2] = u2(max(6, int.from_bytes(body[:2], "big")))
    return bytes(body), [binding]


def success(pool, content, owner, bridge):
    body = bytearray(content)
    if body[8:22] != bytes.fromhex("2a b4 0077 99 0015 2a b4 0079 9a 000e"):
        raise ValueError(f"Unexpected onTraversalSuccess bytecode in {owner}")
    binding = ("pileupTraversalSuccess", "(ZZ)Z")
    body[8:22] = (bytes.fromhex("2a b4 0077 2a b4 0079 b8") + u2(pool.method(bridge, *binding))
                  + bytes.fromhex("9a 000e"))
    return bytes(body), [binding]


def targets():
    return {("requiresReads", "()Z"): ("pileupRequiresReads", 154),
            ("requiresReference", "()Z"): ("pileupRequiresReference", 159),
            ("requiresIntervals", "()Z"): ("pileupRequiresIntervals", 164),
            ("requiresFeatures", "()Z"): ("pileupRequiresFeatures", 169),
            ("getDefaultReadFilters", "()Ljava/util/List;"): ("pileupDefaultReadFilters", 174),
            ("alleleFrequencyInRange", "(Lhtsjdk/variant/variantcontext/VariantContext;)Z"): frequency,
            ("onTraversalSuccess", "()Ljava/lang/Object;"): success}


def sample_names(pool, content, owner, bridge):
    reader = Reader(content)
    reader.take(4)
    original = reader.take(reader.u4())
    if len(original) != 66 or original[:20] != bytes.fromhex(
        "bb 03e1 59 b7 03e2 4c 2a b6 03e5 4d 2c b9 011f 0100 4e"
    ):
        raise ValueError(f"Unexpected pinned getSamplesFromHeader in {owner}")
    binding = ("samplesFromReadGroups", "(Ljava/util/Set;Ljava/util/Iterator;)Ljava/util/Set;")
    body = original[:20] + bytes.fromhex("2b 2d b8") + u2(pool.method(bridge, *binding)) + bytes([0xb0])
    lines = [(0, 1125), (8, 1126), (13, 1128), (len(body) - 1, 1135)]
    entries = u2(len(lines)) + b"".join(u2(pc) + u2(line) for pc, line in lines)
    locals_ = [(0, "header", "Lhtsjdk/samtools/SAMFileHeader;", 0),
               (8, "samples", "Ljava/util/Set;", 1), (13, "readGroups", "Ljava/util/List;", 2)]
    scopes = u2(len(locals_)) + b"".join(u2(start) + u2(len(body) - start) + u2(pool.utf(name))
                                         + u2(pool.utf(sig)) + u2(slot) for start, name, sig, slot in locals_)
    attributes = attr(pool.utf("LineNumberTable"), entries) + attr(pool.utf("LocalVariableTable"), scopes)
    return u2(2) + u2(4) + u4(len(body)) + body + u2(0) + u2(2) + attributes, [binding]
