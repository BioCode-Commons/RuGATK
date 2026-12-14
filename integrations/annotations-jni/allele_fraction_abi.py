"""Route the two freshly converted AD arrays to the same Rust calculation."""
from native_overlay import Reader, attr, u2, u4

GATK = "org/broadinstitute/hellbender/"
HTS = "htsjdk/variant/variantcontext/"
PARAMETERS = [GATK + "engine/ReferenceContext", HTS + "VariantContext", HTS + "Genotype",
              HTS + "GenotypeBuilder", GATK + "utils/genotyper/AlleleLikelihoods"]
DESCRIPTOR = "(" + "".join("L" + name + ";" for name in PARAMETERS) + ")V"
NORMALIZE = b"\xb8\x00\x74"
SITES = (86, 176)


def annotate(pool, content, owner, bridge):
    reader = Reader(content)
    stack, locals_ = reader.u2(), reader.u2()
    original = reader.take(reader.u4())
    if (len(original) != 210 or any(original[p:p+3] != NORMALIZE for p in SITES)
            or reader.u2() != 0):
        raise ValueError("Unexpected pinned AlleleFraction.annotate")
    method = ("alleleFraction", "([D)Z")
    name_type = pool.add(12, u2(pool.utf("LOG10_E")) + u2(pool.utf("D")))
    field = pool.add(9, u2(pool.clazz(GATK + "utils/MathUtils")) + u2(name_type))
    # Trigger the original MathUtils class initialization before the native call.
    # A negative sum follows the original validation with its unmodified input.
    prefix = b"\xb2" + u2(field) + b"\x58\x59\xb8" + u2(pool.method(bridge, *method)) + b"\x9a\x00\x06"

    def relocated(pc):
        return pc + sum(len(prefix) for site in SITES if site < pc)

    body = bytearray(original[:86] + prefix + original[86:176] + prefix + original[176:])
    for branch, target in [(57, 122), (119, 209), (124, 209)]:
        start = relocated(branch)
        body[start+1:start+3] = (relocated(target) - start).to_bytes(2, "big", signed=True)

    base = [owner, *PARAMETERS, HTS + "GenotypesContext"]
    frames = [(52, base, []), (53, base, []), (89, base + ["[I"], ["[D"]),
              (122, base, []),
              (179, base + [GATK + "tools/walkers/annotator/DepthPerAlleleBySample", "[I"], ["[D"]),
              (209, base, [])]
    def types(names):
        return u2(len(names)) + b"".join(b"\x07" + u2(pool.clazz(name)) for name in names)
    maps = bytearray(u2(len(frames)))
    previous = -1
    for pc, local_types, operands in frames:
        current = relocated(pc)
        maps.extend(b"\xff" + u2(current - previous - 1) + types(local_types) + types(operands))
        previous = current

    metadata = []
    for _ in range(reader.u2()):
        kind = reader.u2()
        data = reader.take(reader.u4())
        sub = Reader(data)
        if pool.utf8[kind] == b"LineNumberTable":
            rows = [u2(relocated(sub.u2())) + sub.take(2) for _ in range(sub.u2())]
            data = u2(len(rows)) + b"".join(rows)
        elif pool.utf8[kind] in (b"LocalVariableTable", b"LocalVariableTypeTable"):
            rows = []
            for _ in range(sub.u2()):
                start, length = sub.u2(), sub.u2()
                rows.append(u2(relocated(start)) + u2(relocated(start+length)-relocated(start)) + sub.take(6))
            data = u2(len(rows)) + b"".join(rows)
        elif pool.utf8[kind] == b"StackMapTable":
            data = maps
        metadata.append(attr(kind, data))
    return (u2(stack) + u2(locals_) + u4(len(body)) + body + u2(0)
            + u2(len(metadata)) + b"".join(metadata)), [method]
