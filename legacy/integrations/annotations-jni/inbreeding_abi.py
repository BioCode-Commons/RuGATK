"""Keep the release's genotype selection, callback order and original JVM call sites."""
from native_overlay import Reader, attr, u2, u4

GENOTYPES = "Lhtsjdk/variant/variantcontext/GenotypesContext;"
VARIANT = "Lhtsjdk/variant/variantcontext/VariantContext;"
ALLELE = "Lhtsjdk/variant/variantcontext/Allele;"
CALCULATOR = "Lorg/broadinstitute/hellbender/tools/walkers/annotator/HeterozygosityCalculator;"


def adapt(pool, content, edit, omitted, frames=None):
    reader = Reader(content)
    stack, locals_ = reader.u2(), reader.u2()
    original_size = reader.u4()
    body = bytearray(reader.take(original_size))
    bindings = edit(body)
    if len(body) != original_size or reader.u2() != 0:
        raise ValueError("Unexpected exception table or bytecode size in calculateIC")
    metadata = []
    for _ in range(reader.u2()):
        kind = reader.u2()
        value = reader.take(reader.u4())
        if pool.utf8[kind] == b"LocalVariableTable":
            scopes = Reader(value)
            rows = [scopes.take(10) for _ in range(scopes.u2())]
            rows = [row for row in rows if int.from_bytes(row[8:], "big") not in omitted]
            value = u2(len(rows)) + b"".join(rows)
        if frames is not None and pool.utf8[kind] == b"StackMapTable":
            value = frames
        metadata.append(attr(kind, value))
    return (u2(max(7, stack)) + u2(locals_) + u4(original_size) + body
            + u2(0) + u2(len(metadata)) + b"".join(metadata)), bindings


def call(pool, owner, binding):
    return b"\xb8" + u2(pool.method(owner, *binding))


def cohort(pool, content, owner, bridge):
    binding = ("inbreedingCoefficient", "(DDDI)D")

    def edit(code):
        if len(code) != 129 or code[110:115] != bytes.fromhex("0e 6f 67 39 10"):
            raise ValueError("Unexpected pinned InbreedingCoeff.calculateIC")
        args = bytes.fromhex("29 18 05 18 07 15 09")
        code[63:113] = (args + call(pool, bridge, binding)).ljust(50, b"\x00")
        return [binding]

    return adapt(pool, content, edit, {10, 12, 14})


def allele_specific(pool, content, owner, bridge):
    bi = ("inbreedingBiallelic", "(DDDI)D")
    multi = ("inbreedingMultiallelic", "(DIDI)D")

    def edit(code):
        if (len(code) != 116 or code[17:20] != bytes.fromhex("99 00 3d")
                or code[65:69] != code[103:107] or code[75:78] != bytes.fromhex("a7 00 26")):
            raise ValueError("Unexpected pinned AS_InbreedingCoeff.calculateIC")
        # Leave both getSampleCount calls in their original frames and source lines.
        code[37:65] = bytes.fromhex("18 0b 18 0d 18 07").ljust(28, b"\x00")
        code[69:78] = call(pool, bridge, bi).ljust(8, b"\x00") + b"\xaf"
        # The multiallelic path already has the alternate allele count on the stack.
        code[83:103] = bytes.fromhex("15 04 18 07").ljust(20, b"\x00")
        code[107:116] = call(pool, bridge, multi).ljust(8, b"\x00") + b"\xaf"
        return [bi, multi]

    # Returning directly from both arms leaves a single branch into the multiallelic arm.
    classes = [owner, VARIANT[1:-1], ALLELE[1:-1], CALCULATOR[1:-1]]
    slots = b"".join(b"\x07" + u2(pool.clazz(name)) for name in classes) + bytes([1, 0, 0, 3])
    frames = u2(1) + b"\xff" + u2(78) + u2(8) + slots + u2(0)
    return adapt(pool, content, edit, {5, 9, 15}, frames)
