"""Call the original HTSJDK accessors and shared JDK Random in their GATK frames."""
from native_overlay import Reader, attr, u2, u4
from base_quality_abi import frame, object_type, static
from allele_data_abi import original_code
from coverage_abi import body


def guard(value):
    # The branch target corresponds to true. The source predicate is defined
    # in Rust, and its complete domain consists of these two boolean values.
    return {"0 1": 0x9a, "1 0": 0x99}[value]


def annotate(guards):
    def install(pool, original, owner, native):
        r = Reader(original)
        header = r.take(4)
        src = bytearray(r.take(r.u4()))
        if len(src) != 175 or src[79] != 0x6b or src[130:132].hex() != "876f":
            raise ValueError("Unexpected QualByDepth.annotate")
        phred = ("qdPhred", "(D)D")
        normalize = ("qdNormalize", "(DI)D")
        src[9] = src[18] = guards[0]
        src[41], src[69] = guards[1], guards[2]
        src[72:80] = src[75:79] + static(pool, native, phred) + b"\0"
        # Preserve the raw QD in the original local slot at the call to
        # fixTooHighQD, as well as the try/catch and every external call PC.
        src[126:136] = src[126:130] + static(pool, native, normalize) + bytes.fromhex("5c3908")
        return header + u4(len(src)) + src + original[r.pos:], [phred, normalize]
    return install


def fix(pool, original, owner, native):
    src, variables = original_code(original, pool)
    if len(src) != 25 or src[13] != 0xb8 or src[16] != 0xb6:
        raise ValueError("Unexpected QualByDepth.fixTooHighQD")
    needs = ("qdNeedsGaussian", "(D)Z")
    jitter = ("qdJitter", "(D)D")
    # Call nextGaussian in this frame, on the exact original Utils singleton,
    # only when Rust requests randomness. This preserves its next cached draw.
    code = src[:1] + static(pool, native, needs) + bytes.fromhex("9a0005") + src[8:10]
    code += src[13:19] + static(pool, native, jitter) + b"\xaf"
    return body(pool, code, [(0,104), (7,105), (9,107)], [bytes([9])], variables, 2, 2), [needs,jitter]


def depth(guards):
    def install(pool, original, owner, native):
        r = Reader(original)
        original_stack, locals_ = r.u2(), r.u2()
        src = r.take(r.u4())
        if len(src) != 153 or src[79:90].hex() != "15071906032e6404a40008" or r.u2() != 0:
            raise ValueError("Unexpected QualByDepth.getDepth")
        update = ("qdAlleleDepth", "(IIII)J")
        fallback = ("qdFallbackDepth", "(II)I")
        finish = ("qdDepth", "(II)I")
        # AD[0] is touched only after a nonzero narrowed sum. Return the two
        # Java int accumulators in one long without allocating a pair.
        combine = (bytes.fromhex("1c1d15071906032e") + static(pool,native,update) +
                   bytes.fromhex("5c883d10207d883e0000"))
        code = bytearray(src[:79] + combine + src[100:121] + static(pool,native,fallback) +
                         src[122:140] + static(pool,native,fallback) + src[141:145] +
                         b"\x1c\x1d" + static(pool,native,finish) + b"\0\0\xac")
        def offset(pc):
            return pc + 2 * (pc >= 122) + 2 * (pc >= 141)
        if len(code) != offset(len(src)):
            raise ValueError("Unexpected QD depth instruction lengths")
        for old in (17,37,45,48,56,76,100,104,123,131,142):
            target = old + int.from_bytes(src[old+1:old+3], "big", signed=True)
            pos = offset(old)
            code[pos+1:pos+3] = (offset(target)-pos).to_bytes(2, "big", signed=True)
        code[37] = code[45] = guards[3]
        code[56], code[offset(131)] = guards[4], guards[5]
        i = b"\x01"
        prefix = "org/broadinstitute/hellbender/"
        initial = [object_type(pool,"htsjdk/variant/variantcontext/GenotypesContext"),
                   object_type(pool,prefix+"utils/genotyper/AlleleLikelihoods"), i, i]
        loop = initial + [object_type(pool,"java/util/Iterator")]
        genotype = loop + [object_type(pool,"htsjdk/variant/variantcontext/Genotype")]
        states = [(10,loop), (51,genotype), (103,genotype), (126,genotype), (142,loop), (145,initial)]
        frames = [frame(offset(pc),offset(states[k-1][0]) if k else -1, slots)
                  for k,(pc,slots) in enumerate(states)]
        attrs = []
        for _ in range(r.u2()):
            name = r.u2()
            data = r.take(r.u4())
            if pool.utf8[name] == b"StackMapTable":
                data = u2(len(frames)) + b"".join(frames)
            elif pool.utf8[name] == b"LineNumberTable":
                t = Reader(data)
                rows = []
                for _ in range(t.u2()):
                    pc, line = t.u2(), t.u2()
                    # Two Rust additions share the call on upstream line 126.
                    if pc not in (90,95,149):
                        rows.append(u2(offset(pc)) + u2(line))
                data = u2(len(rows))+b"".join(rows)
            elif pool.utf8[name] in (b"LocalVariableTable", b"LocalVariableTypeTable"):
                t = Reader(data)
                rows = []
                for _ in range(t.u2()):
                    start, length = t.u2(), t.u2()
                    rows.append(u2(offset(start))+u2(offset(start+length)-offset(start))+t.take(6))
                data = u2(len(rows))+b"".join(rows)
            attrs.append(attr(name,data))
        data = u2(max(original_stack,5))+u2(locals_)+u4(len(code))+code+u2(0)+u2(len(attrs))+b"".join(attrs)
        return data, [update,fallback,finish]
    return install
