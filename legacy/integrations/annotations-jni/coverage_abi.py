"""Preserve the release's virtual evidence calls, formatting and JVM stack sites."""
from native_overlay import attr, u2, u4
from allele_data_abi import original_code


def body(pool, src, lines, maps, variables, stack, locals_, starts=None):
    starts = starts or {}
    nested = [attr(pool.utf("LineNumberTable"), u2(len(lines)) +
                   b"".join(u2(pc) + u2(line) for pc, line in lines))]
    if maps:
        nested.append(attr(pool.utf("StackMapTable"), u2(len(maps)) + b"".join(maps)))
    for name, entries in variables:
        data = []
        for row in entries:
            start = starts.get(int.from_bytes(row[-2:], "big"), 0)
            data.append(u2(start) + u2(len(src)-start) + row[4:])
        nested.append(attr(name, u2(len(data)) + b"".join(data)))
    return (u2(stack) + u2(locals_) + u4(len(src)) + src +
                u2(0) + u2(len(nested)) + b"".join(nested))


def annotate(pool, original, owner, native):
    src, variables = original_code(original, pool)
    if len(src)!=60 or src[5:9]!=bytes.fromhex("2dc6000a") or src[13:16]!=bytes.fromhex("9a0007"):
        raise ValueError("Unexpected pinned Coverage.annotate")
    cond = ("coverageHasDepth", "(I)Z")
    make = ("coverageResult", "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/util/Map;")
    # Utils.nonNull must execute even for null likelihoods. Both invokevirtual
    # sites stay at the original source lines for user-defined overrides.
    code = (src[:7] + u2(13) + src[9:13] + b"\xb8"+u2(pool.method(native,*cond)) +
            src[13:56] + b"\xb8"+u2(pool.method(native,*make)) + b"\xb0")
    return body(pool,code,[(0,44),(5,45),(19,46),(23,49),(29,50)],
                [bytes([19]),bytes([3])],variables,7,5,{4:29}), [cond,make]


def keys(pool, original, owner, native):
    src,variables=original_code(original,pool)
    if len(src)!=6 or src[0]!=0x12 or src[2]!=0xb8:
        raise ValueError("Unexpected pinned Coverage.getKeyNames")
    method=("coverageKeys","(Ljava/lang/Object;)Ljava/util/List;")
    code=src[:2]+b"\xb8"+u2(pool.method(native,*method))+b"\xb0"
    return body(pool,code,[(0,54)],[],variables,1,1),[method]


def count(pool, original, owner, native):
    src,variables=original_code(original,pool)
    if len(src)!=25 or src[:2]!=bytes.fromhex("2ab4") or src[4]!=0xb9:
        raise ValueError("Unexpected pinned AlleleLikelihoods.evidenceCount")
    method=("evidenceCount","(Ljava/util/List;)J")
    # Every Java int, including a wrapped MIN_VALUE sum, sign-extends to
    # itself. A wider sentinel delegates to the original Stream call sites.
    code=src[:4]+b"\xb8"+u2(pool.method(native,*method))+bytes.fromhex("401f1f8885949a00061f88ac")
    fallback=len(code)
    frame=b"\xff"+u2(fallback)+u2(2)+b"\x07"+u2(pool.clazz(owner))+b"\x04"+u2(0)
    return body(pool,code+src,[(0,1149)],[frame],variables,4,3),[method]
