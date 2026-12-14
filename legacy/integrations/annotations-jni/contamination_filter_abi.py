"""Keep the release array loads in the GATK frame before calling the Rust likelihood loop."""
from native_overlay import Reader, attr, u2, u4


def likelihoods(pool, content, owner, bridge):
    reader = Reader(content)
    reader.take(4)
    original = reader.take(reader.u4())
    if len(original) != 110 or original[19:23] != bytes.fromhex("2d 15 0a 2e") or reader.u2():
        raise ValueError(f"Unexpected contamination likelihood loop in {owner}")
    binding = ("contaminationLikelihoods", "(DIID[D[D[D[D[DI)V")
    # The allele frequency and alternate depth are fetched in their original order.
    # All output arrays are the allocations made by this sample's enclosing method.
    body = original[6:10] + bytes([0x1c]) + original[19:23] + bytes.fromhex("18 04 2a 19 06 19 07 19 08 19 09 15 0a b8") + u2(pool.method(bridge, *binding)) + b"\xb1"
    lines = attr(pool.utf("LineNumberTable"), u2(2) + u2(0) + u2(65) + u2(len(body)-1) + u2(70))
    return u2(12) + u2(11) + u4(len(body)) + body + u2(0) + u2(1) + lines, [binding]
