"""Keep the user-provided exception factory and Java null call sites in TableUtils."""
from native_overlay import u2
from allele_data_abi import original_code
from coverage_abi import body

COLUMN = "Lorg/broadinstitute/hellbender/utils/tsv/TableColumnCollection;"
SIGNATURE = "(" + COLUMN * 2 + "Ljava/util/function/Function;)V"


def check_mandatory(pool, original, owner, native):
    src, variables = original_code(original, pool)
    if len(src) != 59 or src[:3].hex() != "2a2bb6" or src[49] != 0xb9 or src[57:59].hex() != "bfb1":
        raise ValueError("Unexpected GATK 4.7.0.0 TableUtils.checkMandatoryColumns")
    method = ("tableMandatoryColumnMessage", "(" + COLUMN * 2 + ")Ljava/lang/String;")
    # Retain the original Java dereferences for their precise source line and null messages.
    # The 29 return has a String in local slot 3. The 30 null branch has only the three parameters.
    code = bytes.fromhex("2ac6001d2bc600192a2b") + b"\xb8" + u2(pool.method(native, *method))
    code += bytes.fromhex("4e2dc6000e2c2d") + src[49:59] + src[:8] + bytes.fromhex("57b1")
    maps = [b"\xfc" + u2(29) + b"\x07" + u2(pool.clazz("java/lang/String")), b"\xfa" + u2(0)]
    parameters = [(name,[row for row in rows if int.from_bytes(row[-2:],"big") < 3]) for name,rows in variables]
    return body(pool, code, [(0,245),(18,247),(29,249),(30,245)], maps, parameters, 3, 4), [method]
