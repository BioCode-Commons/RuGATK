"""Bind arithmetic in the pinned Dirichlet lambdas, keeping the original external calls."""
from functools import partial

from native_overlay import Reader, attr, u2, u4


def arithmetic(operation, offset, pool, content, owner, bridge):
    reader = Reader(content)
    stack, locals_ = reader.u2(), reader.u2()
    original = reader.take(reader.u4())
    # dsub; getstatic MathUtils.LOG10_E; dmul in effectiveLog10MultinomialWeights.
    if operation == "dirichletLog10Weight":
        expression = bytes.fromhex("67 b2 00 b9 6b")
        arguments = expression[1:4]
        descriptor = "(DDD)D"
        stack = max(stack, 6)
    else:
        expression = b"\x6f" if operation == "dirichletMean" else b"\x67"
        arguments = b""
        descriptor = "(DD)D"
    if original[offset:offset + len(expression)] != expression or reader.u2() != 0:
        raise ValueError(f"Unexpected {owner} arithmetic for {operation}")
    binding = (operation, descriptor)
    call = arguments + b"\xb8" + u2(pool.method(bridge, *binding))
    body = original[:offset] + call + original[offset + len(expression):]

    # Pinned javac emits one source line and method-wide parameter scopes for each lambda.
    attributes = []
    for _ in range(reader.u2()):
        kind = reader.u2()
        data = reader.take(reader.u4())
        if pool.utf8[kind] == b"LocalVariableTable":
            table = Reader(data)
            rows = []
            for _ in range(table.u2()):
                if (table.u2(), table.u2()) != (0, len(original)):
                    raise ValueError(f"Unexpected local variable scope in {owner}")
                rows.append(u2(0) + u2(len(body)) + table.take(6))
            data = u2(len(rows)) + b"".join(rows)
        elif pool.utf8[kind] != b"LineNumberTable" or data[:4] != bytes.fromhex("0001 0000"):
            raise ValueError(f"Unexpected lambda metadata in {owner}")
        attributes.append(attr(kind, data))
    return (u2(stack) + u2(locals_) + u4(len(body)) + body + u2(0)
            + u2(len(attributes)) + b"".join(attributes)), [binding]


def targets():
    return {
        ("lambda$log10MeanWeights$6", "(DD)D"): partial(arithmetic, "dirichletMean", 2),
        ("lambda$meanWeights$5", "(DD)D"): partial(arithmetic, "dirichletMean", 2),
        ("lambda$effectiveLogMultinomialWeights$4", "(DD)D"): partial(arithmetic, "dirichletLogWeight", 5),
        ("lambda$effectiveLog10MultinomialWeights$3", "(DD)D"): partial(arithmetic, "dirichletLog10Weight", 5),
        ("lambda$effectiveMultinomialWeights$2", "(DD)D"): partial(arithmetic, "dirichletLogWeight", 5),
    }
