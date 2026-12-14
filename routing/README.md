# Routing files

`routing/<Tool>.toml` records which invocations of one native command have been verified against stock GATK, and by which report. `<Tool>` is the GATK command name, the simple name of the upstream class. There is one file per command.

The port package writes the file with `status = "candidate"`. The lead sets `verified` after gate G3, when the lead merges the package.

## Use by the launcher

Target behaviour, implemented by S0a (see [CONTRACT.md](../docs/CONTRACT.md#routes-and-provenance)):

- `RUGATK_BACKEND=auto` runs a command natively only if its routing file has `status = "verified"` and the invocation is inside the file's envelope. Anything else runs stock. `auto` stays off until the user enables it.
- `RUGATK_BACKEND=rust` (strict) ignores routing files. It runs any registered command natively and fails on anything unsupported, with no fallback.
- With the variable unset, or set to `stock` or `upstream`, routing files are not read.

Today no launcher reads routing files: `gatk` rejects `auto`, and `rust` still runs the frozen legacy hybrid.

## Format

```toml
tool = "DumpTabixIndex"
status = "verified"
upstream = "org.broadinstitute.hellbender.tools.DumpTabixIndex"

[envelope]
arguments = ["tabix-index", "output"]

[envelope.values]
# tabix-index = ["..."]

[envelope.formats]
tabix-index = ["tbi"]

[verification]
commit = "0123456789abcdef0123456789abcdef01234567"
report = "reports/DumpTabixIndex/2026-12-20T10-00-00Z.json"
report_sha256 = "0123456789abcdef0123456789abcdef0123456789abcdef0123456789abcdef"
review = "reviews/DumpTabixIndex-G3.md"
```

| Key | Required | Meaning |
|---|---|---|
| `tool` | yes | Command name. Equals the file name and a command registered by `crate::register_tool!`. |
| `status` | yes | `candidate` while the envelope is being verified; `verified` once gate G3 has passed for this envelope and report. |
| `upstream` | yes | Fully qualified upstream class. Equals the class of the port file that registers `tool`. |
| `envelope.arguments` | yes | Barclay long names, without dashes, of every argument a native run may receive, including common ones such as `verbosity` or `tmp-dir`. An invocation that uses any other argument runs stock. Non-empty, no repeats. |
| `envelope.values` | no | For a listed argument, the only values that were verified. |
| `envelope.formats` | no | For a listed file argument, the verified file extensions, without the leading dot. |
| `verification.commit` | if verified | Full RuGATK commit that the gate ran on: 40 lower-case hex digits. |
| `verification.report` | if verified | Gate report, relative to the rugatk-verify repository. |
| `verification.report_sha256` | if verified | SHA-256 of that report file: 64 lower-case hex digits. |
| `verification.review` | if verified | G3 review, relative to the rugatk-verify repository. |

## Rules

- build.rs parses every routing file with a strict parser for a subset of TOML and fails the build on anything outside it. Allowed: blank lines, `#` comments, the four table headers above (once each), and `key = "string"` or `key = ["string", ...]` with bare keys. Arrays may span lines and end with a comma. Strings are double-quoted on one line, without backslashes. Not allowed: other tables, unknown or repeated keys, quoted or dotted keys, other value types, literal or multi-line strings, inline tables.
- build.rs also fails the build if the file names an unregistered command, if `tool` or `upstream` does not match the registered port, if `[envelope.values]` or `[envelope.formats]` names an argument that is not in `arguments`, or if a `verified` entry lacks any `[verification]` key. Only a complete `verified` entry sets `verified` in the tool registry.
- Argument names are Barclay long names, so checking an invocation against the envelope needs the command line as stock Barclay parses it, after short names and argument files are resolved. The raw command line is not enough. That check is the launcher's (S0a), not build.rs's.
- Widening the envelope needs a new report. Until it is recorded, `status` is `candidate`.
