# Routing files

`routing/<Tool>.toml` records which invocations of one native command have been verified against stock GATK, and by which report. `<Tool>` is the GATK command name, the simple name of the upstream class. There is one file per command.

- `RUGATK_BACKEND=auto` runs a command natively only if its routing file has `status = "verified"` and the invocation is inside the file's envelope. Anything else runs stock. `auto` stays off until the user enables it.
- `RUGATK_BACKEND=rust` ignores routing files. It runs any registered command natively and fails on anything unsupported, with no fallback.
- With the variable unset, or set to `stock` or `upstream`, routing files are not read.

The port package writes the file with `status = "candidate"`. The lead sets `verified` after gate G3, when the lead merges the package.

## Format

```toml
tool = "DumpTabixIndex"
status = "verified"
upstream = "org.broadinstitute.hellbender.tools.DumpTabixIndex"

[envelope]
arguments = ["input", "output"]

[envelope.values]
# "read-validation-stringency" = ["STRICT"]

[envelope.formats]
input = ["tbi"]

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
| `upstream` | yes | Fully qualified upstream class. |
| `envelope.arguments` | yes | Barclay long names, without dashes, of every argument a native run may receive, including common ones such as `verbosity` or `tmp-dir`. An invocation that uses any other argument runs stock. |
| `envelope.values` | no | For a listed argument, the only values that were verified. |
| `envelope.formats` | no | For a file argument, the verified file extensions, without the dot. |
| `verification.commit` | if verified | Full RuGATK commit that the gate ran on. |
| `verification.report` | if verified | Gate report, relative to the rugatk-verify repository. |
| `verification.report_sha256` | if verified | SHA-256 of that report file. |
| `verification.review` | if verified | G3 review, relative to the rugatk-verify repository. |

Rules:

- Put `tool` and `status` before any table, each on its own line with a double-quoted value. build.rs reads them without a TOML parser and fails the build if the file names an unregistered command, if `tool` does not match the file name, or if `status` has another value.
- Argument names are Barclay long names, so checking the envelope needs the command line as stock Barclay parses it, after short names and argument files are resolved. The raw command line is not enough.
- Widening the envelope needs a new report. Until it is recorded, `status` is `candidate`.
