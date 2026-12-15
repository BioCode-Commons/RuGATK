//! GATK 4.7.0.0 DumpTabixIndex. Keep the release's GATKPath, JDK gzip
//! reader and PrintStream encoding. Decode the tabix fields in stream order.
#![allow(non_snake_case)]

use crate::command_line_program::{self as program, Argument, Cardinality, ScalarCommand};
use crate::java_stack_trace::{self as trace, AtJavaSite, Site};
use crate::reference_types::{exception_if, text, DetailedFailure, Failure, HtsResult};
use jni::{
    objects::{JByteArray, JMethodID, JObject, JThrowable, JValue},
    signature::{Primitive, ReturnType},
    JNIEnv,
};
use std::ffi::OsString;
use std::process::ExitCode;

const USER_EXCEPTION: &str = "org/broadinstitute/hellbender/exceptions/UserException";
const FIELDS: &[Argument] = &[
    Argument {
        name: "tabix-index",
        short: "I",
        kind: "GATKPath",
        doc: "Tabix index file.",
        cardinality: Cardinality::Required,
    },
    Argument {
        name: "output",
        short: "O",
        kind: "GATKPath",
        doc: "Output file.",
        cardinality: Cardinality::Required,
    },
    program::GATK_CONFIG_FILE,
    program::VERBOSITY,
    program::NIO_PROJECT_FOR_REQUESTER_PAYS,
    program::NIO_MAX_REOPENS,
    program::QUIET,
    program::tmpDir,
    program::useJdkDeflater,
    program::useJdkInflater,
];

#[derive(Default)]
struct DumpTabixIndex {
    tabixIndexFile: Option<Option<String>>,
    outputFile: Option<Option<String>>,
}

fn site(method: &'static str, line: i32) -> Site {
    Site::new(DumpTabixIndex::OWNER, method, "DumpTabixIndex.java", line)
}

fn work(line: i32) -> Site {
    site("doWork", line)
}
fn dump(line: i32) -> Site {
    site("dumpTabixIndex", line)
}

fn path_site(method: &'static str, line: i32) -> Site {
    Site::new(
        "org.broadinstitute.hellbender.engine.GATKPath",
        method,
        "GATKPath.java",
        line,
    )
}

impl ScalarCommand for DumpTabixIndex {
    const TOOL: &'static str = "DumpTabixIndex";
    const OWNER: &'static str = "org.broadinstitute.hellbender.tools.DumpTabixIndex";
    const EXPERIMENTAL: bool = false;
    const SUMMARY: &'static str =
        "Prints a text file describing the contents of the tabix index input file.";
    const FIELDS: &'static [Argument] = FIELDS;

    fn bind(&mut self, _: &mut JNIEnv, field: &Argument, value: Option<String>) -> HtsResult<()> {
        match field.name {
            "tabix-index" => self.tabixIndexFile = Some(value),
            "output" => self.outputFile = Some(value),
            _ => unreachable!("undeclared DumpTabixIndex argument"),
        }
        Ok(())
    }
    fn validate(&self) -> HtsResult<()> {
        for (name, value) in [
            ("tabix-index", &self.tabixIndexFile),
            ("output", &self.outputFile),
        ] {
            if value.is_none() {
                return Err(Failure(
                    1,
                    format!("Argument {name} was missing: Argument '{name}' is required"),
                ));
            }
        }
        Ok(())
    }
    fn execute(&mut self, env: &mut JNIEnv) -> HtsResult<Option<i32>> {
        program::toolInfo(env, Self::OWNER, "Initializing engine")?;
        program::toolInfo(env, Self::OWNER, "Done initializing engine")?;
        let result = self.doWork(env).map_err(|error| {
            let user = exception_if(env, USER_EXCEPTION).ok().flatten();
            if let Some(user) = user {
                let message = text(env, &user, "getMessage").unwrap_or_else(|_| error.1.clone());
                if env.throw(JThrowable::from(user)).is_ok() {
                    let detail = program::runToolException(env, error, 150);
                    return DetailedFailure(2, message, Some(detail.1));
                }
            }
            program::runToolException(env, error, 150)
        });
        let shutdown = program::toolInfo(env, Self::OWNER, "Shutting down engine");
        result.and(shutdown)?;
        Ok(None)
    }
}

fn user_error(env: &mut JNIEnv, message: &str, at: Site) -> HtsResult<()> {
    env.throw_new(USER_EXCEPTION, message)?;
    Err(at.propagates(env, jni::errors::Error::JavaException))
}

impl DumpTabixIndex {
    fn doWork(&self, env: &mut JNIEnv) -> HtsResult<()> {
        let Some(raw) = self.tabixIndexFile.as_ref().and_then(Option::as_deref) else {
            env.throw_new("java/lang/NullPointerException", r#"Cannot invoke "org.broadinstitute.hellbender.engine.GATKPath.hasExtension(String)" because "this.tabixIndexFile" is null"#)?;
            return Err(work(38).propagates(env, jni::errors::Error::JavaException));
        };
        let tabix = crate::gatk_path::parse(env, "tabix-index", raw, None)?;
        let ext = env
            .get_static_field(
                "htsjdk/samtools/util/FileExtensions",
                "TABIX_INDEX",
                "Ljava/lang/String;",
            )?
            .l()?;
        if !env
            .call_method(
                &tabix,
                "hasExtension",
                "(Ljava/lang/String;)Z",
                &[(&ext).into()],
            )
            .at(env, work(38))?
            .z()?
        {
            return user_error(env, "Expected a .tbi file as input.", work(39));
        }
        let Some(target) = self.outputFile.as_ref().and_then(Option::as_deref) else {
            env.throw_new("java/lang/NullPointerException", r#"Cannot invoke "org.broadinstitute.hellbender.engine.GATKPath.getOutputStream()" because "this.outputFile" is null"#)?;
            return Err(work(42).propagates(env, jni::errors::Error::JavaException));
        };
        let output = crate::gatk_path::getOutputStream(env, target)
            .map_err(|e| path_site("getOutputStream", 126).callback_error(env, e))
            .at(env, work(42))?;
        let writer = Writer::new(env, &output).at(env, work(42))?;
        let result = (|| -> HtsResult<()> {
            let input = env
                .call_method(&tabix, "getInputStream", "()Ljava/io/InputStream;", &[])
                .map_err(|e| path_site("getInputStream", 98).callback_error(env, e))
                .at(env, work(44))?
                .l()?;
            let gzip = env
                .new_object(
                    "java/util/zip/GZIPInputStream",
                    "(Ljava/io/InputStream;)V",
                    &[(&input).into()],
                )
                .at(env, work(44))?;
            let stream = env
                .new_object(
                    "java/io/PushbackInputStream",
                    "(Ljava/io/InputStream;)V",
                    &[(&gzip).into()],
                )
                .at(env, work(44))?;
            trace::with_close(env, &stream, (work(46), work(43)), |env| {
                let mut input = TabixReader::new(env, &stream)?;
                input.dumpTabixIndex(env, &writer).at(env, work(45))
            })
        })();
        if result.is_err() {
            if let Some(cause) = exception_if(env, "java/io/IOException")? {
                let message = env.new_string("Trouble reading index.")?;
                let wrapper = env.new_object(
                    USER_EXCEPTION,
                    "(Ljava/lang/String;Ljava/lang/Throwable;)V",
                    &[(&message).into(), (&cause).into()],
                )?;
                // The IOException already carries the read site. Only its wrapper
                // originates at the catch clause.
                work(47).attach(env, &wrapper)?;
                env.throw(JThrowable::from(wrapper))?;
                return Err(jni::errors::Error::JavaException.into());
            }
        }
        result?;
        if env
            .call_method(&writer.stream, "checkError", "()Z", &[])?
            .z()?
        {
            return user_error(env, "Trouble writing output.", work(50));
        }
        Ok(())
    }
}

// Resolve the two PrintStream overloads once. Each call still uses the configured
// JDK encoding and the destination stream's own error handling.
struct Writer<'j> {
    stream: JObject<'j>,
    print: JMethodID,
    println: JMethodID,
}
impl<'j> Writer<'j> {
    fn new(env: &mut JNIEnv<'j>, output: &JObject) -> HtsResult<Self> {
        let class = env.find_class("java/io/PrintStream")?;
        Ok(Self {
            stream: env.new_object(&class, "(Ljava/io/OutputStream;)V", &[output.into()])?,
            print: env.get_method_id(&class, "print", "(Ljava/lang/String;)V")?,
            println: env.get_method_id(&class, "println", "(Ljava/lang/String;)V")?,
        })
    }
    fn emit(&self, env: &mut JNIEnv, s: &str, newline: bool) -> HtsResult<()> {
        let value = env.auto_local(env.new_string(s)?);
        let method = if newline { self.println } else { self.print };
        // SAFETY: both method IDs are nonstatic PrintStream methods accepting a String and returning void.
        unsafe {
            env.call_method_unchecked(
                &self.stream,
                method,
                ReturnType::Primitive(Primitive::Void),
                &[JValue::Object(&value).as_jni()],
            )
        }?;
        Ok(())
    }
    fn line(&self, env: &mut JNIEnv, s: &str) -> HtsResult<()> {
        self.emit(env, s, true)
    }
    fn print(&self, env: &mut JNIEnv, s: &str) -> HtsResult<()> {
        self.emit(env, s, false)
    }
}

// A single Java array carries decompressed bytes across JNI in blocks. Reading
// through this cursor preserves the optional trailer's lookahead and EOF.
const BLOCK: usize = 8192;
struct TabixReader<'j, 's> {
    stream: &'s JObject<'j>,
    array: JByteArray<'j>,
    bytes: [i8; BLOCK],
    pos: usize,
    limit: usize,
}
impl<'j, 's> TabixReader<'j, 's> {
    fn new(env: &mut JNIEnv<'j>, stream: &'s JObject<'j>) -> HtsResult<Self> {
        Ok(Self {
            stream,
            array: env.new_byte_array(BLOCK as i32)?,
            bytes: [0; BLOCK],
            pos: 0,
            limit: 0,
        })
    }
    fn peek(&mut self, env: &mut JNIEnv) -> HtsResult<Option<u8>> {
        while self.pos == self.limit {
            let n = env
                .call_method(
                    self.stream,
                    "read",
                    "([BII)I",
                    &[(&self.array).into(), 0.into(), (BLOCK as i32).into()],
                )?
                .i()?;
            if n == -1 {
                return Ok(None);
            }
            self.pos = 0;
            self.limit = n as usize;
            env.get_byte_array_region(&self.array, 0, &mut self.bytes[..self.limit])?;
        }
        Ok(Some(self.bytes[self.pos] as u8))
    }
    fn readByte(&mut self, env: &mut JNIEnv) -> HtsResult<i32> {
        let Some(b) = self.peek(env).at(env, site("readByte", 170))? else {
            env.throw_new("java/io/IOException", "Tried to read past EOF")?;
            return Err(site("readByte", 172).propagates(env, jni::errors::Error::JavaException));
        };
        self.pos += 1;
        Ok(i32::from(b))
    }
    fn readShort(&mut self, env: &mut JNIEnv) -> HtsResult<i32> {
        let at = site("readShort", 179);
        Ok(self.readByte(env).at(env, at)? | (self.readByte(env).at(env, at)? << 8))
    }
    fn readInt(&mut self, env: &mut JNIEnv) -> HtsResult<i32> {
        let at = site("readInt", 183);
        Ok(self.readShort(env).at(env, at)? | (self.readShort(env).at(env, at)? << 16))
    }
    fn readLong(&mut self, env: &mut JNIEnv) -> HtsResult<i64> {
        let at = site("readLong", 187);
        Ok((i64::from(self.readInt(env).at(env, at)?) & 0xffffffff)
            | (i64::from(self.readInt(env).at(env, at)?) << 32))
    }

    fn readContigNames(
        &mut self,
        env: &mut JNIEnv,
        nNames: i32,
        namesLen: i32,
    ) -> HtsResult<Vec<String>> {
        if nNames < 0 {
            let _ = env
                .new_object("java/util/ArrayList", "(I)V", &[nNames.into()])
                .at(env, site("readContigNames", 149))?;
        }
        let mut names = Vec::new();
        let mut nBytesRead = 0i32;
        for _ in 0..nNames {
            let mut name = String::new();
            loop {
                let nextByte = self.readByte(env).at(env, site("readContigNames", 155))?;
                nBytesRead = nBytesRead.wrapping_add(1);
                if nextByte == 0 {
                    break;
                }
                // GATK widens each unsigned byte to a Java char without UTF-8 decoding.
                name.push(char::from(nextByte as u8));
            }
            names.push(name);
        }
        if nBytesRead != namesLen {
            user_error(
                env,
                "Contig names didn't have the correct length.",
                site("readContigNames", 164),
            )?;
        }
        Ok(names)
    }

    fn dumpTabixIndex(&mut self, env: &mut JNIEnv, writer: &Writer) -> HtsResult<()> {
        if self.readByte(env).at(env, dump(58))? != i32::from(b'T')
            || self.readByte(env).at(env, dump(58))? != i32::from(b'B')
            || self.readByte(env).at(env, dump(59))? != i32::from(b'I')
            || self.readByte(env).at(env, dump(59))? != 1
        {
            return user_error(env, "Incorrect magic number for tabix index", dump(60));
        }
        let nTigs = self.readInt(env).at(env, dump(62))?;
        let format = self.readInt(env).at(env, dump(63))?;
        let seqCol = self.readInt(env).at(env, dump(64))?;
        let begCol = self.readInt(env).at(env, dump(65))?;
        let endCol = self.readInt(env).at(env, dump(66))?;
        let meta = self.readInt(env).at(env, dump(67))? as u16;
        let skip = self.readInt(env).at(env, dump(68))?;
        let namesLen = self.readInt(env).at(env, dump(69))?;
        writer.line(env, "#tigs\tformat\tseqCol\tbegCol\tendCol\tmetaChr\tskip")?;
        writer.print(
            env,
            &format!("{nTigs}\t{format}\t{seqCol}\t{begCol}\t{endCol}\t"),
        )?;
        // The meta character is a raw UTF-16 code unit, including a possible unpaired surrogate.
        env.call_method(&writer.stream, "print", "(C)V", &[JValue::Char(meta)])?;
        writer.line(env, &format!("\t{skip}\n"))?;
        let tigNames = self
            .readContigNames(env, nTigs, namesLen)
            .at(env, dump(73))?;
        for tigName in tigNames {
            writer.line(env, &format!("{tigName} binned index:"))?;
            let nBins = self.readInt(env).at(env, dump(76))?;
            for _ in 0..nBins {
                let binNo = self.readInt(env).at(env, dump(78))?;
                let nChunks = self.readInt(env).at(env, dump(79))?;
                if binNo > 37448 {
                    if nChunks != 2 {
                        return user_error(
                            env,
                            &format!("pseudobin has {nChunks} chunks"),
                            dump(82),
                        );
                    }
                    let chunkStart = self.readLong(env).at(env, dump(84))? as u64;
                    let chunkEnd = self.readLong(env).at(env, dump(85))? as u64;
                    let nMapped = self.readLong(env).at(env, dump(86))?;
                    let nUnmapped = self.readLong(env).at(env, dump(87))?;
                    // The release prints the low bits of chunkStart twice here.
                    writer.line(env,&format!("{tigName} summary: mapped={nMapped}\tplaced={nUnmapped}\tstart={:x}:{:x}\tend={:x}:{:x}",
                        chunkStart>>16,chunkStart&0xffff,chunkEnd>>16,chunkStart&0xffff))?;
                    continue;
                }
                let (binStart, width, unit) = match binNo {
                    0 => (0, 512, 'M'),
                    ..=-1 | 1..=8 => (binNo.wrapping_sub(1).wrapping_mul(64), 64, 'M'),
                    9..=72 => ((binNo - 9) * 8, 8, 'M'),
                    73..=584 => (binNo - 73, 1, 'M'),
                    585..=4680 => ((binNo - 585) * 128, 128, 'K'),
                    _ => ((binNo - 4681) * 16, 16, 'K'),
                };
                let end = binStart.wrapping_add(width);
                writer.print(
                    env,
                    &format!("{binNo}\t{tigName}:{binStart}{unit}-{end}{unit}\t"),
                )?;
                for _ in 0..nChunks {
                    let chunkStart = self.readLong(env).at(env, dump(115))? as u64;
                    let chunkEnd = self.readLong(env).at(env, dump(116))? as u64;
                    writer.print(
                        env,
                        &format!(
                            "\t{:x}:{:x}->{:x}:{:x}",
                            chunkStart >> 16,
                            chunkStart & 0xffff,
                            chunkEnd >> 16,
                            chunkEnd & 0xffff
                        ),
                    )?;
                }
                writer.line(env, "")?;
            }
            let nIntervals = self.readInt(env).at(env, dump(124))?;
            let mut nK = 0i32;
            writer.line(env, "")?;
            writer.line(env, &format!("{tigName} linear index:"))?;
            for _ in 0..nIntervals {
                let chunkOffset = self.readLong(env).at(env, dump(129))? as u64;
                writer.line(
                    env,
                    &format!("{nK}K\t{:x}:{:x}", chunkOffset >> 16, chunkOffset & 0xffff),
                )?;
                nK = nK.wrapping_add(16);
            }
        }
        if self.peek(env).at(env, dump(136))?.is_some() {
            let nUnmapped = self.readLong(env).at(env, dump(138))?;
            writer.line(env, &format!("{nUnmapped} unplaced reads."))?;
        }
        if self.peek(env).at(env, dump(141))?.is_some() {
            return user_error(env, "Unexpected data follows index.", dump(142));
        }
        Ok(())
    }
}

pub fn run_os(args: &[OsString]) -> ExitCode {
    match crate::htsjdk_io::variant_command().and_then(|mut worker| {
        worker
            .arg(DumpTabixIndex::TOOL)
            .args(args)
            .status()
            .map_err(|e| e.to_string())
    }) {
        Ok(status) => ExitCode::from(status.code().and_then(|v| v.try_into().ok()).unwrap_or(1)),
        Err(error) => {
            eprintln!("{error}");
            ExitCode::FAILURE
        }
    }
}

pub fn run_worker_os(env: &mut JNIEnv, args: &[OsString]) -> ExitCode {
    program::runScalarCommand::<DumpTabixIndex>(env, args)
}
