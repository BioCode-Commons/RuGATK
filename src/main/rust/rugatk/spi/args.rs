//! Service family 1: arguments. Stock Barclay parses the command line against the stock
//! tool class in Java; Rust receives every typed argument value, the resolved plugins and
//! the canonical command line. Help, usage and argument errors are printed by Java, so they
//! are byte-identical to stock. Java side: `svc/Service1.java`.
//!
//! Barclay runs GATK tool constructors, field initializers and plugin descriptors in Java
//! while it parses (accepted in PLAN-v2 §3.2).
//!
//! Ops (frozen numbers):
//!
//! | op | name | request | response |
//! |---|---|---|---|
//! | 1 | CONFIG_INIT | STR argv; STR [option] | empty: `ConfigFactory.getInstance().initializeConfigurationsFromCommandLineArgs(argv, option)` |
//! | 2 | INSTANTIATE | STR [class] | HANDLE [tool]; BOOL [picard program, @BetaFeature, @ExperimentalFeature, @CommandLineProgramProperties present] |
//! | 3 | PARSE | handle = tool; STR argv | see [`ParsedArgs`]; tag = 1 when `parseArguments` returned true |
//! | 4 | USAGE | handle = tool | STR [`tool.getUsage()`] |
//! | 5 | SCAN | STR packages | STR simple name, STR class, BOOL Picard program: stock `Main`'s command scan (Barclay `ClassFinder`), in its map order |
//!
//! PARSE runs `tool.getCommandLineParser().parseArguments(System.err, argv)` and then
//! `getCommandLine()`, exactly as `CommandLineProgram.parseArgs` does. Its response:
//!
//! | sections | rows | content |
//! |---|---|---|
//! | 0 | 1 | STR command line (null if never set) |
//! | 1..12 | definitions | STR long name (null for the positional definition), STR short name, STR field, STR declaring class, HANDLE containing object, STR containing class, STR generic field type, BOOL collection, BOOL set on the command line, I32 controlling plugin descriptor or -1, BOOL field value is null, I32 value offsets (rows + 1) |
//! | 13..19 | values | I8 tag (see [`value_tag`]), I64 payload (raw bits for floating point), STR text (string, enum constant name, or the object's `toString()`), STR runtime class (enum: declaring class), HANDLE object, STR tag of a `TaggedArgument`, I32 tag-attribute offsets (rows + 1) |
//! | 20..21 | tag attributes | STR key, STR value |
//! | 22..23 | plugin descriptors | STR class, I32 resolved-instance offsets (rows + 1) |
//! | 24..25 | resolved plugins | STR class, HANDLE instance |
//! | 26 | definitions | BOOL active: still registered after the parse (Barclay drops the arguments of plugins that are not enabled; their fields keep their values) |
//!
//! The definitions are every argument the parser registered before parsing: the tool's,
//! its argument collections', its plugin descriptors' and every discovered plugin's.

use crate::java::lang::JStr::JStr;
use crate::rugatk::boundary::session::Session;
use crate::rugatk::boundary::throwable::{JClass, JResult, Thrown, jdk};
use crate::rugatk::boundary::wire::{Handle, Msg, StrColumn, WireError};

/// Barclay's `org.broadinstitute.barclay.argparser.CommandLineException extends RuntimeException`.
#[allow(non_upper_case_globals)]
pub static CommandLineException: JClass = JClass {
    name: "org.broadinstitute.barclay.argparser.CommandLineException",
    supers: &[jdk::RUNTIME_EXCEPTION, jdk::EXCEPTION, jdk::THROWABLE],
};

/// Ops of family 1.
pub mod op {
    pub const CONFIG_INIT: u32 = 1;
    pub const INSTANTIATE: u32 = 2;
    pub const PARSE: u32 = 3;
    pub const USAGE: u32 = 4;
    pub const SCAN: u32 = 5;
}

/// Value tags of the PARSE response (frozen).
pub mod value_tag {
    pub const NULL: i8 = 0;
    pub const BOOL: i8 = 1;
    pub const BYTE: i8 = 2;
    pub const SHORT: i8 = 3;
    pub const CHAR: i8 = 4;
    pub const INT: i8 = 5;
    pub const LONG: i8 = 6;
    pub const FLOAT: i8 = 7;
    pub const DOUBLE: i8 = 8;
    pub const STR: i8 = 9;
    pub const ENUM: i8 = 10;
    pub const OBJECT: i8 = 11;
}

/// One command found by the stock command scan.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ScannedProgram {
    pub simple_name: JStr,
    pub class: JStr,
    /// A Picard `CommandLineProgram` (stock wraps it in `PicardCommandLineProgramExecutor`).
    pub picard: bool,
}

/// The stock tool object Barclay parses into.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ToolInstance {
    pub handle: Handle,
    /// A Picard `CommandLineProgram` (wrapped by Main in stock).
    pub picard: bool,
    pub beta: bool,
    pub experimental: bool,
    pub has_properties: bool,
}

/// One argument value as Barclay stored it in the field.
#[derive(Clone, Debug, PartialEq)]
pub enum ArgValue {
    Null,
    Bool(bool),
    Byte(i8),
    Short(i16),
    Char(u16),
    Int(i32),
    Long(i64),
    Float(f32),
    Double(f64),
    Str(JStr),
    Enum {
        class: JStr,
        name: JStr,
    },
    /// Any other object (a `GATKPath`, a `FeatureInput`, a `File`, ...), retained in Java.
    Object {
        class: JStr,
        /// `toString()`.
        text: JStr,
        handle: Handle,
        /// For a Barclay `TaggedArgument`: `getTag()` and `getTagAttributes()`.
        tag: Option<JStr>,
        attributes: Vec<(JStr, Option<JStr>)>,
    },
}

/// One argument definition of the parser and the value of its field after the parse.
#[derive(Clone, Debug, PartialEq)]
pub struct ArgDef {
    /// Barclay long name; `None` for the positional-arguments definition.
    pub long_name: Option<JStr>,
    pub short_name: Option<JStr>,
    pub field: JStr,
    pub declaring_class: JStr,
    pub container: Handle,
    pub container_class: JStr,
    pub generic_type: JStr,
    pub is_collection: bool,
    /// Whether the command line set it (Barclay `getHasBeenSet`).
    pub has_been_set: bool,
    /// Still registered after the parse: false for the arguments of a plugin that is not
    /// enabled, which Barclay drops when it parses.
    pub active: bool,
    /// Index into [`ParsedArgs::descriptors`] of the plugin descriptor that controls it.
    pub descriptor: Option<usize>,
    /// The field holds null (for a collection: the collection itself is null).
    pub value_null: bool,
    /// The scalar value, or the collection's elements in iteration order.
    pub values: Vec<ArgValue>,
}

/// A plugin descriptor and the plugins it resolved, in order.
#[derive(Clone, Debug, PartialEq)]
pub struct PluginDescriptor {
    pub class: JStr,
    pub resolved: Vec<(JStr, Handle)>,
}

/// Result of a stock Barclay parse.
#[derive(Clone, Debug, PartialEq)]
pub struct ParsedArgs {
    /// `parseArguments` returned true (false: help or version was printed).
    pub ok: bool,
    /// `getCommandLine()`.
    pub command_line: Option<JStr>,
    pub defs: Vec<ArgDef>,
    pub descriptors: Vec<PluginDescriptor>,
}

fn missing(name: &str) -> Thrown {
    Thrown::bug(format!("the parser has no argument named {name}"))
}

fn wrong(name: &str, want: &str, def: &ArgDef) -> Thrown {
    Thrown::bug(format!(
        "argument {name} ({}) does not hold {want}: {:?}",
        def.generic_type, def.values
    ))
}

impl ParsedArgs {
    /// The definition with this Barclay long name.
    pub fn get(&self, long_name: &str) -> Option<&ArgDef> {
        self.defs
            .iter()
            .find(|d| d.long_name.as_ref().is_some_and(|n| *n == long_name))
    }

    fn def(&self, name: &str) -> JResult<&ArgDef> {
        self.get(name).ok_or_else(|| missing(name))
    }

    /// A `boolean` or `Boolean` argument (null is an error).
    pub fn bool(&self, name: &str) -> JResult<bool> {
        let d = self.def(name)?;
        match d.values.as_slice() {
            [ArgValue::Bool(b)] => Ok(*b),
            _ => Err(wrong(name, "a boolean", d)),
        }
    }

    pub fn int(&self, name: &str) -> JResult<i32> {
        let d = self.def(name)?;
        match d.values.as_slice() {
            [ArgValue::Int(v)] => Ok(*v),
            _ => Err(wrong(name, "an int", d)),
        }
    }

    /// A `String` argument; `None` when the field is null.
    pub fn string(&self, name: &str) -> JResult<Option<JStr>> {
        let d = self.def(name)?;
        match d.values.as_slice() {
            [ArgValue::Str(s)] => Ok(Some(s.clone())),
            [ArgValue::Null] => Ok(None),
            _ => Err(wrong(name, "a string", d)),
        }
    }

    /// An enum argument's constant name.
    pub fn enum_name(&self, name: &str) -> JResult<Option<JStr>> {
        let d = self.def(name)?;
        match d.values.as_slice() {
            [ArgValue::Enum { name, .. }] => Ok(Some(name.clone())),
            [ArgValue::Null] => Ok(None),
            _ => Err(wrong(name, "an enum", d)),
        }
    }

    /// An object argument (handle and `toString()`); `None` when null.
    pub fn object(&self, name: &str) -> JResult<Option<(Handle, JStr)>> {
        let d = self.def(name)?;
        match d.values.as_slice() {
            [ArgValue::Object { handle, text, .. }] => Ok(Some((*handle, text.clone()))),
            [ArgValue::Null] => Ok(None),
            _ => Err(wrong(name, "an object", d)),
        }
    }

    /// The elements of a collection argument (empty when the collection is null).
    pub fn values(&self, name: &str) -> JResult<&[ArgValue]> {
        Ok(&self.def(name)?.values)
    }
}

/// Family 1 as seen by ported code.
pub trait ArgumentService {
    /// `ConfigFactory.getInstance().initializeConfigurationsFromCommandLineArgs(argv, option)`.
    fn config_init(&mut self, argv: &[JStr], option: &str) -> JResult<()>;
    /// `Class.forName(class).getDeclaredConstructor().newInstance()`; a reflective failure
    /// arrives as its token (the caller wraps it as stock Main does).
    fn instantiate(&mut self, class: &str) -> JResult<ToolInstance>;
    /// The stock Barclay parse (see the module documentation).
    fn parse(&mut self, tool: Handle, argv: &[JStr]) -> JResult<ParsedArgs>;
    /// `tool.getUsage()`.
    fn usage(&mut self, tool: Handle) -> JResult<JStr>;
    /// The command scan of stock `Main.extractCommandLineProgram` over `packages`; a name
    /// collision or a missing `@CommandLineProgramProperties` throws as in stock.
    fn scan(&mut self, packages: &[&str]) -> JResult<Vec<ScannedProgram>>;
}

fn str_column(values: &[JStr]) -> StrColumn {
    let mut c = StrColumn::new();
    for v in values {
        c.push(v);
    }
    c
}

/// Decodes a PARSE response.
pub fn decode_parse(msg: &Msg<'_>) -> Result<ParsedArgs, WireError> {
    let command_line = msg.strs(0)?.jstr(0);
    let long = msg.strs(1)?;
    let short = msg.strs(2)?;
    let field = msg.strs(3)?;
    let declaring = msg.strs(4)?;
    let container = msg.handles(5)?;
    let container_class = msg.strs(6)?;
    let generic = msg.strs(7)?;
    let coll = msg.bools(8)?;
    let set = msg.bools(9)?;
    let desc = msg.i32s(10)?;
    let null = msg.bools(11)?;
    let voff = msg.i32s(12)?;
    let tag = msg.i8s(13)?;
    let payload = msg.i64s(14)?;
    let text = msg.strs(15)?;
    let class = msg.strs(16)?;
    let handle = msg.handles(17)?;
    let tagname = msg.strs(18)?;
    let aoff = msg.i32s(19)?;
    let akey = msg.strs(20)?;
    let aval = msg.strs(21)?;
    let dclass = msg.strs(22)?;
    let doff = msg.i32s(23)?;
    let rclass = msg.strs(24)?;
    let rhandle = msg.handles(25)?;
    let active = msg.bools(26)?;
    let n = long.len();
    if voff.len() != n + 1
        || aoff.len() != tag.len() + 1
        || doff.len() != dclass.len() + 1
        || active.len() != n
    {
        return Err(WireError("PARSE response offsets have the wrong length".into()));
    }
    let range = |off: &crate::rugatk::boundary::wire::Fixed<'_, i32>, i: usize, max: usize| {
        let (a, b) = (off.get(i), off.get(i + 1));
        if a < 0 || b < a || b as usize > max {
            Err(WireError(format!("PARSE response offset {i} out of range")))
        } else {
            Ok(a as usize..b as usize)
        }
    };
    let value = |k: usize| -> Result<ArgValue, WireError> {
        let p = payload.get(k);
        let t = || text.jstr(k).unwrap_or_default();
        Ok(match tag.get(k) {
            value_tag::NULL => ArgValue::Null,
            value_tag::BOOL => ArgValue::Bool(p != 0),
            value_tag::BYTE => ArgValue::Byte(p as i8),
            value_tag::SHORT => ArgValue::Short(p as i16),
            value_tag::CHAR => ArgValue::Char(p as u16),
            value_tag::INT => ArgValue::Int(p as i32),
            value_tag::LONG => ArgValue::Long(p),
            value_tag::FLOAT => ArgValue::Float(f32::from_bits(p as u32)),
            value_tag::DOUBLE => ArgValue::Double(f64::from_bits(p as u64)),
            value_tag::STR => ArgValue::Str(t()),
            value_tag::ENUM => ArgValue::Enum {
                class: class.jstr(k).unwrap_or_default(),
                name: t(),
            },
            value_tag::OBJECT => ArgValue::Object {
                class: class.jstr(k).unwrap_or_default(),
                text: t(),
                handle: handle.get(k),
                tag: tagname.jstr(k),
                attributes: range(&aoff, k, akey.len())?
                    .map(|a| (akey.jstr(a).unwrap_or_default(), aval.jstr(a)))
                    .collect(),
            },
            other => return Err(WireError(format!("argument value tag {other}"))),
        })
    };
    let mut defs = Vec::with_capacity(n);
    for i in 0..n {
        let d = desc.get(i);
        defs.push(ArgDef {
            long_name: long.jstr(i),
            short_name: short.jstr(i),
            field: field.jstr(i).unwrap_or_default(),
            declaring_class: declaring.jstr(i).unwrap_or_default(),
            container: container.get(i),
            container_class: container_class.jstr(i).unwrap_or_default(),
            generic_type: generic.jstr(i).unwrap_or_default(),
            is_collection: coll.get(i),
            has_been_set: set.get(i),
            active: active.get(i),
            descriptor: usize::try_from(d).ok(),
            value_null: null.get(i),
            values: range(&voff, i, tag.len())?
                .map(value)
                .collect::<Result<_, _>>()?,
        });
    }
    let mut descriptors = Vec::with_capacity(dclass.len());
    for i in 0..dclass.len() {
        descriptors.push(PluginDescriptor {
            class: dclass.jstr(i).unwrap_or_default(),
            resolved: range(&doff, i, rclass.len())?
                .map(|r| (rclass.jstr(r).unwrap_or_default(), rhandle.get(r)))
                .collect(),
        });
    }
    Ok(ParsedArgs {
        ok: msg.tag == 1,
        command_line,
        defs,
        descriptors,
    })
}

impl ArgumentService for Session {
    fn config_init(&mut self, argv: &[JStr], option: &str) -> JResult<()> {
        let argv = str_column(argv);
        let mut opt = StrColumn::new();
        opt.push_str(option);
        self.call(1, op::CONFIG_INIT, 0, |w| {
            w.strs(&argv);
            w.strs(&opt);
        })?;
        Ok(())
    }

    fn instantiate(&mut self, class: &str) -> JResult<ToolInstance> {
        let mut c = StrColumn::new();
        c.push_str(class);
        let msg = self.call(1, op::INSTANTIATE, 0, |w| w.strs(&c))?;
        let flags = msg.bools(1)?;
        Ok(ToolInstance {
            handle: msg.handles(0)?.get(0),
            picard: flags.get(0),
            beta: flags.get(1),
            experimental: flags.get(2),
            has_properties: flags.get(3),
        })
    }

    fn parse(&mut self, tool: Handle, argv: &[JStr]) -> JResult<ParsedArgs> {
        let argv = str_column(argv);
        let msg = self.call(1, op::PARSE, i64::from(tool.0), |w| w.strs(&argv))?;
        Ok(decode_parse(&msg)?)
    }

    fn usage(&mut self, tool: Handle) -> JResult<JStr> {
        let msg = self.call(1, op::USAGE, i64::from(tool.0), |_| {})?;
        Ok(msg.strs(0)?.jstr(0).unwrap_or_default())
    }

    fn scan(&mut self, packages: &[&str]) -> JResult<Vec<ScannedProgram>> {
        let mut c = StrColumn::new();
        for p in packages {
            c.push_str(p);
        }
        let msg = self.call(1, op::SCAN, 0, |w| w.strs(&c))?;
        let (names, classes, picard) = (msg.strs(0)?, msg.strs(1)?, msg.bools(2)?);
        if classes.len() != names.len() || picard.len() != names.len() {
            return Err(WireError("SCAN columns differ in length".into()).into());
        }
        Ok((0..names.len())
            .map(|i| ScannedProgram {
                simple_name: names.jstr(i).unwrap_or_default(),
                class: classes.jstr(i).unwrap_or_default(),
                picard: picard.get(i),
            })
            .collect())
    }
}
