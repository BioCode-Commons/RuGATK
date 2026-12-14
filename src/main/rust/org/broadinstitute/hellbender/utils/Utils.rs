//! upstream: src/main/java/org/broadinstitute/hellbender/utils/Utils.java @ 0cde69e
//! status: partial
//! omitted: every method except dupChar, getDateTimeForDisplay and forceJVMLocaleToUSEnglish
//!   (the general utilities are U1's); the static random generators (J2 provides the
//!   clean-room java.util.Random; the stock generator is seeded 47382911 once per process
//!   and never reset)
//!
//! Static initialisation (`<clinit>`) runs exactly once per run, before anything else, as in
//! stock where `Main`'s static block calls `Utils.forceJVMLocaleToUSEnglish()`: the long
//! date-time formatter captures the process locale before `Locale.setDefault(US)`. The Java
//! class `Utils` is initialised at the same point, because GATK code that still runs in Java
//! (tool constructors, `ConfigFactory`) shares its static state.

use crate::java::lang::JStr::JStr;
use crate::rugatk::boundary::effects::Text;
use crate::rugatk::boundary::session::Session;
use crate::rugatk::boundary::throwable::{JResult, Thrown};
use crate::rugatk::boundary::wire::Handle;
use crate::rugatk::spi::runtime::{QValue, Query, RuntimeService, query};

pub const CLASS_NAME: &str = "org.broadinstitute.hellbender.utils.Utils";

/// The static fields of `Utils` that ported code uses.
#[derive(Debug, Default)]
pub struct Statics {
    initialized: bool,
    /// `longDateTimeFormatter = DateTimeFormatter.ofLocalizedDateTime(FormatStyle.LONG)`.
    pub longDateTimeFormatter: Handle,
}

/// Runs the static initialiser once: initialises the Java class (its static fields are
/// shared with GATK code that still runs in Java) and keeps its long date-time formatter.
pub fn clinit(s: &mut Session) -> JResult<()> {
    if s.statics::<Statics>().initialized {
        return Ok(());
    }
    s.statics::<Statics>().initialized = true;
    s.init_class(CLASS_NAME)?;
    let formatter = match s
        .query(&[Query::with2(
            query::STATIC_FIELD,
            CLASS_NAME,
            "longDateTimeFormatter",
        )])?
        .remove(0)?
    {
        QValue::Obj(h) => h,
        other => {
            return Err(Thrown::bug(format!(
                "Utils.longDateTimeFormatter is {other:?}"
            )));
        }
    };
    s.statics::<Statics>().longDateTimeFormatter = formatter;
    Ok(())
}

/// `dupChar(char c, int nCopies)`.
pub fn dupChar(c: u16, nCopies: i32) -> JStr {
    JStr::from_units(vec![c; nCopies.max(0) as usize])
}

/// `getDateTimeForDisplay(ZonedDateTime dateTime)`, formatted by the JVM at the sink.
pub fn getDateTimeForDisplay(s: &mut Session, dateTime: Handle) -> JResult<Text> {
    clinit(s)?;
    let formatter = s.statics::<Statics>().longDateTimeFormatter;
    Ok(Text::new().date_time(dateTime, formatter))
}

/// `forceJVMLocaleToUSEnglish()`: `Locale.setDefault(Locale.US)`.
pub fn forceJVMLocaleToUSEnglish(s: &mut Session) -> JResult<()> {
    clinit(s)?;
    s.set_default_locale("en", "US", "")
}
