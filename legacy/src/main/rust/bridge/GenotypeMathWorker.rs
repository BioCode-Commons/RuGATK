//! RuGATK transport hosting the external Commons Math and JDK primitives used by genotyping.
#[path = "pinned_jvm.rs"]
mod pinned_jvm;

use jni::{
    errors::{Error, Result as JniResult},
    objects::{JObject, JString, JValue},
    InitArgsBuilder, JNIEnv, JNIVersion, JavaVM,
};
use std::{
    env,
    io::{self, BufRead, Write},
    path::PathBuf,
};

const COMMONS: &str = "org/apache/commons/math3/util/CombinatoricsUtils";
const LOCK: &str = include_str!("commons-math3-3.5.sha256");

enum Primitive {
    Binomial(i32, i32),
    ApproximateBinomial(i32, i32, i32, i32),
    UnaryDouble(&'static str, &'static str, f64),
    BinomialLog(i32, i32),
    FactorialLog(i32),
    Log10E,
}

impl Primitive {
    fn parse(line: &str) -> Result<Self, String> {
        let mut fields = line.split_ascii_whitespace();
        let name = fields.next();
        let mut integer = || {
            fields
                .next()
                .and_then(|s| s.parse::<i32>().ok())
                .ok_or_else(|| "invalid integer argument".to_owned())
        };
        let request = match name {
            Some("binomial") => Self::Binomial(integer()?, integer()?),
            Some("approx") => {
                Self::ApproximateBinomial(integer()?, integer()?, integer()?, integer()?)
            }
            Some(name @ ("log" | "exp" | "floor" | "ceil")) => {
                let hi = integer()? as u32;
                let lo = integer()? as u32;
                let value = f64::from_bits((u64::from(hi) << 32) | u64::from(lo));
                match name {
                    "exp" => {
                        Self::UnaryDouble("org/apache/commons/math3/util/FastMath", "exp", value)
                    }
                    "log" => Self::UnaryDouble("java/lang/Math", "log", value),
                    "floor" => Self::UnaryDouble("java/lang/Math", "floor", value),
                    _ => Self::UnaryDouble("java/lang/Math", "ceil", value),
                }
            }
            Some("binomialLog") => Self::BinomialLog(integer()?, integer()?),
            Some("factorialLog") => Self::FactorialLog(integer()?),
            Some("log10E") => Self::Log10E,
            _ => return Err("unknown genotype math operation".into()),
        };
        if fields.next().is_some() {
            return Err("unexpected genotype math argument".into());
        }
        Ok(request)
    }

    fn call(&self, env: &mut JNIEnv<'_>) -> JniResult<String> {
        match *self {
            Self::Binomial(n, k) => {
                let result = env
                    .call_static_method(
                        COMMONS,
                        "binomialCoefficient",
                        "(II)J",
                        &[n.into(), k.into()],
                    )?
                    .j()?;
                Ok(result.to_string())
            }
            Self::UnaryDouble(class, method, value) => {
                let v = env
                    .call_static_method(class, method, "(D)D", &[value.into()])?
                    .d()?;
                Ok((v.to_bits() as i64).to_string())
            }
            Self::BinomialLog(n, k) => {
                let v = env
                    .call_static_method(
                        COMMONS,
                        "binomialCoefficientLog",
                        "(II)D",
                        &[n.into(), k.into()],
                    )?
                    .d()?;
                Ok((v.to_bits() as i64).to_string())
            }
            Self::ApproximateBinomial(n, k, ploidy, allele_count) => {
                let value = env
                    .call_static_method(
                        COMMONS,
                        "binomialCoefficientDouble",
                        "(II)D",
                        &[n.into(), k.into()],
                    )?
                    .d()?;
                let boxed = env
                    .call_static_method(
                        "java/lang/Double",
                        "valueOf",
                        "(D)Ljava/lang/Double;",
                        &[value.into()],
                    )?
                    .l()?;
                let arguments = env.new_object_array(3, "java/lang/Object", JObject::null())?;
                env.set_object_array_element(&arguments, 2, boxed)?;
                for (index, number) in [ploidy, allele_count].into_iter().enumerate() {
                    let number = env
                        .call_static_method(
                            "java/lang/Integer",
                            "valueOf",
                            "(I)Ljava/lang/Integer;",
                            &[number.into()],
                        )?
                        .l()?;
                    env.set_object_array_element(&arguments, index as i32, number)?;
                }
                let format = env.new_string("the number of genotypes is too large for ploidy %d and %d alleles: approx. %.0f")?;
                let result = env
                    .call_static_method(
                        "java/lang/String",
                        "format",
                        "(Ljava/lang/String;[Ljava/lang/Object;)Ljava/lang/String;",
                        &[JValue::Object(&format), JValue::Object(&arguments)],
                    )?
                    .l()?;
                java_string(env, result)
            }
            Self::FactorialLog(n) => {
                let value = env
                    .call_static_method(COMMONS, "factorialLog", "(I)D", &[n.into()])?
                    .d()?;
                Ok((value.to_bits() as i64).to_string())
            }
            Self::Log10E => {
                let e = env.get_static_field("java/lang/Math", "E", "D")?.d()?;
                let value = env
                    .call_static_method("java/lang/Math", "log10", "(D)D", &[e.into()])?
                    .d()?;
                Ok((value.to_bits() as i64).to_string())
            }
        }
    }
}

fn java_string(env: &mut JNIEnv<'_>, obj: JObject<'_>) -> JniResult<String> {
    env.get_string(&JString::from(obj)).map(Into::into)
}

fn evaluate(env: &mut JNIEnv<'_>, line: &str) -> Result<String, String> {
    let request = Primitive::parse(line)?;
    env.with_local_frame(24, |env| {
        let result = match request.call(env) {
            Ok(value) => Ok(value),
            Err(Error::JavaException) => {
                let error = env.exception_occurred()?;
                env.exception_clear()?;
                let message = env
                    .call_method(error, "toString", "()Ljava/lang/String;", &[])?
                    .l()?;
                Err(java_string(env, message)?)
            }
            Err(error) => Err(error.to_string()),
        };
        Ok::<_, Error>(result)
    })
    .map_err(|e| e.to_string())?
}

fn serve() -> Result<(), String> {
    let dir = match env::var_os("RUGATK_COMMONS_MATH_DIR") {
        Some(dir) => PathBuf::from(dir),
        None => env::current_exe()
            .map_err(|e| e.to_string())?
            .parent()
            .ok_or("cannot locate the genotype math helper directory")?
            .to_path_buf(),
    };
    let classpath = pinned_jvm::verified_classpath(&dir, LOCK)?;
    let option = format!("-Djava.class.path={classpath}");
    let options = pinned_jvm::launcher_options(InitArgsBuilder::new().version(JNIVersion::V8))?
        .option(&option)
        .build()
        .map_err(|e| e.to_string())?;
    let vm = JavaVM::new(options).map_err(|e| e.to_string())?;
    let mut env = vm.attach_current_thread().map_err(|e| e.to_string())?;
    let actual = env
        .with_local_frame(8, |env| {
            let key = env.new_string("java.class.path")?;
            let value = env
                .call_static_method(
                    "java/lang/System",
                    "getProperty",
                    "(Ljava/lang/String;)Ljava/lang/String;",
                    &[JValue::Object(&key)],
                )?
                .l()?;
            java_string(env, value)
        })
        .map_err(|e| e.to_string())?;
    if actual != classpath {
        return Err("JVM classpath differs from the verified Commons Math classpath".into());
    }
    env.find_class(COMMONS).map_err(|e| e.to_string())?;
    let mut output = io::BufWriter::new(io::stdout().lock());
    writeln!(output, "READY")
        .and_then(|_| output.flush())
        .map_err(|e| e.to_string())?;
    for line in io::stdin().lock().lines() {
        let reply = match evaluate(&mut env, &line.map_err(|e| e.to_string())?) {
            Ok(value) => format!("OK {value}"),
            Err(error) => format!("ERR {}", error.replace(['\r', '\n'], " ")),
        };
        writeln!(output, "{reply}")
            .and_then(|_| output.flush())
            .map_err(|e| e.to_string())?;
    }
    Ok(())
}

fn main() -> std::process::ExitCode {
    match serve() {
        Ok(()) => std::process::ExitCode::SUCCESS,
        Err(error) => {
            let _ = writeln!(
                io::stdout().lock(),
                "ERR {}",
                error.replace(['\r', '\n'], " ")
            );
            std::process::ExitCode::FAILURE
        }
    }
}
