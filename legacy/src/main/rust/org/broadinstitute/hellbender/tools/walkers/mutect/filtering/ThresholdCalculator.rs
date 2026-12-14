//! Threshold selection over sorted Mutect posteriors. Sorting, the stream sum, and
//! the three mutable counters are the pinned JDK and Commons Lang implementations.
#![allow(non_snake_case)]
use jni::{
    errors::Result,
    objects::{JDoubleArray, JObject},
    JNIEnv,
};
const BINDINGS: &str = "org/broadinstitute/hellbender/tools/walkers/mutect/filtering/ThresholdCalculator";
const OWNER: &str =
    "org.broadinstitute.hellbender.tools.walkers.mutect.filtering.ThresholdCalculator";

pub fn complement(probability: f64) -> f64 {
    1.0 - probability
}

fn ordinaryValues(env: &mut JNIEnv, posteriors: &JObject, size: i32) -> Result<Option<Vec<f64>>> {
    let raw = env
        .call_static_method(
            BINDINGS,
            "rugatkPosteriorValues",
            "(Ljava/util/List;I)[D",
            &[posteriors.into(), size.into()],
        )?
        .l()?;
    if raw.is_null() {
        return Ok(None);
    }
    let raw = JDoubleArray::from(raw);
    let mut values = vec![0.0; env.get_array_length(&raw)? as usize];
    env.get_double_array_region(raw, 0, &mut values)?;
    Ok(Some(values))
}
fn get(env: &mut JNIEnv, posteriors: &JObject, index: i32) -> Result<f64> {
    env.call_static_method(
        BINDINGS,
        "rugatkGetPosterior",
        "(Ljava/util/List;I)D",
        &[posteriors.into(), index.into()],
    )?
    .d()
}
fn update(env: &mut JNIEnv, counter: &JObject, method: &str, amount: f64) -> Result<f64> {
    env.call_static_method(
        BINDINGS,
        method,
        "(Lorg/apache/commons/lang3/mutable/MutableDouble;D)D",
        &[counter.into(), amount.into()],
    )?
    .d()
}
fn cumulative(
    env: &mut JNIEnv,
    counter: &JObject,
    values: &[f64],
    subtract: bool,
) -> Result<Vec<f64>> {
    env.with_local_frame(5, |env| {
        let raw = env.new_double_array(values.len() as i32)?;
        env.set_double_array_region(&raw, 0, values)?;
        let _ = env.call_static_method(
            BINDINGS,
            "rugatkCumulative",
            "(Lorg/apache/commons/lang3/mutable/MutableDouble;[DZ)[D",
            &[counter.into(), (&raw).into(), subtract.into()],
        )?;
        let mut totals = vec![0.0; values.len()];
        env.get_double_array_region(raw, 0, &mut totals)?;
        Ok(totals)
    })
}
fn restore(env: &mut JNIEnv, method: &'static str, bridge: &str, line: i32) {
    crate::annotation_trace::restore(env, OWNER, method, bridge, false, |_| {
        vec![crate::java_stack_trace::Site::new(
            OWNER,
            method,
            "ThresholdCalculator.java",
            line,
        )]
    });
}
pub struct Counts<'j> {
    pub truePositives: JObject<'j>,
    pub falsePositives: JObject<'j>,
    pub falseNegatives: JObject<'j>,
}

pub fn calculateThresholdBasedOnOptimalFScore(
    env: &mut JNIEnv,
    posteriors: &JObject,
    beta: f64,
    counts: Counts,
    size: i32,
) -> Result<f64> {
    let mut line = 86;
    let result = (|| {
        let mut optimalIndexInclusive = -1;
        let mut optimalFScore = 0.0;
        let mut consider = |n: i32, tp: f64, fp: f64, fn_: f64| {
            let numerator = (1.0 + beta * beta) * tp;
            let f = numerator / (numerator + beta * beta * fn_ + fp);
            if f >= optimalFScore {
                optimalIndexInclusive = n;
                optimalFScore = f;
            }
        };
        if let Some(values) = ordinaryValues(env, posteriors, size)? {
            // ArrayList's get has no user callbacks. Separate scans of the three
            // private MutableDoubles preserve each counter's original operation order.
            let positive = values.iter().map(|&p| complement(p)).collect::<Vec<_>>();
            let tp = cumulative(env, &counts.truePositives, &positive, false)?;
            let fp = cumulative(env, &counts.falsePositives, &values, false)?;
            let fn_ = cumulative(env, &counts.falseNegatives, &positive, true)?;
            for n in 0..values.len() {
                consider(n as i32, tp[n], fp[n], fn_[n]);
            }
        } else {
            // Other List implementations may observe or mutate on every get.
            for n in 0..size {
                line = 87;
                let p = get(env, posteriors, n)?;
                let tp = update(env, &counts.truePositives, "rugatkAdd", complement(p))?;
                line = 88;
                let p = get(env, posteriors, n)?;
                let fp = update(env, &counts.falsePositives, "rugatkAdd", p)?;
                line = 89;
                let p = get(env, posteriors, n)?;
                let fn_ = update(env, &counts.falseNegatives, "rugatkSubtract", complement(p))?;
                consider(n, tp, fp, fn_);
            }
        }
        line = 98;
        if optimalIndexInclusive == -1 {
            Ok(0.0)
        } else if optimalIndexInclusive == size - 1 {
            Ok(1.0)
        } else {
            get(env, posteriors, optimalIndexInclusive)
        }
    })();
    if result.is_err() {
        restore(
            env,
            "calculateThresholdBasedOnOptimalFScore",
            "thresholdOptimal",
            line,
        );
    }
    result
}
pub fn calculateThresholdBasedOnFalseDiscoveryRate(
    env: &mut JNIEnv,
    posteriors: &JObject,
    requestedFPR: f64,
    size: i32,
) -> Result<f64> {
    let mut line = 121;
    let result = (|| {
        let values = ordinaryValues(env, posteriors, size)?;
        let mut cumulativeExpectedFPs = 0.0;
        for i in 0..size {
            line = 121;
            let posterior = match &values {
                Some(v) => v[i as usize],
                None => get(env, posteriors, i)?,
            };
            let expectedFPR = (cumulativeExpectedFPs + posterior) / f64::from(i + 1);
            if expectedFPR > requestedFPR {
                line = 126;
                return if i > 0 {
                    get(env, posteriors, i - 1)
                } else {
                    Ok(0.0)
                };
            }
            cumulativeExpectedFPs += posterior;
        }
        Ok(1.0)
    })();
    if result.is_err() {
        restore(
            env,
            "calculateThresholdBasedOnFalseDiscoveryRate",
            "thresholdFdr",
            line,
        );
    }
    result
}

pub fn relearnThresholdAndClearAcumulatedProbabilities(
    env: &mut JNIEnv,
    strategy: i32,
    calculator: &JObject,
) -> Result<()> {
    use jni::signature::{Primitive, ReturnType};
    const CLASS: &str =
        "org/broadinstitute/hellbender/tools/walkers/mutect/filtering/ThresholdCalculator";
    let mut line = 37;
    let result = (|| {
        let class = env.find_class(CLASS)?;
        let (argument, method) = match strategy {
            1 => return Ok(()),
            2 => {
                line = 41;
                (
                    "maxFalseDiscoveryRate",
                    "calculateThresholdBasedOnFalseDiscoveryRate",
                )
            }
            3 => {
                line = 44;
                ("fScoreBeta", "calculateThresholdBasedOnOptimalFScore")
            }
            _ => {
                line = 47;
                let field=env.get_field_id(&class,"strategy","Lorg/broadinstitute/hellbender/tools/walkers/mutect/filtering/ThresholdCalculator$Strategy;")?;
                let strategy = env
                    .get_field_unchecked(calculator, field, ReturnType::Object)?
                    .l()?;
                let name = jni::objects::JString::from(
                    env.call_static_method(
                        "java/lang/String",
                        "valueOf",
                        "(Ljava/lang/Object;)Ljava/lang/String;",
                        &[(&strategy).into()],
                    )?
                    .l()?,
                );
                let name: String = env.get_string(&name)?.into();
                env.throw_new("org/broadinstitute/hellbender/exceptions/GATKException$ShouldNeverReachHereException",format!("Invalid threshold strategy type: {name}."))?;
                return Err(jni::errors::Error::JavaException);
            }
        };
        let list = env.get_field_id(&class, "errorProbabilities", "Ljava/util/List;")?;
        let list = env
            .get_field_unchecked(calculator, list, ReturnType::Object)?
            .l()?;
        let parameter = env.get_field_id(&class, argument, "D")?;
        let value = env
            .get_field_unchecked(
                calculator,
                parameter,
                ReturnType::Primitive(Primitive::Double),
            )?
            .d()?;
        // These methods enter the ported numerical loop after Java's original
        // argument checks, sort and stream. A failure leaves the previous threshold intact.
        let cutoff = env
            .call_static_method(
                &class,
                method,
                "(Ljava/util/List;D)D",
                &[(&list).into(), value.into()],
            )?
            .d()?;
        let threshold = env.get_field_id(&class, "threshold", "D")?;
        env.set_field_unchecked(calculator, threshold, cutoff.into())
    })();
    if result.is_err() {
        restore(
            env,
            "relearnThresholdAndClearAcumulatedProbabilities",
            "thresholdLearn",
            line,
        );
    }
    result
}
