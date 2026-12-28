//! GATK MathUtils.log10SumLog10 and approximateLog10SumLog10 for scalar PairHMM rows.

#[cfg(feature = "jdk-math")]
use crate::pairhmm::{jdk_math::JdkMath, Log10Mode};
#[cfg(feature = "jdk-math")]
use std::sync::OnceLock;

/// MathUtils.sum(int[]) accumulates in a Java long before its caller narrows the result.
pub fn sum_ints(values: &[i32]) -> i64 {
    values.iter().map(|&value| i64::from(value)).sum()
}

/// Log10 probability of a count vector under a Dirichlet-multinomial model.
#[allow(non_snake_case)]
#[cfg(feature = "htsjdk-jni")]
pub fn dirichletMultinomial(
    env: &mut jni::JNIEnv,
    params: &[f64],
    counts: &[i32],
) -> crate::reference_types::HtsResult<f64> {
    use crate::reference_types::{Failure, HtsResult};
    if params.len() != counts.len() {
        return Err(Failure(3, "java.lang.IllegalArgumentException: The number of dirichlet parameters must match the number of categories".into()));
    }
    let dirichletSum = sum(params);
    let countSum = sum_ints(counts) as i32;
    let log10_e = env
        .call_static_method(
            "java/lang/Math",
            "log10",
            "(D)D",
            &[std::f64::consts::E.into()],
        )?
        .d()?;
    let class = env.find_class("org/apache/commons/math3/special/Gamma")?;
    let class = env.auto_local(class);
    let mut gamma = |x: f64| -> HtsResult<f64> {
        Ok(env
            .call_static_method(&*class, "logGamma", "(D)D", &[x.into()])?
            .d()?)
    };
    let base = gamma(f64::from(countSum.wrapping_add(1)))? + gamma(dirichletSum)?
        - gamma(dirichletSum + f64::from(countSum))?;
    let terms = crate::index_range::IndexRange::new(0, counts.len() as i32)?.try_sum(
        |i| -> HtsResult<f64> {
            let n = i as usize;
            Ok(gamma(f64::from(counts[n]) + params[n])?
                - gamma(params[n])?
                - gamma(f64::from(counts[n].wrapping_add(1)))?)
        },
    )?;
    Ok(logToLog10(base + terms, log10_e))
}

/// LOG10_E is initialized by the pinned release from Math.log10(Math.E).
#[allow(non_snake_case)]
#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
pub(crate) fn logToLog10(ln: f64, log10_e: f64) -> f64 {
    ln * log10_e
}

/// The double-array overload adds in encounter order, starting at positive zero.
#[cfg(any(feature = "htsjdk-jni",feature = "jvm-free"))]
pub(crate) fn sum(values: &[f64]) -> f64 {
    values.iter().fold(0.0, |sum, value| sum + value)
}

/// GATK's Jacobian lookup table and the JVM used to compute its entries.
#[cfg(feature = "jdk-math")]
pub struct Log10Math<'vm> {
    pub(crate) ops: JdkMath<'vm>,
    table: OnceLock<Vec<f64>>,
}

#[cfg(feature = "jdk-math")]
impl<'vm> Log10Math<'vm> {
    pub const fn new(ops: JdkMath<'vm>) -> Self {
        Self {
            ops,
            table: OnceLock::new(),
        }
    }

    pub(super) fn jacobian_correction(&self, delta: f64) -> f64 {
        if delta >= 8.0 {
            return 0.0;
        }
        let table = self.table.get_or_init(|| {
            (0..=80000)
                .map(|i| self.ops.log10(1.0 + self.ops.pow10(-(i as f64) * 0.0001)))
                .collect()
        });
        table[(delta * 10000.0 + 0.5) as usize]
    }

    /// The two-value MathUtils overload used for a biallelic genotype.
    #[allow(non_snake_case)]
    pub(crate) fn approximateLog10SumLog10(&self, a: f64, b: f64) -> f64 {
        let (small, large) = if a > b { (b, a) } else { (a, b) };
        if small == f64::NEG_INFINITY {
            return large;
        }
        let difference = large - small;
        large
            + if difference < 8.0 {
                self.jacobian_correction(difference)
            } else {
                0.0
            }
    }

    pub(super) fn sum(&self, mode: Log10Mode, values: &[f64]) -> f64 {
        let mut largest = 0;
        for i in 1..values.len() {
            if values[i] > values[largest] {
                largest = i;
            }
        }
        let max = values[largest];
        if max == f64::NEG_INFINITY {
            return max;
        }

        let others = values
            .iter()
            .enumerate()
            .filter(|&(i, &v)| i != largest && v != f64::NEG_INFINITY);
        match mode {
            Log10Mode::Exact => {
                let scaled = others.fold(1.0, |sum, (_, v)| sum + self.ops.pow10(v - max));
                max + if scaled != 1.0 {
                    self.ops.log10(scaled)
                } else {
                    0.0
                }
            }
            Log10Mode::Original => {
                others.fold(max, |sum, (_, v)| sum + self.jacobian_correction(sum - v))
            }
        }
    }
}

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[allow(non_snake_case)]
pub(crate) fn binarySearchFindZero(
    f: impl Fn(f64) -> f64,
    mut bottom: f64,
    mut top: f64,
    precision: f64,
) -> Option<f64> {
    let signum = |v: f64| {
        if v == 0.0 || v.is_nan() {
            v
        } else {
            1.0f64.copysign(v)
        }
    };
    while top - bottom > precision {
        let mid = (bottom + top) / 2.0;
        let lo = f(bottom);
        let hi = f(top);
        let middle = f(mid);
        if signum(lo) == signum(hi) {
            return None;
        }
        if signum(lo) == signum(middle) {
            bottom = mid;
        } else {
            top = mid;
        }
    }
    Some((bottom + top) / 2.0)
}

#[cfg(feature = "htsjdk-jni")]
pub(crate) fn square(value: f64) -> f64 {
    value * value
}

#[cfg(feature = "htsjdk-jni")]
pub(crate) struct BinomialMethods<'j> {
    class: jni::objects::JClass<'j>,
    constructor: jni::objects::JMethodID,
    probability: jni::objects::JMethodID,
}

#[cfg(feature = "htsjdk-jni")]
impl<'j> BinomialMethods<'j> {
    /// The same class supplies both IDs and stays reachable for the entire calculation.
    pub(crate) fn resolve(env: &mut jni::JNIEnv<'j>) -> jni::errors::Result<Self> {
        use jni::objects::{JMethodID, WeakRef};
        static FIRST: std::sync::OnceLock<(WeakRef, JMethodID, JMethodID)> =
            std::sync::OnceLock::new();

        let class = env.find_class("org/apache/commons/math3/distribution/BinomialDistribution")?;
        if let Some((owner, constructor, probability)) = FIRST.get() {
            if owner.is_same_object(env, &class)? {
                return Ok(Self {
                    class,
                    constructor: *constructor,
                    probability: *probability,
                });
            }
        }
        let constructor = env.get_method_id(
            &class,
            "<init>",
            "(Lorg/apache/commons/math3/random/RandomGenerator;ID)V",
        )?;
        let probability = env.get_method_id(&class, "probability", "(I)D")?;
        if FIRST.get().is_none() {
            if let Some(owner) = env.new_weak_ref(&class)? {
                let _ = FIRST.set((owner, constructor, probability));
            }
        }
        Ok(Self {
            class,
            constructor,
            probability,
        })
    }
}

/// GATK 4.7.0.0 constructs each distribution with the release implementation and a null RNG.
#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
pub(crate) fn binomialProbability(
    env: &mut jni::JNIEnv,
    methods: &BinomialMethods,
    trials: i32,
    successes: i32,
    probability: f64,
) -> jni::errors::Result<f64> {
    use jni::{
        signature::{Primitive, ReturnType},
        sys::jvalue,
    };
    let args = [
        jvalue {
            l: std::ptr::null_mut(),
        },
        jvalue { i: trials },
        jvalue { d: probability },
    ];
    // SAFETY: resolve obtains both IDs from this exact class with the signatures
    // above. The constructor returns an instance of that class on success.
    let distribution =
        unsafe { env.new_object_unchecked(&methods.class, methods.constructor, &args)? };
    let distribution = env.auto_local(distribution);
    let result = unsafe {
        env.call_method_unchecked(
            &*distribution,
            methods.probability,
            ReturnType::Primitive(Primitive::Double),
            &[jvalue { i: successes }],
        )?
    };
    result.d()
}

/// A single JNI transition for the original Commons Math constructor and
/// probability(int). A new distribution is created for every evaluation.
#[cfg(feature = "htsjdk-jni")]
#[derive(Clone)]
pub(crate) struct BinomialCall {
    adapter: jni::objects::GlobalRef,
    invoke: jni::objects::JStaticMethodID,
    target: jni::objects::GlobalRef,
}

#[cfg(feature = "htsjdk-jni")]
impl BinomialCall {
    pub(crate) fn resolve(env: &mut jni::JNIEnv, adapter: &str) -> jni::errors::Result<Self> {
        use jni::objects::JObject;
        env.with_local_frame(32, |env| {
            let class = env.find_class("org/apache/commons/math3/distribution/BinomialDistribution")?;
            let loader = env.call_method(&class, "getClassLoader", "()Ljava/lang/ClassLoader;", &[])?.l()?;
            let lookup = env.call_static_method("java/lang/invoke/MethodHandles", "publicLookup",
                "()Ljava/lang/invoke/MethodHandles$Lookup;", &[])?.l()?;
            let mut method_type = |s: &str| {
                let desc = env.new_string(s)?;
                env.call_static_method("java/lang/invoke/MethodType", "fromMethodDescriptorString",
                 "(Ljava/lang/String;Ljava/lang/ClassLoader;)Ljava/lang/invoke/MethodType;",
                 &[(&desc).into(), (&loader).into()])?.l()
            };
            let ctor_type = method_type("(Lorg/apache/commons/math3/random/RandomGenerator;ID)V")?;
            let prob_type = method_type("(I)D")?;
            let ctor = env.call_method(&lookup, "findConstructor",
                "(Ljava/lang/Class;Ljava/lang/invoke/MethodType;)Ljava/lang/invoke/MethodHandle;",
                &[(&class).into(),(&ctor_type).into()])?.l()?;
            // GATK passes a null random generator. The remaining inputs are n, p.
            let bound = env.call_method(&ctor, "bindTo",
                "(Ljava/lang/Object;)Ljava/lang/invoke/MethodHandle;", &[(&JObject::null()).into()])?.l()?;
            let name = env.new_string("probability")?;
            let probability = env.call_method(&lookup, "findVirtual",
                "(Ljava/lang/Class;Ljava/lang/String;Ljava/lang/invoke/MethodType;)Ljava/lang/invoke/MethodHandle;",
                &[(&class).into(),(&name).into(),(&prob_type).into()])?.l()?;
            let call = env.call_static_method("java/lang/invoke/MethodHandles", "collectArguments",
                "(Ljava/lang/invoke/MethodHandle;ILjava/lang/invoke/MethodHandle;)Ljava/lang/invoke/MethodHandle;",
                &[(&probability).into(),0.into(),(&bound).into()])?.l()?;
            let owner = env.find_class(adapter)?;
            Ok(Self {
                invoke: env.get_static_method_id(&owner, "invoke", "(Ljava/lang/invoke/MethodHandle;IDI)D")?,
                adapter: env.new_global_ref(owner)?,
                target: env.new_global_ref(call)?,
            })
        })
    }

    #[allow(non_snake_case)]
    pub(crate) fn binomialProbability(
        &self,
        env: &mut jni::JNIEnv,
        trials: i32,
        successes: i32,
        probability: f64,
    ) -> jni::errors::Result<f64> {
        use jni::{
            signature::{Primitive, ReturnType},
            sys::jvalue,
        };
        let args = [
            jvalue {
                l: self.target.as_obj().as_raw(),
            },
            jvalue { i: trials },
            jvalue { d: probability },
            jvalue { i: successes },
        ];
        // SAFETY: resolve retains the exact defining class and method handle,
        // and these arguments match (MethodHandle, int, double, int).
        unsafe {
            env.call_static_method_unchecked(
                &self.adapter,
                self.invoke,
                ReturnType::Primitive(Primitive::Double),
                &args,
            )?
            .d()
        }
    }
}

/// Convert the values used by median(int[]) in input order. Every Java int has
/// an exact f64 representation.
pub fn median_values(values: &[i32], doubles: &mut [f64]) {
    for (double, value) in doubles.iter_mut().zip(values) {
        *double = f64::from(*value);
    }
}

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[allow(non_snake_case)]
pub(crate) fn fastRound(d: f64) -> i32 {
    if d > 0.0 {
        (d + 0.5) as i32
    } else {
        (d - 0.5) as i32
    }
}

#[allow(non_snake_case)]
pub fn isValidLog10Probability(result: f64) -> bool {
    result <= 0.0
}

#[allow(non_snake_case)]
#[cfg(feature = "htsjdk-jni")]
pub fn log10OneMinusPow10(env: &mut jni::JNIEnv, a: f64) -> jni::errors::Result<f64> {
    if a > 0.0 {
        return Ok(f64::NAN);
    }
    if a == 0.0 {
        return Ok(f64::NEG_INFINITY);
    }
    static LOG_10: std::sync::OnceLock<f64> = std::sync::OnceLock::new();
    if LOG_10.get().is_none() {
        let _ = LOG_10.set(crate::natural_log_utils::unary(env, "log", 10.0)?);
    }
    let log10 = *LOG_10.get().expect("initialized log(10)");
    let b = a * log10;
    Ok(crate::natural_log_utils::log1mexp(env, b)? * (1.0 / log10))
}

/// The array and scalar overloads intentionally have different handling of
/// negative infinity. Preserve the first maximum and the input sum order.
#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
mod genotyping {
    use crate::natural_log_utils::unary;
    use jni::{
        errors::{Error, Result},
        JNIEnv,
    };
    pub fn pow10(env: &mut JNIEnv, x: f64) -> Result<f64> {
        env.call_static_method(
            "java/lang/Math",
            "pow",
            "(DD)D",
            &[10.0_f64.into(), x.into()],
        )?
        .d()
    }
    use jni::objects::{AutoLocal, JClass, JStaticMethodID};
    use jni::signature::{Primitive, ReturnType};
    use jni::sys::jvalue;

    /// Keep the scalar choice local to the calling algorithm. The genotype
    /// calculator uses the same x86 math as JVM-free GenotypeGVCFs, while
    /// flow-based readers retain their original JDK bindings.
    pub(crate) type Log10Methods<'j> = Log10Operations<'j, false>;
    pub(crate) type AlleleFrequencyLog10Methods<'j> =
        Log10Operations<'j, { cfg!(target_arch = "x86_64") }>;

    #[cfg(target_arch = "x86_64")]
    pub(crate) fn jdkLog10(x: f64) -> f64 {
        rupicard_jdk::java::lang::math::log10_with_reciprocal(
            x, crate::math_utils_native::reciprocalEstimate,
        )
    }

    /// A retained JDK class and its method IDs belong to one site's JNI frame.
    #[derive(Default)]
    pub(crate) struct Log10Operations<'j, const NATIVE: bool> {
        binding: Option<(AutoLocal<'j, JClass<'j>>, JStaticMethodID)>,
        pow: std::cell::Cell<Option<JStaticMethodID>>,
    }

    impl<'j, const NATIVE: bool> Log10Operations<'j, NATIVE> {
        // The first operation in the allele-frequency loop is log10(n).
        // Resolve pow only if execution actually reaches its first use.
        pub(crate) fn bind(env: &mut JNIEnv<'j>) -> Result<Self> {
            if NATIVE {
                return Ok(Self::default());
            }
            let class = env.find_class("java/lang/Math")?;
            let class = env.auto_local(class);
            let id = env.get_static_method_id(&*class, "log10", "(D)D")?;
            Ok(Self {
                binding: Some((class, id)),
                pow: std::cell::Cell::new(None),
            })
        }

        pub(crate) fn log10(&self, env: &mut JNIEnv, x: f64) -> Result<f64> {
            #[cfg(target_arch = "x86_64")]
            if NATIVE {
                return Ok(jdkLog10(x));
            }
            let Some((class, id)) = &self.binding else {
                return unary(env, "log10", x);
            };
            // SAFETY: bind resolved Math.log10(D)D on this retained class.
            unsafe {
                env.call_static_method_unchecked(
                    &**class,
                    *id,
                    ReturnType::Primitive(Primitive::Double),
                    &[jvalue { d: x }],
                )?.d()
            }
        }

        pub(crate) fn pow10(&self, env: &mut JNIEnv, x: f64) -> Result<f64> {
            if NATIVE {
                use rupicard_core::picard::fingerprint::haplotype_probabilities_using_log_likelihoods::probability_pow10;
                return Ok(probability_pow10(x));
            }
            let Some((class, _)) = &self.binding else {
                return pow10(env, x);
            };
            let id = match self.pow.get() {
                Some(id) => id,
                None => {
                    let id = env.get_static_method_id(&**class, "pow", "(DD)D")?;
                    self.pow.set(Some(id));
                    id
                }
            };
            // SAFETY: the same class owns Math.pow(DD)D; both operands are doubles.
            unsafe {
                env.call_static_method_unchecked(
                    &**class,
                    id,
                    ReturnType::Primitive(Primitive::Double),
                    &[jvalue { d: 10.0 }, jvalue { d: x }],
                )?.d()
            }
        }

        pub(crate) fn log10SumLog10(&self, env: &mut JNIEnv, values: &[f64]) -> Result<f64> {
            if values.is_empty() {
                return Ok(f64::NEG_INFINITY);
            }
            let mut maxIndex = 0;
            for i in 1..values.len() {
                if values[i] > values[maxIndex] {
                    maxIndex = i;
                }
            }
            let max = values[maxIndex];
            if max == f64::NEG_INFINITY {
                return Ok(max);
            }
            let mut sum = 1.0;
            for (i, &x) in values.iter().enumerate() {
                if i != maxIndex && x != f64::NEG_INFINITY {
                    sum += self.pow10(env, x - max)?;
                }
            }
            if sum.is_nan() || sum == f64::INFINITY {
                env.throw_new(
                    "java/lang/IllegalArgumentException",
                    "log10 p: Values must be non-infinite and non-NAN",
                )?;
                return Err(Error::JavaException);
            }
            Ok(max
                + if sum != 1.0 {
                    self.log10(env, sum)?
                } else {
                    0.0
                })
        }
        pub(crate) fn log10SumLog10Pair(&self, env: &mut JNIEnv, a: f64, b: f64) -> Result<f64> {
            let (hi, lo) = if a > b { (a, b) } else { (b, a) };
            let inner = 1.0 + self.pow10(env, lo - hi)?;
            Ok(hi + self.log10(env, inner)?)
        }
        pub(crate) fn normalizeLog10(&self, env: &mut JNIEnv, values: &mut [f64]) -> Result<()> {
            let sum = self.log10SumLog10(env, values)?;
            for x in values {
                *x -= sum;
            }
            Ok(())
        }
    }

    pub fn log10SumLog10(env: &mut JNIEnv, values: &[f64]) -> Result<f64> {
        Log10Methods::default().log10SumLog10(env, values)
    }
    pub fn log10SumLog10Pair(env: &mut JNIEnv, a: f64, b: f64) -> Result<f64> {
        Log10Methods::default().log10SumLog10Pair(env, a, b)
    }
    pub fn log10SumLog10Triple(env: &mut JNIEnv, a: f64, b: f64, c: f64) -> Result<f64> {
        let (hi, first, second) = if a >= b && a >= c {
            (a, b, c)
        } else if b >= c {
            (b, a, c)
        } else {
            (c, a, b)
        };
        let inner = 1.0 + pow10(env, first - hi)? + pow10(env, second - hi)?;
        Ok(hi + unary(env, "log10", inner)?)
    }
    pub fn normalizeLog10(env: &mut JNIEnv, values: &mut [f64]) -> Result<()> {
        Log10Methods::default().normalizeLog10(env, values)
    }
}
#[cfg(feature = "htsjdk-jni")]
pub(crate) use genotyping::{AlleleFrequencyLog10Methods, Log10Methods};
#[cfg(all(feature = "htsjdk-jni", target_arch = "x86_64"))]
pub(crate) use genotyping::jdkLog10;
#[cfg(feature = "htsjdk-jni")]
pub use genotyping::{
    log10SumLog10, log10SumLog10Pair, log10SumLog10Triple, normalizeLog10, pow10,
};

#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
pub fn normalizeSumToOne(
    env: &mut jni::JNIEnv,
    array: &[f64],
) -> crate::reference_types::HtsResult<Vec<f64>> {
    use crate::reference_types::{Failure, HtsResult};
    let total = sum(array);
    if total < 0.0 || total.is_nan() {
        let description = env.with_local_frame(4, |env| -> HtsResult<String> {
            let text: jni::objects::JString = env
                .call_static_method(
                    "java/lang/Double",
                    "toString",
                    "(D)Ljava/lang/String;",
                    &[total.into()],
                )?
                .l()?
                .into();
            let value = env.get_string(&text)?.into();
            Ok(value)
        })?;
        return Err(Failure(3,format!("java.lang.IllegalArgumentException: Values in probability array sum to a negative number {description}")));
    }
    Ok(array.iter().map(|x| x / total).collect())
}

/// Start with function(min), even for an empty interval, as in the original.
#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
pub fn sumArrayFunction(
    min: i32,
    max: i32,
    mut function: impl FnMut(i32) -> crate::reference_types::HtsResult<Vec<f64>>,
) -> crate::reference_types::HtsResult<Vec<f64>> {
    use crate::reference_types::Failure;
    if max < min {
        return Err(Failure(
            3,
            "java.lang.IllegalArgumentException: max must be at least as great as min".into(),
        ));
    }
    let mut result = function(min)?;
    for n in min.wrapping_add(1)..max {
        let values = function(n)?;
        if values.len() != result.len() {
            return Err(Failure(3, "java.lang.IllegalArgumentException: array function returns different sizes for different inputs!".into()));
        }
        for (total, value) in result.iter_mut().zip(values) {
            *total += value;
        }
    }
    Ok(result)
}

/// The first maximum wins, including equal values and an initial NaN.
#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[allow(non_snake_case)]
pub fn maxElementIndex(array: &[f64]) -> crate::failure::HtsResult<usize> {
    if array.is_empty() {
        return Err(crate::failure::Failure(
            3, "java.lang.IllegalArgumentException: array may not be empty".into(),
        ));
    }
    let mut maxI = 0;
    for i in 1..array.len() {
        if array[i] > array[maxI] {
            maxI = i;
        }
    }
    Ok(maxI)
}

#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
pub fn sampleIndicesWithoutReplacement(
    env: &mut jni::JNIEnv,
    n: i32,
    k: i32,
) -> crate::reference_types::HtsResult<Vec<i32>> {
    let random = crate::utils::getRandomDataGenerator(env)?;
    let values = crate::instance_method::invoke!(
        env,
        random,
        "nextPermutation",
        "(II)[I",
        &[n.into(), k.into()]
    )?
    .l()?;
    let values = env.auto_local(jni::objects::JIntArray::from(values));
    let mut result = vec![0; env.get_array_length(&*values)? as usize];
    env.get_int_array_region(&*values, 0, &mut result)?;
    Ok(result)
}

/// MathUtils.maxElementIndex(int[]). Ties retain the first index.
#[allow(non_snake_case)]
pub fn maxElementIndexInt(array: &[i32]) -> usize {
    let mut maxIndex = 0;
    let mut currentMax = i32::MIN;
    for (i, &value) in array.iter().enumerate() {
        if value > currentMax {
            maxIndex = i;
            currentMax = value;
        }
    }
    maxIndex
}

#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
pub fn normalDistribution(
    env: &mut jni::JNIEnv,
    mean: f64,
    sd: f64,
    x: f64,
) -> crate::reference_types::HtsResult<f64> {
    use crate::reference_types::Failure;
    if sd < 0.0 || sd.is_nan() {
        return Err(Failure(3, "java.lang.IllegalArgumentException: sd: Standard deviation of normal must be >= 0".into()));
    }
    if !(mean.is_finite() && sd.is_finite() && x.is_finite()) {
        return Err(Failure(3, "java.lang.IllegalArgumentException: mean, sd, or, x : Normal parameters must be well formatted (non-INF, non-NAN)".into()));
    }
    let arg = -(x - mean) * (x - mean) / (2.0 * sd * sd);
    let exp = env.call_static_method("java/lang/Math", "exp", "(D)D", &[arg.into()])?.d()?;
    Ok(exp / (sd * std::f64::consts::TAU.sqrt()))
}

#[derive(Clone, Default)]
pub struct RunningAverage {
    mean: f64,
    s: f64,
    obs_count: i64,
}

#[allow(non_snake_case)]
impl RunningAverage {
    pub fn add(&mut self, obs: f64) {
        self.obs_count = self.obs_count.wrapping_add(1);
        let old = self.mean;
        self.mean += (obs - self.mean) / self.obs_count as f64;
        self.s += (obs - old) * (obs - self.mean);
    }
    pub fn mean(&self) -> f64 {
        self.mean
    }
    pub fn observationCount(&self) -> i64 {
        self.obs_count
    }
    pub fn var(&self) -> f64 {
        self.s / self.obs_count.wrapping_sub(1) as f64
    }
    pub fn stddev(&self) -> f64 {
        self.var().sqrt()
    }
}

/// MathUtils.median(int[]) uses FastMath.round. The empty array gives
/// NaN and rounds to zero. Collection callers check emptiness separately.
#[cfg(feature = "htsjdk-jni")]
pub fn median(_env: &mut jni::JNIEnv, values: &[i32]) -> jni::errors::Result<i32> {
    let len = values.len();
    match values {
        [] => return Ok(0),
        [only] => return Ok(*only),
        _ => (),
    }
    // Selection mutates its input. Preserve the caller's list and reuse a
    // stack buffer for the usual short per-allele and per-block inputs.
    let mut inline = [0; 16];
    let mut overflow;
    let scratch = if len <= inline.len() {
        inline[..len].copy_from_slice(values);
        &mut inline[..len]
    } else {
        overflow = values.to_vec();
        overflow.as_mut_slice()
    };
    Ok(crate::math_utils_native::roundedIntegerMedian(scratch))
}

#[cfg(feature = "htsjdk-jni")]
pub(crate) fn digamma(
    cache: &mut crate::digamma_cache::DigammaCache,
    math: &mut crate::cluster_math::ClusterMath,
    i: i32,
) -> crate::reference_types::HtsResult<f64> {
    cache.get(math, i)
}
#[allow(non_snake_case)]
pub fn fastBernoulliEntropy(p: f64) -> f64 {
    let product = p * (1.0 - p);
    product * (11.0 + 33.0 * product) / (2.0 + 20.0 * product)
}

/// The lowercase-s overload used on either side of a posterior maximum.
/// Sum the other terms starting at zero, then add one (unlike log10SumLog10).
#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
pub(crate) fn log10sumLog10(
    env: &mut jni::JNIEnv,
    values: &[f64],
) -> crate::reference_types::HtsResult<f64> {
    use crate::{index_range::IndexRange, natural_log_utils::unary, reference_types::Failure};
    if values.len() < 2 {
        return Ok(values.first().copied().unwrap_or(f64::NEG_INFINITY));
    }
    let best = maxElementIndex(values)?;
    let max = values[best];
    if max == f64::NEG_INFINITY {
        return Ok(max);
    }
    let range = IndexRange::new(0, values.len() as i32).map_err(|m| Failure(3, m))?;
    let sum = 1.0
        + range.try_sum(|i| {
            if i as usize == best {
                Ok(0.0)
            } else {
                pow10(env, values[i as usize] - max)
            }
        })?;
    if sum.is_nan() || sum == f64::INFINITY {
        return Err(Failure(
            3,
            "java.lang.IllegalArgumentException: log10p values must be non-infinite and non-NAN"
                .into(),
        ));
    }
    Ok(max + unary(env, "log10", sum)?)
}
