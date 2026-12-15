//! Settings for a target coverage or fraction of the input reads.
#![allow(non_snake_case)]
use crate::{
    downsample_type::DownsampleType,
    reference_types::{Failure, HtsResult},
};
use jni::{
    objects::{JObject, JString},
    JNIEnv,
};
#[derive(Clone, Copy, Debug)]
pub struct DownsamplingMethod {
    pub r#type: DownsampleType,
    pub toCoverage: Option<i32>,
    pub toFraction: Option<f64>,
}
impl DownsamplingMethod {
    pub const DEFAULT_DOWNSAMPLING_TYPE: DownsampleType = DownsampleType::BY_SAMPLE;
    pub const NONE: Self = Self {
        r#type: DownsampleType::NONE,
        toCoverage: None,
        toFraction: None,
    };
    pub fn new(
        r#type: Option<DownsampleType>,
        toCoverage: Option<i32>,
        toFraction: Option<f64>,
    ) -> HtsResult<Self> {
        let kind = r#type.unwrap_or(Self::DEFAULT_DOWNSAMPLING_TYPE);
        let method = if kind == DownsampleType::NONE {
            Self::NONE
        } else {
            Self {
                r#type: kind,
                toCoverage,
                toFraction,
            }
        };
        method.validate()?;
        Ok(method)
    }
    fn validate(&self) -> HtsResult<()> {
        let message = match (self.toCoverage, self.toFraction) {
            (None, None) if self.r#type != DownsampleType::NONE => {
                "Must specify either toFraction or toCoverage when downsampling."
            }
            (Some(_), Some(_)) => {
                "Downsampling coverage and fraction are both specified. Please choose only one."
            }
            (Some(n), _) if n <= 0 => "toCoverage must be > 0 when downsampling to coverage",
            (_, Some(x)) if !x.is_nan() && !(0.0..=1.0).contains(&x) => {
                "toFraction must be >= 0.0 and <= 1.0 when downsampling to a fraction of reads"
            }
            _ => return Ok(()),
        };
        Err(Failure(2, message.into()))
    }
    pub fn toString(&self, env: &mut JNIEnv) -> HtsResult<String> {
        self.validate()?;
        if self.r#type == DownsampleType::NONE {
            return Ok("Downsampling Settings: No downsampling".into());
        }
        env.with_local_frame(8, |env| {
            let (format, number) = if let Some(n) = self.toCoverage {
                (
                    "Target Coverage: %d",
                    env.new_object("java/lang/Integer", "(I)V", &[n.into()])?,
                )
            } else {
                (
                    "Target Fraction: %.2f",
                    env.new_object(
                        "java/lang/Double",
                        "(D)V",
                        &[self.toFraction.expect("validated fraction").into()],
                    )?,
                )
            };
            let fmt = env.new_string(format!(
                "Downsampling Settings: Method: {:?}, {format}",
                self.r#type
            ))?;
            let args = env.new_object_array(1, "java/lang/Object", JObject::null())?;
            env.set_object_array_element(&args, 0, number)?;
            let text = env
                .call_static_method(
                    "java/lang/String",
                    "format",
                    "(Ljava/lang/String;[Ljava/lang/Object;)Ljava/lang/String;",
                    &[(&fmt).into(), (&args).into()],
                )?
                .l()?;
            let result = env.get_string(&JString::from(text))?.into();
            Ok(result)
        })
    }
}
