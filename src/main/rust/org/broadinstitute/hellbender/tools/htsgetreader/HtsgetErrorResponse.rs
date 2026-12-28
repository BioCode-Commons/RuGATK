//! The two optional string fields of a GATK htsget error response.
#![allow(non_snake_case)]

use crate::{
    failure::{Failure, HtsResult},
    htsget_response::{malformed, ResponseJson},
};

#[derive(Default)]
pub struct HtsgetErrorResponse {
    error: Option<String>,
    message: Option<String>,
}

impl HtsgetErrorResponse {
    pub fn getError(&self) -> Option<&str> {
        self.error.as_deref()
    }

    pub fn getMessage(&self) -> Option<&str> {
        self.message.as_deref()
    }

    pub fn parse(raw: &str) -> HtsResult<Self> {
        Self::parseNullable(raw)?.ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))
    }

    pub fn parseNullable(raw: &str) -> HtsResult<Option<Self>> {
        ResponseJson::read(raw, |input, response: &mut Self, name| {
            if name.eq_ignore_ascii_case("error") {
                response.error = input.nullableString()?;
            } else if name.eq_ignore_ascii_case("message") {
                response.message = input.nullableString()?;
            } else {
                return Err(malformed());
            }
            Ok(())
        })
    }
}
