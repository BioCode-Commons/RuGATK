//! Exit status and diagnostic shared by native and transitional readers.
#[derive(Debug)]
pub struct DetailedFailure(pub u8, pub String, pub Option<String>);
pub type Failure = DetailedFailure;
#[allow(non_snake_case)]
pub fn Failure(code: u8, message: String) -> Failure {
    DetailedFailure(code, message, None)
}

pub(crate) type HtsResult<T> = std::result::Result<T, Failure>;

impl std::fmt::Display for Failure {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        f.write_str(&self.1)
    }
}
impl std::error::Error for Failure {}

impl From<String> for Failure {
    fn from(message: String) -> Self {
        Failure(1, message)
    }
}
impl From<&str> for Failure {
    fn from(message: &str) -> Self {
        Failure(1, message.to_owned())
    }
}
