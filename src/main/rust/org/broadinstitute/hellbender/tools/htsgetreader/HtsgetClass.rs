//! htsget data classes. The Java identifiers and Jackson property names agree.

// Keep the GATK declaring class in Enum.valueOf errors. HTSJDK declares
// separate enums with the same spellings in a different package.
macro_rules! htsget_enum {
    ($kind:ident { $($value:ident),+ $(,)? }) => {
        #[allow(non_camel_case_types)]
        #[derive(Clone, Copy, Debug, Eq, Hash, Ord, PartialEq, PartialOrd)]
        #[repr(i32)]
        pub enum $kind {
            $($value),+
        }

        #[allow(non_snake_case)]
        impl $kind {
            pub const fn values() -> &'static [Self] {
                &[$(Self::$value),+]
            }

            pub const fn ordinal(self) -> i32 {
                self as i32
            }

            pub const fn name(self) -> &'static str {
                match self {
                    $(Self::$value => stringify!($value)),+
                }
            }

            pub const fn toString(self) -> &'static str {
                self.name()
            }

            pub const fn compareTo(&self, other: &Self) -> i32 {
                self.ordinal() - other.ordinal()
            }

            pub fn valueOf(name: &str) -> Result<Self, $crate::failure::Failure> {
                match name {
                    $(stringify!($value) => Ok(Self::$value),)+
                    _ => Err($crate::failure::Failure(3, format!(
                        "java.lang.IllegalArgumentException: No enum constant org.broadinstitute.hellbender.tools.htsgetreader.{}.{}",
                        stringify!($kind), name
                    ))),
                }
            }

            pub fn valueOfNullable(name: Option<&str>) -> Result<Self, $crate::failure::Failure> {
                match name {
                    Some(name) => Self::valueOf(name),
                    None => Err($crate::failure::Failure(
                        3, "java.lang.NullPointerException: Name is null".into(),
                    )),
                }
            }
        }

        impl std::fmt::Display for $kind {
            fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
                f.write_str(self.name())
            }
        }

        impl std::str::FromStr for $kind {
            type Err = $crate::failure::Failure;

            fn from_str(name: &str) -> Result<Self, Self::Err> {
                Self::valueOf(name)
            }
        }
    };
}
pub(super) use htsget_enum;

htsget_enum!(HtsgetClass { body, header });
