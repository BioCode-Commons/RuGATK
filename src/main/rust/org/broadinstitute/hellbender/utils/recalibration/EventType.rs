//! GATK BQSR event types in their Java declaration order.
#![allow(non_snake_case, non_camel_case_types)]

#[derive(Debug, Clone, Copy, Eq, PartialEq)]
#[repr(i32)]
pub enum EventType {
    BASE_SUBSTITUTION,
    BASE_INSERTION,
    BASE_DELETION,
}

impl EventType {
    const VALUES: [Self; 3] = [
        Self::BASE_SUBSTITUTION,
        Self::BASE_INSERTION,
        Self::BASE_DELETION,
    ];

    /// The error value is the invalid Java array index.
    pub fn eventFrom(index: i32) -> Result<Self, i32> {
        Self::VALUES.get(index as usize).copied().ok_or(index)
    }

    pub fn eventFromRepresentation(representation: Option<&str>) -> Result<Self, String> {
        Self::VALUES
            .into_iter()
            .find(|event| Some(event.toString()) == representation)
            .ok_or_else(|| format!("Event {} does not exist.", representation.unwrap_or("null")))
    }

    pub fn toString(self) -> &'static str {
        match self {
            Self::BASE_SUBSTITUTION => "M",
            Self::BASE_INSERTION => "I",
            Self::BASE_DELETION => "D",
        }
    }

    pub fn prettyPrint(self) -> &'static str {
        match self {
            Self::BASE_SUBSTITUTION => "Base Substitution",
            Self::BASE_INSERTION => "Base Insertion",
            Self::BASE_DELETION => "Base Deletion",
        }
    }
}
