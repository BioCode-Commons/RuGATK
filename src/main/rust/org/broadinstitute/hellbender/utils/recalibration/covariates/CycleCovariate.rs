//! Cycle covariate calculations from GATK 4.7.0.0.
#![allow(non_snake_case)]

pub const CUSHION_FOR_INDELS: i32 = 4;

#[derive(Debug, Clone, Copy)]
pub struct CycleLimit {
    pub maximum: i32,
    pub detected: i32,
}

impl std::fmt::Display for CycleLimit {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "The maximum allowed value for the cycle is {}, but a larger cycle ({}) was detected.  Please use the --maximum-cycle-value argument (when creating the recalibration table in BaseRecalibrator) to increase this value (at the expense of requiring more memory to run)", self.maximum, self.detected)
    }
}

pub struct ReadCycle {
    pub length: i32,
    pub reverse: bool,
    pub second_in_pair: bool,
}
pub struct CycleCovariate {
    pub maximum_cycle_value: i32,
}

impl CycleCovariate {
    pub fn recordValues<E: From<CycleLimit>>(
        &self,
        read: &ReadCycle,
        recordIndelValues: bool,
        mut addCovariate: impl FnMut(i32, i32, i32, i32) -> Result<(), E>,
    ) -> Result<(), E> {
        for i in 0..read.length {
            let substitution = cycleKey(i, read, false, self.maximum_cycle_value)?;
            let indel = if recordIndelValues {
                cycleKey(i, read, true, self.maximum_cycle_value)?
            } else {
                0
            };
            addCovariate(substitution, indel, indel, i)?;
        }
        Ok(())
    }
    pub fn maximumKeyValue(&self) -> i32 {
        (self.maximum_cycle_value << 1).wrapping_add(1)
    }
    /// The Java caller supplies Integer.parseInt or unboxes its Integer argument.
    pub fn keyFromValue(&self, integer: i32) -> Result<i32, CycleLimit> {
        keyFromCycle(integer, self.maximum_cycle_value)
    }
    /// The original JDK formatter selects the locale and decimal digits.
    pub fn formatKey<T>(key: i32, format_decimal: impl FnOnce(i32) -> T) -> T {
        format_decimal(cycleFromKey(key))
    }
}

pub fn cycleKey(
    baseNumber: i32,
    read: &ReadCycle,
    indel: bool,
    maxCycle: i32,
) -> Result<i32, CycleLimit> {
    let order: i32 = if read.second_in_pair { -1 } else { 1 };
    let (first, increment) = if read.reverse {
        (read.length.wrapping_mul(order), -order)
    } else {
        (order, order)
    };
    let cycle = first.wrapping_add(baseNumber.wrapping_mul(increment));
    let last_indel = read.length.wrapping_sub(CUSHION_FOR_INDELS).wrapping_sub(1);
    if indel && (baseNumber < CUSHION_FOR_INDELS || baseNumber > last_indel) {
        Ok(-1)
    } else {
        keyFromCycle(cycle, maxCycle)
    }
}

pub fn cycleFromKey(key: i32) -> i32 {
    let cycle = key >> 1;
    if key & 1 != 0 {
        cycle.wrapping_neg()
    } else {
        cycle
    }
}
pub fn keyFromCycle(cycle: i32, maxCycle: i32) -> Result<i32, CycleLimit> {
    let magnitude = cycle.wrapping_abs();
    if magnitude > maxCycle {
        return Err(CycleLimit {
            maximum: maxCycle,
            detected: magnitude,
        });
    }
    Ok((magnitude << 1).wrapping_add(i32::from(cycle < 0)))
}

impl<T> crate::covariate::Covariate<T> for CycleCovariate {
    const CLASS_NAME: &'static str = stringify!(CycleCovariate);
    type Value = i32;
    type Key = Result<i32, CycleLimit>;
    type Formatted<'a> = String where Self: 'a;

    fn recordValues<R: crate::standard_covariate_list::StandardRead<T>>(
        &self,
        read: &mut R,
        recordIndelValues: bool,
        add: impl FnMut(i32, i32, i32, i32) -> Result<(), R::Error>,
    ) -> Result<(), R::Error> {
        self.recordValues(&read.cycle_inputs()?, recordIndelValues, add)
    }

    fn formatKey(&self, key: i32) -> Self::Formatted<'_> {
        Self::formatKey(key, |n| n.to_string())
    }
    fn keyFromValue(&self, value: &Self::Value) -> Self::Key {
        self.keyFromValue(*value)
    }
    fn maximumKeyValue(&self) -> i32 {
        self.maximumKeyValue()
    }
}
