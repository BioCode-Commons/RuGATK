//! Compact single-shard state storage. Reconstitution intentionally uses
//! ActivityProfileState's constructor: originalActiveProb is not serialized.
#![allow(non_snake_case)]
use crate::{
    activity_profile_state::{ActivityProfileState as State, Type},
    failure::{Failure, HtsResult},
    multi_interval_shard::MultiIntervalShard,
    simple_interval::SimpleInterval,
};
pub struct ActivityProfileStateRange {
    interval: SimpleInterval,
    activeProb: Vec<f64>,
    resultState: Vec<Type>,
    resultValue: Vec<f64>,
}
fn validate(ok: bool, message: &str) -> HtsResult<()> {
    if ok {
        Ok(())
    } else {
        Err(Failure(
            3,
            format!("java.lang.IllegalStateException: {message}"),
        ))
    }
}
impl ActivityProfileStateRange {
    pub fn new<S: MultiIntervalShard>(
        shard: &S,
        activityProfileStateIterator: impl IntoIterator<Item = HtsResult<State>>,
    ) -> HtsResult<Self> {
        let interval = match shard.getIntervals() {
            [i] => i,
            [] => return Err(Failure(3, "java.util.NoSuchElementException".into())),
            all => {
                let examples = all
                    .iter()
                    .take(5)
                    .map(ToString::to_string)
                    .collect::<Vec<_>>()
                    .join(", ");
                let suffix = if all.len() > 5 { ", ..." } else { "" };
                return Err(Failure(3,format!("java.lang.IllegalArgumentException: expected one element but was: <{examples}{suffix}>")));
            }
        };
        Self::fromInterval(interval, activityProfileStateIterator)
    }
    pub(crate) fn fromInterval(
        interval: &SimpleInterval,
        activityProfileStateIterator: impl IntoIterator<Item = HtsResult<State>>,
    ) -> HtsResult<Self> {
        let size = interval.size() as usize;
        let mut range = Self {
            interval: interval.clone(),
            activeProb: Vec::with_capacity(size),
            resultState: Vec::with_capacity(size),
            resultValue: Vec::with_capacity(size),
        };
        let mut prev: Option<State> = None;
        for state in activityProfileStateIterator {
            let next = state?;
            if let Some(previous) = prev.as_ref() {
                validate(
                    next.getLoc().getContig() == previous.getLoc().getContig(),
                    "Contigs differ",
                )?;
                validate(
                    next.getLoc().getStart() == previous.getLoc().getStart().wrapping_add(1),
                    "Out of order",
                )?;
            }
            if range.activeProb.len() >= size {
                return Err(Failure(3,format!("java.lang.ArrayIndexOutOfBoundsException: Index {size} out of bounds for length {size}")));
            }
            range.activeProb.push(next.isActiveProb());
            range.resultState.push(next.getResultState());
            range
                .resultValue
                .push(next.getResultValue().unwrap_or(f64::NEG_INFINITY));
            prev = Some(next);
        }
        validate(range.activeProb.len() == size, "Size is wrong")?;
        Ok(range)
    }
    pub fn getContig(&self) -> &str {
        self.interval.getContig()
    }
    fn into_states(self) -> impl Iterator<Item = HtsResult<State>> {
        let interval = self.interval;
        self.activeProb
            .into_iter()
            .zip(self.resultState)
            .zip(self.resultValue)
            .enumerate()
            .map(move |(i, ((probability, kind), value))| {
                let pos = interval.getStart().wrapping_add(i as i32);
                let loc = SimpleInterval::new(Some(interval.getContig()), pos, pos)
                    .map_err(|e| Failure(3, e.to_string()))?;
                State::withResult(
                    loc,
                    probability,
                    kind,
                    (value != f64::NEG_INFINITY).then_some(value),
                )
            })
    }
    pub fn toIteratorActivityProfileState(
        it: impl IntoIterator<Item = Self>,
    ) -> impl Iterator<Item = HtsResult<State>> {
        it.into_iter().flat_map(Self::into_states)
    }
}
