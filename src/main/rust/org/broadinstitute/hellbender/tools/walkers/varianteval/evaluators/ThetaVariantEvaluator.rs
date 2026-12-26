//! Keep Java's float compound assignments in the harmonic and pairwise sums.
use super::*;
use crate::annotation_utils_native::formatDecimals;
pub(super) const ANALYSIS: super::analysis::Analysis = super::analysis::Analysis {
    name: "",
    description: "Computes different estimates of theta based on variant sites and genotypes",
    fields: super::analysis::Fields::DataPoints(&[
        super::data_point::DataPoint::new("avgHet", "%.8f", "Average heterozygosity at variant sites; note that missing genotypes are ignored when computing this value"),
        super::data_point::DataPoint::new("avgAvgDiffs", "%.8f", "Average pairwise differences at aligned sequences; averaged over both number of sequeneces and number of variant sites; note that missing genotypes are ignored when computing this value"),
        super::data_point::DataPoint::new("totalHet", "%.8f", "Sum of heterozygosity over all variant sites; divide this by total target to get estimate of per base theta"),
        super::data_point::DataPoint::new("totalAvgDiffs", "%.8f", "Sum of pairwise diffs over all variant sites; divide this by total target to get estimate of per base theta"),
        super::data_point::DataPoint::new("thetaRegionNumSites", "%.8f", "Theta for entire region estimated based on number of segregating sites; divide ths by total target to get estimate of per base theta"),
    ]),
};
#[derive(Default)]
pub(super) struct ThetaVariantEvaluator {
    totalHet: f64,
    totalAvgDiffs: f64,
    thetaRegionNumSites: f64,
    numSites: f64,
}
impl ThetaVariantEvaluator {
    pub fn update1(&mut self, vc: &VC) -> HtsResult<()> {
        if !vc.isSNP() {
            return Ok(());
        }
        let (mut hets, mut genos, mut individuals) = (0i32, 0i32, 0i32);
        let mut counts = Vec::<(String, i32)>::new();
        for g in vc.getGenotypes().iterator().map_err(user)? {
            individuals += 1;
            if g.isNoCall() {
                continue;
            }
            genos += 1;
            hets += i32::from(g.isHet());
            for allele in g.getAlleles().iter().filter(|a| a.isCalled()) {
                let key = allele.to_string();
                if let Some((_, n)) = counts.iter_mut().find(|(k, _)| *k == key) {
                    *n += 1;
                } else {
                    counts.push((key, 1));
                }
            }
        }
        if genos == 0 {
            return Ok(());
        }
        self.numSites += 1.;
        self.totalHet += f64::from(hets) / f64::from(genos);
        let mut harmonic = 0f32;
        for i in 1..=individuals {
            harmonic = (f64::from(harmonic) + 1.0 / f64::from(i)) as f32;
        }
        self.thetaRegionNumSites += 1.0 / f64::from(harmonic);
        // SNP allele strings are ASCII. Iterate the initial 16 ConcurrentHashMap
        // buckets in ascending order, retaining insertion order within each bucket.
        counts.sort_by_key(|(name, _)| {
            let h = name
                .bytes()
                .fold(0u32, |s, b| s.wrapping_mul(31).wrapping_add(u32::from(b)));
            (h ^ (h >> 16)) & 15
        });
        let (mut pairwise, mut diffs) = (0f32, 0i32);
        for (left, x) in &counts {
            for (right, y) in &counts {
                match left.cmp(right) {
                    std::cmp::Ordering::Less => (),
                    std::cmp::Ordering::Equal => {
                        pairwise =
                            (f64::from(pairwise) + 0.5 * f64::from(x.wrapping_mul(x - 1))) as f32
                    }
                    std::cmp::Ordering::Greater => {
                        let n = x.wrapping_mul(*y);
                        pairwise += n as f32;
                        diffs = diffs.wrapping_add(n);
                    }
                }
            }
        }
        if pairwise > 0.0 {
            self.totalAvgDiffs += f64::from(diffs as f32 / pairwise);
        }
        Ok(())
    }
    pub fn finalizeEvaluation(&self) -> Vec<String> {
        let n = self.numSites.max(1.);
        [
            self.totalHet / n,
            self.totalAvgDiffs / n,
            self.totalHet,
            self.totalAvgDiffs,
            self.thetaRegionNumSites,
        ]
        .map(formatDecimals::<8>)
        .to_vec()
    }
}
