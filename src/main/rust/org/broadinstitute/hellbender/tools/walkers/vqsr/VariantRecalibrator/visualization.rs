//! R script generation for the VQSR model and training plots.
use super::{
    evaluateData, internal, user, Failure, File, HtsResult, Random, VariantDataManager,
    VariantDatum,
};
use crate::{
    annotation_utils_native::formatFourDecimals, gaussian_mixture_model::GaussianMixtureModel,
    r_script_executor::RScriptExecutor, script_executor::ScriptExecutor,
};
use std::io::{BufWriter, Write};
use std::path::Path;

pub(super) fn initialize(disabled: bool) -> HtsResult<Option<RScriptExecutor>> {
    ScriptExecutor::checkIfRunningInGatkLiteDocker(
        "Using rscript-file file requires R, which is not available in the GATK Lite Docker image.",
    ).map_err(RScriptExecutor::messageOnly)?;
    let executor = RScriptExecutor::new();
    if !executor.externalExecutableExists() && !disabled {
        return Err(user("Rscript not found in environment path. Fix executor or run with --dont-run-rscript argument to generate rscript file without running."));
    }
    Ok((!disabled).then_some(executor))
}

pub(super) fn runScript(
    path: &str,
    manager: &VariantDataManager,
    tmp: Option<&Path>,
) -> HtsResult<()> {
    // Both labels and frame identifiers are interpolated by the upstream
    // script. Only execute scripts whose fields are valid R name segments.
    if path.contains(['"', '\\', '\n', '\r']) || manager.annotationKeys.iter().any(|key| {
        !key.chars().all(|c| c.is_alphanumeric() || c == '.' || c == '_')
    }) {
        return Err(Failure(69, "Unsupported path or annotation name for VQSR R execution".into()));
    }
    let mut executor = RScriptExecutor::new();
    executor.addScriptFile(Path::new(path));
    executor.exec(tmp).map_err(RScriptExecutor::messageOnly)?;
    Ok(())
}

pub(super) fn plotTranches(
    executor: &mut RScriptExecutor,
    file: &Path,
    target: f64,
    tmp: Option<&Path>,
) -> HtsResult<()> {
    use rupicard_jdk::java::{io::file::absolute, lang::double};
    executor.addScript("plot_Tranches.R", include_bytes!(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/src/main/resources/org/broadinstitute/hellbender/tools/walkers/vqsr/plot_Tranches.R"
    )));
    executor.addArgs([absolute(file).map_err(user)?, double::toString(target).to_string()]);
    executor.exec(tmp).map_err(RScriptExecutor::messageOnly)?;
    Ok(())
}

const NUM_TO_ADD: usize = 1000;
#[derive(Clone)]
pub(super) struct PlotDatum {
    annotations: Vec<f64>,
    lod: f64,
    training: i32,
    known: i32,
}
impl PlotDatum {
    fn new(d: &VariantDatum, annotations: Vec<f64>) -> Self {
        Self {
            annotations,
            lod: d.lod,
            training: if d.atAntiTrainingSite {
                -1
            } else {
                i32::from(d.atTrainingSite)
            },
            known: if d.isKnown { 1 } else { -1 },
        }
    }
    fn sample(d: &VariantDatum) -> Self {
        Self::new(d, d.annotations.clone())
    }
}

/// Java keeps references to the aggregate training rows after removing them
/// from the evaluation list. Move only their plotting fields before removal.
pub(super) fn beforeDrop(data: &mut [VariantDatum]) -> Vec<(usize, PlotDatum)> {
    data.iter_mut()
        .enumerate()
        .filter(|(_, d)| d.isAggregate)
        .map(|(i, d)| {
            let annotations = std::mem::take(&mut d.annotations);
            (i, PlotDatum::new(d, annotations))
        })
        .collect()
}

fn shuffle<T>(v: &mut [T], rng: &mut Random) -> HtsResult<()> {
    for count in (2..=v.len()).rev() {
        let j = rng
            .nextIntBounded(count as i32)
            .map_err(|_| internal("Invalid shuffle bound"))? as usize;
        v.swap(count - 1, j);
    }
    Ok(())
}

pub(super) struct Projection {
    rows: Vec<PlotDatum>,
    afterTraining: Random,
}
impl Projection {
    /// Resolve the sampled pre-sort indices before tranche and coordinate sorts.
    /// Defer committing the RNG state until the table has been written, so a
    /// failed attempt can retry with the same state as the original engine.
    pub(super) fn prepare(
        data: &[VariantDatum],
        dropped: &[(usize, PlotDatum)],
        positive: &mut [usize],
        negative: &mut [usize],
        rng: &Random,
    ) -> HtsResult<Self> {
        let mut afterTraining = rng.clone();
        shuffle(positive, &mut afterTraining)?;
        shuffle(negative, &mut afterTraining)?;
        let mut rows = Vec::with_capacity(3 * NUM_TO_ADD);
        for &index in positive
            .iter()
            .take(NUM_TO_ADD)
            .chain(negative.iter().take(NUM_TO_ADD))
        {
            let n = dropped.partition_point(|(row, _)| *row < index);
            if let Some((_, datum)) = dropped.get(n).filter(|(row, _)| *row == index) {
                rows.push(datum.clone());
            } else {
                rows.push(PlotDatum::sample(&data[index - n]));
            }
        }
        Ok(Self {
            rows,
            afterTraining,
        })
    }
    fn getRandomDataForPlotting(
        mut self,
        data: &[VariantDatum],
        rng: &mut Random,
    ) -> HtsResult<Vec<PlotDatum>> {
        *rng = self.afterTraining;
        let mut evaluation: Vec<_> = data
            .iter()
            .filter(|d| !d.failingSTDThreshold && !d.atTrainingSite && !d.atAntiTrainingSite)
            .collect();
        shuffle(&mut evaluation, rng)?;
        self.rows.extend(
            evaluation
                .into_iter()
                .take(NUM_TO_ADD)
                .map(PlotDatum::sample),
        );
        shuffle(&mut self.rows, rng)?;
        Ok(self.rows)
    }
    pub(super) fn createVisualizationScript(
        self,
        path: &str,
        m: &VariantDataManager,
        good: &mut GaussianMixtureModel,
        bad: &mut GaussianMixtureModel,
        rng: &mut Random,
    ) -> HtsResult<()> {
        let rows = self.getRandomDataForPlotting(&m.data, rng)?;
        use rupicard_jdk::java::io::file::{absolute, file_name};
        let path = file_name(path);
        let mut out = BufWriter::new(File::create(&path).map_err(|e| {
            let full = absolute(std::path::Path::new(&path)).unwrap_or_else(|_| path.clone());
            let message = e.to_string();
            let reason = message.split(" (os error ").next().unwrap_or(&message);
            user(format!(
                "Couldn't write file {full} because exception {path} ({reason})"
            ))
        })?);
        out.write_all(b"library(ggplot2)\nlibrary(tools)\nlibrary(grid)\nvp.layout <- function(x, y) viewport(layout.pos.row=x, layout.pos.col=y)\narrange <- function(..., nrow=NULL, ncol=NULL, as.table=FALSE) {\ndots <- list(...)\nn <- length(dots)\nif(is.null(nrow) & is.null(ncol)) { nrow = floor(n/2) ; ncol = ceiling(n/nrow)}\nif(is.null(nrow)) { nrow = ceiling(n/ncol)}\nif(is.null(ncol)) { ncol = ceiling(n/nrow)}\ngrid.newpage()\npushViewport(viewport(layout=grid.layout(nrow,ncol) ) )\nii.p <- 1\nfor(ii.row in seq(1, nrow)){\nii.table.row <- ii.row \nif(as.table) {ii.table.row <- nrow - ii.table.row + 1}\nfor(ii.col in seq(1, ncol)){\nii.table <- ii.p\nif(ii.p > n) break\nprint(dots[[ii.table]], vp=vp.layout(ii.table.row, ii.col))\nii.p <- ii.p + 1\n}\n}\n}\n").map_err(internal)?;
        writeln!(out, "outputPDF <- \"{path}.pdf\"\npdf(outputPDF)").map_err(internal)?;
        for i in 0..m.annotationKeys.len() {
            for j in i + 1..m.annotationKeys.len() {
                let mut surface = grid(&rows, i, j)?;
                evaluateData(&mut surface, good, false, rng)?;
                evaluateData(&mut surface, bad, true, rng)?;
                writePair(&mut out, m, i, j, &surface, &rows).map_err(internal)?;
            }
        }
        out.write_all(b"dev.off()\nif (exists(\"compactPDF\")) {\ncompactPDF(outputPDF)\n}\n")
            .and_then(|_| out.flush())
            .map_err(internal)
    }
}

/// Use repeated additions including the right endpoint when attained; they
/// do not in general yield the same grid as scaling integer step indices.
fn axis(rows: &[PlotDatum], index: usize) -> HtsResult<Vec<f64>> {
    let (mut min, mut max) = (100.0, -100.0);
    for row in rows {
        let x = row.annotations[index];
        if x.is_nan() {
            return Ok(Vec::new());
        }
        if x < min || (x == 0. && min == 0. && x.is_sign_negative()) {
            min = x;
        }
        if x > max || (x == 0. && max == 0. && x.is_sign_positive()) {
            max = x;
        }
    }
    let delta = (max - min) / 60.;
    let mut values = Vec::with_capacity(61);
    let mut x = min;
    while x <= max {
        values.push(x);
        if x + delta == x {
            return Err(Failure(
                69,
                "VQSR projection grid cannot advance for this annotation range".into(),
            ));
        }
        x += delta;
    }
    Ok(values)
}

fn grid(rows: &[PlotDatum], i: usize, j: usize) -> HtsResult<Vec<VariantDatum>> {
    let xs = axis(rows, i)?;
    if xs.is_empty() {
        return Ok(Vec::new());
    }
    let ys = axis(rows, j)?;
    let n = rows[0].annotations.len();
    let mut result = Vec::with_capacity(xs.len() * ys.len());
    for x in xs {
        for &y in &ys {
            let mut d = VariantDatum {
                annotations: vec![0.; n],
                isNull: vec![true; n],
                ..Default::default()
            };
            d.annotations[i] = x;
            d.annotations[j] = y;
            d.isNull[i] = false;
            d.isNull[j] = false;
            result.push(d);
        }
    }
    Ok(result)
}

fn writePair(
    out: &mut impl Write,
    m: &VariantDataManager,
    i: usize,
    j: usize,
    surface: &[VariantDatum],
    rows: &[PlotDatum],
) -> std::io::Result<()> {
    let denormalizeDatum =
        |a: &[f64], k: usize| formatFourDecimals(a[k] * m.varianceVector[k] + m.meanVector[k]);
    out.write_all(b"surface <- c(")?;
    for d in surface {
        write!(
            out,
            "{}, {}, {}, ",
            denormalizeDatum(&d.annotations, i),
            denormalizeDatum(&d.annotations, j),
            formatFourDecimals(d.lod.clamp(-4., 4.))
        )?;
    }
    out.write_all(b"NA,NA,NA)\ns <- matrix(surface,ncol=3,byrow=T)\ndata <- c(")?;
    for d in rows {
        write!(
            out,
            "{}, {}, {}, {}, {},",
            denormalizeDatum(&d.annotations, i),
            denormalizeDatum(&d.annotations, j),
            if d.lod < 0. { "-1.0000" } else { "1.0000" },
            d.training,
            d.known
        )?;
    }
    out.write_all(b"NA,NA,NA,NA,1)\nd <- matrix(data,ncol=5,byrow=T)\n")?;
    let x = &m.annotationKeys[i];
    let y = &m.annotationKeys[j];
    let surfaceFrame = format!("sf.{x}.{y}");
    let dataFrame = format!("df.{x}.{y}");
    writeln!(out,"{surfaceFrame} <- data.frame(x=s[,1], y=s[,2], lod=s[,3])\n{dataFrame} <- data.frame(x=d[,1], y=d[,2], retained=d[,3], training=d[,4], novelty=d[,5])\ndummyData <- {dataFrame}[1,]\ndummyData$x <- NaN\ndummyData$y <- NaN\np <- ggplot(data={surfaceFrame}, aes(x=x, y=y)) +theme(panel.background = element_rect(fill = \"white\"), panel.grid.minor = element_line(colour = \"white\"), panel.grid.major = element_line(colour = \"white\"))\np1 = p +ggtitle(\"model PDF\") + labs(x=\"{x}\", y=\"{y}\") + geom_tile(aes(fill = lod)) + scale_fill_gradient(high=\"green\", low=\"red\", space=\"Lab\")\np <- qplot(x,y,data={dataFrame}, color=retained, alpha=I(1/7),legend=FALSE) +theme(panel.background = element_rect(fill = \"white\"), panel.grid.minor = element_line(colour = \"white\"), panel.grid.major = element_line(colour = \"white\"))\nq <- geom_point(aes(x=x,y=y,color=retained),data=dummyData, alpha=1.0, na.rm=TRUE)\np2 = p + q + labs(x=\"{x}\", y=\"{y}\") + scale_colour_gradient(name=\"outcome\", high=\"black\", low=\"red\",breaks=c(-1,1),guide=\"legend\",labels=c(\"filtered\",\"retained\"))\np <- qplot(x,y,data={dataFrame}[{dataFrame}$training != 0,], color=training, alpha=I(1/7)) +theme(panel.background = element_rect(fill = \"white\"), panel.grid.minor = element_line(colour = \"white\"), panel.grid.major = element_line(colour = \"white\"))\nq <- geom_point(aes(x=x,y=y,color=training),data=dummyData, alpha=1.0, na.rm=TRUE)\np3 = p + q + labs(x=\"{x}\", y=\"{y}\") + scale_colour_gradient(high=\"green\", low=\"purple\",breaks=c(-1,1),guide=\"legend\", labels=c(\"neg\", \"pos\"))\np <- qplot(x,y,data={dataFrame}, color=novelty, alpha=I(1/7)) +theme(panel.background = element_rect(fill = \"white\"), panel.grid.minor = element_line(colour = \"white\"), panel.grid.major = element_line(colour = \"white\"))\nq <- geom_point(aes(x=x,y=y,color=novelty),data=dummyData, alpha=1.0, na.rm=TRUE)\np4 = p + q + labs(x=\"{x}\", y=\"{y}\") + scale_colour_gradient(name=\"novelty\", high=\"blue\", low=\"red\",breaks=c(-1,1),guide=\"legend\", labels=c(\"novel\",\"known\"))\narrange(p1, p2, p3, p4, ncol=2)")
}
