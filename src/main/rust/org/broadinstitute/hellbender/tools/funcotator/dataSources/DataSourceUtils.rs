//! Local GENCODE configuration and optional sources for variant annotation.
use super::{
    unsupported, user,
    variant::{
        cosmic::Config as CosmicConfig, factory::Source, locatable::Config as LocatableConfig,
        vcf_source::Config as VcfConfig,
        xsv::Config as XsvConfig,
    },
    HtsResult,
};
use ruhtsjdk::htsjdk::io::{HtsPath, IOPath};
use std::{
    collections::BTreeMap,
    fs,
    path::{Path, PathBuf},
};

pub(crate) const DATA_SOURCES_BUCKET_PATH: &str = "gs://gcp-public-data--broad-references/funcotator/";
pub(crate) const DATA_SOURCES_NAME_PREFIX: &str = "funcotator_dataSources";
pub(crate) const DS_SOMATIC_NAME_MODIFIER: &str = "s";
pub(crate) const DS_GERMLINE_NAME_MODIFIER: &str = "g";
pub(crate) const DS_EXTENSION: &str = ".tar.gz";
pub(crate) const DS_CHECKSUM_EXTENSION: &str = ".sha256";

pub(crate) fn getDataSourceMaxVersionString(reference: u8) -> String {
    format!("v1.8.hg{reference}.20230908")
}

pub(super) fn getAndValidateDataSourcesFromPaths(
    version: &str,
    roots: &[&str],
) -> HtsResult<(PathBuf, String)> {
    getGencodeSource(version, roots, false).map(|s| (s.gtf, format!("Gencode_{}_", s.version)))
}
pub(super) struct GencodeSource {
    pub gtf: PathBuf,
    pub fasta: PathBuf,
    pub version: String,
    pub assembly: String,
    pub tables: Vec<Source>,
}
pub(super) fn getGencodeSource(
    version: &str,
    roots: &[&str],
    variant: bool,
) -> HtsResult<GencodeSource> {
    let mut tables = Vec::new();
    let mut names = std::collections::BTreeSet::new();
    let mut found = None;
    for root in roots {
        let p = Path::new(root);
        if !p.is_dir() {
            let path = HtsPath::new(root).map_err(user)?;
            return Err(user(format!(
                "ERROR: Given data source path is not a valid directory: {}",
                path.getURIString()
            )));
        }
        for directory in fs::read_dir(p).map_err(user)? {
            let parent = directory.map_err(user)?.path().join(version);
            if !parent.is_dir() {
                continue;
            }
            for item in fs::read_dir(&parent).map_err(user)? {
                let file = item.map_err(user)?.path();
                if file.extension().and_then(|s| s.to_str()) != Some("config") {
                    continue;
                }
                let contents = fs::read_to_string(&file).map_err(user)?;
                let mut properties = BTreeMap::new();
                for line in contents
                    .lines()
                    .map(str::trim)
                    .filter(|x| !x.is_empty() && !x.starts_with(['#', '!']))
                {
                    let Some((k, v)) = line.split_once(['=', ':']) else {
                        return Err(unsupported("unrecognized data source property"));
                    };
                    properties.insert(k.trim(), v.trim());
                }
                if variant && properties.get("type") == Some(&"cosmic") {
                    if !names.insert("Cosmic".to_owned()) {
                        return Err(super::variant::unsupported("duplicate data source name"));
                    }
                    tables.push(Source::Cosmic(createCosmicDataSource(&parent, &properties)?));
                    continue;
                }
                if variant && properties.get("type") == Some(&"locatableXSV") {
                    let config =
                        createLocatableXsvDataSource(&parent, &properties, contents.as_bytes())?;
                    if !names.insert(config.name.clone()) || config.name == "Gencode" {
                        return Err(super::variant::unsupported("duplicate data source name"));
                    }
                    tables.push(Source::Locatable(config));
                    continue;
                }
                if variant && properties.get("type") == Some(&"simpleXSV") {
                    let config = createSimpleXsvDataSource(&parent, &properties)?;
                    if !names.insert(config.name.clone()) || config.name == "Gencode" {
                        return Err(super::variant::unsupported("duplicate data source name"));
                    }
                    tables.push(Source::Xsv(config));
                    continue;
                }
                if variant && properties.get("type") == Some(&"vcf") {
                    let config = createVcfDataSource(&parent, &properties)?;
                    if !names.insert(config.name.clone()) || config.name == "Gencode" {
                        return Err(super::variant::unsupported("duplicate data source name"));
                    }
                    tables.push(Source::Vcf(config));
                    continue;
                }
                if variant && properties.get("type") != Some(&"gencode") {
                    return Err(super::variant::unsupported(
                        "expected GENCODE, local COSMIC, gene-keyed simpleXSV, indexed locatableXSV or indexed VCF",
                    ));
                }
                if properties.get("type") != Some(&"gencode") {
                    return Err(unsupported(
                        "segment annotation requires a local GENCODE-only data source",
                    ));
                }
                if found.is_some() {
                    return Err(user("Bad input: Attempting to funcotate segments with more than one GENCODE datasource.  This is currently not supported.  Please post to the forum if you would like to see support for this."));
                }
                for key in [
                    "name",
                    "version",
                    "src_file",
                    "origin_location",
                    "preprocessing_script",
                    "gencode_fasta_path",
                    "ncbi_build_version",
                ] {
                    if !properties.contains_key(key) {
                        return Err(unsupported("incomplete GENCODE configuration"));
                    }
                }
                if properties["name"] != "Gencode"
                    || !matches!(properties["version"], "19" | "27" | "28")
                {
                    return Err(unsupported("unrecognized GENCODE field aliases"));
                }
                let gtf = parent.join(properties["src_file"]);
                let fasta = parent.join(properties["gencode_fasta_path"]);
                if !fasta.is_file() || !gtf.is_file() || !gtf.to_string_lossy().ends_with(".gtf") {
                    return Err(unsupported(
                        "expected uncompressed local GENCODE GTF and transcript FASTA",
                    ));
                }
                found = Some(GencodeSource {
                    gtf,
                    fasta,
                    version: properties["version"].to_owned(),
                    assembly: properties["ncbi_build_version"].to_owned(),
                    tables: Vec::new(),
                });
            }
        }
    }
    let mut result = found.ok_or_else(|| {
        user(format!(
            "ERROR: Could not find any data sources for given reference: {version}"
        ))
    })?;
    result.tables = tables;
    Ok(result)
}

fn createCosmicDataSource(parent: &Path, properties: &BTreeMap<&str, &str>) -> HtsResult<CosmicConfig> {
    use super::variant::unsupported;
    let get = |key: &str| properties.get(key).copied().filter(|s| !s.is_empty())
        .ok_or_else(|| unsupported("incomplete COSMIC configuration"));
    let _name = get("name")?;
    let version = get("version")?.to_owned();
    let source = get("src_file")?;
    if source.contains("://") {
        return Err(unsupported("expected a local COSMIC database"));
    }
    Ok(CosmicConfig { file: parent.join(source), version })
}

fn createSimpleXsvDataSource(
    parent: &Path,
    properties: &BTreeMap<&str, &str>,
) -> HtsResult<XsvConfig> {
    use super::variant::unsupported;
    let get = |key: &str| {
        properties
            .get(key)
            .copied()
            .ok_or_else(|| unsupported("incomplete simpleXSV configuration"))
    };
    if get("xsv_key")? != "GENE_NAME" {
        return Err(unsupported("only GENE_NAME tables are supported"));
    }
    let name = get("name")?;
    let version = get("version")?;
    if !name.is_ascii() || !version.is_ascii() || name.is_empty() {
        return Err(unsupported("unrecognized simpleXSV name or version"));
    }
    let file = parent.join(get("src_file")?);
    if !file.is_file() || file.to_string_lossy().ends_with(".gz") {
        return Err(unsupported("expected uncompressed local simpleXSV data"));
    }
    let delimiter = match get("xsv_delimiter")? {
        r"\t" => '\t',
        "," => ',',
        _ => return Err(unsupported("expected tab or comma-delimited simpleXSV")),
    };
    let key_column = get("xsv_key_column")?
        .parse()
        .map_err(|_| unsupported("invalid simpleXSV key column"))?;
    let permissive = get("xsv_permissive_cols")?.eq_ignore_ascii_case("true");
    Ok(XsvConfig {
        name: name.to_owned(),
        version: version.to_owned(),
        file,
        key_column,
        delimiter,
        permissive,
    })
}

fn createVcfDataSource(parent: &Path, properties: &BTreeMap<&str, &str>) -> HtsResult<VcfConfig> {
    use super::variant::unsupported;
    let get = |key: &str| {
        properties
            .get(key)
            .copied()
            .ok_or_else(|| unsupported("incomplete VCF configuration"))
    };
    if properties
        .get("isB37DataSource")
        .is_some_and(|v| v.eq_ignore_ascii_case("true"))
    {
        return Err(unsupported("b37 VCF data source on hg38"));
    }
    let name = get("name")?;
    let version = get("version")?;
    if !name.is_ascii() || !version.is_ascii() || name.is_empty() {
        return Err(unsupported("unrecognized VCF source name or version"));
    }
    let file = parent.join(get("src_file")?);
    let filename = file
        .to_str()
        .ok_or_else(|| unsupported("non-UTF8 VCF source path"))?;
    if !file.is_file() || !(filename.ends_with(".vcf") || filename.ends_with(".vcf.gz")) {
        return Err(unsupported("expected a local VCF data source"));
    }
    Ok(VcfConfig {
        name: name.to_owned(),
        version: version.to_owned(),
        file: filename.to_owned(),
    })
}

fn createLocatableXsvDataSource(
    parent: &Path,
    properties: &BTreeMap<&str, &str>,
    raw: &[u8],
) -> HtsResult<LocatableConfig> {
    use super::variant::unsupported;
    let get = |key: &str| {
        properties
            .get(key)
            .copied()
            .ok_or_else(|| unsupported("incomplete locatableXSV configuration"))
    };
    let name = get("name")?;
    let version = get("version")?;
    if !name.is_ascii() || name.is_empty() || !version.is_ascii() {
        return Err(unsupported("unrecognized locatableXSV name or version"));
    }
    if get("xsv_delimiter")? != r"\t"
        || properties
            .get("isB37DataSource")
            .is_some_and(|v| !v.eq_ignore_ascii_case("false"))
    {
        return Err(unsupported(
            "expected tab-delimited locatableXSV on the same reference build",
        ));
    }
    let file = parent.join(get("src_file")?);
    if !file.is_file()
        || file.to_string_lossy().ends_with(".gz")
        || !Path::new(&format!("{}.idx", file.display())).is_file()
    {
        return Err(unsupported(
            "expected an uncompressed indexed local locatableXSV file",
        ));
    }
    Ok(LocatableConfig {
        name: name.to_owned(),
        version: version.to_owned(),
        file,
        properties: raw.to_owned(),
    })
}
