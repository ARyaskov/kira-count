//! Annotation parsing into normalized feature records.
//!
//! Coordinates are normalized to 0-based half-open: 1-based inclusive
//! sources (GTF, GFF3, SAF, SAM POS) shift the start down by one; BED
//! coordinates are already 0-based half-open and pass through unchanged.
//! Group identifiers are preserved exactly as written in the source.
//!
//! Malformed attribute text is an error, never silently dropped.

use std::collections::{BTreeMap, BTreeSet};
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

use flate2::read::MultiGzDecoder;

use crate::alignment::SequenceIdentity;
use crate::error::{Error, Result};
use crate::interval::{Interval, Strand};

/// Supported annotation input formats.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AnnotationFormat {
    /// GTF/GFF2.5-style 9-column text, 1-based inclusive, `key "value";`.
    Gtf,
    /// GFF3 9-column text, 1-based inclusive, `key=value;`.
    Gff3,
    /// BED with at least the 3 required columns (0-based half-open).
    Bed3,
    /// BED with the 6 core columns (name, score, strand required).
    Bed6,
    /// Full 12-column BED with block structure.
    Bed12,
    /// Subread SAF: `GeneID Chr Start End Strand`, 1-based inclusive.
    Saf,
    /// Binary KREF annotation.
    #[cfg(feature = "kref")]
    Kref,
}

impl AnnotationFormat {
    /// Detects the format from a file name, stripping `.gz`.
    /// `.bed` cannot be split into 3/6/12 columns from the name alone and
    /// maps to [`AnnotationFormat::Bed6`].
    pub fn detect(path: &Path) -> Result<Self> {
        let name = path
            .file_name()
            .and_then(|n| n.to_str())
            .ok_or_else(|| Error::Format("annotation path has no usable file name".to_string()))?;
        let lower = name.to_ascii_lowercase();
        let stem = lower.strip_suffix(".gz").unwrap_or(&lower);
        let ext = stem.rsplit_once('.').map(|(_, ext)| ext).ok_or_else(|| {
            Error::Format(format!("cannot detect annotation format from `{name}`"))
        })?;
        match ext {
            "gtf" | "gtf2" | "gff2" => Ok(Self::Gtf),
            "gff3" | "gff" => Ok(Self::Gff3),
            "bed" => Ok(Self::Bed6),
            "saf" => Ok(Self::Saf),
            #[cfg(feature = "kref")]
            "kref" if lower == stem => Ok(Self::Kref),
            _ => Err(Error::Format(format!(
                "cannot detect annotation format from file name `{name}`"
            ))),
        }
    }
}

/// Select how a multivalued grouping attribute contributes to a count.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq, clap::ValueEnum)]
pub enum GroupValuePolicy {
    /// Reject different values for the selected attribute.
    #[default]
    Strict,
    /// Use the first value in source order.
    First,
    /// Emit the feature in each distinct group.
    All,
}

impl GroupValuePolicy {
    pub(crate) fn name(self) -> &'static str {
        match self {
            Self::Strict => "strict",
            Self::First => "first",
            Self::All => "all",
        }
    }
}

fn select_group_values<'a>(
    key: &str,
    values: impl IntoIterator<Item = &'a str>,
    policy: GroupValuePolicy,
    context: &str,
) -> Result<Vec<&'a str>> {
    let mut values = values.into_iter();
    let first = values
        .next()
        .ok_or_else(|| Error::Format(format!("{context}: missing grouping attribute `{key}`")))?;
    let check = |value: &'a str| {
        if value.is_empty() || value.chars().any(char::is_control) {
            return Err(Error::Format(format!(
                "{context}: invalid grouping value for `{key}`"
            )));
        }
        Ok(value)
    };
    check(first)?;
    match policy {
        GroupValuePolicy::Strict => {
            if values.any(|value| value != first) {
                return Err(Error::Format(format!(
                    "{context}: conflicting `{key}` values"
                )));
            }
            Ok(vec![first])
        }
        GroupValuePolicy::First => Ok(vec![first]),
        GroupValuePolicy::All => {
            let mut distinct = BTreeSet::from([first]);
            for value in values {
                distinct.insert(check(value)?);
            }
            Ok(distinct.into_iter().collect())
        }
    }
}

fn validate_group_policy(
    format: AnnotationFormat,
    key: &str,
    policy: GroupValuePolicy,
) -> Result<()> {
    if policy == GroupValuePolicy::Strict {
        return Ok(());
    }
    match format {
        AnnotationFormat::Gtf | AnnotationFormat::Gff3 => {}
        #[cfg(feature = "kref")]
        AnnotationFormat::Kref => {}
        _ => {
            return Err(Error::Config(
                "group value policies require GTF, GFF3 or KREF".into(),
            ));
        }
    }
    if matches!(
        key,
        "ID" | "Parent"
            | "Derives_from"
            | "gene_id"
            | "gene_locus"
            | "transcript_id"
            | "protein_id"
    ) || key.starts_with("kref_")
    {
        return Err(Error::Config(format!(
            "grouping by `{key}` requires strict group value resolution"
        )));
    }
    Ok(())
}

/// One normalized annotation feature.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FeatureRecord {
    /// Grouping identifier (e.g. gene id), exactly as written in the source.
    pub group_id: String,
    /// Reference sequence name, after alias mapping when one was supplied.
    pub chr: String,
    /// Normalized 0-based inclusive-exclusive span start.
    pub start: u64,
    /// Normalized 0-based inclusive-exclusive span end.
    pub end: u64,
    /// Strand of the feature.
    pub strand: Strand,
    /// Feature type as written in the source (or supplied for BED).
    pub feature_type: String,
    /// Legacy attribute projection (GTF/GFF3), empty for BED, SAF and KREF.
    /// For GTF this exposes the last occurrence of a key. Grouping is resolved
    /// separately from the complete ordered list of source values.
    pub attrs: BTreeMap<String, String>,
    /// Covered blocks. Circular GFF3 features can wrap outside the source span.
    pub blocks: Vec<Interval>,
    /// Parent identifiers (GFF3 `Parent`); otherwise empty.
    pub parents: Vec<String>,
}

/// Explicit chromosome-name alias table (`from<TAB>to` per line).
///
/// Only listed aliases are applied; there are no automatic aliases (no
/// implicit `chr` prefix handling, no case folding).
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct AliasMap {
    map: BTreeMap<String, String>,
}

impl AliasMap {
    /// Loads an alias table from a text file (optionally gzip-compressed).
    /// Blank lines and lines starting with `#` are skipped.
    pub fn from_file(path: &Path) -> Result<Self> {
        let mut map = BTreeMap::new();
        for line in read_lines(path)?.lines() {
            let line = line?;
            let line = line.trim_end_matches(['\r', '\n']);
            if line.is_empty() || line.starts_with('#') {
                continue;
            }
            let (from, to) = line.split_once('\t').ok_or_else(|| {
                Error::Format(format!("alias line must be `from<TAB>to`: `{line}`"))
            })?;
            if from.trim().is_empty() || to.trim().is_empty() {
                return Err(Error::Format(format!(
                    "alias line has an empty field: `{line}`"
                )));
            }
            let (from, to) = (from.trim(), to.trim());
            match map.entry(from.to_owned()) {
                std::collections::btree_map::Entry::Vacant(entry) => {
                    entry.insert(to.to_owned());
                }
                std::collections::btree_map::Entry::Occupied(entry) if entry.get() != to => {
                    return Err(Error::Format(format!(
                        "conflicting chromosome aliases for `{from}`: `{}` and `{to}`",
                        entry.get()
                    )));
                }
                std::collections::btree_map::Entry::Occupied(_) => {}
            }
        }
        Ok(Self { map })
    }

    pub(crate) fn into_map(self) -> BTreeMap<String, String> {
        self.map
    }

    /// The replacement for `name`, if one is listed.
    pub fn get(&self, name: &str) -> Option<&str> {
        self.map.get(name).map(String::as_str)
    }
}

/// Rejects distinct source chromosomes resolving to the same name within one input.
#[derive(Default)]
struct AliasResolver<'a> {
    aliases: Option<&'a AliasMap>,
    sources: BTreeMap<String, String>,
}

impl<'a> AliasResolver<'a> {
    fn new(aliases: Option<&'a AliasMap>) -> Self {
        Self {
            aliases,
            sources: BTreeMap::new(),
        }
    }

    fn resolve(&mut self, name: &str) -> Result<String> {
        let Some(aliases) = self.aliases else {
            return Ok(name.to_owned());
        };
        let canonical = aliases.get(name).unwrap_or(name);
        if let Some(source) = self.sources.get(canonical) {
            if source != name {
                return Err(Error::Format(format!(
                    "chromosome alias collision: `{source}` and `{name}` both resolve to `{canonical}`"
                )));
            }
        } else {
            self.sources.insert(canonical.to_owned(), name.to_owned());
        }
        Ok(canonical.to_owned())
    }
}

/// Parses an annotation file into normalized feature records.
///
/// `feature_type` filters GTF/GFF3 rows by their type column and is applied
/// to every BED record (SAF has no type column and ignores it). `group_by`
/// names the grouping attribute for GTF/GFF3 and is ignored by BED (which
/// always uses the `name` column) and SAF (which always uses `GeneID`).
/// GFF3 features with several `Parent` values grouped by `Parent` produce
/// one record per parent.
pub fn parse(
    path: &Path,
    format: AnnotationFormat,
    feature_type: &str,
    group_by: &str,
    alias: Option<&AliasMap>,
) -> Result<Vec<FeatureRecord>> {
    parse_with_group_policy(
        path,
        format,
        feature_type,
        group_by,
        alias,
        GroupValuePolicy::Strict,
    )
}

/// Parse features with an explicit policy for GTF, GFF3 or KREF grouping attributes.
/// Biological identifiers use the strict policy in all formats.
pub fn parse_with_group_policy(
    path: &Path,
    format: AnnotationFormat,
    feature_type: &str,
    group_by: &str,
    alias: Option<&AliasMap>,
    policy: GroupValuePolicy,
) -> Result<Vec<FeatureRecord>> {
    Ok(parse_with_dictionary(
        path,
        format,
        feature_type,
        group_by,
        alias,
        policy,
        AnnotationLoadOptions::default(),
    )?
    .records)
}

pub(crate) type ReferenceDictionary = BTreeMap<String, SequenceIdentity>;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum ReferenceTopology {
    Linear,
    Circular(u64),
}

pub(crate) type ReferenceTopologies = BTreeMap<String, ReferenceTopology>;

/// Extent of verification performed on the KREF annotation payload.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq, clap::ValueEnum)]
pub enum ReferenceVerification {
    /// Match the stored reference dictionary against the alignment header.
    #[default]
    Dictionary,
    /// Also verify sequence bytes on contigs with selected features.
    Sequences,
    /// Also run complete semantic verification of the KREF.
    Semantic,
}

impl ReferenceVerification {
    /// CLI and report name for the verification level.
    pub fn name(self) -> &'static str {
        match self {
            Self::Dictionary => "dictionary",
            Self::Sequences => "sequences",
            Self::Semantic => "semantic",
        }
    }
}

pub(crate) struct AnnotationLoadOptions {
    pub(crate) retain_gtf_attributes: bool,
    pub(crate) transcript_exons: bool,
    verify: ReferenceVerification,
    #[cfg(feature = "kref")]
    memory_limit: usize,
    #[cfg(feature = "kref")]
    tmp_dir: Option<std::path::PathBuf>,
    #[cfg(feature = "kref")]
    capture_order: bool,
    #[cfg(feature = "kref")]
    for_index: bool,
}

impl AnnotationLoadOptions {
    pub(crate) fn new(
        verify: ReferenceVerification,
        _memory_limit: usize,
        _tmp_dir: Option<&Path>,
    ) -> Self {
        Self {
            verify,
            retain_gtf_attributes: true,
            transcript_exons: false,
            #[cfg(feature = "kref")]
            memory_limit: _memory_limit,
            #[cfg(feature = "kref")]
            tmp_dir: _tmp_dir.map(Path::to_path_buf),
            #[cfg(feature = "kref")]
            capture_order: false,
            #[cfg(feature = "kref")]
            for_index: false,
        }
    }

    fn require_text_verification(&self) -> Result<()> {
        if self.verify != ReferenceVerification::Dictionary {
            return Err(Error::Config(
                "sequence or semantic verification requires a KREF annotation".into(),
            ));
        }
        Ok(())
    }

    pub(crate) fn with_reference_order(self, _capture_order: bool) -> Self {
        #[cfg(feature = "kref")]
        {
            Self {
                capture_order: _capture_order,
                ..self
            }
        }
        #[cfg(not(feature = "kref"))]
        self
    }
}

impl Default for AnnotationLoadOptions {
    fn default() -> Self {
        Self::new(ReferenceVerification::Dictionary, 1 << 30, None)
    }
}

pub(crate) struct ParsedAnnotation {
    pub records: Vec<FeatureRecord>,
    /// Present for KREF, even if it contains annotations only.
    pub dictionary: Option<ReferenceDictionary>,
    pub reference_order: Option<Vec<String>>,
    pub topologies: ReferenceTopologies,
}

pub(crate) fn parse_with_dictionary(
    path: &Path,
    format: AnnotationFormat,
    feature_type: &str,
    group_by: &str,
    alias: Option<&AliasMap>,
    policy: GroupValuePolicy,
    options: AnnotationLoadOptions,
) -> Result<ParsedAnnotation> {
    parse_annotation(path, format, feature_type, group_by, alias, policy, options)
}

/// Validate the source sequence identities once before embedding them in an index.
pub(crate) fn parse_for_index(
    path: &Path,
    format: AnnotationFormat,
    feature_type: &str,
    group_by: &str,
    alias: Option<&AliasMap>,
    policy: GroupValuePolicy,
    options: AnnotationLoadOptions,
) -> Result<ParsedAnnotation> {
    #[cfg(feature = "kref")]
    let options = AnnotationLoadOptions {
        capture_order: true,
        for_index: true,
        ..options
    };
    parse_annotation(path, format, feature_type, group_by, alias, policy, options)
}

fn parse_annotation(
    path: &Path,
    format: AnnotationFormat,
    feature_type: &str,
    group_by: &str,
    alias: Option<&AliasMap>,
    policy: GroupValuePolicy,
    options: AnnotationLoadOptions,
) -> Result<ParsedAnnotation> {
    validate_group_policy(format, group_by, policy)?;
    let parsed = match format {
        #[cfg(feature = "kref")]
        AnnotationFormat::Kref => parse_kref(path, feature_type, group_by, alias, policy, options)?,
        AnnotationFormat::Gff3 => {
            options.require_text_verification()?;
            let (records, topologies) =
                parse_gff3(read_lines(path)?, feature_type, group_by, alias, policy)?;
            ParsedAnnotation {
                records,
                topologies,
                dictionary: None,
                reference_order: None,
            }
        }
        format => {
            options.require_text_verification()?;
            let lines = read_lines(path)?;
            let records = match format {
                AnnotationFormat::Gtf => {
                    parse_gtf(lines, feature_type, group_by, alias, policy, &options)
                }
                AnnotationFormat::Gff3 => unreachable!("GFF3 handled above"),
                AnnotationFormat::Saf => parse_saf(lines, alias),
                AnnotationFormat::Bed3 | AnnotationFormat::Bed6 | AnnotationFormat::Bed12 => {
                    parse_bed(lines, format, feature_type, alias)
                }
                #[cfg(feature = "kref")]
                AnnotationFormat::Kref => unreachable!("KREF handled above"),
            }?;
            ParsedAnnotation {
                records,
                dictionary: None,
                reference_order: None,
                topologies: ReferenceTopologies::new(),
            }
        }
    };
    let records = &parsed.records;
    if records.is_empty() {
        return Err(Error::Format(format!(
            "annotation contains no selected features of type `{feature_type}`"
        )));
    }
    if records
        .iter()
        .any(|record| record.group_id.is_empty() || record.chr.is_empty())
    {
        return Err(Error::Format(
            "annotation contains an empty feature ID or chromosome".into(),
        ));
    }
    Ok(parsed)
}

/// Opens a possibly gzip-compressed text file with buffered line reading.
fn read_lines(path: &Path) -> Result<Box<dyn BufRead>> {
    let file = File::open(path)?;
    let gz = path
        .file_name()
        .and_then(|n| n.to_str())
        .is_some_and(|n| n.to_ascii_lowercase().ends_with(".gz"));
    if gz {
        Ok(Box::new(BufReader::new(MultiGzDecoder::new(file))))
    } else {
        Ok(Box::new(BufReader::new(file)))
    }
}

/// Parses `+`/`-`/`.` strand fields.
fn parse_strand(field: &str, context: &str) -> Result<Strand> {
    match field {
        "+" => Ok(Strand::Forward),
        "-" => Ok(Strand::Reverse),
        "." => Ok(Strand::Unknown),
        other => Err(Error::Format(format!(
            "{context}: invalid strand `{other}`"
        ))),
    }
}

/// Converts a 1-based inclusive span to 0-based half-open, validating it.
fn one_based_span(start_text: &str, end_text: &str, context: &str) -> Result<(u64, u64)> {
    let start: u64 = start_text
        .parse()
        .map_err(|_| Error::Format(format!("{context}: invalid start `{start_text}`")))?;
    let end: u64 = end_text
        .parse()
        .map_err(|_| Error::Format(format!("{context}: invalid end `{end_text}`")))?;
    if start < 1 {
        return Err(Error::InvalidCoordinate(format!(
            "{context}: 1-based start must be at least 1, got {start}"
        )));
    }
    if start > end {
        return Err(Error::InvalidCoordinate(format!(
            "{context}: start {start} is greater than end {end}"
        )));
    }
    Ok((start - 1, end))
}

fn tab_fields<'a>(line: &'a str, expected: usize, context: &str) -> Result<Vec<&'a str>> {
    let fields: Vec<&str> = line.split('\t').collect();
    if fields.len() != expected {
        return Err(Error::Format(format!(
            "{context}: expected {expected} tab-separated columns, found {}",
            fields.len()
        )));
    }
    Ok(fields)
}

/// Parses quoted GTF attributes, including delimiters inside quoted values.
/// Unquoted single-token values are accepted for common producers.
fn parse_gtf_attributes(mut text: &str) -> Result<BTreeMap<String, Vec<String>>> {
    let mut attrs: BTreeMap<String, Vec<String>> = BTreeMap::new();
    loop {
        text = text.trim_start_matches(|c: char| c.is_whitespace() || c == ';');
        if text.is_empty() {
            break;
        }
        let key_end = text
            .find(char::is_whitespace)
            .ok_or_else(|| Error::Format(format!("malformed GTF attribute `{text}`")))?;
        let key = &text[..key_end];
        if key.is_empty() || key.contains([';', '"']) {
            return Err(Error::Format(format!("invalid GTF attribute key `{key}`")));
        }
        text = text[key_end..].trim_start();
        let value;
        if let Some(quoted) = text.strip_prefix('"') {
            let mut decoded = String::new();
            let mut escaped = false;
            let mut closing = None;
            for (offset, c) in quoted.char_indices() {
                if escaped {
                    decoded.push(c);
                    escaped = false;
                } else if c == '\\' {
                    escaped = true;
                } else if c == '"' {
                    closing = Some(offset);
                    break;
                } else {
                    decoded.push(c);
                }
            }
            let end = closing.ok_or_else(|| {
                Error::Format(format!("unterminated quoted GTF attribute `{key}`"))
            })?;
            text = quoted[end + 1..].trim_start();
            value = decoded;
        } else {
            let end = text.find(';').unwrap_or(text.len());
            let token = text[..end].trim();
            if token.is_empty() || token.contains(char::is_whitespace) || token.contains('"') {
                return Err(Error::Format(format!("malformed GTF attribute `{key}`")));
            }
            value = token.to_string();
            text = &text[end..];
        }
        if !text.is_empty() && !text.starts_with(';') {
            return Err(Error::Format(format!(
                "missing delimiter after GTF attribute `{key}`"
            )));
        }
        attrs.entry(key.to_string()).or_default().push(value);
    }
    Ok(attrs)
}

/// Percent-decodes a GFF3 component without lossy replacement.
fn percent_decode(text: &str) -> Result<String> {
    let bytes = text.as_bytes();
    let mut out = Vec::with_capacity(bytes.len());
    let mut i = 0;
    while i < bytes.len() {
        if bytes[i] == b'%' {
            let value = text
                .get(i + 1..i + 3)
                .and_then(|hex| u8::from_str_radix(hex, 16).ok())
                .ok_or_else(|| Error::Format("invalid GFF3 percent escape".into()))?;
            out.push(value);
            i += 3;
        } else {
            out.push(bytes[i]);
            i += 1;
        }
    }
    String::from_utf8(out)
        .map_err(|_| Error::Format("invalid UTF-8 in GFF3 percent encoding".into()))
}

fn resolve_gff3_seqid(resolver: &mut AliasResolver<'_>, name: &str) -> Result<String> {
    if name.is_empty() || name.chars().any(|ch| ch.is_whitespace() || ch.is_control()) {
        return Err(Error::Format("GFF3: invalid sequence identifier".into()));
    }
    let canonical = if name.contains('%') {
        resolver.resolve(&percent_decode(name)?)?
    } else {
        resolver.resolve(name)?
    };
    if canonical
        .chars()
        .any(|ch| ch.is_whitespace() || ch.is_control())
    {
        return Err(Error::Format(
            "GFF3: sequence identifier requires a SAM-compatible alias".into(),
        ));
    }
    Ok(canonical)
}

#[derive(Default)]
struct Gff3Attributes {
    legacy: BTreeMap<String, String>,
    grouping: Vec<String>,
    parents: Vec<String>,
    ids: Vec<String>,
}

/// Decode individual list members after splitting so an escaped comma remains
/// inside its value. Retain source order for grouping and graph identifiers.
fn parse_gff3_attributes(text: &str, group_by: &str) -> Result<Gff3Attributes> {
    let mut attributes = Gff3Attributes::default();
    for field in text.split(';') {
        let field = field.trim();
        if field.is_empty() || field == "." {
            continue;
        }
        let Some((key, value)) = field.split_once('=') else {
            return Err(Error::Format(format!("malformed GFF3 attribute `{field}`")));
        };
        let key = percent_decode(key.trim())?;
        if key.is_empty() {
            return Err(Error::Format(format!(
                "GFF3 attribute has an empty key: `{field}`"
            )));
        }
        let parts: Vec<String> = value
            .split(',')
            .map(percent_decode)
            .collect::<Result<_>>()?;
        if key == "Parent" {
            attributes.parents.extend(parts.iter().cloned());
        }
        if key == "ID" {
            attributes.ids.extend(parts.iter().cloned());
        }
        let joined = parts.join(",");
        if key == group_by {
            attributes.grouping.extend(parts);
        }
        attributes.legacy.insert(key, joined);
    }
    Ok(attributes)
}

fn strict_gff3_value<'a>(
    key: &str,
    values: &'a [String],
    context: &str,
) -> Result<Option<&'a str>> {
    if values.is_empty() {
        return Ok(None);
    }
    select_group_values(
        key,
        values.iter().map(String::as_str),
        GroupValuePolicy::Strict,
        context,
    )
    .map(|values| values.into_iter().next())
}

fn parse_gtf(
    lines: Box<dyn BufRead>,
    feature_type: &str,
    group_by: &str,
    alias: Option<&AliasMap>,
    policy: GroupValuePolicy,
    options: &AnnotationLoadOptions,
) -> Result<Vec<FeatureRecord>> {
    let mut resolver = AliasResolver::new(alias);
    let mut records = Vec::new();
    for (line_number, line) in lines.lines().enumerate() {
        let line = line?;
        let line = line.trim_end_matches(['\r', '\n']);
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let fields = tab_fields(line, 9, "GTF")?;
        if fields[2] != feature_type {
            continue;
        }
        let context = format!("GTF line {}", line_number + 1);
        let (start, end) = one_based_span(fields[3], fields[4], &context)?;
        let strand = parse_strand(fields[6], &context)?;
        let groups = parse_gtf_attributes(fields[8])?;
        let ids = select_group_values(
            group_by,
            groups
                .get(group_by)
                .into_iter()
                .flatten()
                .map(String::as_str),
            policy,
            &context,
        )?
        .into_iter()
        .map(str::to_owned)
        .collect::<Vec<_>>();
        if options.transcript_exons {
            select_group_values(
                "transcript_id",
                groups
                    .get("transcript_id")
                    .into_iter()
                    .flatten()
                    .map(String::as_str),
                GroupValuePolicy::Strict,
                &context,
            )?;
        }
        let attrs = if options.retain_gtf_attributes || options.transcript_exons {
            groups
                .into_iter()
                .filter(|(key, _)| options.retain_gtf_attributes || key == "transcript_id")
                .filter_map(|(key, mut values)| values.pop().map(|value| (key, value)))
                .collect()
        } else {
            BTreeMap::new()
        };
        let mut record = FeatureRecord {
            group_id: String::new(),
            chr: resolver.resolve(fields[0])?,
            start,
            end,
            strand,
            feature_type: fields[2].to_string(),
            attrs,
            blocks: vec![Interval::new(start, end)?],
            parents: Vec::new(),
        };
        let mut ids = ids;
        if let Some(last) = ids.pop() {
            for id in ids {
                let mut projected = record.clone();
                projected.group_id = id;
                records.push(projected);
            }
            record.group_id = last;
            records.push(record);
        }
    }
    Ok(records)
}

/// Resolve the GFF3 parent graph after parsing all records, including parents
/// declared after their children. Direct attributes and Parent grouping remain
/// available for annotation subsets with no parent declarations.
fn parse_gff3(
    lines: Box<dyn BufRead>,
    feature_type: &str,
    group_by: &str,
    alias: Option<&AliasMap>,
    policy: GroupValuePolicy,
) -> Result<(Vec<FeatureRecord>, ReferenceTopologies)> {
    let mut resolver = AliasResolver::new(alias);
    let mut all = Vec::new();
    let mut group_values = Vec::new();
    let mut by_id: BTreeMap<String, Vec<usize>> = BTreeMap::new();
    let mut sequence_regions = BTreeMap::<String, Interval>::new();
    let mut lengths = BTreeMap::<String, u64>::new();
    let mut topology_markers = BTreeMap::<String, bool>::new();
    for (line_number, line) in lines.lines().enumerate() {
        let line = line?;
        let line = line.trim_end_matches(['\r', '\n']);
        if line.starts_with("##FASTA") {
            break;
        }
        if let Some(directive) = line.strip_prefix("##sequence-region")
            && (directive.is_empty() || directive.starts_with(char::is_whitespace))
        {
            let mut fields = directive.split_whitespace();
            let (Some(seqid), Some(start), Some(end), None) =
                (fields.next(), fields.next(), fields.next(), fields.next())
            else {
                return Err(Error::Format(format!(
                    "GFF3 line {}: invalid sequence-region",
                    line_number + 1
                )));
            };
            let context = format!("GFF3 line {} sequence-region", line_number + 1);
            let (start, end) = one_based_span(start, end, &context)?;
            let name = resolve_gff3_seqid(&mut resolver, seqid)?;
            let region = Interval::new(start, end)?;
            if sequence_regions
                .insert(name.clone(), region)
                .is_some_and(|previous| previous != region)
            {
                return Err(Error::Format(format!(
                    "GFF3: conflicting sequence-region bounds for `{name}`"
                )));
            }
            continue;
        }
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let fields = tab_fields(line, 9, "GFF3")?;
        let context = format!("GFF3 line {}", line_number + 1);
        let (start, end) = one_based_span(fields[3], fields[4], &context)?;
        let strand = if fields[6] == "?" {
            Strand::Unknown
        } else {
            parse_strand(fields[6], &context)?
        };
        if !matches!(fields[7], "." | "0" | "1" | "2") {
            return Err(Error::Format(format!(
                "{context}: invalid phase `{}`",
                fields[7]
            )));
        }
        let mut attributes = parse_gff3_attributes(fields[8], group_by)?;
        if let Some(id) = strict_gff3_value("ID", &attributes.ids, &context)? {
            by_id.entry(id.to_owned()).or_default().push(all.len());
            if attributes.ids.len() > 1 {
                attributes.legacy.insert("ID".into(), id.to_owned());
            }
        }
        let chr = resolve_gff3_seqid(&mut resolver, fields[0])?;
        if fields[2] == "region"
            && let Some(value) = attributes.legacy.get("Is_circular")
        {
            let circular = match value.as_str() {
                "true" => true,
                "false" => false,
                _ => {
                    return Err(Error::Format(format!(
                        "{context}: invalid Is_circular value"
                    )));
                }
            };
            if topology_markers
                .insert(chr.clone(), circular)
                .is_some_and(|previous| previous != circular)
            {
                return Err(Error::Format(format!(
                    "GFF3: conflicting topology for `{chr}`"
                )));
            }
            if circular
                && start == 0
                && lengths
                    .insert(chr.clone(), end)
                    .is_some_and(|previous| previous != end)
            {
                return Err(Error::Format(format!(
                    "GFF3: conflicting sequence lengths for `{chr}`"
                )));
            }
        }
        attributes.parents.sort_unstable();
        attributes.parents.dedup();
        group_values.push(attributes.grouping);
        all.push(FeatureRecord {
            group_id: String::new(),
            chr,
            start,
            end,
            strand,
            feature_type: fields[2].to_string(),
            attrs: attributes.legacy,
            blocks: vec![Interval::new(start, end)?],
            parents: attributes.parents,
        });
    }

    let mut topologies = ReferenceTopologies::new();
    for (chr, circular) in topology_markers {
        let topology = if circular {
            let region = sequence_regions.get(&chr);
            // A sequence-region can describe a slice of a full landmark.
            let length = lengths
                .get(&chr)
                .copied()
                .or_else(|| region.filter(|r| r.start == 0).map(|r| r.end))
                .ok_or_else(|| {
                    Error::Format(format!("GFF3: circular sequence `{chr}` has no length"))
                })?;
            if region.is_some_and(|r| r.end > length) {
                return Err(Error::InvalidCoordinate(format!(
                    "GFF3: sequence-region exceeds the circular landmark for `{chr}` (length {length})"
                )));
            }
            ReferenceTopology::Circular(length)
        } else {
            ReferenceTopology::Linear
        };
        topologies.insert(chr, topology);
    }

    for record in &mut all {
        if let Some(&ReferenceTopology::Circular(length)) = topologies.get(&record.chr) {
            if record.start >= length || record.end - record.start > length {
                return Err(Error::InvalidCoordinate(format!(
                    "GFF3: feature on circular sequence `{}` exceeds one revolution",
                    record.chr
                )));
            }
            if record.end > length {
                record.blocks = vec![
                    Interval::new(record.start, length)?,
                    Interval::new(0, record.end - length)?,
                ];
            }
        } else if let Some(region) = sequence_regions.get(&record.chr)
            && (record.start < region.start || record.end > region.end)
        {
            return Err(Error::InvalidCoordinate(format!(
                "GFF3: feature on `{}` is outside sequence-region {}..{}",
                record.chr,
                region.start + 1,
                region.end,
            )));
        }
    }

    let (graph, ordered) = GffGraph::new(&all, &group_values, by_id)?;
    let owner_groups = matches!(group_by, "gene_id" | "gene_locus" | "transcript_id")
        .then(|| graph.resolve_owners(feature_type, group_by, &ordered))
        .transpose()?;
    let mut selected = BTreeMap::new();
    for (i, record) in all.iter().enumerate() {
        if record.feature_type != feature_type {
            continue;
        }
        let ids = if group_by == "Parent" {
            record.parents.clone()
        } else if let Some(owners) = &owner_groups {
            graph.groups(i, group_by, owners)?
        } else {
            select_group_values(
                group_by,
                group_values[i].iter().map(String::as_str),
                policy,
                "GFF3",
            )?
            .into_iter()
            .map(str::to_owned)
            .collect()
        };
        if ids.is_empty() || ids.iter().any(String::is_empty) {
            return Err(Error::Format(format!(
                "GFF3: `{}` feature has no `{group_by}` or matching ancestor",
                record.feature_type
            )));
        }
        selected.insert(i, ids);
    }
    drop(graph);
    let mut records = Vec::with_capacity(selected.len());
    for (i, mut record) in all.into_iter().enumerate() {
        let Some(mut ids) = selected.remove(&i) else {
            continue;
        };
        let last = ids.pop().expect("nonempty groups validated above");
        for id in ids {
            let mut projected = record.clone();
            projected.group_id = id.clone();
            if group_by == "Parent" {
                projected.parents = vec![id];
            }
            records.push(projected);
        }
        record.group_id = last.clone();
        if group_by == "Parent" {
            record.parents = vec![last];
        }
        records.push(record);
    }
    Ok((records, topologies))
}

struct GffGraph<'a> {
    records: &'a [FeatureRecord],
    group_values: &'a [Vec<String>],
    by_id: BTreeMap<String, Vec<usize>>,
    representatives: Vec<usize>,
}

/// Information shared by the physical children of one logical owner path.
#[derive(Default)]
struct GffOwners<'a> {
    labels: BTreeSet<&'a str>,
    unresolved_parent: Option<&'a str>,
    dead_end: Option<&'a str>,
}

impl<'a> GffGraph<'a> {
    fn new(
        records: &'a [FeatureRecord],
        group_values: &'a [Vec<String>],
        by_id: BTreeMap<String, Vec<usize>>,
    ) -> Result<(Self, Vec<usize>)> {
        let mut representatives: Vec<_> = (0..records.len()).collect();
        for (id, parts) in &by_id {
            let first = &records[parts[0]];
            for &part in &parts[1..] {
                let record = &records[part];
                if record.feature_type != first.feature_type
                    || record.parents != first.parents
                    || record.chr != first.chr
                    || record.strand != first.strand
                {
                    return Err(Error::Format(format!(
                        "GFF3: inconsistent records for ID `{id}`"
                    )));
                }
                representatives[part] = parts[0];
            }
        }
        // Validate one part-of edge per logical ID pair. Kahn's algorithm
        // keeps even deep annotations off the call stack.
        let mut incoming = vec![0usize; records.len()];
        let mut edges = vec![Vec::new(); records.len()];
        let nodes = (0..records.len()).filter(|&i| representatives[i] == i);
        for child in nodes.clone() {
            let record = &records[child];
            for parent in &record.parents {
                if let Some(parts) = by_id.get(parent) {
                    let parent_node = parts[0];
                    let model = &records[parent_node];
                    if model.chr != record.chr
                        || (model.strand != Strand::Unknown
                            && record.strand != Strand::Unknown
                            && model.strand != record.strand)
                    {
                        return Err(Error::Format(format!(
                            "GFF3: conflicting chromosome or strand for parent `{parent}`"
                        )));
                    }
                    edges[parent_node].push(child);
                    incoming[child] += 1;
                }
            }
        }
        let total = nodes.clone().count();
        let mut ready: Vec<_> = nodes.filter(|&i| incoming[i] == 0).collect();
        let mut ordered = Vec::with_capacity(total);
        while let Some(parent) = ready.pop() {
            ordered.push(parent);
            for &child in &edges[parent] {
                incoming[child] -= 1;
                if incoming[child] == 0 {
                    ready.push(child);
                }
            }
        }
        if ordered.len() != total {
            return Err(Error::Format("GFF3: cycle in parent graph".into()));
        }
        Ok((
            Self {
                records,
                group_values,
                by_id,
                representatives,
            },
            ordered,
        ))
    }

    fn resolve_owners(
        &self,
        feature_type: &str,
        group_by: &str,
        ordered: &[usize],
    ) -> Result<Vec<Option<GffOwners<'a>>>> {
        let mut needed = vec![false; self.records.len()];
        for &node in ordered.iter().rev() {
            let row = &self.records[node];
            if !needed[node] && row.feature_type != feature_type {
                continue;
            }
            needed[node] = true;
            if !gff_owner(row, group_by) {
                for parent in &row.parents {
                    if let Some(parts) = self.by_id.get(parent) {
                        needed[parts[0]] = true;
                    }
                }
            }
        }
        let mut resolved: Vec<Option<GffOwners>> = std::iter::repeat_with(|| None)
            .take(self.records.len())
            .collect();
        for &node in ordered.iter().filter(|&&node| needed[node]) {
            let row = &self.records[node];
            let mut owners = GffOwners::default();
            if gff_owner(row, group_by) {
                let parts = row
                    .attrs
                    .get("ID")
                    .and_then(|id| self.by_id.get(id))
                    .map_or(std::slice::from_ref(&node), Vec::as_slice);
                for &part in parts {
                    let label = self.owner_label(part, group_by)?;
                    owners.labels.insert(label);
                }
            } else {
                if row.parents.is_empty() {
                    owners.dead_end = Some(row.feature_type.as_str());
                }
                for parent in &row.parents {
                    let Some(parts) = self.by_id.get(parent) else {
                        owners.unresolved_parent.get_or_insert(parent);
                        continue;
                    };
                    let from = resolved[parts[0]]
                        .as_ref()
                        .expect("parent resolved before child");
                    owners.labels.extend(from.labels.iter().copied());
                    owners.unresolved_parent = owners.unresolved_parent.or(from.unresolved_parent);
                    owners.dead_end = owners.dead_end.or(from.dead_end);
                }
            }
            resolved[node] = Some(owners);
        }
        Ok(resolved)
    }

    fn owner_label(&self, index: usize, group_by: &str) -> Result<&'a str> {
        let row = &self.records[index];
        let attribute = if group_by == "gene_locus" {
            None
        } else {
            strict_gff3_value(group_by, &self.group_values[index], "GFF3")?
        };
        attribute
            .or_else(|| row.attrs.get("ID").map(String::as_str))
            .ok_or_else(|| Error::Format(format!("GFF3: {} ancestor has no ID", row.feature_type)))
    }

    fn groups(
        &self,
        index: usize,
        group_by: &str,
        resolved: &[Option<GffOwners<'a>>],
    ) -> Result<Vec<String>> {
        let row = &self.records[index];
        if gff_owner(row, group_by) {
            return Ok(vec![self.owner_label(index, group_by)?.to_owned()]);
        }
        let direct = if group_by == "gene_locus" {
            None
        } else {
            strict_gff3_value(group_by, &self.group_values[index], "GFF3")?
        };
        let owners = resolved[self.representatives[index]]
            .as_ref()
            .expect("selected node resolved");
        if !row.parents.is_empty()
            && let Some(kind) = owners.dead_end
        {
            return Err(Error::Format(format!(
                "GFF3: missing {group_by} ancestor for {kind}"
            )));
        }
        if let Some(label) = direct {
            if !owners.labels.is_empty()
                && (owners.labels.len() != 1 || !owners.labels.contains(label))
            {
                return Err(Error::Format(format!(
                    "GFF3: feature {group_by} disagrees with its parent graph ({:?})",
                    owners.labels
                )));
            }
            return Ok(vec![label.to_owned()]);
        }
        if let Some(parent) = owners.unresolved_parent {
            return Err(Error::Format(format!("GFF3: unresolved parent `{parent}`")));
        }
        Ok(owners
            .labels
            .iter()
            .map(|&label| label.to_owned())
            .collect())
    }
}

fn gff_owner(row: &FeatureRecord, group_by: &str) -> bool {
    let kind = row.feature_type.as_str();
    match group_by {
        "gene_id" | "gene_locus" => matches!(
            kind,
            "gene"
                | "pseudogene"
                | "SO:0000704"
                | "SO:0000336"
                | "ncRNA_gene"
                | "protein_coding_gene"
        ),
        "transcript_id" => {
            matches!(
                kind,
                "transcript"
                    | "SO:0000673"
                    | "primary_transcript"
                    | "pseudogenic_transcript"
                    | "SO:0000234"
                    | "miscRNA"
            ) || kind.ends_with("RNA")
        }
        _ => false,
    }
}

/// Canonical featureCounts 2.1.1 SAF header columns. A LEADING row whose
/// five fields match these names (case-insensitive) is a header, not data.
/// shortcut: reordered or custom header column names are still rejected;
/// upgrade when real inputs use non-canonical SAF headers.
const SAF_HEADER: [&str; 5] = ["geneid", "chr", "start", "end", "strand"];

fn parse_saf(lines: Box<dyn BufRead>, alias: Option<&AliasMap>) -> Result<Vec<FeatureRecord>> {
    let mut resolver = AliasResolver::new(alias);
    let mut records = Vec::new();
    let mut header_checked = false;
    for line in lines.lines() {
        let line = line?;
        let line = line.trim_end_matches(['\r', '\n']);
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let fields = tab_fields(line, 5, "SAF")?;
        if !header_checked {
            header_checked = true;
            if fields
                .iter()
                .zip(SAF_HEADER)
                .all(|(field, name)| field.eq_ignore_ascii_case(name))
            {
                continue;
            }
        }
        let context = format!("SAF record {}", records.len() + 1);
        let (start, end) = one_based_span(fields[2], fields[3], &context)?;
        let strand = parse_strand(fields[4], &context)?;
        records.push(FeatureRecord {
            group_id: fields[0].to_string(),
            chr: resolver.resolve(fields[1])?,
            start,
            end,
            strand,
            feature_type: String::new(),
            attrs: BTreeMap::new(),
            blocks: vec![Interval::new(start, end)?],
            parents: Vec::new(),
        });
    }
    Ok(records)
}

fn parse_bed(
    lines: Box<dyn BufRead>,
    format: AnnotationFormat,
    feature_type: &str,
    alias: Option<&AliasMap>,
) -> Result<Vec<FeatureRecord>> {
    let mut resolver = AliasResolver::new(alias);
    let mut records = Vec::new();
    for line in lines.lines() {
        let line = line?;
        let line = line.trim_end_matches(['\r', '\n']);
        if line.is_empty()
            || line.starts_with('#')
            || line.starts_with("track ")
            || line.starts_with("browser ")
        {
            continue;
        }
        let fields: Vec<&str> = line.split('\t').collect();
        let context = format!("BED record {}", records.len() + 1);
        let start: u64 = fields
            .get(1)
            .and_then(|f| f.parse().ok())
            .ok_or_else(|| Error::Format(format!("{context}: invalid chromStart")))?;
        let end: u64 = fields
            .get(2)
            .and_then(|f| f.parse().ok())
            .ok_or_else(|| Error::Format(format!("{context}: invalid chromEnd")))?;
        if start >= end {
            return Err(Error::InvalidCoordinate(format!(
                "{context}: chromStart {start} is not less than chromEnd {end}"
            )));
        }
        let chr = resolver.resolve(fields[0])?;
        let group_id = fields
            .get(3)
            .map(|name| (*name).to_string())
            .unwrap_or_else(|| {
                // BED3 has no feature name. Use coordinates after name resolution
                // for a stable identifier shared by direct and indexed runs.
                format!("{chr}:{start}-{end}")
            });
        let strand = match fields.get(5) {
            Some(text) => parse_strand(text, &context)?,
            None => Strand::Unknown,
        };
        let blocks = if format == AnnotationFormat::Bed12 {
            if fields.len() != 12 {
                return Err(Error::Format(format!(
                    "{context}: BED12 expects 12 columns, found {}",
                    fields.len()
                )));
            }
            parse_bed12_blocks(start, end, fields[9], fields[10], fields[11], &context)?
        } else if fields.len() >= 12 {
            // A 12-column record in a bed/bed6/bed3 stream still carries
            // BED12 block structure; treating it as a full span would
            // silently count intronic reads.
            parse_bed12_blocks(start, end, fields[9], fields[10], fields[11], &context)?
        } else {
            vec![Interval::new(start, end)?]
        };
        records.push(FeatureRecord {
            group_id,
            chr,
            start,
            end,
            strand,
            feature_type: feature_type.to_string(),
            attrs: BTreeMap::new(),
            blocks,
            parents: Vec::new(),
        });
    }
    Ok(records)
}

/// Builds BED12 block intervals from chromStart, blockCount, blockSizes and
/// blockStarts, validating count, ordering and containment.
fn parse_bed12_blocks(
    chrom_start: u64,
    chrom_end: u64,
    count_text: &str,
    sizes_text: &str,
    starts_text: &str,
    context: &str,
) -> Result<Vec<Interval>> {
    let count: usize = count_text
        .parse()
        .map_err(|_| Error::Format(format!("{context}: invalid blockCount `{count_text}`")))?;
    let starts = parse_comma_list(starts_text, context, "blockStarts")?;
    let sizes = parse_comma_list(sizes_text, context, "blockSizes")?;
    if starts.len() != count || sizes.len() != count {
        return Err(Error::Format(format!(
            "{context}: blockCount {count} does not match {} blockStarts and {} blockSizes",
            starts.len(),
            sizes.len()
        )));
    }
    let mut blocks = Vec::with_capacity(count);
    let mut previous_start = 0u64;
    for (i, (offset, size)) in starts.iter().zip(&sizes).enumerate() {
        if *size == 0 {
            return Err(Error::Format(format!(
                "{context}: block {i} has zero length"
            )));
        }
        if i > 0 && *offset < previous_start {
            return Err(Error::Format(format!(
                "{context}: blockStarts are not sorted"
            )));
        }
        previous_start = *offset;
        let block_start = chrom_start
            .checked_add(*offset)
            .and_then(|s| s.checked_add(*size))
            .ok_or_else(|| Error::InvalidCoordinate(format!("{context}: block {i} overflows")))?;
        if block_start > chrom_end {
            return Err(Error::Format(format!(
                "{context}: block {i} extends past chromEnd {chrom_end}"
            )));
        }
        blocks.push(Interval::new(chrom_start + offset, block_start)?);
    }
    Ok(blocks)
}

/// Splits a comma-separated BED list of numbers.
fn parse_comma_list(text: &str, context: &str, name: &str) -> Result<Vec<u64>> {
    let mut values = Vec::new();
    for part in text.split(',') {
        if part.is_empty() {
            continue;
        }
        values.push(
            part.parse()
                .map_err(|_| Error::Format(format!("{context}: invalid {name} entry `{part}`")))?,
        );
    }
    Ok(values)
}

/// Converts a SAM POS value to a 0-based position. `POS = 0` marks an
/// unmapped record and yields `None`; negative values are invalid.
pub fn sam_pos_to_zero_based(pos: i64) -> Result<Option<u64>> {
    match pos {
        0 => Ok(None),
        p if p < 0 => Err(Error::InvalidCoordinate(format!("SAM POS {p} is negative"))),
        p => Ok(Some((p - 1) as u64)),
    }
}

#[cfg(feature = "kref")]
fn parse_kref(
    path: &Path,
    feature_type: &str,
    group_by: &str,
    alias: Option<&AliasMap>,
    policy: GroupValuePolicy,
    options: AnnotationLoadOptions,
) -> Result<ParsedAnnotation> {
    use kira_reference::annotation::Strand as RefStrand;
    let verify = options.verify;
    let db = kira_reference::ReferenceDb::open_auto_in(
        path,
        options.memory_limit,
        options.tmp_dir.as_deref(),
    )
    .map_err(|error| Error::Format(format!("{}: {error}", path.display())))?;
    let (dictionary, reference_order) = kref_dictionary(&db, alias, options.capture_order)?;
    if verify == ReferenceVerification::Semantic
        || (options.for_index && dictionary.values().any(|entry| entry.md5.is_some()))
    {
        db.verify_with_budget(
            kira_reference::VerificationLevel::Semantic,
            options.memory_limit,
            options.tmp_dir.as_deref(),
        )
        .map_err(|error| {
            Error::Format(format!("{}: verify KREF source: {error}", path.display()))
        })?;
    }
    let mut records = Vec::new();
    let mut push_span = |group: &str, chr: &str, span: kira_reference::Interval, strand| {
        let (start, end) = (span.start(), span.end());
        records.push(FeatureRecord {
            group_id: group.to_owned(),
            chr: alias.and_then(|map| map.get(chr)).unwrap_or(chr).to_owned(),
            start,
            end,
            strand: match strand {
                RefStrand::Forward => Strand::Forward,
                RefStrand::Reverse => Strand::Reverse,
                RefStrand::Unstranded | RefStrand::Unknown => Strand::Unknown,
            },
            feature_type: feature_type.to_owned(),
            attrs: BTreeMap::new(),
            blocks: vec![Interval { start, end }],
            parents: Vec::new(),
        });
    };
    let kref_error =
        |error: kira_reference::Error| Error::Format(format!("{}: {error}", path.display()));
    if policy == GroupValuePolicy::Strict {
        kira_reference::interop::visit_grouped_spans(
            &db,
            feature_type,
            group_by,
            |group, chr, span, strand| {
                push_span(group, chr, span, strand);
                Ok(())
            },
        )
        .map_err(kref_error)?;
    } else {
        for id in db
            .lookup(kira_reference::Lookup::Type(feature_type))
            .map_err(kref_error)?
        {
            let row = db.feature(id.map_err(kref_error)?).map_err(kref_error)?;
            let values = row
                .values(group_by)
                .collect::<std::result::Result<Vec<_>, _>>()
                .map_err(kref_error)?;
            let context = format!("KREF feature {}", row.id.0);
            let groups = select_group_values(group_by, values, policy, &context)?;
            if row.contig.is_empty()
                || row
                    .contig
                    .chars()
                    .any(|ch| ch.is_control() || ch.is_whitespace())
            {
                return Err(Error::Format(format!("{context}: invalid contig name")));
            }
            let blocks = row.blocks().map_err(kref_error)?;
            for &span in blocks
                .as_deref()
                .unwrap_or(std::slice::from_ref(&row.interval))
            {
                if span.is_empty() {
                    return Err(Error::Format(format!("{context}: empty feature span")));
                }
                for group in &groups {
                    push_span(group, row.contig, span, row.strand);
                }
            }
        }
    }
    if verify == ReferenceVerification::Sequences {
        // Counting records already use canonical alignment names. Resolve
        // those names back to the original KREF sequence names.
        let selected: BTreeSet<_> = records.iter().map(|row| row.chr.as_str()).collect();
        let mut original_names = Vec::new();
        for contig in db.contigs() {
            let (original, _) = contig.map_err(kref_error)?;
            let canonical = alias
                .and_then(|table| table.get(original))
                .unwrap_or(original);
            if selected.contains(canonical) {
                original_names.push(original);
            }
        }
        db.verify_sequence_identities_for(&original_names)
            .map_err(kref_error)?;
    }
    let mut topologies = ReferenceTopologies::new();
    for entry in db.contigs() {
        let (name, _) = entry.map_err(kref_error)?;
        if let Some(length) =
            kira_reference::circular::contig_length(&db, name).map_err(kref_error)?
        {
            let canonical = alias.and_then(|map| map.get(name)).unwrap_or(name);
            let known = dictionary
                .get(canonical)
                .and_then(|identity| identity.length);
            if known.is_some_and(|known| known != length) {
                return Err(Error::Format(format!(
                    "KREF: circular length for `{canonical}` conflicts with its sequence dictionary"
                )));
            }
            topologies.insert(canonical.to_owned(), ReferenceTopology::Circular(length));
        }
    }
    Ok(ParsedAnnotation {
        records,
        dictionary: Some(dictionary),
        reference_order,
        topologies,
    })
}

#[cfg(feature = "kref")]
fn kref_dictionary(
    db: &kira_reference::ReferenceDb,
    alias: Option<&AliasMap>,
    capture_order: bool,
) -> Result<(ReferenceDictionary, Option<Vec<String>>)> {
    let kref_error = |error: kira_reference::Error| Error::Format(format!("KREF: {error}"));
    let mut dictionary = ReferenceDictionary::new();
    let mut names = BTreeMap::new();
    let mut resolver = AliasResolver::new(alias);
    for entry in db.contigs() {
        let (source_name, length) = entry.map_err(kref_error)?;
        let canonical = resolver.resolve(source_name)?;
        if names.insert(source_name, canonical.clone()).is_some()
            || dictionary
                .insert(
                    canonical.clone(),
                    SequenceIdentity {
                        length,
                        md5: None,
                        circular: None,
                    },
                )
                .is_some()
        {
            return Err(Error::Format(format!(
                "KREF alias map gives more than one contig the name {canonical}"
            )));
        }
    }

    let mut order = capture_order.then(|| Vec::with_capacity(dictionary.len()));
    for entry in db.checked_sequence_identities().map_err(kref_error)? {
        let entry = entry.map_err(kref_error)?;
        let name = entry.name.as_ref();
        let canonical = names
            .get(name)
            .ok_or_else(|| Error::Format(format!("unknown sequence {name} in KREF manifest")))?;
        let identity = dictionary
            .get_mut(canonical)
            .ok_or_else(|| Error::Format(format!("unknown sequence {name} in KREF dictionary")))?;
        if let Some(order) = &mut order {
            order.push(canonical.clone());
        }
        if identity.md5.is_some() || identity.length != Some(entry.length) {
            return Err(Error::Format(format!(
                "inconsistent KREF identity for {name}"
            )));
        }
        if !valid_m5(&entry.m5) {
            return Err(Error::Format(format!("invalid KREF M5 for {name}")));
        }
        identity.md5 = Some(entry.m5);
    }
    let order = order.filter(|items| items.len() == dictionary.len());
    Ok((dictionary, order))
}

pub(crate) fn valid_m5(value: &str) -> bool {
    value.len() == 32 && value.bytes().all(|byte| byte.is_ascii_hexdigit())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;

    const TMP: &str = "tests/tmp";

    fn write_fixture(name: &str, contents: &[u8]) -> String {
        fs::create_dir_all(TMP).expect("create tests/tmp");
        let path = format!("{TMP}/{name}");
        fs::write(&path, contents).expect("write fixture");
        path
    }

    fn parse_file(name: &str, format: AnnotationFormat) -> Result<Vec<FeatureRecord>> {
        parse(
            Path::new(&format!("{TMP}/{name}")),
            format,
            "exon",
            "gene_id",
            None,
        )
    }

    fn iv(start: u64, end: u64) -> Interval {
        Interval::new(start, end).expect("valid test interval")
    }

    #[test]
    fn detect_maps_extensions() {
        assert!(matches!(
            AnnotationFormat::detect(Path::new("a/b.gtf")),
            Ok(AnnotationFormat::Gtf)
        ));
        assert!(matches!(
            AnnotationFormat::detect(Path::new("x.gtf.gz")),
            Ok(AnnotationFormat::Gtf)
        ));
        assert!(matches!(
            AnnotationFormat::detect(Path::new("x.gff3")),
            Ok(AnnotationFormat::Gff3)
        ));
        assert!(matches!(
            AnnotationFormat::detect(Path::new("x.GFF.gz")),
            Ok(AnnotationFormat::Gff3)
        ));
        assert!(matches!(
            AnnotationFormat::detect(Path::new("x.bed")),
            Ok(AnnotationFormat::Bed6)
        ));
        assert!(matches!(
            AnnotationFormat::detect(Path::new("x.saf")),
            Ok(AnnotationFormat::Saf)
        ));
        assert!(AnnotationFormat::detect(Path::new("x.txt")).is_err());
        assert!(AnnotationFormat::detect(Path::new("noext")).is_err());
    }

    #[test]
    fn sam_pos_conversion() {
        assert!(matches!(sam_pos_to_zero_based(0), Ok(None)));
        assert!(matches!(sam_pos_to_zero_based(1), Ok(Some(0))));
        assert!(matches!(
            sam_pos_to_zero_based(4_000_000),
            Ok(Some(3_999_999))
        ));
        assert!(sam_pos_to_zero_based(-1).is_err());
    }

    #[test]
    fn gtf_coordinates_and_attributes() {
        let path = write_fixture(
            "genes.gtf",
            b"chr1\tsrc\texon\t101\t200\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
              chr1\tsrc\tCDS\t50\t60\t.\t-\t0\tgene_id \"G1\";\n",
        );
        let records = parse(
            Path::new(&path),
            AnnotationFormat::Gtf,
            "exon",
            "gene_id",
            None,
        )
        .expect("parse");
        assert_eq!(records.len(), 1);
        assert_eq!(records[0].group_id, "G1");
        assert_eq!(records[0].chr, "chr1");
        assert_eq!(records[0].start, 100);
        assert_eq!(records[0].end, 200);
        assert_eq!(records[0].strand, Strand::Forward);
        assert_eq!(records[0].blocks, vec![iv(100, 200)]);
        assert_eq!(
            records[0].attrs.get("transcript_id").map(String::as_str),
            Some("T1")
        );
        // Non-exon rows are filtered, so unquoted CDS rows never parse.
        assert!(records[0].attrs.contains_key("gene_id"));
    }

    #[test]
    fn gtf_malformed_attributes_error() {
        write_fixture("bad.gtf", b"chr1\tsrc\texon\t101\t200\t.\t+\t.\tgene_id;\n");
        assert!(parse_file("bad.gtf", AnnotationFormat::Gtf).is_err());
        let path = write_fixture("bad2.gtf", b"chr1\tsrc\texon\t101\t200\t.\t+\t.\tnovalue\n");
        let err = parse(
            Path::new(&path),
            AnnotationFormat::Gtf,
            "exon",
            "gene_id",
            None,
        )
        .expect_err("malformed attributes must fail");
        assert!(matches!(err, Error::Format(_)), "{err:?}");
    }

    #[test]
    fn gtf_missing_group_attribute_errors() {
        let path = write_fixture(
            "nogroup.gtf",
            b"chr1\tsrc\texon\t101\t200\t.\t+\t.\ttranscript_id \"T1\";\n",
        );
        let err = parse(
            Path::new(&path),
            AnnotationFormat::Gtf,
            "exon",
            "gene_id",
            None,
        )
        .expect_err("missing gene_id must fail");
        assert!(matches!(err, Error::Format(_)), "{err:?}");
    }

    #[test]
    fn gtf_rejects_zero_start_and_inverted_span() {
        write_fixture(
            "zero.gtf",
            b"chr1\tsrc\texon\t0\t200\t.\t+\t.\tgene_id \"G\";\n",
        );
        assert!(parse_file("zero.gtf", AnnotationFormat::Gtf).is_err());
        write_fixture(
            "inverted.gtf",
            b"chr1\tsrc\texon\t200\t100\t.\t+\t.\tgene_id \"G\";\n",
        );
        assert!(parse_file("inverted.gtf", AnnotationFormat::Gtf).is_err());
    }

    #[test]
    fn gtf_gzip_is_decoded() {
        let plain = b"chr1\tsrc\texon\t1\t9\t.\t-\t.\tgene_id \"GZ\";\n".to_vec();
        let encoded = gzip_encode(&plain);
        write_fixture("genes.gtf.gz", &encoded);
        let records = parse_file("genes.gtf.gz", AnnotationFormat::Gtf).expect("parse");
        assert_eq!(records.len(), 1);
        assert_eq!(records[0].strand, Strand::Reverse);
        assert_eq!(records[0].start, 0);
        assert_eq!(records[0].end, 9);
        assert_eq!(records[0].group_id, "GZ");
        assert!(!encoded.is_empty());
    }

    #[test]
    fn gff3_parents_and_percent_decoding() {
        // Two parents on one exon; %20 inside a parent id.
        let path = write_fixture(
            "genes.gff3",
            b"chr1\t.\texon\t11\t30\t.\t+\t.\tID=ex1;Parent=tA,tB%20x\n\
              chr1\t.\texon\t41\t60\t.\t.\t.\tID=ex2;Parent=tA\n",
        );
        let records = parse(
            Path::new(&path),
            AnnotationFormat::Gff3,
            "exon",
            "Parent",
            None,
        )
        .expect("parse");
        assert_eq!(records.len(), 3);
        assert_eq!(records[0].group_id, "tA");
        assert_eq!(records[1].group_id, "tB x");
        assert_eq!(records[0].start, 10);
        assert_eq!(records[0].end, 30);
        assert_eq!(records[1].parents, vec!["tB x"]);
        assert_eq!(records[2].group_id, "tA");
    }

    #[test]
    fn compact_gtf_preserves_selected_ids_and_checks_ignored_attributes() {
        let parse = |line: &'static str, retain| {
            parse_gtf(
                Box::new(std::io::Cursor::new(line.as_bytes())),
                "exon",
                "gene_id",
                None,
                GroupValuePolicy::default(),
                &AnnotationLoadOptions {
                    retain_gtf_attributes: retain,
                    ..AnnotationLoadOptions::default()
                },
            )
        };
        let valid = "a\ts\texon\t1\t5\t.\t+\t.\tgene_id \"id\"; note \"one;two\";\n";
        let mut full = parse(valid, true).unwrap();
        assert_eq!(full[0].attrs["note"], "one;two");
        full[0].attrs.clear();
        let compact = parse(valid, false).unwrap();
        assert_eq!(compact[0].group_id, full[0].group_id);
        assert_eq!(compact[0].blocks, full[0].blocks);
        assert!(compact[0].attrs.is_empty());
        assert!(
            parse(
                "a\ts\texon\t1\t5\t.\t+\t.\tgene_id \"id\"; note \"bad;\n",
                false
            )
            .is_err()
        );
    }

    #[test]
    fn gff3_group_by_id_preserves_escaped_comma() {
        let path = write_fixture(
            "byid.gff3",
            b"chr2\t.\texon\t1\t5\t.\t+\t.\tID=E%2C1;Parent=P1\n",
        );
        let records =
            parse(Path::new(&path), AnnotationFormat::Gff3, "exon", "ID", None).expect("parse");
        assert_eq!(records.len(), 1);
        assert_eq!(records[0].group_id, "E,1");
        assert_eq!(records[0].parents, vec!["P1"]);
    }

    #[test]
    fn gff3_rejects_malformed_attributes() {
        let path = write_fixture("bad.gff3", b"chr1\t.\texon\t1\t5\t.\t+\t.\tIDnovalue\n");
        let err = parse(Path::new(&path), AnnotationFormat::Gff3, "exon", "ID", None)
            .expect_err("malformed attribute must fail");
        assert!(matches!(err, Error::Format(_)), "{err:?}");
    }

    #[test]
    fn saf_coordinates() {
        // SAF files have no header row: all five columns are data.
        let path = write_fixture(
            "genes.saf",
            b"G1\tchr7\t1001\t2000\t+\nG2\tchrX\t50\t60\t-\n",
        );
        let records = parse(
            Path::new(&path),
            AnnotationFormat::Saf,
            "exon",
            "gene_id",
            None,
        )
        .expect("parse");
        assert_eq!(records[0].group_id, "G1");
        assert_eq!(records[0].start, 1000);
        assert_eq!(records[0].end, 2000);
        assert_eq!(records[1].group_id, "G2");
        assert_eq!(records[1].strand, Strand::Reverse);
        assert_eq!(records.len(), 2);
    }

    #[test]
    fn saf_rejects_inverted_span_and_bad_strand() {
        let path = write_fixture("inverted.saf", b"G2\tchrX\t50\t40\t-\n");
        assert!(
            parse(
                Path::new(&path),
                AnnotationFormat::Saf,
                "exon",
                "gene_id",
                None
            )
            .is_err()
        );
        let path = write_fixture("strand.saf", b"G1\tchr7\t1001\t2000\t?\n");
        assert!(
            parse(
                Path::new(&path),
                AnnotationFormat::Saf,
                "exon",
                "gene_id",
                None
            )
            .is_err()
        );
    }

    #[test]
    fn bed6_passes_coordinates_through() {
        let path = write_fixture(
            "genes.bed6",
            b"chr1\t100\t200\tname1\t0\t+\nchr2\t300\t400\tname2\t0\t-\n",
        );
        let records = parse(
            Path::new(&path),
            AnnotationFormat::Bed6,
            "exon",
            "name",
            None,
        )
        .expect("parse");
        assert_eq!(records[0].start, 100);
        assert_eq!(records[0].end, 200);
        assert_eq!(records[0].group_id, "name1");
        assert_eq!(records[0].strand, Strand::Forward);
        assert_eq!(records[1].strand, Strand::Reverse);
        assert_eq!(records[0].blocks, vec![iv(100, 200)]);
    }

    #[test]
    fn bed12_block_structure() {
        // chromStart=100, chromEnd=400, blocks 50/30/20 at offsets 0,150,280.
        let path = write_fixture(
            "genes.bed12",
            b"chr1\t100\t400\tgene\t0\t+\t100\t400\t0\t3\t50,30,20,\t0,150,280,\n",
        );
        let records = parse(
            Path::new(&path),
            AnnotationFormat::Bed12,
            "exon",
            "name",
            None,
        )
        .expect("parse");
        assert_eq!(
            records[0].blocks,
            vec![iv(100, 150), iv(250, 280), iv(380, 400)]
        );
        assert_eq!(records[0].start, 100);
        assert_eq!(records[0].end, 400);
    }

    #[test]
    fn bed12_validation_errors() {
        // Block extends past chromEnd.
        let path = write_fixture(
            "bad1.bed12",
            b"chr1\t100\t120\tg\t0\t+\t100\t120\t0\t1\t50,\t0,\n",
        );
        assert!(
            parse(
                Path::new(&path),
                AnnotationFormat::Bed12,
                "exon",
                "name",
                None
            )
            .is_err()
        );
        // Count mismatch.
        let path = write_fixture(
            "bad2.bed12",
            b"chr1\t100\t400\tg\t0\t+\t100\t400\t0\t2\t50,30,\t0,\n",
        );
        assert!(
            parse(
                Path::new(&path),
                AnnotationFormat::Bed12,
                "exon",
                "name",
                None
            )
            .is_err()
        );
        // Unsorted starts.
        let path = write_fixture(
            "bad3.bed12",
            b"chr1\t100\t400\tg\t0\t+\t100\t400\t0\t2\t50,30,\t150,0,\n",
        );
        assert!(
            parse(
                Path::new(&path),
                AnnotationFormat::Bed12,
                "exon",
                "name",
                None
            )
            .is_err()
        );
    }

    #[test]
    fn bed3_generates_coordinate_identifier() {
        let path = write_fixture("plain.bed", b"chr1\t100\t200\n");
        let records = parse(
            Path::new(&path),
            AnnotationFormat::Bed3,
            "exon",
            "name",
            None,
        )
        .unwrap();
        assert_eq!(records[0].group_id, "chr1:100-200");
        assert_eq!(records[0].strand, Strand::Unknown);
    }

    #[test]
    fn quoted_gtf_and_gff3_attribute_validation() {
        let attrs = parse_gtf_attributes(r#"gene_id "G1"; note "one;two";"#).unwrap();
        assert_eq!(attrs["note"], ["one;two"]);
        assert!(parse_gtf_attributes(r#"gene_id "G1;"#).is_err());
        assert!(parse_gff3_attributes("ID=bad%QX", "ID").is_err());
        assert!(parse_gff3_attributes("ID=%FF", "ID").is_err());
    }

    #[test]
    fn alias_map_applies_only_listed_names() {
        let path = write_fixture("alias.tsv", b"# comment\n1\tchr1\n\n2\tchr2\n");
        let alias = AliasMap::from_file(Path::new(&path)).expect("aliases");
        assert_eq!(alias.get("1"), Some("chr1"));
        assert_eq!(alias.get("chr1"), None);
        assert_eq!(alias.get("2"), Some("chr2"));

        let path = write_fixture(
            "aliased.gtf",
            b"1\tsrc\texon\t1\t9\t.\t+\t.\tgene_id \"G\";\n",
        );
        let records = parse(
            Path::new(&path),
            AnnotationFormat::Gtf,
            "exon",
            "gene_id",
            Some(&alias),
        )
        .expect("parse");
        assert_eq!(records[0].chr, "chr1");

        let path = write_fixture(
            "unaliased.gtf",
            b"chr9\tsrc\texon\t1\t9\t.\t+\t.\tgene_id \"G\";\n",
        );
        let records = parse(
            Path::new(&path),
            AnnotationFormat::Gtf,
            "exon",
            "gene_id",
            Some(&alias),
        )
        .expect("parse");
        assert_eq!(records[0].chr, "chr9");
    }

    #[test]
    fn alias_file_requires_two_columns() {
        let path = write_fixture("bad_alias.tsv", b"onlyone\n");
        assert!(AliasMap::from_file(Path::new(&path)).is_err());
    }

    #[test]
    fn gff3_embedded_fasta_follows_annotation() {
        let path = write_fixture(
            "fasta.gff3",
            b"chr1\ts\texon\t1\t2\t.\t?\t.\tID=e\n##FASTA\n>chr1\nACGT\n",
        );
        let records = parse(Path::new(&path), AnnotationFormat::Gff3, "exon", "ID", None).unwrap();
        assert_eq!(records.len(), 1);
        assert_eq!(records[0].strand, Strand::Unknown);
    }

    /// Minimal gzip encoder for the fixture helper: stores one raw-deflate
    /// member produced by flate2 itself via the compressor.
    fn gzip_encode(data: &[u8]) -> Vec<u8> {
        use flate2::Compression;
        use flate2::write::GzEncoder;
        use std::io::Write;
        let mut encoder = GzEncoder::new(Vec::new(), Compression::fast());
        encoder.write_all(data).expect("gzip write");
        encoder.finish().expect("gzip finish")
    }
}
