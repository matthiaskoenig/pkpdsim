//! Consolidate copies of the same unit after organ submodels have been flattened.

use crate::{BuildError, MAX_BYTES, model, parse};
use roxmltree::Node;
use std::{
    collections::{BTreeMap, BTreeSet},
    ops::Range,
};

const DISTRIB: &str = "http://www.sbml.org/sbml/level3/version1/distrib/version1";
const MATH: &str = "http://www.w3.org/1998/Math/MathML";

#[derive(PartialEq, Eq, PartialOrd, Ord)]
struct Unit<'a> {
    kind: &'a str,
    exponent: u64,
    scale: i64,
    multiplier: u64,
}

// Compare numeric attributes by value, including defaults and signed zeros.
fn number(unit: Node<'_, '_>, key: &str) -> Result<u64, BuildError> {
    let v = unit
        .attribute(key)
        .unwrap_or("1")
        .trim()
        .parse::<f64>()
        .ok()
        .filter(|v| v.is_finite())
        .ok_or(BuildError::Invalid("invalid unit coefficient"))?;
    Ok(if v == 0.0 { 0 } else { v.to_bits() })
}

fn signature<'a>(
    definition: Node<'a, 'a>,
    core: &str,
) -> Result<(&'a str, Vec<Unit<'a>>), BuildError> {
    let mut units = Vec::new();
    for unit in definition
        .children()
        .filter(|n| n.has_tag_name((core, "listOfUnits")))
        .flat_map(|list| list.children())
        .filter(|n| n.has_tag_name((core, "unit")))
    {
        units.push(Unit {
            kind: unit
                .attribute("kind")
                .ok_or(BuildError::Invalid("missing unit kind"))?,
            exponent: number(unit, "exponent")?,
            scale: unit
                .attribute("scale")
                .unwrap_or("0")
                .trim()
                .parse()
                .map_err(|_| BuildError::Invalid("invalid unit scale"))?,
            multiplier: number(unit, "multiplier")?,
        });
    }
    units.sort_unstable();
    Ok((definition.attribute("name").unwrap_or_default(), units))
}

fn is_sid(id: &str) -> bool {
    id.starts_with(|c: char| c.is_ascii_alphabetic() || c == '_')
        && id.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'_')
}

/// Merge equivalent top-level definitions, keeping the original XML outside
/// the removed copies, renamed ids and references. Only accepts flat SBML.
pub fn merge_unit_definitions(xml: &str) -> Result<String, BuildError> {
    merge_parsed(&parse(xml)?)
}

pub(crate) fn merge_parsed(doc: &roxmltree::Document<'_>) -> Result<String, BuildError> {
    let xml = doc.input_text();
    let top = model(doc)?;
    let core = top.tag_name().namespace().unwrap_or_default();
    let mut groups = Vec::<Vec<_>>::new();
    let mut indices = BTreeMap::new();
    let mut taken = BTreeSet::new();
    for def in top
        .children()
        .filter(|n| n.has_tag_name((core, "listOfUnitDefinitions")))
        .flat_map(|list| list.children())
        .filter(|n| n.has_tag_name((core, "unitDefinition")))
    {
        let attr = def
            .attribute_node("id")
            .ok_or(BuildError::Invalid("missing unit id"))?;
        let id = attr.value();
        // Replacement text must be safe in either kind of quoted XML attribute.
        if !is_sid(id) || !taken.insert(id) {
            return Err(BuildError::Invalid("invalid or duplicate unit id"));
        }
        let index = *indices.entry(signature(def, core)?).or_insert_with(|| {
            groups.push(Vec::new());
            groups.len() - 1
        });
        groups[index].push((id, attr.range_value(), def.range()));
    }
    // Preserve document order when several distinct units want the same short id.
    for group in &mut groups {
        if let Some(i) = group.iter().position(|(id, ..)| !id.contains("__")) {
            group.swap(0, i);
        }
        for (id, ..) in &group[1..] {
            taken.remove(id);
        }
    }
    let mut edits: Vec<(Range<usize>, &str)> = Vec::new();
    let mut renames = BTreeMap::new();
    let mut removed = BTreeSet::new();
    for group in groups {
        let (id, range, _) = &group[0];
        let keep = match id.rsplit_once("__") {
            Some((_, short)) if is_sid(short) && taken.insert(short) => {
                edits.push((range.clone(), short));
                renames.insert(*id, short);
                short
            }
            _ => *id,
        };
        for (duplicate, _, span) in &group[1..] {
            renames.insert(*duplicate, keep);
            removed.insert(span.start);
            edits.push((span.clone(), ""));
        }
    }
    if edits.is_empty() {
        return Ok(xml.to_owned());
    }
    // Skip whole deleted subtrees. Annotations can contain third-party XML
    // whose attributes have the same local names as the SBML attributes.
    let mut skip_until = 0;
    for node in top.descendants().filter(Node::is_element) {
        let span = node.range();
        if span.start < skip_until {
            continue;
        }
        if removed.contains(&span.start) {
            skip_until = span.end;
            continue;
        }
        let ns = node.tag_name().namespace();
        if ns != Some(core) && !matches!(ns, Some(DISTRIB | MATH)) {
            continue;
        }
        for attr in node.attributes() {
            if matches!(
                attr.name(),
                "units"
                    | "substanceUnits"
                    | "timeUnits"
                    | "volumeUnits"
                    | "areaUnits"
                    | "lengthUnits"
                    | "extentUnits"
            ) && (attr.namespace() == Some(core)
                || matches!(attr.namespace(), None | Some(DISTRIB)))
                && let Some(&target) = renames.get(attr.value())
            {
                edits.push((attr.range_value(), target));
            }
        }
    }
    edits.sort_unstable_by_key(|(span, _)| span.start);
    // A long surviving id can replace many short aliases. Bound the total
    // before copying any replacement text, even on 32-bit hosts.
    let mut size = xml.len();
    for (span, value) in &edits {
        size = size - span.len() + value.len();
        if size > MAX_BYTES {
            return Err(BuildError::Invalid("merged document exceeds 32 MiB"));
        }
    }
    let mut out = String::with_capacity(size);
    let mut pos = 0;
    for (span, value) in edits {
        out.push_str(&xml[pos..span.start]);
        out.push_str(value);
        pos = span.end;
    }
    out.push_str(&xml[pos..]);
    Ok(out)
}
