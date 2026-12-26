//! In-memory model construction shared by Python and WebAssembly.
#![forbid(unsafe_code)]

use roxmltree::{Document, Node, ParsingOptions};
use thiserror::Error;
mod template;
mod units;
pub use template::ModelTemplate;
pub mod definition;
pub mod kp;
pub use units::merge_unit_definitions;

/// Maximum size of an input document or flattened result.
pub const MAX_BYTES: usize = 32 * 1024 * 1024;
const MAX_NODES: u32 = 1_000_000;
const EXPANSION_BUDGET: usize = 128 * 1024 * 1024;
const COMP: &str = "http://www.sbml.org/sbml/level3/version1/comp/version1";

/// A rejected model never produces partial output.
#[derive(Debug, Error)]
pub enum BuildError {
    #[error("unknown or non-editable parameter {0}")]
    Parameter(String),
    #[error("invalid XML: {0}")]
    Xml(#[from] roxmltree::Error),
    #[error("{0}")]
    Invalid(&'static str),
    #[error("cannot flatten SBML: {0}")]
    Flatten(#[from] sbmlsim_sbml::ReadError),
}

fn parse(xml: &str) -> Result<Document<'_>, BuildError> {
    if xml.len() > MAX_BYTES {
        return Err(BuildError::Invalid("document exceeds 32 MiB"));
    }
    let doc = Document::parse_with_options(
        xml,
        ParsingOptions {
            allow_dtd: false,
            nodes_limit: MAX_NODES,
            ..Default::default()
        },
    )?;
    let root = doc.root_element();
    if root.tag_name().name() != "sbml"
        || !matches!(
            root.tag_name().namespace(),
            Some(
                "http://www.sbml.org/sbml/level3/version2/core"
                    | "http://www.sbml.org/sbml/level3/version1/core"
            )
        )
    {
        return Err(BuildError::Invalid("expected SBML Level 3"));
    }
    Ok(doc)
}

fn model<'a>(doc: &'a Document<'_>) -> Result<Node<'a, 'a>, BuildError> {
    let root = doc.root_element();
    let mut models = root
        .children()
        .filter(|n| n.has_tag_name((root.tag_name().namespace().unwrap_or_default(), "model")));
    match (models.next(), models.next()) {
        (Some(m), None) => Ok(m),
        _ => Err(BuildError::Invalid("expected one top-level model")),
    }
}

/// Flatten a self-contained pkpdsim SBML composition and consolidate its units.
/// This transform does not replace full SBML validation.
pub fn build_model(xml: &str) -> Result<String, BuildError> {
    let doc = parse(xml)?;
    model(&doc)?;
    let mut composed = false;
    for node in doc.descendants().filter(Node::is_element) {
        if node.tag_name().namespace() == Some(COMP) {
            composed = true;
            if node.tag_name().name() == "externalModelDefinition" {
                return Err(BuildError::Invalid(
                    "external model definitions are disabled",
                ));
            }
        }
    }
    if !composed {
        return units::merge_parsed(&doc);
    }
    let flat = sbmlsim_sbml::flatten_comp_bounded(
        &doc,
        &|_| Err("external sources are disabled".into()),
        EXPANSION_BUDGET,
    )?;
    drop(doc);
    merge_unit_definitions(&flat)
}
