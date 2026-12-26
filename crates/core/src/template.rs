//! Reuse a flattened model when only the initial parameter values change.

use crate::{BuildError, MAX_BYTES, build_model, model, parse};
use std::{
    collections::{BTreeMap, BTreeSet},
    ops::Range,
};

/// An immutable flat model with the locations of editable global parameters.
pub struct ModelTemplate {
    xml: String,
    parameters: BTreeMap<String, Range<usize>>,
}

impl ModelTemplate {
    /// Flatten once. Initial assignments and assignment rules override literal
    /// values, so those targets are not editable. Rate rules can have starts.
    pub fn new(comp: &str) -> Result<Self, BuildError> {
        let xml = build_model(comp)?;
        let doc = parse(&xml)?;
        let top = model(&doc)?;
        let core = top.tag_name().namespace();
        let mut assigned = BTreeSet::new();
        let mut parameters = BTreeMap::new();
        for list in top.children().filter(|n| n.tag_name().namespace() == core) {
            for node in list.children().filter(|n| n.tag_name().namespace() == core) {
                let target = match (list.tag_name().name(), node.tag_name().name()) {
                    ("listOfInitialAssignments", "initialAssignment") => node.attribute("symbol"),
                    ("listOfRules", "assignmentRule") => node.attribute("variable"),
                    ("listOfParameters", "parameter") => {
                        if let (Some(id), Some(value)) =
                            (node.attribute("id"), node.attribute_node("value"))
                            && parameters
                                .insert(id.to_owned(), value.range_value())
                                .is_some()
                        {
                            return Err(BuildError::Invalid("duplicate parameter id"));
                        }
                        None
                    }
                    _ => None,
                };
                if let Some(id) = target {
                    assigned.insert(id);
                }
            }
        }
        for id in assigned {
            parameters.remove(id);
        }
        Ok(Self { xml, parameters })
    }

    /// Literal global parameter ids in deterministic order.
    pub fn parameters(&self) -> impl Iterator<Item = &str> {
        self.parameters.keys().map(String::as_str)
    }

    /// Set numeric initial values in model units without reparsing, mutating
    /// the template or carrying a previous variant's values into the next.
    pub fn render(&self, values: &BTreeMap<String, f64>) -> Result<String, BuildError> {
        let mut edits = Vec::with_capacity(values.len());
        for (id, value) in values {
            if !value.is_finite() {
                return Err(BuildError::Invalid("parameter value must be finite"));
            }
            let span = self
                .parameters
                .get(id)
                .ok_or_else(|| BuildError::Parameter(id.clone()))?;
            edits.push((span, value));
        }
        edits.sort_unstable_by_key(|(span, _)| span.start);
        let mut xml = String::with_capacity(self.xml.len());
        let mut pos = 0;
        for (span, value) in edits {
            xml.push_str(&self.xml[pos..span.start]);
            xml.push_str(&serde_json::to_string(value).expect("a finite double is JSON"));
            pos = span.end;
        }
        xml.push_str(&self.xml[pos..]);
        if xml.len() > MAX_BYTES {
            return Err(BuildError::Invalid("variant exceeds 32 MiB"));
        }
        Ok(xml)
    }
}
