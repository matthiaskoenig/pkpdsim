//! PBPK definition data and rules shared by the hosts.
use std::collections::{BTreeSet, HashSet};
pub mod chemistry;
pub mod combine;
pub mod inputs;
pub mod json;
pub mod substances;

pub fn is_sid(id: &str) -> bool {
    id.starts_with(|c: char| c.is_ascii_alphabetic() || c == '_')
        && id.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'_')
}

/// The two definition selectors whose values are independent of the host.
#[derive(Clone, Copy)]
pub enum Selector {
    Sex,
    Species,
}

impl Selector {
    pub fn normalize(self, value: &str) -> Result<&'static str, String> {
        let (field, kind, choices) = match self {
            Self::Sex => ("sex", "Sex", &["male", "female"][..]),
            Self::Species => ("species", "Species", &["human", "rat", "mouse", "pig"][..]),
        };
        if let Some(&v) = choices.iter().find(|v| v.eq_ignore_ascii_case(value)) {
            return Ok(v);
        }
        let allowed = choices
            .iter()
            .map(|m| format!("'{m}' ({m})"))
            .collect::<Vec<_>>()
            .join(", ");
        Err(format!(
            "PBPKDefinition.{field}: '{value}' is no {kind}, the allowed values are {allowed}, as {kind} member, value or name"
        ))
    }
}

/// Format lists of model identifiers for the public diagnostics.
pub fn quoted(items: &[String]) -> String {
    let names = items
        .iter()
        .map(|s| format!("'{}'", s.escape_default()))
        .collect::<Vec<_>>();
    format!("[{}]", names.join(", "))
}

pub fn dynamic(ids: &[String]) -> Vec<String> {
    let mut errors = Vec::new();
    let mut seen = HashSet::new();
    let mut repeated = BTreeSet::new();
    for id in ids {
        if !is_sid(id) {
            errors.push(format!("dynamic '{id}' is not an SBML SId"));
        }
        if !seen.insert(id) {
            repeated.insert(id.clone());
        }
    }
    if !repeated.is_empty() {
        errors.push(format!(
            "dynamic names {} more than once",
            quoted(&repeated.into_iter().collect::<Vec<_>>())
        ));
    }
    errors
}

/// A definition owns the complete record. The host supplies the representation
/// of nested components (e.g. organ implementations and custom reactions).
/// Keeping them opaque lets Python preserve their identity and custom equality.
#[derive(serde::Serialize, serde::Deserialize)]
#[serde(
    default,
    deny_unknown_fields,
    bound(deserialize = "T: serde::Deserialize<'de>, PBPKDefinition<T>: Default")
)]
pub struct PBPKDefinition<T> {
    pub sid: String,
    pub substances: T,
    pub chemistry: T,
    pub variants: T,
    pub routes: T,
    pub pd: T,
    pub sex: T,
    pub age: bool,
    pub species: T,
    pub population: String,
    pub arm_vein: String,
    pub dynamic: T,
    pub name: Option<String>,
    pub notes: Option<String>,
    pub observers: T,
    pub creators: T,
    pub parameters: T,
    pub starts: T,
    pub deltas: T,
    pub readouts: T,
    pub slow_pools: T,
    pub subcellular: T,
    pub plasma: T,
    pub circadian: T,
    pub pregnancy: T,
    pub adipose: T,
    pub turnover: T,
    pub bile_transit: T,
}

impl<T> PBPKDefinition<T> {
    pub fn check_presets(
        &self,
        mut populations: Vec<String>,
        mut arms: Vec<String>,
        errors: &mut Vec<String>,
    ) {
        if !populations.contains(&self.population) {
            populations.sort();
            errors.push(format!(
                "population '{}' is unknown, the populations are {}",
                self.population,
                quoted(&populations)
            ));
        }
        if !arms.contains(&self.arm_vein) {
            arms.sort();
            errors.push(format!(
                "arm_vein '{}' is no preset of database/tables/arm_vein.toml, the presets are {}",
                self.arm_vein,
                quoted(&arms)
            ));
        }
    }

    pub fn parameter_value(
        &self,
        name: &str,
        values: impl IntoIterator<Item = (String, Option<f64>)>,
    ) -> Result<f64, String> {
        let mut names = Vec::new();
        let mut found = None;
        for (sid, value) in values {
            if sid == name {
                found = Some(value);
            }
            names.push(sid);
        }
        match found {
            Some(Some(value)) => Ok(value),
            Some(None) => Err(format!(
                "The parameter '{name}' of the definition '{}' is a formula, whose number only the model has.",
                self.sid
            )),
            None => {
                names.sort();
                names.dedup();
                Err(format!(
                    "The definition '{}' has no parameter '{name}'; its parameters are {}.",
                    self.sid,
                    quoted(&names)
                ))
            }
        }
    }
}

pub fn substance_id(sid: &str, taken: &HashSet<String>, errors: &mut Vec<String>) {
    if !is_sid(sid) {
        errors.push(format!("substance id '{sid}' is not an SBML SId"));
    }
    if sid.contains("__") {
        errors.push(format!("substance id '{sid}' contains '__'"));
    }
    if let Some((token, _)) = sid.split_once('_') {
        if matches!(
            token,
            "pl" | "bc"
                | "is"
                | "ic"
                | "ti"
                | "or"
                | "ar"
                | "ve"
                | "po"
                | "free"
                | "blood"
                | "st"
                | "du"
                | "jej1"
                | "jej2"
                | "ile1"
                | "ile2"
                | "cae"
                | "asc"
                | "tra"
                | "des"
                | "sig"
                | "rec"
                | "im"
                | "sc"
        ) {
            errors.push(format!(
                "substance id '{sid}' starts with the reserved token '{token}_' of the id scheme"
            ));
        }
        if token
            .strip_prefix('z')
            .is_some_and(|n| !n.is_empty() && n.bytes().all(|c| c.is_ascii_digit()))
        {
            errors.push(format!("substance id '{sid}' starts with the reserved zone token '{token}_' of the id scheme"));
        }
    }
    if taken.contains(sid) {
        errors.push(format!("substance id '{sid}' is an id of the physiology"));
    }
}

pub struct Route {
    pub kind: String,
    pub substance: String,
    pub deposited: Option<f64>,
    pub swallowed: Option<f64>,
}

pub fn routes(routes: &[Route], known: &HashSet<String>, errors: &mut Vec<String>) {
    let mut oral = HashSet::new();
    for r in routes {
        if !known.contains(&r.substance) {
            errors.push(format!(
                "route {}: unknown substance '{}'",
                r.kind, r.substance
            ));
        }
        if r.kind == "oral" {
            oral.insert(r.substance.as_str());
        }
    }
    for r in routes.iter().filter(|r| r.kind == "sublingual") {
        let s = &r.substance;
        if !oral.contains(s.as_str()) {
            errors.push(format!("the sublingual route of '{s}' needs an oral route of that substance: the part which the oral mucosa does not absorb is swallowed into the oral dose state 'PODOSE_{s}'"));
        }
    }
    for r in routes.iter().filter(|r| r.kind == "inhaled") {
        let s = &r.substance;
        if !oral.contains(s.as_str()) {
            errors.push(format!("the inhaled route of '{s}' needs an oral route of that substance: its swallowed fraction is added to the oral dose state 'PODOSE_{s}'"));
        }
        for (name, value) in [("deposited", r.deposited), ("swallowed", r.swallowed)] {
            if let Some(x) = value
                && !(0.0..=1.0).contains(&x)
            {
                errors.push(format!("the inhaled route of '{s}': the {name} fraction {x:?} is no fraction of the dose, it must be between 0 and 1"));
            }
        }
        if let (Some(d), Some(w)) = (r.deposited, r.swallowed)
            && d + w > 1.0 + 1e-9
        {
            errors.push(format!("the inhaled route of '{s}': the deposited fraction {d:?} and the swallowed fraction {w:?} sum above the dose, which leaves a negative loss"));
        }
    }
}

pub const FIELDS: &[&str] = &[
    "sid",
    "substances",
    "chemistry",
    "variants",
    "routes",
    "pd",
    "sex",
    "age",
    "species",
    "population",
    "arm_vein",
    "dynamic",
    "name",
    "notes",
    "observers",
    "creators",
    "parameters",
    "starts",
    "deltas",
    "readouts",
    "slow_pools",
    "subcellular",
    "plasma",
    "circadian",
    "pregnancy",
    "adipose",
    "turnover",
    "bile_transit",
];
