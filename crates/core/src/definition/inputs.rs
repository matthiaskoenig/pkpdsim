//! Validation of definition inputs independent of the model builder.
use super::{is_sid, quoted};
use std::collections::{BTreeSet, HashSet};

pub fn duplicates(kind: &str, ids: &[String]) -> Option<String> {
    let mut seen = HashSet::new();
    let twice: BTreeSet<_> = ids.iter().filter(|id| !seen.insert(*id)).cloned().collect();
    if twice.is_empty() {
        return None;
    }
    Some(format!(
        "duplicate {kind}: {}",
        quoted(&twice.into_iter().collect::<Vec<_>>())
    ))
}

fn model_id(kind: &str, sid: &str) -> Option<String> {
    if !is_sid(sid) {
        Some(format!("{kind} id '{sid}' is not an SBML SId"))
    } else if sid.contains("__") {
        Some(format!(
            "{kind} id '{sid}' contains '__', the separator of the ids of the organs in the flat model"
        ))
    } else {
        None
    }
}

pub fn observer(sid: &str, functions: Result<Vec<String>, String>) -> Vec<String> {
    let mut problems = Vec::new();
    problems.extend(model_id("observer", sid));
    match functions {
        Err(err) => problems.push(format!("observer '{sid}': {err}")),
        Ok(mut names) if !names.is_empty() => {
            names.sort();
            problems.push(format!("observer '{sid}' calls {}, which are no functions of SBML L3 infix (exp, ln, piecewise, ...); the model defines no function definitions", quoted(&names)));
        }
        Ok(_) => {}
    }
    problems
}

pub fn parameter(
    sid: &str,
    physiology: &HashSet<String>,
    submodels: &HashSet<String>,
) -> Option<String> {
    if let Some(problem) = model_id("parameter", sid) {
        Some(problem)
    } else if physiology.contains(sid) {
        Some(format!(
            "parameter '{sid}' is an id of the physiology of the library"
        ))
    } else if submodels.contains(sid) {
        Some(format!(
            "parameter '{sid}' is the id of an organ submodel of the library"
        ))
    } else {
        None
    }
}

pub fn start_id(sid: &str) -> Option<String> {
    (!is_sid(sid)).then(|| format!("start '{sid}': the id is not an SBML SId"))
}

pub fn start_value(sid: &str, value: f64, text: &str) -> Option<String> {
    (value.is_nan() || value < 0.)
        .then(|| format!("start '{sid}': must not be negative, got {text}"))
}

pub fn turnover(protein: &str, known: bool, regulated: bool) -> Option<String> {
    if !known {
        Some(format!(
            "turnover of {protein}: unknown protein '{protein}'"
        ))
    } else if !regulated {
        Some(format!(
            "turnover of {protein}: {protein} has no turnover state, no substance inactivates, induces or stabilises it in a process of the chemistry"
        ))
    } else {
        None
    }
}

#[derive(Clone, Copy)]
pub enum Rate<'a> {
    Turnover(&'a str),
    BileTransit,
}

impl Rate<'_> {
    pub fn location(self) -> String {
        match self {
            Self::Turnover(protein) => format!("turnover of {protein}"),
            Self::BileTransit => "bile_transit".into(),
        }
    }

    pub fn name(self) -> &'static str {
        match self {
            Self::Turnover(_) => "kdeg",
            Self::BileTransit => "k_bile",
        }
    }

    pub fn formula_problem(self) -> String {
        format!("{}: a number or a Value, not a Formula", self.location())
    }

    pub fn unit_problem(self, unit: &str, fitted: bool) -> Option<String> {
        match (self, unit) {
            (_, "1/min") => None,
            (Self::BileTransit, _) => Some(format!("bile_transit: must be in 1/min, got {unit}")),
            (Self::Turnover(_), "1/hr") if fitted => Some(format!(
                "{}: a fitted value with its uncertainty is in 1/min, the unit of kdeg_<protein>",
                self.location()
            )),
            (Self::Turnover(_), "1/hr") => None,
            (Self::Turnover(_), _) => Some(format!(
                "{}: must be in 1/hr or 1/min, got {unit}",
                self.location()
            )),
        }
    }
}

pub fn deltas(ids: &[String]) -> Vec<String> {
    let mut problems = Vec::new();
    problems.extend(duplicates("deltas", ids));
    for id in ids {
        if !is_sid(id) {
            problems.push(format!("delta '{id}': the id is not an SBML SId"));
        }
    }
    problems
}

pub fn readouts(ids: &[String], known: &HashSet<String>) -> Vec<String> {
    let mut problems = Vec::new();
    problems.extend(duplicates("readouts", ids));
    let mut seen = HashSet::new();
    for id in ids {
        if seen.insert(id) && !known.contains(id) {
            problems.push(format!(
                "readout '{id}' is no readout of the library: `Alumen_<s>`, \
                 `Rabs_<s>`, `Reff_<s>`, `Rfeces_<s>`, `Aabs_<s>` or `Fa_<s>` of the \
                 intestine, `Adose_<s>`, `Frec_urine_<s>`, `Frec_feces_<s>` or \
                 `Frec_breath_<s>` of the body, of a substance of the definition"
            ));
        }
    }
    problems
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn repeated_invalid_ids() {
        let ids = ["9", "-", "9", "-", "-"].map(String::from);
        let problems = deltas(&ids);
        assert_eq!(problems[0], "duplicate deltas: ['-', '9']");
        assert_eq!(problems.len(), 6);
        let problems = readouts(&ids, &HashSet::new());
        assert_eq!(problems.len(), 3);
        assert!(problems[1].starts_with("readout '9'"));
    }

    #[test]
    fn turnover_allows_hourly_rates_only_when_unfitted() {
        let rate = Rate::Turnover("CYP");
        assert!(rate.unit_problem("1/hr", false).is_none());
        assert!(rate.unit_problem("1/hr", true).is_some());
        assert!(rate.unit_problem("1/min", true).is_none());
        assert!(Rate::BileTransit.unit_problem("1/hr", false).is_some());
    }

    #[test]
    fn nonnegative_starts() {
        assert!(start_value("x", -0., "-0.0").is_none());
        assert_eq!(
            start_value("x", f64::NAN, "nan").as_deref(),
            Some("start 'x': must not be negative, got nan")
        );
    }
}
