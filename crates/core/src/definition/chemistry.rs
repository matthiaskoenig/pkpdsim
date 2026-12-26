//! Cross-check processes, plasma reactions and the compartments built for them.
use super::{is_sid, quoted};
use std::collections::{BTreeSet, HashMap, HashSet};

/// Process inputs and the diagnostics specific to its rate law or custom parameters.
#[derive(Default)]
pub struct Process {
    pub sid: String,
    pub used: Vec<String>,
    pub protein: Option<String>,
    pub custom_membrane: Option<(String, String)>,
    pub diagnostics: Vec<String>,
}

pub fn check_processes(
    processes: Vec<Process>,
    known: &HashSet<String>,
    proteins: &HashSet<String>,
) -> Vec<String> {
    let mut problems = Vec::new();
    let mut seen = HashSet::new();
    let mut duplicates = BTreeSet::new();
    for p in &processes {
        if !seen.insert(&p.sid) {
            duplicates.insert(p.sid.clone());
        }
    }
    if !duplicates.is_empty() {
        problems.push(format!(
            "duplicate process ids: {}",
            quoted(&duplicates.into_iter().collect::<Vec<_>>())
        ));
    }
    for p in processes {
        let sid = p.sid;
        if !is_sid(&sid) {
            problems.push(format!("process id '{sid}' is not an SBML SId"));
        }
        problems.extend(p.diagnostics);
        if let Some((organ, membrane)) = p.custom_membrane
            && organ != "li"
        {
            problems.push(format!(
                "{sid}: located in the {membrane} membrane of organ '{organ}', only the liver has its membranes as compartments"
            ));
        }
        let mut unknown: Vec<_> = p.used.into_iter().filter(|s| !known.contains(s)).collect();
        if !unknown.is_empty() {
            unknown.sort_unstable();
            problems.push(format!("{sid}: unknown substances {}", quoted(&unknown)));
        }
        if let Some(protein) = p.protein
            && !proteins.contains(&protein)
        {
            problems.push(format!("{sid}: unknown protein '{protein}'"));
        }
    }
    problems
}

pub fn plasma_collisions(processes: &HashSet<String>, plasma: &[String]) -> Vec<String> {
    plasma.iter().filter(|sid| processes.contains(*sid)).map(|sid| {
        format!("plasma reaction '{sid}': a process of the chemistry has the same id, the constants of the two would collide")
    }).collect()
}

#[derive(Default)]
pub struct Compartments(HashMap<String, HashSet<String>>);

impl Compartments {
    pub fn declare(&mut self, organ: String, organelle: String) {
        self.0.entry(organ).or_default().insert(organelle);
    }

    pub fn has_organ(&self, organ: &str) -> bool {
        self.0.contains_key(organ)
    }

    pub fn check_reaction(
        &self,
        sid: &str,
        organ: &str,
        organelle: &str,
        part: &str,
    ) -> Vec<String> {
        let mut problems = Vec::new();
        // Cytosol is implicit whenever an organ has any organelles.
        if !self
            .0
            .get(organ)
            .is_some_and(|set| organelle == "cyto" || set.contains(organelle))
        {
            problems.push(format!(
                "Custom reaction '{sid}': the organ '{organ}' has no subcellular compartment '{organelle}', declare it with `PBPKDefinition.subcellular`"
            ));
        }
        if part != "ic" {
            problems.push(format!(
                "Custom reaction '{sid}': a reaction of an organelle is one of the cells (`Part.INTRACELLULAR`), not of the part '{part}'"
            ));
        }
        problems
    }
}

pub enum Component {
    Replaced,
    Standard,
    ZonatedLiver,
    Variant(String),
}

pub fn subcellular_problem(organ: &str, component: Component) -> Option<String> {
    let location = format!("the subcellular compartments of organ '{organ}'");
    match component {
        Component::Replaced => Some(format!(
            "{location}: the organ is not built, the intestine replaces it"
        )),
        Component::Variant(name) => Some(format!(
            "{location}: the variant '{name}' builds no subcellular compartments, they are in the cells of a standard organ or of the zonated liver"
        )),
        Component::Standard | Component::ZonatedLiver => None,
    }
}

pub enum PoolSite {
    Replaced,
    Variant(String),
    Standard { tissue: String },
}

pub fn pool_problem(substance: &str, organ: &str, site: PoolSite) -> Option<String> {
    let location = format!("slow pool of '{substance}': organ '{organ}'");
    match site {
        PoolSite::Replaced => Some(format!(
            "{location} is not built, the intestine replaces it"
        )),
        PoolSite::Variant(name) => Some(format!(
            "{location} is the variant '{name}', the slow pool is placed in the standard organ"
        )),
        PoolSite::Standard { tissue } if tissue != "merged" => Some(format!(
            "{location} has no merged tissue of the substance (its tissue is '{tissue}'), the pool lies in the volume of the merged tissue (Mode.TISSUE, no transport of the substance in the organ)"
        )),
        PoolSite::Standard { .. } => None,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn process_diagnostics_keep_order_and_multiplicity() {
        let mut processes = vec![Process {
            sid: "1".into(),
            used: vec!["z".into(), "a".into(), "z".into()],
            diagnostics: vec!["rate".into()],
            ..Default::default()
        }];
        for sid in ["b", "b", "a", "a", "a"] {
            processes.push(Process {
                sid: sid.into(),
                ..Default::default()
            });
        }
        assert_eq!(
            check_processes(processes, &HashSet::new(), &HashSet::new()),
            [
                "duplicate process ids: ['a', 'b']",
                "process id '1' is not an SBML SId",
                "rate",
                "1: unknown substances ['a', 'z', 'z']",
            ]
        );
    }

    #[test]
    fn cytosol_is_implicit_only_in_an_organ_with_organelles() {
        let mut compartments = Compartments::default();
        compartments.declare("li".into(), "mito".into());
        assert!(
            compartments
                .check_reaction("r", "li", "cyto", "ic")
                .is_empty()
        );
        assert_eq!(
            compartments.check_reaction("r", "ki", "cyto", "pl").len(),
            2
        );
    }
}
