//! Substance mechanism checks. Organ mappings retain declaration order for diagnostics.
use super::quoted;
use std::collections::BTreeSet;

/// A quantity may be absent, a formula, or a number. Preserve the source
/// spelling of numbers so integer and floating point diagnostics stay distinct.
#[derive(Default)]
pub enum Quantity {
    #[default]
    Absent,
    Formula(Option<String>),
    Number {
        value: f64,
        text: String,
        unit: Option<String>,
    },
}

impl Quantity {
    pub fn present(&self) -> bool {
        !matches!(self, Self::Absent)
    }

    fn positive(&self, errors: &mut Vec<String>, at: &str, name: &str, expected: Option<&str>) {
        let given = match self {
            Self::Absent => return,
            Self::Formula(unit) => unit,
            Self::Number { value, text, unit } => {
                if *value <= 0.0 || value.is_nan() {
                    errors.push(Self::positive_error(at, name, text));
                }
                unit
            }
        };
        if let (Some(given), Some(expected)) = (given, expected) {
            Self::check_unit(errors, at, name, given, expected);
        }
    }

    pub fn positive_error(at: &str, name: &str, text: &str) -> String {
        format!("{at}: {name} must be positive, got {text}")
    }

    pub fn check_unit(errors: &mut Vec<String>, at: &str, name: &str, given: &str, expected: &str) {
        if given != expected {
            errors.push(format!("{at}: {name} must be in {expected}, got {given}"));
        }
    }

    fn fraction(&self, errors: &mut Vec<String>, sid: &str, name: &str, open_low: bool) {
        if let Self::Number { value, text, .. } = self
            && (!(0.0..=1.0).contains(value) || (open_low && *value == 0.0))
        {
            let interval = if open_low { "(0, 1]" } else { "[0, 1]" };
            errors.push(format!("{sid}: {name} must be in {interval}, got {text}"));
        }
    }
}

pub struct Interaction {
    pub protein: String,
    pub known: bool,
    pub action: Action,
}

pub enum Action {
    Inhibition {
        kind: String,
        ki: Quantity,
        kiu: Quantity,
        kinact: Quantity,
    },
    Induction {
        emax: Quantity,
        ec50: Quantity,
    },
    Stabilisation {
        ki: Quantity,
    },
}

impl Action {
    fn name(&self) -> &'static str {
        match self {
            Self::Inhibition { .. } => "inhibition",
            Self::Induction { .. } => "induction",
            Self::Stabilisation { .. } => "stabilisation",
        }
    }
}

/// Interactions in declaration order, grouped by inhibition, induction and stabilisation.
pub fn interactions(sid: &str, records: &[Interaction]) -> Vec<String> {
    let mut errors = Vec::new();
    for r in records {
        if !r.known {
            errors.push(format!(
                "{sid}: unknown protein '{}' ({})",
                r.protein,
                r.action.name()
            ));
        }
    }
    for kind in ["inhibition", "induction", "stabilisation"] {
        let mut seen = BTreeSet::new();
        let mut duplicates = BTreeSet::new();
        for r in records {
            if r.action.name() == kind && !seen.insert(&r.protein) {
                duplicates.insert(r.protein.clone());
            }
        }
        if !duplicates.is_empty() {
            errors.push(format!(
                "{sid}: several {kind}s of {}",
                quoted(&duplicates.into_iter().collect::<Vec<_>>())
            ));
        }
    }
    for r in records {
        let protein = &r.protein;
        match &r.action {
            Action::Inhibition {
                kind,
                ki,
                kiu,
                kinact,
            } => {
                let at = format!("{sid} ({kind} inhibition of {protein})");
                if kiu.present() != (kind == "mixed") {
                    errors.push(format!(
                        "{at}: kiu is required for a mixed inhibition and only there"
                    ));
                }
                if kinact.present() != (kind == "mechanism") {
                    errors.push(format!(
                        "{at}: kinact is required for a mechanism-based inhibition and only there"
                    ));
                }
                ki.positive(&mut errors, &at, "ki", None);
                kiu.positive(&mut errors, &at, "kiu", None);
                kinact.positive(&mut errors, &at, "kinact", None);
            }
            Action::Induction { emax, ec50 } => {
                let at = format!("{sid} (induction of {protein})");
                emax.positive(&mut errors, &at, "emax", None);
                ec50.positive(&mut errors, &at, "ec50", None);
            }
            Action::Stabilisation { ki } => {
                ki.positive(
                    &mut errors,
                    &format!("{sid} (stabilisation of {protein})"),
                    "ki",
                    None,
                );
            }
        }
    }
    errors
}

#[derive(Default)]
pub struct Erythrocytes {
    pub mode: String,
    pub bp: Quantity,
    pub kbc: Quantity,
    pub k_exchange: Quantity,
}

impl Erythrocytes {
    fn check(&self, sid: &str, errors: &mut Vec<String>) {
        let before = errors.len();
        self.bp.positive(errors, sid, "bp", None);
        self.kbc.positive(errors, sid, "kbc", None);
        self.k_exchange.positive(errors, sid, "k_exchange", None);
        if errors.len() != before {
            return;
        }
        if self.mode == "equilibrium" {
            if self.bp.present() == self.kbc.present() {
                errors.push(format!(
                    "{sid}: equilibrium erythrocytes need exactly one of bp and kbc"
                ));
            } else if self.k_exchange.present() {
                errors.push(format!(
                    "{sid}: equilibrium erythrocytes have no k_exchange"
                ));
            }
        } else if !self.kbc.present() || !self.k_exchange.present() {
            errors.push(format!(
                "{sid}: kinetic erythrocytes need kbc and k_exchange"
            ));
        } else if self.bp.present() {
            errors.push(format!("{sid}: kinetic erythrocytes have no bp"));
        }
    }
}

pub struct Reabsorption {
    pub urine: bool,
    pub threshold: Quantity,
    pub n: Quantity,
}

pub struct Exhalation {
    pub partition: Quantity,
    pub clearance: Quantity,
    pub species: String,
    pub respiration_species: Vec<String>,
}

impl Exhalation {
    fn check(&self, sid: &str, kinetic: bool, errors: &mut Vec<String>) {
        let at = format!("{sid} (exhalation)");
        if self.partition.present() == self.clearance.present() {
            errors.push(format!("{at}: exactly one of partition (the blood to air partition coefficient of a volatile substance) and clearance (the clearance of the plasma of the lung) states the exhalation"));
            return;
        }
        self.partition
            .positive(errors, &at, "partition", Some("dimensionless"));
        self.clearance
            .positive(errors, &at, "clearance", Some("l/min"));
        if self.partition.present() {
            if !self.respiration_species.contains(&self.species) {
                errors.push(format!("{at}: a partition coefficient needs the alveolar ventilation of the library, which the {} does not have (the respiration of {}); state the clearance", self.species, self.respiration_species.join(", ")));
            }
            if kinetic {
                errors.push(format!("{at}: a partition coefficient needs a constant blood to plasma ratio, which kinetic erythrocytes do not have; give the substance erythrocytes in equilibrium or state the clearance"));
            }
        }
    }
}

#[derive(Default)]
pub struct Substance {
    pub mr: Quantity,
    pub fu: Quantity,
    pub fraction_reabsorbed: Quantity,
    pub reabsorption: Option<Reabsorption>,
    pub exhalation: Option<Exhalation>,
    pub baseline: Quantity,
    pub erythrocytes: Option<Erythrocytes>,
}

impl Substance {
    fn kinetic(&self) -> bool {
        self.erythrocytes
            .as_ref()
            .is_some_and(|e| e.mode == "kinetic")
    }

    pub fn check(&self, sid: &str, errors: &mut Vec<String>) {
        self.mr.positive(errors, sid, "mr", None);
        self.fu.fraction(errors, sid, "fu", true);
        self.fraction_reabsorbed
            .fraction(errors, sid, "fraction_reabsorbed", false);
        if let Some(r) = &self.reabsorption {
            let at = format!("{sid} (saturable reabsorption)");
            if !r.urine {
                errors.push(format!(
                    "{at}: no filtrate to reabsorb, the substance needs Excretion(urine=True)"
                ));
            }
            if !matches!(
                self.fraction_reabsorbed,
                Quantity::Number { value: 0.0, .. }
            ) {
                errors.push(format!("{at}: the constant fraction_reabsorbed must stay 0, the reabsorption replaces it"));
            }
            r.threshold
                .positive(errors, &at, "threshold", Some("mmole/liter"));
            r.n.positive(errors, &at, "n", Some("dimensionless"));
        }
        if let Some(e) = &self.exhalation {
            e.check(sid, self.kinetic(), errors);
        }
        self.baseline
            .positive(errors, sid, "baseline", Some("mmole/liter"));
        if let Some(ery) = &self.erythrocytes {
            ery.check(sid, errors);
        }
    }

    pub fn check_exchange(&self, sid: &str, mode: &str, errors: &mut Vec<String>) {
        if self.kinetic() && mode == "perfusion" {
            errors.push(format!("{sid}: kinetic erythrocytes need a distribution with exchange, not mode 'perfusion'"));
        }
    }
}

pub enum Coefficients {
    Explicit {
        value: Quantity,
        interstitial: Quantity,
        overrides: Vec<(String, Quantity)>,
    },
    Method {
        factor: Quantity,
    },
}

#[derive(Default)]
pub struct Distribution {
    pub mode: String,
    pub entered: Option<Vec<String>>,
    pub all_organs: Vec<String>,
    pub ftissue: Quantity,
    pub ps: Vec<(String, Quantity)>,
    pub ps_per_volume: bool,
    pub carriers: Vec<String>,
    pub ckd_floor: Vec<(String, String)>,
    /// The organs with a `Transport` of the substance, which have the full form.
    pub transported: Vec<String>,
}

fn sorted<'a>(organs: impl Iterator<Item = &'a String>) -> Vec<String> {
    let mut result: Vec<_> = organs.cloned().collect();
    result.sort();
    result
}

impl Distribution {
    pub fn check(&self, sid: &str, kp: &Coefficients, errors: &mut Vec<String>) {
        let has_ps = |organ: &String| self.ps.iter().any(|(o, _)| o == organ);
        if matches!(self.mode.as_str(), "tissue" | "permeability") && !self.ftissue.present() {
            let entered = self
                .entered
                .as_ref()
                .filter(|v| !v.is_empty())
                .unwrap_or(&self.all_organs);
            let shared = sorted(
                entered
                    .iter()
                    .filter(|o| !has_ps(o) && !self.carriers.contains(o)),
            );
            if !shared.is_empty() {
                errors.push(format!(
                    "{sid}: mode '{}' requires ftissue for the organs without ps: {}",
                    self.mode,
                    quoted(&shared)
                ));
            }
        }
        let both = sorted(self.carriers.iter().filter(|o| has_ps(o)));
        if !both.is_empty() {
            errors.push(format!("{sid}: the organs {} are in carriers and have a ps: the membrane of an organ of carriers has no passive exchange", quoted(&both)));
        }
        if self.mode == "perfusion" {
            let ignored = sorted(
                self.ps
                    .iter()
                    .map(|(o, _)| o)
                    .filter(|o| !self.transported.contains(o)),
            );
            if !ignored.is_empty() {
                errors.push(format!("{sid}: ps for the organs {} in mode 'perfusion' without a Transport of '{sid}' there: the organ has one species and no exchange between plasma and tissue, so the ps would be ignored", quoted(&ignored)));
            }
        }
        for (organ, reason) in &self.ckd_floor {
            if reason.trim().is_empty() {
                errors.push(format!("{sid}: ckd_floor '{organ}' needs the reason why the model accepts the floor of the cell partition in chronic kidney disease"));
            }
        }
        match kp {
            Coefficients::Explicit {
                value,
                interstitial,
                overrides,
            } => {
                value.positive(errors, sid, "Kp", None);
                interstitial.positive(errors, sid, "Kp interstitial", None);
                if value.present() && interstitial.present() {
                    errors.push(format!("{sid}: Kp value and interstitial exclude each other: with interstitial every organ without an override has its share, no organ reads Kp_{sid}"));
                }
                for (o, q) in overrides {
                    q.positive(errors, sid, &format!("Kp override '{o}'"), None);
                }
            }
            Coefficients::Method { factor } => factor.positive(errors, sid, "factor", None),
        }
        self.ftissue.positive(errors, sid, "ftissue", None);
        let unit = if self.ps_per_volume { "1/min" } else { "l/min" };
        for (o, q) in &self.ps {
            q.positive(errors, sid, &format!("ps '{o}'"), Some(unit));
        }
        if let Some(entered) = &self.entered {
            let mut check = |name: &str, keys: Vec<&String>| {
                let outside = sorted(keys.into_iter().filter(|o| !entered.contains(o)));
                if !outside.is_empty() {
                    errors.push(format!(
                        "{sid}: {name} for organs not entered: {}",
                        quoted(&outside)
                    ));
                }
            };
            check("ps", self.ps.iter().map(|(o, _)| o).collect());
            check("carriers", self.carriers.iter().collect());
            check("ckd_floor", self.ckd_floor.iter().map(|(o, _)| o).collect());
            if let Coefficients::Explicit { overrides, .. } = kp {
                check("override", overrides.iter().map(|(o, _)| o).collect());
            }
        }
        let missing = sorted(
            self.carriers
                .iter()
                .filter(|o| !self.transported.contains(o)),
        );
        if !missing.is_empty() {
            errors.push(format!("{sid}: the organs {} of carriers have no Transport of '{sid}': without a passive exchange nothing would reach the cells", quoted(&missing)));
        }
    }

    /// Resolve built organs lazily. Only an explicit Kp without a default needs them.
    pub fn coverage<E>(
        &self,
        sid: &str,
        kp: &Coefficients,
        fu: &Quantity,
        built: impl FnOnce() -> Result<Vec<String>, E>,
    ) -> Result<Option<String>, E> {
        if let Coefficients::Explicit {
            value,
            interstitial,
            overrides,
        } = kp
        {
            if interstitial.present() {
                if matches!(fu, Quantity::Formula(_)) {
                    return Ok(Some(format!(
                        "{sid}: Kp interstitial needs the fu as a number, the interstitial shares are numbers of the reference individuals"
                    )));
                }
            } else if !value.present() {
                let missing = sorted(built()?.iter().filter(|o| {
                    self.entered.as_ref().is_none_or(|v| v.contains(o))
                        && !overrides.iter().any(|(key, _)| key == *o)
                }));
                if !missing.is_empty() {
                    return Ok(Some(format!(
                        "{sid}: Kp without a value needs an override of every organ it enters (or interstitial): {}",
                        quoted(&missing)
                    )));
                }
            }
        }
        Ok(None)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn number(value: f64) -> Quantity {
        Quantity::Number {
            value,
            text: value.to_string(),
            unit: None,
        }
    }

    #[test]
    fn interactions_report_unknowns_then_duplicates_then_constants() {
        let inhibition = || Interaction {
            protein: "X".into(),
            known: false,
            action: Action::Inhibition {
                kind: "mixed".into(),
                ki: number(1.0),
                kiu: Quantity::Absent,
                kinact: Quantity::Absent,
            },
        };
        let problems = interactions("a", &[inhibition(), inhibition()]);
        assert_eq!(
            problems,
            [
                "a: unknown protein 'X' (inhibition)",
                "a: unknown protein 'X' (inhibition)",
                "a: several inhibitions of ['X']",
                "a (mixed inhibition of X): kiu is required for a mixed inhibition and only there",
                "a (mixed inhibition of X): kiu is required for a mixed inhibition and only there",
            ]
        );
    }

    #[test]
    fn zero_is_valid_for_reabsorption_only() {
        let s = Substance {
            fu: number(0.0),
            fraction_reabsorbed: number(0.0),
            reabsorption: Some(Reabsorption {
                urine: true,
                threshold: number(1.0),
                n: number(1.0),
            }),
            ..Default::default()
        };
        let mut errors = Vec::new();
        s.check("a", &mut errors);
        assert_eq!(errors, ["a: fu must be in (0, 1], got 0"]);
    }

    #[test]
    fn partition_requires_ventilation_and_constant_blood_ratio() {
        let s = Substance {
            exhalation: Some(Exhalation {
                partition: Quantity::Formula(Some("l/min".into())),
                clearance: Quantity::Absent,
                species: "rat".into(),
                respiration_species: vec!["human".into()],
            }),
            erythrocytes: Some(Erythrocytes {
                mode: "kinetic".into(),
                bp: number(-1.0),
                ..Default::default()
            }),
            ..Default::default()
        };
        let mut errors = Vec::new();
        s.check("a", &mut errors);
        assert_eq!(errors.len(), 4);
        assert_eq!(
            errors[0],
            "a (exhalation): partition must be in dimensionless, got l/min"
        );
        assert!(errors[1].contains("rat does not have"));
        assert!(errors[2].contains("constant blood to plasma ratio"));
        assert_eq!(errors[3], "a: bp must be positive, got -1");
    }

    #[test]
    fn perfusion_refuses_a_ps_without_a_transport() {
        let kp = Coefficients::Method {
            factor: Quantity::Absent,
        };
        let dist = |mode: &str| Distribution {
            mode: mode.into(),
            ftissue: number(1.0),
            ps: vec![("li".into(), number(1.0)), ("ki".into(), number(1.0))],
            ps_per_volume: true,
            transported: vec!["ki".into()],
            ..Default::default()
        };
        let mut errors = Vec::new();
        dist("perfusion").check("a", &kp, &mut errors);
        assert_eq!(
            errors,
            [
                "a: ps for the organs ['li'] in mode 'perfusion' without a Transport of 'a' there: the organ has one species and no exchange between plasma and tissue, so the ps would be ignored"
            ]
        );
        for mode in ["tissue", "permeability"] {
            let mut errors = Vec::new();
            dist(mode).check("a", &kp, &mut errors);
            assert_eq!(errors, Vec::<String>::new());
        }
    }

    #[test]
    fn coefficients_cover_only_built_entered_organs() {
        let dist = Distribution {
            entered: Some(vec!["li".into(), "ki".into(), "lu".into()]),
            ..Default::default()
        };
        let kp = Coefficients::Explicit {
            value: Quantity::Absent,
            interstitial: Quantity::Absent,
            overrides: vec![("li".into(), number(1.0))],
        };
        let result = dist.coverage("a", &kp, &Quantity::Absent, || {
            Ok::<_, ()>(vec!["li".into(), "ki".into(), "he".into()])
        });
        assert_eq!(result, Ok(Some("a: Kp without a value needs an override of every organ it enters (or interstitial): ['ki']".into())));
        let kp = Coefficients::Explicit {
            value: Quantity::Absent,
            interstitial: number(1.0),
            overrides: vec![],
        };
        assert_eq!(
            dist.coverage("a", &kp, &Quantity::Absent, || Err(())),
            Ok(None)
        );
    }
}
