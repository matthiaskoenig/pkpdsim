//! Whole-tissue to plasma partition coefficients (Rodgers & Rowland and Berezhkovskiy).
use serde::Deserialize;
use thiserror::Error;

/// Threshold for binding to acidic phospholipids.
pub const AP_PKA: f64 = 7.0;

/// Reference values supplied by the caller from tissue_composition.toml.
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Constants {
    pub plasma_ph: f64,
    pub plasma_f_nl: f64,
    pub plasma_f_np: f64,
    pub intracellular_ph: f64,
    pub erythrocytes_ph: f64,
    pub erythrocytes_f_iw: f64,
    pub erythrocytes_f_nl: f64,
    pub erythrocytes_f_np: f64,
    pub erythrocytes_ap: f64,
    pub vo_slope: f64,
    pub vo_intercept: f64,
}

/// Volume fractions, protein ratios and acidic phospholipids (mg/g).
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Composition {
    pub tissue: String,
    pub f_ew: f64,
    pub f_iw: f64,
    pub f_nl: f64,
    pub f_np: f64,
    pub albumin: f64,
    pub lipoprotein: f64,
    pub ap: f64,
}

/// One substance and reference individual, evaluated across all requested tissues.
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Request {
    pub compound: String,
    pub logp: f64,
    pub pka: Vec<f64>,
    pub fu: f64,
    pub bp: Option<f64>,
    pub hct: f64,
    pub tissues: Vec<Composition>,
    pub constants: Constants,
}

#[derive(Debug, Error)]
pub enum KpError {
    #[error("Invalid partition coefficient JSON: {0}")]
    Json(#[from] serde_json::Error),
    #[error("{0}")]
    Invalid(&'static str),
}

use KpError::Invalid;

enum Ionisation {
    Neutral,
    Acid(Vec<f64>),
    Base(Vec<f64>),
    Zwitterion(f64, f64),
    Ampholyte(f64, f64),
}

impl Ionisation {
    fn new(compound: &str, logp: f64, mut pka: Vec<f64>) -> Result<Self, KpError> {
        if pka.len() > 128 {
            return Err(Invalid("at most 128 pKa values per request"));
        }
        if !logp.is_finite() || !pka.iter().all(|v| v.is_finite()) {
            return Err(Invalid("logP and pKa must be finite"));
        }
        match compound {
            "neutral" if pka.is_empty() => Ok(Self::Neutral),
            "neutral" => Err(Invalid("a neutral compound has no pKa")),
            "acid" | "base" if pka.is_empty() => {
                Err(Invalid("an acid or a base needs at least one pKa"))
            }
            "acid" => {
                pka.sort_unstable_by(f64::total_cmp);
                Ok(Self::Acid(pka))
            }
            "base" => {
                pka.sort_unstable_by(|a, b| b.total_cmp(a));
                Ok(Self::Base(pka))
            }
            "zwitterion" => match pka.as_slice() {
                &[acidic, basic] if acidic < basic => Ok(Self::Zwitterion(acidic, basic)),
                _ => Err(Invalid(
                    "a zwitterion needs two pKa values (acidic, basic) with acidic < basic",
                )),
            },
            "ampholyte" => match pka.as_slice() {
                &[acidic, basic] if acidic > basic => Ok(Self::Ampholyte(acidic, basic)),
                _ => Err(Invalid(
                    "an ordinary ampholyte needs two pKa values (acidic, basic) with acidic > basic",
                )),
            },
            _ => Err(Invalid(
                "expected neutral, acid, base, zwitterion or ampholyte",
            )),
        }
    }

    fn binds_phospholipids(&self) -> bool {
        match self {
            Self::Base(pka) => pka[0] >= AP_PKA,
            Self::Zwitterion(_, basic) | Self::Ampholyte(_, basic) => *basic >= AP_PKA,
            _ => false,
        }
    }

    /// For an ordinary ampholyte, only the cation binds to acidic phospholipids.
    fn binding_ratio(&self, ph: f64, total: f64) -> f64 {
        match self {
            Self::Ampholyte(_, basic) => 10f64.powf(basic - ph),
            _ => total - 1.0,
        }
    }

    /// Total to neutral concentration at the specified pH.
    fn ratio(&self, ph: f64) -> Result<f64, KpError> {
        let ratio = match self {
            Self::Neutral => 1.0,
            Self::Zwitterion(acidic, basic) | Self::Ampholyte(acidic, basic) => {
                1.0 + 10f64.powf(ph - acidic) + 10f64.powf(basic - ph)
            }
            Self::Acid(pka) | Self::Base(pka) => {
                let mut sum = 0.0;
                let mut total = 1.0;
                for (i, p) in pka.iter().enumerate() {
                    sum += p;
                    let delta = (i + 1) as f64 * ph - sum;
                    total += 10f64.powf(if matches!(self, Self::Acid(_)) {
                        delta
                    } else {
                        -delta
                    });
                }
                total
            }
        };
        finite(ratio)
    }
}

fn finite(value: f64) -> Result<f64, KpError> {
    if value.is_finite() {
        Ok(value)
    } else {
        Err(Invalid("non-finite partition coefficient value"))
    }
}

fn lipids(p: f64, f_nl: f64, f_np: f64, y: f64) -> f64 {
    (p * f_nl + (0.3 * p + 0.7) * f_np) / y
}

fn validate_fractions(fractions: &[f64]) -> Result<(), KpError> {
    if fractions.iter().all(|v| (0.0..=1.0).contains(v)) {
        Ok(())
    } else {
        Err(Invalid("volume fractions must be between zero and one"))
    }
}

/// Water, neutral lipid and phospholipid volume fractions in that order.
pub type Fractions = [f64; 3];

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
pub struct BerezhkovskiyTissue {
    pub adipose: bool,
    pub fractions: Fractions,
}

/// Modified Poulin and Theil method (Utsey 2020, equations 2a and 2b).
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
pub struct BerezhkovskiyRequest {
    pub compound: String,
    pub logp: f64,
    pub pka: Vec<f64>,
    pub fu: f64,
    pub plasma: Fractions,
    pub plasma_ph: f64,
    pub vo_slope: f64,
    pub vo_intercept: f64,
    pub binding_ratio: f64,
    pub tissues: Vec<BerezhkovskiyTissue>,
}

/// Scale both capacities by plasma fu to avoid division by a small fu.
fn capacity(
    [water, neutral, phospholipid]: Fractions,
    partition: f64,
    fu: f64,
    binding: f64,
) -> f64 {
    water * (fu + binding * (1.0 - fu))
        + fu * (partition * (neutral + 0.3 * phospholipid) + 0.7 * phospholipid)
}

/// Evaluate all tissues using one reference plasma and one partition per phase.
pub fn berezhkovskiy(r: BerezhkovskiyRequest) -> Result<Vec<f64>, KpError> {
    let ion = Ionisation::new(&r.compound, r.logp, r.pka)?;
    validate_batch(r.tissues.len(), r.fu)?;
    validate_fractions(&r.plasma)?;
    if !(0.0..=14.0).contains(&r.plasma_ph)
        || !r.vo_slope.is_finite()
        || !r.vo_intercept.is_finite()
        || !r.binding_ratio.is_finite()
        || r.binding_ratio < 0.0
    {
        return Err(Invalid("invalid partition reference constants"));
    }
    let octanol = finite(10f64.powf(r.logp))?;
    let oil = if r.tissues.iter().any(|t| t.adipose) {
        finite(10f64.powf(r.vo_slope * r.logp + r.vo_intercept) / ion.ratio(r.plasma_ph)?)?
    } else {
        0.0
    };
    let plasma = [octanol, oil].map(|p| capacity(r.plasma, p, r.fu, 1.0));
    r.tissues
        .iter()
        .map(|t| {
            validate_fractions(&t.fractions)?;
            let partition = if t.adipose { oil } else { octanol };
            let denominator = finite(plasma[usize::from(t.adipose)])?;
            if denominator <= 0.0 {
                return Err(Invalid("plasma capacity must be positive"));
            }
            finite(capacity(t.fractions, partition, r.fu, r.binding_ratio) / denominator)
        })
        .collect()
}

fn validate_batch(count: usize, fu: f64) -> Result<(), KpError> {
    if count > 1024 {
        return Err(Invalid("at most 1024 tissues per request"));
    }
    if !(fu > 0.0 && fu <= 1.0) {
        return Err(Invalid("expected 0 < fu <= 1"));
    }
    Ok(())
}

/// Validate compound chemistry and determine acidic phospholipid binding.
pub fn binds_phospholipids(compound: &str, logp: f64, pka: Vec<f64>) -> Result<bool, KpError> {
    Ok(Ionisation::new(compound, logp, pka)?.binds_phospholipids())
}

/// Kp = Kpu * fu, in input order. The method factor is applied by the model.
pub fn rodgers_rowland(request: Request) -> Result<Vec<f64>, KpError> {
    let Request {
        compound,
        logp,
        pka,
        fu,
        bp,
        hct,
        tissues,
        constants: c,
    } = request;
    validate_batch(tissues.len(), fu)?;
    let ion = Ionisation::new(&compound, logp, pka)?;
    if !(0.0..=1.0).contains(&hct) {
        return Err(Invalid("expected 0 <= HCT <= 1"));
    }
    if bp.is_some_and(|v| !v.is_finite() || v <= 0.0) {
        return Err(Invalid("blood to plasma ratio must be finite and positive"));
    }
    validate_fractions(&[
        c.plasma_f_nl,
        c.plasma_f_np,
        c.erythrocytes_f_iw,
        c.erythrocytes_f_nl,
        c.erythrocytes_f_np,
    ])?;
    if ![c.plasma_ph, c.intracellular_ph, c.erythrocytes_ph]
        .iter()
        .all(|v| (0.0..=14.0).contains(v))
        || finite(c.erythrocytes_ap)? <= 0.0
        || !c.vo_slope.is_finite()
        || !c.vo_intercept.is_finite()
    {
        return Err(Invalid("invalid partition reference constants"));
    }
    let p = finite(10f64.powf(logp))?;
    let x = ion.ratio(c.intracellular_ph)?;
    let y = ion.ratio(c.plasma_ph)?;
    let binds = ion.binds_phospholipids();
    let charged = ion.binding_ratio(c.intracellular_ph, x);
    // Infer a single binding affinity from blood cells or plasma for all tissues.
    let affinity = if binds {
        let bp = bp.ok_or(Invalid("Rodgers & Rowland: a substance which binds to the acidic phospholipids (a base with pKa >= 7) needs its blood to plasma ratio."))?;
        if hct == 0.0 {
            return Err(Invalid("acidic phospholipid binding requires positive HCT"));
        }
        let kpu_bc = (hct - 1.0 + bp) / (hct * fu);
        let x_bc = ion.ratio(c.erythrocytes_ph)?;
        let lipids_bc = lipids(p, c.erythrocytes_f_nl, c.erythrocytes_f_np, y);
        (kpu_bc - x_bc * c.erythrocytes_f_iw / y - lipids_bc) * y
            / (c.erythrocytes_ap * ion.binding_ratio(c.erythrocytes_ph, x_bc))
    } else {
        1.0 / fu - 1.0 - lipids(p, c.plasma_f_nl, c.plasma_f_np, y)
    };
    let affinity = finite(affinity)?.max(0.0);
    tissues
        .iter()
        .map(|t| {
            validate_fractions(&[t.f_ew, t.f_iw, t.f_nl, t.f_np])?;
            if ![t.ap, t.albumin, t.lipoprotein]
                .iter()
                .all(|v| v.is_finite() && *v >= 0.0)
            {
                return Err(Invalid(
                    "tissue binding ratios and concentrations must be finite and nonnegative",
                ));
            }
            let partition = if t.tissue == "adipose" {
                10f64.powf(c.vo_slope * logp + c.vo_intercept)
            } else {
                p
            };
            let unbound = x * t.f_iw / y + t.f_ew + lipids(partition, t.f_nl, t.f_np, y);
            let bound = if binds {
                affinity * t.ap * charged / y
            } else if matches!(ion, Ionisation::Neutral) {
                affinity * t.lipoprotein
            } else {
                affinity * t.albumin
            };
            finite((unbound + bound) * fu)
        })
        .collect()
}

/// Browser entry point. Bound input size before allocating tissue and pKa arrays.
/// Non-finite results are rejected before JSON serialization.
fn partition_json<T: serde::de::DeserializeOwned>(
    request: &str,
    calculate: fn(T) -> Result<Vec<f64>, KpError>,
) -> Result<String, KpError> {
    if request.len() > 1024 * 1024 {
        return Err(Invalid("partition request too large"));
    }
    let values = calculate(serde_json::from_str(request)?)?;
    Ok(serde_json::to_string(&values)?)
}

pub fn rodgers_rowland_json(request: &str) -> Result<String, KpError> {
    partition_json(request, rodgers_rowland)
}

pub fn berezhkovskiy_json(request: &str) -> Result<String, KpError> {
    partition_json(request, berezhkovskiy)
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;

    fn request() -> serde_json::Value {
        serde_json::from_str(include_str!("../tests/fixtures/kp.json")).unwrap()
    }

    #[test]
    fn berezhkovskiy_batch_and_validation() {
        let request = json!({
            "compound": "acid", "logp": 2.0, "pka": [4.0], "fu": 0.1,
            "plasma": [0.95, 0.0035, 0.0023], "plasma_ph": 7.4,
            "vo_slope": 1.115, "vo_intercept": -1.35, "binding_ratio": 0.5,
            "tissues": [
                {"adipose": false, "fractions": [0.751, 0.0348, 0.0252]},
                {"adipose": true, "fractions": [0.18, 0.79, 0.002]}
            ]
        });
        let result = berezhkovskiy_json(&request.to_string()).unwrap();
        let kp: [f64; 2] = serde_json::from_str(&result).unwrap();
        assert!((kp[0] - 0.845123434950).abs() < 1e-12);
        assert!((kp[1] - 0.104591253563).abs() < 1e-12);
        for (key, value) in [
            ("plasma", json!([0, 0, 0])),
            ("plasma_ph", json!(15)),
            ("binding_ratio", json!(-1)),
            ("fu", json!(0)),
            ("logp", json!(400)),
            ("pka", json!(vec![1; 129])),
            ("tissues", json!(vec![request["tissues"][0].clone(); 1025])),
        ] {
            let mut input = request.clone();
            input[key] = value;
            assert!(berezhkovskiy_json(&input.to_string()).is_err(), "{key}");
        }
        let mut input = request;
        input["tissues"][1]["fractions"][0] = json!(-0.1);
        assert!(berezhkovskiy_json(&input.to_string()).is_err());
    }

    #[test]
    fn ampholyte_binding_tracks_only_the_cation() {
        let mut input = request();
        input["compound"] = json!("ampholyte");
        input["pka"] = json!([7.8, 7.2]);
        let muscle = |bp: f64| {
            let mut input = input.clone();
            input["bp"] = json!(bp);
            rodgers_rowland(serde_json::from_value(input).unwrap()).unwrap()[0]
        };
        let ap = input["tissues"][0]["ap"].as_f64().unwrap();
        let expected = ap / 0.5 * 10f64.powf(7.22 - 7.0);
        assert!((muscle(2.45) - muscle(2.0) - expected).abs() < 1e-12);
        assert!(binds_phospholipids("ampholyte", 2.0, vec![7.2, 7.8]).is_err());
    }

    #[test]
    fn matches_python_reference_in_tissue_order() {
        for (compound, pka, expected) in [
            (
                "neutral",
                json!([]),
                [0.305905097198465, 0.4987303173989087],
            ),
            (
                "acid",
                json!([7, 2, 5]),
                [0.0895490098922566, 0.06913427671562458],
            ),
            (
                "base",
                json!([7, 2, 5]),
                [7.91536414862081, 2.3226992980550834],
            ),
            (
                "zwitterion",
                json!([3, 8]),
                [2.9907915000614596, 0.7923395160559903],
            ),
        ] {
            let mut input = request();
            input["compound"] = json!(compound);
            input["pka"] = pka;
            let output = rodgers_rowland_json(&input.to_string()).unwrap();
            let values: [f64; 2] = serde_json::from_str(&output).unwrap();
            for (actual, reference) in values.iter().zip(expected) {
                assert!((actual - reference).abs() < 1e-12, "{compound}: {actual}");
            }
        }
    }

    #[test]
    fn rejects_invalid_fractions_and_oversized_batches() {
        let mut input = request();
        input["tissues"][0]["f_iw"] = json!(1.1);
        assert!(rodgers_rowland_json(&input.to_string()).is_err());
        let mut input = request();
        input["tissues"] = json!(vec![input["tissues"][0].clone(); 1025]);
        assert!(matches!(
            rodgers_rowland_json(&input.to_string()),
            Err(KpError::Invalid(_))
        ));
        let oversized = " ".repeat(1024 * 1024 + 1);
        assert!(matches!(
            rodgers_rowland_json(&oversized),
            Err(KpError::Invalid(_))
        ));
    }

    #[test]
    fn rejects_invalid_and_overflowing_inputs() {
        for (key, value) in [
            ("compound", json!("unknown")),
            ("fu", json!(0)),
            ("logp", json!(400)),
            ("typo", json!(1)),
        ] {
            let mut input = request();
            input[key] = value;
            assert!(rodgers_rowland_json(&input.to_string()).is_err());
        }
    }
}
