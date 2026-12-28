//! Extract Python quantities, interaction records and organ selections for the core.
use pkpdsim_core::definition::substances::{
    self, Action, Coefficients, Distribution, Erythrocytes, Exhalation, Interaction, Quantity,
    Reabsorption, Substance,
};
use pyo3::{exceptions::PyValueError, prelude::*, types::PyString};

use super::values::quantity;

fn q(record: &Bound<'_, PyAny>, key: &str) -> PyResult<Quantity> {
    quantity(&record.getattr(key)?)
}

fn interactions(s: &Bound<'_, PyAny>) -> PyResult<Vec<Interaction>> {
    let proteins = s
        .py()
        .import("pkpdsim.pbpk.proteins")?
        .getattr("PROTEINS")?;
    let mut records = Vec::new();
    for field in ["inhibits", "induces", "stabilises"] {
        for item in s.getattr(field)?.try_iter()? {
            let item = item?;
            let protein: String = item.getattr("protein")?.extract()?;
            let action = match field {
                "inhibits" => Action::Inhibition {
                    kind: item.getattr("kind")?.extract()?,
                    ki: q(&item, "ki")?,
                    kiu: q(&item, "kiu")?,
                    kinact: q(&item, "kinact")?,
                },
                "induces" => Action::Induction {
                    emax: q(&item, "emax")?,
                    ec50: q(&item, "ec50")?,
                },
                _ => Action::Stabilisation {
                    ki: q(&item, "ki")?,
                },
            };
            records.push(Interaction {
                known: proteins.contains(&protein)?,
                protein,
                action,
            });
        }
    }
    Ok(records)
}

fn names(items: &Bound<'_, PyAny>) -> PyResult<Vec<String>> {
    items
        .try_iter()?
        .map(|o| o?.getattr("value")?.extract())
        .collect()
}

fn substance(s: &Bound<'_, PyAny>, definition: &Bound<'_, PyAny>) -> PyResult<Substance> {
    let binding = s.getattr("binding")?;
    let excretion = s.getattr("excretion")?;
    let r = excretion.getattr("reabsorption")?;
    let e = excretion.getattr("exhalation")?;
    let ery = s.getattr("erythrocytes")?;
    Ok(Substance {
        mr: q(s, "mr")?,
        fu: if binding.is_none() {
            Quantity::Absent
        } else {
            q(&binding, "fu")?
        },
        fraction_reabsorbed: q(&excretion, "fraction_reabsorbed")?,
        reabsorption: if r.is_none() {
            None
        } else {
            Some(Reabsorption {
                urine: excretion.getattr("urine")?.is_truthy()?,
                threshold: q(&r, "threshold")?,
                n: q(&r, "n")?,
            })
        },
        exhalation: if e.is_none() {
            None
        } else {
            Some(Exhalation {
                partition: q(&e, "partition")?,
                clearance: q(&e, "clearance")?,
                species: definition.getattr("species")?.getattr("value")?.extract()?,
                respiration_species: names(
                    &s.py()
                        .import("pkpdsim.pbpk.respiration")?
                        .getattr("RESPIRATION_SPECIES")?,
                )?,
            })
        },
        baseline: q(s, "baseline")?,
        erythrocytes: if ery.is_none() {
            None
        } else {
            Some(Erythrocytes {
                mode: ery.getattr("mode")?.extract()?,
                bp: q(&ery, "bp")?,
                kbc: q(&ery, "kbc")?,
                k_exchange: q(&ery, "k_exchange")?,
            })
        },
    })
}

fn organ_map<T>(
    mapping: &Bound<'_, PyAny>,
    read: impl Fn(&Bound<'_, PyAny>) -> PyResult<T>,
) -> PyResult<Vec<(String, T)>> {
    mapping
        .call_method0("items")?
        .try_iter()?
        .map(|entry| {
            let entry = entry?;
            Ok((
                entry.get_item(0)?.getattr("value")?.extract()?,
                read(&entry.get_item(1)?)?,
            ))
        })
        .collect()
}

fn distribution(
    sid: &str,
    dist: &Bound<'_, PyAny>,
    definition: &Bound<'_, PyAny>,
) -> PyResult<Distribution> {
    let py = dist.py();
    let organs = dist.getattr("organs")?;
    let carriers = names(&dist.getattr("carriers")?)?;
    let ps = organ_map(&dist.getattr("ps")?, quantity)?;
    let mut transported = Vec::new();
    if !carriers.is_empty() || !ps.is_empty() {
        let transport = py.import("pkpdsim.pbpk.chemistry")?.getattr("Transport")?;
        for process in definition.getattr("chemistry")?.try_iter()? {
            let process = process?;
            if process.is_instance(&transport)? && process.getattr("substance")?.eq(sid)? {
                transported.push(process.getattr("organ")?.getattr("value")?.extract()?);
            }
        }
    }
    Ok(Distribution {
        mode: dist.getattr("mode")?.extract()?,
        entered: if organs.is_none() {
            None
        } else {
            Some(names(&organs)?)
        },
        all_organs: names(&py.import("pkpdsim.pbpk.organs")?.getattr("Organ")?)?,
        ftissue: q(dist, "ftissue")?,
        ps,
        ps_per_volume: dist.getattr("ps_per_volume")?.is_truthy()?,
        carriers,
        ckd_floor: organ_map(&dist.getattr("ckd_floor")?, |reason| {
            if reason.is_instance_of::<PyString>() {
                reason.extract()
            } else {
                Ok(String::new())
            }
        })?,
        transported,
    })
}

fn built_organs(definition: &Bound<'_, PyAny>) -> PyResult<Vec<String>> {
    let py = definition.py();
    match py
        .import("pkpdsim.pbpk.builder")?
        .call_method1("built_organs", (definition,))
    {
        Ok(organs) => names(&organs),
        // The build reports incompatible variants separately.
        Err(err) if err.is_instance_of::<PyValueError>(py) => Ok(Vec::new()),
        Err(err) => Err(err),
    }
}

pub(super) fn check(s: &Bound<'_, PyAny>, definition: &Bound<'_, PyAny>) -> PyResult<Vec<String>> {
    let py = s.py();
    let sid: String = s.getattr("sid")?.extract()?;
    let mut errors = substances::interactions(&sid, &interactions(s)?);
    let params = substance(s, definition)?;
    params.check(&sid, &mut errors);
    let dist = s.getattr("distribution")?;
    if !dist.is_none() {
        let types = py.import("pkpdsim.pbpk.substance")?;
        let explicit = dist.is_instance(&types.getattr("Kp")?)?;
        if explicit || dist.is_instance(&types.getattr("KpMethod")?)? {
            let exchange = distribution(&sid, &dist, definition)?;
            let kp = if explicit {
                Coefficients::Explicit {
                    value: q(&dist, "value")?,
                    interstitial: q(&dist, "interstitial")?,
                    overrides: organ_map(&dist.getattr("overrides")?, quantity)?,
                }
            } else {
                Coefficients::Method {
                    factor: q(&dist, "factor")?,
                }
            };
            exchange.check(&sid, &kp, &mut errors);
            errors.extend(exchange.coverage(&sid, &kp, &params.fu, || built_organs(definition))?);
        }
        errors.extend(
            py.import("pkpdsim.pbpk.kp")?
                .call_method1("check_kp_method", (s,))?
                .extract::<Vec<String>>()?,
        );
        params.check_exchange(
            &sid,
            &dist.getattr("mode")?.extract::<String>()?,
            &mut errors,
        );
    }
    Ok(errors)
}
