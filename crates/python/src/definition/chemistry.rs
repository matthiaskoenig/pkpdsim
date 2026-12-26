//! Adapt the Python process types, specialist validators and organ builder.
use pkpdsim_core::definition::chemistry::{self, Compartments, Component, PoolSite, Process};
use pyo3::{
    exceptions::PyValueError,
    prelude::*,
    types::{PyDict, PySet},
};
use std::collections::{HashMap, HashSet};

pub(super) fn check(
    definition: &Bound<'_, PyAny>,
    known: &Bound<'_, PySet>,
) -> PyResult<Vec<String>> {
    let py = definition.py();
    let module = py.import("pkpdsim.pbpk.chemistry")?;
    let metabolism = module.getattr("Metabolism")?;
    let transport = module.getattr("Transport")?;
    let reactions = definition.getattr("chemistry")?;
    let by_sid = index(&reactions)?;
    let mut custom = HashMap::new();
    let mut processes = Vec::new();
    for p in reactions.try_iter()? {
        let p = p?;
        let mut process = Process {
            sid: p.getattr("sid")?.extract()?,
            ..Default::default()
        };
        let is_metabolism = p.is_instance(&metabolism)?;
        if is_metabolism || p.is_instance(&transport)? {
            if is_metabolism {
                process.used.push(p.getattr("substrate")?.extract()?);
                for product in p.getattr("products")?.try_iter()? {
                    process.used.push(product?.extract()?);
                }
                process.diagnostics = module.call_method1("check_products", (&p,))?.extract()?;
            } else {
                process.used.push(p.getattr("substance")?.extract()?);
                process.diagnostics = module.call_method1("check_transport", (&p,))?.extract()?;
            }
            process.diagnostics.extend(
                module
                    .call_method1("check_kinetics", (&process.sid, p.getattr("kinetics")?))?
                    .extract::<Vec<String>>()?,
            );
            process.diagnostics.extend(
                module
                    .call_method1("check_rate_of", (&p, &by_sid))?
                    .extract::<Vec<String>>()?,
            );
        } else {
            let organ: String = p.getattr("organ")?.extract()?;
            let parameters = custom.entry(organ.clone()).or_insert(PySet::empty(py)?);
            process.diagnostics = module
                .call_method1("check_custom_parameters", (&p, &*parameters))?
                .extract()?;
            process.diagnostics.extend(
                module
                    .call_method1("check_stationary", (&p,))?
                    .extract::<Vec<String>>()?,
            );
            if let Some(membrane) = p.getattr("membrane")?.extract::<Option<String>>()? {
                process.custom_membrane = Some((organ, membrane));
            }
        }
        process.protein = p.getattr("protein")?.extract()?;
        processes.push(process);
    }
    let proteins = py.import("pkpdsim.pbpk.proteins")?.getattr("PROTEINS")?;
    let mut problems = chemistry::check_processes(
        processes,
        &known.extract()?,
        &proteins
            .call_method0("keys")?
            .try_iter()?
            .map(|s| s?.extract())
            .collect::<PyResult<HashSet<String>>>()?,
    );
    problems.extend(slow_pools(definition, known)?);
    problems.extend(subcellular(definition)?);
    let plasma = definition.getattr("plasma")?;
    problems.extend(
        py.import("pkpdsim.pbpk.plasma")?
            .call_method1("check_plasma_reactions", (&plasma, known))?
            .extract::<Vec<String>>()?,
    );
    let plasma_ids = plasma
        .try_iter()?
        .map(|r| r?.getattr("sid")?.extract())
        .collect::<PyResult<Vec<_>>>()?;
    let process_ids = by_sid
        .keys()
        .iter()
        .map(|s| s.extract())
        .collect::<PyResult<_>>()?;
    problems.extend(chemistry::plasma_collisions(&process_ids, &plasma_ids));
    Ok(problems)
}

fn index<'py>(items: &Bound<'py, PyAny>) -> PyResult<Bound<'py, PyDict>> {
    let result = PyDict::new(items.py());
    for item in items.try_iter()? {
        let item = item?;
        result.set_item(item.getattr("sid")?, item)?;
    }
    Ok(result)
}

// Unknown variants are reported by the builder itself.
fn resolved<T>(py: Python<'_>, result: PyResult<T>) -> PyResult<Option<T>> {
    match result {
        Err(err) if err.is_instance_of::<PyValueError>(py) => Ok(None),
        other => other.map(Some),
    }
}

fn slow_pools(definition: &Bound<'_, PyAny>, known: &Bound<'_, PySet>) -> PyResult<Vec<String>> {
    let py = definition.py();
    let pools = definition.getattr("slow_pools")?;
    let mut problems: Vec<String> = py
        .import("pkpdsim.pbpk.slow_pool")?
        .call_method1("check_slow_pools", (&pools, known))?
        .extract()?;
    if !problems.is_empty() || !pools.is_truthy()? {
        return Ok(problems);
    }
    let builder = py.import("pkpdsim.pbpk.builder")?;
    let Some(built) = resolved(py, builder.call_method1("built_organs", (definition,)))? else {
        return Ok(problems);
    };
    let standard = py.import("pkpdsim.pbpk.organ")?.getattr("StandardOrgan")?;
    let parts_for = py.import("pkpdsim.pbpk.parts")?.getattr("parts_for")?;
    let substances = index(&definition.getattr("substances")?)?;
    let organs = py.import("pkpdsim.pbpk.organs")?.getattr("Organ")?;
    for pool in pools.try_iter()? {
        let pool = pool?;
        let substance: String = pool.getattr("substance")?.extract()?;
        let selected = pool.getattr("organs")?;
        for organ in organs.try_iter()? {
            let organ = organ?;
            if !selected.contains(&organ)? {
                continue;
            }
            let site = if !built.contains(&organ)? {
                PoolSite::Replaced
            } else {
                let Some(component) = resolved(
                    py,
                    builder.call_method1("organ_component", (definition, &organ)),
                )?
                else {
                    continue;
                };
                if component.is_instance(&standard)? {
                    let s = substances.as_any().get_item(&substance)?;
                    let parts = parts_for.call1((s, &organ, definition.getattr("chemistry")?))?;
                    PoolSite::Standard {
                        tissue: parts.getattr("tissue")?.extract()?,
                    }
                } else {
                    PoolSite::Variant(component.getattr("name")?.extract()?)
                }
            };
            problems.extend(chemistry::pool_problem(&substance, organ.extract()?, site));
        }
    }
    Ok(problems)
}

fn subcellular(definition: &Bound<'_, PyAny>) -> PyResult<Vec<String>> {
    let py = definition.py();
    let subs = definition.getattr("subcellular")?;
    let module = py.import("pkpdsim.pbpk.subcellular")?;
    let mut problems: Vec<String> = module
        .call_method1("check_subcellular", (&subs,))?
        .extract()?;
    let organs = py.import("pkpdsim.pbpk.organs")?.getattr("Organ")?;
    let organelles = module.getattr("Organelle")?;
    let mut declared = Compartments::default();
    for sub in subs.try_iter()? {
        let sub = sub?;
        declared.declare(
            organs.call1((sub.getattr("organ")?,))?.extract()?,
            organelles.call1((sub.getattr("organelle")?,))?.extract()?,
        );
    }
    let custom = py
        .import("pkpdsim.pbpk.chemistry")?
        .getattr("CustomReaction")?;
    for p in definition.getattr("chemistry")?.try_iter()? {
        let p = p?;
        if !p.is_instance(&custom)? {
            continue;
        }
        if let Some(organelle) = p.getattr("organelle")?.extract::<Option<String>>()? {
            problems.extend(declared.check_reaction(
                p.getattr("sid")?.extract()?,
                p.getattr("organ")?.extract()?,
                &organelle,
                p.getattr("part")?.extract()?,
            ));
        }
    }
    if !problems.is_empty() || !subs.is_truthy()? {
        return Ok(problems);
    }
    let builder = py.import("pkpdsim.pbpk.builder")?;
    let Some(built) = resolved(py, builder.call_method1("built_organs", (definition,)))? else {
        return Ok(problems);
    };
    let standard = py.import("pkpdsim.pbpk.organ")?.getattr("StandardOrgan")?;
    let zonated = py
        .import("pkpdsim.pbpk.variants.liver_zonated")?
        .getattr("ZonatedLiver")?;
    for organ in organs.try_iter()? {
        let organ = organ?;
        let key = organ.extract()?;
        if !declared.has_organ(key) {
            continue;
        }
        let kind = if !built.contains(&organ)? {
            Component::Replaced
        } else {
            let Some(component) = resolved(
                py,
                builder.call_method1("organ_component", (definition, &organ)),
            )?
            else {
                continue;
            };
            if component.is_instance(&standard)? {
                Component::Standard
            } else if component.is_instance(&zonated)? {
                Component::ZonatedLiver
            } else {
                Component::Variant(component.get_type().name()?.extract()?)
            }
        };
        problems.extend(chemistry::subcellular_problem(key, kind));
    }
    Ok(problems)
}
