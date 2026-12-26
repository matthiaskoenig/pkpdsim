//! Translate Python definition inputs and delegate unit, domain and SBML checks.
use super::values::{self, Kind};
use pkpdsim_core::definition::inputs::{self, Rate};
use pyo3::{exceptions::PyValueError, prelude::*};
use std::collections::HashSet;

fn sids(records: &Bound<'_, PyAny>) -> PyResult<Vec<String>> {
    records
        .try_iter()?
        .map(|record| record?.getattr("sid")?.extract())
        .collect()
}

fn observers(
    definition: &Bound<'_, PyAny>,
    module: &Bound<'_, PyModule>,
    problems: &mut Vec<String>,
) -> PyResult<()> {
    let py = definition.py();
    let records = definition.getattr("observers")?;
    let ids = sids(&records)?;
    problems.extend(inputs::duplicates("observer ids", &ids));
    for (record, sid) in records.try_iter()?.zip(ids) {
        let formula = record?.getattr("formula")?;
        let functions = match module.call_method1("formula_functions", (formula,)) {
            Ok(names) => Ok(names
                .try_iter()?
                .map(|name| name?.extract())
                .collect::<PyResult<_>>()?),
            Err(err) if err.is_instance_of::<PyValueError>(py) => {
                Err(err.value(py).str()?.to_string())
            }
            Err(err) => return Err(err),
        };
        problems.extend(inputs::observer(&sid, functions));
    }
    Ok(())
}

fn parameters(
    definition: &Bound<'_, PyAny>,
    taken: &HashSet<String>,
    problems: &mut Vec<String>,
) -> PyResult<()> {
    let py = definition.py();
    let records = definition.getattr("parameters")?;
    let ids = sids(&records)?;
    problems.extend(inputs::duplicates("parameter ids", &ids));
    if ids.is_empty() {
        return Ok(());
    }
    let submodel = py.import("pkpdsim.pbpk.ids")?.getattr("submodel")?;
    let submodels = py
        .import("pkpdsim.pbpk.organs")?
        .getattr("Organ")?
        .try_iter()?
        .map(|organ| submodel.call1((organ?,))?.extract())
        .collect::<PyResult<_>>()?;
    for (record, sid) in records.try_iter()?.zip(ids) {
        let parameter = record?;
        problems.extend(inputs::parameter(&sid, taken, &submodels));
        let location = format!("parameter '{sid}'");
        let value = parameter.getattr("value")?;
        problems.extend(values::check_unit(
            &location,
            "value",
            &value,
            &parameter.getattr("unit")?,
        )?);
        problems.extend(values::check_domain(
            &location,
            "value",
            &value,
            &parameter.getattr("domain")?,
        )?);
    }
    Ok(())
}

fn starts(definition: &Bound<'_, PyAny>, problems: &mut Vec<String>) -> PyResult<()> {
    let unit = definition
        .py()
        .import("pkpdsim.sbml.units")?
        .getattr("U")?
        .getattr("mM")?;
    for item in definition
        .getattr("starts")?
        .call_method0("items")?
        .try_iter()?
    {
        let (sid, q): (String, Bound<'_, PyAny>) = item?.extract()?;
        if let Some(problem) = inputs::start_id(&sid) {
            problems.push(problem);
            continue;
        }
        let number = values::number(&q)?;
        if !number.is_none() {
            problems.extend(inputs::start_value(
                &sid,
                number.extract()?,
                &number.str()?.to_string(),
            ));
        }
        problems.extend(values::check_unit(
            &format!("start '{sid}'"),
            "value",
            &q,
            &unit,
        )?);
    }
    Ok(())
}

fn rate(kind: Rate<'_>, q: &Bound<'_, PyAny>, problems: &mut Vec<String>) -> PyResult<()> {
    let ty = values::kind(q)?;
    if ty == Kind::Formula {
        problems.push(kind.formula_problem());
        return Ok(());
    }
    problems.extend(values::check_positive(&kind.location(), kind.name(), q)?);
    if ty == Kind::Value {
        let unit = values::unit_text(&q.getattr("unit")?)?;
        let fitted = q.getattr("uncertainties")?.is_truthy()?;
        problems.extend(kind.unit_problem(&unit, fitted));
    }
    Ok(())
}

fn rates(definition: &Bound<'_, PyAny>, problems: &mut Vec<String>) -> PyResult<()> {
    let py = definition.py();
    let turnover = definition.getattr("turnover")?;
    if turnover.is_truthy()? {
        let proteins = py.import("pkpdsim.pbpk.proteins")?.getattr("PROTEINS")?;
        let regulated = py.import("pkpdsim.pbpk.placement")?.call_method1(
            "turnover_proteins",
            (
                definition.getattr("substances")?,
                definition.getattr("chemistry")?,
            ),
        )?;
        for item in turnover.call_method0("items")?.try_iter()? {
            let (protein, q): (String, Bound<'_, PyAny>) = item?.extract()?;
            let known = proteins.contains(&protein)?;
            problems.extend(inputs::turnover(
                &protein,
                known,
                regulated.contains(&protein)?,
            ));
            if known {
                rate(Rate::Turnover(&protein), &q, problems)?;
            }
        }
    }
    let bile = definition.getattr("bile_transit")?;
    if !bile.is_none() {
        rate(Rate::BileTransit, &bile, problems)?;
    }
    Ok(())
}

pub(super) fn check(
    definition: &Bound<'_, PyAny>,
    taken: &HashSet<String>,
) -> PyResult<Vec<String>> {
    let py = definition.py();
    let module = py.import("pkpdsim.pbpk.observers")?;
    let mut problems = Vec::new();
    observers(definition, &module, &mut problems)?;
    parameters(definition, taken, &mut problems)?;
    starts(definition, &mut problems)?;
    rates(definition, &mut problems)?;
    problems.extend(inputs::deltas(
        &definition.getattr("deltas")?.extract::<Vec<String>>()?,
    ));
    let readouts: Vec<String> = definition.getattr("readouts")?.extract()?;
    if !readouts.is_empty() {
        let substances = sids(&definition.getattr("substances")?)?;
        let mut known = HashSet::new();
        for method in ["readout_ids", "body_readout_ids"] {
            for id in module.call_method1(method, (&substances,))?.try_iter()? {
                known.insert(id?.extract()?);
            }
        }
        problems.extend(inputs::readouts(&readouts, &known));
    }
    Ok(problems)
}
