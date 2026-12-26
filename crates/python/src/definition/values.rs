//! Shared conversion of plain Python numbers, Value records and formulas.
use pkpdsim_core::definition::substances::Quantity;
use pyo3::{
    prelude::*,
    types::{PyFloat, PyInt, PyString},
};

pub(super) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(number, m)?)?;
    m.add_function(wrap_pyfunction!(check_positive, m)?)?;
    m.add_function(wrap_pyfunction!(check_unit, m)?)?;
    m.add_function(wrap_pyfunction!(check_domain, m)?)?;
    m.add_function(wrap_pyfunction!(unit_text, m)?)
}

#[derive(Clone, Copy, PartialEq)]
pub(super) enum Kind {
    Plain,
    Formula,
    Value,
}

pub(super) fn kind(q: &Bound<'_, PyAny>) -> PyResult<Kind> {
    if q.is_none() || q.is_instance_of::<PyFloat>() || q.is_instance_of::<PyInt>() {
        return Ok(Kind::Plain);
    }
    let values = q.py().import("pkpdsim.sbml.values")?;
    if q.is_instance(&values.getattr("Formula")?)? {
        Ok(Kind::Formula)
    } else if q.is_instance(&values.getattr("Value")?)? {
        Ok(Kind::Value)
    } else {
        Ok(Kind::Plain)
    }
}

fn given_unit(q: &Bound<'_, PyAny>, kind: Kind) -> PyResult<Option<String>> {
    if kind == Kind::Plain {
        return Ok(None);
    }
    let unit = q.getattr("unit")?;
    if unit.is_none() {
        Ok(None)
    } else {
        unit_text(&unit).map(Some)
    }
}

pub(super) fn quantity(q: &Bound<'_, PyAny>) -> PyResult<Quantity> {
    if q.is_none() {
        return Ok(Quantity::Absent);
    }
    let kind = kind(q)?;
    let unit = given_unit(q, kind)?;
    let raw = match kind {
        Kind::Formula => return Ok(Quantity::Formula(unit)),
        Kind::Value => q.getattr("value")?,
        Kind::Plain => q.clone(),
    };
    Ok(Quantity::Number {
        value: raw.extract()?,
        text: raw.str()?.to_string(),
        unit,
    })
}

/// Get the number of a plain float or a Value, None for none or a Formula.
#[pyfunction]
pub(super) fn number<'py>(q: &Bound<'py, PyAny>) -> PyResult<Bound<'py, PyAny>> {
    match kind(q)? {
        Kind::Formula => Ok(q.py().None().into_bound(q.py())),
        Kind::Value => q.getattr("value"),
        Kind::Plain => Ok(q.clone()),
    }
}

/// Check that a number is positive.
#[pyfunction]
pub(super) fn check_positive(
    r#where: &str,
    name: &str,
    q: &Bound<'_, PyAny>,
) -> PyResult<Vec<String>> {
    let x = number(q)?;
    if x.is_none() || x.gt(0)? {
        Ok(Vec::new())
    } else {
        Ok(vec![Quantity::positive_error(
            r#where,
            name,
            &x.str()?.to_string(),
        )])
    }
}

/// Check that a Value or Formula is given in the unit of its parameter.
#[pyfunction]
pub(super) fn check_unit(
    r#where: &str,
    name: &str,
    q: &Bound<'_, PyAny>,
    unit: &Bound<'_, PyAny>,
) -> PyResult<Vec<String>> {
    let mut errors = Vec::new();
    if let Some(given) = given_unit(q, kind(q)?)? {
        Quantity::check_unit(&mut errors, r#where, name, &given, &unit_text(unit)?);
    }
    Ok(errors)
}

/// Check that a number lies in the domain its parameter states.
#[pyfunction]
pub(super) fn check_domain(
    r#where: &str,
    name: &str,
    q: &Bound<'_, PyAny>,
    domain: &Bound<'_, PyAny>,
) -> PyResult<Vec<String>> {
    if domain.is_none() {
        return Ok(vec![format!(
            "{where}: states no domain, set `ModelParameter(domain=...)`, `NONNEGATIVE` of `pkpdsim.sbml.domains` is the ordinary choice"
        )]);
    }
    let x = number(q)?;
    if !x.is_none() && !domain.call_method1("contains", (&x,))?.is_truthy()? {
        return Ok(vec![format!(
            "{where}: {name} {x} is not admitted by its domain {domain}"
        )]);
    }
    Ok(Vec::new())
}

/// Get a unit's definition or the id of a unit of a kind.
#[pyfunction]
pub(super) fn unit_text(unit: &Bound<'_, PyAny>) -> PyResult<String> {
    let definition = unit
        .getattr_opt("definition")?
        .unwrap_or_else(|| unit.clone());
    if definition.is_instance_of::<PyString>() {
        return definition.extract();
    }
    Ok(unit
        .getattr_opt("sid")?
        .unwrap_or(definition)
        .str()?
        .to_string())
}
