//! Rich components are borrowed intact, including fitted values and custom organs.
use pkpdsim_core::definition::combine::{self, COLLECTIONS, Key, PHYSIOLOGY};
use pyo3::{
    exceptions::PyValueError,
    prelude::*,
    types::{PyDict, PyList, PySet, PyTuple, PyType},
};

fn key(item: &Bound<'_, PyAny>, kind: Key) -> PyResult<String> {
    let py = item.py();
    Ok(match kind {
        Key::Sid => item.getattr(pyo3::intern!(py, "sid"))?.extract()?,
        Key::Route => combine::route_key(
            item.getattr(pyo3::intern!(py, "kind"))?.extract()?,
            item.getattr(pyo3::intern!(py, "substance"))?.extract()?,
            item.getattr(pyo3::intern!(py, "segment"))?.extract()?,
        ),
        Key::Model => item.getattr("model")?.getattr("sid")?.str()?.to_string(),
        Key::Substance => item.getattr("substance")?.extract()?,
        Key::Compartment => format!(
            "{} of {}",
            item.getattr("organelle")?,
            item.getattr("organ")?
        ),
        Key::Mapping | Key::Organ => item.get_item(0)?.extract()?,
        Key::Circulation | Key::BileTransit => String::new(),
        Key::Unique => item.extract()?,
    })
}

pub(super) fn combine<'py>(
    cls: &Bound<'py, PyType>,
    defs: &Bound<'py, PyTuple>,
    sid: &str,
) -> PyResult<Bound<'py, PyAny>> {
    let py = cls.py();
    if defs.is_empty() {
        return Err(PyValueError::new_err(format!(
            "Combine '{sid}': no definitions given."
        )));
    }
    let definitions = defs.extract::<Vec<Bound<'py, super::Definition>>>()?;
    let defs: Vec<_> = definitions.iter().map(|d| d.get()).collect();
    let kwargs = PyDict::new(py);
    let variants = PyDict::new(py);
    for &field in PHYSIOLOGY {
        let choices = PySet::empty(py)?;
        for d in &defs {
            choices.add(d.field(py, field)?)?;
        }
        if choices.len() > 1 {
            let mut labels = choices
                .iter()
                .map(|v| v.str().map(|s| s.to_string()))
                .collect::<PyResult<Vec<_>>>()?;
            labels.sort();
            let labels = PyList::new(py, labels)?;
            return Err(PyValueError::new_err(format!(
                "Combine '{sid}': the definitions differ in {field} {labels}, a coupled model has one physiology."
            )));
        }
        kwargs.set_item(field, defs[0].field(py, field)?)?;
    }
    for &collection in COLLECTIONS {
        let mut items = Vec::new();
        for d in &defs {
            let field = collection.field;
            let records = match collection.key {
                Key::Organ => {
                    d.0.variants
                        .bind(py)
                        .getattr(field)?
                        .call_method0("items")?
                }
                Key::Circulation | Key::BileTransit => {
                    let value = if collection.key == Key::Circulation {
                        d.0.variants.bind(py).getattr(field)?
                    } else {
                        d.field(py, field)?
                    };
                    if !value.is_none() {
                        items.push(value);
                    }
                    continue;
                }
                Key::Mapping => d.field(py, field)?.call_method0("items")?,
                _ => d.field(py, field)?,
            };
            if records.is_exact_instance_of::<PyTuple>() && records.is_empty()? {
                continue;
            }
            for item in records.try_iter()? {
                items.push(item?);
            }
        }
        let keyed = items.into_iter().map(|v| Ok((key(&v, collection.key)?, v)));
        let values = combine::union(
            sid,
            collection,
            keyed,
            super::compare::equal_by_value,
            PyValueError::new_err,
        )?;
        match collection.key {
            Key::Mapping | Key::Organ => {
                let map = PyDict::new(py);
                for pair in values {
                    map.set_item(pair.get_item(0)?, pair.get_item(1)?)?;
                }
                let target = if collection.key == Key::Organ {
                    &variants
                } else {
                    &kwargs
                };
                target.set_item(collection.field, map)?;
            }
            Key::BileTransit => kwargs.set_item(collection.field, values.first())?,
            Key::Circulation => variants.set_item(collection.field, values.first())?,
            Key::Unique => kwargs.set_item(collection.field, PyTuple::new(py, values)?)?,
            _ => kwargs.set_item(collection.field, PyList::new(py, values)?)?,
        }
    }
    kwargs.set_item(
        "variants",
        py.import("pkpdsim.pbpk.definition")?
            .getattr("Variants")?
            .call((), Some(&variants))?,
    )?;
    let creators = PyDict::new(py);
    let mut sources = Vec::new();
    for d in &defs {
        sources.push(d.sid());
        for c in d.0.creators.bind(py).try_iter()? {
            creators.set_item(c?, py.None())?;
        }
    }
    kwargs.set_item("creators", creators.keys())?;
    kwargs.set_item(
        "notes",
        format!(
            "The coupled physiology of the definitions {}.",
            sources.join(", ")
        ),
    )?;
    kwargs.set_item("sid", sid)?;
    cls.call((), Some(&kwargs))
}
