//! Nested records use Python's value semantics, except that identity-only
//! SBML components and fitted uncertainties compare by their stored fields.
use pyo3::{
    exceptions::PyRecursionError,
    prelude::*,
    types::{PyList, PyTuple, PyType},
};

#[pyfunction]
pub(super) fn equal_by_value(a: &Bound<'_, PyAny>, b: &Bound<'_, PyAny>) -> PyResult<bool> {
    if a.is(b) {
        return Ok(true);
    }
    let py = a.py();
    let mapping = py.import("collections.abc")?.getattr("Mapping")?;
    compare(a, b, &mapping, 0)
}

fn compare(
    a: &Bound<'_, PyAny>,
    b: &Bound<'_, PyAny>,
    mapping: &Bound<'_, PyAny>,
    depth: usize,
) -> PyResult<bool> {
    if a.is(b) {
        return Ok(true);
    }
    if depth > 128 {
        return Err(PyRecursionError::new_err(
            "definition components are nested too deeply",
        ));
    }
    let recurse = |x: &Bound<'_, PyAny>, y: &Bound<'_, PyAny>| compare(x, y, mapping, depth + 1);
    if a.is_instance(mapping)? && b.is_instance(mapping)? {
        if !a.call_method0("keys")?.eq(b.call_method0("keys")?)? {
            return Ok(false);
        }
        for k in a.try_iter()? {
            let k = k?;
            if !recurse(&a.get_item(&k)?, &b.get_item(&k)?)? {
                return Ok(false);
            }
        }
        return Ok(true);
    }
    let kind = a.get_type();
    let same = kind.is(b.get_type());
    let seq = |x: &Bound<'_, PyAny>| x.is_instance_of::<PyList>() || x.is_instance_of::<PyTuple>();
    if seq(a) && seq(b) {
        if !same || a.len()? != b.len()? {
            return Ok(false);
        }
        for (x, y) in a.try_iter()?.zip(b.try_iter()?) {
            if !recurse(&x?, &y?)? {
                return Ok(false);
            }
        }
        return Ok(true);
    }
    let py = a.py();
    if !a.is_instance_of::<PyType>() && kind.hasattr("__dataclass_fields__")? {
        if a.eq(b)? {
            return Ok(true);
        }
        if !same {
            return Ok(false);
        }
        for f in py
            .import("dataclasses")?
            .call_method1("fields", (a,))?
            .try_iter()?
        {
            let f = f?;
            let name = f.getattr("name")?.extract::<String>()?;
            if f.getattr("compare")?.is_truthy()?
                && !recurse(&a.getattr(&name)?, &b.getattr(&name)?)?
            {
                return Ok(false);
            }
        }
        return Ok(true);
    }
    if kind
        .getattr("__eq__")?
        .is(&py.get_type::<PyAny>().getattr("__eq__")?)
        && a.hasattr("__dict__")?
    {
        return Ok(same && recurse(&a.getattr("__dict__")?, &b.getattr("__dict__")?)?);
    }
    a.eq(b)
}
