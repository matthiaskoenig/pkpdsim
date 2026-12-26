//! Stable-ABI Python host of the pkpdsim model kernel.
use pyo3::{exceptions::PyValueError, prelude::*};
mod definition;
mod kp;

#[pyfunction]
fn build_model(py: Python<'_>, xml: &str) -> PyResult<String> {
    py.detach(|| ::pkpdsim_core::build_model(xml))
        .map_err(|e| PyValueError::new_err(e.to_string()))
}

#[pyfunction]
fn merge_unit_definitions(py: Python<'_>, xml: &str) -> PyResult<String> {
    py.detach(|| ::pkpdsim_core::merge_unit_definitions(xml))
        .map_err(|e| PyValueError::new_err(e.to_string()))
}

#[pymodule]
fn pkpdsim_core(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add("__version__", env!("CARGO_PKG_VERSION"))?;
    m.add("MAX_BYTES", ::pkpdsim_core::MAX_BYTES)?;
    kp::register(m)?;
    m.add_class::<ModelTemplate>()?;
    definition::register(m)?;
    m.add_function(wrap_pyfunction!(build_model, m)?)?;
    m.add_function(wrap_pyfunction!(merge_unit_definitions, m)?)?;
    Ok(())
}

/// Flatten once and render independent variants with new parameter values.
#[pyclass(frozen, module = "pkpdsim_core")]
struct ModelTemplate(::pkpdsim_core::ModelTemplate);

#[pymethods]
impl ModelTemplate {
    #[new]
    fn new(py: Python<'_>, xml: &str) -> PyResult<Self> {
        py.detach(|| ::pkpdsim_core::ModelTemplate::new(xml))
            .map(Self)
            .map_err(|e| PyValueError::new_err(e.to_string()))
    }

    #[getter]
    fn parameters(&self) -> Vec<&str> {
        self.0.parameters().collect()
    }

    fn render(
        &self,
        py: Python<'_>,
        values: std::collections::BTreeMap<String, f64>,
    ) -> PyResult<String> {
        py.detach(|| self.0.render(&values))
            .map_err(|e| PyValueError::new_err(e.to_string()))
    }
}
