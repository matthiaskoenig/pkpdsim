//! Extract Python tissue records directly, without serializing them to JSON.
use pkpdsim_core::kp::{self, Composition, Constants, Request};
use pyo3::{exceptions::PyValueError, prelude::*};

#[pyfunction]
#[allow(clippy::too_many_arguments)]
fn rodgers_rowland(
    compound: String,
    logp: f64,
    pka: Vec<f64>,
    fu: f64,
    bp: Option<f64>,
    hct: f64,
    tissues: Vec<Bound<'_, PyAny>>,
    constants: &Bound<'_, PyAny>,
) -> PyResult<Vec<f64>> {
    let tissues = tissues
        .iter()
        .map(|t| {
            Ok(Composition {
                tissue: t.getattr("tissue")?.extract()?,
                f_ew: t.getattr("f_ew")?.extract()?,
                f_iw: t.getattr("f_iw")?.extract()?,
                f_nl: t.getattr("f_nl")?.extract()?,
                f_np: t.getattr("f_np")?.extract()?,
                albumin: t.getattr("albumin")?.extract()?,
                lipoprotein: t.getattr("lipoprotein")?.extract()?,
                ap: t.getattr("ap")?.extract()?,
            })
        })
        .collect::<PyResult<_>>()?;
    let get = |key: &str| constants.get_item(key)?.extract::<f64>();
    let constants = Constants {
        plasma_ph: get("plasma_ph")?,
        plasma_f_nl: get("plasma_f_nl")?,
        plasma_f_np: get("plasma_f_np")?,
        intracellular_ph: get("intracellular_ph")?,
        erythrocytes_ph: get("erythrocytes_ph")?,
        erythrocytes_f_iw: get("erythrocytes_f_iw")?,
        erythrocytes_f_nl: get("erythrocytes_f_nl")?,
        erythrocytes_f_np: get("erythrocytes_f_np")?,
        erythrocytes_ap: get("erythrocytes_ap")?,
        vo_slope: get("vo_slope")?,
        vo_intercept: get("vo_intercept")?,
    };
    kp::rodgers_rowland(Request {
        compound,
        logp,
        pka,
        fu,
        bp,
        hct,
        tissues,
        constants,
    })
    .map_err(|e| PyValueError::new_err(e.to_string()))
}

#[pyfunction]
fn binds_phospholipids(compound: &str, logp: f64, pka: Vec<f64>) -> PyResult<bool> {
    kp::binds_phospholipids(compound, logp, pka).map_err(|e| PyValueError::new_err(e.to_string()))
}

#[pyfunction]
fn berezhkovskiy(
    compound: String,
    logp: f64,
    pka: Vec<f64>,
    fu: f64,
    tissues: Vec<(bool, kp::Fractions)>,
    plasma: kp::Fractions,
    constants: &Bound<'_, PyAny>,
) -> PyResult<Vec<f64>> {
    let get = |key: &str| constants.get_item(key)?.extract::<f64>();
    let tissues = tissues
        .into_iter()
        .map(|(adipose, fractions)| kp::BerezhkovskiyTissue { adipose, fractions })
        .collect();
    kp::berezhkovskiy(kp::BerezhkovskiyRequest {
        compound,
        logp,
        pka,
        fu,
        tissues,
        plasma,
        plasma_ph: get("plasma_ph")?,
        vo_slope: get("vo_slope")?,
        vo_intercept: get("vo_intercept")?,
        binding_ratio: get("binding_ratio")?,
    })
    .map_err(|e| PyValueError::new_err(e.to_string()))
}

pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add("AP_PKA", kp::AP_PKA)?;
    m.add_function(wrap_pyfunction!(binds_phospholipids, m)?)?;
    m.add_function(wrap_pyfunction!(berezhkovskiy, m)?)?;
    m.add_function(wrap_pyfunction!(rodgers_rowland, m)?)
}
