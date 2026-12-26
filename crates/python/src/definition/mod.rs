//! Bindings for the native PBPK definition.
use pkpdsim_core::definition as core;
use pyo3::{
    exceptions::PyValueError,
    prelude::*,
    types::{PyDict, PySet, PyTuple, PyType},
};
use std::collections::HashSet;
mod chemistry;
mod combine;
mod compare;
mod inputs;
mod substances;
mod values;

fn number(value: &Bound<'_, PyAny>) -> PyResult<Option<f64>> {
    values::number(value)?.extract()
}

// These are constants of the model id scheme. Cache the owned Rust strings
// only, never Python objects or anything from an individual definition.
fn physiology_ids(py: Python<'_>) -> PyResult<&'static HashSet<String>> {
    static IDS: pyo3::sync::PyOnceLock<HashSet<String>> = pyo3::sync::PyOnceLock::new();
    IDS.get_or_try_init(py, || collect_physiology_ids(py))
}

fn collect_physiology_ids(py: Python<'_>) -> PyResult<HashSet<String>> {
    let ids = py.import("pkpdsim.pbpk.ids")?;
    let organs = py.import("pkpdsim.pbpk.organs")?;
    let mut names = HashSet::new();
    for (name, value) in ids.dict().iter() {
        if name.call_method0("isupper")?.is_truthy()?
            && let Ok(value) = value.extract::<String>()
        {
            names.insert(value);
        }
    }
    for (kind, functions) in [
        (
            "Organ",
            &["organ_volume", "organ_flow", "organ_mass", "flow_fraction"][..],
        ),
        ("Pool", &["pool_volume", "pool_fraction"][..]),
    ] {
        for member in organs.getattr(kind)?.try_iter()? {
            let member = member?;
            for &f in functions {
                names.insert(ids.call_method1(f, (&member,))?.extract()?);
            }
        }
    }
    Ok(names)
}

pub(crate) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<Definition>()?;
    m.add_function(wrap_pyfunction!(compare::equal_by_value, m)?)?;
    values::register(m)
}

#[pyclass(name = "PBPKDefinition", frozen, subclass, module = "pkpdsim_core")]
pub(crate) struct Definition(core::PBPKDefinition<Py<PyAny>>);

fn strings(obj: &Bound<'_, PyAny>) -> PyResult<Vec<String>> {
    obj.try_iter()?.map(|s| s?.extract()).collect()
}

fn validate(definition: &Bound<'_, Definition>, symbols: bool) -> PyResult<()> {
    let py = definition.py();
    let d = &definition.get().0;
    let obj = definition.as_any();
    py.import("pkpdsim.pbpk.cardiovascular")?
        .call_method1("check_circulation", (obj,))?;
    let records = d
        .substances
        .bind(py)
        .try_iter()?
        .collect::<PyResult<Vec<_>>>()?;
    let ids = records
        .iter()
        .map(|s| s.getattr("sid")?.extract::<String>())
        .collect::<PyResult<Vec<_>>>()?;
    let mut errors = Vec::new();
    errors.extend(core::inputs::duplicates("substance ids", &ids));
    let taken = physiology_ids(py)?;
    for (record, id) in records.iter().zip(&ids) {
        core::substance_id(id, taken, &mut errors);
        errors.extend(substances::check(record, obj)?);
    }
    let known = PySet::new(py, &ids)?;
    errors.extend(chemistry::check(obj, &known)?);
    let mut routes = Vec::new();
    for r in d.routes.bind(py).try_iter()? {
        let r = r?;
        let kind = r.getattr("kind")?.extract::<String>()?;
        let (deposited, swallowed) = if kind == "inhaled" {
            let split = py
                .import("pkpdsim.pbpk.routes")?
                .call_method1("inhaled_split", (&r,))?;
            (number(&split.get_item(0)?)?, number(&split.get_item(1)?)?)
        } else {
            (None, None)
        };
        routes.push(core::Route {
            kind,
            substance: r.getattr("substance")?.extract()?,
            deposited,
            swallowed,
        });
    }
    core::routes(&routes, &ids.into_iter().collect(), &mut errors);
    errors.extend(core::dynamic(&strings(d.dynamic.bind(py))?));
    errors.extend(inputs::check(obj, taken)?);
    let populations = py
        .import("pkpdsim.pbpk.populations")?
        .getattr("POPULATIONS")?;
    let presets = py
        .import("pkpdsim.pbpk.data")?
        .call_method1("load", ("arm_vein",))?;
    d.check_presets(strings(&populations)?, strings(&presets)?, &mut errors);
    if errors.is_empty() && symbols && d.observers.bind(py).is_truthy()? {
        errors.extend(
            py.import("pkpdsim.pbpk.builder")?
                .call_method1("observer_problems", (obj,))?
                .extract::<Vec<String>>()?,
        );
    }
    if !errors.is_empty() {
        return Err(PyValueError::new_err(format!(
            "Invalid PBPK definition '{}':\n- {}",
            d.sid,
            errors.join("\n- ")
        )));
    }
    Ok(())
}

// The getters return the original nested records. In particular custom organ
// objects and SBML components are never serialized to pass through the host.
macro_rules! definition_methods {
    ($($field:ident),+) => {
        impl Definition {
            // Access the owned fields directly during coupling and pickling.
            fn field<'py>(&self, py: Python<'py>, name: &str) -> PyResult<Bound<'py, PyAny>> {
                Ok(match name {
                    $(stringify!($field) => self.0.$field.bind(py).clone(),)+
                    "sid" => self.sid().into_pyobject(py)?.into_any(),
                    "age" => self.age().into_pyobject(py)?.to_owned().into_any(),
                    "population" => self.population().into_pyobject(py)?.into_any(),
                    "arm_vein" => self.arm_vein().into_pyobject(py)?.into_any(),
                    "name" => self.name().into_pyobject(py)?,
                    "notes" => self.notes().into_pyobject(py)?,
                    _ => return Err(pyo3::exceptions::PyAttributeError::new_err(name.to_owned())),
                })
            }
        }

        #[pymethods]
        impl Definition {
            // A custom component may retain its owning definition.
            fn __traverse__(&self, visit: pyo3::PyVisit<'_>) -> Result<(), pyo3::PyTraverseError> {
                $(visit.call(&self.0.$field)?;)+
                Ok(())
            }

            $(
                #[getter]
                fn $field(&self, py: Python<'_>) -> Py<PyAny> {
                    self.0.$field.clone_ref(py)
                }
            )+

        }
    };
}

#[pymethods]
impl Definition {
    #[getter]
    fn sid(&self) -> &str {
        &self.0.sid
    }
    #[getter]
    fn age(&self) -> bool {
        self.0.age
    }
    #[getter]
    fn population(&self) -> &str {
        &self.0.population
    }
    #[getter]
    fn arm_vein(&self) -> &str {
        &self.0.arm_vein
    }
    #[getter]
    fn name(&self) -> Option<&str> {
        self.0.name.as_deref()
    }
    #[getter]
    fn notes(&self) -> Option<&str> {
        self.0.notes.as_deref()
    }

    #[new]
    #[allow(clippy::too_many_arguments)]
    #[pyo3(signature=(
        sid, substances, chemistry=None, variants=None, routes=None, pd=None,
        sex="male", age=false, species="human", population="european_icrp",
        arm_vein="pksim_default", dynamic=None, name=None, notes=None, observers=None,
        creators=None, parameters=None, starts=None, deltas=None, readouts=None,
        slow_pools=None, subcellular=None, plasma=None, circadian=None,
        pregnancy=None, adipose=None, turnover=None, bile_transit=None
    ))]
    fn new(
        py: Python<'_>,
        sid: String,
        substances: Py<PyAny>,
        chemistry: Option<Py<PyAny>>,
        variants: Option<Py<PyAny>>,
        routes: Option<Py<PyAny>>,
        pd: Option<Py<PyAny>>,
        sex: &str,
        age: bool,
        species: &str,
        population: &str,
        arm_vein: &str,
        dynamic: Option<Py<PyAny>>,
        name: Option<String>,
        notes: Option<String>,
        observers: Option<Py<PyAny>>,
        creators: Option<Py<PyAny>>,
        parameters: Option<Py<PyAny>>,
        starts: Option<Py<PyAny>>,
        deltas: Option<Py<PyAny>>,
        readouts: Option<Py<PyAny>>,
        slow_pools: Option<Py<PyAny>>,
        subcellular: Option<Py<PyAny>>,
        plasma: Option<Py<PyAny>>,
        circadian: Option<Py<PyAny>>,
        pregnancy: Option<Py<PyAny>>,
        adipose: Option<Py<PyAny>>,
        turnover: Option<Py<PyAny>>,
        bile_transit: Option<Py<PyAny>>,
    ) -> PyResult<Self> {
        let empty = || PyTuple::empty(py).into_any().unbind();
        let variants = match variants {
            Some(v) => v,
            None => py
                .import("pkpdsim.pbpk.definition")?
                .getattr("Variants")?
                .call0()?
                .unbind(),
        };
        let frozen = py.import("pkpdsim.sbml.values")?.getattr("FrozenMap")?;
        let mapping = |values: Option<Py<PyAny>>| {
            frozen
                .call1((values.unwrap_or_else(|| PyDict::new(py).into_any().unbind()),))
                .map(Bound::unbind)
        };
        let sex = core::Selector::Sex
            .normalize(sex)
            .map_err(PyValueError::new_err)?;
        let species = core::Selector::Species
            .normalize(species)
            .map_err(PyValueError::new_err)?;
        Ok(Self(core::PBPKDefinition {
            sid,
            substances,
            chemistry: chemistry.unwrap_or_else(empty),
            variants,
            routes: routes.unwrap_or_else(empty),
            pd: pd.unwrap_or_else(empty),
            sex: py
                .import("pkpdsim.sex")?
                .getattr("Sex")?
                .call1((sex,))?
                .unbind(),
            age,
            species: py
                .import("pkpdsim.species")?
                .getattr("Species")?
                .call1((species,))?
                .unbind(),
            population: population.into(),
            arm_vein: arm_vein.into(),
            dynamic: dynamic.unwrap_or_else(empty),
            name,
            notes,
            observers: observers.unwrap_or_else(empty),
            creators: creators.unwrap_or_else(empty),
            parameters: parameters.unwrap_or_else(empty),
            starts: mapping(starts)?,
            deltas: deltas.unwrap_or_else(empty),
            readouts: readouts.unwrap_or_else(empty),
            slow_pools: slow_pools.unwrap_or_else(empty),
            subcellular: subcellular.unwrap_or_else(empty),
            plasma: plasma.unwrap_or_else(empty),
            circadian: circadian.unwrap_or_else(|| py.None()),
            pregnancy: pregnancy.unwrap_or_else(|| py.None()),
            adipose: adipose.unwrap_or_else(|| py.None()),
            turnover: mapping(turnover)?,
            bile_transit: bile_transit.unwrap_or_else(|| py.None()),
        }))
    }

    /// Validate mechanisms, relationships and input values, then resolve observer symbols.
    #[pyo3(signature=(*,symbols=true))]
    fn validate(slf: &Bound<'_, Self>, symbols: bool) -> PyResult<()> {
        validate(slf, symbols)
    }

    /// Couple definitions with compatible physiologies, preserving the first occurrence of each item.
    #[classmethod]
    #[pyo3(signature=(*definitions,sid))]
    fn combine<'py>(
        cls: &Bound<'py, PyType>,
        definitions: &Bound<'py, PyTuple>,
        sid: &str,
    ) -> PyResult<Bound<'py, PyAny>> {
        combine::combine(cls, definitions, sid)
    }

    /// Return the numeric value of a constant model parameter in its declared unit.
    fn parameter_value(&self, py: Python<'_>, sid: &str) -> PyResult<f64> {
        let mut values = Vec::new();
        for item in self.0.parameters.bind(py).try_iter()? {
            let item = item?;
            let key = item.getattr("sid")?.extract::<String>()?;
            let value = if key == sid {
                number(&item.getattr("value")?)?
            } else {
                None
            };
            values.push((key, value));
        }
        self.0
            .parameter_value(sid, values)
            .map_err(PyValueError::new_err)
    }

    fn __reduce__<'py>(
        slf: &Bound<'py, Self>,
    ) -> PyResult<(Bound<'py, PyType>, Bound<'py, PyTuple>)> {
        let cls = slf.get_type();
        let args = core::FIELDS
            .iter()
            .map(|&name| slf.get().field(slf.py(), name))
            .collect::<PyResult<Vec<_>>>()?;
        Ok((cls, PyTuple::new(slf.py(), args)?))
    }
}
definition_methods!(
    substances,
    chemistry,
    variants,
    routes,
    pd,
    sex,
    species,
    dynamic,
    observers,
    creators,
    parameters,
    starts,
    deltas,
    readouts,
    slow_pools,
    subcellular,
    plasma,
    circadian,
    pregnancy,
    adipose,
    turnover,
    bile_transit
);
