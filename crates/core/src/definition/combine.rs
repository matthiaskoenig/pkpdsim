//! Coupled definitions share one physiology and ordered unions of their components.
use std::collections::HashMap;

pub const PHYSIOLOGY: &[&str] = &[
    "age",
    "sex",
    "species",
    "population",
    "arm_vein",
    "circadian",
    "pregnancy",
    "adipose",
];

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum Key {
    Sid,
    Route,
    Model,
    Substance,
    Compartment,
    Mapping,
    Unique,
    Organ,
    Circulation,
    BileTransit,
}

#[derive(Clone, Copy)]
pub struct Collection {
    pub field: &'static str,
    pub label: &'static str,
    pub key: Key,
}

use Key::*;
pub const COLLECTIONS: &[Collection] = &[
    Collection {
        field: "substances",
        label: "substance",
        key: Sid,
    },
    Collection {
        field: "chemistry",
        label: "process",
        key: Sid,
    },
    Collection {
        field: "organs",
        label: "organ",
        key: Organ,
    },
    Collection {
        field: "circulation",
        label: "circulation",
        key: Circulation,
    },
    Collection {
        field: "routes",
        label: "route",
        key: Route,
    },
    Collection {
        field: "pd",
        label: "PD component",
        key: Model,
    },
    Collection {
        field: "dynamic",
        label: "dynamic",
        key: Unique,
    },
    Collection {
        field: "observers",
        label: "observer",
        key: Sid,
    },
    Collection {
        field: "parameters",
        label: "parameter",
        key: Sid,
    },
    Collection {
        field: "starts",
        label: "start of the species",
        key: Mapping,
    },
    Collection {
        field: "deltas",
        label: "delta",
        key: Unique,
    },
    Collection {
        field: "readouts",
        label: "readout",
        key: Unique,
    },
    Collection {
        field: "slow_pools",
        label: "slow pool",
        key: Substance,
    },
    Collection {
        field: "subcellular",
        label: "subcellular compartment",
        key: Compartment,
    },
    Collection {
        field: "plasma",
        label: "plasma reaction",
        key: Sid,
    },
    Collection {
        field: "bile_transit",
        label: "bile transit",
        key: BileTransit,
    },
    Collection {
        field: "turnover",
        label: "turnover of the protein",
        key: Mapping,
    },
];

/// Each intestinal segment has its own infusion rate and dose state.
pub fn route_key(kind: &str, substance: &str, segment: Option<&str>) -> String {
    if kind == "lumen"
        && let Some(segment) = segment
    {
        return format!("lumen {substance} {segment}");
    }
    format!("{kind} {substance}")
}

impl Collection {
    fn conflict(self, sid: &str, key: &str) -> String {
        let detail = match self.key {
            Organ => format!("definitions choose different variants of organ '{key}'"),
            BileTransit => return format!("Combine '{sid}': Conflicting values for bile_transit."),
            Circulation => "definitions choose different circulations".into(),
            Model => {
                format!("PD component '{key}' has different inputs or outputs in two definitions")
            }
            _ => format!(
                "{} '{key}' is defined differently by two definitions",
                self.label
            ),
        };
        format!("Combine '{sid}': the {detail}.")
    }
}

/// Keep first occurrence in input order. The host compares opaque records only
/// if their keys collide, including fitted values with identity-based metadata.
pub fn union<T, E>(
    sid: &str,
    collection: Collection,
    items: impl IntoIterator<Item = Result<(String, T), E>>,
    same: impl Fn(&T, &T) -> Result<bool, E>,
    error: impl Fn(String) -> E,
) -> Result<Vec<T>, E> {
    let mut keys = HashMap::<String, usize>::new();
    let mut values = Vec::new();
    for item in items {
        let (key, value) = item?;
        if let Some(&i) = keys.get(&key) {
            if collection.key != Unique && !same(&values[i], &value)? {
                return Err(error(collection.conflict(sid, &key)));
            }
        } else {
            keys.insert(key, values.len());
            values.push(value);
        }
    }
    Ok(values)
}
