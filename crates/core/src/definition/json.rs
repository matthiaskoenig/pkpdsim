//! Portable records for the browser. Nested components retain their JSON
//! payloads. Structural checks run here, builder-specific checks run when the
//! corresponding organ, reaction or observer implementation is available.
use super::{
    PBPKDefinition, Route,
    combine::{self, Key},
    dynamic, inputs, is_sid, routes, substance_id,
};
use serde::Deserialize;
use serde_json::{Value, json};
use std::collections::HashSet;

type Record = PBPKDefinition<Value>;

impl Default for Record {
    fn default() -> Self {
        Self {
            sid: String::new(),
            substances: Value::Null,
            chemistry: json!([]),
            variants: json!({"organs":{},"circulation":null}),
            routes: json!([]),
            pd: json!([]),
            sex: json!("male"),
            age: false,
            species: json!("human"),
            population: "european_icrp".into(),
            arm_vein: "pksim_default".into(),
            dynamic: json!([]),
            name: None,
            notes: None,
            observers: json!([]),
            creators: json!([]),
            parameters: json!([]),
            starts: json!({}),
            deltas: json!([]),
            readouts: json!([]),
            slow_pools: json!([]),
            subcellular: json!([]),
            plasma: json!([]),
            circadian: Value::Null,
            pregnancy: Value::Null,
            adipose: Value::Null,
            turnover: json!({}),
            bile_transit: Value::Null,
        }
    }
}

fn list<'a>(value: &'a Value, field: &str) -> Result<&'a [Value], String> {
    value
        .as_array()
        .map(Vec::as_slice)
        .ok_or_else(|| format!("{field} must be an array"))
}
fn text<'a>(item: &'a Value, name: &str) -> Result<&'a str, String> {
    item[name]
        .as_str()
        .ok_or_else(|| format!("expected a string for {name}"))
}

fn number(value: &Value) -> Result<Option<f64>, String> {
    if value.get("expression").is_some_and(Value::is_string) {
        return Ok(None);
    }
    value
        .get("value")
        .unwrap_or(value)
        .as_f64()
        .filter(|n| n.is_finite())
        .map(Some)
        .ok_or_else(|| "expected a finite number, value or formula".to_string())
}

fn key(item: &Value, kind: Key) -> Result<String, String> {
    Ok(match kind {
        Key::Sid => text(item, "sid")?.into(),
        Key::Route => combine::route_key(
            text(item, "kind")?,
            text(item, "substance")?,
            item["segment"].as_str(),
        ),
        Key::Substance => text(item, "substance")?.into(),
        Key::Model => text(&item["model"], "sid")?.into(),
        Key::Compartment => format!("{} of {}", text(item, "organelle")?, text(item, "organ")?),
        Key::Unique => item.as_str().ok_or("expected an identifier")?.into(),
        _ => return Err("unexpected collection type".into()),
    })
}

impl Record {
    fn parameters(&self) -> Result<Vec<(String, Option<f64>)>, String> {
        list(&self.parameters, "parameters")?
            .iter()
            .map(|p| Ok((text(p, "sid")?.into(), number(&p["value"])?)))
            .collect()
    }

    /// Check the parts of a record that do not require a physiological database
    /// or resolving a Python custom component. Return the normalized record.
    pub fn normalize(mut self) -> Result<Self, String> {
        if !is_sid(&self.sid) {
            return Err("expected an SBML SId for the definition".into());
        }
        self.sex = Value::from(
            super::Selector::Sex.normalize(self.sex.as_str().ok_or("expected a sex")?)?,
        );
        self.species = Value::from(
            super::Selector::Species
                .normalize(self.species.as_str().ok_or("expected a species")?)?,
        );
        let variants = self
            .variants
            .as_object_mut()
            .ok_or("expected a variants object")?;
        if variants.keys().any(|k| k != "organs" && k != "circulation") {
            return Err("unknown variant field".into());
        }
        if !variants
            .entry("organs")
            .or_insert_with(|| json!({}))
            .is_object()
            || !self.turnover.is_object()
            || !self.starts.is_object()
        {
            return Err("organs, starts and turnover must be objects".into());
        }
        variants.entry("circulation").or_insert(Value::Null);
        let mut errors = Vec::new();
        let ids = list(&self.substances, "substances")?
            .iter()
            .map(|s| text(s, "sid").map(str::to_owned))
            .collect::<Result<Vec<_>, _>>()?;
        errors.extend(inputs::duplicates("substance ids", &ids));
        let reserved = HashSet::new();
        for sid in &ids {
            substance_id(sid, &reserved, &mut errors);
        }
        let known = ids.into_iter().collect();
        let mut records = Vec::new();
        for r in list(&self.routes, "routes")? {
            let fraction = |name: &str| {
                let v = &r["depot"][name];
                if v.is_null() { Ok(None) } else { number(v) }
            };
            records.push(Route {
                kind: text(r, "kind")?.into(),
                substance: text(r, "substance")?.into(),
                deposited: fraction("fraction")?,
                swallowed: fraction("swallowed")?,
            });
        }
        routes(&records, &known, &mut errors);
        let strings = |value: &Value, field: &str| {
            list(value, field)?
                .iter()
                .map(|v| key(v, Key::Unique))
                .collect::<Result<Vec<_>, String>>()
        };
        errors.extend(dynamic(&strings(&self.dynamic, "dynamic")?));
        errors.extend(inputs::deltas(&strings(&self.deltas, "deltas")?));
        strings(&self.readouts, "readouts")?;
        let params = self
            .parameters()?
            .into_iter()
            .map(|p| p.0)
            .collect::<Vec<_>>();
        errors.extend(inputs::duplicates("parameter ids", &params));
        for id in params {
            errors.extend(inputs::parameter(&id, &reserved, &reserved));
        }
        for (records, label, identity) in [
            (&self.chemistry, "process", Key::Sid),
            (&self.pd, "PD component", Key::Model),
            (&self.observers, "observer", Key::Sid),
            (&self.slow_pools, "slow pool", Key::Substance),
            (
                &self.subcellular,
                "subcellular compartment",
                Key::Compartment,
            ),
            (&self.plasma, "plasma reaction", Key::Sid),
        ] {
            let names = list(records, label)?
                .iter()
                .map(|v| key(v, identity))
                .collect::<Result<Vec<_>, _>>()?;
            errors.extend(inputs::duplicates(&format!("{label} ids"), &names));
            if identity == Key::Sid {
                for name in names {
                    if !is_sid(&name) {
                        errors.push(format!("{label} id '{name}' is not an SBML SId"));
                    }
                }
            }
        }
        list(&self.creators, "creators")?;
        if !errors.is_empty() {
            return Err(format!(
                "Invalid PBPK definition '{}':\n- {}",
                self.sid,
                errors.join("\n- ")
            ));
        }
        Ok(self)
    }
}

fn combine_records(sid: &str, definitions: Vec<Record>) -> Result<Value, String> {
    let mut defs = Vec::new();
    for d in definitions {
        defs.push(serde_json::to_value(d.normalize()?).map_err(|e| e.to_string())?);
    }
    let first = defs
        .first()
        .ok_or_else(|| format!("Combine '{sid}': no definitions given."))?;
    let mut result = json!({"sid":sid,"variants":{}});
    for &field in combine::PHYSIOLOGY {
        if defs.iter().any(|d| d[field] != first[field]) {
            return Err(format!(
                "Combine '{sid}': the definitions differ in {field}"
            ));
        }
        result[field] = first[field].clone();
    }
    let names = defs
        .iter()
        .map(|d| text(d, "sid"))
        .collect::<Result<Vec<_>, _>>()?;
    result["notes"] = json!(format!(
        "The coupled physiology of the definitions {}.",
        names.join(", ")
    ));
    let mut creators = Vec::new();
    let mut seen = HashSet::new();
    for d in &defs {
        for c in list(&d["creators"], "creators")? {
            if seen.insert(c.to_string()) {
                creators.push(c.clone());
            }
        }
    }
    result["creators"] = Value::Array(creators);
    for &collection in combine::COLLECTIONS {
        let field = collection.field;
        let kind = collection.key;
        let mut entries = Vec::new();
        for d in &defs {
            let group = match kind {
                Key::Organ | Key::Circulation => &d["variants"][field],
                _ => &d[field],
            };
            match kind {
                Key::Mapping | Key::Organ => {
                    for (id, value) in group.as_object().ok_or("expected a mapping")? {
                        entries.push((id.clone(), (id.as_str(), value)));
                    }
                }
                Key::Circulation | Key::BileTransit => {
                    if !group.is_null() {
                        entries.push((String::new(), ("", group)));
                    }
                }
                _ => {
                    for item in list(group, field)? {
                        entries.push((key(item, kind)?, ("", item)));
                    }
                }
            }
        }
        let merged = combine::union(
            sid,
            collection,
            entries.into_iter().map(Ok),
            |a, b| Ok(a == b),
            |s| s,
        )?;
        let target = match kind {
            Key::Organ | Key::Circulation => &mut result["variants"],
            _ => &mut result,
        };
        target[field] = match kind {
            Key::Mapping | Key::Organ => Value::Object(
                merged
                    .into_iter()
                    .map(|(id, v)| (id.to_owned(), v.clone()))
                    .collect(),
            ),
            Key::Circulation | Key::BileTransit => {
                merged.first().map_or(Value::Null, |(_, v)| (*v).clone())
            }
            _ => Value::Array(merged.into_iter().map(|(_, v)| v.clone()).collect()),
        }
    }
    let record: Record = serde_json::from_value(result).map_err(|e| e.to_string())?;
    serde_json::to_value(record.normalize()?).map_err(|e| e.to_string())
}

// Limit expansion before materializing the defaults for every field. A short
// JSON array of empty objects can otherwise allocate many times its byte size.
fn definitions<'de, D: serde::Deserializer<'de>>(input: D) -> Result<Vec<Record>, D::Error> {
    struct Batch;
    impl<'de> serde::de::Visitor<'de> for Batch {
        type Value = Vec<Record>;

        fn expecting(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
            f.write_str("an array of at most 1024 definitions")
        }

        fn visit_seq<A: serde::de::SeqAccess<'de>>(
            self,
            mut seq: A,
        ) -> Result<Self::Value, A::Error> {
            let mut records = Vec::new();
            while let Some(record) = seq.next_element()? {
                if records.len() == 1024 {
                    return Err(serde::de::Error::invalid_length(1025, &self));
                }
                records.push(record);
            }
            Ok(records)
        }
    }
    input.deserialize_seq(Batch)
}

#[derive(Deserialize)]
#[serde(tag = "op", rename_all = "snake_case", deny_unknown_fields)]
enum Request {
    Normalize {
        definition: Box<Record>,
    },
    Combine {
        sid: String,
        #[serde(deserialize_with = "definitions")]
        definitions: Vec<Record>,
    },
    Parameter {
        definition: Box<Record>,
        sid: String,
    },
}

pub fn execute(input: &str) -> Result<String, String> {
    if input.len() > 4 * 1024 * 1024 {
        return Err("definition request exceeds 4 MiB".into());
    }
    let command: Request = serde_json::from_str(input).map_err(|e| e.to_string())?;
    match command {
        Request::Normalize { definition } => serde_json::to_string(&definition.normalize()?),
        Request::Combine { sid, definitions } => {
            serde_json::to_string(&combine_records(&sid, definitions)?)
        }
        Request::Parameter { definition, sid } => {
            let definition = definition.normalize()?;
            serde_json::to_string(&definition.parameter_value(&sid, definition.parameters()?)?)
        }
    }
    .map_err(|e| e.to_string())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn request(value: Value) -> Result<Value, String> {
        let response = execute(&value.to_string())?;
        serde_json::from_str(&response).map_err(|e| e.to_string())
    }

    #[test]
    fn compatible_components_retain_order_and_provenance() {
        let first = json!({
            "sid":"a", "substances":[{"sid":"parent"},{"sid":"met"}],
            "variants":{"organs":{"li":"zonated"}},
            "starts":{"C_a":0.1},
            "creators":[{"name":"a"}],
            "parameters":[{"sid":"scale","value":{"value":0.75,"source":"study"}}],
            "dynamic":["BW","HEIGHT"]
        });
        let second = json!({
            "sid":"b","substances":[{"sid":"met"},{"sid":"extra"}],
            "variants":{"organs":{"ki":"nephron"}},
            "creators":[{"name":"a"},{"name":"b"}],
            "dynamic":["BW"]
        });
        let value =
            request(json!({"op":"combine","sid":"ab","definitions":[first,second]})).unwrap();
        assert_eq!(
            value["substances"],
            json!([{"sid":"parent"},{"sid":"met"},{"sid":"extra"}])
        );
        assert_eq!(
            value["variants"]["organs"],
            json!({"li":"zonated","ki":"nephron"})
        );
        assert_eq!(value["creators"], json!([{"name":"a"},{"name":"b"}]));
        assert_eq!(value["starts"], json!({"C_a":0.1}));
        assert_eq!(value["dynamic"], json!(["BW", "HEIGHT"]));
        assert_eq!(value["parameters"][0]["value"]["source"], "study");
        let number = request(json!({"op":"parameter","definition":value,"sid":"scale"})).unwrap();
        assert_eq!(number, 0.75);
    }

    #[test]
    fn rejects_inconsistent_records() {
        for (field, invalid, expected) in [
            ("dynamic", json!(["BW", "BW"]), "more than once"),
            ("substances", json!([{"sid":"z2_x"}]), "zone token"),
            (
                "routes",
                json!([{"substance":"drug","kind":"sublingual"}]),
                "needs an oral route",
            ),
            ("species", json!("unknown"), "no Species"),
            (
                "parameters",
                json!([{"sid":"a","value":"1"}]),
                "finite number",
            ),
        ] {
            let mut definition = json!({"sid":"a","substances":[{"sid":"drug"}]});
            definition[field] = invalid;
            let error = request(json!({"op":"normalize","definition":definition})).unwrap_err();
            assert!(error.contains(expected), "{error}");
        }
    }

    #[test]
    fn formulas_require_evaluation_by_the_model() {
        let definition = json!({"sid":"m","substances":[],"parameters":[{"sid":"k","value":{"expression":"k1+k2"}}]});
        let err = request(json!({"op":"parameter","definition":definition,"sid":"k"})).unwrap_err();
        assert!(err.contains("is a formula"));
    }
}
