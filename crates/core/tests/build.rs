use pkpdsim_core::{ModelTemplate, build_model, merge_unit_definitions};
use std::collections::BTreeMap;

fn sbml(body: &str) -> String {
    format!(
        r#"<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core"
        xmlns:sbml="http://www.sbml.org/sbml/level3/version2/core"
        xmlns:comp="http://www.sbml.org/sbml/level3/version1/comp/version1"
        level="3" version="2">{body}</sbml>"#
    )
}

#[test]
fn edits_are_scoped_and_repeatable() {
    let xml = sbml(
        r#"<model id="m"><listOfParameters>
        <parameter id="k" value="1"/><parameter id="ruled" value="1"/>
        <parameter id="init" value="3"/><parameter id="state" value="0"/>
        </listOfParameters>
        <listOfInitialAssignments><initialAssignment symbol="init"/></listOfInitialAssignments>
        <listOfRules><assignmentRule variable="ruled"/><rateRule variable="state"/></listOfRules>
        <listOfReactions><reaction id="R"><kineticLaw><listOfLocalParameters>
        <localParameter id="k" value="1"/></listOfLocalParameters></kineticLaw></reaction></listOfReactions>
        </model>"#,
    );
    let model = ModelTemplate::new(&xml).unwrap();
    assert_eq!(model.parameters().collect::<Vec<_>>(), ["k", "state"]);
    let variant = model
        .render(&BTreeMap::from([
            ("state".into(), -2.0),
            ("k".into(), 1.25),
        ]))
        .unwrap();
    assert!(variant.contains(r#"<parameter id="k" value="1.25"/>"#));
    assert!(variant.contains(r#"<localParameter id="k" value="1"/>"#));
    for (id, value) in [
        ("init", 0.0),
        ("ruled", 3.0),
        ("unknown", 1.0),
        ("k", f64::NAN),
    ] {
        assert!(model.render(&BTreeMap::from([(id.into(), value)])).is_err());
    }
    assert_eq!(model.render(&BTreeMap::new()).unwrap(), xml);
}

#[test]
fn merge_obeys_namespaces_and_collisions() {
    let xml = sbml(
        r#"<model id="m" timeUnits="B__t">
        <listOfUnitDefinitions>
        <unitDefinition id="t"><listOfUnits><unit kind="second" multiplier="60"/></listOfUnits></unitDefinition>
        <unitDefinition id="A__t"><listOfUnits><unit kind="second"/></listOfUnits></unitDefinition>
        <unitDefinition id="B__t"><listOfUnits><unit kind="second" exponent="1.0"/></listOfUnits></unitDefinition>
        </listOfUnitDefinitions>
        <annotation><item xmlns="urn:custom" units="B__t"/></annotation>
        <math xmlns="http://www.w3.org/1998/Math/MathML"><cn sbml:units="B__t">2</cn></math>
        </model>"#,
    );
    let flat = merge_unit_definitions(&xml).unwrap();
    assert_eq!(flat.matches("<unitDefinition ").count(), 2);
    assert!(flat.contains(r#"timeUnits="A__t""#));
    assert!(flat.contains(r#"sbml:units="A__t""#));
    assert!(flat.contains(r#"xmlns="urn:custom" units="B__t""#));
    assert_eq!(merge_unit_definitions(&flat).unwrap(), flat);
}

#[test]
fn refuses_external_definitions_and_malformed_input() {
    let external = sbml(
        r#"<model id="m"/><comp:listOfExternalModelDefinitions>
        <comp:externalModelDefinition comp:id="source" comp:source="missing.xml"/>
        </comp:listOfExternalModelDefinitions>"#,
    );
    assert!(
        build_model(&external)
            .unwrap_err()
            .to_string()
            .contains("external")
    );
    let dtd = format!("<!DOCTYPE sbml [<!ENTITY x 'test'>]>{}", sbml("<model/>"));
    assert!(build_model(&dtd).is_err());
    assert!(build_model("<sbml/>").is_err());
    assert!(build_model(&sbml("<model/><model/>")).is_err());
    let bad_id = sbml(
        r#"<model><listOfUnitDefinitions><unitDefinition id="bad__&quot;"/></listOfUnitDefinitions></model>"#,
    );
    assert!(merge_unit_definitions(&bad_id).is_err());
}
