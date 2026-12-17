//! Checks what the rule table and the building blocks say about themselves.

use biosynthesizer::{Attributor, BuildingBlock, Rule, rules};

fn rule(name: &str) -> &'static Rule {
    rules()
        .iter()
        .find(|rule| rule.name() == name)
        .unwrap_or_else(|| panic!("no rule is named `{name}`"))
}

#[test]
fn every_rule_locates_one_of_its_blocks_on_its_example() {
    let attributor = Attributor::new();
    for rule in rules() {
        let attribution = attributor
            .attribute(rule.example())
            .unwrap_or_else(|error| panic!("example of `{}` fails, {error}", rule.name()));
        assert!(
            attribution
                .units()
                .iter()
                .any(|unit| unit.rule() == rule.name() && rule.blocks().contains(&unit.block())),
            "rule `{}` locates nothing on `{}`",
            rule.name(),
            rule.example()
        );
    }
}

#[test]
fn a_template_states_the_units_one_match_gives() {
    let flavonoid = rule("flavonoid");
    assert_eq!(flavonoid.blocks(), [BuildingBlock::C6C3, BuildingBlock::C2]);
    assert!(flavonoid.smarts().is_some());
    assert_eq!(
        flavonoid.mechanism(),
        "Each match of the pattern gives one C6C3 unit and 3 C2 units, when all of its mapped atoms are still unassigned."
    );
}

#[test]
fn a_packing_states_how_many_linked_copies_it_keeps() {
    assert_eq!(
        rule("isoprene-chain").mechanism(),
        "The pattern is laid over the unassigned atoms as many times as fit without overlap, and each copy is one C5 unit. Copies are kept where at least 2 of them are bonded together. They are kept only on a carbon skeleton that shows a carbon with two one-carbon ends, a methyl on a carbon with four carbon neighbours, a run of three methyl branches four bonds apart, a pair of methyl branches five bonds apart in an open chain or a steroid nucleus."
    );
    assert_eq!(
        rule("acetate-chain").mechanism(),
        "The pattern is laid over the unassigned atoms as many times as fit without overlap, and each copy is one C2 unit."
    );
}

#[test]
fn a_fragment_states_its_size_and_its_anchors() {
    let secologanin = rule("secologanin-unit");
    assert_eq!(secologanin.blocks(), [BuildingBlock::Secologanin]);
    assert_eq!(secologanin.smarts(), None);
    assert_eq!(
        secologanin.mechanism(),
        "8 to 10 unassigned carbons joined by carbon to carbon bonds form one secologanin unit when at least 2 bonds link them to atoms of indole.C2N units."
    );
    assert_eq!(
        rule("terpenoid-fused-ring").mechanism(),
        "5 to 10 unassigned carbons joined by carbon to carbon bonds form one C5 unit when at least 2 ring bonds link them to carbons of C5 units."
    );
    assert_eq!(
        rule("nitrogen-linked-lysine-unit").mechanism(),
        "4 to 6 unassigned carbons joined by carbon to carbon bonds or through an unassigned nitrogen, leaving out an acyl group on that nitrogen, form one C5N unit when at least 2 bonds link them to atoms of C5N units."
    );
    assert_eq!(
        rule("hybrid-polyketide-chain").mechanism(),
        "2 to 40 unassigned carbons joined by carbon to carbon bonds form one C2 unit when at least 1 bond links them to carbons of C2 units located by benzyl-tetramic-acid, aryl-2-pyridone, benzyl-isoindolone, indolylmethyl-isoindolone, alkyl-isoindolone or tetramic-acid."
    );
    assert_eq!(
        rule("late-terpenoid-remnant").mechanism(),
        "1 to 2 unassigned carbons joined by carbon to carbon bonds form one C5 unit when at least 1 bond links them to carbons of C5 or secologanin units."
    );
}

#[test]
fn a_fragment_of_one_carbon_is_stated_in_the_singular() {
    assert_eq!(
        rule("diarylheptanoid-carbon").mechanism(),
        "1 unassigned carbon forms one C2 unit when at least 2 bonds link it to carbons of C6C3 units."
    );
}

#[test]
fn every_skeleton_holds_the_carbons_of_its_block() {
    let carbons = [
        (BuildingBlock::C1, 1),
        (BuildingBlock::C2, 2),
        (BuildingBlock::C5, 5),
        (BuildingBlock::Secologanin, 10),
        (BuildingBlock::C6C3, 9),
        (BuildingBlock::C6C2, 8),
        (BuildingBlock::C6C1, 7),
        (BuildingBlock::C6C2N, 8),
        (BuildingBlock::IndoleC2N, 10),
        (BuildingBlock::Anthranilate, 7),
        (BuildingBlock::C4N, 4),
        (BuildingBlock::C5N, 5),
        (BuildingBlock::NicotinicAcid, 5),
        (BuildingBlock::Histidine, 5),
        (BuildingBlock::AminoAcid, 2),
        (BuildingBlock::Sugar, 6),
        (BuildingBlock::Purine, 5),
    ];
    assert_eq!(carbons.map(|(block, _)| block), BuildingBlock::ALL);
    let attributor = Attributor::new();
    for (block, expected) in carbons {
        let attribution = attributor
            .attribute(block.skeleton())
            .unwrap_or_else(|error| panic!("skeleton of {block} fails, {error}"));
        assert_eq!(attribution.carbon_count(), expected, "skeleton of {block}");
    }
}
