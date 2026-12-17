//! Checks that every rule, class and unit leads to the work behind it.

use biosynthesizer::{Attributor, Citation, Class, Rule, Source, rules};

const CASES: &str = include_str!("cases.tsv");
const CLASSES: &str = include_str!("classes.tsv");
const EQUISETIN: &str = "CC=CC1C=CC2CC(C)CCC2C1(C)C(=O)C1=C(O)C(CO)N(C)C1=O";

fn rule(name: &str) -> &'static Rule {
    rules()
        .iter()
        .find(|rule| rule.name() == name)
        .unwrap_or_else(|| panic!("no rule is named `{name}`"))
}

fn urls(rule: &Rule) -> Vec<String> {
    rule.reference()
        .citations()
        .iter()
        .map(Citation::url)
        .collect()
}

#[test]
fn every_rule_and_class_links_to_a_doi() {
    let references = rules()
        .iter()
        .map(|rule| (rule.name(), rule.reference()))
        .chain(
            Class::ALL
                .iter()
                .map(|class| (class.name(), class.reference())),
        );
    for (name, reference) in references {
        assert!(!reference.citations().is_empty(), "`{name}` cites nothing");
        for citation in reference.citations() {
            assert!(
                citation.url().starts_with("https://doi.org/10."),
                "`{name}` links to `{}`",
                citation.url()
            );
        }
    }
}

#[test]
fn a_chapter_of_dewick_links_to_that_chapter() {
    let acetate = rule("acetate-chain");
    assert_eq!(
        acetate.reference().to_string(),
        "Dewick 2009, ch. 3, the acetate pathway"
    );
    assert_eq!(urls(acetate), ["https://doi.org/10.1002/9780470742761.ch3"]);
    assert_eq!(
        Class::Alkaloids.reference().citations()[0].url(),
        "https://doi.org/10.1002/9780470742761.ch6"
    );
}

#[test]
fn a_rule_backed_by_two_papers_links_to_both() {
    let reverse_prenyl = rule("reverse-prenyl");
    assert_eq!(
        reverse_prenyl.reference().to_string(),
        "Williams and Cox 2003, Acc. Chem. Res. 36, 127, brevianamides and paraherquamides; McIntosh et al. 2013, ACS Chem. Biol. 8, 877, cyanobactins"
    );
    assert_eq!(
        urls(reverse_prenyl),
        [
            "https://doi.org/10.1021/ar020229e",
            "https://doi.org/10.1021/cb300614c"
        ]
    );
}

#[test]
fn a_unit_carries_the_reference_of_its_rule() {
    let attribution = Attributor::new()
        .attribute(EQUISETIN)
        .expect("equisetin parses");
    let chain = attribution
        .units()
        .iter()
        .find(|unit| unit.rule() == "hybrid-polyketide-chain")
        .expect("equisetin holds a hybrid chain");
    assert_eq!(
        chain.reference(),
        rule("hybrid-polyketide-chain").reference()
    );
    assert_eq!(chain.reference().citations()[0].source(), Source::Fisch2013);
}

#[test]
fn the_sources_of_an_attribution_list_each_link_once() {
    let attributor = Attributor::new();
    let palmitic_acid = attributor
        .attribute("CCCCCCCCCCCCCCCC(=O)O")
        .expect("palmitic acid parses");
    assert_eq!(
        palmitic_acid.source_summary(),
        "https://doi.org/10.1002/9780470742761.ch3"
    );
    let equisetin = attributor.attribute(EQUISETIN).expect("equisetin parses");
    assert_eq!(
        equisetin.source_summary(),
        "https://doi.org/10.1002/cbic.201200624;https://doi.org/10.1039/c3ra42661k;https://doi.org/10.1002/9780470742761.ch2;https://doi.org/10.1002/9780470742761.ch7"
    );
}

/// The reference column of every row of the two test tables.
fn case_references() -> impl Iterator<Item = &'static str> {
    [(CASES, 3), (CLASSES, 4)]
        .into_iter()
        .flat_map(|(table, column)| {
            table
                .lines()
                .skip(1)
                .map(move |line| line.split('\t').nth(column).unwrap_or_default())
        })
}

#[test]
fn every_work_is_cited() {
    for &source in Source::ALL {
        let by_rule_or_class = rules()
            .iter()
            .map(Rule::reference)
            .chain(Class::ALL.iter().map(|class| class.reference()))
            .any(|reference| {
                reference
                    .citations()
                    .iter()
                    .any(|citation| citation.source() == source)
            });
        let by_case = case_references().any(|reference| {
            Source::each_cited_in(reference)
                .any(|(_, work)| work.map(|(work, _)| work) == Some(source))
        });
        assert!(
            by_rule_or_class || by_case,
            "{source} is cited by no rule, no class and no reference structure"
        );
    }
}

#[test]
fn every_reference_case_cites_a_known_work() {
    for (citation, work) in case_references().flat_map(Source::each_cited_in) {
        assert!(work.is_some(), "`{citation}` cites an unknown work");
    }
}
