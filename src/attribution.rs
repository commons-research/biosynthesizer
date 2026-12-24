use core::str::FromStr;

use elements_rs::Element;
use smarts_rs::{AtomExpr, CompiledQuery, PreparedTarget, QueryMol};
use smiles_rs::{Smiles, bond::Bond};

use crate::{
    BuildingBlock, Class, Error, Pathway, Reference,
    classification::Classifier,
    fold::fold,
    packing::largest_disjoint_subset,
    rules::{AnchorBonds, FragmentLinks, RULES, Rule, RuleKind},
};

/// Largest number of free carbons that may separate two packed units of one chain.
const MAXIMUM_GAP: usize = 1;

/// One building block located in a structure.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Unit {
    block: BuildingBlock,
    atoms: Vec<usize>,
    carbons: usize,
    rule: &'static str,
    reference: Reference,
}

impl Unit {
    /// Building block this unit is an instance of.
    #[must_use]
    pub const fn block(&self) -> BuildingBlock {
        self.block
    }

    /// Indices of the unit's atoms, counted in the order the SMILES string writes them.
    #[must_use]
    pub fn atoms(&self) -> &[usize] {
        &self.atoms
    }

    /// Number of carbon atoms in the unit.
    #[must_use]
    pub const fn carbons(&self) -> usize {
        self.carbons
    }

    /// Name of the rule that located the unit.
    #[must_use]
    pub const fn rule(&self) -> &'static str {
        self.rule
    }

    /// Chapter and section of Dewick (2009), or the paper, behind the rule.
    #[must_use]
    pub const fn reference(&self) -> Reference {
        self.reference
    }
}

/// Carbons held together by carbon to carbon bonds, by amide bonds or by a shared unit.
///
/// Sugar units and one-carbon units on a heteroatom belong to no skeleton, so an ester, an ether
/// or a glycosidic bond separates two skeletons, while the residues of a peptide form one. A
/// one-carbon unit bonded to carbon, as the C-24 methyl of ergosterol is, belongs to the skeleton
/// that carries it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Skeleton {
    carbon_atoms: Vec<usize>,
    formula: Vec<(BuildingBlock, usize)>,
}

impl Skeleton {
    /// Indices of the skeleton's carbon atoms in ascending order.
    #[must_use]
    pub fn carbon_atoms(&self) -> &[usize] {
        &self.carbon_atoms
    }

    /// Number of units of each block in the skeleton, in the order of [`BuildingBlock`].
    ///
    /// Acetate and isoprene units are counted from their carbons, two and five to a unit,
    /// because the rules also claim the shortened ends of a chain as units.
    #[must_use]
    pub fn formula(&self) -> &[(BuildingBlock, usize)] {
        &self.formula
    }

    /// The formula as text, such as `C2:3;C6C3:1`.
    fn summary(&self) -> String {
        let entries: Vec<String> = self
            .formula
            .iter()
            .map(|(block, count)| format!("{block}:{count}"))
            .collect();
        entries.join(";")
    }
}

/// Number of units a formula gives `block`, for `units` located units that hold `carbons` carbons.
///
/// Acetate and isoprene units are counted from their carbons, two and five to a unit, because
/// the rules also claim the shortened ends of a chain as units.
const fn counted_units(block: BuildingBlock, units: usize, carbons: usize) -> usize {
    match block {
        BuildingBlock::C2 => carbons.div_ceil(2),
        BuildingBlock::C5 => carbons.div_ceil(5),
        _ => units,
    }
}

/// Carbon atoms one pathway supplies to a structure.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PathwayShare {
    /// The supplying pathway.
    pub pathway: Pathway,
    /// Number of carbon atoms assigned to the pathway.
    pub carbons: usize,
    /// `carbons` divided by the number of carbon atoms in the structure.
    pub fraction: f64,
}

/// Building blocks found in one structure.
#[derive(Debug, Clone)]
pub struct Attribution {
    molecule: Smiles,
    class: Option<Class>,
    units: Vec<Unit>,
    carbon_atoms: Vec<usize>,
    unit_of_atom: Vec<Option<usize>>,
    /// The core skeleton, then the partners in its molecule, largest first.
    skeletons: Vec<Skeleton>,
}

impl Attribution {
    /// The structure whose atom ids the units index: the canonical tautomer of the input, explicit hydrogens folded.
    #[must_use]
    pub const fn molecule(&self) -> &Smiles {
        &self.molecule
    }

    /// Class of the structure, absent when no row of the class table holds.
    #[must_use]
    pub const fn class(&self) -> Option<Class> {
        self.class
    }

    /// The class preceded by the wider classes it belongs to, written `alkaloids > ... > ergot alkaloids`.
    ///
    /// The text is empty for a structure without a class.
    #[must_use]
    pub fn class_summary(&self) -> String {
        self.class.map_or_else(String::new, |class| {
            let names: Vec<&str> = class.lineage().into_iter().map(Class::name).collect();
            names.join(" > ")
        })
    }

    /// Address of each work or chapter behind the class and the units, each once, written apart by `;`.
    ///
    /// The class comes first, then the units in the order the rules located them. The text is empty
    /// for a structure without class and units.
    #[must_use]
    pub fn source_summary(&self) -> String {
        let mut urls: Vec<String> = Vec::new();
        let references = self
            .class
            .map(Class::reference)
            .into_iter()
            .chain(self.units.iter().map(Unit::reference));
        for citation in references.flat_map(Reference::citations) {
            let url = citation.url();
            if !urls.contains(&url) {
                urls.push(url);
            }
        }
        urls.join(";")
    }

    /// Units in the order the rules located them.
    #[must_use]
    pub fn units(&self) -> &[Unit] {
        &self.units
    }

    /// Number of carbon atoms in the structure.
    #[must_use]
    pub const fn carbon_count(&self) -> usize {
        self.carbon_atoms.len()
    }

    /// Number of carbon atoms assigned to `pathway`.
    #[must_use]
    pub fn carbons(&self, pathway: Pathway) -> usize {
        self.units
            .iter()
            .filter(|unit| unit.block.pathway() == pathway)
            .map(Unit::carbons)
            .sum()
    }

    /// Pathways that supply at least one carbon atom, largest share first.
    ///
    /// More than one entry marks a hybrid origin, such as shikimate and acetate in a flavonoid.
    #[must_use]
    pub fn pathways(&self) -> Vec<PathwayShare> {
        let total = self.carbon_count();
        let mut shares: Vec<PathwayShare> = Pathway::ALL
            .into_iter()
            .filter_map(|pathway| {
                let carbons = self.carbons(pathway);
                (carbons > 0).then(|| PathwayShare {
                    pathway,
                    carbons,
                    fraction: ratio(carbons, total),
                })
            })
            .collect();
        shares.sort_by_key(|share| core::cmp::Reverse(share.carbons));
        shares
    }

    /// Carbon count of each pathway as text, largest share first, such as `shikimate:9;acetate:6`.
    #[must_use]
    pub fn pathway_summary(&self) -> String {
        let entries: Vec<String> = self
            .pathways()
            .iter()
            .map(|share| format!("{}:{}", share.pathway, share.carbons))
            .collect();
        entries.join(";")
    }

    /// Number of units of each block as text, in order of first appearance, such as `C6C3:1;C2:3`.
    #[must_use]
    pub fn block_summary(&self) -> String {
        let mut counts: Vec<(BuildingBlock, usize)> = Vec::new();
        for unit in &self.units {
            match counts.iter_mut().find(|entry| entry.0 == unit.block) {
                Some(entry) => entry.1 += 1,
                None => counts.push((unit.block, 1)),
            }
        }
        let entries: Vec<String> = counts
            .iter()
            .map(|(block, count)| format!("{block}:{count}"))
            .collect();
        entries.join(";")
    }

    /// Number of units of each block in the whole structure, in the order of [`BuildingBlock`].
    ///
    /// Acetate and isoprene units are counted from their carbons, as [`Skeleton::formula`]
    /// counts them, so a structure and its core skeleton agree on the units they share.
    #[must_use]
    pub fn formula(&self) -> Vec<(BuildingBlock, usize)> {
        let mut blocks: Vec<(BuildingBlock, usize, usize)> = Vec::new();
        for unit in &self.units {
            match blocks.iter_mut().find(|entry| entry.0 == unit.block) {
                Some(entry) => {
                    entry.1 += 1;
                    entry.2 += unit.carbons;
                }
                None => blocks.push((unit.block, 1, unit.carbons)),
            }
        }
        blocks.sort_unstable_by_key(|entry| entry.0);
        blocks
            .into_iter()
            .map(|(block, units, carbons)| (block, counted_units(block, units, carbons)))
            .collect()
    }

    /// The largest skeleton of the structure, absent when every carbon is in a sugar unit or in a one-carbon unit on a heteroatom.
    ///
    /// Of two skeletons of the same size, the one written first in the SMILES string is the core.
    #[must_use]
    pub fn core(&self) -> Option<&Skeleton> {
        self.skeletons.first()
    }

    /// The other skeletons of the molecule that holds the core, largest first.
    ///
    /// A partner hangs on the core through an ester or an ether, as an acetyl or a galloyl group
    /// does, or through a sugar or one-carbon unit.
    #[must_use]
    pub fn partners(&self) -> &[Skeleton] {
        self.skeletons.get(1..).unwrap_or_default()
    }

    /// Formula of the core skeleton as text, such as `C2:3;C6C3:1`, empty without a core.
    #[must_use]
    pub fn core_summary(&self) -> String {
        self.core().map_or_else(String::new, Skeleton::summary)
    }

    /// Formula of each partner as text, largest partner first, such as `C6C3:1|C2:1`.
    #[must_use]
    pub fn partner_summary(&self) -> String {
        let entries: Vec<String> = self.partners().iter().map(Skeleton::summary).collect();
        entries.join("|")
    }

    /// Indices of the carbon atoms no rule assigned.
    #[must_use]
    pub fn unassigned_carbons(&self) -> Vec<usize> {
        self.carbon_atoms
            .iter()
            .copied()
            .filter(|&atom| self.unit_of_atom[atom].is_none())
            .collect()
    }

    /// Fraction of the carbon atoms assigned to a unit, or zero for a structure without carbon.
    #[must_use]
    pub fn coverage(&self) -> f64 {
        let total = self.carbon_count();
        ratio(total - self.unassigned_carbons().len(), total)
    }
}

#[expect(
    clippy::cast_precision_loss,
    reason = "atom counts are far below the 2^52 limit of exact f64 integers"
)]
fn ratio(part: usize, whole: usize) -> f64 {
    if whole == 0 {
        0.0
    } else {
        part as f64 / whole as f64
    }
}

/// Assigns the atoms of a structure to biosynthetic building blocks.
///
/// Building an `Attributor` compiles the rule table, so one instance should serve many structures.
pub struct Attributor {
    rules: Vec<CompiledRule>,
    classifier: Classifier,
}

struct CompiledRule {
    rule: &'static Rule,
    matcher: Matcher,
}

enum Matcher {
    Template {
        query: CompiledQuery,
        /// Block and query atom positions of each unit a match yields.
        groups: Vec<(BuildingBlock, Vec<usize>)>,
    },
    Packing {
        query: CompiledQuery,
        positions: Vec<usize>,
        block: BuildingBlock,
        minimum_linked_units: usize,
        signs: Vec<CompiledQuery>,
    },
    Fragment,
    Fold,
}

impl Default for Attributor {
    fn default() -> Self {
        Self::new()
    }
}

impl Attributor {
    /// Compiles the built-in rule table.
    ///
    /// # Panics
    ///
    /// Panics when a built-in rule holds an invalid SMARTS pattern or an unlisted map number,
    /// which the crate's tests exclude.
    #[must_use]
    pub fn new() -> Self {
        Self {
            rules: RULES
                .iter()
                .map(|rule| CompiledRule {
                    rule,
                    matcher: compile(rule),
                })
                .collect(),
            classifier: Classifier::new(),
        }
    }

    /// Locates the building blocks of the structure written as `smiles`.
    ///
    /// # Errors
    ///
    /// Returns [`Error::EmptySmiles`] for blank input and [`Error::InvalidSmiles`] when the text does not parse.
    pub fn attribute(&self, smiles: &str) -> Result<Attribution, Error> {
        let smiles = smiles.trim();
        if smiles.is_empty() {
            return Err(Error::EmptySmiles);
        }
        // A hydrogen moving on or off carbon is an isomerisation, which would rewrite sugars and stereocentres.
        let molecule = tautome_rs::canonical(
            Smiles::from_str(smiles)?,
            tautome_rs::HydrogenShifts::BetweenHeteroatoms,
        );
        // The attribution keeps the molecule its atom ids index.
        let target = PreparedTarget::new(molecule.clone());
        let mut workspace = Workspace::new(&target);
        for compiled in &self.rules {
            workspace.apply(compiled);
        }
        let class = self
            .classifier
            .classify(&target, &workspace.units, &workspace.core_carbons());
        let skeletons = workspace.skeletons();
        Ok(workspace.finish(molecule, class, skeletons))
    }
}

fn compile(rule: &'static Rule) -> Matcher {
    match rule.kind {
        RuleKind::Template { smarts, blocks, .. } => {
            let (query, maps) = parse(rule.name, smarts);
            let mut groups: Vec<(u32, BuildingBlock, Vec<usize>)> = Vec::new();
            for (position, map) in maps.into_iter().enumerate() {
                let Some(map) = map else { continue };
                if let Some(group) = groups.iter_mut().find(|group| group.0 == map) {
                    group.2.push(position);
                } else {
                    let block = blocks
                        .iter()
                        .find(|entry| entry.0 == map)
                        .unwrap_or_else(|| {
                            panic!("rule `{}` lists no block for map {map}", rule.name)
                        })
                        .1;
                    groups.push((map, block, vec![position]));
                }
            }
            Matcher::Template {
                query,
                groups: groups
                    .into_iter()
                    .map(|(_, block, positions)| (block, positions))
                    .collect(),
            }
        }
        RuleKind::Packing {
            smarts,
            block,
            minimum_linked_units,
            signs,
        } => {
            let (query, maps) = parse(rule.name, smarts);
            let signs = signs
                .iter()
                .map(|sign| parse(rule.name, sign.smarts).0)
                .collect();
            let positions = maps
                .iter()
                .enumerate()
                .filter_map(|(position, map)| map.map(|_| position))
                .collect();
            Matcher::Packing {
                query,
                positions,
                block,
                minimum_linked_units,
                signs,
            }
        }
        RuleKind::Fragment { .. } => Matcher::Fragment,
        RuleKind::Fold { .. } => Matcher::Fold,
    }
}

/// Compiles `smarts` and returns it with the map number of each query atom.
fn parse(rule_name: &str, smarts: &str) -> (CompiledQuery, Vec<Option<u32>>) {
    let query = QueryMol::from_str(smarts)
        .unwrap_or_else(|error| panic!("rule `{rule_name}` holds an invalid SMARTS, {error}"));
    let maps = query
        .atoms()
        .iter()
        .map(|atom| match &atom.expr {
            AtomExpr::Bracket(bracket) => bracket.atom_map,
            AtomExpr::Wildcard | AtomExpr::Bare { .. } => None,
        })
        .collect();
    let compiled = CompiledQuery::new(query)
        .unwrap_or_else(|error| panic!("rule `{rule_name}` holds an unsupported SMARTS, {error}"));
    (compiled, maps)
}

struct Workspace<'a> {
    target: &'a PreparedTarget,
    neighbors: Vec<Vec<usize>>,
    is_carbon: Vec<bool>,
    is_nitrogen: Vec<bool>,
    /// Carbons that hold a double bond to oxygen.
    is_acyl_carbon: Vec<bool>,
    /// Carbons bonded to oxygen.
    is_oxygenated_carbon: Vec<bool>,
    unit_of_atom: Vec<Option<usize>>,
    units: Vec<Unit>,
}

impl<'a> Workspace<'a> {
    fn new(target: &'a PreparedTarget) -> Self {
        let atom_count = target.atom_count();
        let molecule = target.target();
        let neighbors = (0..atom_count)
            .map(|atom| {
                molecule
                    .edges_for_node(atom)
                    .map(|edge| {
                        if edge.source() == atom {
                            edge.target()
                        } else {
                            edge.source()
                        }
                    })
                    .collect()
            })
            .collect();
        let atoms_of = |wanted: Element| -> Vec<bool> {
            (0..atom_count)
                .map(|atom| {
                    target
                        .atom(atom)
                        .and_then(smiles_rs::atom::Atom::element)
                        .is_some_and(|element| element == wanted)
                })
                .collect()
        };
        let is_carbon = atoms_of(Element::C);
        let is_oxygen = atoms_of(Element::O);
        let is_oxygenated_carbon = (0..atom_count)
            .map(|atom| {
                is_carbon[atom]
                    && molecule
                        .edges_for_node(atom)
                        .any(|edge| is_oxygen[edge.source()] || is_oxygen[edge.target()])
            })
            .collect();
        let is_acyl_carbon = (0..atom_count)
            .map(|atom| {
                is_carbon[atom]
                    && molecule.edges_for_node(atom).any(|edge| {
                        edge.bond() == Bond::Double
                            && (is_oxygen[edge.source()] || is_oxygen[edge.target()])
                    })
            })
            .collect();
        Self {
            target,
            neighbors,
            is_carbon,
            is_nitrogen: atoms_of(Element::N),
            is_acyl_carbon,
            is_oxygenated_carbon,
            unit_of_atom: vec![None; atom_count],
            units: Vec::new(),
        }
    }

    /// Carbons per pathway in the largest carbon skeleton, with sugar units and one-carbon units on a heteroatom set aside.
    ///
    /// A skeleton is a set of carbons joined by carbon to carbon bonds, so an ester, an amide or a
    /// glycosidic bond separates two skeletons. The class table is written against this skeleton,
    /// which stops at an amide where [`Self::skeletons`] goes on.
    fn core_carbons(&self) -> [usize; Pathway::ALL.len()] {
        let pathway_of =
            |atom: usize| self.unit_of_atom[atom].map(|unit| self.units[unit].block.pathway());
        let in_skeleton = |atom: usize| self.is_skeleton_carbon(atom);
        let mut visited = vec![false; self.is_carbon.len()];
        let mut core = [0; Pathway::ALL.len()];
        let mut core_size = 0;
        for start in 0..self.is_carbon.len() {
            if visited[start] || !in_skeleton(start) {
                continue;
            }
            visited[start] = true;
            let mut counts = [0; Pathway::ALL.len()];
            let mut size = 0;
            let mut pending = vec![start];
            while let Some(atom) = pending.pop() {
                size += 1;
                if let Some(pathway) = pathway_of(atom) {
                    counts[pathway.index()] += 1;
                }
                for &neighbor in &self.neighbors[atom] {
                    if !visited[neighbor] && in_skeleton(neighbor) {
                        visited[neighbor] = true;
                        pending.push(neighbor);
                    }
                }
            }
            if size > core_size {
                core_size = size;
                core = counts;
            }
        }
        core
    }

    /// Splits the carbons into skeletons and returns the largest, then the others of its molecule by falling size.
    ///
    /// Two carbons share a skeleton when a carbon to carbon bond, the nitrogen of an amide or a
    /// unit joins them. The carbons of sugar units and of one-carbon units on a heteroatom are left out.
    fn skeletons(&self) -> Vec<Skeleton> {
        let in_skeleton = |atom: usize| self.is_skeleton_carbon(atom);
        let mut visited = vec![false; self.is_carbon.len()];
        let mut is_unit_counted = vec![false; self.units.len()];
        let mut skeletons: Vec<Skeleton> = Vec::new();
        let mut core = 0;
        for start in 0..self.is_carbon.len() {
            if visited[start] || !in_skeleton(start) {
                continue;
            }
            visited[start] = true;
            let mut carbon_atoms = Vec::new();
            // Units and carbons of each block.
            let mut blocks: Vec<(BuildingBlock, usize, usize)> = Vec::new();
            let mut pending = vec![start];
            while let Some(atom) = pending.pop() {
                carbon_atoms.push(atom);
                let unit = self.unit_of_atom[atom]
                    .filter(|&unit| !core::mem::replace(&mut is_unit_counted[unit], true))
                    .map(|unit| &self.units[unit]);
                if let Some(unit) = unit {
                    match blocks.iter_mut().find(|entry| entry.0 == unit.block) {
                        Some(entry) => {
                            entry.1 += 1;
                            entry.2 += unit.carbons;
                        }
                        None => blocks.push((unit.block, 1, unit.carbons)),
                    }
                }
                let same_unit = unit.map_or(&[][..], |unit| &unit.atoms);
                let across_amides = self.neighbors[atom]
                    .iter()
                    .filter(|&&nitrogen| self.is_amide_nitrogen(nitrogen))
                    .flat_map(|&nitrogen| &self.neighbors[nitrogen]);
                for &next in self.neighbors[atom]
                    .iter()
                    .chain(same_unit)
                    .chain(across_amides)
                {
                    if !visited[next] && in_skeleton(next) {
                        visited[next] = true;
                        pending.push(next);
                    }
                }
            }
            carbon_atoms.sort_unstable();
            blocks.sort_unstable_by_key(|entry| entry.0);
            if skeletons
                .get(core)
                .is_some_and(|largest| carbon_atoms.len() > largest.carbon_atoms.len())
            {
                core = skeletons.len();
            }
            skeletons.push(Skeleton {
                carbon_atoms,
                formula: blocks
                    .into_iter()
                    .map(|(block, units, carbons)| (block, counted_units(block, units, carbons)))
                    .collect(),
            });
        }
        if skeletons.is_empty() {
            return skeletons;
        }
        skeletons.swap(0, core);
        let in_core_molecule = self.molecule_of(skeletons[0].carbon_atoms[0]);
        let mut partners = skeletons.split_off(1);
        partners.retain(|skeleton| in_core_molecule[skeleton.carbon_atoms[0]]);
        partners.sort_by_key(|skeleton| {
            (
                core::cmp::Reverse(skeleton.carbon_atoms.len()),
                skeleton.carbon_atoms[0],
            )
        });
        skeletons.append(&mut partners);
        skeletons
    }

    /// Whether `atom` is a carbon that counts towards a skeleton.
    ///
    /// A sugar carbon does not, and a one-carbon unit does only when it is bonded to carbon.
    fn is_skeleton_carbon(&self, atom: usize) -> bool {
        self.is_carbon[atom]
            && match self.unit_of_atom[atom].map(|unit| self.units[unit].block.pathway()) {
                Some(Pathway::Carbohydrate) => false,
                Some(Pathway::OneCarbon) => self.neighbors[atom]
                    .iter()
                    .any(|&neighbor| self.is_carbon[neighbor]),
                _ => true,
            }
    }

    /// Whether `atom` is a nitrogen bonded to a carbon that carries a doubly bonded oxygen.
    fn is_amide_nitrogen(&self, atom: usize) -> bool {
        self.is_nitrogen[atom]
            && self.neighbors[atom]
                .iter()
                .any(|&carbon| self.is_acyl_carbon[carbon])
    }

    /// Marks the atoms bonded, directly or not, to `atom`.
    fn molecule_of(&self, atom: usize) -> Vec<bool> {
        let mut reached = vec![false; self.neighbors.len()];
        reached[atom] = true;
        let mut pending = vec![atom];
        while let Some(atom) = pending.pop() {
            for &neighbor in &self.neighbors[atom] {
                if !reached[neighbor] {
                    reached[neighbor] = true;
                    pending.push(neighbor);
                }
            }
        }
        reached
    }

    fn finish(
        self,
        molecule: Smiles,
        class: Option<Class>,
        skeletons: Vec<Skeleton>,
    ) -> Attribution {
        Attribution {
            molecule,
            class,
            units: self.units,
            carbon_atoms: self
                .is_carbon
                .iter()
                .enumerate()
                .filter_map(|(atom, &is_carbon)| is_carbon.then_some(atom))
                .collect(),
            unit_of_atom: self.unit_of_atom,
            skeletons,
        }
    }

    fn apply(&mut self, compiled: &CompiledRule) {
        match (&compiled.matcher, &compiled.rule.kind) {
            (Matcher::Template { query, groups }, _) => {
                for found in query.substructure_matches(self.target) {
                    let units: Vec<(BuildingBlock, Vec<usize>)> = groups
                        .iter()
                        .map(|(block, positions)| {
                            (
                                *block,
                                positions.iter().map(|&position| found[position]).collect(),
                            )
                        })
                        .collect();
                    if units.iter().all(|(_, atoms)| self.all_free(atoms)) {
                        for (block, atoms) in units {
                            self.claim(compiled.rule, block, atoms);
                        }
                    }
                }
            }
            (
                Matcher::Packing {
                    query,
                    positions,
                    block,
                    minimum_linked_units,
                    signs,
                },
                _,
            ) => {
                let mut candidates: Vec<Vec<usize>> = query
                    .substructure_matches(self.target)
                    .iter()
                    .map(|found| {
                        let mut atoms: Vec<usize> =
                            positions.iter().map(|&position| found[position]).collect();
                        atoms.sort_unstable();
                        atoms
                    })
                    .filter(|atoms| self.all_free(atoms))
                    .collect();
                candidates.sort_unstable();
                candidates.dedup();
                let mut packed: Vec<Vec<usize>> =
                    largest_disjoint_subset(&candidates, self.unit_of_atom.len())
                        .into_iter()
                        .map(|index| core::mem::take(&mut candidates[index]))
                        .collect();
                let mut clusters = self.linked_clusters(&packed);
                clusters.retain(|cluster| cluster.len() >= *minimum_linked_units);
                self.retain_signed(&mut clusters, &packed, signs);
                for index in clusters.into_iter().flatten() {
                    self.claim(compiled.rule, *block, core::mem::take(&mut packed[index]));
                }
            }
            (
                Matcher::Fragment,
                RuleKind::Fragment {
                    anchors,
                    located_by,
                    block,
                    minimum_carbons,
                    maximum_carbons,
                    minimum_bonds,
                    anchor_bonds,
                    links,
                },
            ) => {
                for fragment in self.free_fragments(*links) {
                    let carbons = fragment
                        .iter()
                        .filter(|&&atom| self.is_carbon[atom])
                        .count();
                    if carbons < *minimum_carbons || carbons > *maximum_carbons {
                        continue;
                    }
                    let bonds = fragment
                        .iter()
                        .flat_map(|&atom| {
                            self.neighbors[atom]
                                .iter()
                                .map(move |&neighbor| (atom, neighbor))
                        })
                        .filter(|&(atom, neighbor)| match anchor_bonds {
                            AnchorBonds::Any => true,
                            AnchorBonds::Carbon => self.is_carbon[neighbor],
                            AnchorBonds::CarbonInRing => {
                                self.is_carbon[neighbor] && self.target.is_ring_bond(atom, neighbor)
                            }
                        })
                        .filter(|&(_, neighbor)| self.is_anchor(neighbor, anchors, located_by))
                        .count();
                    if bonds >= *minimum_bonds {
                        self.claim(compiled.rule, *block, fragment);
                    }
                }
            }
            (Matcher::Fold, RuleKind::Fold { reads }) => self.fold(compiled.rule, reads),
            (Matcher::Fragment | Matcher::Fold, _) => {}
        }
    }

    /// Reads the C2 units that the `reads` rules located on each carbon skeleton again as one folded chain.
    ///
    /// A unit the chain keeps stays with the rule that located it, and a new unit goes to `rule`.
    fn fold(&mut self, rule: &'static Rule, reads: &[&str]) {
        let mut on_chain = vec![false; self.unit_of_atom.len()];
        for unit in &self.units {
            if unit.block == BuildingBlock::C2
                && reads.contains(&unit.rule)
                && unit.atoms.iter().all(|&atom| self.is_carbon[atom])
            {
                for &atom in &unit.atoms {
                    on_chain[atom] = true;
                }
            }
        }
        let mut dropped = vec![false; self.units.len()];
        let mut added: Vec<Vec<usize>> = Vec::new();
        let mut reached = vec![false; on_chain.len()];
        let chain_carbons: Vec<usize> = on_chain
            .iter()
            .enumerate()
            .filter_map(|(atom, &on)| on.then_some(atom))
            .collect();
        for &start in &chain_carbons {
            if reached[start] {
                continue;
            }
            reached[start] = true;
            let mut carbons = vec![start];
            let mut index = 0;
            while let Some(&atom) = carbons.get(index) {
                index += 1;
                for &neighbor in &self.neighbors[atom] {
                    if on_chain[neighbor] && !reached[neighbor] {
                        reached[neighbor] = true;
                        carbons.push(neighbor);
                    }
                }
            }
            carbons.sort_unstable();
            let mut members: Vec<usize> = carbons
                .iter()
                .filter_map(|&atom| self.unit_of_atom[atom])
                .collect();
            members.sort_unstable();
            members.dedup();
            let present: Vec<Vec<usize>> = members
                .iter()
                .map(|&unit| {
                    let mut atoms = self.units[unit].atoms.clone();
                    atoms.sort_unstable();
                    atoms
                })
                .collect();
            let Some(mut chain) = fold(
                &carbons,
                &self.neighbors,
                &self.is_oxygenated_carbon,
                &present,
            ) else {
                continue;
            };
            for group in &mut chain {
                group.sort_unstable();
            }
            for (&unit, atoms) in members.iter().zip(&present) {
                if !chain.contains(atoms) {
                    dropped[unit] = true;
                }
            }
            added.extend(chain.into_iter().filter(|group| !present.contains(group)));
        }
        if added.is_empty() {
            return;
        }
        let units = core::mem::take(&mut self.units);
        self.unit_of_atom.fill(None);
        for (unit, _) in units
            .into_iter()
            .zip(dropped)
            .filter(|&(_, dropped)| !dropped)
        {
            let index = self.units.len();
            for &atom in &unit.atoms {
                self.unit_of_atom[atom] = Some(index);
            }
            self.units.push(unit);
        }
        for atoms in added {
            self.claim(rule, BuildingBlock::C2, atoms);
        }
    }

    /// Tells whether `atom` belongs to a unit of one of the `anchors` blocks that one of the `located_by` rules located, any rule when none is named.
    fn is_anchor(&self, atom: usize, anchors: &[BuildingBlock], located_by: &[&str]) -> bool {
        self.unit_of_atom[atom].is_some_and(|unit| {
            let unit = &self.units[unit];
            anchors.contains(&unit.block)
                && (located_by.is_empty() || located_by.contains(&unit.rule))
        })
    }

    /// Keeps the clusters of `packed` units that lie on a carbon skeleton showing one of the `signs`, and all of them when no sign is listed.
    ///
    /// A carbon skeleton is every carbon reached through carbon to carbon bonds, whatever unit holds it.
    /// It shows a sign when a match of the pattern has its first atom in it.
    fn retain_signed(
        &self,
        clusters: &mut Vec<Vec<usize>>,
        packed: &[Vec<usize>],
        signs: &[CompiledQuery],
    ) {
        if signs.is_empty() {
            return;
        }
        let mut has_sign = vec![false; self.is_carbon.len()];
        for sign in signs {
            if clusters
                .iter()
                .all(|cluster| has_sign[packed[cluster[0]][0]])
            {
                break;
            }
            for found in sign.substructure_matches(self.target) {
                let start = found[0];
                if has_sign[start] || !self.is_carbon[start] {
                    continue;
                }
                has_sign[start] = true;
                let mut pending = vec![start];
                while let Some(atom) = pending.pop() {
                    for &neighbor in &self.neighbors[atom] {
                        if self.is_carbon[neighbor] && !has_sign[neighbor] {
                            has_sign[neighbor] = true;
                            pending.push(neighbor);
                        }
                    }
                }
            }
        }
        clusters.retain(|cluster| has_sign[packed[cluster[0]][0]]);
    }

    fn all_free(&self, atoms: &[usize]) -> bool {
        atoms.iter().all(|&atom| self.unit_of_atom[atom].is_none())
    }

    fn claim(&mut self, rule: &'static Rule, block: BuildingBlock, atoms: Vec<usize>) {
        let index = self.units.len();
        for &atom in &atoms {
            self.unit_of_atom[atom] = Some(index);
        }
        self.units.push(Unit {
            block,
            carbons: atoms.iter().filter(|&&atom| self.is_carbon[atom]).count(),
            atoms,
            rule: rule.name,
            reference: rule.reference,
        });
    }

    /// Groups the packed units joined by a bond or by at most `MAXIMUM_GAP` free carbons, as indices into `packed`.
    fn linked_clusters(&self, packed: &[Vec<usize>]) -> Vec<Vec<usize>> {
        let mut unit_of_packed_atom = vec![None; self.unit_of_atom.len()];
        for (index, atoms) in packed.iter().enumerate() {
            for &atom in atoms {
                unit_of_packed_atom[atom] = Some(index);
            }
        }
        let mut is_clustered = vec![false; packed.len()];
        let mut clusters: Vec<Vec<usize>> = Vec::new();
        for start in 0..packed.len() {
            if is_clustered[start] {
                continue;
            }
            is_clustered[start] = true;
            let mut members = vec![start];
            let mut pending = vec![start];
            while let Some(unit) = pending.pop() {
                for other in self.units_near(&packed[unit], &unit_of_packed_atom) {
                    if !is_clustered[other] {
                        is_clustered[other] = true;
                        members.push(other);
                        pending.push(other);
                    }
                }
            }
            clusters.push(members);
        }
        clusters
    }

    /// Returns the packed units reached from `atoms` across at most `MAXIMUM_GAP` free carbons.
    fn units_near(&self, atoms: &[usize], unit_of_packed_atom: &[Option<usize>]) -> Vec<usize> {
        let mut visited = vec![false; self.unit_of_atom.len()];
        for &atom in atoms {
            visited[atom] = true;
        }
        let mut reached = Vec::new();
        let mut frontier = atoms.to_vec();
        for gap in 0..=MAXIMUM_GAP {
            let mut next = Vec::new();
            for &atom in &frontier {
                for &neighbor in &self.neighbors[atom] {
                    if visited[neighbor] {
                        continue;
                    }
                    visited[neighbor] = true;
                    if let Some(unit) = unit_of_packed_atom[neighbor] {
                        reached.push(unit);
                    } else if gap < MAXIMUM_GAP
                        && self.is_carbon[neighbor]
                        && self.unit_of_atom[neighbor].is_none()
                    {
                        next.push(neighbor);
                    }
                }
            }
            frontier = next;
        }
        reached
    }

    /// Returns the sets of free atoms that `links` holds together, each grown from a free carbon.
    fn free_fragments(&self, links: FragmentLinks) -> Vec<Vec<usize>> {
        let is_free_carbon =
            |atom: usize| self.is_carbon[atom] && self.unit_of_atom[atom].is_none();
        let belongs = |atom: usize| {
            is_free_carbon(atom)
                || (links == FragmentLinks::CarbonOrFreeNitrogen
                    && self.is_nitrogen[atom]
                    && self.unit_of_atom[atom].is_none())
        };
        // An acyl group on a nitrogen is an acetate or one-carbon unit of its own, unless a ring holds the bond as in a lactam.
        let is_acyl_on_nitrogen = |left: usize, right: usize| {
            ((self.is_nitrogen[left] && self.is_acyl_carbon[right])
                || (self.is_nitrogen[right] && self.is_acyl_carbon[left]))
                && !self.target.is_ring_bond(left, right)
        };
        let mut visited = vec![false; self.is_carbon.len()];
        let mut fragments = Vec::new();
        for start in 0..self.is_carbon.len() {
            if visited[start] || !is_free_carbon(start) {
                continue;
            }
            visited[start] = true;
            let mut fragment = vec![start];
            let mut pending = vec![start];
            while let Some(atom) = pending.pop() {
                for &neighbor in &self.neighbors[atom] {
                    if !visited[neighbor]
                        && belongs(neighbor)
                        && !is_acyl_on_nitrogen(atom, neighbor)
                    {
                        visited[neighbor] = true;
                        fragment.push(neighbor);
                        pending.push(neighbor);
                    }
                }
            }
            fragment.sort_unstable();
            fragments.push(fragment);
        }
        fragments
    }
}
