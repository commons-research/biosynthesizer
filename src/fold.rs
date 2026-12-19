//! Reading the acetate carbons of one carbon skeleton as a single folded poly-beta-keto chain.
//!
//! A polyketide grows by adding two carbons at a time to its thioester end, so along the chain
//! every acetate unit is two neighbouring carbons. Counted from the carboxyl end, the carbonyl
//! carbons that keep or lose their oxygen sit at odd places, and the methylene carbons at even
//! places, which only a later oxidation such as the C-10 carbonyl of an anthraquinone oxygenates.

/// Largest number of path extensions explored, after which the best chain found so far is kept.
const NODE_BUDGET: usize = 200_000;

/// The acetate units of the chain that best reads `carbons`, each as its atoms, or nothing when
/// no path passes once through every carbon.
///
/// `carbons` is sorted. `neighbors` lists the bonded atoms of every atom of the structure,
/// `oxygenated` tells which atoms are carbons bonded to oxygen, and `present` holds the units
/// already located on `carbons`, which decide between chains that read the structure equally well.
pub(crate) fn fold(
    carbons: &[usize],
    neighbors: &[Vec<usize>],
    oxygenated: &[bool],
    present: &[Vec<usize>],
) -> Option<Vec<Vec<usize>>> {
    if carbons.len() < 3 {
        return None;
    }
    let local = |atom: usize| carbons.binary_search(&atom).ok();
    let adjacency: Vec<Vec<usize>> = carbons
        .iter()
        .map(|&atom| {
            neighbors[atom]
                .iter()
                .filter_map(|&neighbor| local(neighbor))
                .collect()
        })
        .collect();
    if adjacency.iter().filter(|links| links.len() < 2).count() > 2 {
        return None;
    }
    let mut unit_of = vec![None; carbons.len()];
    let mut unit_sizes = Vec::with_capacity(present.len());
    for (index, atoms) in present.iter().enumerate() {
        for &atom in atoms {
            if let Some(position) = local(atom) {
                unit_of[position] = Some(index);
            }
        }
        unit_sizes.push(atoms.len());
    }
    let oxygenated: Vec<bool> = carbons.iter().map(|&atom| oxygenated[atom]).collect();
    let mut search = Search {
        adjacency: &adjacency,
        oxygenated: &oxygenated,
        unit_of: &unit_of,
        unit_sizes: &unit_sizes,
        visited: vec![false; carbons.len()],
        path: Vec::with_capacity(carbons.len()),
        best: None,
        nodes: 0,
    };
    for start in 0..carbons.len() {
        search.visit(start);
    }
    let (_, path) = search.best?;
    Some(
        pairs(&path)
            .map(|group| group.iter().map(|&position| carbons[position]).collect())
            .collect(),
    )
}

/// How well a chain reads the structure, where a smaller value reads it better.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
struct Score {
    /// Carbons bearing oxygen at even places, which only a later oxidation explains.
    misplaced_oxygens: usize,
    /// Whether the first carbonyl place lacks its oxygen, which the thioester carbon keeps and
    /// which a carboxyl lost after the polyketide was released leaves beside a phenol.
    bare_first_carbonyl: bool,
    /// Present units the chain splits.
    split_units: usize,
}

struct Search<'a> {
    adjacency: &'a [Vec<usize>],
    oxygenated: &'a [bool],
    /// Present unit holding each carbon.
    unit_of: &'a [Option<usize>],
    unit_sizes: &'a [usize],
    visited: Vec<bool>,
    path: Vec<usize>,
    best: Option<(Score, Vec<usize>)>,
    nodes: usize,
}

impl Search<'_> {
    /// Puts `carbon` at the head of the path, explores every chain that goes on from it, and takes it off again.
    fn visit(&mut self, carbon: usize) {
        self.visited[carbon] = true;
        self.path.push(carbon);
        if !self.stranded(carbon) {
            self.explore(carbon);
        }
        self.path.pop();
        self.visited[carbon] = false;
    }

    fn explore(&mut self, head: usize) {
        if self.nodes >= NODE_BUDGET {
            return;
        }
        self.nodes += 1;
        if self.path.len() == self.adjacency.len() {
            self.consider();
            return;
        }
        let adjacency = self.adjacency;
        for &next in &adjacency[head] {
            if !self.visited[next] {
                self.visit(next);
            }
        }
    }

    /// Tells whether the carbons not yet on the path can no longer follow `head` in one run.
    ///
    /// Every carbon still to come needs two neighbours among those carbons and `head`, except
    /// the one that ends the chain.
    fn stranded(&self, head: usize) -> bool {
        let mut ends = 0;
        for (links, _) in self
            .adjacency
            .iter()
            .zip(&self.visited)
            .filter(|&(_, &visited)| !visited)
        {
            let open = links
                .iter()
                .filter(|&&neighbor| !self.visited[neighbor] || neighbor == head)
                .count();
            if open == 0 {
                return true;
            }
            if open == 1 {
                ends += 1;
                if ends > 1 {
                    return true;
                }
            }
        }
        false
    }

    fn consider(&mut self) {
        let score = self.score();
        if self.best.as_ref().is_none_or(|(best, _)| score < *best) {
            self.best = Some((score, self.path.clone()));
        }
    }

    fn score(&self) -> Score {
        // A chain of odd length lost its carboxyl carbon, so its first carbon holds the second place.
        let first_place = if self.path.len().is_multiple_of(2) {
            1
        } else {
            2
        };
        let misplaced_oxygens = self
            .path
            .iter()
            .enumerate()
            .filter(|&(index, &carbon)| {
                self.oxygenated[carbon] && (index + first_place).is_multiple_of(2)
            })
            .count();
        let first_carbonyl = self.path[first_place - 1];
        let kept = pairs(&self.path)
            .filter(|group| {
                let unit = self.unit_of[group[0]];
                unit.is_some()
                    && group.iter().all(|&carbon| self.unit_of[carbon] == unit)
                    && unit.is_some_and(|unit| self.unit_sizes[unit] == group.len())
            })
            .count();
        Score {
            misplaced_oxygens,
            bare_first_carbonyl: !self.oxygenated[first_carbonyl],
            split_units: self.unit_sizes.len().saturating_sub(kept),
        }
    }
}

/// The units along a chain written from its carboxyl end, a lone first carbon on a chain of odd length.
fn pairs(path: &[usize]) -> impl Iterator<Item = &[usize]> {
    let (lone, rest) = path.split_at(path.len() % 2);
    (!lone.is_empty())
        .then_some(lone)
        .into_iter()
        .chain(rest.chunks(2))
}
