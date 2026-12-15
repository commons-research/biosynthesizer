//! Selection of non-overlapping substructure matches.

const NODE_BUDGET: usize = 20_000;

/// Returns the indices of a largest set of pairwise disjoint candidates.
///
/// The search is exact until it has explored `NODE_BUDGET` nodes, after which it returns the best set found.
pub(crate) fn largest_disjoint_subset(candidates: &[Vec<usize>], atom_count: usize) -> Vec<usize> {
    let Some(smallest) = candidates
        .iter()
        .map(Vec::len)
        .min()
        .filter(|&size| size > 0)
    else {
        return Vec::new();
    };
    let mut candidates_of_atom = vec![Vec::new(); atom_count];
    for (index, candidate) in candidates.iter().enumerate() {
        for &atom in candidate {
            candidates_of_atom[atom].push(index);
        }
    }
    let mut search = Search {
        candidates,
        candidates_of_atom,
        blocks: vec![0; candidates.len()],
        chosen: Vec::new(),
        best: Vec::new(),
        nodes: 0,
        smallest,
    };
    search.explore();
    search.best.sort_unstable();
    search.best
}

struct Search<'a> {
    candidates: &'a [Vec<usize>],
    candidates_of_atom: Vec<Vec<usize>>,
    /// Number of chosen or excluded reasons that make each candidate unavailable.
    blocks: Vec<u32>,
    chosen: Vec<usize>,
    best: Vec<usize>,
    nodes: usize,
    smallest: usize,
}

impl Search<'_> {
    fn explore(&mut self) {
        self.nodes += 1;
        if self.chosen.len() > self.best.len() {
            self.best.clone_from(&self.chosen);
        }
        if self.nodes >= NODE_BUDGET {
            return;
        }
        let mut coverable_atoms = 0;
        let mut pivot: Option<(usize, usize)> = None;
        for (atom, indices) in self.candidates_of_atom.iter().enumerate() {
            let available = indices
                .iter()
                .filter(|&&index| self.blocks[index] == 0)
                .count();
            if available == 0 {
                continue;
            }
            coverable_atoms += 1;
            if pivot.is_none_or(|(_, fewest)| available < fewest) {
                pivot = Some((atom, available));
            }
        }
        let Some((pivot_atom, _)) = pivot else {
            return;
        };
        if self.chosen.len() + coverable_atoms / self.smallest <= self.best.len() {
            return;
        }
        let mut options: Vec<usize> = self.candidates_of_atom[pivot_atom]
            .iter()
            .copied()
            .filter(|&index| self.blocks[index] == 0)
            .collect();
        options.sort_by_cached_key(|&option| self.conflicts(option));
        for &option in &options {
            self.block_overlapping(option, true);
            self.chosen.push(option);
            self.explore();
            self.chosen.pop();
            self.block_overlapping(option, false);
        }
        for &option in &options {
            self.blocks[option] += 1;
        }
        self.explore();
        for &option in &options {
            self.blocks[option] -= 1;
        }
    }

    /// Counts the available candidates that choosing `option` would make unavailable.
    fn conflicts(&self, option: usize) -> usize {
        self.candidates[option]
            .iter()
            .flat_map(|&atom| &self.candidates_of_atom[atom])
            .filter(|&&index| self.blocks[index] == 0)
            .count()
    }

    fn block_overlapping(&mut self, chosen: usize, block: bool) {
        for &atom in &self.candidates[chosen] {
            for &index in &self.candidates_of_atom[atom] {
                if block {
                    self.blocks[index] += 1;
                } else {
                    self.blocks[index] -= 1;
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::largest_disjoint_subset;

    #[test]
    fn a_chain_of_overlapping_pairs_keeps_every_other_pair() {
        let pairs: Vec<Vec<usize>> = (0..5).map(|start| vec![start, start + 1]).collect();
        assert_eq!(largest_disjoint_subset(&pairs, 6), vec![0, 2, 4]);
    }

    #[test]
    fn the_middle_candidate_is_dropped_when_it_blocks_two_others() {
        let candidates = vec![vec![1, 2, 3], vec![0, 1], vec![3, 4]];
        assert_eq!(largest_disjoint_subset(&candidates, 5), vec![1, 2]);
    }

    #[test]
    fn no_candidate_gives_an_empty_selection() {
        assert_eq!(largest_disjoint_subset(&[], 3), Vec::<usize>::new());
    }
}
