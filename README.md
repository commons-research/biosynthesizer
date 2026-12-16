# biosynthesizer

[![Rust CI](https://github.com/commons-research/biosynthesizer/actions/workflows/rust.yml/badge.svg?branch=main)](https://github.com/commons-research/biosynthesizer/actions/workflows/rust.yml)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](https://github.com/commons-research/biosynthesizer/blob/main/LICENSE)

Attributes the carbon atoms of a natural product to the biosynthetic building blocks of Dewick's *Medicinal Natural Products* (3rd edition, 2009), reports the pathways that supply them, and names the class Dewick files the compound under.

The crate is not published on crates.io yet.

```rust
use biosynthesizer::{Attributor, Class, Pathway};

let attributor = Attributor::new();
let naringenin = attributor.attribute("O=C1CC(c2ccc(O)cc2)Oc2cc(O)cc(O)c12")?;

assert_eq!(naringenin.carbons(Pathway::Shikimate), 9);
assert_eq!(naringenin.carbons(Pathway::Acetate), 6);
assert_eq!(naringenin.class(), Some(Class::FlavonoidsAndStilbenes));
# Ok::<(), biosynthesizer::Error>(())
```

More than one pathway marks a hybrid origin. Each unit names the rule that located it and the chapter of Dewick behind that rule.

A class follows the chapters and sections of the book, as in `alkaloids > alkaloids derived from tryptophan > terpenoid indole alkaloids`, and cites its pages. A pathway says where carbon comes from, so an alkaloid keeps its shikimate, terpenoid or acetate carbons and gains its class from the amino acid that supplies its nitrogen.

The `cli` feature builds a command line that attributes one structure or every row of a table.

```sh
cargo run --release --features cli -- attribute 'CN1CCC[C@H]1c1cccnc1'
cargo run --release --features cli -- table --input structures.tsv --smiles-column smiles --output attributed.tsv
```

`apps/web` is a Dioxus page that attributes pasted or uploaded SMILES in the browser, one structure or a batch, with `dx serve --package biosynthesizer-web`. It draws each structure with its units shaded in the colour of their pathway. `crates/depict` makes the drawing from the layout of `chematic-depict`.

Its second tab explores LOTUS as a circular tree of life, a tree of Dewick classes and a taxonomy list. Selecting a node in one recounts the others. `crates/atlas` builds the files it reads from the [LOTUS frozen metadata](https://doi.org/10.5281/zenodo.5794106) (CC BY 4.0).

```sh
cargo run --release -p biosynthesizer-atlas --features build -- --input 260413_frozen_metadata.csv.gz \
  --output atlas --title "LOTUS frozen metadata of 2026-04-13" --doi 10.5281/zenodo.19360665 --licence "CC BY 4.0"
```

`tests/cases.tsv` holds structures with carbon counts from the literature. `tests/classes.tsv` holds compounds that Dewick names inside a section, with the structure PubChem gives for the name, and the section is the expected class. Its rows marked `miss` are known disagreements.

An aromatic ring that no template recognises is attributed to acetate, and reduced polyketides with methyl branches can lose carbons to the terpenoid rule. Terpene size classes follow the carbon count of the skeleton, so a degraded terpenoid is filed with the smaller class.

The LOTUS freeze of 2026-04-13 writes `\\` where SMILES has `\`, a fault it inherits from the PubChem RDF dump. Its 29 604 affected structures (13 %) do not parse and are listed under `unreadable structure` in the atlas. This is open and to be revisited.
