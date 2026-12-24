# biosynthesizer

[![Rust CI](https://github.com/commons-research/biosynthesizer/actions/workflows/rust.yml/badge.svg?branch=main)](https://github.com/commons-research/biosynthesizer/actions/workflows/rust.yml)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](https://github.com/commons-research/biosynthesizer/blob/main/LICENSE)
[![Web page](https://img.shields.io/badge/web-page-0b6e4f.svg)](https://commons-research.github.io/biosynthesizer/)

Attributes the carbon atoms of a natural product to biosynthetic building blocks, reports the pathways that supply them, and names the class of the compound. The building blocks, most rules and most classes follow Dewick's *Medicinal Natural Products* (3rd edition, 2009, [doi:10.1002/9780470742761](https://doi.org/10.1002/9780470742761)), and the others follow the papers they cite.

The page at <https://commons-research.github.io/biosynthesizer/> attributes structures in the browser and explores LOTUS by class, by building blocks and by taxon.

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

More than one pathway marks a hybrid origin. Each unit names the rule that located it and the reference behind that rule, a chapter of Dewick or a paper, and `Citation::url` gives the DOI address of each. `Source::ALL` lists every cited work.

```rust
use biosynthesizer::Attributor;

let attributor = Attributor::new();
let equisetin = attributor.attribute("CC=CC1C=CC2CC(C)CCC2C1(C)C(=O)C1=C(O)C(CO)N(C)C1=O")?;
let chain = equisetin
    .units()
    .iter()
    .find(|unit| unit.rule() == "hybrid-polyketide-chain")
    .expect("equisetin holds a hybrid polyketide chain");

assert_eq!(
    chain.reference().to_string(),
    "Fisch 2013, RSC Adv. 3, 18228, polyketide chains of iterative hybrid PKS-NRPS"
);
assert_eq!(chain.reference().citations()[0].url(), "https://doi.org/10.1039/c3ra42661k");
# Ok::<(), biosynthesizer::Error>(())
```

A structure is read as its canonical tautomer from [tautome-rs](https://github.com/commons-research/tautome-rs), with hydrogens moving between N, O and S only, so a peptide written with imidic acids gets the answer of its amide form while sugars, enols and stereocentres stay as written. Atom ids of the units index `Attribution::molecule`, the structure that was read.

A class follows the chapters and sections of the book, as in `alkaloids > alkaloids derived from tryptophan > terpenoid indole alkaloids`, and cites its pages. A family the book has no section for, such as the polyketide-amino acid hybrids or the plant xanthones, is a class of its own under the chapter of its skeleton and cites the reviews that define it. A pathway says where carbon comes from, so an alkaloid keeps its shikimate, terpenoid or acetate carbons and gains its class from the amino acid that supplies its nitrogen.

`Attribution::core` is the core skeleton, the largest set of carbons held together by carbon to carbon bonds and amide bonds once sugar units and one-carbon units on a heteroatom are set aside, with the number of units of each block in it. `Attribution::partners` lists the other skeletons of the molecule, which hang on the core through esters, ethers or sugars, so the acetyl group of an acetylated sterol is a partner and the residues of a peptide form one core. `Attribution::formula` gives the number of units of each block in the whole structure, acetate and isoprene units counted from their carbons, and `formula_text` writes a formula for a reader, as in `6 × C5 + C2` for cholesteryl acetate.

The `cli` feature builds a command line that attributes one structure or every row of a table. It prints the reference and its addresses beside the class and each unit, and adds the addresses behind each row to a table.

```sh
cargo run --release --features cli -- attribute 'CN1CCC[C@H]1c1cccnc1'
cargo run --release --features cli -- table --input structures.tsv --smiles-column smiles --output attributed.tsv
```

`apps/web` is a Dioxus page that attributes pasted or uploaded SMILES in the browser, one structure or a batch, with `dx serve --package biosynthesizer-web`. It draws each structure with its units shaded in the colour of their pathway, and describes it wherever it shows by its class, its building blocks as a formula and its pathways, in that order. A structure of the results or of the atlas opens as a page of its own, whose address, such as `#smiles=CN1CCC%5BC%40H%5D1c1cccnc1&name=nicotine`, can be quoted in an issue. The page of a structure of the atlas lists the organisms it was reported in, with their lineages, and each organism opens in the atlas tab at an address such as `#taxon=Q156037`. `crates/depict` makes the drawing from the layout of `chematic-depict`.

Its second tab explores LOTUS through four lenses over one selection, the classes, the tree of building blocks, the tree of life and a chemical-space view. One lens leads in a large panel and the others summarise the selection by their largest groups. The class lens lists every class in the order of the book, each with the number of its structures and the pathways their carbons come from. The tree of building blocks files a structure by the pathways that supply its core skeleton, then by the building blocks of that skeleton, by their numbers as a formula and by the partners that hang on it. A node of that tree carries the most specific class that more than half of its structures belong to. A class, a node of building blocks and a taxon narrow the selection together, so a class shows the formulas it is made of and the families that make it. The chemical-space view draws every structure as a point joined to the structures most like it, coloured by pathway or by building blocks, and a region marked on it is a selection like a taxon or a class. A search box finds a taxon, a class or a formula and lets its lens lead. `crates/atlas` builds the files it reads from the [LOTUS](https://doi.org/10.7554/eLife.70780) structure-organism pairs in Wikidata (CC0). `pull.sh` asks the Wikidata endpoint of [QLever](https://qlever.dev/wikidata) the queries in `crates/atlas/queries` and fetches the Open Tree of Life lineage table of the [LOTUS exporter](https://github.com/Adafede/marimo), `assemble` joins them into one table, and `build` makes the atlas.

```sh
crates/atlas/pull.sh answers
cargo run --release -p biosynthesizer-atlas --features build -- assemble --answers answers --output lotus_wikidata.csv.gz
cargo run --release -p biosynthesizer-atlas --features build -- build --input lotus_wikidata.csv.gz --output atlas \
  --title "LOTUS pairs in Wikidata" --link https://www.wikidata.org/wiki/Wikidata:WikiProject_Chemistry/Natural_products --licence CC0
```

`space` places the structures of such a table by structural similarity. It follows [TMAP](https://doi.org/10.1186/s13321-020-0416-x), with a MAP4 sketch per structure, its twenty nearest neighbours, the minimum spanning forest of that neighbour graph and a layout of the forest, and writes one position per structure and the branches of the forest.

```sh
cargo run --release -p biosynthesizer-atlas --features build -- space --input lotus_wikidata.csv.gz --output space
cargo run --release -p biosynthesizer-atlas --features build -- build --input lotus_wikidata.csv.gz --output atlas --space space \
  --title "LOTUS pairs in Wikidata" --link https://www.wikidata.org/wiki/Wikidata:WikiProject_Chemistry/Natural_products --licence CC0
```

Pass `--space space` to `build` to include the positions and branches in the atlas.

The public page is built from one such table, pinned by its SHA-256 in `.github/workflows/pages.yml` and kept as a release asset of this repository. A table with the columns of a LOTUS frozen metadata file from Zenodo is read as well.

The third tab of the page shows the building blocks and the rules in the order they run, each rule with what it recognises, the atoms it takes on an example and a link to its source. It also shows the class table, each row with what a structure must meet and each class with the compounds Dewick names in it, and it lists every cited work. `biosynthesizer::rules()` and `biosynthesizer::class_rules()` give the same tables to a program. To propose a change, use "Propose a change" on a rule or open a [rule proposal](https://github.com/commons-research/biosynthesizer/issues/new?template=rule-proposal.yml) with a structure, the carbons it should report per pathway and a source. Dewick (2009) is the default reference, and a proposal may depart from it when primary literature supports it.

`tests/cases.tsv` holds structures with carbon counts from the literature. `tests/classes.tsv` holds compounds that Dewick names inside a section, with the structure PubChem gives for the name, and the section is the expected class. Its rows marked `miss` are known disagreements.

An aromatic ring that no template recognises is attributed to acetate, and reduced polyketides with methyl branches can lose carbons to the terpenoid rule. Terpene size classes follow the carbon count of the skeleton, so a degraded terpenoid is filed with the smaller class.

An organism is placed in the taxonomy when the lineage table has a row with its name and the Open Tree of Life identifier Wikidata gives it, or a row with its name when Wikidata gives none. The others are listed under `Unplaced organisms`.
