//! The ordered rule table that assigns atoms to building blocks.

use crate::BuildingBlock::{
    self, AminoAcid, Anthranilate, C1, C2, C4N, C5, C5N, C6C1, C6C2, C6C2N, C6C3, Histidine,
    IndoleC2N, NicotinicAcid, Purine, Secologanin, Sugar,
};

/// One step of the attribution, applied to the atoms earlier steps left free.
pub(crate) struct Rule {
    pub(crate) name: &'static str,
    /// Chapter and section of Dewick (2009) that states the biosynthetic origin.
    pub(crate) reference: &'static str,
    pub(crate) kind: RuleKind,
}

pub(crate) enum RuleKind {
    /// Every match claims its mapped atoms when all of them are free. Atoms sharing a map number form one unit.
    Template {
        smarts: &'static str,
        blocks: &'static [(u32, BuildingBlock)],
        #[cfg_attr(not(test), expect(dead_code, reason = "read by the rule table test"))]
        example: &'static str,
    },
    /// A largest set of disjoint matches, kept where at least `minimum_linked_units` of them are bonded together.
    Packing {
        smarts: &'static str,
        block: BuildingBlock,
        minimum_linked_units: usize,
        #[cfg_attr(not(test), expect(dead_code, reason = "read by the rule table test"))]
        example: &'static str,
    },
    /// A fragment of free carbons joined by carbon to carbon bonds, claimed whole when it is bonded to anchor units.
    Fragment {
        anchors: &'static [BuildingBlock],
        block: BuildingBlock,
        minimum_carbons: usize,
        maximum_carbons: usize,
        minimum_bonds: usize,
        anchor_bonds: AnchorBonds,
    },
}

/// Which bonds from a fragment to an anchor unit count towards `minimum_bonds`.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum AnchorBonds {
    /// Bonds to a carbon of the anchor unit.
    Carbon,
    /// Ring bonds to a carbon of the anchor unit, which mark a fused ring.
    CarbonInRing,
    /// Bonds to any atom of the anchor unit.
    Any,
}

const fn template(
    name: &'static str,
    reference: &'static str,
    smarts: &'static str,
    blocks: &'static [(u32, BuildingBlock)],
    example: &'static str,
) -> Rule {
    Rule {
        name,
        reference,
        kind: RuleKind::Template {
            smarts,
            blocks,
            example,
        },
    }
}

const BUILDING_BLOCKS: &str = "Dewick 2009, ch. 2, the building blocks";
const ACETATE: &str = "Dewick 2009, ch. 3, the acetate pathway";
const SHIKIMATE: &str = "Dewick 2009, ch. 4, the shikimate pathway";
const TERPENOID: &str =
    "Dewick 2009, ch. 5, the mevalonate and methylerythritol phosphate pathways";
const ORNITHINE: &str = "Dewick 2009, ch. 6, alkaloids derived from ornithine";
const LYSINE: &str = "Dewick 2009, ch. 6, alkaloids derived from lysine";
const NICOTINIC_ACID: &str = "Dewick 2009, ch. 6, alkaloids derived from nicotinic acid";
const TYROSINE: &str = "Dewick 2009, ch. 6, alkaloids derived from tyrosine";
const TRYPTOPHAN: &str = "Dewick 2009, ch. 6, alkaloids derived from tryptophan";
const ANTHRANILIC_ACID: &str = "Dewick 2009, ch. 6, alkaloids derived from anthranilic acid";
const HISTIDINE: &str = "Dewick 2009, ch. 6, alkaloids derived from histidine";
const AMINATION: &str = "Dewick 2009, ch. 6, alkaloids formed by amination reactions";
const PURINE_ALKALOIDS: &str = "Dewick 2009, ch. 6, purine alkaloids";
const PEPTIDES: &str = "Dewick 2009, ch. 7, peptides, proteins and other amino acid derivatives";
const CARBOHYDRATES: &str = "Dewick 2009, ch. 8, carbohydrates";
const HYBRID_SYNTHETASES: &str =
    "Boettger and Hertweck 2013, ChemBioChem 14, 28, tetramic acids of fungal PKS-NRPS hybrids";

pub(crate) const RULES: &[Rule] = &[
    template(
        "heteroatom-methyl",
        BUILDING_BLOCKS,
        "[CH3:1][#7,#8,#16]",
        &[(1, C1)],
        "COc1ccccc1",
    ),
    template(
        "methylenedioxy",
        BUILDING_BLOCKS,
        "[CH2:1]([OX2]c)[OX2]c",
        &[(1, C1)],
        "c1ccc2OCOc2c1",
    ),
    template(
        "cyclitol",
        CARBOHYDRATES,
        "[CX4;R:1]1([#8,#7])[CX4;R:1]([#8,#7])[CX4;R:1]([#8,#7])[CX4;R:1]([#8,#7])[CX4;R:1]([#8,#7])[CX4;R:1]1[#8,#7]",
        &[(1, Sugar)],
        "OC1C(O)C(O)C(O)C(O)C1O",
    ),
    template(
        "aminocyclitol",
        CARBOHYDRATES,
        "[CX4;R1:1]1([#8,#7])[CX4;R1:1]([#8,#7])[CX4;R1:1]([#8,#7])[CX4;R1:1]([#8,#7])[CX4;R1:1]([#8,#7])[CH2;R1:1]1",
        &[(1, Sugar)],
        "NC1CC(N)C(O)C(O)C1O",
    ),
    template(
        "unsaturated-aminocyclitol",
        CARBOHYDRATES,
        "[#6;R1:1]1=[#6;R1:1]([CH2:1][#8])[CX4;R1:1]([#8])[CX4;R1:1]([#8])[CX4;R1:1]([#8])[CX4;R1:1]1[#7]",
        &[(1, Sugar)],
        "NC1C=C(CO)C(O)C(O)C1O",
    ),
    template(
        "iminosugar",
        CARBOHYDRATES,
        "[N;R1]1[CX4;R1:1][CX4;R1:1]([#8])[CX4;R1:1]([#8])[CX4;R1:1]([#8])[CX4;R1:1]1[CH2:1][#8]",
        &[(1, Sugar)],
        "OCC1NCC(O)C(O)C1O",
    ),
    template(
        "hexopyranose",
        CARBOHYDRATES,
        "[CX4;R;$(C([OX2;R])[#8,#7,#16,c]):1]1[CX4;R:1][CX4;R:1]([#8,#7])[CX4;R:1][CX4;R:1]([CH3,$([CH2][#8,#7,#16]),$([CX3](=O)[#8,#7]):1])[OX2;R]1",
        &[(1, Sugar)],
        "OCC1OC(O)C(O)C(O)C1O",
    ),
    template(
        "deoxyhexopyranose",
        CARBOHYDRATES,
        "[CX4;R;$(C([OX2;R])[#8,#7,#16,c]):1]1[CX4;R;$(C[#8,#7]),$(C[CX4;R][CX4;R][#8,#7]):1][CX4;R:1][CX4;R:1][CX4;R:1]([CH3,$([CH2][#8,#7,#16]),$([CX3](=O)[#8,#7]),$([CX4]([CH3])[#8,#7]):1])[OX2;R]1",
        &[(1, Sugar)],
        "CC(N)C1CCC(N)C(O)O1",
    ),
    template(
        "pentopyranose",
        CARBOHYDRATES,
        "[CX4;R;$(C([OX2;R])[#8,#7,#16,c]):1]1[CX4;R:1]([#8,#7])[CX4;R:1]([#8,#7])[CX4;R:1]([#8,#7])[CH2;R:1][OX2;R]1",
        &[(1, Sugar)],
        "OC1COC(O)C(O)C1O",
    ),
    template(
        "ketofuranose",
        CARBOHYDRATES,
        "[CX4;R;$(C([OX2;R])[#8,#7,#16]):1]1([CH2:1][#8])[CX4;R:1]([#8])[CX4;R:1]([#8])[CX4;R:1]([CH2:1][#8])[OX2;R]1",
        &[(1, Sugar)],
        "OCC1OC(O)(CO)C(O)C1O",
    ),
    template(
        "aldofuranose",
        CARBOHYDRATES,
        "[CX4;R;$(C([OX2;R])[#8,#7,#16,c]):1]1[CX4;R:1][CX4;R:1]([#8,#7])[CX4;R:1]([CH3,$([CH2][#8,#7,#16]),$([CX3](=O)[#8,#7]):1])[OX2;R]1",
        &[(1, Sugar)],
        "OCC1OC(O)C(O)C1O",
    ),
    template(
        "hexose-chain",
        CARBOHYDRATES,
        "[#6;!R;!$([#6](~[#6])(~[#6])~[#6]):1](~[#8])[CX4;!R:1]([#8,#7])[CX4;!R:1]([#8])[CX4;!R:1]([#8])[CX4;!R:1]([#8])[#6;!R;!$([#6](~[#6])(~[#6])~[#6]):1]~[#8]",
        &[(1, Sugar)],
        "OCC(O)C(O)C(O)C(O)CO",
    ),
    template(
        "pentose-chain",
        CARBOHYDRATES,
        "[#6;!R;!$([#6](~[#6])(~[#6])~[#6]):1](~[#8])[CX4;!R:1]([#8,#7])[CX4;!R:1]([#8])[CX4;!R:1]([#8])[#6;!R;!$([#6](~[#6])(~[#6])~[#6]):1]~[#8]",
        &[(1, Sugar)],
        "OCC(O)C(O)C(O)CO",
    ),
    template(
        "alditol-chain",
        CARBOHYDRATES,
        "[#6;!R;!$([#6](~[#6])(~[#6])~[#6]):1](~[#8])[CX4;!R;!$([#6](~[#6])(~[#6])~[#6]):1]([#8])[CX4;!R;!$([#6](~[#6])(~[#6])~[#6]):1]([#8])[#6;!R;!$([#6](~[#6])(~[#6])~[#6]):1]~[#8]",
        &[(1, Sugar)],
        "OCC(O)C(O)CO",
    ),
    template(
        "triose",
        CARBOHYDRATES,
        "[#6;!R;!$([#6](~[#6])~[#6]):1](~[#8])[#6;!R;!$([#6](~[#6])(~[#6])~[#6]):1](~[#8])[#6;!R;!$([#6](~[#6])~[#6]):1]~[#8]",
        &[(1, Sugar)],
        "OCC(O)CO",
    ),
    template(
        "purine",
        PURINE_ALKALOIDS,
        "[#6:1]1~[#7:1]~[#6:1]2~[#6:1](~[#7:1]~1)~[#7:1]~[#6:1]~[#7:1]~[#6:1]~2",
        &[(1, Purine)],
        "Cn1cnc2c1c(=O)n(C)c(=O)n2C",
    ),
    template(
        "tryptophan",
        TRYPTOPHAN,
        "[c:1]1[c:1][c:1][c:1][c:1]2[c:1]1~[#6:1](~[#6:1]~[#6:1](~[#7:1])~[#6:1]~[#8])~[#6:1]~[#7:1]~2",
        &[(1, IndoleC2N)],
        "NC(Cc1c[nH]c2ccccc12)C(=O)O",
    ),
    template(
        "indole-c2n",
        TRYPTOPHAN,
        "[c:1]1[c:1][c:1][c:1][c:1]2[c:1]1~[#6:1](~[#6:1]~[#6:1]~[#7:1])~[#6:1]~[#7:1]~2",
        &[(1, IndoleC2N)],
        "NCCc1c[nH]c2ccc(O)cc12",
    ),
    template(
        "indole-nucleus",
        TRYPTOPHAN,
        "[c:1]1[c:1][c:1][c:1][c:1]2[c:1]1~[#6:1]~[#6:1]~[#7:1]~2",
        &[(1, IndoleC2N)],
        "c1ccc2[nH]ccc2c1",
    ),
    template(
        "cinchona-quinoline",
        TRYPTOPHAN,
        "[c:1]1[c:1][c:1][c:1]2[n:1][c:1][c:1][c:1]([#6;!a:1][#6;!a][#7:1])[c:1]2[c:1]1",
        &[(1, IndoleC2N)],
        "COc1ccc2nccc(C(O)C3CC4CCN3CC4C=C)c2c1",
    ),
    template(
        "camptothecin-quinoline",
        TRYPTOPHAN,
        "[c:1]1[c:1][c:1][c:1]2[n:1][c:1]3[#6][#7:1][#6:1][c:1]3[c:1][c:1]2[c:1]1",
        &[(1, IndoleC2N)],
        "CCC1(O)C(=O)OCc2c1cc1-c3nc4ccccc4cc3Cn1c2=O",
    ),
    template(
        "histidine",
        HISTIDINE,
        "[#7;R1:1]1~[#6;R1:1]~[#7;R1:1]~[#6;R1:1]~[#6;R1:1]~1[#6;!a:1][#6;!a:1]",
        &[(1, Histidine)],
        "NCCc1c[nH]cn1",
    ),
    template(
        "phenylalanine",
        SHIKIMATE,
        "[c:1]1[c:1][c:1][c:1][c:1][c:1]1[CX4:1][CX4:1]([#7:1])[CX3:1]=[OX1]",
        &[(1, C6C3)],
        "NC(Cc1ccccc1)C(=O)O",
    ),
    template(
        "thiazole-residue",
        PEPTIDES,
        "[#16;R1:1]1~[#6]~[#7;R1:1]~[#6;R1:1]([#6:1])~[#6;R1:1]~1",
        &[(1, AminoAcid)],
        "Cc1nc(cs1)C(O)=O",
    ),
    template(
        "oxazole-residue",
        PEPTIDES,
        "[#8;R1:1]1~[#6]~[#7;R1:1]~[#6;R1:1]([#6;$([#6]=[#8]):1])~[#6;R1:1]~1",
        &[(1, AminoAcid)],
        "Cc1nc(co1)C(O)=O",
    ),
    template(
        "tetramic-acid",
        HYBRID_SYNTHETASES,
        "[#7;R1:1]1[#6;R1:2](=[OX1])[#6;R1:2]~[#6;R1:1](~[#8])[#6;R1:1]1",
        &[(1, AminoAcid), (2, C2)],
        "CCC(C)C1NC(=O)C(C(C)=O)=C1O",
    ),
    template(
        "amino-acid",
        PEPTIDES,
        "[#7:1][CX4:1][CX3:1]=[OX1]",
        &[(1, AminoAcid)],
        "CC(N)C(=O)O",
    ),
    Rule {
        name: "amino-acid-side-chain",
        reference: PEPTIDES,
        kind: RuleKind::Fragment {
            anchors: &[AminoAcid],
            block: AminoAcid,
            minimum_carbons: 1,
            maximum_carbons: 4,
            minimum_bonds: 1,
            anchor_bonds: AnchorBonds::Carbon,
        },
    },
    template(
        "tropane",
        ORNITHINE,
        "[N:1]1~[C:1]2~[C:1]~[C:1]~[C:1]~1~[C:2]~[C:2]~[C:2]~2",
        &[(1, C4N), (2, C2)],
        "CN1C2CCC1CC(O)C2",
    ),
    template(
        "pyrrolizidine",
        ORNITHINE,
        "[C:1]1~[C:1]~[C:1]~[N:1]2~[C:2]~[C:2]~[C:2]~[C:1]~1~2",
        &[(1, C4N), (2, C4N)],
        "C1CC2CCCN2C1",
    ),
    template(
        "quinolizidine",
        LYSINE,
        "[C:1]1~[C:1]~[C:1]~[C:1]~[N:1]2~[C:2]~[C:2]~[C:2]~[C:2]~[C:1]~1~2",
        &[(1, C5N), (2, C5N)],
        "C1CCN2CCCCC2C1",
    ),
    template(
        "propylpiperidine",
        AMINATION,
        "[CH3:1][CH2,CH:1][CH2,CH:2][C;R1:2]1~[C;R1:3]~[C;R1:3]~[C;R1:4]~[C;R1:4]~[N;R1]~1",
        &[(1, C2), (2, C2), (3, C2), (4, C2)],
        "CCCC1CCCCN1",
    ),
    template(
        "polyketide-piperidine",
        AMINATION,
        "[CH3:1][C;R1:1]1~[C;R1:2]~[C;R1:2]~[C;R1:3]~[C;R1:3]([#6;!R;!$([#6]=[#8]);!$([#6]c)])~[N;R1]~1",
        &[(1, C2), (2, C2), (3, C2)],
        "CC=CC1CCCC(C)N1",
    ),
    template(
        "c6c2n",
        TYROSINE,
        "[c:1]1[c:1][c:1][c:1][c:1][c:1]1[#6:1][#6;!$([#6]=[#8]):1][#7;a,!$([#7]c):1]",
        &[(1, C6C2N)],
        "NCCc1ccc(O)c(O)c1",
    ),
    template(
        "ipecac-monoterpenoid-unit",
        TYROSINE,
        "[#6;!a:1]1(c)[#6;!a:1][#6;!a:1]([#6;!a:1][#6:1](c)~[#7])[#6;!a:1]([#6;!a:1]~[#6;!a:1])[#6;!a:1][#7]1",
        &[(1, Secologanin)],
        "CCC1CN2CCc3ccccc3C2CC1CC1NCCc2ccccc12",
    ),
    template(
        "anthranilate",
        ANTHRANILIC_ACID,
        "[c:1]1[c:1][c:1][c:1][c:1]([#7:1])[c:1]1[#6:1]",
        &[(1, Anthranilate)],
        "Nc1ccccc1C(=O)O",
    ),
    template(
        "nicotinic-acid",
        NICOTINIC_ACID,
        "[#7;R1:1]1~[#6;R1:1]~[#6;R1:1]([#6;$([#6](=O)[#8,#7]):1])~[#6;R1:1]~[#6;R1:1]~[#6;R1:1]~1",
        &[(1, NicotinicAcid)],
        "OC(=O)c1cccnc1",
    ),
    template(
        "pyridin-3-yl",
        NICOTINIC_ACID,
        "[n;R1:1]1[c;R1:1][c;R1:1]([#6])[c;R1:1][c;R1:1][c;R1:1]1",
        &[(1, NicotinicAcid)],
        "CN1CCCC1c1cccnc1",
    ),
    template(
        "piperidine",
        LYSINE,
        "[N;R1:1]1~[C;R1:1]~[C;R1;!$(C(~[#6])(~[#6])~[#6]):1]~[C;R1;!$(C(~[#6])(~[#6])~[#6]):1]~[C;R1;!$(C(~[#6])(~[#6])~[#6]):1]~[C;R1:1]~1",
        &[(1, C5N)],
        "C1CCNCC1",
    ),
    template(
        "pyrrolidine",
        ORNITHINE,
        "[N;R1:1]1~[C;R1:1]~[C;R1;!$(C(~[#6])(~[#6])~[#6]):1]~[C;R1;!$(C(~[#6])(~[#6])~[#6]):1]~[C;R1:1]~1",
        &[(1, C4N)],
        "C1CCNC1",
    ),
    Rule {
        name: "polycyclic-lysine-unit",
        reference: LYSINE,
        kind: RuleKind::Fragment {
            anchors: &[C5N],
            block: C5N,
            minimum_carbons: 4,
            maximum_carbons: 6,
            minimum_bonds: 2,
            anchor_bonds: AnchorBonds::Any,
        },
    },
    template(
        "n-acyl",
        ACETATE,
        "[#7][CX3:1](=[OX1])[CH3,CH2X4;!$(Cc):1]",
        &[(1, C2)],
        "CC(N)=O",
    ),
    Rule {
        name: "secologanin-unit",
        reference: TRYPTOPHAN,
        kind: RuleKind::Fragment {
            anchors: &[IndoleC2N],
            block: Secologanin,
            minimum_carbons: 8,
            maximum_carbons: 10,
            minimum_bonds: 2,
            anchor_bonds: AnchorBonds::Any,
        },
    },
    Rule {
        name: "ergoline-isoprene",
        reference: TRYPTOPHAN,
        kind: RuleKind::Fragment {
            anchors: &[IndoleC2N],
            block: C5,
            minimum_carbons: 5,
            maximum_carbons: 5,
            minimum_bonds: 2,
            anchor_bonds: AnchorBonds::Any,
        },
    },
    Rule {
        name: "second-aromatic-unit",
        reference: TYROSINE,
        kind: RuleKind::Fragment {
            anchors: &[C6C2N],
            block: C6C2,
            minimum_carbons: 6,
            maximum_carbons: 8,
            minimum_bonds: 2,
            anchor_bonds: AnchorBonds::Any,
        },
    },
    template(
        "styrylpyrone",
        SHIKIMATE,
        "[c:1]1[c:1][c:1][c:1][c:1][c:1]1[#6;!R:1]~[#6;!R:1][#6;R:1]1~[#6:2]~[#6:2](~[#8])~[#6:3]~[#6:3](=[OX1])[#8]1",
        &[(1, C6C3), (2, C2), (3, C2)],
        "COC1=CC(=O)OC(C=Cc2ccccc2)C1",
    ),
    template(
        "flavonoid",
        SHIKIMATE,
        "[c:1]1[c:1][c:1][c:1][c:1][c:1]1~[#6:1]~[#6;!$([#6](~[#6])(~[#6])~[#6]):1]~[#6:1]~[c:2]1[c:3]([#8])[c:3][c:4][c:4][c:2]1",
        &[(1, C6C3), (2, C2), (3, C2), (4, C2)],
        "O=C1CC(c2ccc(O)cc2)Oc2cc(O)cc(O)c12",
    ),
    template(
        "stilbene",
        SHIKIMATE,
        "[c:1]1[c:1][c:1][c:1][c:1][c:1]1~[#6;!a:1]~[#6;!a:1]~[c:1]1[c:2][c:2]([#8])[c:3][c:3]([#8])[c:4]1",
        &[(1, C6C3), (2, C2), (3, C2), (4, C2)],
        "Oc1ccc(C=Cc2cc(O)cc(O)c2)cc1",
    ),
    template(
        "coumarin",
        SHIKIMATE,
        "[c:1]1[c:1][c:1][c:1]2[c:1]([c:1]1)~[#6;R1:1]~[#6;R1:1]~[#6:1](~[OX1,OX2H1])~[#8]~2",
        &[(1, C6C3)],
        "O=c1ccc2ccc(O)cc2o1",
    ),
    template(
        "arylbenzofuran",
        SHIKIMATE,
        "[c:1]1[c:1][c:1][c:1]2[c:1]([c:1]1)~[#6:1]~[#6:1](~[#8]~2)-[c:1]1[c:2][c:2]([#8])[c:3][c:3]([#8])[c:4]1",
        &[(1, C6C3), (2, C2), (3, C2), (4, C2)],
        "Oc1cc(O)cc(c1)-c1cc2ccc(O)cc2o1",
    ),
    template(
        "xanthone",
        SHIKIMATE,
        "[#6:1]1(~[OX1])~[c:1]2[c:1][c:1][c:1][c:1][c:1]2~[#8]~[c:2]2[c:3][c:3]([#8])[c:4][c:4]([#8])[c:2]12",
        &[(1, C6C1), (2, C2), (3, C2), (4, C2)],
        "O=c1c2cc(O)ccc2oc2cc(O)cc(O)c12",
    ),
    template(
        "quinate",
        SHIKIMATE,
        "[#6;$([#6](=O)[#8]):1][C;R1:1]1~[C;R1:1]~[C;R1:1]([#8])~[C;R1:1]([#8])~[C;R1:1]([#8])~[C;R1:1]~1",
        &[(1, C6C1)],
        "OC(=O)C1(O)CC(O)C(O)C(O)C1",
    ),
    template(
        "iridoid",
        TERPENOID,
        "[C;$(C([#8])[#8]):1]1~[#8]~[C:1]~[C:1]~[C:2]2~[C:2]~[C:2]~[C:2](~[#6:2])~[C:1]~1~2",
        &[(1, C5), (2, C5)],
        "OCC1=CC(O)C2C=COC(O)C12",
    ),
    template(
        "secoiridoid",
        TERPENOID,
        "[C;$(C([#8])[#8]):1]1~[#8]~[C:1]~[C:1](~[#6:1])~[C:1](~[C:1]~[#6:1])~[C:1]~1~[#6:1]~[#6:1]",
        &[(1, Secologanin)],
        "C=CC1C(O)OC=C(C(=O)OC)C1CC=O",
    ),
    template(
        "aryl-migrated-c6c3",
        SHIKIMATE,
        "[c:1]1[c:1][c:1][c:1][c:1][c:1]1[#6:1](~[#6;$([#6]~[#8]):1])~[#6;$([#6]~[#8]):1]",
        &[(1, C6C3)],
        "OCC(C(=O)O)c1ccccc1",
    ),
    template(
        "propionate-diad",
        ACETATE,
        "[#6;!$([#6](~[#6])(~[#6])~[#6]):1](~[#8])~[C;!$(C(~[#6])(~[#6])(~[#6])~[#6]):1](-[CH3:1])~[#6;!$([#6](~[#6])(~[#6])~[#6]):2](~[#8])~[C;!$(C(~[#6])(~[#6])(~[#6])~[#6]):2]-[CH3:2]",
        &[(1, C2), (2, C2)],
        "CC(C)C(O)C(C)C(=O)O",
    ),
    template(
        "triketide",
        ACETATE,
        "[#6;!$([#6](~[#6])(~[#6])~[#6]):1](~[#8])~[#6;!$([#6]~[#8]):1]~[#6;!$([#6](~[#6])(~[#6])~[#6]):2](~[#8])~[#6;!$([#6]~[#8]):2]~[#6;!$([#6](~[#6])(~[#6])~[#6]):3](~[#8])~[#6;!$([#6]~[#8]):3]",
        &[(1, C2), (2, C2), (3, C2)],
        "Oc1cc(O)cc(O)c1",
    ),
    Rule {
        name: "polypropionate-chain",
        reference: ACETATE,
        kind: RuleKind::Packing {
            smarts: "[#6;!a;!r3;!r4;!r5;!r6;!r7:1]~[#6;!a;!r3;!r4;!r5;!r6;!r7:1]-[CH3:1]",
            block: C2,
            minimum_linked_units: 3,
            example: "CCC(C)CC(C)CC(C)C(=O)O",
        },
    },
    Rule {
        name: "isoprene-chain",
        reference: TERPENOID,
        kind: RuleKind::Packing {
            smarts: "[C,$([c;r5;!$(c1ccccc1)]):1]~[C,$([c;r5;!$(c1ccccc1)]):1](~[C,$([c;r5;!$(c1ccccc1)]):1])~[C,$([c;r5;!$(c1ccccc1)]):1]~[C,$([c;r5;!$(c1ccccc1)]):1]",
            block: C5,
            minimum_linked_units: 2,
            example: "CC(C)=CCCC(C)=CCO",
        },
    },
    Rule {
        name: "terpenoid-remnant",
        reference: TERPENOID,
        kind: RuleKind::Fragment {
            anchors: &[C5],
            block: C5,
            minimum_carbons: 1,
            maximum_carbons: 4,
            minimum_bonds: 1,
            anchor_bonds: AnchorBonds::Carbon,
        },
    },
    Rule {
        name: "terpenoid-fused-ring",
        reference: TERPENOID,
        kind: RuleKind::Fragment {
            anchors: &[C5],
            block: C5,
            minimum_carbons: 5,
            maximum_carbons: 10,
            minimum_bonds: 2,
            anchor_bonds: AnchorBonds::CarbonInRing,
        },
    },
    template(
        "p-cymene",
        TERPENOID,
        "[C;!$(C(~[#6])~[#6]):1][c:1]1[c:1][c:1][c:2]([C:2](~[#6:2])~[#6:2])[c:2][c:1]1",
        &[(1, C5), (2, C5)],
        "Cc1ccc(C(C)C)c(O)c1",
    ),
    template(
        "dimethylallyl",
        TERPENOID,
        "[CH3:1][C:1](~[CH3,CH2;!R:1])~[C:1]~[C;!$(C=[OX1]);$(C~[c,#8,#7]):1]",
        &[(1, C5)],
        "CC(C)=CCOc1ccccc1",
    ),
    template(
        "benzofuran-of-prenyl-origin",
        SHIKIMATE,
        "[#6;H1;R1:1]1~[#6;H1;R1:1]~[#8]~c~c~1",
        &[(1, C5)],
        "c1ccc2occc2c1",
    ),
    template(
        "meta-oxygenated-ring",
        ACETATE,
        "[c:1]1([#8])[c;!$(c[#8]):1][c:2]([#8])[c;!$(c[#8]):2][c:3][c;!$(c[#8]):3]1",
        &[(1, C2), (2, C2), (3, C2)],
        "Cc1cc(O)cc(O)c1",
    ),
    template(
        "c6c3",
        SHIKIMATE,
        "[c:1]1[c:1][c:1][c:1][c:1][c:1]1[#6;!a:1]~[#6;!a:1]~[#6;!a;$([#6]~[#8,#7]),$([CH3]),$([CH2]=[#6]):1]",
        &[(1, C6C3)],
        "OC(=O)C=Cc1ccccc1",
    ),
    template(
        "styryl-chain",
        SHIKIMATE,
        "[c:1]1[c:1][c:1][c:1][c:1][c:1]1[#6;!R:1]=[#6;!R:1]-[#6;!R:1]",
        &[(1, C6C3)],
        "C=CC=Cc1ccccc1",
    ),
    template(
        "c6c2",
        SHIKIMATE,
        "[c:1]1[c:1][c:1][c:1][c:1][c:1]1[#6;!a;!$([#6](~[#6])(~[#6])~[#6]):1]~[#6;!a;$([#6]~[#8,#7]),$([CH3]),$([CH2]=[#6]):1]",
        &[(1, C6C2)],
        "OCCc1ccc(O)cc1",
    ),
    template(
        "c6c1",
        SHIKIMATE,
        "[c;!$(c(:c)(:c)-C);!$(c(:c)(:c):c):1]1[c;!$(c(:c)(:c)-C);!$(c(:c)(:c):c):1][c;!$(c(:c)(:c)-C);!$(c(:c)(:c):c):1][c;!$(c(:c)(:c)-C);!$(c(:c)(:c):c):1][c;!$(c(:c)(:c)-C);!$(c(:c)(:c):c):1][c:1]1[#6;!a;$([#6]~[#8,#7]):1]",
        &[(1, C6C1)],
        "OC(=O)c1cc(O)c(O)c(O)c1",
    ),
    Rule {
        name: "diarylheptanoid-carbon",
        reference: SHIKIMATE,
        kind: RuleKind::Fragment {
            anchors: &[C6C3],
            block: C2,
            minimum_carbons: 1,
            maximum_carbons: 1,
            minimum_bonds: 2,
            anchor_bonds: AnchorBonds::Carbon,
        },
    },
    Rule {
        name: "acetate-chain",
        reference: ACETATE,
        kind: RuleKind::Packing {
            smarts: "[#6:1]~[#6:1]",
            block: C2,
            minimum_linked_units: 1,
            example: "CCCC(=O)O",
        },
    },
    Rule {
        name: "acetate-remnant",
        reference: ACETATE,
        kind: RuleKind::Fragment {
            anchors: &[C2],
            block: C2,
            minimum_carbons: 1,
            maximum_carbons: 2,
            minimum_bonds: 1,
            anchor_bonds: AnchorBonds::Carbon,
        },
    },
    Rule {
        name: "late-terpenoid-remnant",
        reference: TERPENOID,
        kind: RuleKind::Fragment {
            anchors: &[C5, Secologanin],
            block: C5,
            minimum_carbons: 1,
            maximum_carbons: 2,
            minimum_bonds: 1,
            anchor_bonds: AnchorBonds::Carbon,
        },
    },
    Rule {
        name: "amino-acid-remnant",
        reference: PEPTIDES,
        kind: RuleKind::Fragment {
            anchors: &[AminoAcid, C4N, C5N, NicotinicAcid, Histidine],
            block: AminoAcid,
            minimum_carbons: 1,
            maximum_carbons: 2,
            minimum_bonds: 1,
            anchor_bonds: AnchorBonds::Carbon,
        },
    },
];

#[cfg(test)]
mod tests {
    use core::str::FromStr;

    use smarts_rs::{CompiledQuery, PreparedTarget, QueryMol};
    use smiles_rs::Smiles;

    use super::{RULES, RuleKind};

    #[test]
    fn every_pattern_matches_its_example() {
        for rule in RULES {
            let (smarts, example) = match rule.kind {
                RuleKind::Template {
                    smarts, example, ..
                }
                | RuleKind::Packing {
                    smarts, example, ..
                } => (smarts, example),
                RuleKind::Fragment { .. } => continue,
            };
            let query =
                CompiledQuery::new(QueryMol::from_str(smarts).expect(rule.name)).expect(rule.name);
            let target = PreparedTarget::new(Smiles::from_str(example).expect(rule.name));
            assert!(
                query.matches(&target),
                "rule `{}` misses `{example}`",
                rule.name
            );
        }
    }

    #[test]
    fn rule_names_are_unique() {
        let mut names: Vec<&str> = RULES.iter().map(|rule| rule.name).collect();
        names.sort_unstable();
        let count = names.len();
        names.dedup();
        assert_eq!(names.len(), count);
    }
}
