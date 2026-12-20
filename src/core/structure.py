"""Strict structure parsing shared by preparation, caching and analysis."""


def parse_structure(smiles):
    from rdkit import Chem
    params = Chem.SmilesParserParams()
    params.parseName = False
    mol = Chem.MolFromSmiles(smiles.strip(), params)
    if mol is not None and any(atom.GetAtomMapNum() for atom in mol.GetAtoms()):
        for atom in mol.GetAtoms():
            atom.SetAtomMapNum(0)
        # Equivalent substituents may invalidate a mapped stereocenter.
        Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    return mol


def canonical_structure(smiles):
    from rdkit import Chem
    mol = parse_structure(smiles)
    if not mol or not mol.GetNumAtoms() or mol.GetStereoGroups():
        raise ValueError("Invalid or unsupported SMILES")
    return Chem.MolToSmiles(mol, isomericSmiles=True)
