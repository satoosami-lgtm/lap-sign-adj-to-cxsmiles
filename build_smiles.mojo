from lap_sign_adj_to_cxsmiles.write_dfs import write_dfs


def build_smiles(
    atoms: List[String],
    old_to_new: List[Int],
    parent: List[Int],
    digits_at: List[List[Int]],
) -> String:
    var n = len(atoms)

    var new_to_old = List[Int]()
    for _ in range(n):
        new_to_old.append(-1)
    for old in range(n):
        new_to_old[old_to_new[old]] = old

    # 子リスト (書き込み順)
    var children = List[List[Int]]()
    for _ in range(n):
        children.append(List[Int]())
    for ni in range(n):
        var old = new_to_old[ni]
        if parent[old] != -1:
            children[parent[old]].append(old)

    var smiles_parts = List[String]()
    for i in range(n):
        if parent[i] == -1:
            var mol_str = String("")
            write_dfs(atoms.copy(), children.copy(), digits_at.copy(), i, mol_str)
            smiles_parts.append(mol_str)

    var full_smiles = String("")
    for idx in range(len(smiles_parts)):
        if idx > 0:
            full_smiles += "."
        full_smiles += smiles_parts[idx]

    return full_smiles
