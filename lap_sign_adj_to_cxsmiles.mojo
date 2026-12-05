from std.collections import List
from lap_sign_adj_to_cxsmiles.extract_bonds import extract_bonds
from lap_sign_adj_to_cxsmiles.plan_traversal import plan_traversal
from lap_sign_adj_to_cxsmiles.build_smiles import build_smiles
from lap_sign_adj_to_cxsmiles.compute_bond_indices import compute_bond_indices
from lap_sign_adj_to_cxsmiles.format_hbonds_extension import format_hbonds_extension

def adj_matrix_to_cxsmiles(
    atoms: List[String], adj_matrix: List[List[Int]]
) -> String:
    var res = adj_matrix_to_cxsmiles_with_index(atoms, adj_matrix)
    return res[0].copy()


# CXSMILES とインデックス対応表を返す版
# old_to_new[old] = 文字列中の位置 (new), new_to_old[new] = 元のインデックス (old)
def adj_matrix_to_cxsmiles_with_index(
    atoms: List[String], adj_matrix: List[List[Int]]
) -> Tuple[String, List[Int], List[Int]]:
    var bonds = extract_bonds(atoms, adj_matrix)
    var cov_adj = bonds[0].copy()
    var raw_hbonds = bonds[1].copy()

    var plan = plan_traversal(cov_adj)
    var old_to_new = plan[0].copy()
    var parent = plan[1].copy()
    var digits_at = plan[2].copy()
    var ring_u = plan[3].copy()
    var ring_v = plan[4].copy()

    var smiles_part = build_smiles(atoms, old_to_new, parent, digits_at)

    var bidx = compute_bond_indices(old_to_new, parent, digits_at, ring_u, ring_v)
    var tree_bond_idx = bidx[0].copy()
    var ring_bond_idx = bidx[1].copy()

    var ext_part = format_hbonds_extension(
        raw_hbonds,
        old_to_new,
        parent,
        tree_bond_idx,
        ring_u,
        ring_v,
        ring_bond_idx,
    )

    var new_to_old = List[Int]()
    for _ in range(len(atoms)):
        new_to_old.append(-1)
    for old in range(len(atoms)):
        new_to_old[old_to_new[old]] = old

    return (smiles_part + ext_part, old_to_new^, new_to_old^)



