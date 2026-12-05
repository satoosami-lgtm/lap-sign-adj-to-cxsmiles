def compute_bond_indices(
    old_to_new: List[Int],
    parent: List[Int],
    digits_at: List[List[Int]],
    ring_u: List[Int],
    ring_v: List[Int],
) -> Tuple[List[Int], List[Int]]:
    var n = len(old_to_new)

    var new_to_old = List[Int]()
    for _ in range(n):
        new_to_old.append(-1)
    for old in range(n):
        new_to_old[old_to_new[old]] = old

    var tree_bond_idx = List[Int]()
    for _ in range(n):
        tree_bond_idx.append(-1)
    var ring_bond_idx = List[Int]()
    for _ in range(len(ring_u)):
        ring_bond_idx.append(-1)

    var counter = 0
    for ni in range(n):
        var old = new_to_old[ni]
        if parent[old] != -1:
            tree_bond_idx[old] = counter
            counter += 1
        for rn in digits_at[old]:
            var k = rn - 1
            var other = ring_v[k] if ring_u[k] == old else ring_u[k]
            if old_to_new[other] < ni:
                ring_bond_idx[k] = counter
                counter += 1

    return (tree_bond_idx^, ring_bond_idx^)
