def format_hbonds_extension(
    raw_hbonds: List[Tuple[Int, Int]],
    old_to_new: List[Int],
    parent: List[Int],
    tree_bond_idx: List[Int],
    ring_u: List[Int],
    ring_v: List[Int],
    ring_bond_idx: List[Int],
) -> String:
    if len(raw_hbonds) == 0:
        return String("")

    var hb_str = String("")
    for k in range(len(raw_hbonds)):
        if k > 0:
            hb_str += ","
        var pair = raw_hbonds[k]
        var h = pair[0]
        var heavy = pair[1]
        var bond_idx = -1
        if parent[h] == heavy:
            bond_idx = tree_bond_idx[h]
        elif parent[heavy] == h:
            bond_idx = tree_bond_idx[heavy]
        else:
            for e in range(len(ring_u)):
                if (ring_u[e] == h and ring_v[e] == heavy) or (
                    ring_u[e] == heavy and ring_v[e] == h
                ):
                    bond_idx = ring_bond_idx[e]
                    break
        hb_str += String(old_to_new[h]) + "." + String(bond_idx)

    return " |H:" + hb_str + "|"
