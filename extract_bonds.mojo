from std.collections import List

def extract_bonds(
    atoms: List[String], adj_matrix: List[List[Int]]
) -> Tuple[List[List[Int]], List[Tuple[Int, Int]]]:
    var n = len(atoms)
    var cov_adj = List[List[Int]]()
    for _ in range(n):
        cov_adj.append(List[Int]())

    var raw_hbonds = List[Tuple[Int, Int]]()

    for i in range(n):
        for j in range(i + 1, n):
            var val = adj_matrix[i][j]
            if val == -1 or val == 1:
                cov_adj[i].append(j)
                cov_adj[j].append(i)
            if val == 1:
                # 元のH -> 重原子の向きに整えるロジックをそのまま活用
                if atoms[i] == "H" and atoms[j] != "H":
                    raw_hbonds.append((i, j))
                elif atoms[j] == "H" and atoms[i] != "H":
                    raw_hbonds.append((j, i))
                else:
                    raw_hbonds.append((i, j))

    return (cov_adj^, raw_hbonds^)