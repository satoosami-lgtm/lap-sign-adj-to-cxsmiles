from lap_sign_adj_to_cxsmiles.plan_dfs import plan_dfs

def plan_traversal(
    cov_adj: List[List[Int]],
) -> Tuple[List[Int], List[Int], List[List[Int]], List[Int], List[Int]]:
    var n = len(cov_adj)
    var visited = List[Bool]()
    var old_to_new = List[Int]()
    var parent = List[Int]()
    var depth = List[Int]()
    var digits_at = List[List[Int]]()
    for _ in range(n):
        visited.append(False)
        old_to_new.append(-1)
        parent.append(-1)
        depth.append(0)
        digits_at.append(List[Int]())

    var ring_u = List[Int]()
    var ring_v = List[Int]()
    var counter = 0

    for i in range(n):
        if not visited[i]:
            plan_dfs(
                cov_adj.copy(),
                i,
                -1,
                visited,
                old_to_new,
                parent,
                depth,
                digits_at,
                ring_u,
                ring_v,
                counter,
            )

    return (old_to_new^, parent^, digits_at^, ring_u^, ring_v^)