def plan_dfs(
    cov_adj: List[List[Int]],
    u: Int,
    par: Int,
    mut visited: List[Bool],
    mut old_to_new: List[Int],
    mut parent: List[Int],
    mut depth: List[Int],
    mut digits_at: List[List[Int]],
    mut ring_u: List[Int],
    mut ring_v: List[Int],
    mut counter: Int,
):
    visited[u] = True
    old_to_new[u] = counter
    counter += 1
    parent[u] = par

    for v in cov_adj[u]:
        if not visited[v]:
            depth[v] = depth[u] + 1
            plan_dfs(
                cov_adj.copy(),
                v,
                u,
                visited,
                old_to_new,
                parent,
                depth,
                digits_at,
                ring_u,
                ring_v,
                counter,
            )
        elif v != par and depth[v] < depth[u]:
            # 後方辺 (u, v) = 環閉鎖。環番号は ring_u/ring_v の格納順 (1始まり)
            ring_u.append(u)
            ring_v.append(v)
            var rn = len(ring_u)
            digits_at[u].append(rn)
            digits_at[v].append(rn)
