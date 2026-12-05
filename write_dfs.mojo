def ring_digit_str(rn: Int) -> String:
    if rn < 10:
        return String(rn)
    return "%" + String(rn)


def write_dfs(
    atoms: List[String],
    children: List[List[Int]],
    digits_at: List[List[Int]],
    u: Int,
    mut out_str: String,
):
    if u < 0 or u >= len(atoms):
        return

    var sym = atoms[u]
    # マップ番号 = 元のインデックス + 1 (0 は未設定扱いのため)
    out_str += "[" + sym + ":" + String(u + 1) + "]"
    for rn in digits_at[u]:
        out_str += ring_digit_str(rn)
    # 修正1: var ではなく ref を使って参照を受け取る（コピーが発生しない）
    ref ch = children[u]
    if len(ch) == 0:
        return
    
    for k in range(len(ch)):
        var v = ch[k]
        var is_branch = k < len(ch) - 1
        if is_branch:
            out_str += "("
        # 修正2: 引数は読み取り専用で渡せるため .copy() を削除して高速化
        write_dfs(atoms, children, digits_at, v, out_str)
        if is_branch:
            out_str += ")"