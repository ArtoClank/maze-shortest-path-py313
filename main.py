import os

# Byte translation tables.
# Even width: stride C+1 is odd, newline becomes a wall bit.
TRANS_EVEN = bytes.maketrans(b"#.\nSE", b"01011")
# Odd width: newline becomes a marker, later widened to two wall bits so
# the stride C+2 is odd as well.
TRANS_ODD = bytes.maketrans(b"#.\nSE", b"01211")
# Cell grid: open cells 0, walls and newlines 1.
CELL_TBL = bytes(0 if i in (46, 83, 69) else 1 for i in range(256))


def cell_grid(block, width):
    """Padded 0/1 grid with stride width+1; newline column is the right
    wall, plus one wall row above and below."""
    w = width + 1
    g = bytearray(b"\x01" * w)
    g += block.translate(CELL_TBL)
    g += b"\x01" * w
    return g, w


def cell_uni(block, width, sr, sc, er, ec):
    g, w = cell_grid(block, width)
    s = (sr + 1) * w + sc
    e = (er + 1) * w + ec
    g[s] = 1
    frontier = [s]
    d = 0
    while frontier:
        d += 1
        nf = []
        ap = nf.append
        for p in frontier:
            n = p - 1
            if not g[n]:
                g[n] = 1
                ap(n)
            n = p + 1
            if not g[n]:
                g[n] = 1
                ap(n)
            n = p - w
            if not g[n]:
                g[n] = 1
                ap(n)
            n = p + w
            if not g[n]:
                g[n] = 1
                ap(n)
        if e in nf:
            return d
        frontier = nf
    return -1


def cell_bidir(block, width, sr, sc, er, ec):
    g, w = cell_grid(block, width)
    s = (sr + 1) * w + sc
    e = (er + 1) * w + ec
    g[s] = 2
    g[e] = 3
    fa = [s]
    fb = [e]
    da = 0
    db = 0
    while fa and fb:
        if len(fa) <= len(fb):
            da += 1
            nf = []
            ap = nf.append
            for p in fa:
                n = p - 1
                v = g[n]
                if v == 0:
                    g[n] = 2
                    ap(n)
                elif v == 3:
                    return da + db
                n = p + 1
                v = g[n]
                if v == 0:
                    g[n] = 2
                    ap(n)
                elif v == 3:
                    return da + db
                n = p - w
                v = g[n]
                if v == 0:
                    g[n] = 2
                    ap(n)
                elif v == 3:
                    return da + db
                n = p + w
                v = g[n]
                if v == 0:
                    g[n] = 2
                    ap(n)
                elif v == 3:
                    return da + db
            fa = nf
        else:
            db += 1
            nf = []
            ap = nf.append
            for p in fb:
                n = p - 1
                v = g[n]
                if v == 0:
                    g[n] = 3
                    ap(n)
                elif v == 2:
                    return da + db
                n = p + 1
                v = g[n]
                if v == 0:
                    g[n] = 3
                    ap(n)
                elif v == 2:
                    return da + db
                n = p - w
                v = g[n]
                if v == 0:
                    g[n] = 3
                    ap(n)
                elif v == 2:
                    return da + db
                n = p + w
                v = g[n]
                if v == 0:
                    g[n] = 3
                    ap(n)
                elif v == 2:
                    return da + db
            fb = nf
    return -1


def segment_solve(block, cols, sr, sc, er, ec):
    # Dijkstra over row intervals: portal columns are interval ends and
    # the S/E columns, closed under projection across overlapping
    # intervals in adjacent rows. Exact, and very fast when intervals
    # are few and long (serpentine corridors). None = too many portals.
    import heapq

    lines = block[:-1].split(b"\n")
    rows = len(lines)
    g = block.translate(CELL_TBL)
    w = cols + 1
    intervals = []
    row_ids = []
    for r in range(rows):
        row = g[r * w:r * w + cols]
        ids = []
        pos = 0
        while True:
            i = row.find(0, pos)
            if i < 0:
                break
            j = row.find(1, i)
            if j < 0:
                j = cols
            ids.append(len(intervals))
            intervals.append((r, i, j - 1))
            pos = j
            if len(intervals) > 8000:
                return None
        row_ids.append(ids)
    node_cols = [set() for _ in intervals]
    for iid, (r, l, rg) in enumerate(intervals):
        node_cols[iid].add(l)
        node_cols[iid].add(rg)
        if r == sr and l <= sc <= rg:
            node_cols[iid].add(sc)
        if r == er and l <= ec <= rg:
            node_cols[iid].add(ec)
    overlaps = []
    for r in range(rows - 1):
        a = row_ids[r]
        b = row_ids[r + 1]
        i = j = 0
        while i < len(a) and j < len(b):
            _, l1, r1 = intervals[a[i]]
            _, l2, r2 = intervals[b[j]]
            lo = l1 if l1 > l2 else l2
            hi = r1 if r1 < r2 else r2
            if lo <= hi:
                overlaps.append((a[i], b[j], lo, hi))
                node_cols[a[i]].add(lo)
                node_cols[a[i]].add(hi)
                node_cols[b[j]].add(lo)
                node_cols[b[j]].add(hi)
            if r1 < r2:
                i += 1
            else:
                j += 1
    total_cols = sum(len(s) for s in node_cols)
    changed = True
    while changed:
        changed = False
        for iid, jid, lo, hi in overlaps:
            for src, dst in ((iid, jid), (jid, iid)):
                for c in list(node_cols[src]):
                    cc = lo if c < lo else hi if c > hi else c
                    if cc not in node_cols[dst]:
                        node_cols[dst].add(cc)
                        total_cols += 1
                        changed = True
                        if total_cols > 30000:
                            return None
    node_id = {}
    adj = []

    def nid(iid, col):
        key = (iid, col)
        v = node_id.get(key)
        if v is None:
            v = len(adj)
            node_id[key] = v
            adj.append([])
        return v

    for iid, cs in enumerate(node_cols):
        prev = None
        prevc = 0
        for c in sorted(cs):
            v = nid(iid, c)
            if prev is not None:
                wt = c - prevc
                adj[prev].append((v, wt))
                adj[v].append((prev, wt))
            prev = v
            prevc = c
    for iid, jid, lo, hi in overlaps:
        for c in node_cols[iid] & node_cols[jid]:
            if lo <= c <= hi:
                u = nid(iid, c)
                v = nid(jid, c)
                adj[u].append((v, 1))
                adj[v].append((u, 1))

    def find_node(r, c):
        for iid in row_ids[r]:
            _, l, rg = intervals[iid]
            if l <= c <= rg:
                return nid(iid, c)
        return None

    s = find_node(sr, sc)
    e = find_node(er, ec)
    dist = [-1] * len(adj)
    dist[s] = 0
    pq = [(0, s)]
    while pq:
        d, u = heapq.heappop(pq)
        if d != dist[u]:
            continue
        if u == e:
            return d
        for v, wt in adj[u]:
            nd = d + wt
            if dist[v] < 0 or nd < dist[v]:
                dist[v] = nd
                heapq.heappush(pq, (nd, v))
    return -1


def greedy_monotone(block, lines, width, sr, sc, er, ec, dmin):
    """Walk only toward the exit, preferring the direction with the
    longer open run. Success proves the Manhattan distance is exact."""
    w = width + 1
    dr = (er > sr) - (er < sr)
    dc = (ec > sc) - (ec < sc)
    r = sr
    c = sc
    cols = {}
    while r != er or c != ec:
        can_r = r != er and block[(r + dr) * w + c] != 35
        can_c = c != ec and block[r * w + c + dc] != 35
        if not can_r and not can_c:
            return None
        if can_r and can_c:
            row = lines[r]
            if dc > 0:
                x = row.find(35, c + 1, ec + 1)
                run_c = x - c - 1 if x >= 0 else ec - c
            else:
                x = row.rfind(35, ec, c)
                run_c = c - x - 1 if x >= 0 else c - ec
            col = cols.get(c)
            if col is None:
                col = block[c::w]
                cols[c] = col
            if dr > 0:
                x = col.find(35, r + 1, er + 1)
                run_r = x - r - 1 if x >= 0 else er - r
            else:
                x = col.rfind(35, er, r)
                run_r = r - x - 1 if x >= 0 else r - er
            if run_r >= run_c:
                r += dr
            else:
                c += dc
        elif can_r:
            r += dr
        else:
            c += dc
    return dmin


def monotone_dfs(block, width, sr, sc, er, ec, dmin, cap):
    """Depth-first search restricted to moves toward the exit, with an
    expansion cap. Reaching the exit proves the Manhattan distance."""
    g, w = cell_grid(block, width)
    dr = (er > sr) - (er < sr)
    dc = (ec > sc) - (ec < sc)
    s = (sr + 1) * w + sc
    e = (er + 1) * w + ec
    if dc:
        col = ec + dc
        g[col::w] = b"\x01" * len(g[col::w])
    if dr:
        row = (er + 1 + dr) * w
        g[row:row + w] = b"\x01" * w
    g[s] = 1
    stack = [s]
    step_r = dr * w
    exp = 0
    while stack:
        p = stack.pop()
        exp += 1
        if exp > cap:
            return None
        if p == e:
            return dmin
        if dc:
            n = p + dc
            if not g[n]:
                g[n] = 1
                stack.append(n)
        if dr:
            n = p + step_r
            if not g[n]:
                g[n] = 1
                stack.append(n)
    return None


def solve(block):
    # block: maze rows joined by LF, with a trailing LF.
    lines = block[:-1].split(b"\n")
    rows = len(lines)
    cols = len(lines[0])
    cells = rows * cols
    si = block.index(83)
    ei = block.index(69)
    sr, sc = divmod(si, cols + 1)
    er, ec = divmod(ei, cols + 1)
    dmin = abs(er - sr) + abs(ec - sc)
    if dmin == 1:
        return 1
    walls = block.count(35)
    if walls == 0:
        return dmin
    density = walls / cells

    if cells >= 20000 and dmin >= 40 and density <= 0.28:
        wall_line = False
        limit = cols * 0.85
        for ln in lines:
            if ln.count(35) > limit:
                wall_line = True
                break
        if not wall_line:
            if density <= 0.18:
                r = greedy_monotone(block, lines, cols, sr, sc, er, ec, dmin)
                if r is not None:
                    return r
            # Cap the monotone search by the estimated bitboard cost.
            # Below 3% walls a failed greedy walk usually means a wall
            # line separates S and E, so the monotone search is skipped.
            est_ms = dmin * cells * 5e-8 if density >= 0.03 else 0
            cap = int(est_ms * 3000)
            if density > 0.22:
                cap //= 2
            if cap > 45000:
                cap = 45000
            if cap >= 4000:
                r = monotone_dfs(block, cols, sr, sc, er, ec, dmin, cap)
                if r is not None:
                    return r

    if cells < 4000:
        return cell_bidir(block, cols, sr, sc, er, ec)

    # Half-width bipartite bitboard. With an odd stride W = 2h+1, cell
    # colour equals index parity. Packing each colour into its own board
    # (bit q holds the cell at linear position 2q or 2q+1 from the end)
    # halves the integer size, and one BFS layer is two shifts:
    #   even -> odd:  a = f | f<<h;       f' = (a | a>>(h+1)) & avail
    #   odd  -> even: a = f | f<<(h+1);   f' = (a | a>>h) & avail
    if cols % 2 == 0:
        bits = block.translate(TRANS_EVEN)
        stride = cols + 1
        s_idx = si
        e_idx = ei
    else:
        bits = block.translate(TRANS_ODD).replace(b"2", b"00")
        stride = cols + 2
        s_idx = sr * stride + sc
        e_idx = er * stride + ec
    total = len(bits)
    par = (total - 1) & 1
    # Slicing by index parity lists each colour's cells from the largest
    # packed index down, which is exactly the order int(..., 2) wants.
    even = int(bits[par::2], 2)
    odd = int(bits[1 - par::2], 2)
    sp = total - 1 - s_idx
    ep = total - 1 - e_idx
    if sp > ep:  # start from the low end so integers stay small longer
        sp, ep = ep, sp
    h = (stride - 1) // 2

    # Tree-like mazes (perfect mazes) have edges ~= open cells - 1 and a
    # very long shortest path: cell BFS beats thousands of bitboard
    # layers there. Count even-odd adjacencies from the packed boards.
    open_cells = even.bit_count() + odd.bit_count()
    edges = ((even & odd).bit_count()
             + (even & (odd << 1)).bit_count()
             + (even & (odd >> h)).bit_count()
             + (even & (odd << (h + 1))).bit_count())
    if edges - open_cells < open_cells * 0.02:
        return cell_uni(block, cols, sr, sc, er, ec)

    if sp & 1:
        even_avail = even
        odd_avail = odd ^ (1 << (sp // 2))
        cur_even = False
    else:
        even_avail = even ^ (1 << (sp // 2))
        odd_avail = odd
        cur_even = True
    f = 1 << (sp // 2)
    target_bit = 1 << (ep // 2)
    d = 0
    while f:
        d += 1
        if cur_even:
            a = f | (f << h)
            f = (a | (a >> (h + 1))) & odd_avail
            if d >= dmin and (d - dmin) & 1 == 0 and f & target_bit:
                return d
            odd_avail ^= f
        else:
            a = f | (f << (h + 1))
            f = (a | (a >> h)) & even_avail
            if d >= dmin and (d - dmin) & 1 == 0 and f & target_bit:
                return d
            even_avail ^= f
        cur_even = not cur_even
        # Corridor bailout: a tiny frontier after the probe means the
        # path is long and narrow (serpentine, dense no-path), where
        # cell BFS is far cheaper than one bitboard layer per step.
        # Large serpentines go to the row-interval segment solver first.
        if d == 128 and f.bit_count() < 20:
            if density > 0.45:
                return cell_bidir(block, cols, sr, sc, er, ec)
            if cells >= 50000:
                r = segment_solve(block, cols, sr, sc, er, ec)
                if r is not None:
                    return r
            return cell_uni(block, cols, sr, sc, er, ec)
        if d & 2047 == 0 and f.bit_count() < 6:
            if cells >= 50000:
                r = segment_solve(block, cols, sr, sc, er, ec)
                if r is not None:
                    return r
            return cell_uni(block, cols, sr, sc, er, ec)
    return -1


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read()
    answers = []
    for block in data.split(b"\n\n"):
        if not block.endswith(b"\n"):
            block += b"\n"
        answers.append(str(solve(block)))
    out_path = os.path.join(out_dir, name[:-3] + ".out")
    with open(out_path, "wb") as fh:
        fh.write(("\n".join(answers) + "\n").encode())


main()
