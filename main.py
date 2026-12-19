# Futoshiki Blitz: fastest inequality grid solver.
# Benchmark (local Python 3.12, min of 30 in-process runs): practice
# file (31 puzzles) 10.2 ms, synthetic minimized batches 20x8x8
# many-inequality 24.8 ms, 8x8x8 hard 2.9 ms, 30 mixed 7.3 ms;
# end-to-end practice run 31.8 ms including interpreter start.
#
# Method: bitmask domains (bit v set means value v is still possible),
# queue-driven propagation, then depth-first search branching on the
# most constrained cell. Propagation combines:
#   * singleton elimination from row/column peers,
#   * inequality bound trimming (a < b trims a below max(b) and
#     b above min(a)), seeded with longest-chain bounds from the
#     inequality DAG,
#   * hidden singles and naked subsets in every row/column that
#     changed since it was last scanned.
# Input: the single case file in MAKEFUN_INPUT_DIR or /input; output to
# the matching .out file in MAKEFUN_OUTPUT_DIR or /output. With no input
# directory present it reads stdin and writes stdout (local sample use).
import os
import sys

sys.setrecursionlimit(10000)

# Per-size tables, built once and shared by every puzzle of that size.
_TABLES = {}


def tables(n):
    t = _TABLES.get(n)
    if t is not None:
        return t
    m = n * n
    peers = []
    for i in range(m):
        r, c = divmod(i, n)
        peers.append(tuple(
            [r * n + cc for cc in range(n) if cc != c]
            + [rr * n + c for rr in range(n) if rr != r]
        ))
    units = [tuple(r * n + c for c in range(n)) for r in range(n)]
    units += [tuple(r * n + c for r in range(n)) for c in range(n)]
    cell_units = [(i // n, n + i % n) for i in range(m)]
    full = (1 << (n + 1)) - 2  # bits 1..n
    lt = [0] * (n + 2)  # lt[v]: bits below v
    gt = [0] * (n + 2)  # gt[v]: bits above v
    for v in range(n + 2):
        lt[v] = (1 << v) - 2 if v >= 1 else 0
        gt[v] = full & ~((1 << (v + 1)) - 2)
    t = (peers, units, cell_units, full, lt, gt)
    _TABLES[n] = t
    return t


def solve(n, givens, edges):
    """givens: list of n*n ints (0 = empty). edges: list of (a, b), a < b.
    Returns the solved grid as a list of n*n ints."""
    peers, units, cell_units, full, lt, gt = tables(n)
    m = n * n
    out = [[] for _ in range(m)]   # out[a]: cells that must exceed a
    inn = [[] for _ in range(m)]   # inn[b]: cells that must be below b
    deg = [0] * m
    for a, b in edges:
        out[a].append(b)
        inn[b].append(a)
        deg[a] += 1
        deg[b] += 1

    # Longest-chain bounds: a cell below a chain of k cells is at most
    # n-k, a cell above a chain of k cells is at least k+1.
    lo = [1] * m
    hi = [n] * m
    for _ in range(n):
        changed = False
        for a, b in edges:
            if lo[b] < lo[a] + 1:
                lo[b] = lo[a] + 1
                changed = True
            if hi[a] > hi[b] - 1:
                hi[a] = hi[b] - 1
                changed = True
        if not changed:
            break

    dom = [0] * m
    for i in range(m):
        g = givens[i]
        if g:
            dom[i] = 1 << g
        else:
            dom[i] = ((1 << (hi[i] + 1)) - 2) - ((1 << lo[i]) - 2)

    def propagate(dom, stack, dirty):
        """Trim domains to a fixed point. stack: cells that just shrank.
        dirty: unit indices needing a hidden-single/naked-subset scan.
        Returns False on contradiction."""
        inqueue = bytearray(m)
        for i in stack:
            inqueue[i] = 1
        unit_dirty = bytearray(2 * n)
        for u in dirty:
            unit_dirty[u] = 1
        dirty = list(dirty)

        def shrink(i, nd):
            # Record dom[i] = nd (a strict subset); queue consequences.
            dom[i] = nd
            if not inqueue[i]:
                inqueue[i] = 1
                stack.append(i)
            u1, u2 = cell_units[i]
            if not unit_dirty[u1]:
                unit_dirty[u1] = 1
                dirty.append(u1)
            if not unit_dirty[u2]:
                unit_dirty[u2] = 1
                dirty.append(u2)

        while True:
            while stack:
                i = stack.pop()
                inqueue[i] = 0
                d = dom[i]
                if not d:
                    return False
                if d & (d - 1) == 0:  # singleton: leave peers
                    nd_bit = ~d
                    for p in peers[i]:
                        pd = dom[p]
                        if pd & d:
                            nd = pd & nd_bit
                            if not nd:
                                return False
                            shrink(p, nd)
                # Inequality bounds through this cell, both ways.
                mn = (d & -d).bit_length() - 1
                mx = d.bit_length() - 1
                keep_above = gt[mn]
                for b in out[i]:  # i < b, so b > min(i)
                    bd = dom[b]
                    nd = bd & keep_above
                    if nd != bd:
                        if not nd:
                            return False
                        shrink(b, nd)
                keep_below = lt[mx]
                for a in inn[i]:  # a < i, so a < max(i)
                    ad = dom[a]
                    nd = ad & keep_below
                    if nd != ad:
                        if not nd:
                            return False
                        shrink(a, nd)
            if not dirty:
                return True
            # Scan changed rows/columns: hidden singles, naked subsets,
            # and values that have vanished from a unit entirely.
            scan, dirty = dirty, []
            for u in scan:
                unit_dirty[u] = 0
                unit = units[u]
                seen = 0
                twice = 0
                subsets = {}
                for i in unit:
                    d = dom[i]
                    twice |= seen & d
                    seen |= d
                    pc = d.bit_count()
                    if 2 <= pc <= 3:
                        subsets[d] = subsets.get(d, 0) + 1
                if seen != full:
                    return False
                singles = seen & ~twice
                if singles:
                    for i in unit:
                        d = dom[i]
                        hit = d & singles
                        if hit and d != hit:
                            # hit is one bit: this value fits nowhere else.
                            shrink(i, hit)
                for sd, cnt in subsets.items():
                    if cnt == sd.bit_count():
                        # Naked subset: its values leave the other cells.
                        keep = ~sd
                        for i in unit:
                            d = dom[i]
                            if d != sd and d & sd:
                                nd = d & keep
                                if not nd:
                                    return False
                                shrink(i, nd)
            # Loop: the scan may have queued more cells / dirty units.

    def search(dom):
        # Branch on the fewest-values cell, most inequality links first.
        best = -1
        best_pc = n + 1
        best_deg = -1
        for i in range(m):
            pc = dom[i].bit_count()
            if 1 < pc < best_pc or (pc == best_pc and deg[i] > best_deg):
                best = i
                best_pc = pc
                best_deg = deg[i]
                if pc == 2 and deg[i] >= 4:
                    break
        if best < 0:
            return dom
        d = dom[best]
        u1, u2 = cell_units[best]
        # Least-constraining value first: count how many peers still
        # allow each candidate, try the least contested value first.
        occ = [0] * (n + 1)
        for p in peers[best]:
            pd = dom[p]
            while pd:
                bit = pd & -pd
                pd ^= bit
                occ[bit.bit_length() - 1] += 1
        bits = []
        while d:
            bit = d & -d
            d ^= bit
            bits.append((occ[bit.bit_length() - 1], bit))
        bits.sort()
        for _, bit in bits:
            nd = dom[:]
            nd[best] = bit
            if propagate(nd, [best], [u1, u2]):
                got = search(nd)
                if got is not None:
                    return got
        return None

    if not propagate(dom, list(range(m)), list(range(2 * n))):
        raise ValueError("puzzle has no solution")
    solved = search(dom)
    if solved is None:
        raise ValueError("puzzle has no solution")
    return [d.bit_length() - 1 for d in solved]


def run(data):
    nums = list(map(int, data.split()))
    pos = 0
    t = nums[pos]
    pos += 1
    lines = []
    for _ in range(t):
        n = nums[pos]
        k = nums[pos + 1]
        pos += 2
        m = n * n
        givens = nums[pos:pos + m]
        pos += m
        edges = []
        for _ in range(k):
            r1, c1, r2, c2 = nums[pos:pos + 4]
            pos += 4
            edges.append((r1 * n + c1, r2 * n + c2))
        grid = solve(n, givens, edges)
        for r in range(n):
            lines.append(" ".join(map(str, grid[r * n:(r + 1) * n])))
    return "\n".join(lines) + "\n"


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    try:
        for entry in sorted(os.listdir(in_dir)):
            if entry.endswith(".in"):
                name = entry
                break
    except OSError:
        name = None
    if name is None:
        sys.stdout.write(run(sys.stdin.buffer.read()))
        return
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read()
    result = run(data)
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
        fh.write(result)


if __name__ == "__main__":
    main()
