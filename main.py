"""Sliding 15-Puzzle Blitz solver.

Exact A* search guided by four additive pattern-database partitions
(5-5-5 tiles each).  Tables are precomputed, stored base64 in
tables.txt, and loaded lazily: easy files are answered with a
Manhattan-only A* under a small expansion budget first.
"""
import binascii
import gc
import mmap
import os
import zlib

gc.disable()

PARTS = (
    ((2, 1, 3, 4, 6), (10, 9, 5, 13, 14), (11, 8, 7, 12, 15)),
    ((2, 1, 5, 6, 10), (4, 3, 7, 8, 12), (9, 11, 13, 14, 15)),
    ((6, 5, 1, 9, 13), (3, 2, 4, 7, 8), (11, 10, 12, 14, 15)),
    ((2, 1, 3, 6, 7), (11, 10, 13, 14, 15), (8, 4, 5, 9, 12)),
)
STREAM_LENS = (50493, 57761, 55801, 60005, 54167, 56843, 52862, 55790,
               55732, 59216, 62362, 36821)
GOAL = sum(t << (4 * (t - 1)) for t in range(1, 16))

MANH = [0] * 256
for _t in range(1, 16):
    _gr, _gc = divmod(_t - 1, 4)
    for _c in range(16):
        _r, _col = divmod(_c, 4)
        MANH[_t * 16 + _c] = abs(_r - _gr) + abs(_col - _gc)

CELLS = []
for _c in range(16):
    _r, _col = divmod(_c, 4)
    _ns = []
    if _r > 0:
        _ns.append(_c - 4)
    if _r < 3:
        _ns.append(_c + 4)
    if _col > 0:
        _ns.append(_c - 1)
    if _col < 3:
        _ns.append(_c + 1)
    CELLS.append(tuple(_ns))
CELLS = tuple(CELLS)

GT = None
NEIGH2 = None
EXPANSIONS = 0


def load_tables():
    global GT, NEIGH2
    if GT is not None:
        return
    here = os.path.dirname(os.path.abspath(__file__))
    fd = os.open(os.path.join(here, "tables.txt"), os.O_RDONLY)
    try:
        mm = mmap.mmap(fd, 0, access=mmap.ACCESS_READ)
        blob = binascii.a2b_base64(mm)
        mm.close()
    finally:
        os.close(fd)
    view = memoryview(blob)
    gt = []
    off = 0
    for length in STREAM_LENS:
        gt.append(zlib.decompress(view[off:off + length], -15, 1 << 20))
        off += length
    GT = gt
    # tile -> per partition (group index, key shift of its slot)
    where = [[None] * 4 for _ in range(16)]
    for p in range(4):
        for g in range(3):
            gi = p * 3 + g
            for slot, tile in enumerate(PARTS[p][g]):
                where[tile][p] = (gi, 4 * (4 - slot))
    neigh = []
    for blank in range(16):
        entries = []
        for nb in CELLS[blank]:
            dpos = blank - nb
            row = [None] * 16
            for tile in range(1, 16):
                dk = 0
                parts = []
                for p in range(4):
                    gi, ks = where[tile][p]
                    dk += (dpos << ks) << (20 * gi)
                    parts.append(gt[gi])
                    parts.append(dpos << ks)
                    parts.append(20 * gi)
                row[tile] = (
                    tile * ((1 << (4 * blank)) - (1 << (4 * nb))),
                    MANH[tile * 16 + blank] - MANH[tile * 16 + nb],
                    dk,
                ) + tuple(parts)
            entries.append((nb, 4 * nb, tuple(row)))
        neigh.append(tuple(entries))
    NEIGH2 = tuple(
        tuple(
            tuple(e for e in neigh[blank] if e[0] != prev)
            for prev in range(-1, 16)
        )
        for blank in range(16)
    )


def _start(tiles):
    board = 0
    pos = [0] * 16
    manh = 0
    for cell, tile in enumerate(tiles):
        board |= tile << (4 * cell)
        pos[tile] = cell
        if tile:
            manh += MANH[tile * 16 + cell]
    return board, pos, manh


def solve_pdb(tiles):
    global EXPANSIONS
    load_tables()
    board, pos, manh = _start(tiles)
    if board == GOAL:
        EXPANSIONS = 0
        return 0
    kpack = 0
    s = [0, 0, 0, 0]
    for p in range(4):
        total = 0
        for g in range(3):
            gi = p * 3 + g
            key = 0
            for slot, tile in enumerate(PARTS[p][g]):
                key |= pos[tile] << (4 * (4 - slot))
            kpack |= key << (20 * gi)
            total += GT[gi][key]
        s[p] = total
    neigh2 = NEIGH2
    buckets = [[None] * 88 for _ in range(256)]
    maxg = [-1] * 256
    best = {board: 0}
    best_get = best.get
    cur_f = manh + max(s)
    buckets[cur_f][0] = [(board, pos[0], -1, manh, s[0], s[1], s[2], s[3], kpack)]
    maxg[cur_f] = 0
    expansions = 0
    while True:
        mg = maxg[cur_f]
        while mg >= 0 and not buckets[cur_f][mg]:
            mg -= 1
        maxg[cur_f] = mg
        if mg < 0:
            cur_f += 1
            continue
        stack = buckets[cur_f][mg]
        ng = mg + 1
        drop = False
        while stack:
            board, blank, prev, manh, s0, s1, s2, s3, kpack = stack.pop()
            if board == GOAL:
                EXPANSIONS = expansions
                return mg
            expansions += 1
            for nb, sh, row in neigh2[blank][prev + 1]:
                tile = (board >> sh) & 15
                (bc, dm, dk, tab0, kd0, ksh0, tab1, kd1, ksh1,
                 tab2, kd2, ksh2, tab3, kd3, ksh3) = row[tile]
                cboard = board + bc
                ok0 = (kpack >> ksh0) & 1048575
                cs0 = s0 + tab0[ok0 + kd0] - tab0[ok0]
                ok1 = (kpack >> ksh1) & 1048575
                cs1 = s1 + tab1[ok1 + kd1] - tab1[ok1]
                ok2 = (kpack >> ksh2) & 1048575
                cs2 = s2 + tab2[ok2 + kd2] - tab2[ok2]
                ok3 = (kpack >> ksh3) & 1048575
                cs3 = s3 + tab3[ok3 + kd3] - tab3[ok3]
                cmanh = manh + dm
                m = cs0
                if cs1 > m:
                    m = cs1
                if cs2 > m:
                    m = cs2
                if cs3 > m:
                    m = cs3
                f = ng + cmanh + m
                if f <= cur_f:
                    if best_get(cboard, 99) <= ng:
                        continue
                    best[cboard] = ng
                child = (cboard, nb, blank, cmanh, cs0, cs1, cs2, cs3,
                         kpack + dk)
                st = buckets[f]
                try:
                    st[ng].append(child)
                except AttributeError:
                    st[ng] = [child]
                if ng > maxg[f]:
                    maxg[f] = ng
                if f < cur_f:
                    cur_f = f
                    drop = True
            if drop:
                break


def solve_manh(tiles, limit):
    board, pos, manh = _start(tiles)
    if board == GOAL:
        return 0, 0
    buckets = [None] * 256
    start = [None] * 129
    start[0] = [(board, pos[0], -1, manh)]
    start[128] = 0
    buckets[manh] = start
    best = {board: 0}
    best_get = best.get
    cur_f = manh
    expansions = 0
    while True:
        stacks = buckets[cur_f]
        if stacks is None:
            cur_f += 1
            continue
        mg = stacks[128]
        while mg >= 0 and not stacks[mg]:
            mg -= 1
        stacks[128] = mg
        if mg < 0:
            cur_f += 1
            continue
        board, blank, prev, manh = stacks[mg].pop()
        if best_get(board, 99) != mg:
            continue
        if board == GOAL:
            return mg, expansions
        expansions += 1
        if expansions > limit:
            return None, expansions
        ng = mg + 1
        for nb in CELLS[blank]:
            if nb == prev:
                continue
            tile = (board >> (4 * nb)) & 15
            cboard = board + tile * ((1 << (4 * blank)) - (1 << (4 * nb)))
            if best_get(cboard, 99) <= ng:
                continue
            best[cboard] = ng
            cmanh = manh + MANH[tile * 16 + blank] - MANH[tile * 16 + nb]
            f = ng + cmanh
            st = buckets[f]
            if st is None:
                st = [None] * 129
                st[128] = ng
                st[ng] = [(cboard, nb, blank, cmanh)]
                buckets[f] = st
            else:
                if st[ng] is None:
                    st[ng] = [(cboard, nb, blank, cmanh)]
                else:
                    st[ng].append((cboard, nb, blank, cmanh))
                if ng > st[128]:
                    st[128] = ng
            if f < cur_f:
                cur_f = f


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = sorted(n for n in os.listdir(in_dir) if n.endswith(".in"))[0]
    with open(os.path.join(in_dir, name)) as fh:
        nums = [int(x) for x in fh.read().split()]
    boards = [nums[i:i + 16] for i in range(0, len(nums), 16)]
    answers = [None] * len(boards)
    manhs = []
    for tiles in boards:
        manh = 0
        for cell, tile in enumerate(tiles):
            if tile:
                manh += MANH[tile * 16 + cell]
        manhs.append(manh)
    if boards and max(manhs) <= 24:
        budget = 8000
        for i, tiles in enumerate(boards):
            if budget <= 0:
                break
            ans, used = solve_manh(tiles, budget)
            budget -= used
            if ans is not None:
                answers[i] = ans
    for i, tiles in enumerate(boards):
        if answers[i] is None:
            answers[i] = solve_pdb(tiles)
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
        fh.write("".join("%d\n" % a for a in answers))


if __name__ == "__main__":
    main()
