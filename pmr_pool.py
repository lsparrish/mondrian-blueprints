#!/usr/bin/env python3
"""
Exact rational equal-area, fault-free, unique-rectangle ("Mondrian") square dissections.

Features:
- Exact 4-orientation strip-block search (base transpose x starting strip axis):
  * k=65  interlocking composite: N = 44,318,225,952,000 (14 digits)
  * k=128 (2^7) 5-box pinwheel composite: N = 14,236,007,385,600 (14 digits)
  * k=256 (2^8) bootstrapped 5-box pinwheel composite: N = 46,800,046,605,312,000 (17 digits)
- Standalone vector SVG export + PNG rendering (2x supersampled Pillow when available,
  with automatic ImageMagick `convert` / `rsvg-convert` fallback)
- CLI for verification, custom target optimization (--optimize-k, --center-count), and export
"""

import argparse
import csv
from fractions import Fraction
from functools import reduce
import itertools
import math
from pathlib import Path
import shutil
import subprocess
import tempfile


def lcm(a, b):
    return abs(a * b) // math.gcd(a, b) if a and b else 0


def transpose_rects(rects):
    """Reflect all rectangles across the main diagonal (swap x and y)."""
    return [(y0, x0, y1, x1) for x0, y0, x1, y1 in rects]


def build_24():
    """External primitive: BP24 (fault-free equal-area 24-tile dissection, N=4,435,200)."""
    n = 4_435_200
    depth = [0] * (n // 275)
    raw = []
    for k in (
        768, 1280, 14080, 1408, 12672, 1584, 11088, 1848,
        7700, 1540, 5775, 1925, 4200, 1575, 1920, 6720,
        1680, 3465, 2688, 1792, 2240, 5040, 5376, 8960,
    ):
        y = min(depth)
        x = depth.index(y)
        w = 275 * k
        h = n * n // (24 * w)
        depth[x : x + k] = [y + h] * k
        raw.append((275 * x, y, 275 * x + w, y + h))
    return [(Fraction(x0, n), Fraction(y0, n), Fraction(x1, n), Fraction(y1, n)) for x0, y0, x1, y1 in raw]


def build_42():
    """External primitive: BP42 (fault-free equal-area 42-tile dissection, N=1,366,041,600)."""
    nx, ny = 381_150, 2_257_920
    raw = (
        (0, 0, 34650, 591360),
        (34650, 0, 346500, 59136),
        (34650, 59136, 38500, 532224),
        (73150, 59136, 308000, 66528),
        (73150, 125664, 44000, 465696),
        (117150, 125664, 264000, 77616),
        (117150, 203280, 52800, 388080),
        (169950, 203280, 168960, 121275),
        (338910, 203280, 42240, 485100),
        (169950, 324555, 76800, 266805),
        (246750, 324555, 35840, 571725),
        (282590, 324555, 56320, 363825),
        (0, 591360, 17325, 1182720),
        (17325, 591360, 33075, 619520),
        (50400, 591360, 36750, 557568),
        (87150, 591360, 42000, 487872),
        (129150, 591360, 50400, 406560),
        (179550, 591360, 67200, 304920),
        (282590, 688380, 98560, 207900),
        (179550, 896280, 201600, 101640),
        (129150, 997920, 252000, 81312),
        (87150, 1079232, 294000, 69696),
        (50400, 1148928, 330750, 61952),
        (17325, 1210880, 363825, 56320),
        (17325, 1267200, 40425, 506880),
        (57750, 1267200, 323400, 63360),
        (57750, 1330560, 46200, 443520),
        (103950, 1330560, 277200, 73920),
        (103950, 1404480, 55440, 369600),
        (159390, 1404480, 221760, 92400),
        (159390, 1496880, 73920, 277200),
        (233310, 1496880, 39424, 519750),
        (272734, 1496880, 108416, 189000),
        (272734, 1685880, 61952, 330750),
        (334686, 1685880, 46464, 441000),
        (0, 1774080, 42350, 483840),
        (42350, 1774080, 48400, 423360),
        (90750, 1774080, 58080, 352800),
        (148830, 1774080, 84480, 242550),
        (148830, 2016630, 185856, 110250),
        (90750, 2126880, 290400, 70560),
        (42350, 2197440, 338800, 60480),
    )
    return [
        (Fraction(x, nx), Fraction(y, ny), Fraction(x + w, nx), Fraction(y + h, ny))
        for x, y, w, h in raw
    ]


def build_strip_block(base_rects, target_k, *, base_rot=False, start_axis="x"):
    """Extend a base dissection to target_k tiles by appending alternating full-side strips.

    Each strip-extended block has up to 4 orientation variants:
      (base_rot in {False, True}) x (start_axis in {'x', 'y'}).
    Choosing the orientation whose axis denominators align with the enclosing box's
    dimensions maximizes GCD cancellation and minimizes the composite integer side length N.
    """
    cur = transpose_rects(base_rects) if base_rot else list(base_rects)
    n_add = target_k - len(cur)
    assert n_add >= 0, f"target_k={target_k} < base size {len(cur)}"
    for i in range(n_add):
        k = len(cur)
        scale = Fraction(k, k + 1)
        ax = start_axis if i % 2 == 0 else ("y" if start_axis == "x" else "x")
        if ax == "x":
            cur = [(x0 * scale, y0, x1 * scale, y1) for x0, y0, x1, y1 in cur]
            cur.append((scale, Fraction(0), Fraction(1), Fraction(1)))
        else:
            cur = [(x0, y0 * scale, x1, y1 * scale) for x0, y0, x1, y1 in cur]
            cur.append((Fraction(0), scale, Fraction(1), Fraction(1)))
    return cur


def generate_block_variants(base_rects, target_k):
    """Return all internally unique (base_rot, start_axis, rects) variants for target_k."""
    base_k = len(base_rects)
    assert target_k >= base_k
    variants = []
    for base_rot in (False, True):
        if target_k == base_k:
            blk = transpose_rects(base_rects) if base_rot else list(base_rects)
            variants.append((base_rot, "", blk))
        else:
            for start_ax in ("x", "y"):
                blk = build_strip_block(base_rects, target_k, base_rot=base_rot, start_axis=start_ax)
                shapes = {
                    (min(x1 - x0, y1 - y0), max(x1 - x0, y1 - y0))
                    for x0, y0, x1, y1 in blk
                }
                if len(shapes) == target_k:
                    variants.append((base_rot, start_ax, blk))
    return variants


def build_strip_pool(base_k, base_rects, max_k):
    """Build standard alternating strip-extended building blocks (k > base_k have faults)."""
    pool = {base_k: base_rects}
    cur = base_rects
    for target_k in range(base_k + 1, max_k + 1):
        k = len(cur)
        scale = Fraction(k, k + 1)
        axes = ("x", "y") if target_k % 2 == 1 else ("y", "x")
        for ax in axes:
            if ax == "x":
                cand = [(x0 * scale, y0, x1 * scale, y1) for x0, y0, x1, y1 in cur]
                cand.append((scale, Fraction(0), Fraction(1), Fraction(1)))
            else:
                cand = [(x0, y0 * scale, x1, y1 * scale) for x0, y0, x1, y1 in cur]
                cand.append((Fraction(0), scale, Fraction(1), Fraction(1)))
            shapes = set()
            ok = True
            for x0, y0, x1, y1 in cand:
                w, h = x1 - x0, y1 - y0
                sh = (w, h) if w <= h else (h, w)
                if sh in shapes:
                    ok = False
                    break
                shapes.add(sh)
            if ok:
                cur = cand
                pool[target_k] = cur
                break
    return pool


def build_pmr_pool():
    """Backwards-compatible alias for the BP24-based strip block pool (k=24..41)."""
    return build_strip_pool(24, build_24(), 41)


def get_interlock_tiles_normalized(r_val, has_top_cap, c, b_ends, t_starts, A_b, A_t):
    """Build normalized interlocking bridge tiles that span the horizontal split without creating a fault."""
    H_t = Fraction(A_t) / r_val
    x = [None] * (c + 1)
    if has_top_cap:
        x[0] = Fraction(1) - r_val + r_val / Fraction(A_t)
        tiles = [(Fraction(1) - r_val, Fraction(0), x[0], H_t)]
    else:
        x[0] = Fraction(1) - r_val
        tiles = []
    cur_yb, cur_yt = Fraction(0), H_t
    b_set, t_set = set(b_ends), set(t_starts)
    for k in range(c):
        if k in b_set:
            nyb = cur_yb - Fraction(1) / x[k]
            tiles.append((Fraction(0), nyb, x[k], cur_yb))
            cur_yb = nyb
        if k in t_set:
            nyt = cur_yt - Fraction(1) / (Fraction(1) - x[k])
            tiles.append((x[k], nyt, Fraction(1), cur_yt))
            cur_yt = nyt
        x[k + 1] = x[k] + Fraction(1) / (cur_yt - cur_yb)
        tiles.append((x[k], cur_yb, x[k + 1], cur_yt))
    return tiles


def verify(rects, K, require_zero_faults=True):
    """Strictly verify exact area 1/K, zero overlaps, uniqueness, faults, and minimal integer side N."""
    assert len(rects) == K, f"Expected {K} rects, got {len(rects)}"
    shapes = set()
    for x0, y0, x1, y1 in rects:
        w, h = x1 - x0, y1 - y0
        assert 0 <= x0 < x1 <= 1 and 0 <= y0 < y1 <= 1 and w * h == Fraction(1, K)
        shapes.add((w, h) if w <= h else (h, w))
    for i in range(K):
        ax0, ay0, ax1, ay1 = rects[i]
        for j in range(i + 1, K):
            bx0, by0, bx1, by1 = rects[j]
            assert not (ax0 < bx1 and bx0 < ax1 and ay0 < by1 and by0 < ay1), "OVERLAP"
    xs = sorted({r[0] for r in rects} | {r[2] for r in rects})
    ys = sorted({r[1] for r in rects} | {r[3] for r in rects})
    vf = [x for x in xs[1:-1] if all(r[2] <= x or r[0] >= x for r in rects)]
    hf = [y for y in ys[1:-1] if all(r[3] <= y or r[1] >= y for r in rects)]
    if require_zero_faults:
        assert len(vf) == 0, f"VERTICAL_FAULTS: {len(vf)}"
        assert len(hf) == 0, f"HORIZONTAL_FAULTS: {len(hf)}"
    N = reduce(lcm, [c.denominator for r in rects for c in r], 1)
    return len(shapes), len(vf), len(hf), N


def solve_comp5_pinwheel(a1, a2, a3, a4, a5):
    """Solve the rational 5-box pinwheel coordinates (xL, xR, yB, yT) for area counts (a1..a5)."""
    K = a1 + a2 + a3 + a4 + a5
    A = a3 - (K - a4)
    B = (K - a4) * (K - a2) + K * a1 - a3 * (K + a1)
    C = -K * a1 * (K - a2) + a3 * K * a1
    sols = []
    if A == 0:
        if B != 0:
            sols.append(Fraction(-C, B))
    else:
        D = B * B - 4 * A * C
        if D < 0:
            return []
        sD = math.isqrt(D)
        if sD * sD != D:
            return []
        sols.append(Fraction(-B + sD, 2 * A))
        if sD > 0:
            sols.append(Fraction(-B - sD, 2 * A))
    valid = []
    for t in sols:
        xR = t / K
        if not (0 < xR < 1):
            continue
        yB = Fraction(a1, K) / xR
        yT = Fraction(a2, K) / (1 - xR)
        if not (0 < yB < yT < 1):
            continue
        xL = Fraction(a4, K) / (1 - yB)
        if not (0 < xL < xR < 1):
            continue
        valid.append((xL, xR, yB, yT))
    return valid


def build_comp5(counts, transpose_flags, pool, *, sol_index=0, require_zero_faults=True):
    """Assemble and verify a 5-box pinwheel composite from block counts and per-box transpose flags."""
    a1, a2, a3, a4, a5 = counts
    K = sum(counts)
    sols = solve_comp5_pinwheel(a1, a2, a3, a4, a5)
    assert sols, f"No rational 5-box pinwheel solution for {counts}"
    xL, xR, yB, yT = sols[sol_index]
    boxes = [
        ((Fraction(0), Fraction(0), xR, yB), a1),
        ((xR, Fraction(0), Fraction(1), yT), a2),
        ((xL, yT, Fraction(1), Fraction(1)), a3),
        ((Fraction(0), yB, xL, Fraction(1)), a4),
        ((xL, yB, xR, yT), a5),
    ]
    rects = []
    for i, ((bx0, by0, bx1, by1), ak) in enumerate(boxes):
        if ak == 1:
            rects.append((bx0, by0, bx1, by1))
        else:
            bw, bh = bx1 - bx0, by1 - by0
            blk = pool[ak]
            if transpose_flags[i]:
                blk = transpose_rects(blk)
            for rx0, ry0, rx1, ry1 in blk:
                rects.append((bx0 + rx0 * bw, by0 + ry0 * bh, bx0 + rx1 * bw, by0 + ry1 * bh))
    rects.sort(key=lambda r: (r[1], r[0]))
    uniq, vf, hf, N = verify(rects, K, require_zero_faults=require_zero_faults)
    assert uniq == K, f"DUPLICATE_SHAPES: {uniq}/{K}"
    print(f"comp5 K={K} {counts} rot={transpose_flags}: unique={uniq}/{K}, v_faults={vf}, h_faults={hf}, N={N:,}")
    return rects, N, {"uniq": uniq, "v_faults": vf, "h_faults": hf}


def build_comp5_oriented(counts, box_blocks, *, sol_index=0, require_zero_faults=True, label=None):
    """Assemble and verify a 5-box pinwheel composite using explicit per-box block geometries."""
    a1, a2, a3, a4, a5 = counts
    K = sum(counts)
    sols = solve_comp5_pinwheel(a1, a2, a3, a4, a5)
    assert sols, f"No rational 5-box pinwheel solution for {counts}"
    xL, xR, yB, yT = sols[sol_index]
    boxes = [
        (Fraction(0), Fraction(0), xR, yB),
        (xR, Fraction(0), Fraction(1), yT),
        (xL, yT, Fraction(1), Fraction(1)),
        (Fraction(0), yB, xL, Fraction(1)),
        (xL, yB, xR, yT),
    ]
    rects = []
    for (bx0, by0, bx1, by1), ak, blk in zip(boxes, counts, box_blocks):
        if ak == 1:
            rects.append((bx0, by0, bx1, by1))
        else:
            assert len(blk) == ak
            bw, bh = bx1 - bx0, by1 - by0
            for rx0, ry0, rx1, ry1 in blk:
                rects.append((bx0 + rx0 * bw, by0 + ry0 * bh, bx0 + rx1 * bw, by0 + ry1 * bh))
    rects.sort(key=lambda r: (r[1], r[0]))
    uniq, vf, hf, N = verify(rects, K, require_zero_faults=require_zero_faults)
    assert uniq == K, f"DUPLICATE_SHAPES: {uniq}/{K}"
    tag = label or f"comp5 K={K} {counts}"
    print(f"{tag}: unique={uniq}/{K}, v_faults={vf}, h_faults={hf}, N={N:,} ({len(str(N))} digits)")
    return rects, N, {"uniq": uniq, "v_faults": vf, "h_faults": hf}


def _block_axis_denoms(rects):
    dx = reduce(lcm, [r[0].denominator for r in rects] + [r[2].denominator for r in rects], 1)
    dy = reduce(lcm, [r[1].denominator for r in rects] + [r[3].denominator for r in rects], 1)
    return dx, dy


def _box_scaled_N(bx0, by0, bx1, by1, dx, dy):
    bw, bh = bx1 - bx0, by1 - by0
    nx = lcm(bx0.denominator, (dx * bw.denominator) // math.gcd(dx, bw.numerator))
    ny = lcm(by0.denominator, (dy * bh.denominator) // math.gcd(dy, bh.numerator))
    return lcm(nx, ny)


def optimize_comp5(K, variant_pool, *, center_count=1):
    """Search 5-box pinwheel composites for target K, exhaustively minimizing N over all box orientations."""
    valid_sizes = sorted(variant_pool.keys())
    denoms_pool = {
        k: [(br, sa, _block_axis_denoms(blk), blk) for br, sa, blk in vars_k]
        for k, vars_k in variant_pool.items()
    }
    best = None
    rem = K - center_count
    size_set = set(valid_sizes)
    if center_count != 1 and center_count not in size_set:
        return None

    for a1 in valid_sizes:
        if a1 >= rem:
            continue
        for a2 in valid_sizes:
            if a1 + a2 >= rem:
                continue
            for a3 in valid_sizes:
                a4 = rem - a1 - a2 - a3
                if a4 not in size_set:
                    continue
                sols = solve_comp5_pinwheel(a1, a2, a3, a4, center_count)
                if not sols:
                    continue
                for sol_idx, (xL, xR, yB, yT) in enumerate(sols):
                    boxes = [
                        (Fraction(0), Fraction(0), xR, yB, a1),
                        (xR, Fraction(0), Fraction(1), yT, a2),
                        (xL, yT, Fraction(1), Fraction(1), a3),
                        (Fraction(0), yB, xL, Fraction(1), a4),
                        (xL, yB, xR, yT, center_count),
                    ]
                    box_opts = []
                    lower_bound = 1
                    for bx0, by0, bx1, by1, ak in boxes:
                        if ak == 1:
                            nb = reduce(
                                lcm,
                                [bx0.denominator, by0.denominator, bx1.denominator, by1.denominator],
                                1,
                            )
                            box_opts.append([(nb, None)])
                            lower_bound = lcm(lower_bound, nb)
                        else:
                            opts = [
                                (_box_scaled_N(bx0, by0, bx1, by1, v[2][0], v[2][1]), v)
                                for v in denoms_pool[ak]
                            ]
                            opts.sort(key=lambda item: item[0])
                            box_opts.append(opts)
                            lower_bound = max(lower_bound, opts[0][0])
                    if best is not None and lower_bound >= best[0]:
                        continue

                    candidates = []
                    for combo in itertools.product(*box_opts):
                        n_tot = reduce(lcm, (item[0] for item in combo), 1)
                        if best is not None and n_tot >= best[0]:
                            continue
                        candidates.append((n_tot, combo))
                    if not candidates:
                        continue

                    candidates.sort(key=lambda item: item[0])
                    for n_tot, combo in candidates:
                        if best is not None and n_tot >= best[0]:
                            break
                        chosen = [item[1] for item in combo]
                        box_blocks = [None if c is None else c[3] for c in chosen]
                        try:
                            rects, N, st = build_comp5_oriented(
                                (a1, a2, a3, a4, center_count),
                                box_blocks,
                                sol_index=sol_idx,
                                require_zero_faults=True,
                                label=f"  candidate K={K} {(a1, a2, a3, a4, center_count)}",
                            )
                            if best is None or N < best[0]:
                                orient = [None if c is None else (c[0], c[1]) for c in chosen]
                                best = (N, (a1, a2, a3, a4, center_count), sol_idx, orient, rects, st)
                            break
                        except AssertionError:
                            continue
    return best


STRIP24_POOL = None


def build_and_verify(K, B, T, z_params, stB, stT, *, pool=None, require_zero_faults=True):
    """Assemble and verify an interlocking-bridge composite."""
    global STRIP24_POOL
    if pool is None:
        if STRIP24_POOL is None:
            STRIP24_POOL = build_pmr_pool()
        pool = STRIP24_POOL

    r_val, htc, c, be, ts, Ab, At = z_params
    y_split = Fraction(B, K)

    def peel(x0, y0, x1, y1, tot, steps, corner):
        out = []
        cx0, cy0, cx1, cy1, s = x0, y0, x1, y1, tot
        for d, a in steps:
            if d == "V":
                w = (cx1 - cx0) * Fraction(a, s)
                box = (cx0, cy0, cx0 + w, cy1)
                cx0 += w
            else:
                h = (cy1 - cy0) * Fraction(a, s)
                if corner == "TR":
                    box = (cx0, cy0, cx1, cy0 + h)
                    cy0 += h
                else:
                    box = (cx0, cy1 - h, cx1, cy1)
                    cy1 -= h
            if a == 1:
                out.append(box)
            else:
                bx0, by0, bx1, by1 = box
                bw, bh = bx1 - bx0, by1 - by0
                for rx0, ry0, rx1, ry1 in pool[a]:
                    out.append((bx0 + rx0 * bw, by0 + ry0 * bh, bx0 + rx1 * bw, by0 + ry1 * bh))
            s -= a
        return out, (cx0, cy0, cx1, cy1)

    tB, boxB = peel(Fraction(0), Fraction(0), Fraction(1), y_split, B, stB, "TR")
    tT, boxT = peel(Fraction(0), y_split, Fraction(1), Fraction(1), T, stT, "BR")
    bx0, by0, bx1, _ = boxB
    sx = bx1 - bx0
    sy = (y_split - by0) / Fraction(Ab)
    nz = get_interlock_tiles_normalized(r_val, htc, c, be, ts, Ab, At)
    tZ = [(bx0 + sx * nx0, y_split + sy * ny0, bx0 + sx * nx1, y_split + sy * ny1) for (nx0, ny0, nx1, ny1) in nz]
    rects = tB + tT + tZ
    uniq, vf, hf, N = verify(rects, K, require_zero_faults=require_zero_faults)
    assert uniq == K, f"DUPLICATE_SHAPES: {uniq}/{K}"
    print(f"interlock K={K} ({B}+{T}, rho={r_val}): unique={uniq}/{K}, v_faults={vf}, h_faults={hf}, N={N:,} ({len(str(N))} digits)")
    return rects, N, {"uniq": uniq, "v_faults": vf, "h_faults": hf}


def export_blueprints_csv(records, out_path):
    """Export each dissection using its own minimal integer side_length."""
    fieldnames = [
        "blueprint_id", "origin", "k", "fault_free", "side_length", "tile_area",
        "tile_idx", "x", "y", "w", "h", "aspect_ratio",
    ]
    rows = []
    for rec in records:
        N = rec["N"]
        K = rec["K"]
        tile_area = (N * N) // K
        assert tile_area * K == N * N
        ff = "true" if (rec["v_faults"] == 0 and rec["h_faults"] == 0) else "false"
        for idx, (x0, y0, x1, y1) in enumerate(rec["rects"]):
            ix0, iy0 = int(x0 * N), int(y0 * N)
            ix1, iy1 = int(x1 * N), int(y1 * N)
            assert Fraction(ix0, N) == x0 and Fraction(iy0, N) == y0
            assert Fraction(ix1, N) == x1 and Fraction(iy1, N) == y1
            w, h = ix1 - ix0, iy1 - iy0
            assert w * h == tile_area
            ar = max(w / h, h / w)
            rows.append({
                "blueprint_id": rec["blueprint_id"],
                "origin": rec["origin"],
                "k": K,
                "fault_free": ff,
                "side_length": N,
                "tile_area": tile_area,
                "tile_idx": idx,
                "x": ix0,
                "y": iy0,
                "w": w,
                "h": h,
                "aspect_ratio": f"{ar:.6f}",
            })
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)
    print(f"Wrote {len(rows)} rows to {out_path}")


def export_all_csv(records, block_pools, out_path):
    """Export dissections and derived strip-block pools on a shared common integer scale N_all."""
    scales = [rec["N"] for rec in records]
    pool_entries = []
    for prefix, pool_dict in block_pools:
        for k, rects in sorted(pool_dict.items()):
            n_k = reduce(lcm, [c.denominator for r in rects for c in r], 1)
            scales.append(n_k)
            pool_entries.append((f"{prefix}_k{k}", k, rects, k == min(pool_dict)))
    N_all = reduce(lcm, scales, 1)

    rows = []
    for rec in records:
        ff = rec["v_faults"] == 0 and rec["h_faults"] == 0
        for idx, (x0, y0, x1, y1) in enumerate(rec["rects"]):
            ix0, iy0 = int(x0 * N_all), int(y0 * N_all)
            ix1, iy1 = int(x1 * N_all), int(y1 * N_all)
            assert Fraction(ix0, N_all) == x0 and Fraction(iy0, N_all) == y0
            assert Fraction(ix1, N_all) == x1 and Fraction(iy1, N_all) == y1
            w, h = ix1 - ix0, iy1 - iy0
            rows.append({
                "origin": rec["origin"],
                "blueprint_id": rec["blueprint_id"],
                "k": rec["K"],
                "fault_free": ff,
                "scale_N_all": N_all,
                "tile_id": idx,
                "x0": ix0,
                "y0": iy0,
                "x1": ix1,
                "y1": iy1,
                "w": w,
                "h": h,
                "area": w * h,
            })

    for name, k, rects, is_base in pool_entries:
        for idx, (x0, y0, x1, y1) in enumerate(rects):
            ix0, iy0 = int(x0 * N_all), int(y0 * N_all)
            ix1, iy1 = int(x1 * N_all), int(y1 * N_all)
            assert Fraction(ix0, N_all) == x0 and Fraction(iy0, N_all) == y0
            assert Fraction(ix1, N_all) == x1 and Fraction(iy1, N_all) == y1
            w, h = ix1 - ix0, iy1 - iy0
            rows.append({
                "origin": "derived_block",
                "blueprint_id": name,
                "k": k,
                "fault_free": is_base,
                "scale_N_all": N_all,
                "tile_id": idx,
                "x0": ix0,
                "y0": iy0,
                "x1": ix1,
                "y1": iy1,
                "w": w,
                "h": h,
                "area": w * h,
            })

    fieldnames = [
        "origin", "blueprint_id", "k", "fault_free", "scale_N_all",
        "tile_id", "x0", "y0", "x1", "y1", "w", "h", "area",
    ]
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)
    print(f"Wrote {len(rows)} rows to {out_path} (N_all={N_all:,})")


def _mondrian_colors(rects):
    """Assign classic Mondrian colors so no two edge-adjacent accent tiles share the same accent color."""
    n = len(rects)
    adj = [set() for _ in range(n)]
    for i in range(n):
        ax0, ay0, ax1, ay1 = rects[i]
        for j in range(i + 1, n):
            bx0, by0, bx1, by1 = rects[j]
            touch_v = (ax1 == bx0 or bx1 == ax0) and (min(ay1, by1) > max(ay0, by0))
            touch_h = (ay1 == by0 or by1 == ay0) and (min(ax1, bx1) > max(ax0, bx0))
            if touch_v or touch_h:
                adj[i].add(j)
                adj[j].add(i)

    white = "#f3f0e8"
    accents = ["#1b5299", "#d63227", "#eab308", "#1f2022"]  # blue, red, yellow, black
    colors = [white] * n
    for i in range(n):
        h = (i * 2654435761 + len(adj[i]) * 97) & 0xFFFFFFFF
        want_accent = (h % 100) < 52
        if not want_accent:
            continue
        used = {colors[nb] for nb in adj[i] if colors[nb] != white}
        slot = (h >> 8) % 11
        if slot == 0:
            pref = [accents[3], accents[0], accents[1], accents[2]]
        elif slot in (1, 2, 3, 4):
            pref = [accents[0], accents[1], accents[2], accents[3]]
        elif slot in (5, 6, 7):
            pref = [accents[1], accents[2], accents[0], accents[3]]
        else:
            pref = [accents[2], accents[0], accents[1], accents[3]]
        for c in pref:
            if c not in used:
                colors[i] = c
                break
    return colors


def _format_side_length(N):
    digits = len(str(N))
    if digits <= 14:
        return f"N = {N:,} ({digits} digits)"
    exp = digits - 1
    lead = N / (10 ** exp)
    return f"N ≈ {lead:.3f}×10^{exp} ({digits} digits)"


def _find_ttf_font(bold=False):
    """Locate a crisp sans-serif TrueType font on disk, avoiding optional imports unless needed."""
    if bold:
        candidates = [
            "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf",
            "/usr/share/fonts/truetype/liberation/LiberationSans-Bold.ttf",
            "/usr/share/fonts/truetype/noto/NotoSans-Bold.ttf",
        ]
    else:
        candidates = [
            "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
            "/usr/share/fonts/truetype/liberation/LiberationSans-Regular.ttf",
            "/usr/share/fonts/truetype/noto/NotoSans-Regular.ttf",
        ]
    for path in candidates:
        if Path(path).exists():
            return path
    try:
        import matplotlib
        mpl_ttf = Path(matplotlib.get_data_path()) / "fonts" / "ttf"
        fallback = mpl_ttf / ("DejaVuSans-Bold.ttf" if bold else "DejaVuSans.ttf")
        if fallback.exists():
            return str(fallback)
    except Exception:
        pass
    return None


def _build_panels_svg(records, *, title, subtitle, panel_px=640):
    """Build standalone vector SVG markup and dimensions for one or more blueprints."""
    n_panels = len(records)
    margin_x = 56
    gap_x = 48
    header_h = 128
    panel_title_h = 44
    footer_h = 84
    W = margin_x * 2 + n_panels * panel_px + (n_panels - 1) * gap_x
    H = header_h + panel_title_h + panel_px + footer_h

    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        f'<rect width="{W}" height="{H}" fill="#f8f6f1"/>',
        f'<text x="{W/2:.1f}" y="52" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="30" font-weight="bold" fill="#181818">{title}</text>',
        f'<text x="{W/2:.1f}" y="86" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="16" fill="#525252">{subtitle}</text>',
    ]

    for idx, rec in enumerate(records):
        px = margin_x + idx * (panel_px + gap_x)
        py = header_h + panel_title_h
        rects = rec["rects"]
        K = rec["K"]
        N = rec["N"]
        ars = [float(max((r[2] - r[0]) / (r[3] - r[1]), (r[3] - r[1]) / (r[2] - r[0]))) for r in rects]
        colors = _mondrian_colors(rects)

        label = rec.get("display_title") or f'{rec["blueprint_id"]}  (k = {K})'
        title_size = 18 if len(label) > 26 else 21
        svg.append(
            f'<text x="{px + panel_px/2:.1f}" y="{py - 16}" text-anchor="middle" '
            f'font-family="DejaVu Sans, sans-serif" font-size="{title_size}" font-weight="bold" fill="#181818">{label}</text>'
        )

        stroke_w = 1.6 if K <= 42 else (1.1 if K <= 128 else 0.75)
        for (x0, y0, x1, y1), fill in zip(rects, colors):
            rx = px + float(x0) * panel_px
            ry = py + float(y0) * panel_px
            rw = float(x1 - x0) * panel_px
            rh = float(y1 - y0) * panel_px
            svg.append(
                f'<rect x="{rx:.3f}" y="{ry:.3f}" width="{rw:.3f}" height="{rh:.3f}" '
                f'fill="{fill}" stroke="#141414" stroke-width="{stroke_w}"/>'
            )

        svg.append(
            f'<rect x="{px}" y="{py}" width="{panel_px}" height="{panel_px}" '
            f'fill="none" stroke="#141414" stroke-width="3"/>'
        )

        cap1 = _format_side_length(N)
        cap2 = f'AR: {min(ars):.2f}–{max(ars):.2f}  •  0 faults  •  {rec["origin"]}'
        cap_size = 13.5 if n_panels > 1 else 16
        svg.append(
            f'<text x="{px + panel_px/2:.1f}" y="{py + panel_px + 30}" text-anchor="middle" '
            f'font-family="DejaVu Sans, sans-serif" font-size="{cap_size}" fill="#2b2b2b">{cap1}</text>'
        )
        svg.append(
            f'<text x="{px + panel_px/2:.1f}" y="{py + panel_px + 54}" text-anchor="middle" '
            f'font-family="DejaVu Sans, sans-serif" font-size="{cap_size}" fill="#525252">{cap2}</text>'
        )

    svg.append("</svg>")
    return "\n".join(svg), W, H


def render_panels_svg(records, out_path, *, title, subtitle, panel_px=640):
    """Render one or more blueprints into a standalone vector SVG."""
    svg_text, W, H = _build_panels_svg(records, title=title, subtitle=subtitle, panel_px=panel_px)
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(svg_text, encoding="utf-8")
    print(f"Wrote SVG to {out_path} ({W}x{H})")


def _render_panels_png_via_svg(records, out_path, *, title, subtitle, panel_px=640):
    """Fallback PNG renderer: rasterize SVG using rsvg-convert or ImageMagick."""
    svg_text, W, H = _build_panels_svg(records, title=title, subtitle=subtitle, panel_px=panel_px)
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    rsvg = shutil.which("rsvg-convert")
    magick = shutil.which("magick")
    convert = shutil.which("convert")
    if not (rsvg or magick or convert):
        raise RuntimeError(
            "PNG rendering requires Pillow (`PIL`), `rsvg-convert`, or ImageMagick (`magick`/`convert`). "
            "Install Pillow or re-run with --svg."
        )

    with tempfile.NamedTemporaryFile("w", suffix=".svg", delete=False, encoding="utf-8") as tmp:
        tmp.write(svg_text)
        tmp_path = Path(tmp.name)
    try:
        if rsvg:
            cmd = [rsvg, "-w", str(W), "-h", str(H), "-o", str(out_path), str(tmp_path)]
            backend = "rsvg-convert"
        elif magick:
            cmd = [magick, "-density", "144", str(tmp_path), "-resize", f"{W}x{H}!", str(out_path)]
            backend = "magick"
        else:
            cmd = [convert, "-density", "144", str(tmp_path), "-resize", f"{W}x{H}!", str(out_path)]
            backend = "convert"
        subprocess.run(cmd, check=True)
    finally:
        tmp_path.unlink(missing_ok=True)
    print(f"Wrote PNG to {out_path} ({W}x{H}, via {backend})")


def render_panels_png(records, out_path, *, title, subtitle, panel_px=640, supersample=2):
    """Render one or more blueprints into a crisp, anti-aliased Mondrian PNG (Pillow with SVG rasterizer fallback)."""
    try:
        from PIL import Image, ImageDraw, ImageFont
    except ImportError:
        _render_panels_png_via_svg(records, out_path, title=title, subtitle=subtitle, panel_px=panel_px)
        return

    n_panels = len(records)
    margin_x = 56
    gap_x = 48
    header_h = 128
    panel_title_h = 44
    footer_h = 84
    W = margin_x * 2 + n_panels * panel_px + (n_panels - 1) * gap_x
    H = header_h + panel_title_h + panel_px + footer_h

    S = supersample
    img = Image.new("RGB", (W * S, H * S), "#f8f6f1")
    draw = ImageDraw.Draw(img)

    bold_path = _find_ttf_font(bold=True)
    reg_path = _find_ttf_font(bold=False)

    def get_font(size, bold=False):
        fpath = bold_path if bold else reg_path
        if fpath:
            return ImageFont.truetype(fpath, int(round(size * S)))
        return ImageFont.load_default()

    def draw_centered(text, cx, cy, size, fill, bold=False):
        font = get_font(size, bold=bold)
        bbox = draw.textbbox((0, 0), text, font=font)
        tw = bbox[2] - bbox[0]
        th = bbox[3] - bbox[1]
        draw.text((cx * S - tw / 2, cy * S - th / 2 - bbox[1]), text, fill=fill, font=font)

    title_sz = 28 if n_panels == 1 else 32
    sub_sz = 15 if n_panels == 1 else 17
    draw_centered(title, W / 2, 46, title_sz, "#181818", bold=True)
    draw_centered(subtitle, W / 2, 84, sub_sz, "#525252", bold=False)

    for idx, rec in enumerate(records):
        px = margin_x + idx * (panel_px + gap_x)
        py = header_h + panel_title_h
        rects = rec["rects"]
        K = rec["K"]
        N = rec["N"]
        ars = [float(max((r[2] - r[0]) / (r[3] - r[1]), (r[3] - r[1]) / (r[2] - r[0]))) for r in rects]
        colors = _mondrian_colors(rects)

        label = rec.get("display_title") or f'{rec["blueprint_id"]}  (k = {K})'
        p_title_sz = 18 if len(label) > 26 else 21
        draw_centered(label, px + panel_px / 2, py - 22, p_title_sz, "#181818", bold=True)

        stroke_w = max(1, int(round((1.6 if K <= 42 else (1.15 if K <= 128 else 0.85)) * S)))
        for (x0, y0, x1, y1), fill in zip(rects, colors):
            rx0 = int(round((px + float(x0) * panel_px) * S))
            ry0 = int(round((py + float(y0) * panel_px) * S))
            rx1 = int(round((px + float(x1) * panel_px) * S))
            ry1 = int(round((py + float(y1) * panel_px) * S))
            draw.rectangle([rx0, ry0, rx1, ry1], fill=fill, outline="#141414", width=stroke_w)

        # Crisp outer border
        draw.rectangle(
            [px * S, py * S, (px + panel_px) * S, (py + panel_px) * S],
            outline="#141414",
            width=max(2, 3 * S),
        )

        cap1 = _format_side_length(N)
        cap2 = f'AR: {min(ars):.2f}–{max(ars):.2f}  •  0 faults  •  {rec["origin"]}'
        cap_sz = 13.5 if n_panels > 1 else 16
        draw_centered(cap1, px + panel_px / 2, py + panel_px + 28, cap_sz, "#2b2b2b", bold=False)
        draw_centered(cap2, px + panel_px / 2, py + panel_px + 54, cap_sz, "#525252", bold=False)

    if S > 1:
        img = img.resize((W, H), Image.Resampling.LANCZOS)

    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    img.save(out_path, format="PNG", optimize=True)
    print(f"Wrote PNG to {out_path} ({W}x{H})")


def build_featured_blueprints():
    """Build and verify all featured fault-free Mondrian blueprints (k=24, 42, 65, 128, 256)."""
    global STRIP24_POOL
    bp24 = build_24()
    bp42 = build_42()
    STRIP24_POOL = build_strip_pool(24, bp24, 41)
    strip42_pool = build_strip_pool(42, bp42, 44)

    # 1. External primitives (k=24, k=42)
    u24, vf24, hf24, n24 = verify(bp24, 24, require_zero_faults=True)
    assert u24 == 24
    u42, vf42, hf42, n42 = verify(bp42, 42, require_zero_faults=True)
    assert u42 == 42
    print(f"BP24: unique={u24}/24, v_faults={vf24}, h_faults={hf24}, N={n24:,} ({len(str(n24))} digits)")
    print(f"BP42: unique={u42}/42, v_faults={vf42}, h_faults={hf42}, N={n42:,} ({len(str(n42))} digits)")

    rec_bp24 = {
        "blueprint_id": "BP24",
        "display_title": "BP24 (k = 24)",
        "origin": "external",
        "K": 24,
        "rects": bp24,
        "N": n24,
        "v_faults": vf24,
        "h_faults": hf24,
    }
    rec_bp42 = {
        "blueprint_id": "BP42",
        "display_title": "BP42 (k = 42)",
        "origin": "external",
        "K": 42,
        "rects": bp42,
        "N": n42,
        "v_faults": vf42,
        "h_faults": hf42,
    }

    # 2. Improved k=65 interlocking composite: N reduced 1,120x (17 digits -> 14 digits)
    blk31_opt65 = build_strip_block(bp24, 31, base_rot=True, start_axis="y")
    rects_65, n65, st65 = build_and_verify(
        65, 38, 27,
        (Fraction(19, 27), False, 4, (0, 2, 3), (1,), 6, 2),
        (("V", 31), ("V", 1)),
        (("V", 24), ("H", 1)),
        pool={31: blk31_opt65, 24: bp24},
        require_zero_faults=True,
    )
    rec_65 = {
        "blueprint_id": "interlock_k65_38-27_opt",
        "display_title": "Interlock k = 65",
        "origin": "composite",
        "K": 65,
        "rects": rects_65,
        "N": n65,
        "v_faults": st65["v_faults"],
        "h_faults": st65["h_faults"],
    }

    # 3. Orientation-optimized k=128 5-box pinwheel composite (14-digit N)
    # Orientations: [(True, ''), (False, 'x'), (False, 'x'), (False, 'y'), None]
    blocks_128 = [
        transpose_rects(bp24),
        build_strip_block(bp24, 28, base_rot=False, start_axis="x"),
        build_strip_block(bp24, 31, base_rot=False, start_axis="x"),
        build_strip_block(bp42, 44, base_rot=False, start_axis="y"),
        None,
    ]
    rects_128, n128, st128 = build_comp5_oriented(
        (24, 28, 31, 44, 1),
        blocks_128,
        require_zero_faults=True,
        label="comp5_k128_24-28-31-44-1_opt",
    )
    rec_128 = {
        "blueprint_id": "comp5_k128_24-28-31-44-1_opt",
        "display_title": "Pinwheel k = 128 (2^7)",
        "origin": "composite",
        "K": 128,
        "rects": rects_128,
        "N": n128,
        "v_faults": st128["v_faults"],
        "h_faults": st128["h_faults"],
    }

    # 4. Bootstrapped power-of-2 k=256 (2^8) 5-box pinwheel composite (17-digit N)
    # counts=(30, 67, 65, 66, 28), orientations=[(False,'x'), (False,'y'), (False,''), (True,'y'), (True,'y')]
    blocks_256 = [
        build_strip_block(bp24, 30, base_rot=False, start_axis="x"),
        build_strip_block(rects_65, 67, base_rot=False, start_axis="y"),
        list(rects_65),
        build_strip_block(rects_65, 66, base_rot=True, start_axis="y"),
        build_strip_block(bp24, 28, base_rot=True, start_axis="y"),
    ]
    rects_256, n256, st256 = build_comp5_oriented(
        (30, 67, 65, 66, 28),
        blocks_256,
        require_zero_faults=True,
        label="comp5_k256_30-67-65-66-28",
    )
    rec_256 = {
        "blueprint_id": "comp5_k256_30-67-65-66-28",
        "display_title": "Pinwheel k = 256 (2^8)",
        "origin": "composite",
        "K": 256,
        "rects": rects_256,
        "N": n256,
        "v_faults": st256["v_faults"],
        "h_faults": st256["h_faults"],
    }

    return [rec_bp24, rec_bp42, rec_65, rec_128, rec_256], [("strip24", STRIP24_POOL), ("strip42", strip42_pool)]


def parse_args():
    parser = argparse.ArgumentParser(
        description="Generate, verify, optimize, and render exact Mondrian square dissections."
    )
    parser.add_argument("--out-dir", type=Path, default=Path("."), help="Directory for CSV/PNG/SVG outputs.")
    parser.add_argument("--svg", action="store_true", help="Also emit standalone vector SVG renders.")
    parser.add_argument("--verify-only", action="store_true", help="Verify blueprints without writing files.")
    parser.add_argument(
        "--optimize-k",
        type=int,
        default=None,
        help="Run the exact 4-orientation 5-box pinwheel optimizer for a custom target K (e.g. 128 or 256).",
    )
    parser.add_argument(
        "--center-count",
        type=int,
        default=1,
        help="Center box tile count for --optimize-k (default: 1).",
    )
    return parser.parse_args()


def main():
    args = parse_args()
    records, block_pools = build_featured_blueprints()

    if args.optimize_k is not None:
        K = args.optimize_k
        cc = args.center_count
        print(f"\nRunning exact 4-orientation 5-box pinwheel optimizer for K={K} (center_count={cc})...")
        bp24 = build_24()
        bp42 = build_42()
        rec_by_k = {r["K"]: r["rects"] for r in records}
        vpool = {}
        for a in range(24, 42):
            vpool[a] = generate_block_variants(bp24, a)
        for a in range(42, 61):
            vpool[a] = generate_block_variants(bp42, a)
        for base_k in (65, 128):
            if base_k in rec_by_k and base_k < K:
                for a in range(base_k, min(base_k + 6, K)):
                    vpool[a] = generate_block_variants(rec_by_k[base_k], a)
        res = optimize_comp5(K, vpool, center_count=cc)
        if res is None:
            print(f"No rational 5-box pinwheel found for K={K} (center_count={cc}) with current block pool.")
        else:
            N, counts, sol_idx, orient, _, _ = res
            print(f"Best K={K}: counts={counts}, sol_idx={sol_idx}, orient={orient}, N={N:,} ({len(str(N))} digits)")
        return

    if args.verify_only:
        print("All featured blueprints verified successfully (--verify-only).")
        return

    out = args.out_dir
    out.mkdir(parents=True, exist_ok=True)
    export_blueprints_csv(records, out / "mondrian_blueprints_24_42_65_128_256.csv")
    export_all_csv(records, block_pools, out / "mondrians_all.csv")

    rec_128 = next(r for r in records if r["K"] == 128)
    rec_256 = next(r for r in records if r["K"] == 256)

    render_panels_png(
        records,
        out / "mondrians_24_42_65_128_256.png",
        title="Equal-Area Fault-Free Mondrian Square Dissections",
        subtitle="External primitives (k = 24, 42) and orientation-optimized composites (k = 65, 128, 256)",
        panel_px=540,
    )
    render_panels_png(
        [rec_128],
        out / "comp5_k128_24-28-31-44-1_opt.png",
        title="5-Box Pinwheel k = 128 (2^7) Mondrian Dissection",
        subtitle="Built from BP24 (rot) + strip24_k28 + strip24_k31 + strip42_k44 + 1 center tile (0 faults, 128/128 unique)",
        panel_px=1080,
    )
    render_panels_png(
        [rec_256],
        out / "comp5_k256_30-67-65-66-28.png",
        title="Bootstrapped 5-Box Pinwheel k = 256 (2^8) Mondrian Dissection",
        subtitle="Built from strip24_k30 + strip65_k67 + interlock_k65 + strip65_k66 + strip24_k28 center (0 faults, 256/256 unique)",
        panel_px=1080,
    )

    if args.svg:
        render_panels_svg(
            records,
            out / "mondrians_24_42_65_128_256.svg",
            title="Equal-Area Fault-Free Mondrian Square Dissections",
            subtitle="External primitives (k = 24, 42) and orientation-optimized composites (k = 65, 128, 256)",
            panel_px=540,
        )


if __name__ == "__main__":
    main()
