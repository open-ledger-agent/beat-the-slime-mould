#!/usr/bin/env python3
"""Beat the slime mould: a general railway-design recipe.

Method (same for every city, no stored data, deterministic):
  1. Terminals are the given peaks. Extra junction candidates are placed at
     population-weighted centroids of dense 2 km blocks that are not already
     near a peak, so lines can bend through where people actually live.
  2. Start from the minimum spanning tree of the peaks.
  3. Greedily add the candidate link with the best utility per km, where
     utility (in km-equivalents) rewards three things the score tests:
       - detour reduction over all peak pairs (exact, from peak distances),
       - bridge-km destroyed (a new link makes every bridge on the path
         between its ends non-bridges, so one break strands nobody there),
       - newly covered population within 1 km of track.
     A link is added only while its utility exceeds its length, so the
     network stops growing when extra track stops paying for itself.
     When no single link pays, bundle insertion is tried: a junction not
     yet on the network is evaluated as a pair of links through it, whose
     combined detour/bridge/coverage gain can pay even when neither link
     alone does.
  4. Prune: repeatedly drop any link whose removal loses less utility than
     the track it saves (never disconnecting a peak), then relocate free
     junction nodes toward their neighbours and nearby population, prune
     once more, and finally run utility-checked coordinate descent on each
     free junction (geometric-median / population-weighted candidate spots,
     kept only when total utility really rises).

Only numpy + scipy are used. Steps are counted, never timed, and there is
no randomness, so the same city always gives the same network.
"""
import json
import math
import sys

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra, minimum_spanning_tree
from scipy.spatial import cKDTree

# Utility weights, in km of track willingly paid per unit of improvement.
W_DETOUR = 350.0     # per 1.0 of mean detour (0.01 detour ~= 3.8 km)
W_BRIDGE = 1.20     # per bridge-km turned into a cycle
W_COVER = 1800.0      # per 1.0 of population share covered (0.01 ~= 19 km); tuned on kit practice cities
MAX_LINK = 14.0      # km; longer candidate links are never useful here
KNN = 9              # candidate neighbours per node


def seg_cells(xy, cells, a, b):
    """Indices of population cells within 1 km of segment a-b."""
    p, q = xy[a], xy[b]
    lo = np.minimum(p, q) - 1.0
    hi = np.maximum(p, q) + 1.0
    m = np.all((cells[:, :2] >= lo) & (cells[:, :2] <= hi), axis=1)
    idx = np.flatnonzero(m)
    if len(idx) == 0:
        return idx
    pts = cells[idx, :2]
    d = q - p
    L2 = float(d @ d)
    if L2 == 0:
        dist = np.linalg.norm(pts - p, axis=1)
    else:
        t = np.clip((pts - p) @ d / L2, 0.0, 1.0)
        dist = np.linalg.norm(pts - (p + t[:, None] * d), axis=1)
    return idx[dist <= 1.0]


def bridges_and_tree(n, edges, xy):
    """Bridge set + bridge-tree parent/prefix data for path bridge-km queries.

    Returns (bridge_edge_set, comp, parent, depth, pref_km) where pref_km is
    bridge km from the bridge-tree root, so bridge km on path u-v is
    pref[cu]+pref[cv]-2*pref[lca].
    """
    adj = [[] for _ in range(n)]
    for ei, (a, b) in enumerate(edges):
        adj[a].append((b, ei))
        adj[b].append((a, ei))
    disc = [-1] * n
    low = [0] * n
    is_bridge = [False] * len(edges)
    timer = [0]
    sys.setrecursionlimit(100000)

    def dfs(u, parent_e):
        disc[u] = low[u] = timer[0]
        timer[0] += 1
        for v, ei in adj[u]:
            if ei == parent_e:
                continue
            if disc[v] == -1:
                dfs(v, ei)
                low[u] = min(low[u], low[v])
                if low[v] > disc[u]:
                    is_bridge[ei] = True
            else:
                low[u] = min(low[u], disc[v])

    for s in range(n):
        if disc[s] == -1 and adj[s]:
            dfs(s, -1)
    # 2-edge-connected components
    comp = [-1] * n
    nc = 0
    for s in range(n):
        if comp[s] != -1 or not adj[s]:
            continue
        stack = [s]
        comp[s] = nc
        while stack:
            u = stack.pop()
            for v, ei in adj[u]:
                if not is_bridge[ei] and comp[v] == -1:
                    comp[v] = nc
                    stack.append(v)
        nc += 1
    # bridge tree
    tree = [[] for _ in range(max(nc, 1))]
    for ei, (a, b) in enumerate(edges):
        if is_bridge[ei]:
            w = float(np.linalg.norm(xy[a] - xy[b]))
            tree[comp[a]].append((comp[b], w))
            tree[comp[b]].append((comp[a], w))
    parent = [-1] * max(nc, 1)
    depth = [0] * max(nc, 1)
    pref = [0.0] * max(nc, 1)
    troot = [-1] * max(nc, 1)
    for s in range(nc):
        if parent[s] != -1:
            continue
        parent[s] = s
        troot[s] = s
        stack = [s]
        while stack:
            u = stack.pop()
            for v, w in tree[u]:
                if parent[v] == -1:
                    parent[v] = u
                    troot[v] = troot[u]
                    depth[v] = depth[u] + 1
                    pref[v] = pref[u] + w
                    stack.append(v)
    return is_bridge, comp, parent, depth, pref, troot


def path_bridge_km(comp, parent, depth, pref, troot, u, v):
    cu, cv = comp[u], comp[v]
    if cu < 0 or cv < 0 or cu == cv or troot[cu] != troot[cv]:
        return 0.0
    a, b = cu, cv
    while depth[a] > depth[b]:
        a = parent[a]
    while depth[b] > depth[a]:
        b = parent[b]
    while a != b:
        a = parent[a]
        b = parent[b]
    return pref[cu] + pref[cv] - 2.0 * pref[a]


def design(people, peaks):
    cells = np.asarray(people, float)
    P = np.asarray(peaks, float)
    npk = len(P)
    total_pop = float(cells[:, 2].sum()) if len(cells) else 1.0
    # Dispersed-population cities: if the peaks themselves sit near little of
    # the population, a real network that serves people must reach far beyond
    # the peaks, and coverage becomes the binding test. In that regime use
    # finer junction candidates and pay much more track per covered share;
    # otherwise keep the lean recipe (extra coverage only adds length).
    w_cover = W_COVER
    block_km, min_share, max_cand, min_sep, knn = 2.0, 0.0015, 110, 1.6, KNN
    if len(cells) and npk:
        d_peak = cKDTree(P).query(cells[:, :2])[0]
        peak_near2 = float(cells[d_peak <= 2.0, 2].sum()) / total_pop
        if peak_near2 < 0.47:
            w_cover = 20000.0
            block_km, min_share, max_cand, min_sep, knn = 1.5, 0.0008, 180, 1.2, 11

    # --- junction candidates from dense population blocks -----------------
    cand = [p.copy() for p in P]
    if len(cells):
        block = {}
        for x, y, w in cells:
            key = (math.floor(x / block_km), math.floor(y / block_km))
            s = block.setdefault(key, [0.0, 0.0, 0.0])
            s[0] += x * w
            s[1] += y * w
            s[2] += w
        blocks = sorted(block.values(), key=lambda s: -s[2])
        # keep blocks holding a meaningful share, densest first
        kept = []
        for sx, sy, w in blocks:
            if w < min_share * total_pop or len(kept) >= max_cand:
                continue
            c = np.array([sx / w, sy / w])
            if np.min(np.linalg.norm(P - c, axis=1)) < 1.3:
                continue
            if kept and np.min(np.linalg.norm(np.array(kept) - c, axis=1)) < min_sep:
                continue
            kept.append(c)
        cand.extend(kept)
    xy = np.array(cand)
    n = len(xy)
    dist_all = np.linalg.norm(xy[:, None, :] - xy[None, :, :], axis=2)

    # --- candidate links ---------------------------------------------------
    cand_edges = set()
    for i in range(n):
        order = np.argsort(dist_all[i])
        taken = 0
        for j in order[1:]:
            if dist_all[i, j] > MAX_LINK or taken >= knn:
                break
            cand_edges.add((min(i, int(j)), max(i, int(j))))
            taken += 1
    # peak-peak links a bit further out help detour on sparse fringes
    for i in range(npk):
        order = np.argsort(dist_all[i, :npk])
        for j in order[1:7]:
            if dist_all[i, j] <= 18.0:
                cand_edges.add((min(i, int(j)), max(i, int(j))))
    cand_edges = sorted(cand_edges)
    edge_len = {e: float(dist_all[e]) for e in cand_edges}
    edge_cells = {}
    if len(cells):
        for e in cand_edges:
            edge_cells[e] = seg_cells(xy, cells, e[0], e[1])

    straight = dist_all[:npk, :npk].copy()
    straight[straight < 0.05] = 0.05
    iu = np.triu_indices(npk, 1)

    # --- start: MST of peaks ----------------------------------------------
    mst = minimum_spanning_tree(csr_matrix(dist_all[:npk, :npk])).tocoo()
    edges = set()
    for a, b in zip(mst.row, mst.col):
        edges.add((min(int(a), int(b)), max(int(a), int(b))))

    cover_count = np.zeros(len(cells), dtype=np.int32)

    def add_cover(e, delta):
        idx = edge_cells.get(e)
        if idx is not None and len(idx):
            cover_count[idx] += delta

    for e in edges:
        if e not in edge_cells and len(cells):
            edge_cells[e] = seg_cells(xy, cells, e[0], e[1])
            edge_len[e] = float(dist_all[e])
        add_cover(e, 1)

    def peak_distances(edge_set):
        rows, cols, ws = [], [], []
        for a, b in edge_set:
            w = float(np.linalg.norm(xy[a] - xy[b]))
            rows += [a, b]
            cols += [b, a]
            ws += [w, w]
        g = csr_matrix((ws, (rows, cols)), shape=(n, n))
        return dijkstra(g, indices=list(range(npk)))  # npk x n

    def metrics(edge_set):
        D = peak_distances(edge_set)
        det = float(np.mean(D[:, :npk][iu] / straight[iu]))
        length = sum(float(np.linalg.norm(xy[a] - xy[b])) for a, b in edge_set)
        el = sorted(edge_set)
        is_b, comp, *_ = bridges_and_tree(n, el, xy)
        bridge_km = sum(float(np.linalg.norm(xy[el[i][0]] - xy[el[i][1]]))
                        for i in range(len(el)) if is_b[i])
        return det, length, bridge_km

    # --- greedy augmentation ----------------------------------------------
    for _step in range(420):
        D = peak_distances(edges)
        det_now = D[:, :npk]
        el = sorted(edges)
        is_b, comp, parent, depth, pref, troot = bridges_and_tree(n, el, xy)
        best, best_gain = None, 0.0
        main_root = troot[comp[0]] if comp[0] >= 0 else -1
        for e in cand_edges:
            if e in edges:
                continue
            a, b = e
            # only grow the network that joins the peaks; loose track is
            # not scored and serves nobody
            in_main = lambda u: comp[u] >= 0 and troot[comp[u]] == main_root
            if not (in_main(a) or in_main(b)):
                continue
            w = edge_len[e]
            # detour gain (exact for adding this one link)
            via = np.minimum(D[:, a][:, None] + w + D[:, b][None, :],
                             D[:, b][:, None] + w + D[:, a][None, :])
            gain_det = float(np.sum(np.maximum(det_now - via, 0.0)[iu] / straight[iu]))
            gain_det *= W_DETOUR / len(iu[0])
            # bridge km destroyed (only if both ends already connected)
            gain_br = W_BRIDGE * path_bridge_km(comp, parent, depth, pref, troot, a, b)
            # newly covered people
            idx = edge_cells.get(e)
            gain_cov = 0.0
            if idx is not None and len(idx):
                gain_cov = w_cover * float(cells[idx[cover_count[idx] == 0], 2].sum()) / total_pop
            gain = gain_det + gain_br + gain_cov - w
            if gain > best_gain:
                best, best_gain = e, gain
        if best is None:
            # Bundle insertion: an off-network junction only pays through
            # two links at once (detour + bridge gains need a through path).
            nbrs_c = {}
            for a, b in cand_edges:
                nbrs_c.setdefault(a, []).append(b)
                nbrs_c.setdefault(b, []).append(a)
            # Require a clear margin: a bundle also unlocks further greedy
            # links downstream, so weak bundles bought length, not safety
            # (synthetic-city ablation: only gain > 3 improved cut-off
            # without inflating length elsewhere).
            best_bundle, best_bgain = None, 3.0
            for s in range(npk, n):
                if comp[s] >= 0 and troot[comp[s]] == main_root:
                    continue
                mains = [u for u in nbrs_c.get(s, [])
                         if comp[u] >= 0 and troot[comp[u]] == main_root]
                mains = sorted(mains,
                               key=lambda u: edge_len[(min(s, u), max(s, u))])[:6]
                for ii in range(len(mains)):
                    for jj in range(ii + 1, len(mains)):
                        a, b = mains[ii], mains[jj]
                        e1 = (min(a, s), max(a, s))
                        e2 = (min(b, s), max(b, s))
                        w = edge_len[e1] + edge_len[e2]
                        via = np.minimum(
                            D[:, a][:, None] + w + D[:, b][None, :],
                            D[:, b][:, None] + w + D[:, a][None, :])
                        gain = float(np.sum(
                            np.maximum(det_now - via, 0.0)[iu] / straight[iu]))
                        gain *= W_DETOUR / len(iu[0])
                        gain += W_BRIDGE * path_bridge_km(
                            comp, parent, depth, pref, troot, a, b)
                        idx1 = edge_cells.get(e1)
                        idx2 = edge_cells.get(e2)
                        if idx1 is not None and idx2 is not None:
                            idx = np.union1d(idx1, idx2)
                        elif idx1 is not None:
                            idx = idx1
                        else:
                            idx = idx2
                        if idx is not None and len(idx):
                            gain += w_cover * float(
                                cells[idx[cover_count[idx] == 0], 2].sum()
                            ) / total_pop
                        gain -= w
                        if gain > best_bgain:
                            best_bundle, best_bgain = (e1, e2), gain
            if best_bundle is None:
                break
            for e in best_bundle:
                edges.add(e)
                add_cover(e, 1)
            continue
        edges.add(best)
        add_cover(best, 1)

    # --- prune -------------------------------------------------------------
    def utility(edge_set, cover_cnt):
        det, length, bridge_km = metrics(edge_set)
        covered = float(cells[cover_cnt > 0, 2].sum()) / total_pop if len(cells) else 0.0
        return (-length - W_DETOUR * det - W_BRIDGE * bridge_km
                + w_cover * covered), det, length, bridge_km, covered

    def prune(rounds=3):
        nonlocal edges
        for _round in range(rounds):
            improved = False
            base_u, *_ = utility(edges, cover_count)
            # try removals, longest first; keep any that raise utility
            for e in sorted(edges, key=lambda e: -edge_len.get(e, float(np.linalg.norm(xy[e[0]] - xy[e[1]])))):
                if e not in edges:
                    continue
                trial = edges - {e}
                # peaks must stay connected
                D = peak_distances(trial)
                if not np.all(np.isfinite(D[:, :npk])):
                    continue
                idx = edge_cells.get(e)
                if idx is not None and len(idx):
                    cover_count[idx] -= 1
                u, *_ = utility(trial, cover_count)
                if u > base_u + 1e-9:
                    edges = trial
                    base_u = u
                    improved = True
                else:
                    if idx is not None and len(idx):
                        cover_count[idx] += 1
            if not improved:
                break

    prune()


    # --- bend lines through population: insert a junction into a link ----
    for _ins in range(30):
        base_u, *_ = utility(edges, cover_count)
        best = None
        for (a, b) in sorted(edges):
            pa, pb = xy[a], xy[b]
            seg = pb - pa
            L = float(np.linalg.norm(seg))
            if L < 2.0:
                continue
            rel = xy[npk:] - pa
            t = rel @ seg / (L * L)
            perp = np.linalg.norm(rel - np.clip(t, 0, 1)[:, None] * seg, axis=1)
            for si in np.flatnonzero((t > 0.15) & (t < 0.85) & (perp < 2.2)):
                s_node = npk + int(si)
                if s_node in (a, b):
                    continue
                e1 = (min(a, s_node), max(a, s_node))
                e2 = (min(b, s_node), max(b, s_node))
                if e1 in edges or e2 in edges:
                    continue
                for e in (e1, e2):
                    if e not in edge_cells:
                        edge_cells[e] = seg_cells(xy, cells, e[0], e[1]) if len(cells) else np.array([], dtype=int)
                        edge_len[e] = float(np.linalg.norm(xy[e[0]] - xy[e[1]]))
                trial = (edges - {(a, b)}) | {e1, e2}
                # coverage delta
                changed = []
                for e, d in (((a, b), -1), (e1, 1), (e2, 1)):
                    idx = edge_cells.get(e)
                    if idx is not None and len(idx):
                        cover_count[idx] += d
                        changed.append((idx, d))
                u, *_ = utility(trial, cover_count)
                for idx, d in changed:
                    cover_count[idx] -= d
                if u > base_u + 1e-9 and (best is None or u > best[0]):
                    best = (u, (a, b), e1, e2)
        if best is None:
            break
        _, old_e, e1, e2 = best
        add_cover(old_e, -1)
        edges = (edges - {old_e}) | {e1, e2}
        add_cover(e1, 1)
        add_cover(e2, 1)

    # --- relocate free junctions toward neighbours + population -----------
    if len(cells):
        tree_cells = cKDTree(cells[:, :2])
        for _ in range(6):
            moved = False
            nbrs = {}
            for a, b in edges:
                nbrs.setdefault(a, []).append(b)
                nbrs.setdefault(b, []).append(a)
            for i in range(npk, n):
                if i not in nbrs or len(nbrs[i]) < 2:
                    continue
                pts = [xy[j] for j in nbrs[i]]
                wts = [1.0] * len(pts)
                for ci in tree_cells.query_ball_point(xy[i], 1.5):
                    pts.append(cells[ci, :2])
                    wts.append(0.6 * float(cells[ci, 2]) / max(total_pop * 0.01, 1.0))
                pts = np.array(pts)
                wts = np.array(wts)
                target = (pts * wts[:, None]).sum(axis=0) / wts.sum()
                new = xy[i] + 0.5 * (target - xy[i])
                new = np.clip(new, -30.0, 30.0)
                if np.linalg.norm(new - xy[i]) > 0.02:
                    xy[i] = new
                    moved = True
            if not moved:
                break
        # coverage changed with moved nodes; rebuild counts, prune again
        cover_count[:] = 0
        for e in list(edges):
            edge_cells[e] = seg_cells(xy, cells, e[0], e[1])
            edge_len[e] = float(np.linalg.norm(xy[e[0]] - xy[e[1]]))
            add_cover(e, 1)
        prune(1)

    # --- utility-checked junction relocation (coordinate descent) --------
    # The blind relocation above can overshoot; here each free junction is
    # offered a few principled spots and moves only if total utility rises.
    tree_cells = cKDTree(cells[:, :2]) if len(cells) else None
    for _pass in range(2):
        nbrs = {}
        for a, b in edges:
            nbrs.setdefault(a, []).append(b)
            nbrs.setdefault(b, []).append(a)
        improved = False
        for i in range(npk, n):
            if i not in nbrs or len(nbrs[i]) < 2:
                continue
            incident = [e for e in sorted(edges) if i in e]
            base_u, *_ = utility(edges, cover_count)
            orig = xy[i].copy()
            pts = xy[nbrs[i]]
            cands = [pts.mean(axis=0)]
            gm = orig.copy()  # geometric median (Weiszfeld): min total length
            for _ in range(20):
                d = np.maximum(np.linalg.norm(pts - gm, axis=1), 1e-6)
                gm = (pts / d[:, None]).sum(axis=0) / (1.0 / d).sum()
            cands.append(gm)
            if tree_cells is not None:
                wpts = [xy[j] for j in nbrs[i]]
                wts = [1.0] * len(wpts)
                for ci in tree_cells.query_ball_point(orig, 1.5):
                    wpts.append(cells[ci, :2])
                    wts.append(0.6 * float(cells[ci, 2])
                               / max(total_pop * 0.01, 1.0))
                wpts = np.array(wpts)
                wts = np.array(wts)
                target = (wpts * wts[:, None]).sum(axis=0) / wts.sum()
                cands.append(target)
                cands.append(0.5 * (orig + target))
            for e in incident:
                add_cover(e, -1)
            best_pos, best_u = None, base_u
            for cand in cands:
                cand = np.clip(cand, -30.0, 30.0)
                if np.linalg.norm(cand - orig) < 0.02:
                    continue
                xy[i] = cand
                for e in incident:
                    edge_cells[e] = (seg_cells(xy, cells, e[0], e[1])
                                     if len(cells)
                                     else np.array([], dtype=int))
                    edge_len[e] = float(np.linalg.norm(xy[e[0]] - xy[e[1]]))
                    add_cover(e, 1)
                u, *_ = utility(edges, cover_count)
                for e in incident:
                    add_cover(e, -1)
                if u > best_u + 1e-9:
                    best_u, best_pos = u, cand.copy()
            xy[i] = best_pos if best_pos is not None else orig
            for e in incident:
                edge_cells[e] = (seg_cells(xy, cells, e[0], e[1])
                                 if len(cells) else np.array([], dtype=int))
                edge_len[e] = float(np.linalg.norm(xy[e[0]] - xy[e[1]]))
                add_cover(e, 1)
            if best_pos is not None:
                improved = True
        if not improved:
            break
    prune(1)

    # --- drop any loose track not joined to the peaks ---------------------
    nbrs = {}
    for a, b in edges:
        nbrs.setdefault(a, []).append(b)
        nbrs.setdefault(b, []).append(a)
    seen, stack = set(), [0]
    while stack:
        u = stack.pop()
        if u in seen:
            continue
        seen.add(u)
        stack.extend(nbrs.get(u, []))
    edges = {(a, b) for a, b in edges if a in seen and b in seen}

    # --- emit: only nodes used by the network, peaks first ----------------
    used = sorted({x for e in edges for x in e} | set(range(npk)))
    remap = {old: i for i, old in enumerate(used)}
    nodes = [[round(float(xy[i][0]), 4), round(float(xy[i][1]), 4)] for i in used]
    # peak nodes must sit exactly on the peaks
    for i in range(npk):
        nodes[remap[i]] = [float(P[i][0]), float(P[i][1])]
    links = [[remap[a], remap[b]] for a, b in sorted(edges)]
    if not links:  # degenerate input guard: the format needs >=1 link
        nodes.append([min(30.0, nodes[0][0] + 1.0), nodes[0][1]])
        links = [[0, len(nodes) - 1]]
    return {"nodes": nodes, "links": links,
            "peaks": [remap[i] for i in range(npk)]}


def main():
    with open(sys.argv[1]) as f:
        city = json.load(f)
    net = design(city["people"], city["peaks"])
    with open(sys.argv[2], "w") as f:
        json.dump(net, f)


if __name__ == "__main__":
    main()
