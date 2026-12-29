"""Steady 1D GVF levels on the river network with the SFINCS mesh's channel conveyance.

Entry point: ``gvf_levels`` (rule 11). Each reach's Manning n is scaled by a grid factor
f = sqrt(R_gvf / R_grid) so the 1D friction matches the resistance of the mesh cells in
its channel corridor (subgrid face conveyance from ``sfincs_subgrid.nc``); bifurcation
shares are bisected until both arms start at the same level. No velocity head (SFINCS
without advection) and hydraulic radius = depth.
"""

from __future__ import annotations

import copy
import logging
from dataclasses import dataclass, field
from pathlib import Path

import numba
import numpy as np
import pandas as pd
import shapely
import shapely.ops
import xarray as xr
from scipy.sparse import csc_matrix, csr_matrix
from scipy.sparse.csgraph import connected_components, dijkstra
from scipy.sparse.linalg import splu
from scipy.spatial import cKDTree
from shapely.geometry import LineString
from src.gvf_solver import G

log = logging.getLogger(__name__)

TOL_M = 0.005  # bifurcation sweeps stop once both arms of every split start within this
F_MIN, F_MAX = 0.05, 1.5  # grid factor clip
MAX_SWEEPS = 30
BISECT_STEPS = 30
SHARE_TOL = 1e-3  # bisection and sweep stop: shares fixed to this
H_DRY_M = 0.01
SEA_PAD_M = 10000.0  # sea-sink domain: reach bounds padded by this
SEA_LINK_PAD = (
    1.25  # sea-link domain radius, in units of the end's distance to the open boundary
)
SEA_LINK_EXTRA_M = 2000.0
SEA_LINK_FAR_M = 20000.0  # ends farther from the open boundary link over a corridor ...
SEA_LINK_BUF_M = 2000.0  # ... of this half-width around the least-resistance path
WINDOW_M = (
    1000.0  # grid factor per window of this line length, scaled to the reach total
)
CHAIN_BLEND_K = (
    10.0  # a channel narrower than cell / K follows the cell staircase, else the line
)
OPEN_BOUNDARY_MASKS = (2, 3, 5)  # SFINCS mask: open sea, outflow, and the two combined
SWORD_DAM_TYPE = "4"  # last digit of a SWORD reach id: 4 = dam or weir
BURN_MIN_LENGTH_M = (
    2000.0  # shorter reaches pick up junction pixels: width + median offset
)
PASS_TOL_M = 0.003  # passes stop once no node level moves more than this
PASS_RELAXATION = (
    0.5  # weight of the last pass's levels in the next pass's grid-factor level
)
SEA_LINK_DH_TOL_M = 1e-4  # a sea link's head is solved to this
SEA_LINK_DH_START_M = 1.0  # first head tried for a link dry at its end level ...
SEA_LINK_DH_MAX_M = (
    100.0  # ... doubled up to this, beyond which the link stays dry (no link)
)
MAX_PASSES = 8
CREST_BUFFER_M = 0.05  # margin a GVF crest would carry over its level; edges below round 1 by more are reported


@numba.njit(cache=True)
def _dhds(depth, w, s0, n2q2):
    sf = n2q2 / ((w * depth) ** 2 * depth ** (4.0 / 3.0))
    return -(s0 - sf)


@numba.njit(cache=True)
def reach_levels(dx, zb, w_seg, q, n_seg, eta_end, froude_cap, max_step_m, h_dry_m):
    """Levels along one reach, RK4 upstream from eta_end, no velocity head, R = depth (q > 0)."""
    m = len(zb)
    eta = np.empty(m)
    eta[m - 1] = eta_end
    for k in range(m - 2, -1, -1):
        w, n = w_seg[k], n_seg[k]
        h_cap = max((q**2 / (G * w**2 * froude_cap**2)) ** (1.0 / 3.0), h_dry_m)
        hh = eta[k + 1] - zb[k + 1]
        if hh < h_cap:
            hh = h_cap
        d = dx[k]
        s0 = (zb[k] - zb[k + 1]) / d if d > 0 else 0.0
        n_sub = max(1, int(np.ceil(d / max_step_m)))
        ds = d / n_sub
        n2q2 = n * n * q * q
        for _ in range(n_sub):
            k1 = _dhds(hh, w, s0, n2q2)
            k2 = _dhds(max(hh + 0.5 * ds * k1, h_cap), w, s0, n2q2)
            k3 = _dhds(max(hh + 0.5 * ds * k2, h_cap), w, s0, n2q2)
            k4 = _dhds(max(hh + ds * k3, h_cap), w, s0, n2q2)
            hh = hh + ds * (k1 + 2 * k2 + 2 * k3 + k4) / 6.0
            if hh < h_cap:
                hh = h_cap
        eta[k] = zb[k] + hh
    return eta


def downstream_closure(net, reaches, mouth=None) -> set:
    """Reaches the start levels of `reaches` depend on: themselves, all below, side-arm main arms."""
    out, todo = set(), list(reaches)
    while todo:
        r = todo.pop()
        if r in out:
            continue
        out.add(r)
        todo.extend(net.downstream[r])
        if mouth and r in mouth:
            todo.append(mouth[r][0])
    return out


def forward(
    net,
    bed,
    width,
    reach_q,
    n_reach,
    ends,
    chainage,
    froude_cap,
    max_step_m,
    mouth=None,
    end_r=None,
    fill=None,
    only=None,
):
    """Return (node level, reach start level) of one upstream sweep; n_reach: per reach, scalar or per segment.

    A side arm in `mouth` starts at its main arm's level where it leaves the main corridor; an end in
    `end_r` sits above its end level by end_r * q|q| (sea link). `only`: a downstream-closed reach set.
    """
    level = np.full(net.n_nodes, np.nan)
    start, per_reach = {}, {}
    for r in reversed(net.reach_ids):
        if only is not None and r not in only:
            continue
        ids = np.asarray(net.reach_nodes[r])
        ch = chainage[r]
        q = float(reach_q.get(r, 0.0))
        w_r, b_r = width[ids], bed[ids]
        n_seg = (
            np.full(len(ids) - 1, float(n_reach[r]))
            if np.ndim(n_reach[r]) == 0
            else np.asarray(n_reach[r])
        )
        dns = [d for d in net.downstream[r] if d in start]
        flowing = [d for d in dns if reach_q.get(d, 0.0) > 0] or dns
        sides = [d for d in dns if mouth and d in mouth]
        if sides:
            eta = float(start[mouth[sides[0]][0]])
        else:
            eta = (
                float(np.mean([start[d] for d in flowing]))
                if flowing
                else float(ends[int(ids[-1])])
            )
            if not flowing and end_r:
                eta += end_r.get(int(ids[-1]), 0.0) * q * abs(q)
        eta_r = np.empty(len(ids))
        eta_r[-1] = max(eta, b_r[-1])
        if q > 0:
            eta_r = reach_levels(
                np.diff(np.asarray(ch, dtype=float)),
                np.asarray(b_r, dtype=float),
                0.5
                * (
                    np.asarray(w_r[:-1], dtype=float) + np.asarray(w_r[1:], dtype=float)
                ),
                q,
                np.asarray(n_seg, dtype=float),
                float(eta_r[-1]),
                float(froude_cap),
                float(max_step_m),
                H_DRY_M,
            )
        else:
            eta_r[:] = eta_r[-1]
        start[r] = float(eta_r[0])
        per_reach[r] = eta_r
    for side, (m, d) in (mouth or {}).items():
        if m in per_reach:
            start[("mouth", side)] = float(np.interp(d, chainage[m], per_reach[m]))
    for r in sorted(per_reach, key=lambda r: reach_q.get(r, 0.0) > 0):
        level[np.asarray(net.reach_nodes[r])] = per_reach[r]
    for orphan, pair in (fill or {}).items():
        level[orphan] = level[pair]
    return level, start


def network_resistance(n, ia, ib, length, k, src, snk, iters=200, tol=1e-6) -> float:
    """Return H / Q^2 of a face network with dh = L Q|Q| / K^2, src cells at head 1 and snk cells at 0.

    Picard iteration on the linearised conductance C = K^2 / (L |q|); a single chain gives sum(L / K^2).
    """
    adj = csr_matrix((np.ones(len(ia)), (ia, ib)), shape=(n, n))
    _, comp = connected_components(adj, directed=False)
    keep_comp = np.unique(comp[src])
    if not np.isin(comp[snk], keep_comp).any():
        return np.inf
    keep = np.isin(
        comp, keep_comp
    )  # cells cut off from the source would make the system singular
    new = np.full(n, -1)
    new[keep] = np.arange(keep.sum())
    e = keep[ia] & keep[ib]
    ia, ib, length, k = new[ia[e]], new[ib[e]], length[e], k[e]
    src, snk, n = new[src[keep[src]]], new[snk[keep[snk]]], int(keep.sum())
    fixed = np.zeros(n, bool)
    fixed[src] = fixed[snk] = True
    head_fixed = np.zeros(n)
    head_fixed[src] = 1.0
    free = np.flatnonzero(~fixed)
    c = k**2 / length
    q_tot_old = np.nan
    fi = np.full(n, -1)
    fi[free] = np.arange(len(free))
    fa, fb = fi[ia], fi[ib]
    both, a_only, b_only = (
        (fa >= 0) & (fb >= 0),
        (fa >= 0) & (fb < 0),
        (fb >= 0) & (fa < 0),
    )
    rows = np.r_[fa[both], fb[both], fa[both], fb[both], fa[a_only], fb[b_only]]
    cols = np.r_[fa[both], fb[both], fb[both], fa[both], fa[a_only], fb[b_only]]
    out_src = np.isin(ia, src) & ~np.isin(ib, src)
    in_src = np.isin(ib, src) & ~np.isin(ia, src)
    for _ in range(iters):
        h = head_fixed.copy()
        if len(free):
            cb = c[both]
            a_mat = csc_matrix(
                (np.r_[cb, cb, -cb, -cb, c[a_only], c[b_only]], (rows, cols)),
                shape=(len(free), len(free)),
            )
            rhs = np.bincount(
                fa[a_only], c[a_only] * head_fixed[ib[a_only]], len(free)
            ) + np.bincount(fb[b_only], c[b_only] * head_fixed[ia[b_only]], len(free))
            h[free] = splu(
                a_mat,
                permc_spec="MMD_AT_PLUS_A",
                diag_pivot_thresh=0.0,
                options={"SymmetricMode": True},
            ).solve(rhs)
        q = c * (h[ia] - h[ib])
        q_tot = float(q[out_src].sum() - q[in_src].sum())
        c_new = k**2 / (length * np.maximum(np.abs(q), 1e-6 * max(abs(q_tot), 1e-30)))
        c = np.sqrt(c * c_new)
        if np.isfinite(q_tot_old) and abs(q_tot - q_tot_old) <= tol * abs(q_tot):
            break
        q_tot_old = q_tot
    return 1.0 / q_tot**2 if q_tot > 0 else np.inf


class MeshConveyance:
    """Cells, faces and subgrid conveyance tables of a SFINCS quadtree model (qtr + subgrid netCDF).

    water: per cell, True on the water side of the round's protection weir (None: every cell).
    """

    def __init__(
        self,
        qtr_path: Path,
        subgrid_path: Path,
        water: np.ndarray | None = None,
        exit_cells: np.ndarray | None = None,
    ):
        with xr.open_dataset(qtr_path) as g, xr.open_dataset(subgrid_path) as sg:
            mu, nu = g["mu"].values, g["nu"].values
            mu1, mu2, nu1, nu2 = (g[k].values - 1 for k in ("mu1", "mu2", "nu1", "nu2"))
            a, b = [], []
            for ic in range(
                len(mu)
            ):  # uv-point order of hydromt_sfincs' quadtree subgrid builder
                for flag, nbrs in (
                    (mu[ic], (mu1[ic], mu2[ic])),
                    (nu[ic], (nu1[ic], nu2[ic])),
                ):
                    for nb in (nbrs[0],) if flag <= 0 else nbrs:
                        if nb >= 0:
                            a.append(ic)
                            b.append(nb)
            self.a, self.b = np.array(a), np.array(b)
            if len(self.a) != sg.sizes["npuv"]:
                raise ValueError(
                    f"{subgrid_path}: {sg.sizes['npuv']} uv points, mesh gives {len(self.a)}"
                )
            fn = g["mesh2d_face_nodes"].values
            fn = np.where(np.isfinite(fn), fn, fn[:, :1]).astype(int)
            fn -= fn.min()
            nx, ny = g["mesh2d_node_x"].values[fn], g["mesh2d_node_y"].values[fn]
            # padded faces repeat their first node: the bounding-box centre, not the node mean
            self.cx, self.cy = (
                0.5 * (nx.max(1) + nx.min(1)),
                0.5 * (ny.max(1) + ny.min(1)),
            )
            self.size = nx.max(1) - nx.min(1)
            self.length = np.minimum(self.size[self.a], self.size[self.b])
            self.zmin, self.zmax = sg["uv_zmin"].values, sg["uv_zmax"].values
            self.havg, self.nrep = sg["uv_havg"].values, sg["uv_nrep"].values
            self.navg, self.ffit = sg["uv_navg"].values, sg["uv_ffit"].values
            self.mask = g["mask"].values
        if water is not None and len(water) != len(self.size):
            raise ValueError(
                f"water flag has {len(water)} cells, the mesh {len(self.size)}"
            )
        self.water = water
        if exit_cells is not None:
            # River exits are water-level cells in SFINCS but no sea end for the GVF.
            self.mask = np.where(exit_cells, 3, self.mask)
        self.sea = self.mask == 2
        self.tree = cKDTree(np.c_[self.cx, self.cy])

    def network_cells(self, net, width):
        """Return a mask of the cells inside any reach corridor."""
        inside = np.zeros(len(self.size), bool)
        for r in net.reach_ids:
            ids, line = np.asarray(net.reach_nodes[r]), net.reach_line[r]
            x0, y0, x1, y1 = line.bounds
            pad = width[ids].max() + self.size.max()
            box = np.flatnonzero(
                (self.cx > x0 - pad)
                & (self.cx < x1 + pad)
                & (self.cy > y0 - pad)
                & (self.cy < y1 + pad)
            )
            _, k = cKDTree(np.c_[net.node_x[ids], net.node_y[ids]]).query(
                np.c_[self.cx[box], self.cy[box]]
            )
            d = shapely.distance(shapely.points(self.cx[box], self.cy[box]), line)
            inside[box[d <= width[ids][k] / 2 + self.size[box] * np.sqrt(0.5)]] = True
        return inside

    def nearest_boundary(self, x, y):
        bnd = np.flatnonzero(np.isin(self.mask, OPEN_BOUNDARY_MASKS))
        d = np.hypot(self.cx[bnd] - x, self.cy[bnd] - y)
        j = int(np.argmin(d))
        return int(self.mask[bnd[j]]), float(d[j])

    def k_face(self, f, z):
        """Face conveyance L h^(5/3) / n at level z; above zmax n^2 blends to navg as SFINCS does."""
        nl = self.havg.shape[1]
        frac = np.clip(
            (z - self.zmin[f]) / np.maximum(self.zmax[f] - self.zmin[f], 1e-6), 0, 1
        ) * (nl - 1)
        i0 = np.floor(frac).astype(int).clip(0, nl - 2)
        t = frac - i0
        h = (1 - t) * self.havg[f, i0] + t * self.havg[f, i0 + 1]
        nr = (1 - t) * self.nrep[f, i0] + t * self.nrep[f, i0 + 1]
        h = np.where(z > self.zmax[f], self.havg[f, -1] + (z - self.zmax[f]), h)
        top = self.nrep[f, -1]
        n2 = self.navg[f] ** 2 - (self.navg[f] ** 2 - top**2) / (
            self.ffit[f] * np.maximum(z - self.zmax[f], 0.0) + 1.0
        )
        nr = np.where(z > self.zmax[f], np.sqrt(n2), nr)
        return self.length[f] * np.maximum(h, 0.0) ** (5 / 3) / nr

    def sea_link(self, x, y, w, z, inside):
        """Return (H / Q^2, info) from an end section to the open sea over the water outside the network.

        A sea end is one whose nearest boundary cell is open sea (mask 2), not an outflow exit.
        Conveyance at the uniform level z.
        """
        mask, d = self.nearest_boundary(x, y)
        info = {"boundary_mask": mask, "boundary_km": d / 1e3}
        if mask != 2:
            return None, info
        radius = SEA_LINK_PAD * d + SEA_LINK_EXTRA_M
        dist = np.hypot(self.cx - x, self.cy - y)
        src = np.flatnonzero(dist <= w / 2 + self.size * np.sqrt(0.5))
        wet = self.water if self.water is not None else np.ones(len(self.size), bool)
        dom = np.union1d(
            np.flatnonzero((dist <= radius) & ((wet & ~inside) | self.sea)), src
        )
        local = np.full(len(self.size), -1)
        local[dom] = np.arange(len(dom))
        fsel = np.flatnonzero((local[self.a] >= 0) & (local[self.b] >= 0))
        kf = self.k_face(fsel, np.full(len(fsel), z))
        ok = kf > 0
        snk = local[dom[self.sea[dom]]]
        ia, ib, ln, kk, src_l = (
            local[self.a[fsel[ok]]],
            local[self.b[fsel[ok]]],
            self.length[fsel[ok]],
            kf[ok],
            local[src],
        )
        if d > SEA_LINK_FAR_M and len(
            snk
        ):  # a far end's flow stays near its least-resistance path
            wgt = ln / kk**2
            graph = csr_matrix(
                (np.r_[wgt, wgt], (np.r_[ia, ib], np.r_[ib, ia])),
                shape=(len(dom), len(dom)),
            )
            dist_c, pred = dijkstra(
                graph,
                directed=False,
                indices=src_l,
                min_only=True,
                return_predecessors=True,
            )[:2]
            j = int(snk[np.argmin(dist_c[snk])])
            if np.isfinite(dist_c[j]):
                path = [j]
                while pred[path[-1]] >= 0:
                    path.append(int(pred[path[-1]]))
                near = (
                    cKDTree(np.c_[self.cx[dom[path]], self.cy[dom[path]]]).query(
                        np.c_[self.cx[dom], self.cy[dom]],
                        distance_upper_bound=SEA_LINK_BUF_M,
                    )[0]
                    <= SEA_LINK_BUF_M
                )
                near[src_l] = True
                sub = np.full(len(dom), -1)
                sub[near] = np.arange(near.sum())
                e = near[ia] & near[ib]
                ia, ib, ln, kk = sub[ia[e]], sub[ib[e]], ln[e], kk[e]
                src_l, snk = sub[src_l], sub[snk[near[snk]]]
                dom = dom[near]
        r = (
            network_resistance(len(dom), ia, ib, ln, kk, src_l, snk)
            if len(snk)
            else np.inf
        )
        return r, {
            **info,
            "cells": int(len(dom)),
            "src_cells": int(len(src)),
            "sea_cells": int(len(snk)),
        }

    def reach_f(self, net, r, level, bed, width, n0, chainage, width_mapped, sea_sink):
        """Return (f, f per segment or None, info): sqrt(GVF resistance / mesh resistance) along reach r."""
        ids = np.asarray(net.reach_nodes[r])
        line = net.reach_line[r]
        nodes_xy = np.c_[net.node_x[ids], net.node_y[ids]]
        x0, y0, x1, y1 = line.bounds
        pad = width[ids].max() + self.size.max()
        box = np.flatnonzero(
            (self.cx > x0 - pad)
            & (self.cx < x1 + pad)
            & (self.cy > y0 - pad)
            & (self.cy < y1 + pad)
        )
        d_line = shapely.distance(shapely.points(self.cx[box], self.cy[box]), line)
        _, k = cKDTree(nodes_xy).query(np.c_[self.cx[box], self.cy[box]])
        corridor = d_line <= width[ids][k] / 2 + self.size[box] * np.sqrt(0.5)
        n_corridor = int(corridor.sum())
        if (
            self.water is not None
        ):  # land cells sit behind the protection weir and carry nothing
            corridor &= self.water[box]
        cells, cell_node = box[corridor], ids[k[corridor]]
        info = {
            "reach": r,
            "width_m": float(np.median(width_mapped[ids])),
            "cells": len(cells),
            "land_cells_dropped": n_corridor - len(cells),
            "cell_m": float(np.median(self.size[cells])) if len(cells) else np.nan,
        }
        wide = bool(len(cells)) and info["width_m"] > info["cell_m"]
        if not len(cells):
            return 1.0, None, {**info, "use": "no cells"}
        # A reach cut by the mesh edge (a river exit) conveys like its modelled part; segments
        # outside keep the reach's f.
        n_seg_full = len(ids) - 1
        has = np.flatnonzero(np.isin(ids, cell_node))
        span = slice(has[0], has[-1] + 1)
        if has[-1] > has[0] and (has[0] > 0 or has[-1] < n_seg_full):
            s_ends = shapely.line_locate_point(
                line, shapely.points(nodes_xy[[has[0], has[-1]]])
            )
            line = shapely.ops.substring(line, *sorted(s_ends))
            ids, nodes_xy = ids[span], nodes_xy[span]
            info["nodes_outside_mesh"] = n_seg_full + 1 - len(ids)
        else:
            span = slice(0, n_seg_full + 1)
        # a dam reach wider than it is long is an estuary section: its end sections over-resist
        short_dam = (
            str(r).endswith(SWORD_DAM_TYPE)
            and info["width_m"] <= line.length < 2 * info["width_m"]
        )
        if (
            line.length < 2 * info["width_m"] and not short_dam
        ):  # no 1-D conveyance in so short a reach
            return 1.0, None, {**info, "use": "short for its width"}
        local = np.full(len(self.size), -1)
        local[cells] = np.arange(len(cells))
        node_of = np.zeros(len(self.size), dtype=int)
        node_of[cells] = cell_node
        fsel = np.flatnonzero((local[self.a] >= 0) & (local[self.b] >= 0))
        z = 0.5 * (level[node_of[self.a[fsel]]] + level[node_of[self.b[fsel]]])
        kf = self.k_face(fsel, z)
        ok = kf > 0
        w = self.length[fsel[ok]] / kf[ok] ** 2
        ia, ib = local[self.a[fsel[ok]]], local[self.b[fsel[ok]]]
        graph = csr_matrix(
            (np.r_[w, w], (np.r_[ia, ib], np.r_[ib, ia])),
            shape=(len(cells), len(cells)),
        )
        _, c_first = cKDTree(np.c_[self.cx[cells], self.cy[cells]]).query(nodes_xy[0])
        _, c_last = cKDTree(np.c_[self.cx[cells], self.cy[cells]]).query(nodes_xy[-1])
        r_path = dijkstra(graph, directed=False, indices=c_first)[c_last]
        ch = chainage[r][span]
        hm = np.maximum(
            0.5 * (level[ids[:-1]] + level[ids[1:]])
            - 0.5 * (bed[ids[:-1]] + bed[ids[1:]]),
            0.01,
        )
        k_ch = 0.5 * (width[ids[:-1]] + width[ids[1:]]) * hm ** (5 / 3) / n0
        r_seg = np.diff(ch) / k_ch**2
        r_gvf = float(np.sum(r_seg))
        if not np.isfinite(r_path) or r_path <= 0:
            return 1.0, None, {**info, "use": "no channel path"}
        src, snk = np.array([c_first]), np.array([c_last])
        if wide and (len(ids) >= 4 or short_dam):
            # several cells across: inject over the cells nearest the first node, drain over those nearest
            # the last; thin end sections where found (a uniform head over a node block short-circuits)
            src, snk = (
                np.flatnonzero(cell_node == ids[0]),
                np.flatnonzero(cell_node == ids[-1]),
            )
            r_gvf = float(np.sum(r_seg) - 0.5 * (r_seg[0] + r_seg[-1]))
            along = shapely.line_locate_point(
                line, shapely.points(self.cx[cells], self.cy[cells])
            )
            tol = 0.5 * self.size[cells]
            s_src, s_snk = (
                np.flatnonzero(along <= tol),
                np.flatnonzero(along >= line.length - tol),
            )
            if len(s_src) and len(s_snk):
                if any(r in net.downstream[u] for u in net.reach_ids):
                    src, snk, r_gvf = s_src, s_snk, float(np.sum(r_seg))
                else:  # an inflow end feeds the channel through a few cells: keep the first node's block
                    snk, r_gvf = s_snk, float(np.sum(r_seg) - 0.5 * r_seg[0])
        if short_dam and r_gvf <= 0:
            return 1.0, None, {**info, "use": "short for its width"}
        if (
            r in sea_sink
        ):  # the estuary drains sideways over the flats: sink on the open boundary
            src_cells = cells[src]
            dom = np.flatnonzero(
                (self.cx > x0 - SEA_PAD_M)
                & (self.cx < x1 + SEA_PAD_M)
                & (self.cy > y0 - SEA_PAD_M)
                & (self.cy < y1 + SEA_PAD_M)
                & (self.water if self.water is not None else True)
            )
            dom = np.union1d(dom, src_cells)
            _, kd = cKDTree(nodes_xy).query(np.c_[self.cx[dom], self.cy[dom]])
            local = np.full(len(self.size), -1)
            local[dom] = np.arange(len(dom))
            node_of[dom] = ids[kd]
            fsel = np.flatnonzero((local[self.a] >= 0) & (local[self.b] >= 0))
            z = 0.5 * (level[node_of[self.a[fsel]]] + level[node_of[self.b[fsel]]])
            kf = self.k_face(fsel, z)
            ok = kf > 0
            ia, ib = local[self.a[fsel[ok]]], local[self.b[fsel[ok]]]
            src, snk = local[src_cells], np.flatnonzero(self.sea[dom])
            r_gvf = float(np.sum(r_seg) - 0.5 * r_seg[0])
            info = {**info, "sea_cells": int(len(snk)), "domain_cells": int(len(dom))}
            r_net = (
                network_resistance(
                    len(dom), ia, ib, self.length[fsel[ok]], kf[ok], src, snk
                )
                if len(snk)
                else np.inf
            )
        else:
            r_net = network_resistance(
                len(cells), ia, ib, self.length[fsel[ok]], kf[ok], src, snk
            )
        net_ok = np.isfinite(r_net) and r_net > 0
        r_grid, use = (
            (r_net, "network (wide)" if wide else "network")
            if net_ok
            else (r_path, "path")
        )
        f = float(np.clip(np.sqrt(r_gvf / r_grid), F_MIN, F_MAX))
        f_seg = None
        if use.startswith("network") and r not in sea_sink:
            f_seg = self.window_f(
                line, nodes_xy, cells, src, snk, fsel[ok], ia, ib, kf[ok], r_seg, f
            )
            if f_seg is not None and len(f_seg) < n_seg_full:
                f_seg = np.r_[
                    np.full(span.start, f),
                    f_seg,
                    np.full(n_seg_full - span.start - len(f_seg), f),
                ]
        return (
            f,
            f_seg,
            {
                **info,
                "use": use,
                "f": f,
                "f_path": float(np.sqrt(r_gvf / r_path)),
                "f_net": float(np.sqrt(r_gvf / r_net)) if net_ok else np.nan,
            },
        )

    def window_f(self, line, nodes_xy, cells, src, snk, faces, ia, ib, kf, r_seg, f):
        """Per-segment f from the network resistance of WINDOW_M windows, scaled to the reach's total."""
        s_node = shapely.line_locate_point(
            line, shapely.points(nodes_xy[:, 0], nodes_xy[:, 1])
        )
        bounds = [0]
        for i in range(1, len(s_node) - 1):
            if s_node[i] - s_node[bounds[-1]] >= WINDOW_M:
                bounds.append(i)
        if s_node[-1] - s_node[bounds[-1]] < 0.5 * WINDOW_M and len(bounds) > 1:
            bounds.pop()
        bounds.append(len(s_node) - 1)
        if len(bounds) < 3:
            return None
        along = shapely.line_locate_point(
            line, shapely.points(self.cx[cells], self.cy[cells])
        )
        tol = 0.5 * self.size[cells]
        r_win = []
        for i0, i1 in zip(bounds[:-1], bounds[1:]):
            a_src = (
                src if i0 == 0 else np.flatnonzero(np.abs(along - s_node[i0]) <= tol)
            )
            a_snk = (
                snk
                if i1 == len(s_node) - 1
                else np.flatnonzero(np.abs(along - s_node[i1]) <= tol)
            )
            inside = (along >= s_node[i0] - tol) & (along <= s_node[i1] + tol)
            inside[a_src] = inside[a_snk] = True
            if not len(a_src) or not len(a_snk):
                return None
            loc = np.full(len(cells), -1)
            loc[inside] = np.arange(inside.sum())
            e = inside[ia] & inside[ib]
            rw = network_resistance(
                int(inside.sum()),
                loc[ia[e]],
                loc[ib[e]],
                self.length[faces[e]],
                kf[e],
                loc[a_src],
                loc[a_snk],
            )
            if not np.isfinite(rw) or rw <= 0:
                return None
            r_win.append(rw)
        scale = (np.sum(r_seg) / f**2) / np.sum(r_win)
        f_seg = np.empty(len(r_seg))
        for (i0, i1), rw in zip(zip(bounds[:-1], bounds[1:]), r_win):
            f_seg[i0:i1] = np.clip(
                np.sqrt(np.sum(r_seg[i0:i1]) / (scale * rw)), F_MIN, F_MAX
            )
        return f_seg


def topology(net, reach_q):
    """Return (upstream reaches, bifurcation arms, arm shares, seed inflow per reach).

    A bifurcation whose arms carry no discharge (e.g. below a closed canal) is still water:
    its arms get share 0 and it is left out of the returned bifurcations, so no split is balanced.
    """
    up = {r: [] for r in net.reach_ids}
    for r in net.reach_ids:
        for d in net.downstream[r]:
            up[d].append(r)
    bif = {
        p: list(net.downstream[p]) for p in net.reach_ids if len(net.downstream[p]) > 1
    }
    shares = {}
    for p, arms in list(bif.items()):
        qa = np.array([reach_q.get(a, 0.0) for a in arms])
        if qa.sum() <= 0:
            shares[p] = dict.fromkeys(arms, 0.0)
            del bif[p]
            continue
        # an arm may take a second inflow only from a parent that splits into the same arms (2-in / 2-out)
        shared = all(
            sorted(net.downstream[u]) == sorted(arms) for a in arms for u in up[a]
        )
        if not shared:
            raise ValueError(f"bifurcation {p}: an arm has a second inflow")
        shares[p] = dict(zip(arms, qa / qa.sum()))
    seed = {}
    for r in net.reach_ids:
        inflow = sum(
            reach_q.get(p, 0.0) * (shares[p][r] if p in shares else 1.0) for p in up[r]
        )
        seed[r] = max(reach_q.get(r, 0.0) - inflow, 0.0)
    return up, bif, shares, seed


def accumulate(net, up, shares, seed) -> dict:
    q = {}
    for r in net.reach_ids:  # upstream first
        q[r] = seed[r] + sum(
            q[p] * (shares[p][r] if p in shares else 1.0) for p in up[r]
        )
    return q


def cut_to_active(net, ends, reach_q, width, chainage, mesh: MeshConveyance):
    """Move ends beyond the active mesh to its edge; close those with no boundary cell there.

    An end reach is cut back to its last node inside a mesh cell; the end stays open when an open
    boundary cell lies within half its width plus two cells, else the single-path chain up to its
    bifurcation carries no discharge and its nodes take the junction level.
    """
    net, ends, reach_q, chainage = (
        copy.deepcopy(net),
        dict(ends),
        dict(reach_q),
        dict(chainage),
    )
    d, k = mesh.tree.query(np.c_[net.node_x, net.node_y])
    active = d <= mesh.size[k] * np.sqrt(0.5)
    bnd = np.flatnonzero(np.isin(mesh.mask, OPEN_BOUNDARY_MASKS))
    tb = cKDTree(np.c_[mesh.cx[bnd], mesh.cy[bnd]])
    up = net.upstream()
    _, _, shares, seed = topology(net, reach_q)
    dead, fill, notes = set(), {}, []
    for r in list(net.reach_ids):
        ids = [int(i) for i in net.reach_nodes[r]]
        if net.downstream[r] or ids[-1] not in ends or active[ids[-1]]:
            continue
        last = max((i for i, n in enumerate(ids) if active[n]), default=-1)
        n, tail = ids[-1], r
        if (
            last < 1
        ):  # the whole end reach lies beyond the mesh: its upstream reach ends at the edge
            u = up[r]
            if last < 0 or len(u) != 1 or net.downstream[u[0]] != [r]:
                notes.append(
                    f"{r}: end reach outside the mesh below a junction, left as is"
                )
                continue
            tail, e = u[0], ids[0]
            net.downstream[tail] = []
            net.reach_ids = [x for x in net.reach_ids if x != r]
            reach_q.pop(r, None)
            up = net.upstream()
        else:
            e = ids[last]
            cut = net.reach_chainage[r][last]
            net.reach_line[r] = shapely.ops.substring(net.reach_line[r], 0, cut)
            net.reach_nodes[r] = np.asarray(ids[: last + 1])
            net.reach_chainage[r], chainage[r] = (
                net.reach_chainage[r][: last + 1],
                chainage[r][: last + 1],
            )
            net.reach_length[r] = net.reach_line[r].length
        level = ends.pop(n)
        db, _ = tb.query([net.node_x[e], net.node_y[e]])
        if db <= width[e] / 2 + 2 * mesh.size[k[e]]:
            ends[e] = level
            notes.append(
                f"{r}: end {n} -> {e} at the mesh edge, open (boundary cell {db:.0f} m)"
            )
            continue
        chain = [tail]
        while len(up[chain[-1]]) == 1 and len(net.downstream[up[chain[-1]][0]]) == 1:
            chain.append(up[chain[-1]][0])
        parents = up[chain[-1]]
        if len(parents) != 1 or len(net.downstream[parents[0]]) < 2:
            ends[e] = level
            notes.append(
                f"{r}: end {e} at a closed edge but not below a bifurcation, kept open"
            )
            continue
        p = parents[0]
        junction = int(net.reach_nodes[p][-1])
        others = [a for a in net.downstream[p] if a != chain[-1]]
        total = sum(shares[p][a] for a in others)
        shares[p] = {
            **{a: shares[p][a] / total if total > 0 else 0.0 for a in others},
            chain[-1]: 0.0,
        }
        dead.update(chain)
        for c in chain:
            seed[c] = 0.0
            fill.update(
                {int(x): junction for x in net.reach_nodes[c] if int(x) != junction}
            )
        notes.append(
            f"{r}: end {n} -> {e} at a closed mesh edge (nearest boundary cell {db / 1e3:.1f} km): "
            f"dead branch {chain} below {p} takes the level of node {junction}"
        )
    if dead:
        q = accumulate(net, up, shares, seed)
        for p in net.reach_ids:
            net.downstream[p] = [x for x in net.downstream[p] if x not in dead]
        net.reach_ids = [r for r in net.reach_ids if r not in dead]
        reach_q = {r: q[r] for r in net.reach_ids}
    log.info(f"GVF active-mesh ends: {notes or 'none'}")
    return net, ends, reach_q, chainage, fill


def join_parallel(net, bed, width, reach_q, chainage):
    """Join confluent reaches from the highest main-reach node whose corridor touches the side reach's line.

    The main reach carries the larger discharge; a node touches when within half the two widths' sum of
    the side line. From there down the main nodes form a new reach with both discharges, summed width
    and width-weighted bed; the side reach ends there over a straight connector, and its nodes below
    the cut take the joined level ({node: joined node}). Braids (overlap up to a reach start) stay.
    """
    net, bed, width, reach_q, chainage = (
        copy.deepcopy(net),
        bed.copy(),
        width.copy(),
        dict(reach_q),
        dict(chainage),
    )
    fill, notes = {}, []
    up = net.upstream()
    for d in list(net.reach_ids):
        joined_up = [
            u
            for u in up[d]
            if int(net.reach_nodes[u][-1]) == int(net.reach_nodes[d][0])
        ]
        for a, b in [
            (a, b) for i, a in enumerate(joined_up) for b in joined_up[i + 1 :]
        ]:
            if a not in net.reach_nodes or b not in net.reach_nodes:
                continue
            m, s = (a, b) if reach_q.get(a, 0.0) >= reach_q.get(b, 0.0) else (b, a)
            nm, ns = list(net.reach_nodes[m]), list(net.reach_nodes[s])
            if len(nm) < 3 or len(ns) < 3:
                continue
            ws = float(np.median(width[ns]))
            k = len(nm) - 1
            while k > 0 and shapely.distance(
                shapely.Point(net.node_x[nm[k - 1]], net.node_y[nm[k - 1]]),
                net.reach_line[s],
            ) <= 0.5 * (width[nm[k - 1]] + ws):
                k -= 1
            if (
                k >= len(nm) - 2
            ):  # touching only at the junction segment: a plain confluence
                continue
            j = nm[k]
            sxy = np.c_[net.node_x[ns], net.node_y[ns]]
            c = int(
                np.argmin(
                    np.hypot(sxy[:, 0] - net.node_x[j], sxy[:, 1] - net.node_y[j])
                )
            )
            if k == 0 or c < 2 or c >= len(ns) - 1:
                notes.append(f"skip {m}/{s}: overlap reaches a reach start")
                continue
            new = str(9 * 10 ** len(m) + int(m))  # a reach id no SWORD reach has
            near = cKDTree(sxy[c:-1])
            for n in nm[k:-1]:
                _, p = near.query([net.node_x[n], net.node_y[n]])
                pn = ns[c + p]
                bed[n] = (width[n] * bed[n] + width[pn] * bed[pn]) / (
                    width[n] + width[pn]
                )
                width[n] = width[n] + width[pn]
            for o in ns[c:-1]:
                _, p = cKDTree(np.c_[net.node_x[nm[k:]], net.node_y[nm[k:]]]).query(
                    [net.node_x[o], net.node_y[o]]
                )
                fill[int(o)] = int(nm[k + p])
            ch_m, gch_m = net.reach_chainage[m], chainage[m]
            net.reach_nodes[new] = np.asarray(nm[k:])
            net.reach_chainage[new], chainage[new] = (
                ch_m[k:] - ch_m[k],
                gch_m[k:] - gch_m[k],
            )
            net.reach_line[new] = shapely.ops.substring(
                net.reach_line[m], ch_m[k], net.reach_line[m].length
            )
            net.reach_line[m] = shapely.ops.substring(net.reach_line[m], 0, ch_m[k])
            net.reach_nodes[m], net.reach_chainage[m], chainage[m] = (
                np.asarray(nm[: k + 1]),
                ch_m[: k + 1],
                gch_m[: k + 1],
            )
            gap = float(
                np.hypot(
                    net.node_x[ns[c - 1]] - net.node_x[j],
                    net.node_y[ns[c - 1]] - net.node_y[j],
                )
            )
            ch_s, gch_s = net.reach_chainage[s], chainage[s]
            cut = ch_s[c - 1]
            net.reach_line[s] = LineString(
                list(shapely.ops.substring(net.reach_line[s], 0, cut).coords)
                + [(net.node_x[j], net.node_y[j])]
            )
            net.reach_nodes[s] = np.asarray(ns[:c] + [j])
            net.reach_chainage[s], chainage[s] = (
                np.r_[ch_s[:c], cut + gap],
                np.r_[gch_s[:c], gch_s[c - 1] + gap],
            )
            for r in (m, s, new):
                net.reach_length[r] = net.reach_line[r].length
                net.reach_slots[r] = np.asarray([], dtype=int)
            net.downstream[m], net.downstream[s], net.downstream[new] = (
                [new],
                [new],
                [d],
            )
            ids = list(net.reach_ids)
            ids.insert(max(ids.index(m), ids.index(s)) + 1, new)
            net.reach_ids = ids
            reach_q[new] = reach_q.get(m, 0.0) + reach_q.get(s, 0.0)
            for n in nm[k:-1]:
                net.owner[n] = new
            up = net.upstream()
            notes.append(
                f"join {m}/{s} at node {j}: {ch_m[-1] - ch_m[k]:.0f} m above the junction with {d}; "
                f"side cut at node {ns[c - 1]} ({gap:.0f} m connector)"
            )
    log.info(f"GVF parallel joins: {notes or 'none'}")
    return net, bed, width, reach_q, chainage, fill


def blended_chainage(
    net, width, line_chainage, cell_chainage, mesh: MeshConveyance
) -> dict:
    """Chainage on the cell staircase where the channel is narrower than cell / CHAIN_BLEND_K, else on the line."""
    _, k = mesh.tree.query(np.c_[net.node_x, net.node_y])
    cell_m = mesh.size[k]
    out = {}
    for r in net.reach_ids:
        ids = np.asarray(net.reach_nodes[r])
        d_line, d_grid = np.diff(line_chainage[r]), np.diff(cell_chainage[r])
        ratio = (
            0.5
            * (cell_m[ids[:-1]] + cell_m[ids[1:]])
            / (0.5 * (width[ids[:-1]] + width[ids[1:]]))
        )
        phi = (ratio > 1.0 / CHAIN_BLEND_K).astype(float)
        out[r] = np.r_[0.0, np.cumsum(d_line + (d_grid - d_line) * phi)]
    return out


@dataclass
class GvfPass:
    """One pass: node levels on the base net (NaN where cut away), routed and balanced reach discharge."""

    level_m: np.ndarray
    level_routed_m: np.ndarray
    n_eff: np.ndarray
    reach_q_routed: dict
    reach_q: dict
    reach_f: pd.DataFrame
    sea_links: pd.DataFrame
    sweeps: list = field(default_factory=list)


def sea_link_at_own_level(mesh: MeshConveyance, x, y, w, z_end, z_floor, q, inside):
    """Return mesh.sea_link at the level its own head lifts the end to: dh = r(z_end + dh) q|q|.

    The link's resistance falls by orders of magnitude as shallow faces wet, so taking it at any
    other level (e.g. the previous pass's) can make passes alternate between a dry and a wet link.
    r falls with the level, so the root is unique; bisection to SEA_LINK_DH_TOL_M.
    """

    def link(dh):
        return mesh.sea_link(x, y, w, max(z_end + dh, z_floor), inside)

    r, info = link(0.0)
    if r is None or q == 0.0:
        return r, info
    q2 = q * q
    hi = r * q2 if np.isfinite(r) else SEA_LINK_DH_START_M
    r_hi, info_hi = link(hi)
    while hi - r_hi * q2 < 0.0:  # only for a link dry at the end level
        if hi >= SEA_LINK_DH_MAX_M:
            return r, info
        hi = min(2.0 * hi, SEA_LINK_DH_MAX_M)
        r_hi, info_hi = link(hi)
    lo = 0.0
    while hi - lo > SEA_LINK_DH_TOL_M:
        mid = 0.5 * (lo + hi)
        r_mid, info_mid = link(mid)
        if mid - r_mid * q2 < 0.0:
            lo = mid
        else:
            hi, r_hi, info_hi = mid, r_mid, info_mid
    return r_hi, info_hi


def solve_pass(
    net,
    bed,
    width,
    width_mapped,
    reach_q,
    n0,
    ends,
    chainage,
    mesh: MeshConveyance,
    froude_cap: float,
    max_step_m: float,
    level_f: np.ndarray | None = None,
    q_end: dict | None = None,
) -> GvfPass:
    """Run one pass: grid factors at level_f (None: the routed GVF levels), sea links, balanced splits.

    width: the GVF conveyance width per node; width_mapped: the network's own width, which decides
    whether a channel is wider than a cell. chainage: per reach, along the model cells
    (src.gvf_target.grid_path_chainage). q_end: per reach, the discharge that sets each sea link's
    head (None: reach_q).
    """
    n_nodes = net.n_nodes
    net, ends, reach_q, chainage, fill = cut_to_active(
        net, ends, reach_q, width, chainage, mesh
    )
    net, bed, width, reach_q, chainage, fill_join = join_parallel(
        net, bed, width, reach_q, chainage
    )
    fill.update(fill_join)
    chainage = blended_chainage(net, width, net.reach_chainage, chainage, mesh)
    gvf = dict(
        chainage=chainage,
        froude_cap=froude_cap,
        max_step_m=max_step_m,
        fill=fill or None,
    )
    up, bif, shares0, seed = topology(net, reach_q)
    q_check = accumulate(net, up, shares0, seed)
    if max(abs(q_check[r] - reach_q.get(r, 0.0)) for r in net.reach_ids) > 1e-6 * max(
        reach_q.values()
    ):
        raise ValueError(
            "GVF: re-accumulated discharge differs from the routed discharge"
        )
    level0, _ = forward(
        net, bed, width, reach_q, {r: n0 for r in net.reach_ids}, ends, **gvf
    )
    level_at = (
        level0 if level_f is None else np.where(np.isfinite(level_f), level_f, level0)
    )

    def short(r):
        return net.reach_line[r].length < 2 * float(
            np.median(width_mapped[np.asarray(net.reach_nodes[r])])
        )

    # a long, several-cells-wide channel to the sea drains sideways over the flats; others get a sea link
    sea_sink, sunk = set(), set()
    for r in net.reach_ids:
        n = int(net.reach_nodes[r][-1])
        if (
            net.downstream[r]
            or n not in ends
            or mesh.nearest_boundary(net.node_x[n], net.node_y[n])[0] != 2
        ):
            continue
        t = r
        ups = [u for u in net.reach_ids if r in net.downstream[u]]
        if short(r) and len(ups) == 1 and net.downstream[ups[0]] == [r]:
            t = ups[0]
        x0, y0, x1, y1 = net.reach_line[t].bounds
        near_sea = np.any(
            mesh.sea
            & (mesh.cx > x0 - SEA_PAD_M)
            & (mesh.cx < x1 + SEA_PAD_M)
            & (mesh.cy > y0 - SEA_PAD_M)
            & (mesh.cy < y1 + SEA_PAD_M)
        )
        ids_t = np.asarray(net.reach_nodes[t])
        cell = np.median(
            mesh.size[mesh.tree.query(np.c_[net.node_x[ids_t], net.node_y[ids_t]])[1]]
        )
        if not short(t) and near_sea and np.median(width_mapped[ids_t]) > 2 * cell:
            sea_sink.add(t)
            sunk.add(n)
    fr, fseg, finfo = {}, {}, []
    for r in net.reach_ids:
        fr[r], f_seg, info = mesh.reach_f(
            net, r, level_at, bed, width, n0, chainage, width_mapped, sea_sink
        )
        if f_seg is not None:
            fseg[r] = f_seg
        finfo.append({**info, "sea_sink": r in sea_sink, "windowed": f_seg is not None})
    n_node = np.zeros(net.n_nodes)
    for r in net.reach_ids:  # a junction node reports the largest n_eff of its reaches
        ids = np.asarray(net.reach_nodes[r])
        n_node[ids] = np.maximum(n_node[ids], n0 / fr[r])
    n_reach = {r: n0 / fseg[r] if r in fseg else n0 / fr[r] for r in net.reach_ids}
    inside = mesh.network_cells(net, width)
    end_r, links = {}, []
    for r in net.reach_ids:
        n = int(net.reach_nodes[r][-1])
        if net.downstream[r] or n not in ends or n in sunk:
            continue
        q = reach_q.get(r, 0.0)
        r_link, info = sea_link_at_own_level(
            mesh,
            net.node_x[n],
            net.node_y[n],
            width[n],
            float(ends[n]),
            float(bed[n]),
            float((q_end or reach_q).get(r, q)),
            inside,
        )
        if r_link is not None and np.isfinite(r_link):
            end_r[n] = r_link
        links.append(
            {
                "node": n,
                "reach": r,
                **info,
                "r_link": r_link,
                "dh_cm": 100 * r_link * q * abs(q)
                if r_link is not None and np.isfinite(r_link)
                else np.nan,
            }
        )
    gvf["end_r"] = end_r
    _, k_cell = mesh.tree.query(np.c_[net.node_x, net.node_y])
    gvf["mouth"] = {}
    for (
        p,
        arms,
    ) in bif.items():  # a side arm starts where it leaves the main arm's corridor
        main_arm = max(arms, key=lambda a: reach_q.get(a, 0.0))
        j = net.reach_nodes[main_arm][0]
        for a in arms:
            if a == main_arm:
                continue
            edge = 0.5 * width[j] + 0.5 * np.sqrt(2.0) * mesh.size[k_cell[j]]
            d_line = net.reach_line[main_arm].project(
                net.reach_line[a].interpolate(edge)
            )
            gvf["mouth"][a] = (
                main_arm,
                float(
                    np.interp(d_line, net.reach_chainage[main_arm], chainage[main_arm])
                ),
            )
    level_routed, _ = forward(net, bed, width, reach_q, n_reach, ends, **gvf)
    level, shares, sweeps = _balance_splits(
        net, bed, width, ends, n_reach, gvf, up, bif, shares0, seed
    )
    q = accumulate(net, up, shares, seed)
    pad = (
        np.full(n_nodes - net.n_nodes, np.nan)
        if n_nodes > net.n_nodes
        else np.array([])
    )
    return GvfPass(
        level_m=np.r_[level, pad],
        level_routed_m=np.r_[level_routed, pad],
        n_eff=np.r_[n_node, pad],
        reach_q_routed=reach_q,
        reach_q=q,
        reach_f=pd.DataFrame(finfo),
        sea_links=pd.DataFrame(links),
        sweeps=sweeps,
    )


def _balance_splits(net, bed, width, ends, n_reach, gvf, up, bif, shares0, seed):
    # Bisect each bifurcation's share until its arms start at the same level, downstream first.
    mouth = gvf.get("mouth", {})

    def gap(start, a0, a1):
        def eff(a):
            if a in mouth:
                return start[a] - start[("mouth", a)] + start[mouth[a][0]]
            return start[a]

        return eff(a0) - eff(a1)

    shares = {p: dict(s) for p, s in shares0.items()}
    twins = {
        p: [t for t in bif if t != p and sorted(bif[t]) == sorted(bif[p])] for p in bif
    }

    def arm_gap(p, a0, ak, x, total):
        shares[p] = {**shares[p], a0: x * total, ak: (1.0 - x) * total}
        for t in twins[p]:
            shares[t] = dict(shares[p])
        only = downstream_closure(net, (a0, ak), mouth)
        _, start = forward(
            net,
            bed,
            width,
            accumulate(net, up, shares, seed),
            n_reach,
            ends,
            **gvf,
            only=only,
        )
        return gap(start, a0, ak)

    order = [p for p in reversed(net.reach_ids) if p in bif]
    order = [
        p for i, p in enumerate(order) if not any(t in order[:i] for t in twins[p])
    ]
    pinned, sweeps = set(), []
    level = None
    for sweep in range(MAX_SWEEPS):
        before = {p: dict(shares[p]) for p in order}
        for p in order:
            a0 = bif[p][0]
            for ak in bif[p][1:]:
                if (p, ak) in pinned:
                    continue
                total = shares[p][a0] + shares[p][ak]
                lo, hi = 1e-4, 1 - 1e-4
                g_lo, g_hi = (
                    arm_gap(p, a0, ak, lo, total),
                    arm_gap(p, a0, ak, hi, total),
                )
                if (
                    g_lo > 0 or g_hi < 0
                ):  # no balance inside (0, 1): one arm takes (almost) all
                    arm_gap(p, a0, ak, lo if g_lo > 0 else hi, total)
                    if sweep == 0:
                        pinned.add((p, ak))
                    continue
                for _ in range(BISECT_STEPS):
                    mid = 0.5 * (lo + hi)
                    if arm_gap(p, a0, ak, mid, total) > 0:
                        hi = mid
                    else:
                        lo = mid
                    if hi - lo < SHARE_TOL:
                        break
                arm_gap(p, a0, ak, 0.5 * (lo + hi), total)
        q = accumulate(net, up, shares, seed)
        level, start = forward(net, bed, width, q, n_reach, ends, **gvf)
        worst = max(
            (abs(gap(start, arms[0], a)) for arms in bif.values() for a in arms[1:]),
            default=0.0,
        )
        sweeps.append({"sweep": sweep, "max_arm_level_difference_m": worst})
        if worst < TOL_M:
            break
        if (
            max(
                (abs(shares[p][a] - before[p][a]) for p in order for a in bif[p]),
                default=0.0,
            )
            < SHARE_TOL
        ):
            break
    if level is None:  # no bifurcation
        level, _ = forward(
            net, bed, width, accumulate(net, up, shares, seed), n_reach, ends, **gvf
        )
    return level, shares, sweeps


def burned_reach_widths(
    rivers: pd.DataFrame, burned_subgrid_path: Path
) -> dict[str, float]:
    """Return per reach the burned channel width (m): burned subgrid area nearest the reach / its length.

    rivers: reach_id, width and a line geometry in the raster's CRS. Reaches shorter than
    BURN_MIN_LENGTH_M pick up junction pixels and take their width plus the median offset of the others.
    """
    import geopandas as gpd
    import rasterio.mask

    riv = gpd.GeoDataFrame(rivers).reset_index(drop=True)
    tree = shapely.STRtree(riv.geometry.values)
    with rasterio.open(burned_subgrid_path) as src:
        if riv.crs is not None and riv.crs != src.crs:
            riv = riv.to_crs(src.crs)
        res = abs(src.transform.a)
        burned = []
        for r in riv.itertuples():
            try:
                arr, tr = rasterio.mask.mask(
                    src,
                    [r.geometry.buffer(r.width * 1.5 + 3 * res)],
                    crop=True,
                    filled=True,
                    nodata=np.nan,
                )
            except ValueError:  # reach outside the burn raster
                burned.append(np.nan)
                continue
            ok = np.isfinite(arr[0]) & (
                (arr[0] != src.nodata) if src.nodata is not None else True
            )
            rr, cc = np.nonzero(ok)
            if not len(rr):
                burned.append(np.nan)
                continue
            xs, ys = rasterio.transform.xy(tr, rr, cc)
            own = tree.query_nearest(
                shapely.points(xs, ys), return_distance=False, all_matches=False
            )[1]
            burned.append(
                int(np.sum(riv.reach_id.values[own] == r.reach_id))
                * res
                * res
                / r.geometry.length
            )
    burned = np.asarray(burned, float)
    width = riv.width.to_numpy(float)
    long_ = riv.geometry.length.to_numpy() >= BURN_MIN_LENGTH_M
    offset = float(np.nanmedian((burned - width)[long_]))
    used = np.where(long_ & np.isfinite(burned), burned, width + offset)
    return dict(zip(riv.reach_id.astype(str), used))


def conveyance_widths(net, width, burned: dict[str, float]) -> np.ndarray:
    """Return the node conveyance width: its reach's burned width; a junction node keeps the largest."""
    out = np.zeros(net.n_nodes)
    for r in net.reach_ids:
        ids = np.asarray(net.reach_nodes[r])
        out[ids] = np.maximum(out[ids], burned[r] if r in burned else width[ids])
    return np.where(out > 0, out, width)


class GvfNotConverged(RuntimeError):
    """The GVF passes stopped at MAX_PASSES with a node still moving more than PASS_TOL_M."""


def gvf_levels(
    net,
    bed,
    width,
    reach_q,
    n0,
    ends,
    chainage,
    mesh: MeshConveyance,
    burned: dict[str, float],
    froude_cap: float,
    max_step_m: float,
) -> tuple[GvfPass, pd.DataFrame]:
    """Return the last pass and one row per pass; passes repeat until no node moves more than PASS_TOL_M.

    Raises GvfNotConverged when MAX_PASSES passes do not get there.

    Node conveyance width: the reach's burned width. Each pass takes the grid factors at a relaxed
    level, PASS_RELAXATION x the previous pass's levels + the rest x the level that pass took them at
    (the plain previous levels made two arms swap discharge pass after pass, 4267691), and each sea
    link's head from the previous pass's balanced discharge.
    """
    w = conveyance_widths(net, width, burned)
    level_prev, level_f, result, rows = None, None, None, []
    for k in range(1, MAX_PASSES + 1):
        result = solve_pass(
            net,
            bed,
            w,
            width,
            reach_q,
            n0,
            ends,
            chainage,
            mesh,
            froude_cap,
            max_step_m,
            level_f=level_f,
            q_end=result.reach_q if result is not None else None,
        )
        change = (
            float(np.nanmax(np.abs(result.level_m - level_prev)))
            if level_prev is not None
            else np.nan
        )
        rows.append(
            {
                "pass": k,
                "max_level_change_m": change,
                "max_arm_level_difference_m": result.sweeps[-1][
                    "max_arm_level_difference_m"
                ]
                if result.sweeps
                else 0.0,
            }
        )
        log.info(f"GVF pass {k}: max level change {change:.4f} m")
        if np.isfinite(change) and change <= PASS_TOL_M:
            return result, pd.DataFrame(rows)
        level_prev = result.level_m
        level_f = (
            level_prev
            if level_f is None
            else PASS_RELAXATION * level_prev + (1.0 - PASS_RELAXATION) * level_f
        )
    last = rows[-1]
    msg = (
        f"GVF not converged after {MAX_PASSES} passes: the last pass still moves a node "
        f"{last['max_level_change_m']:.3f} m (tolerance {PASS_TOL_M} m), largest arm level "
        f"difference {last['max_arm_level_difference_m']:.2f} m. Its crests and exit rating "
        "are not used; no SFINCS run starts on this basin."
    )
    log.warning(msg)
    raise GvfNotConverged(msg)


def sfincs_node_levels(net, width, map_path: Path) -> pd.DataFrame:
    """Return per node the median end and maximum SFINCS level of the wet cells in its section.

    A node's section: cells whose centre lies within half the node width plus half the cell size.
    """
    with xr.open_dataset(map_path) as d:
        x, y = d["mesh2d_face_x"].values, d["mesh2d_face_y"].values
        zs = d["zs"].isel(time=-1).values
        zsmax = (
            d["zsmax"].max("timemax").values
            if "zsmax" in d
            else d["zs"].max("time").values
        )
        fn = d["mesh2d_face_nodes"].values
        fn = np.where(np.isfinite(fn) & (fn >= 0), fn, fn[:, :1]).astype(int)
        fn = fn - int(d["mesh2d_face_nodes"].attrs.get("start_index", 0))
        nx = d["mesh2d_node_x"].values[fn]
    size = nx.max(axis=1) - nx.min(axis=1)
    zs = np.where(zs > -1000, zs, np.nan)
    zsmax = np.where(zsmax > -1000, zsmax, np.nan)
    tree = cKDTree(np.c_[net.node_x, net.node_y])
    dist, idx = tree.query(np.c_[x, y])
    sel = (dist <= width[idx] / 2 + size / 2) & np.isfinite(zs)
    df = pd.DataFrame({"node": idx[sel], "zs_end_m": zs[sel], "zsmax_m": zsmax[sel]})
    return df.groupby("node").median()


def level_stats(diff_m: pd.Series, buffer_m: float) -> dict:
    """Bias, MAE, p95 |diff| (m) and the share below -buffer_m of a GVF - SFINCS difference."""
    d = diff_m.dropna()
    if d.empty:
        return {"n": 0}
    return {
        "n": int(len(d)),
        "bias_m": float(d.mean()),
        "mae_m": float(d.abs().mean()),
        "p95_abs_m": float(d.abs().quantile(0.95)),
        "max_abs_m": float(d.abs().max()),
        "share_below_buffer": float((d < -buffer_m).mean()),
    }


def weir_edge_levels(
    edges, net, level, width, mesh: MeshConveyance, max_cells: float = 2.0
) -> pd.DataFrame:
    """Return per weir edge its nearest GVF node and level.

    Edges farther than half the node width plus max_cells cells from every node
    (coast, floodplain) get NaN.
    """
    mid = edges.geometry.interpolate(0.5, normalized=True)
    mx, my = mid.x.to_numpy(), mid.y.to_numpy()
    ok = np.isfinite(level)
    nodes = np.flatnonzero(ok)
    dist, k = cKDTree(np.c_[net.node_x[nodes], net.node_y[nodes]]).query(np.c_[mx, my])
    node = nodes[k]
    cell = mesh.size[mesh.tree.query(np.c_[mx, my])[1]]
    near = dist <= width[node] / 2 + max_cells * cell
    return pd.DataFrame(
        {
            "node": np.where(near, node, -1),
            "distance_m": dist,
            "gvf_level_m": np.where(near, level[node], np.nan),
        },
        index=edges.index,
    )


def channel_level_field(
    grid,
    channel_water: np.ndarray,
    bed_m: np.ndarray,
    net,
    level: np.ndarray,
    width: np.ndarray,
    max_cells: float = 2.0,
) -> np.ndarray:
    """Return the GVF level on each channel-water pixel of ``grid``, NaN elsewhere.

    A pixel takes the level of the nearest node in its own 8-connected channel-water component,
    so water reaches a node through water, never across land. A node joins the component of the
    nearest channel-water pixel within half its width plus max_cells pixels. NaN where no node
    joins the component or the pixel's bed (``bed_m``, e.g. cell zmin) is not below that level.
    """
    from scipy.ndimage import distance_transform_edt

    labels, _ = grid.connected_components(channel_water)
    px = float(grid.cell_size_m)
    dist_px, (near_r, near_c) = distance_transform_edt(
        ~channel_water, return_indices=True
    )
    inv = ~grid.transform
    col, row = inv * (np.asarray(net.node_x, float), np.asarray(net.node_y, float))
    r, c = np.floor(row).astype(int), np.floor(col).astype(int)
    inside = (
        (r >= 0)
        & (r < labels.shape[0])
        & (c >= 0)
        & (c < labels.shape[1])
        & np.isfinite(level)
    )
    node_label = np.zeros(len(level), dtype=labels.dtype)
    ri, ci = r[inside], c[inside]
    reach = (
        dist_px[ri, ci] * px <= np.asarray(width, float)[inside] / 2 + max_cells * px
    )
    node_label[np.flatnonzero(inside)[reach]] = labels[near_r[ri, ci], near_c[ri, ci]][
        reach
    ]

    out = np.full(labels.shape, np.nan)
    rows, cols = np.nonzero(channel_water)
    lab = labels[rows, cols]
    xs, ys = grid.transform * (cols + 0.5, rows + 0.5)
    for comp in np.unique(node_label[node_label > 0]):
        nodes = np.flatnonzero(node_label == comp)
        sel = lab == comp
        _, k = cKDTree(np.c_[net.node_x[nodes], net.node_y[nodes]]).query(
            np.c_[xs[sel], ys[sel]]
        )
        out[rows[sel], cols[sel]] = level[nodes[k]]
    return np.where(out > bed_m, out, np.nan)


def idw_levels(x, y, point_x, point_y, point_level_m, n_points: int) -> np.ndarray:
    """Return the n nearest points' inverse-distance mean level at each (x, y).

    Weights 1/d, d floored at 1 m.
    """
    px, py, pl = (np.asarray(a, float) for a in (point_x, point_y, point_level_m))
    if not len(pl):
        raise ValueError("idw_levels: no points")
    x, y = np.asarray(x, float), np.asarray(y, float)
    k = min(int(n_points), len(pl))
    d, j = cKDTree(np.c_[px, py]).query(np.c_[x, y], k=k)
    d, j = np.reshape(d, (len(x), k)), np.reshape(j, (len(x), k))
    w = 1.0 / np.maximum(d, 1.0)
    return (w * pl[j]).sum(1) / w.sum(1)


def coastal_level_field(
    grid, mask: np.ndarray, station_x, station_y, station_level_m, n_stations: int
) -> np.ndarray:
    """Return ``idw_levels`` of the n nearest stations on ``mask`` pixels of ``grid``, NaN elsewhere."""
    rows, cols = np.nonzero(mask)
    xs, ys = grid.transform * (cols + 0.5, rows + 0.5)
    out = np.full(mask.shape, np.nan)
    out[rows, cols] = idw_levels(
        xs, ys, station_x, station_y, station_level_m, n_stations
    )
    return out
