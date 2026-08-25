"""Progressive-collapse simulation under monotonically increasing load.

Because the per-topology analysis is linear, every response quantity (nodal
displacement, member force, utilisation) scales linearly with the applied load
for a fixed set of alive members.  We therefore solve each topology ONCE at a
unit reference load and obtain exact "per-unit-load" quantities, from which the
load that first drives any member to failure (utilisation = 1) is  1 / u_i  and
the load that first reaches the displacement limit is  d_max / d_i.

Algorithm (monotonic load control):
  1. Solve current topology at unit load.
  2. next member failure load  = min_i 1/u_i   ;  displacement-limit load = d_max/d_i
  3. the smaller governs the next event.
       - displacement limit first  -> global collapse (excessive displacement)
       - member failure first       -> remove that member, continue
  4. Global collapse also when the free system becomes singular (mechanism /
     lost load path) or when more than a configured fraction of members is lost.
  5. maximum_supported_load = the highest load carried before collapse.
"""
from __future__ import annotations

import time

import numpy as np

from failure import member_utilisation
from fem import solve


class Segment:
    """A stable load range [L_start, L_end) with a fixed alive-member set.
    Response at load L in the range = per-unit response * L."""

    __slots__ = ("L_start", "L_end", "alive", "u_per_unit",
                 "util_per_unit", "axial_per_unit", "disp_per_unit")

    def __init__(self, L_start, L_end, alive, u_per_unit,
                 util_per_unit, axial_per_unit, disp_per_unit):
        self.L_start = L_start
        self.L_end = L_end
        self.alive = alive
        self.u_per_unit = u_per_unit
        self.util_per_unit = util_per_unit
        self.axial_per_unit = axial_per_unit
        self.disp_per_unit = disp_per_unit


class SimulationResult:
    def __init__(self, structure, material):
        self.structure = structure
        self.material = material
        self.segments = []           # list[Segment]
        self.events = []             # list[dict(load, member, mode, cascade)]
        self.initial_failure_load = None
        self.collapse_load = 0.0     # maximum supported load [N]
        self.collapse_reason = ""
        self.max_displacement = 0.0
        self.max_stress = 0.0
        self.first_failed_member = None
        self.steps = []
        self.computation_time = 0.0
        self.numerical_warnings = []

    # ---- render-time state ------------------------------------------------
    def _render_segments(self):
        """Segments with positive load width (exclude zero-width cascade jumps
        that all occur at the collapse load)."""
        rs = [s for s in self.segments if s.L_end > s.L_start + 1e-12]
        return rs or self.segments[:1]

    def state_at(self, L):
        """Return (disp Nx2 [m], util-by-member dict, broken-member set,
        collapsed bool) at applied load L.

        Displacement comes from the *stable* topology active at load L (a
        positive-width segment), so it is the physical elastic deflection, not
        the runaway deflection of the post-failure mechanism.  Members that have
        already failed at a load < L are reported as broken; once the structure
        has collapsed, every failed member is broken.
        """
        rsegs = self._render_segments()
        collapsed = L >= self.collapse_load
        Lq = min(L, self.collapse_load)
        seg = rsegs[0]
        for s in rsegs:
            if s.L_start <= Lq <= s.L_end:
                seg = s
                break
            if Lq >= s.L_start:
                seg = s
        u = np.asarray(seg.u_per_unit).reshape(-1, 3)
        disp = u[:, :2] * Lq
        if collapsed:
            broken = set(e["member"] for e in self.events)
        else:
            broken = set(e["member"] for e in self.events
                         if e["load"] < Lq - 1e-9)
        util = {m: seg.util_per_unit[m] * Lq for m in seg.alive}
        return disp, util, broken, collapsed

    def to_dict(self):
        s = self.structure
        lengths = s.member_lengths()
        return dict(
            name=s.name,
            n_nodes=s.n_nodes,
            n_members=s.n_members,
            node_coordinates=s.nodes.tolist(),
            members=[list(m) for m in s.members],
            total_length=float(lengths.sum()),
            member_area=float(s.area),
            section_inertia=float(s.inertia),
            total_material_volume=float(s.total_volume()),
            total_mass=float(s.total_mass(self.material.density)),
            material=dict(name=self.material.name, E=self.material.E,
                          nu=self.material.nu, density=self.material.density,
                          failure_stress=self.material.failure_stress),
            pin_node=s.pin_node, roller_node=s.roller_node,
            load_nodes=s.load_nodes, load_weights=s.load_weights,
            initial_failure_load=self.initial_failure_load,
            maximum_supported_load=self.collapse_load,
            collapse_reason=self.collapse_reason,
            max_displacement=self.max_displacement,
            max_stress=self.max_stress,
            first_failed_member=self.first_failed_member,
            n_failure_events=len(self.events),
            events=self.events,
            steps=self.steps,
            computation_time=self.computation_time,
            numerical_warnings=self.numerical_warnings,
        )


def _reference_load_vector(structure, direction):
    """Unit total load (1 N) distributed to the load nodes by weight."""
    ndof = 3 * structure.n_nodes
    F = np.zeros(ndof)
    d = np.asarray(direction, float)
    d = d / np.linalg.norm(d)
    for node, w in zip(structure.load_nodes, structure.load_weights):
        F[3 * node + 0] += w * d[0]
        F[3 * node + 1] += w * d[1]
    return F


def simulate_structure(structure, material, failure_cfg, direction,
                       load_step_n=100.0):
    """Run the progressive-collapse simulation for one structure."""
    t0 = time.perf_counter()
    res = SimulationResult(structure, material)

    E = material.E
    A = structure.area
    I = structure.inertia
    fibre_c = structure.fibre_c
    fail_stress = material.failure_stress
    consider_buckling = bool(failure_cfg.get("consider_euler_buckling", True))
    K_eff = float(failure_cfg.get("effective_length_factor", 1.0))
    max_disp = float(failure_cfg.get("maximum_displacement_m", 0.15))
    max_frac = float(failure_cfg.get("max_removed_member_fraction", 0.5))

    Fref = _reference_load_vector(structure, direction)
    load_dofs = [3 * n + 1 for n in structure.load_nodes]  # vertical dof(s)

    alive = list(range(structure.n_members))
    n_total = structure.n_members
    L_render = 0.0
    removed = []
    max_iter = n_total + 5

    for _ in range(max_iter):
        alive_pairs = [structure.members[m] for m in alive]
        sol = solve(structure, alive_pairs, E, A, I, Fref)

        if sol["singular"]:
            res.collapse_load = L_render
            res.collapse_reason = ("mechanism_singular" if L_render > 0
                                   else "initial_singular")
            if L_render == 0:
                res.numerical_warnings.append(
                    "initial stiffness singular for %s" % structure.name)
            break

        u = sol["u"]
        # per-unit utilisation for each alive member
        utils = np.zeros(len(alive))
        axials = np.zeros(len(alive))
        details = [None] * len(alive)
        for k, (m, i, j, L, axial, Mi, Mj) in enumerate(sol["member_results"]):
            util, det = member_utilisation(
                axial, Mi, Mj, A, I, fibre_c, fail_stress, E, L,
                consider_buckling=consider_buckling, K_eff=K_eff)
            utils[k] = util
            axials[k] = axial
            details[k] = det

        # per-unit displacement magnitude at the load point (vertical)
        disp_per_unit = max(abs(u[d]) for d in load_dofs)

        with np.errstate(divide="ignore"):
            fail_loads = np.where(utils > 0, 1.0 / utils, np.inf)
        k_min = int(np.argmin(fail_loads))
        L_member = float(fail_loads[k_min])
        L_disp = max_disp / disp_per_unit if disp_per_unit > 0 else np.inf
        L_event = min(L_member, L_disp)

        # record a render segment covering [L_render, seg_end]
        seg_end = max(L_event, L_render)
        util_map = {alive[k]: float(utils[k]) for k in range(len(alive))}
        axial_map = {alive[k]: float(axials[k]) for k in range(len(alive))}
        res.segments.append(Segment(
            L_render, seg_end, list(alive), u.tolist(),
            util_map, axial_map, disp_per_unit))

        if L_disp <= L_member:
            # displacement limit governs -> global collapse
            res.collapse_load = max(L_render, L_disp)
            res.collapse_reason = "excessive_displacement"
            L_render = res.collapse_load
            break

        # otherwise a member fails
        m_star = alive[k_min]
        det = details[k_min]
        mode = "buckling" if det["util_buckling"] >= det["util_stress"] else "stress"
        cascade = L_member < L_render
        event_load = max(L_member, L_render)
        i, j = structure.members[m_star]
        res.events.append(dict(load=float(event_load), member=int(m_star),
                               node_i=int(i), node_j=int(j),
                               mode=mode, cascade=bool(cascade)))
        if res.initial_failure_load is None:
            res.initial_failure_load = float(event_load)
            res.first_failed_member = dict(member=int(m_star),
                                           node_i=int(i), node_j=int(j),
                                           mode=mode)
        L_render = max(L_render, L_member)
        removed.append(m_star)
        alive.remove(m_star)

        if len(removed) / n_total > max_frac:
            res.collapse_load = L_render
            res.collapse_reason = "progressive_member_loss"
            break
        if len(alive) == 0:
            res.collapse_load = L_render
            res.collapse_reason = "all_members_failed"
            break
    else:
        res.collapse_load = L_render
        res.collapse_reason = "max_iterations"
        res.numerical_warnings.append("reached max iterations")

    if res.collapse_load == 0.0 and res.collapse_reason == "":
        res.collapse_load = L_render

    # final peak-state metrics: use the stable topology active AT the collapse
    # load (physical elastic deflection, not the post-failure mechanism runaway)
    if res.segments:
        rsegs = res._render_segments()
        Lc = res.collapse_load
        peak = rsegs[0]
        for s in rsegs:
            if s.L_start <= Lc <= s.L_end:
                peak = s
                break
            if Lc >= s.L_start:
                peak = s
        u = np.asarray(peak.u_per_unit).reshape(-1, 3)
        res.max_displacement = float(
            np.max(np.linalg.norm(u[:, :2] * Lc, axis=1)))
        res.max_stress = float(
            max((peak.util_per_unit[m] for m in peak.alive), default=0.0)
            * Lc * fail_stress)

    # sampled load steps for JSON/CSV output
    res.steps = _sample_steps(res, structure, fail_stress, load_step_n, load_dofs)
    res.computation_time = time.perf_counter() - t0
    return res


def _sample_steps(res, structure, fail_stress, load_step_n, load_dofs):
    steps = []
    Lc = res.collapse_load
    if Lc <= 0:
        return steps
    n = max(2, int(np.ceil(Lc / load_step_n)) + 1)
    loads = np.linspace(0.0, Lc, n)
    rsegs = res._render_segments()
    for L in loads:
        disp, util, broken, collapsed = res.state_at(L)
        Lq = min(L, Lc)
        seg = rsegs[0]
        for s in rsegs:
            if s.L_start <= Lq <= s.L_end:
                seg = s
                break
            if Lq >= s.L_start:
                seg = s
        uu = np.asarray(seg.u_per_unit)
        load_disp = max(abs(uu[d] * Lq) for d in load_dofs)
        max_u = max((util[m] for m in seg.alive if m not in broken),
                    default=0.0)
        steps.append(dict(
            load=float(L),
            load_point_displacement=float(load_disp),
            max_utilisation=float(max_u),
            max_combined_stress=float(max_u * fail_stress),
            n_alive_members=structure.n_members - len(broken),
            n_failed_members=len(broken),
        ))
    return steps


def run_all(structures, material, failure_cfg, direction, load_step_n=100.0):
    results = [simulate_structure(s, material, failure_cfg, direction, load_step_n)
               for s in structures]
    # ranking by maximum supported load (descending)
    order = sorted(range(len(results)),
                   key=lambda k: results[k].collapse_load, reverse=True)
    ranking = {}
    for rank, k in enumerate(order, start=1):
        ranking[results[k].structure.name] = rank
    return results, ranking
