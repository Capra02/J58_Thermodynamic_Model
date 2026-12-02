"""Import of the compressor and turbine maps used by the off-design script.

The map files (CompressorMap.txt, TurbineMap.txt) use the NASA "Map Collection"
text format (id 99). After a few header lines, each section starts with a name
(e.g. "Mass Flow") followed by a size token ``n_speed.n_beta`` and the table:
the first row lists the beta values, then one row per corrected speed line with
the speed followed by one value per beta. In these files the size token counts
one extra row and column, so the effective table sizes are n_speed-1 and
n_beta-1 (the parser verifies the token count and falls back accordingly).

Map coordinates are corrected (referenced) quantities:

    corrected speed  Nc = N / sqrt(T_total / T_ref)
    corrected flow   wc = m_dot * sqrt(T_total / T_ref) / (P_total / P_ref)

with T_ref = 288.15 K and P_ref = 101325 Pa (standard day, defined once in
ideal_gas.py as T_REF/P_REF together with corrected_speed/corrected_flow).
The flow values stored in the map are in the map's own reference units, so the
caller has to scale the physical corrected flow to those units before the
lookup.

Compressor map: pick Nc and beta -> read corrected flow, pressure ratio and
efficiency. Beta parametrizes each speed line from the choke side (beta = 0,
max flow and min pressure ratio) to the surge side (beta = 1, min flow and
max pressure ratio).

Turbine map: at fixed Nc the pressure ratio spans [PR_min, PR_max] as beta goes
from 0 to 1, i.e. PR = PR_min(Nc) + beta * (PR_max(Nc) - PR_min(Nc)); from
(Nc, beta) read the corrected flow parameter and the efficiency.

Scaling to the design point: the maps are generic, so anchor them to the engine
with map.scaled(design_flow, design_pr, design_eta, beta=beta_dp). At design the
corrected speed is Nc = 1 by definition; beta_dp defaults to the reference point
written in the file header (0.6 for the compressor "Standard" map, 0.5 for the
turbine "Jet" map). The scaled map reproduces the design flow, pressure ratio
and efficiency exactly at (1, beta_dp) and keeps the map shape elsewhere: flow
and efficiency are multiplied by a constant factor, PR is scaled as
PR = 1 + s_pr * (PR_map - 1). The flow scale factor also absorbs the map's own
flow units, so the design corrected flow can be expressed in any units.
"""

import math
import sys
from collections.abc import Callable, Iterator
from dataclasses import dataclass
from pathlib import Path

import numpy as np

MAP_DIR = Path(__file__).resolve().parent
ROOT = MAP_DIR.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))  # project root, where ideal_gas.py lives

# The corrected quantities have a single definition in ideal_gas.py (shared
# with the design cycle); they are re-exported here for the off-design scripts

# Reference (standard-day) conditions used to correct speeds and mass flows
# for the compressor/turbine maps
T_REF = 288.15  # K, standard-day reference temperature
P_REF = 101325.0  # Pa, standard-day reference pressure


def corrected_speed(n_physical, t_total, t_ref=T_REF):
    """Physical shaft speed referred to the map reference temperature"""
    return n_physical / math.sqrt(t_total / t_ref)

def corrected_flow(m_dot, t_total, p_total, p_ref=P_REF, t_ref=T_REF):
    """Mass flow referred to the map reference conditions (corrected flow)"""
    return m_dot * math.sqrt(t_total / t_ref) / (p_total / p_ref)

__all__ = [
    "MAP_DIR",
    "P_REF",
    "T_REF",
    "CompressorMap",
    "MapSection",
    "ScaledCompressorMap",
    "ScaledTurbineMap",
    "TurbineMap",
    "corrected_flow",
    "corrected_speed",
    "load_compressor_map",
    "load_turbine_map",
]


@dataclass
class MapSection:
    """One section of a map file: values[i, j] at speed speeds[i] and beta betas[j]."""

    name: str
    speeds: np.ndarray  # corrected speed lines N/N_ref, shape (n_speeds,)
    betas: np.ndarray  # beta lines, shape (n_betas,)
    values: np.ndarray  # table, shape (n_speeds, n_betas)


def _parse_section(name: str, tokens: list) -> MapSection:
    """Parse the token stream of one map section into a MapSection."""
    head = float(tokens[0])
    s_decl = int(head)
    b_decl = round((head - s_decl) * 1000)
    n = len(tokens) - 1
    size = None
    for s in (s_decl, s_decl - 1):
        for b in (b_decl, b_decl - 1):
            if s >= 1 and b >= 1 and s * (b + 1) + b == n:
                size = (s, b)
    if size is None:
        raise ValueError(f"section {name!r}: cannot parse size token {head} with {n} values")
    s, b = size
    betas = np.array(tokens[1:1 + b], dtype=float)
    table = np.array(tokens[1 + b:], dtype=float).reshape(s, b + 1)
    return MapSection(name, table[:, 0], betas, table[:, 1:])


def _read_sections(path: Path) -> tuple:
    """Split a map file into its sections; returns (title, {section name: MapSection})."""
    title = ""
    sections = {}
    name = None
    tokens = []
    with open(path, encoding="utf-8", errors="replace") as f:
        lines = f.read().replace("\r\n", "\n").split("\n")
    for line in lines:
        line = line.strip()
        if not line:
            continue
        if line[0].isalpha():
            if name is not None and tokens:
                sections[name] = _parse_section(name, tokens)
            name = line
            tokens = []
        elif name is not None:
            tokens.extend(line.split())
        elif line.startswith("99"):
            title = line
    if name is not None and tokens:
        sections[name] = _parse_section(name, tokens)
    return title, sections


def _lookup(section: MapSection, speed: float, beta: float) -> float:
    """Bilinear lookup of a section at corrected speed and beta, clamped to the map edges."""
    rows = [np.interp(beta, section.betas, section.values[i]) for i in range(len(section.speeds))]
    return float(np.interp(speed, section.speeds, rows))


def _solve_beta(value_at: Callable[[float, float], float], n: float, target: float) -> float:
    """Beta in [0, 1] such that value_at(n, beta) == target, for a lookup monotonic in beta."""
    lo, hi = 0.0, 1.0
    f_lo = value_at(n, lo) - target
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        f_mid = value_at(n, mid) - target
        if (f_mid > 0) == (f_lo > 0):
            lo, f_lo = mid, f_mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


@dataclass
class CompressorMap:
    """Compressor map: lookup of corrected flow, pressure ratio and efficiency at (Nc, beta)."""

    sections: dict
    title: str = ""

    def mass_flow(self, n: float, beta: float) -> float:
        """Corrected mass flow (map units) at corrected speed n and beta."""
        return _lookup(self.sections["Mass Flow"], n, beta)

    def pressure_ratio(self, n: float, beta: float) -> float:
        """Total pressure ratio at corrected speed n and beta."""
        return _lookup(self.sections["Pressure Ratio"], n, beta)

    def efficiency(self, n: float, beta: float) -> float:
        """Isentropic efficiency at corrected speed n and beta."""
        return _lookup(self.sections["Efficiency"], n, beta)

    def beta_from_flow(self, n: float, w: float) -> float:
        """Beta at corrected speed n whose corrected mass flow equals w (map units)."""
        return _solve_beta(self.mass_flow, n, w)

    def beta_from_pressure_ratio(self, n: float, pr: float) -> float:
        """Beta at corrected speed n whose pressure ratio equals pr."""
        return _solve_beta(self.pressure_ratio, n, pr)

    def scaled(self, design_flow: float, design_pr: float, design_eta: float,
               beta: float = 0.6, n: float = 1.0) -> ScaledCompressorMap:
        """Scale the map so that (n, beta) reproduces the engine design point.

        design_flow: design corrected mass flow (any units, they set the map flow units)
        design_pr:   design total pressure ratio
        design_eta:  design isentropic efficiency
        beta, n:     design point on the map; n = 1 by definition of corrected speed,
                     beta defaults to the header reference point (0.6)
        """
        w0 = self.mass_flow(n, beta)
        pr0 = self.pressure_ratio(n, beta)
        e0 = self.efficiency(n, beta)
        return ScaledCompressorMap(
            self, design_flow / w0, (design_pr - 1.0) / (pr0 - 1.0), design_eta / e0
        )

    def surge_line(self) -> tuple:
        """Surge boundary as (corrected mass flow, pressure ratio) arrays."""
        sec = self.sections["Surge Line"]
        return sec.betas.copy(), sec.values[0].copy()

    def speed_lines(self) -> Iterator[tuple]:
        """Yield (n, mass flow, pressure ratio, efficiency) arrays for each speed line."""
        mf = self.sections["Mass Flow"]
        pr = self.sections["Pressure Ratio"]
        et = self.sections["Efficiency"]
        for i, n in enumerate(mf.speeds):
            yield n, mf.values[i], pr.values[i], et.values[i]


@dataclass
class ScaledCompressorMap:
    """Compressor map anchored to the engine design point; lookups return physical values."""

    base: CompressorMap
    flow_scale: float  # multiplies the map corrected flow
    pr_scale: float  # scales PR - 1
    eta_scale: float  # multiplies the map efficiency

    def mass_flow(self, n: float, beta: float) -> float:
        """Design-scaled corrected mass flow at corrected speed n and beta."""
        return self.base.mass_flow(n, beta) * self.flow_scale

    def pressure_ratio(self, n: float, beta: float) -> float:
        """Design-scaled pressure ratio at corrected speed n and beta."""
        return 1.0 + (self.base.pressure_ratio(n, beta) - 1.0) * self.pr_scale

    def efficiency(self, n: float, beta: float) -> float:
        """Design-scaled isentropic efficiency at corrected speed n and beta."""
        return min(1.0, self.base.efficiency(n, beta) * self.eta_scale)

    def to_map_flow(self, w_corrected: float) -> float:
        """Physical corrected flow -> map flow units, to enter the base map lookup."""
        return w_corrected / self.flow_scale


@dataclass
class TurbineMap:
    """Turbine map: lookup at (Nc, beta); PR spans [PR_min, PR_max] over beta at fixed Nc."""

    sections: dict
    title: str = ""

    def mass_flow(self, n: float, beta: float) -> float:
        """Corrected flow parameter m_dot*sqrt(T)/P (map units) at corrected speed n and beta."""
        return _lookup(self.sections["Mass Flow"], n, beta)

    def efficiency(self, n: float, beta: float) -> float:
        """Isentropic efficiency at corrected speed n and beta."""
        return _lookup(self.sections["Efficiency"], n, beta)

    def beta_from_flow(self, n: float, w: float) -> float:
        """Beta at corrected speed n whose corrected flow parameter equals w (map units)."""
        return _solve_beta(self.mass_flow, n, w)

    def beta_from_pressure_ratio(self, n: float, pr: float) -> float:
        """Beta at corrected speed n whose pressure ratio equals pr."""
        return _solve_beta(self.pressure_ratio, n, pr)

    def scaled(self, design_flow: float, design_pr: float, design_eta: float,
               beta: float = 0.5, n: float = 1.0) -> ScaledTurbineMap:
        """Scale the map so that (n, beta) reproduces the engine design point.

        design_flow: design corrected flow parameter (any units, they set the map flow units)
        design_pr:   design expansion pressure ratio
        design_eta:  design isentropic efficiency
        beta, n:     design point on the map; n = 1 by definition of corrected speed,
                     beta defaults to the header reference point (0.5)
        """
        w0 = self.mass_flow(n, beta)
        pr0 = self.pressure_ratio(n, beta)
        e0 = self.efficiency(n, beta)
        return ScaledTurbineMap(
            self, design_flow / w0, (design_pr - 1.0) / (pr0 - 1.0), design_eta / e0
        )

    def pressure_ratio_limits(self, n: float) -> tuple:
        """(min, max) pressure ratio at corrected speed n."""
        lo = self.sections["Min Pressure Ratio"]
        hi = self.sections["Max Pressure Ratio"]
        return (
            float(np.interp(n, lo.betas, lo.values[0])),
            float(np.interp(n, hi.betas, hi.values[0])),
        )

    def pressure_ratio(self, n: float, beta: float) -> float:
        """Total pressure ratio (expansion ratio) at corrected speed n and beta."""
        pr_min, pr_max = self.pressure_ratio_limits(n)
        return pr_min + beta * (pr_max - pr_min)

    def speed_lines(self) -> Iterator[tuple]:
        """Yield (n, pressure ratio, mass flow, efficiency) arrays for each speed line."""
        mf = self.sections["Mass Flow"]
        et = self.sections["Efficiency"]
        for i, n in enumerate(mf.speeds):
            pr = np.array([self.pressure_ratio(n, b) for b in mf.betas])
            yield n, pr, mf.values[i], et.values[i]


@dataclass
class ScaledTurbineMap:
    """Turbine map anchored to the engine design point; lookups return physical values."""

    base: TurbineMap
    flow_scale: float  # multiplies the map corrected flow parameter
    pr_scale: float  # scales PR - 1
    eta_scale: float  # multiplies the map efficiency

    def mass_flow(self, n: float, beta: float) -> float:
        """Design-scaled corrected flow parameter at corrected speed n and beta."""
        return self.base.mass_flow(n, beta) * self.flow_scale

    def pressure_ratio(self, n: float, beta: float) -> float:
        """Design-scaled expansion pressure ratio at corrected speed n and beta."""
        return 1.0 + (self.base.pressure_ratio(n, beta) - 1.0) * self.pr_scale

    def efficiency(self, n: float, beta: float) -> float:
        """Design-scaled isentropic efficiency at corrected speed n and beta."""
        return min(1.0, self.base.efficiency(n, beta) * self.eta_scale)

    def to_map_flow(self, w_corrected: float) -> float:
        """Physical corrected flow parameter -> map units, to enter the base map lookup."""
        return w_corrected / self.flow_scale


def load_compressor_map(path: str | Path | None = None) -> CompressorMap:
    """Load the compressor map, by default from CompressorMap.txt next to this file."""
    path = Path(path) if path is not None else MAP_DIR / "CompressorMap.txt"
    title, sections = _read_sections(path)
    return CompressorMap(sections, title)


def load_turbine_map(path: str | Path | None = None) -> TurbineMap:
    """Load the turbine map, by default from TurbineMap.txt next to this file."""
    path = Path(path) if path is not None else MAP_DIR / "TurbineMap.txt"
    title, sections = _read_sections(path)
    return TurbineMap(sections, title)


if __name__ == "__main__":
    comp = load_compressor_map()
    turb = load_turbine_map()
    print(comp.title)
    for name, sec in comp.sections.items():
        print(f"  {name}: speeds {sec.speeds[0]:.3f}..{sec.speeds[-1]:.3f}, "
              f"betas {sec.betas[0]:.3f}..{sec.betas[-1]:.3f}, "
              f"values {sec.values.min():.4f}..{sec.values.max():.4f}")
    print(turb.title)
    for name, sec in turb.sections.items():
        print(f"  {name}: speeds {sec.speeds[0]:.3f}..{sec.speeds[-1]:.3f}, "
              f"betas {sec.betas[0]:.3f}..{sec.betas[-1]:.3f}, "
              f"values {sec.values.min():.4f}..{sec.values.max():.4f}")
    print(f"compressor @ N=1.0, beta=0.5: m={comp.mass_flow(1.0, 0.5):.3f}, "
          f"PR={comp.pressure_ratio(1.0, 0.5):.3f}, eta={comp.efficiency(1.0, 0.5):.4f}")
    print(f"turbine @ N=1.0, beta=0.5: PR={turb.pressure_ratio(1.0, 0.5):.3f}, "
          f"m={turb.mass_flow(1.0, 0.5):.4f}, eta={turb.efficiency(1.0, 0.5):.4f}")

    # example: scale the maps to a design point and check it is reproduced exactly
    comp_dp = comp.scaled(design_flow=110.0, design_pr=6.5, design_eta=0.90, beta=0.6)
    print(f"scaled compressor @ design point (N=1, beta=0.6): "
          f"m={comp_dp.mass_flow(1.0, 0.6):.3f}, PR={comp_dp.pressure_ratio(1.0, 0.6):.3f}, "
          f"eta={comp_dp.efficiency(1.0, 0.6):.4f}")
    turb_dp = turb.scaled(design_flow=3.10, design_pr=2.8, design_eta=0.90, beta=0.5)
    print(f"scaled turbine @ design point (N=1, beta=0.5): "
          f"m={turb_dp.mass_flow(1.0, 0.5):.4f}, PR={turb_dp.pressure_ratio(1.0, 0.5):.3f}, "
          f"eta={turb_dp.efficiency(1.0, 0.5):.4f}")
