"""Finite source-action and explicitly parameterized 5.5PN local coordinate choices."""
from dataclasses import dataclass

import numpy as np

from .generated import local_reaction_charts
from .recoil import recoil_accelerations
from .conventions import NONLINEAR_5PN_SECTORS


PHASING_SECTORS = ("ordinary_tail_5pn", *NONLINEAR_5PN_SECTORS, "local_5p5pn", "tail_of_tail_5p5pn")


def _archived_sh_coefficients():
    pi2 = np.pi**2
    finite = (
        -17278298/24255 + 189*pi2/8,
        36197716/363825 - 111*pi2/10,
        -8203837/311850 + 1463*pi2/120,
        934940903/1455300 - 591*pi2/16,
        1149*pi2/80 + 707345699/4365900,
        -9863*pi2/480 - 12088669/311850,
    )
    logs = (-2320/3, 736, -872/45, 560, -832/3, 464/3)
    return finite, logs


def _matched_sh_coefficients():
    # The acceleration Hessian in the physical 3PN Lagrangian has the
    # opposite sign from Fig. 3's potential (Foffa and Sturani 2011).
    pi2 = np.pi**2
    finite = (
        -16278838/24255 + 189*pi2/8,
        9923948/72765 - 111*pi2/10,
        1831859/311850 + 1463*pi2/120,
        777879383/1455300 - 591*pi2/16,
        1149*pi2/80 + 895819523/4365900,
        -9863*pi2/480 - 16576141/311850,
    )
    return finite, (400, -544/5, -152/3, -144, 64/15, 304/5)


@dataclass(frozen=True)
class LocalReactionChart:
    """A pointwise acceleration convention through 5.5PN.

    Action fixes the additional order-11 displacement to zero after the known
    transformations at grades 5, 7, and 9. Finite family takes six finite
    and six log coefficients in f40,f41,f50,g40,g41,g50 order. It includes
    the first-mass minimal-source conversion. archived_family reproduces the
    preceding three-dimensional dipole plus bare dimensional clock.
    """
    name: str
    finite: tuple = ()
    logarithmic: tuple = ()
    sectors: tuple = PHASING_SECTORS

    def __post_init__(self):
        if self.name not in ('action', 'finite_family', 'archived_family', 'matched_sh', 'archived_sh'):
            raise ValueError("Choose matched_sh, action, finite_family, archived_family, or archived_sh.")
        sectors = tuple(self.sectors)
        if len(set(sectors)) != len(sectors) or not set(sectors) <= set(PHASING_SECTORS):
            raise ValueError("Select distinct sector names from PHASING_SECTORS.")
        selected = tuple(name for name in PHASING_SECTORS if name in sectors)
        if not self.uses_matched_tail_map and selected != PHASING_SECTORS:
            raise ValueError("The fixed-history sector comparison uses the matched SH chart.")
        object.__setattr__(self, "sectors", selected)
        size = 0 if self.name == 'action' else 6
        for key in ('finite', 'logarithmic'):
            vals = np.asarray(getattr(self, key), dtype=float)
            if vals.shape != (size,) or not np.isfinite(vals).all():
                raise ValueError(f"{self.name} requires {size} finite real entries in {key}.")
            object.__setattr__(self, key, tuple(map(float, vals)))
        if self.uses_matched_tail_map:
            coefficients = (self.finite, self.logarithmic)
            if coefficients == _archived_sh_coefficients():
                # Older checkpoints contain the original name and both exact arrays.
                object.__setattr__(self, "name", "archived_sh")
            elif self.name == "archived_sh" or coefficients != _matched_sh_coefficients():
                raise ValueError("A matched chart requires its field-matched finite and logarithmic coefficients.")

    @property
    def uses_matched_tail_map(self):
        """Select the published tail worldline map and physical incoming data."""
        return self.name in ("matched_sh", "archived_sh")

    @classmethod
    def matched_sh(cls, *, sectors=PHASING_SECTORS):
        """Local SH two-body reaction at equal harmonic/IR lengths.

        Return the explicit coordinates so checkpoints retain the coefficients
        used for the trajectory. For sector comparisons, select a subset of
        PHASING_SECTORS at the same common length. The empty tuple retains
        the leading causal tail and the formally truncated local 4.5PN model.
        """
        finite, logs = _matched_sh_coefficients()
        return cls("matched_sh", finite, logs, sectors)

    @property
    def ordinary_tail(self):
        return "ordinary_tail_5pn" in self.sectors

    @property
    def cubic_tail(self):
        return "tail_of_tail_5p5pn" in self.sectors

    def acceleration(self, binary, position, velocity, pi_7, pi_9, common_length):
        """Complete local order-11 force in the selected chart with inherited recoil."""
        x, v = np.asarray(position), np.asarray(velocity)
        r = np.linalg.norm(x, axis=-1, keepdims=True)
        if x.shape != v.shape or x.shape[-1:] != (3,) or not np.all(np.isfinite(r) & (r > 0)):
            raise ValueError("Supply finite Cartesian phase space and positive separation.")
        if not (np.isfinite(v).all() and np.isfinite(common_length) and common_length > 0):
            raise ValueError("Supply finite velocity and a positive common length.")
        n = x/r
        args = (binary.G*binary.mass/r, np.sum(n*v, axis=-1, keepdims=True),
                np.sum(v*v, axis=-1, keepdims=True), binary.nu, np.log(r/common_length))
        if self.name == 'action':
            a, b = local_reaction_charts.action_force(*args)
        else:
            a, b = local_reaction_charts.family_force(*args, self.finite, self.logarithmic)
            if self.name == "finite_family" or self.uses_matched_tail_map:
                da, db = first_mass_conversion(*args)
                a, b = a + da, b + db
        # The static polynomial already contains all F_G and local momentum-flux terms.
        # These two independent inherited momenta enter linearly, and each occurs once.
        k9_next, _ = recoil_accelerations(binary,x,v,pi_9,0.,0.)
        _, k11 = recoil_accelerations(binary,x,v,pi_7,0.,0.)
        return (a*n+b*v)/(r*binary.c**11) + k9_next + k11

def first_mass_conversion(u, s, w, nu, log_r):
    """Newtonian Jacobi of the MS position shift minus the already included bare shell clock."""
    s2=s*s
    a_log = 2000*u*u + u*(16980*s2-6948*w) + 26460*s2*s2-26880*s2*w+5220*w*w
    a_fin = -60*u*u + u*(-2759*s2+147*w) - 4767*s2*s2+2216*s2*w+231*w*w
    b_log = 800*u*u + u*(8688*s2-1736*w) + 13440*s2*s2-10440*s2*w+936*w*w
    b_fin = -84*u*u + u*(-1781*s2+9*w) - 2683*s2*s2+888*s2*w+75*w*w
    factor=nu*u**4/3
    return -factor*s*(a_fin+log_r*a_log), factor*(b_fin+log_r*b_log)


@dataclass(frozen=True)
class PhasingAccuracy:
    """Select a specified 5.5PN radiation chart on the ordinary eccpn.evolve entry."""
    chart: LocalReactionChart
    rtol: float = 3e-10
    atol: float | None = None
    max_step: float | None = None
    remote_nodes: int = 32
    ordinary_scale: float | None = None

    def __post_init__(self):
        if not isinstance(self.chart,LocalReactionChart):
            raise TypeError("PhasingAccuracy needs an explicit LocalReactionChart.")
        numbers=[x for x in (self.rtol,self.atol,self.max_step,self.ordinary_scale) if x is not None]
        if (not all(np.isfinite(x) and x>0 for x in numbers)
                or isinstance(self.remote_nodes,bool) or not isinstance(self.remote_nodes,(int,np.integer))
                or self.remote_nodes<2):
            raise ValueError("Use positive finite tolerances, time scales and at least two quadrature nodes.")
