"""Batched charged-particle propagation in an axisymmetric (r,z) field grid, for fiducial cuts.

Field file (.npz): r [m] (nr,), z [m] (nz,), Br [T] (nr,nz), Bz [T] (nr,nz), both ascending.
Outside the grid the field is taken as 0. Use dump_field.py to make it from a DD4hep compact file.
RK4 in path length s: dx/ds = u,  du/ds = 0.299792458 * q/p[GeV] * (u x B[T])   [per metre].
"""
import numpy as np

C = 0.299792458
CHARGE = {11: -1, -11: 1, 13: -1, -13: 1, 15: -1, -15: 1, 211: 1, -211: -1, 321: 1, -321: -1,
          2212: 1, -2212: -1, 22: 0, 2112: 0, -2112: 0, 12: 0, 14: 0, 16: 0, -12: 0, -14: 0, -16: 0,
          111: 0, 130: 0, 310: 0, 311: 0, -311: 0, 3122: 0, -3122: 0}


def charge_of(pdg):
    """Electric charge per PDG id (units of e); NaN if unknown."""
    pdg = np.asarray(pdg)
    q = np.full(pdg.shape, np.nan)
    for k, v in CHARGE.items():
        q[pdg == k] = v
    unknown = np.isnan(q)
    if unknown.any():
        try:
            from particle import Particle
            for k in np.unique(pdg[unknown]):
                try:
                    q[pdg == k] = float(Particle.from_pdgid(int(k)).charge)
                except Exception:
                    pass
        except ImportError:
            pass
    return q


class Field:
    def __init__(self, uniform_bz=None, npz=None):
        self.uniform_bz = uniform_bz
        if npz is not None:
            d = np.load(npz)
            self.r, self.z, self.Br, self.Bz = d["r"], d["z"], d["Br"], d["Bz"]

    def B(self, x):
        """x: (N,3) metres -> (N,3) tesla."""
        if self.uniform_bz is not None:
            out = np.zeros_like(x)
            out[:, 2] = self.uniform_bz
            return out
        r = np.hypot(x[:, 0], x[:, 1])
        z = x[:, 2]
        ir = np.clip(np.searchsorted(self.r, r) - 1, 0, len(self.r) - 2)
        iz = np.clip(np.searchsorted(self.z, z) - 1, 0, len(self.z) - 2)
        tr = np.clip((r - self.r[ir]) / (self.r[ir + 1] - self.r[ir]), 0, 1)
        tz = np.clip((z - self.z[iz]) / (self.z[iz + 1] - self.z[iz]), 0, 1)

        def lerp(t):
            return ((1 - tr) * (1 - tz) * t[ir, iz] + tr * (1 - tz) * t[ir + 1, iz]
                    + (1 - tr) * tz * t[ir, iz + 1] + tr * tz * t[ir + 1, iz + 1])
        inside = (r >= self.r[0]) & (r <= self.r[-1]) & (z >= self.z[0]) & (z <= self.z[-1])
        br, bz = lerp(self.Br) * inside, lerp(self.Bz) * inside
        rs = np.where(r > 0, r, 1.0)
        return np.stack([br * x[:, 0] / rs, br * x[:, 1] / rs, bz], axis=1)


def reaches_roi(field, pos, direction, p_gev, q, roi_r, roi_z, ds=0.005, smax=10.0, box_r=5.0, box_z=10.0):
    """True where the trajectory enters |z| < roi_z and r < roi_r within path length smax.

    pos [m] (N,3), direction (N,3) unit, p_gev (N,), q (N,) charge in e (0 = straight line).
    Stops a particle when it leaves the box (r > box_r or |z| > box_z). ds must be well below
    the ROI size or a thin ROI can be stepped over.
    """
    n = len(p_gev)
    hit = np.zeros(n, bool)
    x = pos.astype(float).copy()
    u = direction.astype(float).copy()
    u /= np.linalg.norm(u, axis=1, keepdims=True)
    k = C * q / np.where(p_gev > 0, p_gev, 1.0)
    act = np.arange(n)

    def in_roi(xx):
        return (np.hypot(xx[:, 0], xx[:, 1]) < roi_r) & (np.abs(xx[:, 2]) < roi_z)

    hit[act] = in_roi(x[act])
    act = act[~hit[act]]
    for _ in range(int(smax / ds)):
        if len(act) == 0:
            break
        xa, ua, ka = x[act], u[act], k[act][:, None]

        def rhs(xx, uu):
            return uu, ka * np.cross(uu, field.B(xx))
        k1x, k1u = rhs(xa, ua)
        k2x, k2u = rhs(xa + 0.5 * ds * k1x, ua + 0.5 * ds * k1u)
        k3x, k3u = rhs(xa + 0.5 * ds * k2x, ua + 0.5 * ds * k2u)
        k4x, k4u = rhs(xa + ds * k3x, ua + ds * k3u)
        xa = xa + ds / 6 * (k1x + 2 * k2x + 2 * k3x + k4x)
        ua = ua + ds / 6 * (k1u + 2 * k2u + 2 * k3u + k4u)
        ua /= np.linalg.norm(ua, axis=1, keepdims=True)
        x[act], u[act] = xa, ua
        h = in_roi(xa)
        hit[act[h]] = True
        out = (np.hypot(xa[:, 0], xa[:, 1]) > box_r) | (np.abs(xa[:, 2]) > box_z)
        act = act[~(h | out)]
    return hit


def reaches_shell(field, pos, direction, p_gev, q, r_shell, z_max, ds=0.002, smax=2.0):
    """True where the trajectory gets beyond radius r_shell while |z| < z_max (it will cross the beam pipe /
    inner detector material there). Particles leaving through |z| > z_max first, or curling inside r_shell
    for the whole path length smax, are False. For particles born near the IP (incoherent pairs)."""
    n = len(p_gev)
    hit = np.zeros(n, bool)
    x = pos.astype(float).copy()
    u = direction.astype(float).copy()
    u /= np.linalg.norm(u, axis=1, keepdims=True)
    k = C * q / np.where(p_gev > 0, p_gev, 1.0)
    act = np.arange(n)
    for _ in range(int(smax / ds)):
        if len(act) == 0:
            break
        xa, ua, ka = x[act], u[act], k[act][:, None]

        def rhs(xx, uu):
            return uu, ka * np.cross(uu, field.B(xx))
        k1x, k1u = rhs(xa, ua)
        k2x, k2u = rhs(xa + 0.5 * ds * k1x, ua + 0.5 * ds * k1u)
        k3x, k3u = rhs(xa + 0.5 * ds * k2x, ua + 0.5 * ds * k2u)
        k4x, k4u = rhs(xa + ds * k3x, ua + ds * k3u)
        xa = xa + ds / 6 * (k1x + 2 * k2x + 2 * k3x + k4x)
        ua = ua + ds / 6 * (k1u + 2 * k2u + 2 * k3u + k4u)
        ua /= np.linalg.norm(ua, axis=1, keepdims=True)
        x[act], u[act] = xa, ua
        r = np.hypot(xa[:, 0], xa[:, 1])
        inz = np.abs(xa[:, 2]) < z_max
        h = (r > r_shell) & inz
        hit[act[h]] = True
        act = act[~(h | ~inz)]
    return hit
