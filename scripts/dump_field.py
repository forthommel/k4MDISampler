#!/usr/bin/env python3
"""Sample the magnetic field of a DD4hep compact file onto an (r,z) grid -> .npz for fieldprop.

UNTESTED against a live DD4hep install. Check the printed B(0,0,0) against the detector's
solenoid value (CLD: SolenoidField). Needs the DD4hep python bindings (source the Key4hep stack).
Assumes an axisymmetric field. Evaluated along +x at y=0, so Br = Bx and Bz = Bz.
Usage: dump_field.py CLD_o2_v07.xml field.npz [--rmax 5 --zmax 10 --dr 0.01 --dz 0.01]
"""
import argparse
import numpy as np
import dd4hep
import ROOT

ap = argparse.ArgumentParser()
ap.add_argument("compact")
ap.add_argument("output")
ap.add_argument("--rmax", type=float, default=3.0)   # m
ap.add_argument("--zmax", type=float, default=6.0)   # m
ap.add_argument("--dr", type=float, default=0.01)
ap.add_argument("--dz", type=float, default=0.01)
a = ap.parse_args()

desc = dd4hep.Detector.getInstance()
desc.fromXML(a.compact)
fld = desc.field()
metre = ROOT.dd4hep.meter      # DD4hep internal length units (cm), so ask the library for them
tesla = ROOT.dd4hep.tesla

def B(r, z):
    pos = ROOT.std.vector("double")([r * metre, 0.0, z * metre])   # point in internal units
    out = ROOT.std.vector("double")([0.0, 0.0, 0.0])
    fld.magneticField(pos.data(), out.data())
    return out[0] / tesla, out[2] / tesla

r = np.arange(0.0, a.rmax + a.dr, a.dr)
z = np.arange(-a.zmax, a.zmax + a.dz, a.dz)
Br = np.zeros((len(r), len(z)))
Bz = np.zeros_like(Br)
for i, ri in enumerate(r):
    for j, zj in enumerate(z):
        Br[i, j], Bz[i, j] = B(ri, zj)
print("B(0,0,0) [T] =", B(0.0, 0.0))
np.savez(a.output, r=r, z=z, Br=Br, Bz=Bz)
