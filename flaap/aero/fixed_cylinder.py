"""Harmonic interference of a wing and a fixed circular cylindrical afterbody.

Both boundaries use the same supersonic constant pressure doublet kernel.
This is a linear perturbation about uniform flow. The cylinder is a screen
with zero normal motion, not a source model for forebody thickness or a
prediction of the exterior absolute body pressure. An upstream forebody
outside the domain of wing disturbances is excluded. No caps, body motion
or incidence-induced mean flow. A half mesh is mirrored about y=0.
"""
from __future__ import annotations
import numpy as np
from scipy.linalg import lu_factor, lu_solve, get_lapack_funcs
from ..geometry import AeroMesh
from .supersonic_panel import SupersonicPanel
from .gaf import AeroModel, GAFTable


def cylinder_parameters(row):
    """x of start, axis z, radius, length, axial count, full circumference count."""
    values = np.asarray(row, float)
    if values.shape != (6,) or not np.all(np.isfinite(values)):
        raise ValueError("zona7_fixed_cylinder needs x, z, radius, length, na, nc")
    x,z,r,length,na,nc = values
    if r<=0 or length<=0 or na<1 or nc<8 or int(na)!=na or nc%4!=0:
        raise ValueError("positive dimensions, integer na >= 1, nc a multiple of 4 >= 8 required")
    return x,z,r,length,int(na),int(nc)


def cylinder_mesh(wing, row):
    x,z,r,length,na,nc = cylinder_parameters(row)
    if wing.symmetry not in ("symmetric","antisymmetric"):
        raise ValueError("fixed cylinder requires a symmetric or antisymmetric half model")
    eps = 1.e-8*max(length,r)
    if not np.allclose(wing.corners[:,:,2],z,rtol=0,atol=eps) or np.min(wing.corners[:,:,1]) < r-eps:
        raise ValueError("expected a horizontal wing at cylinder axis height outside the cylinder")
    if wing.corners[:,:,0].min()<x-eps or wing.corners[:,:,0].max()>x+length+eps:
        raise ValueError("cylinder stations must cover the wing chordwise extent")
    angles = np.linspace(-np.pi/2,np.pi/2,nc//2+1)
    stations = np.linspace(x,x+length,na+1)
    i,j = np.indices((nc//2,na)).reshape(2,-1)
    def point(ii,jj):
        return np.c_[stations[jj],r*np.cos(angles[ii]),z+r*np.sin(angles[ii])]
    corners = np.stack([point(i,j),point(i+1,j),point(i+1,j+1),point(i,j+1)],axis=1)
    body = AeroMesh(corners,np.zeros_like(i),i,j,[],wing.symmetry)
    body.colloc = body.center.copy()
    body.force_point = body.center.copy()
    return body


class FixedCylinder:
    """Coupled wing/cylinder system; only the wing does generalized work."""
    def __init__(self,wing,modes,mach,bref,row,**options):
        if not np.isfinite(bref) or bref<=0 or not np.isfinite(mach) or mach<=1:
            raise ValueError("positive reference length and supersonic Mach required")
        if not hasattr(wing,"panel_control"):
            raise ValueError("build the zona7 panel mesh before coupling")
        self.wing = wing
        self.body = cylinder_mesh(wing,row)
        self.modes,self.mach,self.bref = modes,mach,bref
        receivers = np.vstack([wing.colloc,self.body.colloc])
        gamma = np.r_[wing.gamma,self.body.gamma]
        self.blocks = [SupersonicPanel(m,mach,receivers,gamma,**options) for m in (wing,self.body)]
        if AeroModel.correction_factory is not None:
            raise ValueError("AIC correction on wing-only panels is incompatible with the coupled cylinder")

    def matrix(self,k):
        return np.hstack([b.aic(k,self.bref) for b in self.blocks])

    def solve(self,k):
        if not np.isfinite(k) or k<0:
            raise ValueError("nonnegative finite k required")
        aic = self.matrix(k)
        n = self.wing.n
        wash = self.modes.hx_c + 1j*(k/self.bref)*self.modes.h_c
        rhs = np.vstack([wash,np.zeros((self.body.n,self.modes.nm))])
        if not np.isfinite(aic).all() or not np.isfinite(rhs).all():
            raise ValueError("nonfinite coupled AIC or modal wash")
        # Use the full matrix including the wall rows for the condition check.
        lu,piv = lu_factor(aic)
        gecon, = get_lapack_funcs(("gecon",),(lu,))
        rcond, info = gecon(lu,float(np.linalg.norm(aic,1)),norm="1")
        if info or not rcond>AeroModel.RCOND_MIN:
            raise np.linalg.LinAlgError(f"ill-conditioned coupled AIC at k={k:g}, rcond={rcond:g}")
        cp = lu_solve((lu,piv),rhs)
        residual = aic@cp-rhs
        scale = np.maximum(np.linalg.norm(rhs,axis=0),1.e-30)
        err = np.linalg.norm(residual,axis=0)/scale
        if not np.isfinite(err).all() or max(err)>1.e-8:
            raise RuntimeError(f"coupled normalwash residual failed at k={k:g}")
        q = (self.modes.h_f*self.wing.area[:,None]).T@cp[:n]
        return q,cp[:n],cp[n:],dict(k=float(k),rcond=float(rcond),residual=float(max(err)),
                    wall_residual=float(max(np.linalg.norm(residual[n:],axis=0)/scale)))

    def table(self,kvals,keep_cp=True):
        ks = np.atleast_1d(np.asarray(kvals,float))
        if ks.ndim!=1 or not ks.size or np.any(np.diff(ks)<=0):
            raise ValueError("expected increasing k")
        Q,cp,jumps,checks = [],[],[],[]
        for k in ks:
            q,w,b,check = self.solve(k)
            Q.append(q)
            checks.append(check)
            if keep_cp:
                cp.append(w)
                jumps.append(b)
            for panel in self.blocks:
                panel._cache.clear()
        self.checks = checks
        self.jumps = np.array(jumps) if keep_cp else None
        # No synthetic gust column: gust response would also require the forebody.
        return GAFTable(ks,np.array(Q),None,self.mach,self.bref,list(self.modes.names),
                        np.array(cp) if keep_cp else None,None)
