"""Static, inextensible Euler-Bernoulli bending of a straight half-wing with follower VLM forces."""
from __future__ import annotations
from dataclasses import replace
import numpy as np
from ..aero.vlm import steady_aic
from ..errors import InputError, UnconvergedFlow

_TOO_SOFT = ("The wing is too soft for this load: lower velocity, density or alpha, or check elastica_ei "
             "(bending stiffness EI in N m^2).")


def bending_step(ds, yz, forces, ei):
    """Section moments about x and integrated nodal angles for strip-centred forces."""
    center = (yz[1:]+yz[:-1])*.5
    arm = center[None,:,:] - yz[:,None,:]
    mx = np.triu(arm[:,:,0]*forces[None,:,1] - arm[:,:,1]*forces[None,:,0]).sum(axis=1)
    curvature = mx / ei
    return np.r_[0.,np.cumsum(ds*(curvature[:-1]+curvature[1:])*.5)], mx


def equilibrate(mesh, mach, alpha_deg, wash, dynamic_pressure, ei, *, tol=1.e-7, max_iter=100):
    """Iterate on rotation, preserving strip arc lengths. No torsion, gravity or material nonlinearity."""
    if (len(mesh.surfaces)!=1 or mesh.symmetry not in ("none","symmetric")
            or not np.allclose(mesh.normal,[0,0,1]) or not 0<=mach<1):
        raise ValueError("elastica_ei needs one initially horizontal +y wing, M < 1")
    if not (np.isfinite(ei) and ei>0 and np.isfinite(dynamic_pressure) and dynamic_pressure>=0):
        raise ValueError("positive EI and nonnegative dynamic pressure required")
    strips = [idx for _,idx in mesh.strips()]
    start = mesh.corners[0,0,1:]
    ds = np.array([2*mesh.e[idx[0]] for idx in strips])
    if len(ds)<3 or np.any(ds<=0) or (mesh.symmetry=="symmetric" and abs(start[0])>1.e-9):
        raise ValueError("elastica requires at least three ordered strips and a symmetry-plane root for mirrored wings")
    theta = np.zeros(len(ds)+1)
    history = []
    relaxation = .55
    for step in range(max_iter):
        phi = .5*(theta[1:]+theta[:-1])
        if np.max(np.abs(phi))>=np.pi/2:
            raise InputError("The deformed wing bends past vertical, where this static bending solution is not "
                             "valid.", field_name="elastica_ei", hint=_TOO_SOFT)
        yz = start + np.vstack(([0.,0.],np.cumsum(ds[:,None]*np.c_[np.cos(phi),np.sin(phi)],axis=0)))
        corners = mesh.corners.copy()
        for j,ix in enumerate(strips):
            corners[ix,:,1:] = yz[[j,j+1,j+1,j]]
        deformed = replace(mesh,corners=corners)
        rhs = np.asarray(wash) - np.deg2rad(alpha_deg)*deformed.normal[:,2]
        cp = np.linalg.solve(steady_aic(deformed,mach),rhs)
        box = dynamic_pressure * (cp*deformed.area)[:,None]*deformed.normal
        force = np.array([box[ix,1:].sum(axis=0) for ix in strips])
        target,moments = bending_step(ds,yz,force,ei)
        err = float(np.max(np.abs(target-theta)))
        if not np.isfinite(err):
            raise InputError("The deformed wing has no finite solution.", field_name="elastica_ei", hint=_TOO_SOFT)
        if history and err>history[-1]:
            relaxation = max(.05,relaxation*.5)
        history.append(err)
        if err<tol:
            return dict(yz=yz,theta=theta,cp=cp,moments=moments,force=force,history=history,
                        s=np.r_[0.,np.cumsum(ds)],tip=float(yz[-1,1]-start[1]))
        theta += relaxation*(target-theta)
    raise UnconvergedFlow(f"The deformed wing did not converge in {max_iter} iterations (angle change still "
                          f"{err:.3g} rad).", field_name="elastica_ei", hint=_TOO_SOFT)


def write_shape(out, v, yz, twist=None, history=None):
    """Curves of the deformed wing: the deflected axis (z over y), and with torsion the twist along the span and
    the tip motion of the time response.  The figures follow the key ``plots``, the tables are always written."""
    from ..launcher.runner import jlist, write_curves
    y, z = yz[:, 0], yz[:, 1]
    items = [("elastica_shape", y, {"deformed wing": z, "undeformed wing": np.full(len(y), z[0])},
              "Deformed wing axis (static)", "y [m]", "z [m]")]
    if twist is not None:
        items.append(("elastica_twist", y, {"twist": np.rad2deg(twist)}, "Twist of the deformed wing (static)", "y [m]",
                      "twist, nose up + [deg]"))
    if history is not None:
        items.append(("elastica_tip_time", history[:, 0], {"tip deflection": history[:, 2]},
                      "Tip deflection after the load is applied", "t [s]", "tip z [m]"))
    for name, x, curves, title, xl, yl in items:
        if v.get("plots", True):
            write_curves(out, name, x, curves, title, xl, yl)
        else:
            out.data(f"curves_{name}", {"x": jlist(x, 6), "curves": {k: jlist(c, 6) for k, c in curves.items()},
                                       "xlabel": xl, "ylabel": yl, "logy": False, "meta": {}}, "curves", title)


def report(out, case, v, wash):
    from ..launcher.builder import density
    if "velocity" not in v or float(v["velocity"]) <= 0 or "alphas" in v:
        raise ValueError("elastica_ei requires a single alpha and a positive velocity")
    q = .5*density(v)*float(v["velocity"])**2
    if "elastica_gj" in v:
        from .flexible import report as coupled_report
        return coupled_report(out,case,v,wash,q)
    a = equilibrate(case.mesh,case.mach,float(v.get("alpha",0.)),wash,q,float(v["elastica_ei"]))
    out.summary["elastica"] = dict(tip_z_m=a["tip"],root_Mx_Nm=float(a["moments"][0]),
            lift_N=float(a["force"][:,1].sum()),tip_angle_deg=float(np.rad2deg(a["theta"][-1])),
            iterations=len(a["history"]),residual_rad=a["history"][-1],q_Pa=q,
            scope="Inextensible cantilever bending only. Other aerodynamic tables retain the rigid reference.")
    e = out.summary["elastica"]
    out.log(f"deformed wing: lift {e['lift_N']:.4g} N (modelled wing only), tip deflection {e['tip_z_m']:.4g} m, "
            f"root bending moment {e['root_Mx_Nm']:.4g} N m")
    for filename, table, header in (
        ("elastica.csv", np.c_[a["s"],a["yz"],a["theta"],a["moments"]],"s_m,y_m,z_m,angle_rad,Mx_Nm"),
        ("elastica_pressure.csv",np.c_[np.arange(1,len(a["cp"])+1),a["cp"]],"box_1based,delta_cp"),
        ("elastica_convergence.csv",np.c_[np.arange(1,len(a["history"])+1),a["history"]],"iteration,residual_rad")):
        np.savetxt(out.dir/filename,table,delimiter=",",header=header,comments="")
        out.file(filename,"data","Static VLM / nonlinear cantilever equilibrium")
    write_shape(out, v, np.asarray(a["yz"]))
