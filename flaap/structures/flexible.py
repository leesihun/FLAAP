"""Reduced inextensible cantilever with finite bending and small torsion.

The centreline is piecewise straight, using midpoint rotation. Twist and
bending have linear elastic strain energy. Assume a straight elastic axis,
coincident mass axis, and no shear, extension or rotary bending inertia.
"""
from dataclasses import replace
import numpy as np
from scipy.linalg import block_diag
from scipy.optimize import root
from scipy.integrate import solve_ivp
from ..aero.vlm import steady_aic
from ..errors import InputError

_TOO_SOFT = ("The wing is too soft for this load: lower velocity, density or alpha, or check elastica_ei and "
             "elastica_gj (bending and torsion stiffness in N m^2).")


def section_ratio(cl, polar):
    """Ratio of actual to attached section lift. No extrapolation."""
    x,y = np.asarray(polar,float).reshape(-1,2).T
    if (len(x)<3 or not np.isfinite([x,y]).all() or np.any(np.diff(x)<=0)
            or x[0]>=0 or x[-1]<=0 or not np.any((x==0)&(y==0))):
        raise ValueError("elastica_polar needs ordered signed CL pairs including (0,0)")
    if np.any((cl<x[0])|(cl>x[-1])):
        raise InputError(f"The section lift coefficient reaches {cl.flat[np.argmax(np.abs(cl))]:.3g}, outside the "
                         f"measured range {x[0]:g} .. {x[-1]:g}.", field_name="elastica_polar",
                         hint="Add measured points up to that lift, or lower alpha or the velocity.")
    # The correction at zero is immaterial to lift, but affects section moments.
    return np.divide(np.interp(cl,x,y),cl,out=np.ones_like(cl,dtype=float),where=cl!=0)


def angle_curve(pairs):
    """One static branch of a measured section polar, alpha in degrees."""
    x, y = np.asarray(pairs,float).reshape(-1,2).T
    if len(x)<3 or not np.isfinite([x,y]).all() or np.any(np.diff(x)<=0):
        raise ValueError("expected at least three increasing angle, CL pairs")
    return np.deg2rad(x), y


def polar_solution(aic,flow,area,index,curve,slope):
    """Solve for additive strip incidence corrections consistent with a 2-D polar.

    At fixed geometry solve the base wash and all strip sensitivities together.
    If B maps incidence to attached strip CL, the corrected section must obey
    CL = CL0 + B delta = polar(CL / slope - delta). The angle is measured
    relative to the attached model's zero-lift angle. No endpoint clipping of
    the final solution and no fallback to an uncorrected lift.
    """
    x,y = curve
    if not np.isfinite(slope) or slope<=0:
        raise ValueError("expected positive attached section slope per radian")
    n = int(np.max(index))+1
    T = np.eye(n)[index]
    G = np.linalg.solve(aic,np.column_stack((flow,-T)))
    weights = T.T*area
    strip = (weights@G)/weights.sum(axis=1)[:,None]
    cl0,B = strip[:,0],strip[:,1:]
    def residual(delta):
        cl = cl0+B@delta
        return cl-np.interp(cl/slope-delta,x,y)
    sol = root(residual,np.zeros(n))
    delta = sol.x
    cl = cl0+B@delta
    alpha = cl/slope-delta
    err = np.max(abs(residual(delta)))
    if not np.isfinite(err) or err>1.e-8:
        raise InputError(f"The measured section lift gives no solution (lift coefficient off by {err:.3g}).",
                         field_name="elastica_alpha_cl", hint="Lower alpha, or check the angle and CL pairs.")
    if np.min(alpha)<x[0]-1.e-12 or np.max(alpha)>x[-1]+1.e-12:
        raise InputError(f"The section angle runs from {np.rad2deg(np.min(alpha)):.3g} to "
                         f"{np.rad2deg(np.max(alpha)):.3g} deg, outside the measured range {np.rad2deg(x[0]):.3g} .. "
                         f"{np.rad2deg(x[-1]):.3g} deg.", field_name="elastica_alpha_cl",
                         hint="Add measured points up to that angle, or lower alpha or the velocity.")
    return G[:,0]+G[:,1:]@delta,cl0,np.rad2deg(alpha),delta


class Cantilever:
    def __init__(self,mesh,mach,alpha,wash,q,speed,ei,gj,ea,polar=None,*,alpha_cl=None):
        if (len(mesh.surfaces)!=1 or mesh.symmetry not in ("none","symmetric")
                or not np.allclose(mesh.normal,[0,0,1]) or not 0<=mach<1):
            raise ValueError("expected one horizontal +y subsonic half-wing")
        if (not np.isfinite([mach,alpha,q,speed,ei,gj,ea]).all() or min(ei,gj,speed)<=0
                or q<0 or not 0<=ea<=1):
            raise ValueError("invalid flow, stiffness or axis")
        self.mesh,self.mach,self.alpha,self.wash = mesh,mach,np.deg2rad(alpha),np.asarray(wash,float)
        self.q,self.speed,self.polar = q,speed,polar
        if polar is not None and alpha_cl is not None:
            raise ValueError("select either a direct CL ratio or an angle polar")
        self.curve = None if alpha_cl is None else angle_curve(alpha_cl)
        self.groups = [ix for _,ix in mesh.strips()]
        self.n = n = len(self.groups)
        self.ds = np.array([2*mesh.e[ix[0]] for ix in self.groups])
        self.origin = mesh.corners[0,0,1:]
        if (n<3 or np.any(self.ds<=0) or (mesh.symmetry=="symmetric" and abs(self.origin[0])>1.e-9)
                or self.wash.shape!=(mesh.n,) or not np.isfinite(self.wash).all()):
            raise ValueError("check wing root, strip count and wash")
        self.index = np.empty(mesh.n,int)
        axes = []
        for j,ix in enumerate(self.groups):
            self.index[ix] = j
            le,te = mesh.corners[ix[0],[0,1],0],mesh.corners[ix[-1],[3,2],0]
            axes.extend(le+ea*(te-le))
        if not np.allclose(axes,axes[0],rtol=0,atol=1.e-9):
            raise ValueError("elastic axis must be straight and parallel to y")
        self.axis = axes[0]
        I = np.eye(n)
        self.C = .5*(I+np.eye(n,k=-1))
        self.S = np.tril(np.ones_like(I),-1)+.5*I
        D = I-np.eye(n,k=-1)
        k = D.T @ np.diag(1/self.ds) @ D
        self.K = block_diag(ei*k,gj*k)

    def geometry(self,u):
        theta,psi = np.split(u,2)
        phi = self.C@theta
        if np.max(abs(phi))>=np.pi/2 or np.max(abs(psi))>=np.pi/4:
            raise InputError("The deformed wing bends past vertical or twists by more than 45 deg, where this "
                             "solution is not valid.", field_name="elastica_ei", hint=_TOO_SOFT)
        segments = self.ds[:,None]*np.c_[np.cos(phi),np.sin(phi)]
        yz = self.origin + np.vstack(([0.,0.],segments.cumsum(axis=0)))
        tangents = np.c_[-segments[:,1],segments[:,0]]
        J = np.array([(self.S*t)@self.C for t in tangents.T])
        return yz,segments,tangents,J

    def loads(self,u,rate,factor=None):
        n = self.n
        yz,seg,t,J = self.geometry(u)
        corners = self.mesh.corners.copy()
        ix = self.index
        corners[:,[0,3],1:] = yz[ix,None,:]
        corners[:,[1,2],1:] = yz[ix+1,None,:]
        m = replace(self.mesh,corners=corners)
        normal_v = np.sum((J@rate[:n]).T*t,axis=1)/self.ds
        flow = (self.wash-self.alpha*m.normal[:,2]-(self.C@u[n:])[ix]
                +(normal_v[ix]+(self.axis-m.colloc[:,0])*(self.C@rate[n:])[ix])/self.speed)
        aic = steady_aic(m,self.mach)
        def total(a):
            return np.bincount(ix,weights=a,minlength=n)
        extra = {}
        if self.curve is not None:
            if factor is not None:
                raise ValueError("angle polar cannot be combined with a lag factor")
            cp,cl,eff,delta = polar_solution(aic,flow,m.area,ix,self.curve,
                                              2*np.pi/np.sqrt(1-self.mach**2))
            target = None
            extra.update(alpha_eff_deg=eff,delta_deg=np.rad2deg(delta))
        else:
            cp = np.linalg.solve(aic,flow)
            cl = total(cp*m.area)/total(m.area)
            target = section_ratio(cl,self.polar) if self.polar is not None else np.ones(n)
            cp *= (target if factor is None else factor)[ix]
        lift = self.q*cp*m.area
        F = total(lift)[:,None]*t/self.ds[:,None]
        torque = total(lift*(self.axis-m.force_point[:,0]))
        work = np.r_[np.einsum("ijk,ji->k",J,F),self.C.T@torque]
        return dict(yz=yz,work=work,force=F,torque=torque,target=target,cp=cp,cl=cl,cl_final=total(cp*m.area)/total(m.area),**extra)

    def solve(self):
        z = np.zeros(2*self.n)
        def residual(u):
            return u-np.linalg.solve(self.K,self.loads(u,z)["work"])
        ans = root(residual,z)
        err = np.max(abs(residual(ans.x)))
        if not np.isfinite(err) or err>1.e-8:
            raise InputError(f"The deformed wing found no equilibrium (angles off by {err:.3g} rad).",
                             field_name="elastica_ei", hint=_TOO_SOFT)
        return dict(u=ans.x,residual=float(err),**self.loads(ans.x,z))

    def inertia(self,u,rate,mass,polar_inertia):
        """Consistent mass and convective terms integrated by two Gauss points."""
        n = self.n
        _,seg,t,_ = self.geometry(u)
        M = np.zeros_like(self.K)
        h = np.zeros(2*n)
        curv = -(self.C@rate[:n])**2
        for delta in (-.5/np.sqrt(3),.5/np.sqrt(3)):
            S = self.S+delta*np.eye(n)
            C = self.C+delta*(np.eye(n)-np.eye(n,k=-1))
            w = .5*self.ds
            for i in range(2):
                J = (S*t[:,i])@self.C
                M[:n,:n] += J.T@((mass*w)[:,None]*J)
                h[:n] += J.T@(mass*w*(S@(seg[:,i]*curv)))
            M[n:,n:] += C.T@((polar_inertia*w)[:,None]*C)
        return M,h

    def transient(self,mass,polar_inertia,drag,lag,duration,steps):
        """Step response from rest. drag is the mass-proportional damping rate."""
        if (not np.isfinite([mass,polar_inertia,drag,lag,duration,steps]).all()
                or min(mass,polar_inertia,duration)<=0 or min(drag,lag)<0 or steps<2
                or int(steps)!=steps or (lag and self.polar is None)):
            raise ValueError("check mass, polar inertia, damping, lag, duration and steps")
        n = self.n
        def rhs(time,state):
            u,r = state[:2*n],state[2*n:4*n]
            a = self.loads(u,r,state[4*n:] if lag else None)
            M,h = self.inertia(u,r,mass,polar_inertia)
            acc = np.linalg.solve(M,a["work"]-self.K@u-h)-drag*r
            return np.r_[r,acc,(a["target"]-state[4*n:])/lag if lag else []]
        init = np.r_[np.zeros(4*n),np.ones(n) if lag else []]
        ts = np.linspace(0,duration,int(steps)+1)
        sol = solve_ivp(rhs,(0,duration),init,method="Radau",t_eval=ts,rtol=2.e-6,atol=1.e-9)
        if not sol.success:
            raise RuntimeError(sol.message)
        displ = sol.y[:2*n].T
        tip = [self.geometry(u)[0][-1]-self.origin for u in displ]
        return np.c_[ts,tip,displ[:,n-1],displ[:,-1],sol.y.T]


def report(out,case,v,wash,q):
    beam = Cantilever(case.mesh,case.mach,float(v.get("alpha",0)),wash,q,float(v["velocity"]),
                      float(v["elastica_ei"]),float(v["elastica_gj"]),float(v["elastica_ea"]),
                      v.get("elastica_polar"),alpha_cl=v.get("elastica_alpha_cl"))
    a = beam.solve()
    n = beam.n
    theta,psi = np.split(a["u"],2)
    F = a["force"]
    yz = a["yz"]
    arm = .5*(yz[1:]+yz[:-1])-yz[0]
    data = dict(tip_z_m=float(yz[-1,1]-yz[0,1]),tip_twist_deg=float(np.rad2deg(psi[-1])),
                root_Mx_Nm=float(arm[:,0]@F[:,1]-arm[:,1]@F[:,0]),root_torque_Nm=float(sum(a["torque"])),
                lift_N=float(sum(F[:,1])),residual_rad=a["residual"],q_Pa=q,
                scope="Finite bending, small torsion, quasi-steady VLM. Rigid outputs are separate.")
    def write(name,mat,header):
        np.savetxt(out.dir/name,mat,delimiter=",",header=header,comments="")
        out.file(name,"data","Coupled bending and torsion")
    write("elastica.csv",np.c_[np.r_[0.,beam.ds.cumsum()],yz,np.r_[0.,theta],np.r_[0.,psi]],
          "s_m,y_m,z_m,angle_rad,twist_rad")
    write("elastica_pressure.csv",np.c_[np.arange(1,len(a["cp"])+1),a["cp"]],"box_1based,delta_cp")
    if beam.curve is None:
        write("elastica_strips.csv",np.c_[a["cl"],a["target"],F,a["torque"]],
              "cl_attached,cl_ratio,Fy_N,Fz_N,torque_Nm")
    else:
        write("elastica_strips.csv",np.c_[a["cl"],a["cl_final"],a["alpha_eff_deg"],a["delta_deg"],F,a["torque"]],
              "cl_attached,cl_corrected,alpha_eff_deg,delta_deg,Fy_N,Fz_N,torque_Nm")
        data["polar"] = "strip incidence correction, section CL against effective angle"
    if "elastica_duration" in v:
        lag = float(v.get("elastica_lag",0.))
        history = beam.transient(float(v["elastica_mass"]),float(v["elastica_inertia"]),
                 float(v.get("elastica_damping",0.)),lag,float(v["elastica_duration"]),v.get("elastica_steps",100))
        fields = ["bend","twist","bend_rate","twist_rate"]+(["cl_ratio"] if lag else [])
        write("elastica_time.csv",history,"time_s,tip_y_m,tip_z_m,bend_rad,twist_rad,"+
              ",".join(f"{name}_{i+1}" for name in fields for i in range(n)))
        data.update(peak_abs_z_m=float(max(abs(history[:,2]))),final_z_m=float(history[-1,2]),
                    peak_abs_twist_deg=float(np.rad2deg(max(abs(history[:,4])))),lag_s=lag)
    from .elastica import write_shape
    write_shape(out, v, yz, np.r_[0., psi], history if "elastica_duration" in v else None)
    out.summary["elastica"] = data
    out.log(f"deformed wing: lift {data['lift_N']:.4g} N (modelled wing only), tip deflection {data['tip_z_m']:.4g} m, "
            f"tip twist {data['tip_twist_deg']:.4g} deg, root bending moment {data['root_Mx_Nm']:.4g} N m")
