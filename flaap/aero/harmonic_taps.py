"""Match complex section pressures without moving taps or extrapolating.

The normal force and nose-up moment are chordwise integrals of Clower-Cupper
and (axis-x/c)*(Clower-Cupper) over a specified *partial* chord interval.
These are pressure contributions, with no shear or surface-slope correction.
"""
from __future__ import annotations
import numpy as np


def _axis(x, name):
    x = np.asarray(x, float)
    if (x.ndim != 1 or len(x) < 2 or not np.isfinite(x).all()
            or np.any(np.diff(x) <= 0) or x[0] < 0 or x[-1] > 1):
        raise ValueError(f"{name} must be a strictly increasing vector in [0,1]")
    return x


def _signal(x, p):
    p = np.asarray(p, complex)
    if p.shape != x.shape or not np.isfinite(p).all():
        raise ValueError("one finite complex response per tap is required")
    return p


def section_resultants(xu, upper, xl, lower, *, axis, interval):
    """Exact integral of each piecewise-linear surface, including moment arms."""
    xu, xl = _axis(xu, "upper x/c"), _axis(xl, "lower x/c")
    upper, lower = _signal(xu, upper), _signal(xl, lower)
    a, b = map(float, interval)
    if not (max(xu[0], xl[0]) <= a < b <= min(xu[-1], xl[-1])) or not np.isfinite(axis):
        raise ValueError("finite axis and interval inside both measured ranges required")
    x = np.union1d(xu, xl)
    x = np.r_[a, x[(x>a) & (x<b)], b]
    jump = np.interp(x,xl,lower) - np.interp(x,xu,upper)
    h = np.diff(x)
    force = .5*h*(jump[:-1]+jump[1:])
    moment = (axis-x[:-1])*force - h*h*(jump[:-1]+2*jump[1:])/6
    return force.sum(), moment.sum()


def _metric(ref, prediction):
    norm = np.linalg.norm(ref)
    mask = (np.abs(ref) > 0) & (np.abs(prediction) > 0)
    phase = np.angle(prediction[mask]*ref[mask].conj(), deg=True)
    return dict(count=len(ref), relative_l2=float(np.linalg.norm(prediction-ref)/norm) if norm else None,
                phase_count=int(mask.sum()), phase_rms_deg=float(np.mean(phase**2)**.5) if len(phase) else None)


def compare_section(x, eta, upper, lower, *, station, xu, pu, xl, pl, axis, interval):
    """Compare a phasor grid with separate upper/lower tap records in identical units.

    Interpolate the two complex fields to the real instrument locations first.
    Integrate the reference and the sampled prediction on the same union of
    knots. Include the native-grid integral separately to expose sampling bias.
    Taps outside the solver grid are explicitly listed and never extrapolated.
    """
    x, eta = _axis(x, "x/c"), _axis(eta, "span fraction")
    if not eta[0] <= station <= eta[-1]:
        raise ValueError("station outside span grid")
    j = min(max(np.searchsorted(eta, station), 1),len(eta)-1)
    frac = (station-eta[j-1])/(eta[j]-eta[j-1])
    def extract(field, xt, obs):
        v = np.asarray(field, complex)
        if v.shape!=(len(eta),len(x)) or not np.isfinite(v).all():
            raise ValueError("expected finite complex (span, chord) grid")
        y = (1-frac)*v[j-1]+frac*v[j]
        xt = _axis(xt,"tap x/c")
        obs = _signal(xt,obs)
        inside = (x[0]<=xt)&(xt<=x[-1])
        xt_good, reference = xt[inside],obs[inside]
        fitted = np.interp(xt_good,x,y)
        return dict(x=xt_good, reference=reference, prediction=fitted, excluded=xt[~inside],
                    metrics=_metric(reference,fitted)),y
    u,uc = extract(upper,xu,pu)
    l,lc = extract(lower,xl,pl)
    def integrate(key):
        return section_resultants(u["x"],u[key],l["x"],l[key],axis=axis,interval=interval)
    return dict(upper=u,lower=l,interval=tuple(interval),axis=axis,station=station,
                reference=integrate("reference"),sampled=integrate("prediction"),
                native=section_resultants(x,uc,x,lc,axis=axis,interval=interval))


def periodic_section(path, *, per="degree", **inputs):
    """Read the first peak harmonic and normalize by the prescribed pitch amplitude."""
    if per not in ("degree","radian"):
        raise ValueError("per must be degree or radian")
    with np.load(path,allow_pickle=False) as data:
        xi = data["xi"]
        if xi.ndim!=2 or not np.allclose(xi,xi[:1],rtol=0,atol=1.e-12):
            raise ValueError("expected a common x/c grid across span stations")
        amp = float(data["amplitude_deg"])
        if not np.isfinite(amp) or amp<=0 or not np.array_equal(data["harmonic"][:2],[0,1]):
            raise ValueError("expected positive pitch amplitude and a fundamental harmonic")
        if per=="radian":
            amp = np.deg2rad(amp)
        return compare_section(xi[0],data["eta"],data["cp_upper"][1]/amp,
                               data["cp_lower"][1]/amp,**inputs)
