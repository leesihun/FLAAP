import numpy as np
import pytest
from flaap.aero.harmonic_taps import section_resultants, compare_section, periodic_section


def test_distinct_taps_exact_moment_and_translation():
    # Constant + tent with a kink on the upper side only. Its area is .5,
    # its centroid is (.25+1)/3, independent of lower tap spacing.
    c=1+3j
    u=np.array([0.,.25,1.])
    l=np.array([0.,.4,.9,1.])
    args=u,-c*np.array([0,1,0]),l,c*np.ones(4)
    n,m=section_resultants(*args,axis=.3,interval=(0.,1.))
    assert n==pytest.approx(1.5*c)
    assert m==pytest.approx(.3*n-c*(.5+.5*1.25/3))
    assert section_resultants(*args,axis=.8,interval=(0.,1.))[1]==pytest.approx(m+.5*n)


def test_comparison_matches_phase_and_rejects_uncovered_taps(tmp_path):
    x=np.array([.1,.3,.7,.9])
    eta=np.array([0.,.8])
    upper=(x[None,:]+eta[:,None])*np.exp(1j*np.deg2rad(179.))
    lower=np.zeros_like(upper)
    data=dict(xu=[0.,.15,.6,.85,1.],pu=(np.array([0.,.15,.6,.85,1.])+.4)*np.exp(-1j*np.deg2rad(179.)),
              xl=[.1,.3,.8,.9],pl=np.zeros(4),axis=.25,station=.4,interval=(.2,.8))
    report=compare_section(x,eta,upper,lower,**data)
    assert report["upper"]["metrics"]["phase_rms_deg"]==pytest.approx(2.)
    assert report["lower"]["metrics"]["phase_rms_deg"] is None
    np.testing.assert_allclose(report["upper"]["excluded"],[0.,1.])
    np.testing.assert_allclose(report["native"],report["sampled"])
    p=tmp_path/"test.npz"
    np.savez(p,xi=np.tile(x,(2,1)),eta=eta,harmonic=[0,1],amplitude_deg=.25,
             cp_upper=np.stack([lower,.25*upper]),cp_lower=np.stack([lower,lower]))
    deg=periodic_section(p,**data)
    rad=periodic_section(p,per="radian",**data)
    np.testing.assert_allclose(deg["sampled"],report["sampled"])
    np.testing.assert_allclose(rad["sampled"],np.array(deg["sampled"])*180/np.pi)
    for bad in [dict(interval=(.1,.8)),dict(station=.84),dict(xl=[.1,.3,.3,.8]),dict(pl=[0,1,np.nan,0])]:
        with pytest.raises(ValueError):
            compare_section(x,eta,upper,lower,**{**data,**bad})
