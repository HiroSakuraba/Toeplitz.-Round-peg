"""Reproduce the v397 face certificates and the high-precision contact controls."""
import json
from mpmath import iv, mp

PROFILES = ("log_squared", "power_log", "mixed_powers", "super_exponential")


def rates(profile, t, ctx):
    """Return g'(t), g''/g' for f(R)=g(-log R)."""
    if profile == "log_squared":
        return 100*t, 1/t
    if profile == "power_log":
        return ctx.exp(t)*(t+1)/2, 1+1/(t+1)
    if profile == "mixed_powers":
        a, b = ctx.mpf(3)/4, ctx.mpf(11)/10
        u, v = a*ctx.exp(a*t), b*ctx.exp(b*t)/2
        return u+v, (a*u+b*v)/(u+v)
    if profile == "super_exponential":
        z = 3*ctx.exp(t/8)
        return ctx.exp(z)*z/8, (z+1)/8
    raise ValueError(profile)


def resonance(profile, t, ctx):
    w, a = rates(profile, t, ctx)
    return w/(1+a)


def trial_endpoint(profile, target):
    lo, hi = mp.mpf(1), mp.mpf(2)
    while resonance(profile, hi, mp) < target:
        hi *= 2
    for _ in range(130):
        mid = (lo+hi)/2
        if resonance(profile, mid, mp) < target:
            lo = mid
        else:
            hi = mid
    return mp.nstr((lo+hi)/2, 30)


def certify(profile, m):
    """Point search proposes endpoints. Only interval inequalities accept them."""
    if not isinstance(m, int) or m <= 0:
        raise ValueError("positive integer offset required")
    lo = trial_endpoint(profile, mp.pi*m*m*mp.mpf("0.49"))
    hi = trial_endpoint(profile, mp.pi*m*m*mp.mpf("4.1"))
    l, h = iv.mpf(lo), iv.mpf(hi)
    w, _ = rates(profile, l, iv)
    d = 2*iv.pi*m/w
    if not (l >= 1 and h > l and d*iv.mpf("1.1") < iv.mpf("0.02")):
        raise ArithmeticError("unresolved coordinate box")
    dt = -iv.ln(1-iv.mpf("2.2")*d)
    # Uniform upper bounds for log derivatives of -f' and f'' in t.
    bound = 4
    if profile == "super_exponential":
        bound = 2 + (3*iv.exp((h+dt)/8)+2)/8
    if not (resonance(profile, l, iv) < iv.pi*m*m/2
            and resonance(profile, h, iv) > 4*iv.pi*m*m
            and iv.exp(dt*bound) < iv.mpf("1.05")):
        raise ArithmeticError("unresolved curvature or radial faces")
    return {"profile":profile, "m":m, "log_radius_squared_endpoints":[lo, hi],
            "certified":True}


def contact_control(m, beta_string, level):
    """Numerical control, independent of interval face acceptance."""
    beta = mp.mpf(beta_string)
    def system(t, u, v):
        R = mp.exp(-t)
        d = 2*mp.pi*m*R
        h, k = -d*u, -d*v
        a = 2+h+k
        norm2 = (h*h+k*k)/(a+mp.sqrt(a*a-2*(h*h+k*k)))
        w = mp.mpc((h-norm2)/2, (norm2-k)/2)
        B, D, C = 1+w, 1+1j*w, 1+(1+1j)*w
        mixed = h*k*(2+h+k)/(R*(1+h)*(1+k)*(1+h+k))
        gap = (R*(1+h+k))**(beta/2)/2
        target = (level-1)*mp.pi+gap
        angle = -mp.im(mp.log1p(1j*w*w/C))
        return (-h/(R*(1+h))-mp.arg(B)-2*mp.pi*m,
                -k/(R*(1+k))-mp.arg(D)-2*mp.pi*m,
                (mixed-angle-target)/target)
    if level == 1:
        seed = mp.log(16*mp.pi**2*m**2)/(1-beta/2)
    else:
        seed = mp.log(4*mp.pi*m**2)
    t,u,v = mp.findroot(system, (seed,1,1), tol=mp.mpf("1e-52"))
    error = max(abs(x) for x in system(t,u,v))
    if error > mp.mpf("1e-45") or min(u,v) <= 0:
        raise ArithmeticError("contact residual")
    return {"level":level, "beta":beta_string, "m":m, "radius_A":mp.nstr(mp.exp(-t/2),10),
            "scaled_residual":mp.nstr(error,3)}


def replay():
    mp.dps, iv.dps = 80, 50
    return {"interval_faces":[certify(p,m) for p in PROFILES for m in (4096,8192)],
            "numerical_controls":[contact_control(256,b,j) for b in ("0.7","1.0","1.3","1.5") for j in (1,3)]}


if __name__ == "__main__":
    print(json.dumps(replay(), indent=2))
