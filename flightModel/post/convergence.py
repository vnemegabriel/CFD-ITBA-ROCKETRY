"""Iterative convergence of Cd (and Cl at alpha != 0) of one run.

    python3 convergence.py <run-dir> [--record]
    python3 convergence.py <run-dir> --merge <template-config.json>

Exit status: 0 converged, 1 run further (the line "next <endTime>" says to
where), 2 not converged at maxIter, 3 error.  --record appends the result to
run.info.  --merge copies the "convergence" block of a template config.json
into a run that has none.  Method: docs/guide, "Convergence criterion".
"""
import json
import math
import os
import re
import sys
import time


def load_config(run):
    with open(os.path.join(run, "config.json")) as f:
        cfg = json.load(f)
    if "convergence" not in cfg:
        raise ValueError("no \"convergence\" block in %s/config.json" % run)
    return cfg


def data_start(run, cfg):
    """First iteration after the last scheduled change of settings."""
    start = int(cfg.get("minIter", 0))
    path = os.path.join(run, "system", "fileUpdater")
    if os.path.isfile(path):
        times = re.findall(r"\(\s*(-?\d+)\s+\"", open(path).read())
        start = max([start] + [int(t) for t in times])
    return start


def history(run):
    base = os.path.join(run, "postProcessing", "forceCoeffs1")
    dirs = sorted((d for d in os.listdir(base) if os.path.isfile(os.path.join(base, d, "coefficient.dat"))),
                  key=float)
    rows = {}
    for d in dirs:
        cols = None
        for line in open(os.path.join(base, d, "coefficient.dat")):
            if line.startswith("# Time"):
                cols = line[1:].split()
            elif not line.startswith("#") and line.strip():
                p = line.split()
                rows[float(p[0])] = (float(p[cols.index("Cd")]), float(p[cols.index("Cl")]))
    t = sorted(rows)
    return t, [rows[x][0] for x in t], [rows[x][1] for x in t]


def alpha(run):
    m = re.search(r"^\s*alpha\s+([-+0-9.eE]+)\s*;", open(os.path.join(run, "system", "flowConditions")).read(), re.M)
    return float(m.group(1)) if m else 0.0


def analyse(t, c, end, w, max_ratio):
    """Window means m2, m1, m0, the standard error of m0, and the estimate."""
    wins = [[y for x, y in zip(t, c) if end - (k + 1) * w < x <= end - k * w] for k in range(3)]
    m = [sum(v) / len(v) for v in wins]
    res = [[y - m[k] for y in v] for k, v in enumerate(wins)]
    flat = [r for v in res for r in v]
    var = sum(r * r for r in flat) / max(len(flat) - 3, 1)
    lag = sum(a * b for v in res for a, b in zip(v, v[1:]))
    rho = lag / (var * sum(len(v) - 1 for v in res)) if var > 0 else 0.0
    rho = min(max(rho, 0.0), 0.95)
    n_eff = max(len(wins[0]) * (1 - rho) / (1 + rho), 1.0)
    se = math.sqrt(var / n_eff)
    d1, d2 = m[0] - m[1], m[1] - m[2]
    ratio = d1 / d2 if d2 != 0 else None
    if abs(d1) <= 2 * se and abs(d2) <= 2 * se:
        kind, est, u = "noise", m[0], 2 * se
    elif ratio is not None and 0 < ratio <= max_ratio:
        est = m[0] + d1 * ratio / (1 - ratio)
        kind, u = "geometric", abs(est - m[0]) + 2 * se
    elif abs(d1) <= 2 * se:
        kind, est, u = "settled", m[0], abs(d1) + 2 * se
    else:
        kind, est, u = ("oscillatory" if ratio is not None and ratio < 0 else "drift"), m[0], None
    return dict(m0=m[0], m1=m[1], m2=m[2], se=se, ratio=ratio, kind=kind, est=est, u=u)


def check(run):
    cfg = load_config(run)
    cv = cfg["convergence"]
    w, tol, max_ratio = int(cv["window"]), float(cv["tolerance"]), float(cv["maxRatio"])
    chunk, max_iter = int(cv["chunk"]), int(cv["maxIter"])
    start = data_start(run, cfg)
    t, cd, cl = history(run)
    end = int(t[-1]) if t else 0
    first = -(-(start - 1 + 3 * w) // w) * w
    out = dict(start=start, window=w, tolerance=tol, maxRatio=max_ratio, maxIter=max_iter, tEnd=end)
    if end < first:
        out.update(verdict="continue", next=min(first, max_iter), reason="less than 3 windows after %d" % start)
        return out, 1
    r = analyse(t, cd, end, w, max_ratio)
    r["ref"] = abs(r["est"])
    out["Cd"] = r
    ok = r["u"] is not None and 100 * r["u"] / r["ref"] <= tol
    if alpha(run) != 0:
        rl = analyse(t, cl, end, w, max_ratio)
        rl["ref"] = max(abs(rl["est"]), r["ref"])
        out["Cl"] = rl
        ok = ok and rl["u"] is not None and 100 * rl["u"] / rl["ref"] <= tol
    if ok:
        out["verdict"] = "converged"
        return out, 0
    if end >= max_iter:
        out["verdict"] = "notConverged"
        return out, 2
    out.update(verdict="continue", next=min(end + chunk, max_iter))
    return out, 1


def pct(r):
    return "-" if r["u"] is None else "%.3f" % (100 * r["u"] / r["ref"])


def summary(out):
    s = "%s  t %d  start %d" % (out["verdict"], out["tEnd"], out["start"])
    if "Cd" in out:
        r = out["Cd"]
        s += "  Cd %.5f (%s, R %s, U %s %%)" % (r["est"], r["kind"],
                                               "-" if r["ratio"] is None else "%.2f" % r["ratio"],
                                               pct(r))
    if "Cl" in out:
        s += "  Cl %.5f (%s, U %s %%)" % (out["Cl"]["est"], out["Cl"]["kind"], pct(out["Cl"]))
    if "reason" in out:
        s += "  (%s)" % out["reason"]
    return s


def record(run, out):
    lines = ["", "convergence_%s" % time.strftime("%Y%m%d-%H%M%S"), "{"]
    for k in ("verdict", "tEnd", "start", "window", "tolerance", "maxRatio", "maxIter"):
        lines.append("    %-12s%s;" % (k, out[k]))
    for name in ("Cd", "Cl"):
        if name in out:
            r = out[name]
            lines.append("    %s" % name)
            lines.append("    {")
            lines.append("        value       %.8g;" % r["est"])
            lines.append("        kind        %s;" % r["kind"])
            lines.append("        m0          %.8g;" % r["m0"])
            lines.append("        m1          %.8g;" % r["m1"])
            lines.append("        m2          %.8g;" % r["m2"])
            lines.append("        stdError    %.4g;" % r["se"])
            lines.append("        ratio       %s;" % ("none" if r["ratio"] is None else "%.4g" % r["ratio"]))
            lines.append("        uPercent    %s;" % ("none" if r["u"] is None else pct(r)))
            lines.append("    }")
    lines.append("}")
    with open(os.path.join(run, "run.info"), "a") as f:
        f.write("\n".join(lines) + "\n")


def merge(run, template):
    path = os.path.join(run, "config.json")
    with open(path) as f:
        cfg = json.load(f)
    if "convergence" in cfg:
        return
    with open(template) as f:
        cfg["convergence"] = json.load(f)["convergence"]
    with open(path, "w") as f:
        json.dump(cfg, f, indent=4)
        f.write("\n")


def main():
    args = sys.argv[1:]
    if not args:
        print(__doc__)
        return 3
    run = args[0]
    if "--merge" in args:
        merge(run, args[args.index("--merge") + 1])
        return 0
    out, status = check(run)
    print(summary(out))
    if "next" in out:
        print("next %d" % out["next"])
    if "--record" in args and "Cd" in out:
        record(run, out)
    return status


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, ValueError, KeyError) as e:
        print("!! convergence.py: %s" % e)
        sys.exit(3)
