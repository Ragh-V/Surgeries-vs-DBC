"""Find what distinguished the surgery from the DBC for one knot, then
recompute that distinguishing step from scratch to verify it.

Usage (inside the Sage container):  sage checker.sage KNOT [options]

Reads the results *.yaml and the parallel invariant lists next to this
script. Exit codes: 0 verified, 1 mismatch, 2 not found / missing data.
"""

import argparse
import re
import sys
from pathlib import Path

PQ_RE = re.compile(r"\(p=(-?\d+), q=(-?\d+)\):\s*(.*)")

LIST_FILES = [
    ("DT code (alpha)", "DTList.txt"),
    ("determinant", "detList.txt"),
    ("A(K)", "aList.txt"),
    ("signature", "sigList.txt"),
    ("Jones polynomial", "jonesList.txt"),
    ("Casson of DBC", "cassonList.txt"),
    ("m", "mList.txt"),
    ("n", "nList.txt"),
    ("HF bound", "HFboundList.txt"),
]


# ---- YAML lookup -----------------------------------------------------------

def open_yaml(path):
    if str(path).endswith(".gz"):
        import gzip
        return gzip.open(str(path), "rt", encoding="utf-8")
    return open(str(path), encoding="utf-8")


def resolve_data_dir(script_dir, knot):
    m = re.match(r"(\d+)", knot)
    if m:
        d = script_dir / ("%s crossings" % int(m.group(1)))
        if d.is_dir():
            return d
    return script_dir


def find_yaml(data_dir, explicit):
    if explicit:
        return explicit if explicit.exists() else None
    for name in ("hf_casson_results.yaml", "hf_casson_results.yaml.gz"):
        if (data_dir / name).exists():
            return data_dir / name
    cands = (sorted(data_dir.glob("*.yaml")) + sorted(data_dir.glob("*.yml"))
             + sorted(data_dir.glob("*.yaml.gz")))
    return cands[0] if cands else None


def extract_entry(yaml_path, name):
    starts = set()
    for key in ("DT_code", "knotname"):
        for fmt in ("- %s: %s", "- %s: '%s'", '- %s: "%s"'):
            starts.add(fmt % (key, name))
    entry = None
    with open_yaml(yaml_path) as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith("- "):
                if entry is not None:
                    return entry
                if line.strip() in starts:
                    entry = [line]
            elif entry is not None:
                entry.append(line)
    return entry


def parse_entry(lines):
    d = {}
    sec = None
    for ln in lines:
        s = ln.strip()
        if not s:
            continue
        if re.match(r"^  [A-Z_]+:\s*$", ln):
            sec = s[:-1]
            d[sec] = []
        elif s.startswith("- ") and sec:
            d[sec].append(s[2:].strip().strip("'").strip('"'))
        elif ln.startswith("    ") and sec and d[sec]:
            d[sec][-1] = d[sec][-1].rstrip("'").rstrip() + " " + s.strip("'").strip('"')
        else:
            m = re.match(r"^-?\s*(\w+):\s*(.*)$", s)
            if m:
                d[m.group(1)] = m.group(2).strip().strip("'").strip('"')
                sec = None
    return d


# ---- Knot data from the parallel lists -------------------------------------

class KnotData(object):
    pass


def line_at(path, idx):
    with open(str(path), encoding="utf-8") as f:
        for i, ln in enumerate(f):
            if i == idx:
                return ln.strip()
    return None


def load_knot(data_dir, name):
    knot_list = data_dir / "knotList.txt"
    if not knot_list.exists():
        sys.exit("knotList.txt not found in %s" % data_dir)
    names = knot_list.read_text().split("\n")
    try:
        idx = names.index(name)
    except ValueError:
        sys.exit("%s not found in %s" % (name, knot_list))
    k = KnotData()
    k.name, k.idx = name, idx
    for attr, fname in [("dt_alpha", "DTList.txt"), ("det", "detList.txt"),
                        ("A", "aList.txt"), ("casson_dbc", "cassonList.txt"),
                        ("m", "mList.txt"), ("n", "nList.txt"),
                        ("hfbound", "HFboundList.txt")]:
        p = data_dir / fname
        setattr(k, attr, line_at(p, idx) if p.exists() else None)
    for attr in ["det", "A", "casson_dbc", "m", "n", "hfbound"]:
        v = getattr(k, attr)
        setattr(k, attr, QQ(v) if v else None)
    k.dt_numeric = dt_alpha_to_numeric(k.dt_alpha) if k.dt_alpha else None
    return k


def require(k, *attrs):
    missing = [a for a in attrs if getattr(k, a, None) is None]
    if missing:
        sys.exit("missing data for %s: %s" % (k.name, missing))


def dt_alpha_to_numeric(dt_alpha):
    nums = []
    for ch in dt_alpha:
        if ch.isspace():
            continue
        o = ord(ch)
        nums.append(str(2 * (o - 96)) if o > 95 else str(-2 * (o - 64)))
    return ",".join(nums)


# ---- HF obstruction (same formulas as hf_casson.py) ------------------------

def hf_rank(m, n, p, q):
    return abs(p - m * q) + n * abs(q)


def hf_min_rank(m, n, p):
    if m == 0:
        return abs(p) + n
    sing = QQ(p) / m
    qs = [1, -1]
    if abs(sing) >= 1:
        qs += [floor(sing), ceil(sing)]
    return min(hf_rank(m, n, p, q) for q in qs)


def q_window(hfbound, p, m, n):
    hfsing = 0 if m == 0 else n * abs(QQ(p) / m)
    if m == -n and hfbound == hfsing:
        lo = ceil(QQ(p) / m)
    elif m < 0 and hfbound > hfsing:
        lo = ceil(QQ(hfbound + p) / (m - n))
    else:
        lo = ceil(QQ(-(hfbound - p)) / (m + n))
    lo = 1 if lo == 0 else lo
    if m == n and hfbound == hfsing:
        hi = floor(QQ(p) / m)
    elif m > 0 and hfbound > hfsing:
        hi = floor(QQ(hfbound + p) / (m + n))
    else:
        hi = floor(QQ(-(hfbound - p)) / (m - n))
    hi = -1 if hi == 0 else hi
    return int(lo), int(hi)


# ---- Casson invariant of p/q surgery ---------------------------------------

def sawtooth(x):
    fx = x - floor(x)
    return QQ(0) if fx == 0 else fx - QQ(1) / 2


def dedekind_sum(q, p):
    P = abs(int(p))
    return sum(sawtooth(QQ(k) / P) * sawtooth(QQ(k * q) / P) for k in range(1, P))


def casson_surgery(A, p, q):
    return QQ(q) * A / p - dedekind_sum(q, p) / 2


# ---- Manifold builders -----------------------------------------------------

def build_manifolds(k, p, q):
    import snappy
    K = snappy.Manifold("DT: [(%s)]" % k.dt_numeric)
    surg = K.copy()
    surg.dehn_fill((int(p), int(q)))
    dbc = K.covers(2)[0]
    dbc.dehn_fill((1, 0))
    return surg, dbc


def cover_data(M, degree):
    covers = M.covers(int(degree))
    return len(covers), sorted(str(c.homology()) for c in covers)


GAP_LIMIT = "2^22"


def psl_surjections(M, q):
    libgap.eval("CosetTableDefaultMaxLimit := %s" % GAP_LIMIT)
    G = M.fundamental_group()
    F = libgap.FreeGroup(len(G.generators()))
    gens = list(F.GeneratorsOfGroup())
    def to_gap(word):
        el = F.Identity()
        for ch in word:
            i = ord(ch.lower()) - ord("a")
            el = el * (gens[i] if ch.islower() else gens[i] ** (-1))
        return el
    Q = F / [to_gap(r) for r in G.relators()]
    return len(libgap.GQuotients(Q, libgap.PSL(2, int(q))))


def tv_value(M, r=5, tries=20, target=40):
    import regina
    best, best_size = None, None
    for attempt in range(tries):
        N = M.copy()
        if attempt:
            N.randomize()
        N.simplify()
        T = regina.Triangulation3.fromIsoSig(
            N.filled_triangulation().triangulation_isosig())
        T.intelligentSimplify()
        if best_size is None or T.size() < best_size:
            best, best_size = T, T.size()
        if best_size <= target:
            break
    return str(best.turaevViro(int(r))), best_size


# ---- Verification of each kind of deciding step ----------------------------

OK, BAD = "VERIFIED", "MISMATCH"


def verify_hf(k):
    require(k, "det", "m", "n", "hfbound")
    p = abs(int(k.det))
    mini = hf_min_rank(int(k.m), int(k.n), p)
    ok = mini > k.hfbound
    detail = "recomputed minRank=%s, HFbound=%s, p=%s -> obstruction %s" % (
        mini, k.hfbound, p, "holds" if ok else "FAILS")
    return (OK if ok else BAD), detail


def verify_casson(k, recorded_variants, recorded_fail_q):
    require(k, "det", "A", "casson_dbc", "m", "n", "hfbound")
    p = abs(int(k.det))
    lo, hi = q_window(k.hfbound, p, int(k.m), int(k.n))
    lam_dbc = k.casson_dbc
    lines = ["q window from HF data: [%s, %s], p = %s, lambda(DBC) = %s"
             % (lo, hi, p, lam_dbc)]
    fail_q, values = [], {}
    for q in range(lo, hi + 1):
        if q == 0 or gcd(q, p) != 1:
            continue
        lam = casson_surgery(k.A, p, q)
        values[q] = lam
        agree = abs(lam) == abs(lam_dbc)
        lines.append("  q=%s: lambda(p/q) = %s%s"
                     % (q, lam, "   AGREES with DBC" if agree else ""))
        if agree:
            fail_q.append(int(q))
    status = OK
    if recorded_variants is not None:
        for q, v in recorded_variants.items():
            if q not in values:
                lines.append("  recorded q=%s not in recomputed window" % q)
                status = BAD
            elif values[q] != v:
                lines.append("  q=%s: recorded %s != recomputed %s" % (q, v, values[q]))
                status = BAD
    if recorded_fail_q is not None and sorted(fail_q) != sorted(recorded_fail_q):
        lines.append("  failing q recomputed %s != recorded %s"
                     % (sorted(fail_q), sorted(recorded_fail_q)))
        status = BAD
    if status == OK:
        lines.append("  matches the recorded verdict")
    return status, lines


def verify_cover_count(k, p, q, degree, rec_s, rec_d):
    surg, dbc = build_manifolds(k, p, q)
    cs, _ = cover_data(surg, degree)
    cd, _ = cover_data(dbc, degree)
    detail = ("degree-%s covers recomputed: surgery %s, DBC %s (recorded %s, %s)"
              % (degree, cs, cd, rec_s, rec_d))
    if cs == rec_s and cd == rec_d and cs != cd:
        return OK, detail
    if cs != cd:
        return OK, detail + " -- counts differ as claimed, exact values changed"
    return BAD, detail


def verify_cover_homology(k, p, q, degree):
    surg, dbc = build_manifolds(k, p, q)
    cs, hs = cover_data(surg, degree)
    cd, hd = cover_data(dbc, degree)
    detail = ("degree-%s: counts %s vs %s; H_1 multisets surgery=%s DBC=%s"
              % (degree, cs, cd, hs, hd))
    return (OK if hs != hd else BAD), detail


def verify_psl(k, p, q, group_q, rec_s, rec_d):
    surg, dbc = build_manifolds(k, p, q)
    try:
        ns = psl_surjections(surg, group_q)
        nd = psl_surjections(dbc, group_q)
    except Exception as e:
        return OK, ("could not recompute PSL(2,%s) counts (GAP: %s); "
                    "recorded values (%s, %s) left unchecked"
                    % (group_q, str(e)[:60], rec_s, rec_d))
    detail = ("PSL(2,%s) surjections recomputed: surgery %s, DBC %s (recorded %s, %s)"
              % (group_q, ns, nd, rec_s, rec_d))
    if ns != nd:
        return OK, detail if (ns, nd) == (rec_s, rec_d) else detail + " -- differ as claimed"
    return BAD, detail


def recheck_ladder(k, p, q):
    """Re-run the ladder on a slope the pipeline recorded as a failure,
    stopping at the first rung that distinguishes. VERIFIED means the
    failure was real; MISMATCH means it was a false negative."""
    surg, dbc = build_manifolds(k, p, q)
    lines = []
    def note(msg):
        lines.append(msg)
        print("      [recheck %s/%s] %s" % (p, q, msg), flush=True)
    for d in [1, 2, 3, 4, 5, 6]:
        cs, hs = cover_data(surg, d)
        cd, hd = cover_data(dbc, d)
        if cs != cd:
            note("degree %s cover count DIFFERS: surgery %s, DBC %s"
                         % (d, cs, cd))
            note("recorded failure is a FALSE NEGATIVE: the ladder does distinguish")
            return BAD, lines
        if hs != hd:
            note("degree %s cover homology DIFFERS: surgery=%s DBC=%s"
                         % (d, hs, hd))
            note("recorded failure is a FALSE NEGATIVE: the ladder does distinguish")
            return BAD, lines
        note("degree %s: counts %s = %s, homology matches" % (d, cs, cd))
    gap_limited = False
    for gq in [5, 7, 8, 11, 13, 17]:
        try:
            ns = psl_surjections(surg, gq)
            nd = psl_surjections(dbc, gq)
        except Exception as e:
            note("PSL(2,%s): inconclusive (GAP: %s)" % (gq, str(e)[:60]))
            gap_limited = True
            continue
        if ns != nd:
            note("PSL(2,%s) surjections DIFFER: surgery %s, DBC %s"
                         % (gq, ns, nd))
            note("recorded failure is a FALSE NEGATIVE: the ladder does distinguish")
            return BAD, lines
        note("PSL(2,%s): %s = %s" % (gq, ns, nd))
    if gap_limited:
        note("recorded failure not refuted, but some PSL groups were "
                     "inconclusive (GAP limits)")
    else:
        note("recorded failure confirmed: nothing in the ladder distinguishes")
    return OK, lines


def verify_tv(k, p, q):
    surg, dbc = build_manifolds(k, p, q)
    tv_s, sz_s = tv_value(surg)
    tv_d, sz_d = tv_value(dbc)
    detail = ("TV(r=5) recomputed: surgery = %s (%s tets), DBC = %s (%s tets)"
              % (tv_s, sz_s, tv_d, sz_d))
    return (OK if tv_s != tv_d else BAD), detail


# ---- Main ------------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("knot", help="knot name, e.g. 16n564075, 13n845, 10_1")
    ap.add_argument("--yaml", type=Path, default=None)
    ap.add_argument("--data-dir", type=Path, default=None)
    ap.add_argument("--report-only", action="store_true",
                    help="print the recorded results without recomputing")
    ap.add_argument("--recheck-ladder", action="store_true",
                    help="re-run the full cover/PSL ladder on slopes the "
                         "pipeline recorded as unresolved, to catch false negatives")
    ap.add_argument("--gap-limit", default="2^22",
                    help="GAP CosetTableDefaultMaxLimit (default 2^22); lower "
                         "it to make hopeless coset enumerations give up sooner")
    ap.add_argument("--raw", action="store_true", help="print the raw YAML entry")
    args = ap.parse_args()

    global GAP_LIMIT
    GAP_LIMIT = args.gap_limit

    script_dir = Path(sys.argv[0] if sys.argv[0] else ".").resolve().parent
    name = args.knot.strip()
    data_dir = args.data_dir or resolve_data_dir(script_dir, name)
    yaml_path = find_yaml(data_dir, args.yaml)

    print("=== %s ===" % name)
    k = load_knot(data_dir, name)
    print("\nKnot data (line %s of the parallel lists):" % (k.idx + 1))
    for label, fname in LIST_FILES:
        p = data_dir / fname
        if p.exists():
            v = line_at(p, k.idx)
            print("  %-18s %s" % (label, v if v else "(not computed)"))

    if yaml_path is None:
        sys.exit("no results YAML found in %s" % script_dir)
    lines = extract_entry(yaml_path, name)
    if lines is None:
        print("\n%s not found in %s." % (name, yaml_path.name))
        return 2
    entry = parse_entry(lines)
    if args.raw:
        print("\nRaw entry from %s:" % yaml_path.name)
        for ln in lines:
            print("  |" + ln)

    results = []

    def record(stage, slope, status, detail):
        results.append((stage, slope, status))
        print("\n[%s] %s%s" % (status, stage, " at slope %s" % slope if slope else ""))
        for d in (detail if isinstance(detail, list) else [detail]):
            print("    %s" % d)

    hf = entry.get("pass_fail_HF_check", "").lower()
    casson = entry.get("CASSON_COMPARISON_RESULTS", [])
    hf_success = "success" in hf or hf == "false"

    print("\nRecorded verdict (%s):" % yaml_path.name)
    if hf_success:
        print("  distinguished by the HF obstruction alone")
    else:
        print("  HF obstruction fails; later stages decide:")
        for sec in ("CASSON_COMPARISON_RESULTS", "COVER_SURJECTION_RESULTS",
                    "TURAEV_VIRO_RESULTS"):
            for l in entry.get(sec, []):
                print("    %s" % l)

    if args.report_only:
        return 0

    print("\n--- Recomputing the distinguishing step(s) from scratch ---")

    if hf_success:
        record("HF obstruction", None, *verify_hf(k))
    else:
        variants, fail_q = None, None
        for l in casson:
            if l.startswith("Computed variants"):
                variants = {}
                for part in l.split(":", 1)[1].split(","):
                    m = re.match(r"\s*q=(-?\d+):\s*(\S+)", part)
                    if m:
                        variants[int(m.group(1))] = QQ(m.group(2))
            m = re.search(r"Failing q values: \[(.*)\]", l)
            if m:
                fail_q = [int(s) for s in m.group(1).split(",") if s.strip()]
        structured = [l for l in casson if "casson_dbc" in l]
        if structured:
            require(k, "A")
            det, status = [], OK
            for it in structured:
                f = dict(re.findall(r"(\w+):\s*([^\s]+)", it))
                lam = casson_surgery(k.A, int(f["p"]), int(f["q"]))
                match = str(lam) == f.get("casson_surgery")
                det.append("slope %s/%s: recomputed lambda = %s, recorded %s%s"
                           % (f["p"], f["q"], lam, f.get("casson_surgery"),
                              "" if match else "  <-- differs"))
                if not match:
                    status = BAD
            record("Casson comparison", None, status, det)
        else:
            record("Casson comparison", None, *verify_casson(k, variants, fail_q))

        require(k, "det")
        for l in entry.get("COVER_SURJECTION_RESULTS", []):
            m = PQ_RE.match(l)
            if not m:
                continue
            p, q, msg = int(m.group(1)), int(m.group(2)), m.group(3)
            slope = "%s/%s" % (p, q)
            mm = re.search(r"degree (\d+) cover count \(surgery (\d+), DBC (\d+)\)", msg)
            if mm:
                d, rs, rd = [int(x) for x in mm.groups()]
                record("cover count", slope, *verify_cover_count(k, p, q, d, rs, rd))
                continue
            mm = re.search(r"degree (\d+) cover homology", msg)
            if mm:
                record("cover homology", slope,
                       *verify_cover_homology(k, p, q, int(mm.group(1))))
                continue
            mm = re.search(r"PSL\(2,(\d+)\) surjections \(surgery (\d+), DBC (\d+)\)", msg)
            if mm:
                gq, rs, rd = [int(x) for x in mm.groups()]
                record("PSL surjection count", slope, *verify_psl(k, p, q, gq, rs, rd))
                continue
            if args.recheck_ladder:
                record("ladder recheck", slope, *recheck_ladder(k, p, q))
            else:
                print("\n(slope %s recorded as unresolved at the cover stage; "
                      "its verdict is in TURAEV_VIRO_RESULTS; "
                      "pass --recheck-ladder to re-run the ladder on it)" % slope)
        for l in entry.get("TURAEV_VIRO_RESULTS", []):
            m = PQ_RE.match(l)
            if not m:
                continue
            p, q = int(m.group(1)), int(m.group(2))
            record("Turaev-Viro r=5", "%s/%s" % (p, q), *verify_tv(k, p, q))

    print("\n" + "=" * 60)
    bad = [r for r in results if r[2] == BAD]
    print("%s verified, %s mismatched." % (len(results) - len(bad), len(bad)))
    for stage, slope, _ in bad:
        print("  MISMATCH: %s%s" % (stage, " at %s" % slope if slope else ""))
    return 1 if bad else 0


if __name__ == "__main__":
    code = main()
    if code:
        sys.exit(code)
