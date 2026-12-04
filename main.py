import json, os
from math import log10
from statistics import median


def classify(times, values):
    y = [log10(x) for x in values]
    n = len(y)
    ranked_vals = sorted(y)
    jumps = [ranked_vals[k + 1] - ranked_vals[k] for k in range(len(ranked_vals) - 1)]
    split_pos = max(range(len(jumps)), key=lambda k: jumps[k]) if jumps else 0
    biggest_jump = jumps[split_pos] if jumps else 0.0
    active = list(range(n))
    if biggest_jump >= 0.5:
        cut_level = (ranked_vals[split_pos] + ranked_vals[split_pos + 1]) / 2
        low_side = [idx for idx, val in enumerate(y) if val <= cut_level]
        high_side = [idx for idx, val in enumerate(y) if val > cut_level]
        span_high = times[high_side[-1]] - times[high_side[0]]
        span_low = times[low_side[-1]] - times[low_side[0]]
        cross_count = sum(1 for idx in low_side if times[idx] > times[high_side[0]])
        split_ok = (len(high_side) >= 7 and len(low_side) >= 6
                    and span_high >= 14 and span_low >= 10
                    and cross_count <= len(low_side) // 10)
        if not split_ok and len(high_side) >= 5:
            active = high_side
    picked_times = [times[pos] for pos in active]
    picked_vals = [y[pos] for pos in active]
    at, ay = picked_times, picked_vals
    m = len(active)
    if m < 15 or at[-1] - at[0] < 14:
        return "insufficient_data", None
    C = []
    for i in range(m):
        nb = [ay[j] for j in (i - 2, i - 1, i + 1, i + 2) if 0 <= j < m]
        if len(nb) >= 2 and abs(ay[i] - median(nb)) > 0.35 and max(nb) - min(nb) < 0.3:
            continue
        C.append((at[i], ay[i], i))
    ct = [c[0] for c in C]
    cy = [c[1] for c in C]
    mc = len(C)
    if mc < 3:
        return "insufficient_data", None
    base = median(cy)
    dy = [median(cy[max(0, i - 1):i + 2]) for i in range(mc)]

    def gates(ap):
        return ap >= 6 and at[ap - 1] - at[0] >= 10 and m - ap >= 7 and at[-1] - at[ap] >= 14

    E = 0.07
    B = min(40, mc)
    bl = []
    bs = []
    for k in range(B):
        a, b = k * mc // B, (k + 1) * mc // B
        bl.append(median(dy[a:b]))
        bs.append(a)

    def l1(a, b, p):
        return sum(abs(x - p) for x in bl[a:b])

    flat = l1(0, B, median(bl))
    bt = None
    for k in range(3, B - 2):
        p, q = median(bl[:k]), median(bl[k:])
        c = l1(0, k, p) + l1(k, B, q)
        if bt is None or c < bt[0]:
            bt = (c, k, p, q)
    sk = None
    i = 0
    while i < mc:
        if cy[i] >= base + E:
            b = i
            while b + 1 < mc and cy[b + 1] >= base + E:
                b += 1
            na = b - i + 1
            if b + 1 < mc and i >= 1 and (na >= 2 or (na == 1 and cy[i] >= base + 0.15
                    and any(cy[j] >= base + 0.08 for j in range(max(0, i - 4), min(mc, i + 5)) if j != i))):
                pr = median(cy[max(0, i - 12):i])
                po = median(cy[b + 1:b + 11])
                if na >= 2:
                    tp = sorted(cy[i:b + 1])
                    ef = (tp[-1] + tp[-2]) / 2 - pr
                else:
                    ef = median(cy[i:b + 1]) - pr
                if ef >= (0.16 if na == 1 else 0.1) and abs(po - pr) <= 0.45 * ef + 0.03 and gates(C[i][2]):
                    sc = ef * na
                    if sk is None or sc > sk[0]:
                        sk = (sc, (ct[i - 1] + ct[i]) / 2 if i > 0 else ct[0], i, b)
            i = b + 1
        else:
            i += 1
    df = [abs(cy[i + 1] - cy[i]) for i in range(mc - 1)]
    sigr = max(1.4826 * median(df) / 1.4142, 0.005) if df else 0.01

    def rise_onset(h, e):
        cc = e - h
        if cc < 0.1:
            return None
        dl = max(0.035, 1.8 * sigr)
        thi = h + max(dl, 0.12 * cc)
        tlo = h + max(0.3 * dl, 0.04 * cc)
        for i in range(mc):
            if dy[i] < thi:
                continue
            if ct[-1] - ct[i] < 10:
                continue
            if any(tlo > dy[j] > h - 0.25 for j in range(i, mc) if ct[j] - ct[i] <= 10):
                continue
            if not any(cy[j] >= h + min(0.12, 0.35 * cc) for j in range(i, mc) if ct[j] - ct[i] <= 40):
                continue
            bk = i
            while bk > 0 and dy[bk - 1] > tlo:
                bk -= 1
            on = (ct[bk - 1] + ct[bk]) / 2 if 0 < bk < mc else ct[bk]
            if i > bk and dy[i] > dy[bk] and ct[i] > ct[bk]:
                on = min(on, ct[bk] - (dy[bk] - h) * (ct[i] - ct[bk]) / (dy[i] - dy[bk]))
            on = max(on, ct[bk] - 4)
            return on, C[bk][2]
        return None

    step = None
    if bt and bt[0] < flat:
        c, k, p, q = bt
        a = bs[k]
        if q - p >= E and gates(C[a][2]):
            step = (k, p, q, a)
    if sk:
        if step:
            b1 = sk[2] * B // mc
            b2 = min(B - 1, sk[3] * B // mc)
            c3 = (l1(0, b1, median(bl[:b1]) if b1 else median(bl))
                  + l1(b1, b2 + 1, median(bl[b1:b2 + 1]))
                  + l1(b2 + 1, B, median(bl[b2 + 1:]) if b2 + 1 < B else median(bl)))
            if c3 >= 0.95 * bt[0]:
                sk = None
        if sk:
            return "spike_recovery", min(max(sk[1], times[0]), times[-1])
    if step:
        k, p, q, a = step
        post = bl[k:]
        tr = max(1, len(post) // 3)
        cl = max(median(post[-tr:]) - median(post[:tr]),
                 median(post[-3:]) - median(post[:3]) if len(post) >= 6 else 0)
        if cl >= 0.1:
            ro = rise_onset(p, median(bl[-3:]))
            if ro:
                return "sustained_rise", min(max(ro[0], times[0]), times[-1])
        w = max(1, mc // B)
        j = max(range(max(1, a - w), min(mc, a + w)), key=lambda j: dy[j] - dy[j - 1])
        return "step_stable", min(max((ct[j - 1] + ct[j]) / 2, times[0]), times[-1])
    for mt in range(2, 6):
        if mc - mt < 6:
            continue
        tl = dy[mc - mt:]
        pr = dy[:mc - mt]
        pm = median(pr)
        tm = median(tl)
        if min(tl) < pm + 0.1 or any(x >= tm - 0.03 for x in pr):
            continue
        if tl[-1] < tl[0] - 0.05 and ct[mc - mt] - ct[mc - mt - 1] > 10:
            continue
        ft = ct[mc - mt]
        pre = max((u for u in at if u < ft), default=None)
        if pre is not None and at[-1] - (pre + ft) / 2 < 7:
            return "insufficient_data", None
    return "no_change", None


if __name__ == "__main__":
    I = os.getenv("MAKEFUN_INPUT_DIR", "/input")
    O = os.getenv("MAKEFUN_OUTPUT_DIR", "/output")
    for f in os.listdir(I):
        if f.endswith(".in"):
            d = json.load(open(I + "/" + f))
            try:
                lab, on = classify(d["timestamps"], d["values"])
            except Exception:
                lab, on = "no_change", None
            open(O + "/" + f[:-3] + ".out", "w").write(json.dumps({"label": lab, "onset_time": on}))
