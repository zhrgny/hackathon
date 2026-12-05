import json
import math
import os
import sys

# --- Ayarlanabilir parametreler (test ile seçildi) ---
P = {
    "CORNER": 0.98,      # viraj hızı güvenlik payı (μ ölçülünce)
    "CORNER0": 0.86,     # μ henüz ölçülmeden
    "BRAKE": 0.95,       # fren ivmesi payı (μ·g'nin oranı)
    "LOOK": 2,           # hedef hız için ileri bakılan nokta sayısı
    "KP": 0.6,           # orantılı gaz kazancı
    "BRAKE_GAIN": 4.0,   # fren hassasiyeti (m/s)
    "LOOKF": 1.6,
    "LMIN": 11.0,
    "LMAX": 90.0,
    "GLO": 2.3,
    "GHI": 1.7,
    "SLIP": 0.25,
    "APEX": 0.9,
    "INT": 80.0,
    "MARGIN": 2.15,
    "RK": 6,
    "RAINAHEAD": 0.1,
    "RESTALE": 0.08,
    "PROBE_CD": 6,
    "LINE": 0,           # 0: sezgisel çizgi, 1: minimum eğrilik
    "ITER": 1500,
    "LM": 2.2,           # çizginin pist kenarına bıraktığı pay (m)
    "LT": 1.0,          # direksiyon hedefi: kaç saniye ileri
    "YCL": 1.0,         # dönüş hızı, kaymasız sınırın oranı
    "BTRIG": 0.95,
    "LMODE": 1,
    "REC_OFF": 9.0,
    "AV_LAT": 3.6,
    "AV_T": 1.0,
    "AV_GAP": 4.2,
    "AV_EDGE": 1.8,
    "FOLLOW": 12.0,
    "SIDE": 0.5,
    "LINEOPT": 0,
    "RES": 0,
    "BCAP": 0.99,       # fren tetikleme: gereken / mevcut yavaşlama
}
P["G_INT"] = [50.0, 80.0, 120.0]
P["G_APEX"] = [0.8, 0.9, 1.0]
P["G_MARGIN"] = [1.9, 2.3]
for _k in list(P):
    if _k.startswith("G_"):
        continue
    if "BOT_" + _k in os.environ:
        P[_k] = float(os.environ["BOT_" + _k])

DBG = 'BOT_DBG' in os.environ
YAW_MAX_D = 2.0
YAW_FULL_D = 8.0


def wrap(a):
    return (a + math.pi) % (2.0 * math.pi) - math.pi


def dist(p1, p2):
    return math.hypot(p2[0] - p1[0], p2[1] - p1[1])


def circumradius(a, b, c):
    ab, bc, ca = dist(a, b), dist(b, c), dist(c, a)
    cross = abs((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]))
    if cross < 1e-6:
        return 1e6
    return (ab * bc * ca) / (2.0 * cross)


def signed_curvature(a, b, c):
    ab, bc, ca = dist(a, b), dist(b, c), dist(c, a)
    cross = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
    denom = ab * bc * ca
    if denom < 1e-6:
        return 0.0
    return (2.0 * cross) / denom


def build_racing_line(points):
    n = len(points)
    normals = []
    for i in range(n):
        p_prev = points[(i - 1) % n]
        p_next = points[(i + 1) % n]
        dx = p_next[0] - p_prev[0]
        dy = p_next[1] - p_prev[1]
        length = math.hypot(dx, dy) or 1.0
        normals.append((-dy / length, dx / length))

    apex = [0.0] * n
    curv = [0.0] * n
    for i in range(n):
        k = signed_curvature(points[(i - 4) % n], points[i], points[(i + 4) % n])
        curv[i] = k
        half_w = points[i][2] * 0.5
        kerb = points[i][4]
        max_left = half_w - P["MARGIN"] + (1.1 if kerb == 1 else 0.0)
        max_right = half_w - P["MARGIN"] + (1.1 if kerb == 2 else 0.0)
        t = max(-1.0, min(1.0, k * P["INT"]))
        apex[i] = t * (max_left if t > 0 else max_right) * P["APEX"]

    comb = apex[:]
    for i in range(n):
        if abs(curv[i]) < 0.008:
            fk = curv[(i + 6) % n]
            if abs(fk) > 0.015:
                safe_out = max(0.0, points[i][2] * 0.5 - 2.4)
                comb[i] += -math.copysign(min(safe_out * 0.45, 3.2), fk)

    offs = [0.0] * n
    for i in range(n):
        acc = 0.0
        ws = 0.0
        for d in range(-6, 7):
            w = 7 - abs(d)
            acc += comb[(i + d) % n] * w
            ws += w
        offs[i] = acc / ws

    rk = int(P["RK"])
    if P["LINE"] >= 1:
        offs = min_curv_offsets(points, normals, offs)
    racing = [(points[i][0] + normals[i][0] * offs[i], points[i][1] + normals[i][1] * offs[i]) for i in range(n)]
    radii = [circumradius(racing[(i - rk) % n], racing[i], racing[(i + rk) % n]) for i in range(n)]
    seg = [dist(racing[i], racing[(i + 1) % n]) for i in range(n)]
    return racing, normals, offs, radii, seg


def min_curv_offsets(points, normals, offs):
    """Elastik bant: yolu düzleştirerek eğriliği en aza indirir, pist sınırları içinde kalır."""
    n = len(points)
    lo = [0.0] * n
    hi = [0.0] * n
    for i in range(n):
        hw = points[i][2] * 0.5
        kerb = points[i][4]
        m = P["LM"]
        hi[i] = max(0.0, hw - m + (1.5 if kerb == 1 else 0.0))
        lo[i] = -max(0.0, hw - m + (1.5 if kerb == 2 else 0.0))
    px = [p[0] for p in points]
    py = [p[1] for p in points]
    nx = [q[0] for q in normals]
    ny = [q[1] for q in normals]
    o = list(offs)
    for _ in range(int(P["ITER"])):
        for i in range(n):
            a = (i - 1) % n
            b = (i + 1) % n
            mx = 0.5 * (px[a] + nx[a] * o[a] + px[b] + nx[b] * o[b])
            my = 0.5 * (py[a] + ny[a] * o[a] + py[b] + ny[b] * o[b])
            t = (mx - px[i]) * nx[i] + (my - py[i]) * ny[i]
            o[i] = lo[i] if t < lo[i] else hi[i] if t > hi[i] else t
    return o


def tyre_factor(distance, c):
    life = c.get("TYRE_LIFE", 8000.0)
    used = min(distance, life) / life
    f = c.get("TYRE_GRIP", 1.0) * (1.0 - c.get("TYRE_WEAR", 0.03) * used)
    if distance > life:
        f *= 1.0 - c.get("TYRE_CLIFF", 0.2) * min(1.0, (distance - life) / c.get("TYRE_CLIFF_LENGTH", 800.0))
    return f


def speed_profile(points, radii, seg, c, mu_a, mu_g, tf, corner):
    n = len(points)
    g = c.get("G", 9.81)
    brake = c.get("BRAKE_ACCEL", 14.0)
    df = c.get("DOWNFORCE", 0.0)
    drag = c.get("DRAG", 0.0008)
    vmax = min(c.get("REV_LIMIT_SPEED", 75.0), 80.0)
    mus = [(mu_g if p[3] == 1 else mu_a) * tf for p in points]
    vs = [0.0] * n
    for i in range(n):
        mu = mus[i]
        r = radii[i]
        if df > 0:
            denom = 1.0 / r - mu * df * g
            v = math.sqrt(mu * g / denom) if denom > 1e-9 else vmax
        elif df < 0:
            v = math.sqrt(mu * g * r)
            for _ in range(4):
                v = math.sqrt(mu * max(0.5, 1.0 + df * v * v) * g * r)
        else:
            v = math.sqrt(mu * g * r)
        vs[i] = min(vmax, v * corner)
    bf = P["BRAKE"]
    for _ in range(2):
        for i in range(n - 1, -1, -1):
            j = (i + 1) % n
            vj = vs[j]
            mu = min(mus[i], mus[j])
            a = min(brake, mu * max(0.5, 1.0 + df * vj * vj) * g) * bf + drag * vj * vj
            v = math.sqrt(vj * vj + 2.0 * a * seg[i])
            if v < vs[i]:
                vs[i] = v
    return vs


class Grip:
    """Bir yüzeyin tutunması: kuru μ ve yağmur kaybı (wetLoss), ölçümlerden çözülür."""

    def __init__(self, mu_lo, l_lo, l_hi, k):
        self.mu_lo = mu_lo
        self.l_lo = l_lo * k
        self.l_hi = l_hi * k
        self.dry = None      # yağmursuz ölçülen μ
        self.wa = None       # ilk ıslak ölçüm (r, μ)
        self.wb = None       # son ıslak ölçüm (r, μ)
        self.last_r = None   # son ölçümdeki yağmur

    def add(self, r, m):
        self.last_r = r
        if r < 0.005:
            self.dry = m
        else:
            if self.wa is None or abs(r - self.wa[0]) < 0.02:
                self.wa = (r, m)
            self.wb = (r, m)

    def known(self):
        return self.dry is not None or self.wb is not None

    def stale(self, r):
        return self.last_r is None or abs(r - self.last_r) > P["RESTALE"]

    def loss(self):
        if self.dry is not None and self.wb is not None and self.wb[0] > 0.05:
            L = (1.0 - self.wb[1] / self.dry) / self.wb[0]
            return min(self.l_hi, max(self.l_lo, L))
        if self.wa is not None and self.wb is not None and abs(self.wa[0] - self.wb[0]) > 0.2:
            (ra, va), (rb, vb) = self.wa, self.wb
            den = va * rb - vb * ra
            if abs(den) > 1e-9:
                L = (va - vb) / den
                return min(self.l_hi, max(self.l_lo, L))
        return None

    def predict(self, r):
        L = self.loss()
        if self.dry is not None:
            return self.dry * (1.0 - r * (self.l_hi if L is None else L))
        if self.wb is not None:
            rb, vb = self.wb
            if L is not None:
                return vb * (1.0 - r * L) / (1.0 - rb * L)
            return min(vb * (1.0 - r * q) / (1.0 - rb * q) for q in (self.l_lo, self.l_hi))
        return self.mu_lo * (1.0 - r * self.l_hi)

    def dbg(self):
        return f"[d={self.dry} w={self.wb} L={self.loss()}]"



def profile2(points, radii, seg, c, mu_a, mu_g, tf, corner):
    """Her yarış çizgisi noktası için en yüksek hız: viraj sınırı + sürtünme çemberiyle geriye fren."""
    n = len(points)
    g = c.get("G", 9.81)
    brake = c.get("BRAKE_ACCEL", 14.0)
    df = c.get("DOWNFORCE", 0.0)
    drag = c.get("DRAG", 0.0008)
    vmax = min(c.get("REV_LIMIT_SPEED", 75.0), 85.0)
    mus = [(mu_g if p[3] == 1 else mu_a) * tf for p in points]
    vs = [0.0] * n
    for i in range(n):
        mu = mus[i]
        k = 1.0 / radii[i]
        if df > 0:
            den = k - mu * g * df
            v = math.sqrt(mu * g / den) if den > 1e-9 else vmax
        else:
            v = math.sqrt(mu * g / max(k, 1e-9))
            for _ in range(4):
                v = math.sqrt(mu * max(0.5, 1.0 + df * v * v) * g / max(k, 1e-9))
        if P["RES"] > 0:
            roll = 0.05 if points[i][3] == 1 else 0.01
            v = min(v, vmax)
            for _ in range(3):
                am = mu * max(0.5, 1.0 + df * v * v) * g
                res = (drag * v * v + roll * v) * P["RES"]
                v = math.sqrt(radii[i] * math.sqrt(max(0.09 * am * am, am * am - res * res)))
        vs[i] = min(vmax, v * corner)
    bf = P["BRAKE"]
    for _ in range(2):
        for i in range(n - 1, -1, -1):
            j = (i + 1) % n
            vj = vs[j]
            mu = min(mus[i], mus[j]) * max(0.5, 1.0 + df * vj * vj) * g
            lat = vj * vj / radii[j]
            a = math.sqrt(max(0.0, mu * mu - lat * lat))
            a = min(brake, a) * bf + drag * vj * vj
            v = math.sqrt(vj * vj + 2.0 * a * seg[i])
            if v < vs[i]:
                vs[i] = v
    return vs


def ideal_lap(points, radii, seg, c):
    vs = profile2(points, radii, seg, c, 1.0, 0.65, 1.0, 1.0)
    n = len(points)
    acc = c.get("ENGINE_ACCEL", 9.0)
    pw = c.get("ENGINE_POWER", 225.0)
    drag = c.get("DRAG", 0.0008)
    v = vs[0]
    t = 0.0
    for rep in range(2):
        t = 0.0
        for i in range(n):
            j = (i + 1) % n
            a = min(acc, pw / max(v, 1.0)) - drag * v * v
            v2 = min(vs[j], math.sqrt(max(0.0, v * v + 2.0 * a * seg[i])))
            t += 2.0 * seg[i] / max(v + v2, 0.1)
            v = v2
    return t


def best_line(points, c):
    best = None
    for it in P["G_INT"]:
        for ap in P["G_APEX"]:
            for mg in P["G_MARGIN"]:
                P["INT"], P["APEX"], P["MARGIN"] = it, ap, mg
                res = build_racing_line(points)
                t = ideal_lap(points, res[3], res[4], c)
                if best is None or t < best[0]:
                    best = (t, res, (it, ap, mg))
    if DBG:
        print(f"LINE {best[2]} {best[0]:.2f}", file=sys.stderr)
    return best[1]


def main():
    init = json.loads(sys.stdin.readline())
    me = init["you"]
    points = init["track"]["points"]
    n = len(points)
    c = init.get("constants", {})
    dt = init.get("dt", 0.05)
    g = c.get("G", 9.81)
    yaw_grip = c.get("YAW_GRIP", 1.1)
    yaw_max = c.get("YAW_MAX", YAW_MAX_D)
    yaw_full = c.get("YAW_FULL_SPEED", YAW_FULL_D)
    df = c.get("DOWNFORCE", 0.0)
    kerb_grip = c.get("KERB_GRIP", 0.85)
    eng_acc = c.get("ENGINE_ACCEL", 9.0)
    eng_pow = c.get("ENGINE_POWER", 225.0)
    brake_acc = c.get("BRAKE_ACCEL", 14.0)
    dpl = c.get("DAMAGE_POWER_LOSS", 0.5)
    setup = init.get("setup", {})
    overboost = setup.get("boost") == "overboost"

    if P["LINEOPT"] > 0:
        racing, normals, offs, radii, seg = best_line(points, c)
    else:
        racing, normals, offs, radii, seg = build_racing_line(points)
    cum = [0.0] * (n + 1)
    for i in range(n):
        cum[i + 1] = cum[i] + seg[i]
    total = cum[n]

    wet_k = 0.3 if setup.get("tyres") == "wet" else 1.0
    grip = [Grip(0.95, 0.25, 0.40, wet_k), Grip(0.55, 0.10, 0.20, wet_k)]
    corner = P["CORNER0"]
    prof_key = None
    vs = profile2(points, radii, seg, c, 0.95 * 0.6, 0.55 * 0.8, tyre_factor(0.0, c), corner)

    last = 0
    prev = None
    probe_cd = 0
    stuck = 0
    rev_t = 0
    lt = P["LT"]

    for line in sys.stdin:
        msg = json.loads(line)
        if msg.get("type") != "tick":
            continue
        cars = msg["cars"]
        car = next(cc for cc in cars if cc["id"] == me)
        if car.get("finished") or car.get("dnf"):
            print("0 0", flush=True)
            continue

        x, y = car["x"], car["y"]
        vx, vy = car["vx"], car["vy"]
        speed = math.hypot(vx, vy)
        heading = car["heading"]
        ch, sh = math.cos(heading), math.sin(heading)
        vlong = vx * ch + vy * sh
        surface = car.get("surface", 0)
        distance = car.get("distance", 0.0)
        rain = float(msg.get("rain", 0.0) or 0.0)

        # --- tutunma ölçümü (dönüş sınırına takılan tick'lerden) ---
        if prev is not None:
            ph, pvx, pvy, pst, psurf, pdist, prain = prev
            pv = pvx * math.cos(ph) + pvy * math.sin(ph)
            av = abs(pv)
            if av > 10.0 and psurf in (0, 1, 3):
                yaw_cmd = abs(pst) * yaw_max * min(1.0, av / yaw_full)
                yaw_real = abs(wrap(heading - ph)) / dt
                if yaw_real > 0.02 and yaw_real < yaw_cmd * 0.995:
                    mu_eff = yaw_real * max(av, 1.0) / (yaw_grip * g)
                    base = mu_eff / (tyre_factor(pdist, c) * max(0.5, 1.0 + df * pv * pv))
                    if psurf == 3:
                        base /= kerb_grip
                    grip[1 if psurf == 1 else 0].add(prain, base)

        r_plan = rain
        if prev is not None and rain > prev[6]:
            r_plan = min(1.0, rain + P["RAINAHEAD"])
        mu_a = grip[0].predict(r_plan)
        mu_g = grip[1].predict(r_plan)
        tf = tyre_factor(distance, c)
        if grip[0].known() and corner != P["CORNER"]:
            corner = P["CORNER"]
        key = (round(mu_a, 3), round(mu_g, 3), round(tf, 3), corner)
        if key != prof_key:
            prof_key = key
            vs = profile2(points, radii, seg, c, mu_a, mu_g, tf, corner)

        # şu anki yüzeyin tutunması (ivme hesabı için)
        if surface == 1:
            mu_here = mu_g
        elif surface == 3:
            mu_here = mu_a * kerb_grip
        elif surface == 2:
            mu_here = 0.35 * (1.0 - 0.3 * r_plan)
        else:
            mu_here = mu_a
        mu_here *= tf * max(0.5, 1.0 + df * vlong * vlong)
        amax = mu_here * g

        # --- yarış çizgisinde en yakın nokta ---
        bi = last
        bd = float("inf")
        for o in range(-8, 25):
            k = (last + o) % n
            dx = racing[k][0] - x
            dy = racing[k][1] - y
            d2 = dx * dx + dy * dy
            if d2 < bd:
                bd = d2
                bi = k
        if bd > 900.0:
            bi = min(range(n), key=lambda k: (racing[k][0] - x) ** 2 + (racing[k][1] - y) ** 2)
        last = bi

        # --- direksiyon: pure pursuit, kaymasız dönüş sınırıyla ---
        ld = max(P["LMIN"], speed * lt)
        ti = bi
        for _ in range(n):
            ti = (ti + 1) % n
            dx = racing[ti][0] - x
            dy = racing[ti][1] - y
            if dx * dx + dy * dy >= ld * ld:
                break
        tx, ty = racing[ti]

        # --- diğer arabalar: çarpışma süresine göre sollama ya da takip ---
        closest = 999.0
        spd_cap = 1e9
        side_push = 0.0
        thr_ttc = 1e9
        thr_car = None
        mvx, mvy = vx, vy
        for other in cars:
            if other["id"] == me or other.get("finished") or other.get("dnf"):
                continue
            rx = other["x"] - x
            ry = other["y"] - y
            fwd = rx * ch + ry * sh
            lat = -rx * sh + ry * ch
            if fwd > 60.0 or fwd < -8.0 or abs(lat) > 12.0:
                continue
            o_along = other["vx"] * ch + other["vy"] * sh
            closing = speed - o_along
            if 0.0 < fwd and abs(lat) < P["AV_LAT"]:
                if fwd < closest:
                    closest = fwd
                if closing > 0.1:
                    ttc = max(0.0, fwd - 3.2) / closing
                    if ttc < thr_ttc:
                        thr_ttc = ttc
                        thr_car = (other, o_along, fwd)
            elif abs(fwd) < 4.0 and abs(lat) < 5.0:
                # yanımızda: hafif uzaklaş
                side_push += -math.copysign(P["SIDE"], lat) * (5.0 - abs(lat))
        if thr_car is not None and thr_ttc < P["AV_T"]:
            other, o_along, fwd = thr_car
            nx, ny = normals[ti]
            half = points[ti][2] * 0.5 - P["AV_EDGE"]
            o_other = (other["x"] - points[ti][0]) * nx + (other["y"] - points[ti][1]) * ny
            o_me = offs[ti]
            cands = [o for o in (o_other + P["AV_GAP"], o_other - P["AV_GAP"]) if -half <= o <= half]
            if cands:
                newo = min(cands, key=lambda o: abs(o - o_me))
                tx = points[ti][0] + nx * newo
                ty = points[ti][1] + ny * newo
            else:
                spd_cap = max(0.0, o_along - 0.5) if fwd < P["FOLLOW"] else o_along + 2.0
        if side_push != 0.0:
            nx, ny = normals[ti]
            tx += nx * side_push
            ty += ny * side_push

        dx = tx - x
        dy = ty - y
        l2 = math.hypot(dx, dy) or 1.0
        alpha = wrap(math.atan2(dy, dx) - heading)
        v_eff = max(abs(vlong), 1.0)
        yaw_des = 2.0 * v_eff * math.sin(alpha) / l2
        ylim = P["YCL"] * amax / v_eff
        if yaw_des > ylim:
            yaw_des = ylim
        elif yaw_des < -ylim:
            yaw_des = -ylim
        ts = min(1.0, abs(vlong) / yaw_full)
        if ts > 0.05:
            steer = yaw_des / (yaw_max * ts)
        else:
            steer = 2.0 * alpha
        if vlong < -0.5:
            steer = -steer
        steer = max(-1.0, min(1.0, steer))

        # --- hız: en geç frenleme ---
        a_side = v_eff * abs(yaw_des)
        avail = math.sqrt(max(0.0, amax * amax - a_side * a_side))
        req = 0.0
        sp2 = speed * speed
        d0 = 0.0
        j = bi
        horizon = sp2 / 4.0 + 20.0
        while d0 < horizon:
            vj = vs[j]
            if vj < speed:
                need = (sp2 - vj * vj) / (2.0 * max(d0, 0.5))
                if need > req:
                    req = need
            d0 += seg[j]
            j = (j + 1) % n
            if j == bi:
                break
        if P["LMODE"] == 1:
            target = min(vs[(bi + k) % n] for k in range(int(P["LOOK"]) + 1))
            target = min(target, spd_cap)
            err = target - speed
            if err < -0.3:
                throttle = -min(1.0, -err / P["BRAKE_GAIN"])
                throttle = max(throttle, -P["BCAP"] * avail / brake_acc)
            else:
                v1 = max(abs(vlong), 1.0)
                full = min(eng_acc, eng_pow / v1) * (1.0 - dpl * car.get("damage", 0.0))
                cap = 1.0 if full <= 1e-6 else max(0.0, min(1.0, avail / full))
                throttle = min(cap, 1.0 if err > 1.0 else max(0.0, 0.3 + err * P["KP"]))
        elif req > avail * P["BTRIG"] * P["BRAKE"] or vs[bi] < speed - 1.0:
            throttle = -min(1.0, max(req, 2.0) / brake_acc)
        else:
            v1 = max(abs(vlong), 1.0)
            full = min(eng_acc, eng_pow / v1) * (1.0 - dpl * car.get("damage", 0.0))
            throttle = 1.0 if full <= 1e-6 else max(0.0, min(1.0, avail / full))

        # --- sıkışma kurtarma: uzun süre duruyorsak geri vites ---
        if speed < 1.5 and throttle > 0.2:
            stuck += 1
        elif speed > 4.0:
            stuck = 0
        if stuck > 30:
            rev_t = 45
            stuck = 0
        # pistten çok uzaktaysak: yakın noktayı hedefle, gazı sınırlama
        off = math.sqrt(bd)
        if off > P["REC_OFF"] and rev_t == 0:
            k = (bi + 3) % n
            a2 = wrap(math.atan2(racing[k][1] - y, racing[k][0] - x) - heading)
            steer = max(-1.0, min(1.0, 3.0 * a2))
            if abs(a2) > 1.2 and speed < 3.0:
                rev_t = 30
            else:
                throttle = 0.6 if speed < 12.0 else min(throttle, 0.3)
        if rev_t > 0:
            rev_t -= 1
            throttle = -1.0
            steer = -1.0 if alpha > 0 else 1.0

        # --- μ ölçüm darbesi ---
        need = (surface == 0 and grip[0].stale(rain)) or (surface == 1 and grip[1].stale(rain))
        if need and speed > 14.0 and abs(yaw_des) < 0.05 and probe_cd <= 0 and closest > 30.0:
            steer = 1.0 if alpha >= 0 else -1.0
            probe_cd = int(P["PROBE_CD"])
        probe_cd -= 1

        # --- boost ---
        boost = 0.0
        if throttle >= 0.999 and abs(yaw_des) < 0.05 and speed > 28.0 and car["energy"] > 0.02:
            if overboost:
                ahead = all(vs[(bi + s) % n] > 50.0 for s in range(1, 30))
            else:
                ahead = all(vs[(bi + s) % n] > speed + 4.0 for s in range(1, 14))
            if ahead:
                boost = 1.0

        if msg["tick"] % 5 == 0:
            hava = f"YAĞMUR {rain:.2f}" if rain > 0 else "kuru"
            print(f"@ say {hava} | {speed * 3.6:.0f} km/h | tutunma {mu_a:.2f}", file=sys.stderr, flush=True)
        if DBG:
            print(f"T {msg['tick']} {speed:.2f} {vs[bi]:.2f} {throttle:.3f} {steer:.3f} {surface} {bi} {math.sqrt(bd):.2f} {x:.2f} {y:.2f} {req:.2f} {avail:.2f} {yaw_des:.3f} {mu_a:.3f}", file=sys.stderr)
        prev = (heading, vx, vy, steer, surface, distance, rain)
        print(f"{throttle:.4f} {steer:.4f} {boost:.0f}", flush=True)


if __name__ == "__main__":
    main()
