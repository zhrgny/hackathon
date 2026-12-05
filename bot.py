import json
import math
import sys


def wrap(angle: float) -> float:
    return (angle + math.pi) % (2.0 * math.pi) - math.pi


def dist(p1, p2) -> float:
    return math.hypot(p2[0] - p1[0], p2[1] - p1[1])


def circumradius(a, b, c) -> float:
    """Üç noktanın oluşturduğu çemberin yarıçapı (m)."""
    ab = dist(a, b)
    bc = dist(b, c)
    ca = dist(c, a)
    cross = abs((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]))
    if cross < 1e-6:
        return 1e6
    return (ab * bc * ca) / (2.0 * cross)


def signed_curvature(a, b, c) -> float:
    """İşaretli eğrilik: pozitif = sola viraj, negatif = sağa viraj."""
    ab = dist(a, b)
    bc = dist(b, c)
    ca = dist(c, a)
    cross = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
    denom = ab * bc * ca
    if denom < 1e-6:
        return 0.0
    return (2.0 * cross) / denom


def build_racing_line(points):
    """
    118.1 puanlık kararlı V2 yarış çizgisini korur ve sadece viraj girişlerinde
    kontrollü dışa açılma (Out-In-Out) ekler.
    """
    n = len(points)
    racing_pts = []
    tangents = []
    normals = []

    for i in range(n):
        p_prev = points[(i - 1) % n]
        p_next = points[(i + 1) % n]
        dx = p_next[0] - p_prev[0]
        dy = p_next[1] - p_prev[1]
        length = math.hypot(dx, dy) or 1.0
        tx, ty = dx / length, dy / length
        nx, ny = -ty, tx
        tangents.append((tx, ty))
        normals.append((nx, ny))

    # 1. Yerel viraj içi (Apex) hedefi
    apex_offsets = [0.0] * n
    curv_list = [0.0] * n
    for i in range(n):
        p_prev = points[(i - 4) % n]
        p_curr = points[i]
        p_next = points[(i + 4) % n]
        k = signed_curvature(p_prev, p_curr, p_next)
        curv_list[i] = k

        width = p_curr[2]
        kerb = p_curr[4]
        half_w = width * 0.5

        max_left = half_w - 2.15 + (1.1 if kerb == 1 else 0.0)
        max_right = half_w - 2.15 + (1.1 if kerb == 2 else 0.0)

        turn_intensity = max(-1.0, min(1.0, k * 38.0))
        if turn_intensity > 0:
            apex_offsets[i] = turn_intensity * max_left * 0.78
        else:
            apex_offsets[i] = turn_intensity * max_right * 0.78

    # 2. Viraja girmeden 25-40m önce hafif dışa açılma (Out-In-Out)
    combined_offsets = apex_offsets[:]
    for i in range(n):
        # Önümüzdeki 6. noktada (yaklaşık 30m ileride) keskin bir viraj başlıyorsa ve şu an düzdeysek
        if abs(curv_list[i]) < 0.008:
            future_k = curv_list[(i + 6) % n]
            if abs(future_k) > 0.015:
                half_w = points[i][2] * 0.5
                safe_out = max(0.0, half_w - 2.4)
                # Viraj sola ise (+), hafif sağa (-) açıl
                out_shift = -math.copysign(min(safe_out * 0.45, 3.2), future_k)
                combined_offsets[i] += out_shift

    # 3. Pürüzsüzleştirme
    smooth_offsets = [0.0] * n
    for i in range(n):
        acc = 0.0
        w_sum = 0.0
        for d in range(-6, 7):
            w = 7 - abs(d)
            acc += combined_offsets[(i + d) % n] * w
            w_sum += w
        smooth_offsets[i] = acc / w_sum

    for i in range(n):
        nx, ny = normals[i]
        rx = points[i][0] + nx * smooth_offsets[i]
        ry = points[i][1] + ny * smooth_offsets[i]
        racing_pts.append((rx, ry))

    return racing_pts, tangents, normals, smooth_offsets


def compute_speed_profile(points, racing_pts, constants, mu_asphalt, mu_gravel, tyre_factor=1.0):
    n = len(points)
    g = constants.get("G", 9.81)
    brake_accel = constants.get("BRAKE_ACCEL", 14.0)
    downforce = constants.get("DOWNFORCE", 0.0)
    rev_limit = constants.get("REV_LIMIT_SPEED", 75.0)
    tyre_grip = constants.get("TYRE_GRIP", 1.0) * tyre_factor

    eff_asphalt = mu_asphalt * tyre_grip
    eff_gravel = mu_gravel * tyre_grip

    max_speeds = [rev_limit] * n
    k = 3
    for i in range(n):
        r = circumradius(racing_pts[(i - k) % n], racing_pts[i], racing_pts[(i + k) % n])
        surface = points[i][3]
        mu = eff_gravel if surface == 1 else eff_asphalt

        v = math.sqrt(mu * g * r)
        for _ in range(3):
            dyn_mu = mu * max(0.5, 1.0 + downforce * (v * v))
            v = math.sqrt(dyn_mu * g * r)

        # Duvara çarpmayı ve hasarı önleyen optimum güvenlik marjı (%90.8)
        max_speeds[i] = min(rev_limit, v * 0.908)

    safe_brake = brake_accel * 0.79
    for _ in range(2):
        for i in range(n - 1, -1, -1):
            nxt = (i + 1) % n
            ds = dist(racing_pts[i], racing_pts[nxt])
            v_allowed = math.sqrt(max_speeds[nxt] ** 2 + 2.0 * safe_brake * ds)
            if v_allowed < max_speeds[i]:
                max_speeds[i] = v_allowed

    return max_speeds


def get_tyre_factor(distance: float, constants: dict) -> float:
    tyre_life = constants.get("TYRE_LIFE", 8000.0)
    tyre_wear = constants.get("TYRE_WEAR", 0.03)
    tyre_cliff = constants.get("TYRE_CLIFF", 0.2)
    cliff_len = constants.get("TYRE_CLIFF_LENGTH", 800.0)

    used = min(distance, tyre_life) / tyre_life
    factor = 1.0 - tyre_wear * used
    if distance > tyre_life:
        factor *= 1.0 - tyre_cliff * min(1.0, (distance - tyre_life) / cliff_len)
    return factor


def main():
    init_line = sys.stdin.readline()
    if not init_line:
        return
    init = json.loads(init_line)

    me = init["you"]
    points = init["track"]["points"]
    n = len(points)
    constants = init.get("constants", {})
    dt = init.get("dt", 0.05)
    g = constants.get("G", 9.81)

    racing_pts, tangents, normals, base_offsets = build_racing_line(points)

    est_mu_asphalt = 0.97
    est_mu_gravel = 0.56
    last_tyre_factor = 1.0

    max_speeds = compute_speed_profile(
        points, racing_pts, constants, est_mu_asphalt, est_mu_gravel, last_tyre_factor
    )

    last_idx = 0
    prev_vx = None
    prev_vy = None
    prev_surface = None
    profile_dirty = False

    for line in sys.stdin:
        msg = json.loads(line)
        if msg.get("type") != "tick":
            continue

        cars = msg["cars"]
        car = next(c for c in cars if c["id"] == me)
        if car.get("finished") or car.get("dnf"):
            continue

        x, y = car["x"], car["y"]
        vx, vy = car["vx"], car["vy"]
        speed = math.hypot(vx, vy)
        heading = car["heading"]
        surface = car.get("surface", 0)
        distance = car.get("distance", 0.0)

        if prev_vx is not None and speed > 12.0:
            ax = (vx - prev_vx) / dt
            ay = (vy - prev_vy) / dt
            total_a = math.hypot(ax, ay)
            implied_mu = total_a / g
            if prev_surface == 0 and 0.94 <= implied_mu <= 1.15:
                if implied_mu > est_mu_asphalt:
                    est_mu_asphalt = min(1.14, 0.7 * est_mu_asphalt + 0.3 * implied_mu)
                    profile_dirty = True
            elif prev_surface == 1 and 0.54 <= implied_mu <= 0.75:
                if implied_mu > est_mu_gravel:
                    est_mu_gravel = min(0.74, 0.7 * est_mu_gravel + 0.3 * implied_mu)
                    profile_dirty = True

        prev_vx, prev_vy, prev_surface = vx, vy, surface

        curr_tyre_factor = get_tyre_factor(distance, constants)
        if profile_dirty or abs(curr_tyre_factor - last_tyre_factor) > 0.01:
            last_tyre_factor = curr_tyre_factor
            max_speeds = compute_speed_profile(
                points, racing_pts, constants, est_mu_asphalt, est_mu_gravel, last_tyre_factor
            )
            profile_dirty = False

        best_i = last_idx
        best_d2 = float("inf")
        for offset in range(-15, 45):
            idx = (last_idx + offset) % n
            dx = points[idx][0] - x
            dy = points[idx][1] - y
            d2 = dx * dx + dy * dy
            if d2 < best_d2:
                best_d2 = d2
                best_i = idx
        if best_d2 > 900.0:
            best_i = min(range(n), key=lambda idx: (points[idx][0] - x) ** 2 + (points[idx][1] - y) ** 2)
        last_idx = best_i

        lookahead_m = max(11.0, min(40.0, speed * 0.62))
        steps_ahead = max(2, int(lookahead_m / 5.0))
        target_idx = (best_i + steps_ahead) % n

        nx, ny = normals[target_idx]
        target_offset = base_offsets[target_idx]
        half_w = points[target_idx][2] * 0.5

        avoid_shift = 0.0
        min_closing_dist = 999.0
        for other in cars:
            if other["id"] == me or other.get("finished") or other.get("dnf"):
                continue
            ox, oy = other["x"], other["y"]
            rel_x = ox - x
            rel_y = oy - y
            fwd = rel_x * math.cos(heading) + rel_y * math.sin(heading)
            lat = -rel_x * math.sin(heading) + rel_y * math.cos(heading)

            if -2.0 < fwd < 38.0 and abs(lat) < 4.8:
                other_speed = math.hypot(other["vx"], other["vy"])
                if other_speed < speed + 3.0 and fwd < min_closing_dist:
                    min_closing_dist = fwd
                    other_lat_track = (ox - points[target_idx][0]) * nx + (oy - points[target_idx][1]) * ny
                    avoid_shift = -4.2 if other_lat_track >= 0 else 4.2

        safe_limit = max(1.0, half_w - 2.05)
        final_offset = max(-safe_limit, min(safe_limit, target_offset + avoid_shift))
        target_x = points[target_idx][0] + nx * final_offset
        target_y = points[target_idx][1] + ny * final_offset

        desired_angle = math.atan2(target_y - y, target_x - x)
        if speed > 5.0:
            vel_angle = math.atan2(vy, vx)
            effective_heading = heading + 0.40 * wrap(vel_angle - heading)
        else:
            effective_heading = heading

        angle_diff = wrap(desired_angle - effective_heading)
        steer_gain = 2.3 if speed < 24.0 else 1.7
        steer = max(-1.0, min(1.0, angle_diff * steer_gain))

        target_speed = min(
            max_speeds[best_i],
            max_speeds[(best_i + 1) % n],
            max_speeds[(best_i + 2) % n],
        )

        if min_closing_dist < 14.0:
            target_speed = min(target_speed, speed * 0.85)

        speed_error = target_speed - speed
        if speed_error >= 0.4:
            throttle = 1.0
        elif speed_error >= -0.4:
            throttle = 0.35
        else:
            brake_strength = min(1.0, abs(speed_error) / 7.5)
            turn_penalty = max(0.35, 1.0 - abs(steer) * 0.55)
            throttle = -brake_strength * turn_penalty

        upcoming_straight = all(max_speeds[(best_i + s) % n] > 46.0 for s in range(1, 18))
        boost = (
            1.0
            if (throttle > 0.85 and upcoming_straight and abs(steer) < 0.12 and speed > 30.0 and car["energy"] > 0.05)
            else 0.0
        )

        print(
            f"@ line {x:.1f} {y:.1f} {target_x:.1f} {target_y:.1f} #4cc3ff; "
            f"dot {target_x:.1f} {target_y:.1f} #00ff88; "
            f"say {speed * 3.6:.0f}/{target_speed * 3.6:.0f} km/h | hasar:{car['damage']*100:.0f}%",
            file=sys.stderr,
        )

        print(f"{throttle:.4f} {steer:.4f} {boost:.2f}", flush=True)


if __name__ == "__main__":
    main()