import numpy as np
import matplotlib.pyplot as plt
import main as refl
import random as rng

# Task 3
kB = 1.0
d = 0.1
T_c = 1.0
T_h = 2.0
r = 1.0
L = 2.0 * np.sqrt(r**2 - (d / 2.0)**2)
T_init = (T_c + T_h) / 2.0

alpha_arr = np.unique(np.concatenate([
    np.linspace(0.0, 0.15, 10),
    np.linspace(0.15, 0.85, 16),
    np.linspace(0.85,1.0,10)
]))


def theoretical_limit(alpha, T_c, T_h):
    c_t = -1.0 + 2.0 * np.pi / d
    sqrt_ratio = np.sqrt(T_c / T_h)
    return (1.0 + (alpha * c_t + 1.0) * sqrt_ratio) / (alpha * c_t + 1.0 + sqrt_ratio)


def next_collision(x0, y0, vx, vy, L, r):
    s2 = vx**2 + vy**2

    def project_to_circle(x, y, xc):
        dx = x - xc
        dist = np.hypot(dx, y)
        return xc + r * dx / dist, r * y / dist

    def intersect_from_inside(xc):
        dx = x0 - xc
        b = 2.0 * (dx * vx + y0 * vy)
        c = dx**2 + y0**2 - r**2
        disc = max(0.0, b**2 - 4.0 * s2 * c)
        return (-b + np.sqrt(disc)) / (2.0 * s2)

    def intersect_from_wall(xc):
        dx = x0 - xc
        return -2.0 * (dx * vx + y0 * vy) / s2

    at_origin = (x0 == 0.0 and y0 == 0.0)
    in_left = (x0 < 0.0) or (x0 == 0.0 and vx < 0.0)

    if in_left:
        t_left = intersect_from_inside(-L / 2.0) if at_origin else intersect_from_wall(-L / 2.0)
        x_hit = x0 + t_left * vx
        if x_hit <= 0.0:
            t_total = t_left
            xh, yh = project_to_circle(x_hit, y0 + t_total * vy, -L / 2.0)
            return xh, yh, t_total, 0.0, "C"

        t_hole = -x0 / vx
        t_total = intersect_from_inside(L / 2.0)
        xh, yh = project_to_circle(x0 + t_total * vx, y0 + t_total * vy, L / 2.0)
        return xh, yh, t_hole, t_total - t_hole, "H"
    else:
        t_right = intersect_from_inside(L / 2.0) if at_origin else intersect_from_wall(L / 2.0)
        x_hit = x0 + t_right * vx
        if x_hit >= 0.0:
            t_total = t_right
            xh, yh = project_to_circle(x_hit, y0 + t_total * vy, L / 2.0)
            return xh, yh, 0.0, t_total, "H"

        t_hole = -x0 / vx
        t_total = intersect_from_inside(-L / 2.0)
        xh, yh = project_to_circle(x0 + t_total * vx, y0 + t_total * vy, -L / 2.0)
        return xh, yh, t_total - t_hole, t_hole, "C"


def simulate_alpha(alpha, n_steps=100_000, n_burn=2_000):
    n_runs = 200 if alpha == 0.0 else 1
    steps_per_run = 2_000 if alpha == 0.0 else n_steps
    burn_per_run = 0 if alpha == 0.0 else n_burn

    sum_s_c = sum_s2_c = time_c = 0.0
    sum_s_h = sum_s2_h = time_h = 0.0

    for _ in range(n_runs):
        x, y = 0.0, 0.0
        v = np.random.normal(0.0, np.sqrt(kB * T_init), size=2)

        for step in range(burn_per_run + steps_per_run):
            s = np.linalg.norm(v)
            x, y, dt_c, dt_h, hit_urn = next_collision(x, y, v[0], v[1], L, r)

            if step >= burn_per_run:
                if dt_c > 0.0:
                    sum_s_c += s * dt_c
                    sum_s2_c += (s**2) * dt_c
                    time_c += dt_c
                if dt_h > 0.0:
                    sum_s_h += s * dt_h
                    sum_s2_h += (s**2) * dt_h
                    time_h += dt_h

            if hit_urn == "C":
                n = np.array([(-L / 2.0 - x) / r, -y / r])
                T_wall = T_c
            else:
                n = np.array([(L / 2.0 - x) / r, -y / r])
                T_wall = T_h

            if rng.random() < alpha:
                v = refl.thermal_reflection(n, T_wall)
            else:
                v = refl.specular_reflection(v, n)

    return (
        sum_s_c / time_c,
        sum_s_h / time_h,
        sum_s2_c / time_c,
        sum_s2_h / time_h,
    )


results = np.array([simulate_alpha(a) for a in alpha_arr])
s_c, s_h, s_c_msq, s_h_msq = results.T

fig, ax = plt.subplots(1, 3, figsize=(15, 4.5))

ax[0].scatter(alpha_arr, s_c, label=r"Cold $\langle s \rangle_C$", color="blue", s=20)
ax[0].scatter(alpha_arr, s_h, label=r"Hot $\langle s \rangle_H$", color="orange", s=20)
ax[0].set_xlabel(r"$\alpha$")
ax[0].set_ylabel("Mean speed")
ax[0].legend()

ax[1].scatter(alpha_arr, s_c_msq, label=r"Cold $\langle s^2 \rangle_C$", color="blue", s=20)
ax[1].scatter(alpha_arr, s_h_msq, label=r"Hot $\langle s^2 \rangle_H$", color="orange", s=20)
ax[1].set_xlabel(r"$\alpha$")
ax[1].set_ylabel("Mean squared speed")
ax[1].legend()

alpha_dense = np.linspace(0.0, 1.0, 200)
ax[2].scatter(alpha_arr, s_c / s_h, label=r"Simulation $\langle s \rangle_C / \langle s \rangle_H$", color="red", marker="o", s=20)
ax[2].plot(alpha_dense, theoretical_limit(alpha_dense, T_c, T_h), label="Theoretical prediction", color="black", lw=1.5)
ax[2].scatter([0, 1], [theoretical_limit(0, T_c, T_h), theoretical_limit(1, T_c, T_h)], marker="x", s=80, color="green", zorder=5, label=r"Limits $\alpha=0, 1$")
ax[2].set_xlabel(r"$\alpha$")
ax[2].set_ylabel(r"$\langle s \rangle_C / \langle s \rangle_H$")
ax[2].legend()

fig.tight_layout()
fig.savefig("Two_urn_velocity_system.png", dpi=150)
plt.show()