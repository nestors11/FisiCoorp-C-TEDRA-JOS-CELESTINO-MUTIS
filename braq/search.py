"""Blind optimization over fixed x and positive interior depths."""
import numpy as np
from scipy.optimize import minimize

from .physics import G, Track

GRIDS = (12, 32, 80)
SEEDS = ("linear", "early", "dip")


def objective(interior, x, end_y):
    y = np.r_[0, interior, end_y]
    slope_step = np.diff(y)
    length = np.hypot(np.diff(x), slope_step)
    speed = np.sqrt(2 * G * y)
    speed_sum = speed[:-1] + speed[1:]
    segment_time = 2 * length / speed_sum
    geometry = 2 * slope_step / (length * speed_sum)
    speed_derivative = G / speed[1:-1]
    gradient = geometry[:-1] - geometry[1:]
    gradient -= speed_derivative * (segment_time[:-1] / speed_sum[:-1] +
                                    segment_time[1:] / speed_sum[1:])
    return float(segment_time.sum()), gradient


def optimize(x_end, y_end):
    results = []
    histories = {}
    best_curves = {}
    for segments in GRIDS:
        # Cluster nodes near the singular start without using a reference shape.
        u = np.linspace(0, 1, segments + 1)
        x = x_end * u**3
        fraction = x / x_end
        initials = [
            y_end * fraction,
            y_end * np.sqrt(fraction),
            y_end * (fraction + np.sin(np.pi * fraction)),
        ]
        ceiling = 4 * (x_end + y_end)
        for name, initial in zip(SEEDS, initials):
            states = [initial.copy()]
            times = [Track(x, initial).duration]

            def record(interior):
                depth = np.r_[0, interior, y_end]
                states.append(depth)
                times.append(Track(x, depth).duration)

            fit = minimize(objective, initial[1:-1], args=(x, y_end), jac=True,
                           bounds=[(1e-10 * y_end, ceiling)] * (segments - 1),
                           method="L-BFGS-B", callback=record,
                           options={"ftol": 2e-14, "gtol": 2e-9, "maxiter": 8000})
            states_array = np.asarray(states)
            times_array = np.asarray(times)
            best_index = int(np.argmin(times_array))
            history = np.stack((np.broadcast_to(x, states_array.shape), states_array), axis=-1)
            histories[f"{segments}_{name}"] = (history, times_array)
            results.append(dict(segments=segments, seed=name, time=times[best_index],
                                iterations=int(fit.nit), evaluations=int(fit.nfev),
                                success=bool(fit.success), message=str(fit.message),
                                initial_time=times[0], best_iteration=best_index,
                                max_depth=float(states_array[best_index].max()),
                                max_depth_bound=ceiling, min_interior_depth_bound=1e-10*y_end))
            if segments not in best_curves or times[best_index] < best_curves[segments][0]:
                best_curves[segments] = (times[best_index], history[best_index])
    return results, histories, best_curves
