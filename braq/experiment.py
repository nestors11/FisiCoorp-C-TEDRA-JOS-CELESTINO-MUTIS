"""Run all experiments and serialize the inputs used by the video."""
import csv
import hashlib
import json
from pathlib import Path
import platform

import numpy as np
import scipy
from scipy.integrate import solve_ivp

from .physics import G, MASS, race, cycloid
from .search import optimize

OUTPUT = Path("output")
DATA = OUTPUT / "data"
CASES = [(4, 3), (1.5, 3), (9, 3)]


def simulate(reuse=False):
    DATA.mkdir(parents=True, exist_ok=True)
    stamp = DATA / "simulation.sha256"
    digest = hashlib.sha256(f"{platform.python_version()}:{np.__version__}:{scipy.__version__}".encode())
    for source in ("physics.py", "search.py", "experiment.py"):
        digest.update(Path(__file__).with_name(source).read_bytes())
    key = digest.hexdigest()
    products = ("race.csv", "tracks.npz", "results.json")
    if reuse and stamp.is_file() and stamp.read_text() == key:
        if all((DATA / name).is_file() for name in products):
            return json.loads((DATA / "results.json").read_text())
    stamp.unlink(missing_ok=True)
    x_end, y_end = CASES[0]
    tracks = race(x_end, y_end, 4096)
    reference = race(x_end, y_end, 16384)
    grid = np.unique(np.r_[np.linspace(0, max(t.duration for t in tracks.values()), 3001),
                           [t.duration for t in tracks.values()]])
    report = dict(parameters=dict(g=G, mass=MASS, A=[0, 0], B=[x_end, y_end],
                                  race_segments=4096, reference_segments=16384,
                                  python=platform.python_version(), numpy=np.__version__,
                                  scipy=scipy.__version__, random_seed=None),
                  race={}, cases=[])
    arrays = {"time": grid}
    with (DATA / "race.csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["track", "clock_s", "x_m", "depth_m", "speed_m_s", "energy_J", "arrived"])
        for name, track in tracks.items():
            points, speed = track.sample(grid)
            energy = .5 * MASS * speed**2 - MASS * G * points[:, 1]
            ref_points, ref_speed = reference[name].sample(grid)
            report["race"][name] = dict(
                time=track.duration, length=track.length, final_speed=float(track.v[-1]),
                energy_residual=float(np.abs(energy).max()),
                time_mesh_error=abs(track.duration-reference[name].duration),
                position_mesh_error=float(np.linalg.norm(points-ref_points, axis=1).max()),
                speed_mesh_error=float(np.abs(speed-ref_speed).max()),
                timeline_midpoint_error=float(np.linalg.norm(
                    track.sample((grid[1:]+grid[:-1])/2)[0] - (points[1:]+points[:-1])/2,
                    axis=1).max()),
            )
            arrays[name] = track.points
            arrays[name+"_samples"] = np.column_stack((points, speed))
            writer.writerows((name, t, x, y, v, e, t >= track.duration)
                             for t, (x, y), v, e in zip(grid, points, speed, energy))

    # Integrate tangential dynamics independently on the continuous quintic.
    def rhs(_, state):
        x, speed = state
        slope = 5 * y_end / x_end * (1-x/x_end)**4
        norm = np.hypot(1, slope)
        return speed/norm, G*slope/norm

    def arrival(_, state):
        return state[0] - x_end

    arrival.terminal = True
    ode = solve_ivp(rhs, (0, 4), (0, 0), events=arrival, rtol=1e-11, atol=1e-12)
    ode_time = float(ode.t_events[0][0])
    report["straight_analytic"] = float(np.sqrt(2*(x_end**2+y_end**2)/(G*y_end)))
    report["quintic_ode"] = dict(time=ode_time,
                                 error=abs(ode_time-tracks["descenso"].duration),
                                 evaluations=ode.nfev)
    # Finish all blind searches before resolving any analytic reference.
    searches = [optimize(*case) for case in CASES]
    for case_index, ((x, y), (runs, histories, best)) in enumerate(zip(CASES, searches)):
        analytic, time, a, theta_f = cycloid(x, y)
        arrays[f"case{case_index}_cycloid"] = analytic
        findings = []
        for n, (found_time, curve) in best.items():
            reference_y = np.interp(curve[:, 0], analytic[:, 0], analytic[:, 1])
            findings.append(dict(segments=n, time=found_time,
                                 relative_error=(found_time-time)/time,
                                 node_depth_rmse=float(np.sqrt(np.mean((curve[:, 1]-reference_y)**2)))))
            arrays[f"case{case_index}_best_{n}"] = curve
        for history_id, (curves, times) in histories.items():
            arrays[f"case{case_index}_{history_id}_curves"] = curves
            arrays[f"case{case_index}_{history_id}_times"] = times
        report["cases"].append(dict(X=x, Y=y, analytic_time=time, a=a, theta_f=theta_f,
                                    analytic_max_depth=a*(1-np.cos(min(theta_f, np.pi))),
                                    runs=runs, refinement=findings))
    np.savez_compressed(DATA / "tracks.npz", **arrays)
    (DATA / "results.json").write_text(json.dumps(report, indent=2)+"\n")
    stamp.write_text(key)
    return report


def load():
    return json.loads((DATA / "results.json").read_text()), np.load(DATA / "tracks.npz")


def validate():
    report, arrays = load()
    g = report["parameters"]["g"]
    end = report["parameters"]["B"]
    assert abs(report["race"]["recta"]["time"]-report["straight_analytic"]) < 1e-12
    assert report["quintic_ode"]["error"] < 2e-6
    assert np.all(np.diff(arrays["time"]) > 0)
    for name, row in report["race"].items():
        assert row["time"] > 0 and row["energy_residual"] < 1e-10
        assert abs(row["final_speed"]-np.sqrt(2*g*end[1])) < 1e-12
        assert max(row["position_mesh_error"], row["speed_mesh_error"]) < 1e-4
        assert row["timeline_midpoint_error"] < 1e-5
        np.testing.assert_allclose(arrays[name+"_samples"][[0, -1], :2], [[0, 0], end], atol=1e-12)
    for i, case in enumerate(report["cases"]):
        analytic = arrays[f"case{i}_cycloid"]
        np.testing.assert_allclose(analytic[[0, -1]], [[0, 0], [case["X"], case["Y"]]], atol=1e-11)
        assert 0 < case["theta_f"] < 2*np.pi and case["a"] > 0
        errors = [r["relative_error"] for r in case["refinement"]]
        assert 0 < errors[-1] < errors[1] < errors[0] and errors[-1] < 0.003
        assert case["analytic_max_depth"] < min(run["max_depth_bound"] for run in case["runs"])
        for run in case["runs"]:
            prefix = f"case{i}_{run['segments']}_{run['seed']}"
            curves, times = arrays[prefix+"_curves"], arrays[prefix+"_times"]
            assert len(times) == run["iterations"]+1 and np.all(times > 0)
            assert np.all(np.diff(curves[:, :, 0], axis=1) > 0)
            assert np.all(curves[:, 1:-1, 1] > 0)
            np.testing.assert_allclose(curves[-1, [0, -1]], [[0, 0], [case["X"], case["Y"]]])
    assert arrays["case2_best_80"][:, 1].max() > 3
    print("Validación completa: recta, dinámica tangencial, muestreo, extremos y tres refinamientos.")
