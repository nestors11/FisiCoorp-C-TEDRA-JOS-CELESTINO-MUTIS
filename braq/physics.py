"""MKS coordinates with depth positive down."""
import numpy as np
from scipy.optimize import brentq

G = 9.81
MASS = 1.0


class Track:
    """Exact energy model on each linear segment."""

    def __init__(self, x, y):
        self.points = np.column_stack((x, y)).astype(float)
        if len(self.points) < 2 or not np.isfinite(self.points).all():
            raise ValueError("Se requieren al menos dos puntos finitos")
        if self.points[0, 1] != 0 or np.any(self.points[:, 1] < 0):
            raise ValueError("La guía debe comenzar a profundidad cero y no subir sobre A")
        self.delta = np.diff(self.points, axis=0)
        if np.any(self.delta[:, 0] <= 0):
            raise ValueError("x debe ser estrictamente creciente")
        self.ds = np.linalg.norm(self.delta, axis=1)
        self.v = np.sqrt(2 * G * self.points[:, 1])
        speed_sum = self.v[:-1] + self.v[1:]
        if np.any(speed_sum == 0):
            raise ValueError("La partícula no puede recorrer un tramo horizontal en reposo")
        self.times = np.r_[0, np.cumsum(2 * self.ds / speed_sum)]
        self.length = float(self.ds.sum())
        self.duration = float(self.times[-1])

    def sample(self, t):
        """Position and speed at physical time t, capped at the arrival event."""
        t = np.clip(np.asarray(t), 0, self.duration)
        index = np.clip(np.searchsorted(self.times, t, side="right") - 1, 0, len(self.ds) - 1)
        elapsed = t - self.times[index]
        acceleration = G * self.delta[index, 1] / self.ds[index]
        fraction = (self.v[index] * elapsed + 0.5 * acceleration * elapsed**2) / self.ds[index]
        pos = self.points[index] + np.clip(fraction, 0, 1)[..., None] * self.delta[index]
        return pos, self.v[index] + acceleration * elapsed


def race(x, y, segments):
    u = np.linspace(0, 1, segments + 1)
    return {
        "recta": Track([0, x], [0, y]),
        "parabola": Track(x * u, y * (2 * u - u**2)),
        "descenso": Track(x * u, y * (1 - (1-u)**5)),
    }


def cycloid(x, y, samples=2049):
    # Equivalent half-angle expression avoids cancellation in 1-cos(theta).
    def ratio(theta):
        return (theta - np.sin(theta)) / (2 * np.sin(theta / 2)**2)

    theta_f = brentq(lambda theta: ratio(theta) - x / y, 1e-5, 2*np.pi - 1e-5)
    a = y / (2*np.sin(theta_f / 2)**2)
    theta = np.linspace(0, theta_f, samples)
    points = a * np.column_stack((theta - np.sin(theta), 2*np.sin(theta / 2)**2))
    return points, float(np.sqrt(a/G) * theta_f), float(a), float(theta_f)
