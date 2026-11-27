"""Modelo integral (top-hat) de pluma de bolhas de gas em agua parada, nao estratificada.

Formulacao no estilo Milgram (1983) / Fannelop & Sjoen (1980), com expansao do gas
com a profundidade (gas ideal, isotermico) e sem dissolucao.

z: vertical para cima, a partir da fonte (z=0) ate a superficie (z=H).
  Q  = pi b^2 u            fluxo volumetrico de agua             [m3/s]
  M  = gamma pi b^2 u^2    fluxo de quantidade de movimento / rho [m4/s2]
  dQ/dz = 2 pi alpha b u                                 (entranhamento)
  dM/dz = g Qg(z) / (u + ub)                             (empuxo do gas)
  Qg(z) = mdot R T / (Mw p(z)),  p(z) = pa + rho g (H - z)
"""
import numpy as np

G = 9.81
RHO_W = 1025.0
PA = 101325.0
R = 8.314
MW_CH4 = 0.01604
T_K = 288.0
RHO_N = PA * MW_CH4 / (R * 273.15)  # kg/Nm3 (0 C, 1 atm)

PADRAO = dict(alpha=0.10, ub=0.30, gamma=1.0, Ue=400.0, b0=0.25)


def qg(mdot, H, z):
    p = PA + RHO_W * G * (H - z)
    return mdot * R * T_K / (MW_CH4 * p)


def resolve(mdot, H, alpha=0.10, ub=0.30, gamma=1.0, Ue=400.0, b0=0.25, n=4000):
    """Integra da fonte a superficie (RK4). mdot em kg/s, H em m.

    Condicao inicial: jato de gas com quantidade de movimento mdot*Ue/rho_w
    distribuida num raio b0.
    """
    M0 = max(mdot * Ue / RHO_W, 1e-6)
    u0 = np.sqrt(M0 / (gamma * np.pi * b0**2))
    y = np.array([np.pi * b0**2 * u0, M0])

    def f(z, y):
        Q, M = y
        u = M / (gamma * Q)
        b = np.sqrt(Q / (np.pi * u))
        return np.array([2 * np.pi * alpha * b * u, G * qg(mdot, H, z) / (u + ub)])

    zs = np.linspace(0.0, H, n + 1)
    h = zs[1] - zs[0]
    out = np.empty((n + 1, 2))
    out[0] = y
    for i in range(n):
        z = zs[i]
        k1 = f(z, y)
        k2 = f(z + h / 2, y + h / 2 * k1)
        k3 = f(z + h / 2, y + h / 2 * k2)
        k4 = f(z + h, y + h * k3)
        y = y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        out[i + 1] = y
    Q, M = out[:, 0], out[:, 1]
    u = M / (gamma * Q)
    b = np.sqrt(Q / (np.pi * u))
    return zs, b, u, Q


def superficie(mdot, H, **kw):
    """Grandezas na superficie: diametro da feicao 2b, velocidade u, altura do domo u^2/2g."""
    zs, b, u, Q = resolve(mdot, H, **kw)
    return dict(D=2 * b[-1], u=u[-1], h=u[-1] ** 2 / (2 * G), Q=Q[-1])
