"""Bolha de metano isolada subindo em agua do mar: expansao, dissolucao e deriva pela corrente.

Regime de bolhas soltas (pouco gas): sem pluma, cada bolha sobe na sua velocidade terminal.

Uso: python3 bolhas_soltas.py [--H 100] [--corrente 0.3 0.5]

Hipoteses (ordem de grandeza, nao calibradas):
- bolha "suja" (superficie contaminada, como no mar): arrasto de esfera rigida
  Cd = 24/Re (1 + 0,15 Re^0,687), limitado a 0,23 m/s (patamar de bolhas contaminadas, Clift et al.)
- transferencia de massa de esfera rigida: Sh = 2 + 0,6 Re^0,5 Sc^(1/3) (Frossling)
- metano puro, gas ideal, isotermico; agua sem metano dissolvido; sem hidrato (raso demais)
- solubilidade: Henry 1,3e-5 mol/(m3 Pa) (agua do mar ~15 C)
- corrente uniforme na coluna: deriva = corrente x tempo de subida
"""
import argparse
import math

G = 9.81
RHO = 1025.0
MU = 1.1e-3
PA = 101325.0
R = 8.314
T = 288.0
D_CH4 = 1.5e-9        # m2/s
H_CP = 1.3e-5         # mol/(m3 Pa)
UB_MAX = 0.23         # m/s


def velocidade(d):
    """Velocidade terminal de esfera rigida (iteracao no Re)."""
    u = min(UB_MAX, G * d**2 * RHO / (18 * MU))
    for _ in range(50):
        re = max(RHO * u * d / MU, 1e-9)
        cd = 24 / re * (1 + 0.15 * re**0.687)
        u_novo = math.sqrt(4 * G * d / (3 * cd))
        u = 0.5 * (u + min(u_novo, UB_MAX))
    return u


def sobe(d0, H, dt=0.05):
    """Integra do fundo (profundidade H) ate a superficie ou ate dissolver. Devolve (t, d_final)."""
    p0 = PA + RHO * G * H
    n = p0 * (math.pi * d0**3 / 6) / (R * T)
    prof, t = H, 0.0
    while prof > 0:
        p = PA + RHO * G * prof
        d = (6 * n * R * T / (p * math.pi)) ** (1 / 3)
        if d < 1e-4:
            return t, 0.0, prof
        u = velocidade(d)
        re = RHO * u * d / MU
        sc = MU / (RHO * D_CH4)
        k = (2 + 0.6 * re**0.5 * sc ** (1 / 3)) * D_CH4 / d
        n -= k * math.pi * d**2 * H_CP * p * dt
        if n <= 0:
            return t, 0.0, prof
        prof -= u * dt
        t += dt
    d = (6 * n * R * T / (PA * math.pi)) ** (1 / 3)
    return t, d, 0.0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--H", type=float, default=100.0)
    ap.add_argument("--corrente", type=float, nargs="+", default=[0.3, 0.5])
    a = ap.parse_args()
    cab = "d0 (mm) | d na sup. (mm) | massa que chega | tempo (s) | " + " | ".join(
        f"deriva {c} m/s" for c in a.corrente)
    print(cab)
    for d0 in (1, 2, 3, 4, 5, 6, 8, 10):
        d0m = d0 * 1e-3
        t, d, prof = sobe(d0m, a.H)
        if d == 0:
            print(f"{d0:7} | dissolve a {prof:.0f} m de profundidade, apos {t:.0f} s")
            continue
        fr = (PA * d**3) / ((PA + RHO * G * a.H) * d0m**3)
        der = " | ".join(f"{c * t:10.0f} m" for c in a.corrente)
        print(f"{d0:7} | {d * 1e3:14.1f} | {fr:15.0%} | {t:9.0f} | {der}")


if __name__ == "__main__":
    main()
