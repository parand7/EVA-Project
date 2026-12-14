# -*- coding: utf-8 -*-
"""
Thermal circuit of a two-zone building (EVA project).

Plan (view from above, north up):

        N
   +------------+---------+
   |            |         |
 W |   zone 1   D  zone 2 | E
   |  4.72 m    |  3.50 m |   depth 4.56 m, height 3 m
   +----[ W1 ]--+--[W2]---+
        S

- Zone 1 (west): outer walls N + W + S, window W1 in the south wall.
- Zone 2 (east): outer walls N + E + S, window W2 in the south wall.
- Partition wall (concrete) between the zones with a closed wooden door D.
- Floor and ceiling are adiabatic (heated floors above and below).

Thermal circuit: 15 temperature nodes, 23 flow branches (numbered from 0).

Zone 1                                Zone 2
 θ0  outdoor surface of outer wall     θ6
 θ1  concrete (middle)                 θ7
 θ2  concrete / insulation interface   θ8
 θ3  insulation (middle)               θ9
 θ4  indoor surface of outer wall      θ10
 θ5  indoor air                        θ11
Partition wall: θ12 surface in zone 1, θ13 concrete (middle),
θ14 surface in zone 2.

Branches (zone 1: q0-q8, zone 2: q9-q17, partition and door: q18-q22)
 q0 / q9    To -> θ0 / θ6      outdoor convection
 q1 / q10   θ0 -> θ1 / θ6->θ7  conduction, half concrete
 q2 / q11   θ1 -> θ2 / θ7->θ8  conduction, half concrete
 q3 / q12   θ2 -> θ3 / θ8->θ9  conduction, half insulation
 q4 / q13   θ3 -> θ4 / θ9->θ10 conduction, half insulation
 q5 / q14   θ4 -> θ5 / θ10->θ11 indoor convection + radiation
 q6 / q15   To -> θ5 / θ11     window (glazing)
 q7 / q16   To -> θ5 / θ11     ventilation (advection)
 q8 / q17   T_sp -> θ5 / θ11   P-controller (HVAC)
 q18        θ5 -> θ12          indoor convection, partition (zone 1)
 q19        θ12 -> θ13         conduction, half partition
 q20        θ13 -> θ14         conduction, half partition
 q21        θ14 -> θ11         indoor convection, partition (zone 2)
 q22        θ5 -> θ11          closed door
"""
import numpy as np
import pandas as pd

# ---------------------------------------------------------------- geometry
H = 3.0            # m, room height
D = 4.56           # m, depth of both zones (= length of partition wall)
L1 = 4.72          # m, width of zone 1 (outer walls: L1 + D + L1 = 14 m)
L2 = 3.50          # m, width of zone 2 (outer walls: L2 + D + L2 = 11.56 m)

S_w1 = 1.5 * 1.2   # m², window of zone 1 (south)
S_w2 = 1.2 * 1.2   # m², window of zone 2 (south)
S_door = 0.9 * 2.1  # m², door in the partition wall

# opaque outer-wall areas per orientation (m²)
walls = {
    "zone 1": {"N": L1 * H, "W": D * H, "S": L1 * H - S_w1},
    "zone 2": {"N": L2 * H, "E": D * H, "S": L2 * H - S_w2},
}
S_o1 = sum(walls["zone 1"].values())    # outer wall, zone 1
S_o2 = sum(walls["zone 2"].values())    # outer wall, zone 2
S_p = D * H - S_door                    # partition wall without door
V1 = L1 * D * H                         # m³, air volume zone 1
V2 = L2 * D * H                         # m³, air volume zone 2

# --------------------------------------------------------------- materials
air = {"ρ": 1.2, "c": 1050}             # kg/m³, J/(kg·K)
concrete = {"λ": 0.55, "ρ": 2300, "c": 880}
insulation = {"λ": 0.05, "ρ": 55, "c": 1210}
w_c = 0.15         # m, concrete layer of the outer wall
w_i = 0.07         # m, insulation layer of the outer wall
w_p = 0.10         # m, concrete partition wall

h_out = 25.0       # W/(m²·K), outdoor convection
h_in = 8.0         # W/(m²·K), indoor convection + long-wave radiation
U_win = 1.1        # W/(m²·K), double glazing (incl. surface coefficients)
λ_door, w_door = 0.15, 0.04             # wooden door
U_door = 1 / (1 / h_in + w_door / λ_door + 1 / h_in)

α_wall = 0.25      # short-wave absorptance of the outer wall surface
τ_win = 0.60       # short-wave transmittance of the window
ACH = 0.5          # 1/h, air changes per hour (ventilation + infiltration)


def conductances(Kp1=1e3, Kp2=1e3, ach=ACH):
    """Conductances of the 23 branches, W/K."""
    G = np.zeros(23)
    for z, (S, Sw, V, Kp) in enumerate([(S_o1, S_w1, V1, Kp1),
                                         (S_o2, S_w2, V2, Kp2)]):
        k = 9 * z
        G[k + 0] = h_out * S
        G[k + 1] = G[k + 2] = concrete["λ"] / (w_c / 2) * S
        G[k + 3] = G[k + 4] = insulation["λ"] / (w_i / 2) * S
        G[k + 5] = h_in * S
        G[k + 6] = U_win * Sw
        G[k + 7] = air["ρ"] * air["c"] * ach / 3600 * V
        G[k + 8] = Kp
    G[18] = h_in * S_p
    G[19] = G[20] = concrete["λ"] / (w_p / 2) * S_p
    G[21] = h_in * S_p
    G[22] = U_door * S_door
    return G


def capacities():
    """Capacities of the 15 nodes, J/K (0 = node without capacity)."""
    C = np.zeros(15)
    for z, (S, V) in enumerate([(S_o1, V1), (S_o2, V2)]):
        k = 6 * z
        C[k + 1] = concrete["ρ"] * concrete["c"] * w_c * S
        C[k + 3] = insulation["ρ"] * insulation["c"] * w_i * S
        C[k + 5] = air["ρ"] * air["c"] * V
    C[13] = concrete["ρ"] * concrete["c"] * w_p * S_p
    return C


def incidence():
    """Incidence matrix A (23 branches x 15 nodes)."""
    A = np.zeros([23, 15])
    for z in range(2):
        q, n = 9 * z, 6 * z
        A[q + 0, n + 0] = 1                       # To -> outdoor surface
        for i in range(1, 6):                     # chain through the wall
            A[q + i, n + i - 1], A[q + i, n + i] = -1, 1
        A[q + 6, n + 5] = 1                       # window: To -> air
        A[q + 7, n + 5] = 1                       # ventilation: To -> air
        A[q + 8, n + 5] = 1                       # controller: T_sp -> air
    A[18, 5], A[18, 12] = -1, 1
    A[19, 12], A[19, 13] = -1, 1
    A[20, 13], A[20, 14] = -1, 1
    A[21, 14], A[21, 11] = -1, 1
    A[22, 5], A[22, 11] = -1, 1                   # door: zone 1 -> zone 2
    return A


def build_TC(Kp1=1e3, Kp2=1e3, ach=ACH):
    """Thermal circuit as the dict used by dm4bem.tc2ss."""
    θ = [f"θ{i}" for i in range(15)]
    q = [f"q{i}" for i in range(23)]

    b = pd.Series(0, index=q, dtype=object)
    b[["q0", "q6", "q7", "q9", "q15", "q16"]] = "To"
    b["q8"], b["q17"] = "Ti_sp1", "Ti_sp2"

    f = pd.Series(0, index=θ, dtype=object)
    f["θ0"], f["θ4"], f["θ5"] = "Φo1", "Φi1", "Qa1"
    f["θ6"], f["θ10"], f["θ11"] = "Φo2", "Φi2", "Qa2"

    y = pd.Series(0.0, index=θ)
    y[["θ5", "θ11"]] = 1

    return {"A": pd.DataFrame(incidence(), index=q, columns=θ),
            "G": pd.Series(conductances(Kp1, Kp2, ach), index=q),
            "C": pd.Series(capacities(), index=θ),
            "b": b, "f": f, "y": y}


def UA(ach=ACH):
    """Overall heat-loss coefficients (W/K) of each zone to outdoors."""
    out = {}
    for name, S, Sw, V in [("zone 1", S_o1, S_w1, V1),
                           ("zone 2", S_o2, S_w2, V2)]:
        R_wall = (1 / h_out + w_c / concrete["λ"]
                  + w_i / insulation["λ"] + 1 / h_in)
        out[name] = (S / R_wall + U_win * Sw
                     + air["ρ"] * air["c"] * ach / 3600 * V)
    R_p = 2 / h_in + w_p / concrete["λ"]
    out["between zones"] = S_p / R_p + U_door * S_door
    return out
